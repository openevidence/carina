#include "carina/common.hpp"
#include "carina/em_regime.hpp"
#include "carina/short_sa_lcp.hpp"
#include "carina/carina_short_multik.hpp"
#include "carina/carina_ec_poa.hpp"
#include "carina/carina_phased_graph.hpp"
#include "carina/trio_hapmer.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/carina_ext_index.hpp"
#include "carina/carina_ext_ec_ovl.hpp"
#include "carina/carina_ext_graph.hpp"
#include "carina/v10/hpc_seed.hpp"
#include "carina/v10/kmer_spectrum.hpp"
#include "carina/v10/hap_ec.hpp"
#include "carina/v10/ovl_graph.hpp"
#include "carina/v10/string_graph.hpp"
#include "carina/v10/polish.hpp"
#include "carina/v10/gfa_io.hpp"
#include "carina/v10/ul_hic_hooks.hpp"
#include "carina/v10/unphased_joins.hpp"
#include "carina/v10/read_choice.hpp"

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <limits>
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

using namespace carina;


static void write_contigs_fasta(const std::string& path, const std::vector<ContigOut>& contigs) {
    std::ofstream ofs(path);
    if (!ofs.is_open()) {
        std::cerr << "[ERROR] Cannot write " << path << "\n";
        std::exit(2);
    }
    for (const auto& c : contigs) {
        ofs << ">" << c.name << " len=" << c.seq.size()
            << " circ=" << (c.is_circular ? 1 : 0)
            << " dosage=" << c.dosage
            << " depth=" << std::fixed << std::setprecision(1) << c.mean_depth << "\n";
        const size_t W = 80;
        for (size_t p = 0; p < c.seq.size(); p += W) {
            ofs.write(c.seq.data() + p, std::min(W, c.seq.size() - p));
            ofs << "\n";
        }
    }
}

static std::vector<std::string> split_read_paths(const std::vector<std::string>& raw_list) {
    std::vector<std::string> out;
    for (const auto& item : raw_list) {
        std::stringstream ss(item);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (!tok.empty()) out.push_back(tok);
        }
    }
    return out;
}

static bool split_strict_paths(const std::vector<std::string>& raw_list, const char* flag_name, std::vector<std::string>& out) {
    out.clear();
    for (const auto& item : raw_list) {
        if (item.empty() || item.front() == ',' || item.back() == ',' || item.find(",,") != std::string::npos) {
            std::cerr << "[ERROR] Empty path entry supplied to " << flag_name << ".\n";
            return false;
        }
        std::stringstream ss(item);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            out.push_back(tok);
        }
    }
    if (!raw_list.empty() && out.empty()) {
        std::cerr << "[ERROR] No paths supplied to " << flag_name << ".\n";
        return false;
    }
    return true;
}

struct PeekFileResult {
    bool ok = false;
    bool is_bam = false;
    size_t n_seen = 0;
    bool has_long = false;
};

static PeekFileResult peek_seq_file(const std::string& rp, size_t geom_span_bp) {
    PeekFileResult res;
    if (is_bam_file(rp)) {
        res.is_bam = true;
        res.ok = peek_bam_zlib(rp, geom_span_bp, res.n_seen, res.has_long);
        return res;
    }
    gzFile gz = gzopen(rp.c_str(), "rb");
    if (!gz) return res;
    gzbuffer(gz, 1 << 20);
    std::vector<char> buf(65536);
    std::string line, seq, qual;
    bool file_has_long = false;
    bool bad_rec = false;
    size_t file_seen = 0;
    while (gz_readline(gz, line, buf)) {
        if (line.empty()) continue;
        if (line[0] == '@') {
            do {
                if (line.empty()) continue;
                if (line[0] != '@' || !gz_read_fastq_body(gz, seq, qual, buf)) {
                    bad_rec = true;
                    break;
                }
                if (seq.empty()) continue;
                ++file_seen;
                if (seq.size() >= geom_span_bp) {
                    file_has_long = true;
                    break;
                }
            } while (gz_readline(gz, line, buf));
            break;
        } else if (line[0] == '>') {
            size_t slen = 0;
            while (gz_readline(gz, line, buf)) {
                if (line.empty()) continue;
                if (line[0] == '>') {
                    if (slen > 0) {
                        ++file_seen;
                        if (slen >= geom_span_bp) { file_has_long = true; break; }
                    }
                    slen = 0;
                } else if (line[0] == '@') {
                    bad_rec = true;
                    break;
                } else {
                    slen += line.size();
                }
            }
            if (!bad_rec && !file_has_long && slen > 0) {
                ++file_seen;
                if (slen >= geom_span_bp) file_has_long = true;
            }
            break;
        } else {
            bad_rec = true;
            break;
        }
    }
    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    bool eof_bad = !file_has_long && (gzeof(gz) == 0 || (gz_err != Z_OK && gz_err != Z_STREAM_END));
    int cl = gzclose(gz);
    if (bad_rec || eof_bad || (!file_has_long && cl != Z_OK)) return res;
    res.ok = true;
    res.n_seen = file_seen;
    res.has_long = file_has_long;
    return res;
}

int main(int argc, char** argv) {
    std::vector<std::string> fq1_list;
    std::vector<std::string> ul_list, h1_list, h2_list;
    std::string fq2, out_fa, out_gfa, out_stats;
    std::string maternal_fq, paternal_fq, out_hap1, out_hap2, out_primary, out_joins;
    std::string hap1_yak, hap2_yak, tmp_dir;
    bool force_ext_mem = false;
    int n_threads = 16;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if ((a == "--reads" || a == "-1") && i + 1 < argc) fq1_list.push_back(argv[++i]);
        else if ((a == "--reads2" || a == "-2") && i + 1 < argc) fq2 = argv[++i];
        else if ((a == "--out" || a == "-o") && i + 1 < argc) out_fa = argv[++i];
        else if (a == "--gfa" && i + 1 < argc) out_gfa = argv[++i];
        else if (a == "--stats" && i + 1 < argc) out_stats = argv[++i];
        else if (a == "--maternal" && i + 1 < argc) maternal_fq = argv[++i];
        else if (a == "--paternal" && i + 1 < argc) paternal_fq = argv[++i];
        else if ((a == "--out-hap1" || a == "--hap1") && i + 1 < argc) out_hap1 = argv[++i];
        else if ((a == "--out-hap2" || a == "--hap2") && i + 1 < argc) out_hap2 = argv[++i];
        else if (a == "--primary" && i + 1 < argc) out_primary = argv[++i];
        else if (a == "--unphased-joins" && i + 1 < argc) out_joins = argv[++i];
        else if (a == "--hap1-yak" && i + 1 < argc) hap1_yak = argv[++i];
        else if (a == "--hap2-yak" && i + 1 < argc) hap2_yak = argv[++i];
        else if (a == "--ul" && i + 1 < argc) ul_list.push_back(argv[++i]);
        else if (a == "--h1" && i + 1 < argc) h1_list.push_back(argv[++i]);
        else if (a == "--h2" && i + 1 < argc) h2_list.push_back(argv[++i]);
        else if (a == "--tmp-dir" && i + 1 < argc) tmp_dir = argv[++i];
        else if (a == "--external-mem") force_ext_mem = true;
        else if ((a == "--threads" || a == "-t") && i + 1 < argc) n_threads = std::max(1, std::atoi(argv[++i]));
        else {
            std::cerr << "[ERROR] Unknown argument: " << a << "\n";
            return 2;
        }
    }
    auto read_paths = split_read_paths(fq1_list);
    if (read_paths.empty() || out_fa.empty()) {
        std::cerr << "Usage: carina_core --reads <fq1[.gz|.bam]> [--reads2 <fq2[.gz]>] "
                     "[--maternal <mat.fq.gz|.bam>] [--paternal <pat.fq.gz|.bam>] "
                     "[--hap1-yak <pat.yak> --hap2-yak <mat.yak>] "
                     "[--ul <ul.fq.gz>] [--h1 <hic_r1.fq.gz> --h2 <hic_r2.fq.gz>] "
                     "--out <out.fa> [--primary <pri.fa>] [--out-hap1|--hap1 <h1.fa>] [--out-hap2|--hap2 <h2.fa>] "
                     "[--gfa <out.gfa>] [--unphased-joins <out.bed>] [--stats <out.json>] [--tmp-dir <dir>] [--external-mem] [--threads N]\n";
        return 2;
    }
    if (hap1_yak.empty() != hap2_yak.empty()) {
        std::cerr << "[ERROR] Both --hap1-yak and --hap2-yak must be supplied together for Trio .yak mode.\n";
        return 2;
    }
    std::vector<std::string> ul_paths, h1_paths, h2_paths;
    if (!split_strict_paths(ul_list, "--ul", ul_paths) ||
        !split_strict_paths(h1_list, "--h1", h1_paths) ||
        !split_strict_paths(h2_list, "--h2", h2_paths)) {
        return 2;
    }
    if (h1_paths.empty() != h2_paths.empty()) {
        std::cerr << "[ERROR] Both --h1 and --h2 must be supplied together for Hi-C phasing.\n";
        return 2;
    }
    if (h1_paths.size() != h2_paths.size()) {
        std::cerr << "[ERROR] --h1 and --h2 must supply the same number of paired files ("
                  << h1_paths.size() << " vs " << h2_paths.size() << ").\n";
        return 2;
    }
    const bool has_ul_hic = !ul_paths.empty() || !h1_paths.empty();
    auto validate_ul_hic_headers = [&]() -> bool {
        auto check_one = [&](const std::string& rp, const char* label) -> bool {
            if (is_bam_file(rp)) {
                std::cerr << "[ERROR] " << label << " expects FASTQ/FASTA(.gz), not BAM: " << rp << "\n";
                return false;
            }
            PeekFileResult pr = peek_seq_file(rp, 1u);
            if (!pr.ok || pr.n_seen == 0u) {
                std::cerr << "[ERROR] Cannot open, parse, or empty " << label << " input: " << rp << "\n";
                return false;
            }
            return true;
        };
        for (const auto& p : ul_paths) if (!check_one(p, "--ul")) return false;
        for (const auto& p : h1_paths) if (!check_one(p, "--h1")) return false;
        for (const auto& p : h2_paths) if (!check_one(p, "--h2")) return false;
        return true;
    };
    const std::string fq1 = read_paths[0];

    omp_set_num_threads(n_threads);
    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };

    // 0. Validate incompatible CLI option combinations before streaming peek
    const bool has_raw_parents = (!maternal_fq.empty() || !paternal_fq.empty());
    bool use_ext_mem = force_ext_mem
                          || (!hap1_yak.empty() && !hap2_yak.empty())
                          || (read_paths.size() > 1)
                          || has_ul_hic;
    if (use_ext_mem && has_raw_parents) {
        std::cerr << "[ERROR] Cannot combine --maternal/--paternal with --external-mem, --hap1-yak/--hap2-yak, or --ul/--h1/--h2.\n";
        return 2;
    }
    if (use_ext_mem && !fq2.empty()) {
        std::cerr << "[ERROR] --reads2 is not supported with the external-memory/Trio long-read engine.\n";
        return 2;
    }
    auto wants_long_read_output = [&]() { // files that only that engine writes
        const char* option = !out_primary.empty() ? "--primary" : !out_joins.empty() ? "--unphased-joins" : nullptr;
        if (option) std::cerr << "[ERROR] " << option << " requires the external-memory long-read engine (--external-mem).\n";
        return option != nullptr;
    };
    if (has_raw_parents && wants_long_read_output()) return 2;

    // 1. Fast O(1)-RAM streaming geometric span & quality peek across ALL input files
    //    (supports FASTQ/FASTA/.gz and native BGZF BAM/uBAM with record-geometry validation)
    constexpr size_t GEOM_SPAN_BP = 605;
    bool any_bam = false;
    for (const auto& rp : read_paths) {
        if (is_bam_file(rp)) { any_bam = true; break; }
    }
    if (!any_bam && !fq2.empty() && is_bam_file(fq2)) any_bam = true;
    if (any_bam && (use_ext_mem || !fq2.empty() || !out_primary.empty() || !out_joins.empty())) {
        std::cerr << "[ERROR] BAM/uBAM input is only supported by the in-memory engine "
                     "(single --reads file without --reads2, --external-mem, or --hap1-yak/--hap2-yak).\n";
        return 2;
    }

    bool input_is_bam = any_bam;
    bool all_short_geom = true;
    bool any_file_short_only = false;
    std::string first_short_file;
    size_t peek_count = 0;

    for (const auto& rp : read_paths) {
        PeekFileResult pr = peek_seq_file(rp, GEOM_SPAN_BP);
        if (!pr.ok) {
            std::cerr << "[ERROR] Cannot open or corrupt/truncated input: " << rp << "\n";
            return 2;
        }
        peek_count += pr.n_seen;
        if (pr.has_long) {
            all_short_geom = false;
        } else if (pr.n_seen > 0) {
            any_file_short_only = true;
            if (first_short_file.empty()) first_short_file = rp;
        }
    }
    if (!fq2.empty()) {
        PeekFileResult pr2 = peek_seq_file(fq2, GEOM_SPAN_BP);
        if (!pr2.ok) {
            std::cerr << "[ERROR] Cannot open or corrupt/truncated paired-end input: " << fq2 << "\n";
            return 2;
        }
        if (pr2.has_long) {
            all_short_geom = false;
        }
        if ((peek_count == 0) != (pr2.n_seen == 0)) {
            std::cerr << "[ERROR] Paired-end input mismatch: one of --reads / --reads2 is empty "
                         "while the other is non-empty.\n";
            return 2;
        }
    }
    if (read_paths.size() > 1 && any_file_short_only) {
        std::cerr << "[ERROR] Multi-file --reads requires long-read (>= 605 bp) files; "
                     "short-read-only file rejected: " << first_short_file << "\n";
        return 2;
    }
    if (peek_count == 0) {
        if (!maternal_fq.empty()) {
            PeekFileResult mp = peek_seq_file(maternal_fq, GEOM_SPAN_BP);
            if (!mp.ok || mp.n_seen == 0) {
                std::cerr << "[ERROR] Cannot open, parse, or empty maternal input: " << maternal_fq << "\n";
                return 2;
            }
        }
        if (!paternal_fq.empty()) {
            PeekFileResult pp = peek_seq_file(paternal_fq, GEOM_SPAN_BP);
            if (!pp.ok || pp.n_seen == 0) {
                std::cerr << "[ERROR] Cannot open, parse, or empty paternal input: " << paternal_fq << "\n";
                return 2;
            }
        }
        if (!hap1_yak.empty() && !hap2_yak.empty()) {
            carina_ext::TrioYakFilter trio;
            if (!trio.load_trio_yaks(hap1_yak, hap2_yak, n_threads)) {
                return 2;
            }
        }
        if (has_ul_hic && !validate_ul_hic_headers()) {
            return 2;
        }
        std::ofstream ofs(out_fa);
        if (!ofs.good()) return 2;
        if (!out_primary.empty()) { std::ofstream pfs(out_primary); if (!pfs.good()) return 2; }
        if (!out_hap1.empty())    { std::ofstream h1f(out_hap1);    if (!h1f.good()) return 2; }
        if (!out_hap2.empty())    { std::ofstream h2f(out_hap2);    if (!h2f.good()) return 2; }
        if (!out_gfa.empty() && !write_gfa1(out_gfa, {})) return 2;
        if (!out_stats.empty()) {
            std::ofstream sfs(out_stats);
            sfs << "{\n  \"mode\": \"empty\",\n  \"regimes_M\": 0,\n  \"n_contigs\": 0,\n  \"n_circular\": 0,\n  \"elapsed_s\": 0.0\n}\n";
            if (!sfs.good()) return 2;
        }
        return 0;
    }

    // -------------------------------------------------------------------------
    // Branch 1: Short-Read-Only Streams (< 605 bp) -> Iterative Multi-k + PE Threading
    // -------------------------------------------------------------------------
    if (all_short_geom) {
        if (input_is_bam) {
            std::cerr << "[ERROR] Short-read BAM input is not supported; supply long-read BAM/uBAM or short-read FASTQ.\n";
            return 2;
        }
        if (force_ext_mem || !hap1_yak.empty()) {
            std::cerr << "[ERROR] --external-mem and Trio .yak options require long reads (>= 605 bp).\n";
            return 2;
        }
        if (!maternal_fq.empty() || !paternal_fq.empty()) {
            std::cerr << "[ERROR] Trio/duo hap-mer phasing requires long-read proband input; short-read child with parents is not supported.\n";
            return 2;
        }
        if (has_ul_hic) {
            std::cerr << "[ERROR] --ul, --h1, and --h2 require long-read proband input; not supported in short-read-only mode.\n";
            return 2;
        }
        if (read_paths.size() > 1) {
            std::cerr << "[ERROR] Short-read engine expects a single --reads file (with optional --reads2).\n";
            return 2;
        }
        if (wants_long_read_output()) return 2;
        int rc = carina_short::assemble_short_multik(fq1, fq2, out_fa, out_gfa, out_stats, n_threads);
        if (rc == 0 && (!out_hap1.empty() || !out_hap2.empty())) {
            std::vector<std::pair<std::string, std::string>> c_raw;
            if (read_fastq_file(out_fa, c_raw)) {
                std::vector<ContigOut> c_out;
                for (size_t i = 0; i < c_raw.size(); ++i) {
                    ContigOut co; co.name = "ctg_" + std::to_string(i + 1); co.seq = std::move(c_raw[i].first);
                    c_out.push_back(std::move(co));
                }
                TrioHapmerIndex empty_idx;
                auto dip_s = partition_diploid_haplotypes(c_out, empty_idx);
                if (!out_hap1.empty()) write_contigs_fasta(out_hap1, dip_s.hap1);
                if (!out_hap2.empty()) write_contigs_fasta(out_hap2, dip_s.hap2);
            }
        }
        return rc;
    }

    // Upfront header validation for ONT-UL / Hi-C (fails fast before EC on missing/corrupt files).
    carina::v10::PhaseEvidence phase_ev;
    if (has_ul_hic) {
        if (!validate_ul_hic_headers()) {
            return 2;
        }
        if (!use_ext_mem) {
            std::cerr << "[ERROR] --ul/--h1/--h2 require the unified long-read engine.\n";
            return 2;
        }
    }

    // Deterministic HPC k=21 spectrum routing & fixed-limit memory guard for single-file long-read
    // FASTQ/FASTA inputs. Pure long-read high-accuracy streams (median contiguous ACGT span >= 605 bp,
    // RLE >= 250, and empirical HPC error rate <= 0.005) auto-route onto the unified external-memory v10
    // engine by default; noisy ONT and short+long hybrid mixtures stay on the in-memory engine subject to
    // deterministic host/cgroup/RLIMIT_AS bounds.
    constexpr double kAutoExtMaxEpsHpc = 0.005;
    bool auto_v10 = false;
    bool auto_b2_fits = false;
    if (!use_ext_mem && !any_bam && fq2.empty() && !has_raw_parents) {
        struct stat st{};
        if (::stat(fq1.c_str(), &st) == 0 && S_ISREG(st.st_mode) && st.st_size > 0) {
            const carina::v10::HpcSpectrum spec = carina::v10::estimate_hpc_spectrum_from_file(fq1);
            if (!spec.ok) {
                std::cerr << "[ERROR] Corrupt or truncated input: " << fq1 << "\n";
                return 2;
            }
            auto est_b2_budget = [&](uint64_t& est_bytes, uint64_t& eff_rle) {
                // Uncompacted Branch 2B uses ~32 B/base; above Pre-EC coverage saturation (K_CAP = 120x),
                // raw input stays compact (~4 B/base) while active EC/graph depth is capped at ~120x.
                constexpr uint64_t kBranch2BytesPerBase = 32ULL;
                constexpr uint64_t kRawStoreBytesPerBase = 4ULL;
                constexpr uint64_t kActiveBytesPerBase = 28ULL;
                constexpr uint64_t kPreEcSatCap = 120ULL;
                const uint64_t umax = std::numeric_limits<uint64_t>::max();
                if (spec.modal_cov > kPreEcSatCap) {
                    const uint64_t act_acgt = (spec.total_acgt / spec.modal_cov) * kPreEcSatCap +
                                              ((spec.total_acgt % spec.modal_cov) * kPreEcSatCap) / spec.modal_cov;
                    const uint64_t b_raw = (spec.total_acgt > umax / kRawStoreBytesPerBase)
                        ? umax : (spec.total_acgt * kRawStoreBytesPerBase);
                    const uint64_t b_act = (act_acgt > umax / kActiveBytesPerBase)
                        ? umax : (act_acgt * kActiveBytesPerBase);
                    est_bytes = (b_raw > umax - b_act) ? umax : (b_raw + b_act);
                    eff_rle = (spec.total_rle / spec.modal_cov) * kPreEcSatCap +
                              ((spec.total_rle % spec.modal_cov) * kPreEcSatCap) / spec.modal_cov;
                } else {
                    est_bytes = (spec.total_acgt > umax / kBranch2BytesPerBase)
                        ? umax : (spec.total_acgt * kBranch2BytesPerBase);
                    eff_rle = spec.total_rle;
                }
            };
            if (spec.ok && spec.total_acgt > 0ULL) {
                uint64_t est_b2_a = 0ULL, eff_rle_a = 0ULL;
                est_b2_budget(est_b2_a, eff_rle_a);
                const uint64_t lim_a = carina::v10::mem_detail::fixed_memory_limit_bytes();
                const bool fits_mem_a = (lim_a == 0ULL || est_b2_a <= lim_a);
                const bool fits_rle_a = (eff_rle_a <= (uint64_t)std::numeric_limits<int32_t>::max());
                auto_b2_fits = fits_mem_a && fits_rle_a;
                // Shared kAutoExtMaxEpsHpc defined at branch-routing scope above.
                const bool median_is_long = (spec.n_reads > 0ULL && spec.n_reads_long * 2ULL > spec.n_reads);
                if (median_is_long && spec.emp_eps_hpc <= kAutoExtMaxEpsHpc) {
                    use_ext_mem = true;
                    auto_v10 = true;
                    std::cerr << "[CARINA-ROUTE] Auto-routing high-accuracy long-read input to unified v10 engine "
                              << "(n_reads=" << spec.n_reads << " long=" << spec.n_reads_long
                              << " emp_eps_hpc=" << std::scientific << std::setprecision(3) << spec.emp_eps_hpc
                              << std::fixed << ")\n";
                }
            }
            if (!use_ext_mem && spec.ok && spec.total_acgt > 0ULL) {
                uint64_t est_b2_bytes = 0ULL, eff_rle = 0ULL;
                est_b2_budget(est_b2_bytes, eff_rle);
                const uint64_t limit_bytes = carina::v10::mem_detail::fixed_memory_limit_bytes();
                const bool b2_int32_overflow = (eff_rle > (uint64_t)std::numeric_limits<int32_t>::max());
                const bool exceeds_limit = (limit_bytes > 0ULL) && (est_b2_bytes > limit_bytes);
                const double est_b2_gib = (double)est_b2_bytes / (1024.0 * 1024.0 * 1024.0);
                const double limit_gib = (double)limit_bytes / (1024.0 * 1024.0 * 1024.0);
                std::cerr << "[CARINA-SPECTRUM] total_bases=" << spec.total_acgt
                          << " total_rle=" << spec.total_rle
                          << " modal_cov=" << spec.modal_cov
                          << " valley_cov=" << spec.valley_cov
                          << " emp_eps_hpc=" << std::scientific << std::setprecision(3) << spec.emp_eps_hpc
                          << std::fixed << std::setprecision(2)
                          << " est_b2_gib=" << est_b2_gib
                          << " limit_gib=" << limit_gib << "\n";
                if (exceeds_limit || b2_int32_overflow) {
                    const char* bound_msg = (exceeds_limit && b2_int32_overflow)
                        ? "est_b2_gib > limit_gib and total_rle > INT32_MAX"
                        : (b2_int32_overflow ? "total_rle > INT32_MAX" : "est_b2_gib > limit_gib");
                    std::cerr << "[ERROR] Input (total_bases=" << spec.total_acgt
                              << ", total_rle=" << spec.total_rle
                              << ", emp_eps_hpc=" << std::scientific << std::setprecision(3) << spec.emp_eps_hpc
                              << std::fixed << std::setprecision(2)
                              << ", est_b2_gib=" << est_b2_gib
                              << ", limit_gib=" << limit_gib
                              << ") exceeds the in-memory engine limit (" << bound_msg << "). "
                              << "Pass --external-mem to use the sharded external-memory engine "
                              << "(validated for high-accuracy diploid HiFi reads).\n";
                    return 2;
                }
            }
        }
    }

    // -------------------------------------------------------------------------
    // Branch 2A: External-Memory Sharded Long-Read Engine
    // -------------------------------------------------------------------------
    if (use_ext_mem) {
        bool created_tmp = false;
        bool tmp_already_created = false;
        if (tmp_dir.empty()) {
            if (out_fa.rfind("/dev/", 0) == 0) {
                std::error_code tec;
                auto tbase = std::filesystem::temp_directory_path(tec);
                if (tec || tbase.empty() || !std::filesystem::is_directory(tbase, tec)) tbase = "/tmp";
                std::string tmpl = (tbase / "carina_tmp.XXXXXX").string();
                if (!::mkdtemp(tmpl.data())) {
                    std::cerr << "[ERROR] Cannot create unique temp directory under: " << tbase << "\n";
                    return 2;
                }
                tmp_dir = tmpl;
                tmp_already_created = true;
            } else {
                tmp_dir = out_fa + ".carina_tmp." + std::to_string((long)::getpid());
            }
            created_tmp = true;
        }
        if (!tmp_already_created) {
            std::error_code dir_ec;
            if (created_tmp) std::filesystem::create_directory(tmp_dir, dir_ec);
            else std::filesystem::create_directories(tmp_dir, dir_ec);
            if (dir_ec) {
                std::cerr << "[ERROR] Cannot create temp directory: " << tmp_dir << "\n";
                return 2;
            }
        }
        auto cleanup_tmp = [&]() {
            if (created_tmp) {
                std::error_code ec;
                std::filesystem::remove_all(tmp_dir, ec);
            }
        };

        carina_ext::PackedReadStore raw_store;
        RegimeMixture raw_mix;
        if (!carina_ext::stream_load_packed_reads(read_paths, tmp_dir + "/raw_reads.2bit", raw_store, raw_mix, n_threads)) {
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }
        if (raw_store.empty()) {
            raw_store.close_mapping();
            std::ofstream ofs(out_fa);
            if (!ofs.good()) { cleanup_tmp(); return 2; }
            if (!out_primary.empty()) { std::ofstream pfs(out_primary); if (!pfs.good()) { cleanup_tmp(); return 2; } }
            if (!out_joins.empty())   { std::ofstream jfs(out_joins);   if (!jfs.good()) { cleanup_tmp(); return 2; } }
            if (!out_hap1.empty())    { std::ofstream h1f(out_hap1);    if (!h1f.good()) { cleanup_tmp(); return 2; } }
            if (!out_hap2.empty())    { std::ofstream h2f(out_hap2);    if (!h2f.good()) { cleanup_tmp(); return 2; } }
            if (!out_gfa.empty() && !write_gfa1(out_gfa, {})) { cleanup_tmp(); return 2; }
            if (!out_stats.empty()) {
                std::ofstream sfs(out_stats);
                sfs << "{\n  \"mode\": \"empty\",\n  \"regimes_M\": 0,\n  \"n_contigs\": 0,\n  \"n_circular\": 0,\n  \"elapsed_s\": 0.0\n}\n";
                if (!sfs.good()) { cleanup_tmp(); return 2; }
            }
            cleanup_tmp();
            return 0;
        }
        uint64_t n_long_rle = 0;
        for (const auto& m : raw_store.meta) if (m.rle_len >= 250) ++n_long_rle;
        if (n_long_rle == 0) {
            std::cerr << "[ERROR] External-memory long-read engine received no reads >= 250 RLE bases.\n";
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }
        // If auto-routed (zero explicit --external-mem/--primary/--unphased-joins/--ul/--h1/--hap1-yak) and
        // full-corpus 2D EM reveals a bimodal HiFi + noisy-ONT mixture (M >= 2 with a long regime eps_base >= 0.04)
        // that fits in memory, fall through cleanly to the hybrid-capable in-memory engine (Branch 2B) until
        // unified v10/nanopore lands.
        if (auto_v10 && out_primary.empty() && out_joins.empty() && auto_b2_fits && raw_mix.M >= 2) {
            double tot_long_bp = 0.0, ont_long_bp = 0.0;
            double max_long_eps = 0.0;
            for (const auto& rp : raw_mix.regimes) {
                if (!rp.is_short && rp.count > 0) {
                    const double r_bp = (double)rp.count * std::max(1.0, rp.mean_len);
                    tot_long_bp += r_bp;
                    if (rp.eps_base >= 0.04) {
                        ont_long_bp += r_bp;
                        if (rp.eps_base > max_long_eps) max_long_eps = rp.eps_base;
                    }
                }
            }
            if (max_long_eps >= 0.04 && tot_long_bp > 0.0 && ont_long_bp >= 0.05 * tot_long_bp) {
                std::cerr << "[CARINA-ROUTE] Detected bimodal HiFi+ONT mixture (M=" << raw_mix.M
                          << " ont_bp_frac=" << std::fixed << std::setprecision(3) << (ont_long_bp / tot_long_bp)
                          << " max_long_eps=" << std::setprecision(4) << max_long_eps
                          << ") -> routing to hybrid-capable in-memory engine\n";
                raw_store.close_mapping();
                cleanup_tmp();
                use_ext_mem = false;
            }
        }
        if (use_ext_mem) {
        const carina::v10::HpcSpectrum ext_spec = carina::v10::estimate_hpc_spectrum_from_store(raw_store, n_threads);
        for (auto& rp : raw_mix.regimes) {
            if (!rp.is_short) rp.eps_rle = ext_spec.emp_eps_hpc;
        }
        std::cerr << "[CARINA-EXT] Loaded " << raw_store.size() << " reads ("
                  << std::fixed << std::setprecision(2) << (raw_store.total_raw_bases / 1e9)
                  << " Gb raw, " << (raw_store.total_rle_bases / 1e9) << " Gb RLE) in "
                  << elapsed() << "s | spectrum modal_cov=" << ext_spec.modal_cov
                  << " valley=" << ext_spec.valley_cov
                  << " eps_hpc=" << std::scientific << std::setprecision(3) << ext_spec.emp_eps_hpc
                  << std::fixed << "\n";
        if (ext_spec.modal_cov > 0 && ext_spec.emp_eps_hpc > kAutoExtMaxEpsHpc) {
            if (auto_v10 && out_primary.empty() && out_joins.empty() && auto_b2_fits) {
                std::cerr << "[CARINA-ROUTE] Post-load HPC error exceeds disk-backed scope (emp_eps_hpc="
                          << std::fixed << std::setprecision(4) << ext_spec.emp_eps_hpc
                          << " > " << kAutoExtMaxEpsHpc << "); falling back to in-memory engine\n";
                raw_store.close_mapping();
                cleanup_tmp();
                use_ext_mem = false;
            } else {
                std::cerr << "[ERROR] The external-memory / Trio / Hi-C / ultra-long engine is validated for "
                          << "high-accuracy long reads (emp_eps_hpc <= " << std::fixed << std::setprecision(4)
                          << kAutoExtMaxEpsHpc << "); measured emp_eps_hpc=" << ext_spec.emp_eps_hpc
                          << " (modal_cov=" << ext_spec.modal_cov
                          << "). Refusing to avoid silent assembly corruption.\n";
                raw_store.close_mapping();
                cleanup_tmp();
                return 2;
            }
        }
        if (use_ext_mem) {

        // Optional native parental Trio .yak hap-mer loading & read labeling
        carina_ext::TrioYakFilter trio;
        if (!hap1_yak.empty() && !hap2_yak.empty()) {
            if (!trio.load_trio_yaks(hap1_yak, hap2_yak, n_threads)) {
                raw_store.close_mapping();
                cleanup_tmp();
                return 2;
            }
            const uint32_t Nr = (uint32_t)raw_store.size();
            uint64_t n_h1 = 0, n_h2 = 0;
            #pragma omp parallel num_threads(n_threads) reduction(+:n_h1, n_h2)
            {
                std::string s;
                #pragma omp for schedule(dynamic, 128)
                for (uint32_t i = 0; i < Nr; ++i) {
                    raw_store.decode_seq(i, s);
                    uint8_t lab = trio.classify_seq(s);
                    raw_store.meta[i].trio_hap = lab;
                    if (lab == 1) ++n_h1;
                    else if (lab == 2) ++n_h2;
                }
            }
            std::cerr << "[CARINA-TRIO] Labeled reads in " << elapsed() << "s: hap1=" << n_h1
                      << " hap2=" << n_h2 << " hom/ambig=" << (Nr - n_h1 - n_h2) << "\n";
        }

        // Clone raw 2-bit backing file for EC working store (preserving raw_store on disk for polishing)
        carina_ext::PackedReadStore ec_store;
        if (!raw_store.clone_to(tmp_dir + "/ec_init.2bit", ec_store, true)) {
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }
        raw_store.release_page_cache();

        // Stage B: CARINA v1.0 3-Round SNP/PSV-Preserving Haplotype-Aware Error Correction
        // Initialized strictly from the quality-independent empirical HPC k-mer spectrum.
        auto ec_st = carina::v10::run_hap_ec(ec_store, raw_mix, tmp_dir, n_threads, 3);
        if (!ec_st.ok) {
            ec_store.close_mapping();
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }

        if (!carina::v10::select_reads(raw_store, ec_store, tmp_dir + "/validated.2bit", n_threads)) {
            std::cerr << "[ERROR] Failed writing validated read store (" << tmp_dir << "/validated.2bit)\n";
            ec_store.close_mapping();
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }

        // Refresh Trio hap-mer labels with RLE-safe dual counts (omits k-mers spanning HP runs >= 11)
        if (trio.active) {
            const uint32_t Nr = (uint32_t)ec_store.size();
            uint64_t n_h1 = 0, n_h2 = 0;
            #pragma omp parallel num_threads(n_threads) reduction(+:n_h1, n_h2)
            {
                std::string s;
                #pragma omp for schedule(dynamic, 128)
                for (uint32_t i = 0; i < Nr; ++i) {
                    ec_store.decode_seq(i, s);
                    const auto dc_ec = trio.count_seq_dual(s, 11, 4);
                    const uint8_t lab_rle = carina_ext::TrioYakFilter::label_from_counts(dc_ec.r1, dc_ec.r2);
                    // Only label EC reads for OVL exclusion when supported by >=2 independent connected
                    // k-mer clusters (0.5 * strong_trio_llr_threshold() = 2*ln(2)), preventing single-locus
                    // parental dropout from deleting homozygous-desert overlaps while separating repeat arrays.
                    const double cllr = carina::v10::signed_binomial_llr((double)dc_ec.rc1, (double)dc_ec.rc2);
                    ec_store.meta[i].trio_hap = (std::abs(cllr) >= 0.5 * carina::v10::strong_trio_llr_threshold())
                        ? (uint8_t)((cllr > 0.0) ? 1u : 2u) : 0u;
                    if (i < raw_store.size()) {
                        uint8_t rlab = raw_store.meta[i].trio_hap;
                        raw_store.meta[i].trio_hap = (lab_rle != 0u) ? lab_rle : rlab;
                    }
                    if (lab_rle == 1u) ++n_h1;
                    else if (lab_rle == 2u) ++n_h2;
                }
            }
            std::cerr << "[CARINA-TRIO] Re-labeled EC reads (RLE-safe) in " << std::fixed << std::setprecision(2)
                      << elapsed() << "s: hap1=" << n_h1 << " hap2=" << n_h2
                      << " hom/ambig=" << (Nr - n_h1 - n_h2) << "\n";
        }

        // Stage C: CARINA v1.0 Overlap Discovery + Unified Phased String Graph (with pre-unzip UL/Hi-C hook)
        auto ovl_res = carina::v10::discover_overlaps(ec_store, tmp_dir, n_threads, ec_st.emp_eps_hpc);
        if (!ovl_res.ok) {
            ec_store.close_mapping();
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }
        bool ul_hic_ok = true;
        carina::v10::PhaseHook pre_hook = nullptr;
        bool pre_hook_ran = false;
        if (has_ul_hic) {
            pre_hook = [&](const carina::v10::UnitigGraphView& view, carina::v10::PhaseEvidence& ev) {
                pre_hook_ran = true;
                if (!carina::v10::build_phase_evidence(ul_paths, h1_paths, h2_paths, view, ev, n_threads)) {
                    ul_hic_ok = false;
                    return;
                }
                phase_ev = ev;
                std::cerr << "[CARINA-V10] PhaseEvidence (" << std::fixed << std::setprecision(2) << elapsed()
                          << "s): ul_mapped=" << phase_ev.n_ul_reads_mapped
                          << " ul_votes=" << phase_ev.ul_paths.size()
                          << " hic_mapped=" << phase_ev.n_hic_pairs_mapped
                          << " hic_pairs=" << phase_ev.hic_contacts.size() << "\n";
            };
        }
        if (trio.active) {
            for (size_t i = 0; i < ec_store.size(); ++i) ec_store.meta[i].trio_hap = 0u;
            carina::v10::filter_trio_dovetails_iterative(ec_store, ovl_res, trio, n_threads);
        }
        auto asm_out = carina::v10::assemble_string_graph(ec_store, ovl_res, trio, n_threads, nullptr, pre_hook);
        const bool infer_owners = !trio.active && (!out_hap1.empty() || !out_hap2.empty());
        carina::v10::origin::Terminals terminal_span;
        if (infer_owners) terminal_span = carina::v10::origin::terminals(asm_out, ovl_res, ec_store);
        ec_store.close_mapping();
        std::vector<carina::v10::OvlEdge>().swap(ovl_res.dovetails);
        std::vector<carina::v10::RepulsivePair>().swap(ovl_res.repulsive_pairs);
        std::vector<std::array<uint32_t, 2>>().swap(ovl_res.containers);
        if (!ul_hic_ok) {
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }
        if (has_ul_hic && asm_out.all_contigs.empty() && phase_ev.n_ul_reads_mapped == 0 && phase_ev.n_hic_pairs_mapped == 0) {
            carina::v10::UnitigGraphView empty_view;
            if (!carina::v10::build_phase_evidence(ul_paths, h1_paths, h2_paths, empty_view, phase_ev, n_threads)) {
                raw_store.close_mapping();
                cleanup_tmp();
                return 2;
            }
        }
        std::cerr << "[CARINA-V10-SG] Assembled in " << std::fixed << std::setprecision(2) << asm_out.wall_s
                  << "s | non_cont=" << asm_out.n_non_contained
                  << " irred=" << asm_out.n_irred_edges
                  << " raw_utgs=" << asm_out.n_raw_unitigs
                  << " dropped_utgs=" << asm_out.n_unitigs_dropped
                  << " dropped_bp=" << asm_out.n_dropped_bp
                  << " junctions=" << asm_out.n_junctions_settled
                  << " dup_1n=" << asm_out.n_dup_1n_checked
                  << " est1n=" << std::setprecision(1) << asm_out.est_1n_depth
                  << " | all=" << asm_out.all_contigs.size()
                  << " pri=" << asm_out.primary_contigs.size()
                  << " h1=" << asm_out.hap1_contigs.size()
                  << " h2=" << asm_out.hap2_contigs.size()
                  << " circ=" << asm_out.n_circular << "\n";

        // Write GFA v1.0 and release segment strings before polishing to reduce peak WGS RAM.
        bool write_ok = true;
        if (!out_gfa.empty()) {
            write_ok = carina::v10::write_gfa1(out_gfa, asm_out.gfa_segs, asm_out.gfa_links);
            if (!write_ok) {
                std::cerr << "[ERROR] Failed writing output GFA file: " << out_gfa << "\n";
                raw_store.close_mapping();
                cleanup_tmp();
                return 2;
            }
        }
        std::vector<carina::v10::GfaSeg>().swap(asm_out.gfa_segs);
        std::vector<carina::v10::GfaLink>().swap(asm_out.gfa_links);

        // Stage D: CARINA v1.0 PSV-Aware Layout-Anchored Polishing ONCE on all_contigs
        struct SubsetRef {
            size_t all_idx = 0;
            uint8_t is_rc = 0;
            std::string name;
            bool is_circular = false;
            int dosage = 1;
            double mean_depth = 0.0;
            int n_templates = 0;
        };
        std::vector<SubsetRef> h1_refs, h2_refs;
        const size_t n_pri_out = asm_out.primary_contigs.size();
        size_t n_h1_out = asm_out.hap1_contigs.size();
        size_t n_h2_out = asm_out.hap2_contigs.size();
        std::vector<carina::v10::ContigPlace> joins;
        std::vector<carina::v10::JoinRow> join_rows; // one per contig and output file
        if (!out_joins.empty()) joins = carina::v10::locate_unphased_joins(asm_out);
        if (!asm_out.all_contigs.empty()) {
            const size_t n_ctg = asm_out.all_contigs.size();
            // Convert raw-bp ContigLayout [c_beg, c_end) to exact RLE indices in O(1) extra RAM per contig.
            if (asm_out.all_layouts.size() == n_ctg) {
                std::vector<std::pair<int32_t, int32_t*>> pts;
                for (size_t ci = 0; ci < n_ctg; ++ci) {
                    auto& lay = asm_out.all_layouts[ci].reads;
                    const std::string& seq = asm_out.all_contigs[ci].seq;
                    if (lay.empty() || seq.empty()) continue;
                    const int32_t Lraw = (int32_t)seq.size();
                    pts.clear();
                    pts.reserve(lay.size() * 2);
                    for (auto& lr : lay) {
                        lr.c_beg = std::clamp<int32_t>(lr.c_beg, 0, Lraw);
                        lr.c_end = std::clamp<int32_t>(lr.c_end, lr.c_beg, Lraw);
                        pts.push_back({lr.c_beg, &lr.c_beg});
                        pts.push_back({lr.c_end, &lr.c_end});
                    }
                    std::sort(pts.begin(), pts.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                    size_t pi = 0;
                    int32_t rle_idx = 0;
                    char prev = 0;
                    for (int32_t i = 0; i <= Lraw && pi < pts.size(); ++i) {
                        if (i == Lraw) {
                            int32_t n_rle = (Lraw > 0) ? (rle_idx + 1) : 0;
                            while (pi < pts.size()) { *pts[pi].second = n_rle; ++pi; }
                            break;
                        }
                        char ch = (char)std::toupper((unsigned char)seq[(size_t)i]);
                        if (i == 0) { prev = ch; }
                        else if (ch != prev) { ++rle_idx; prev = ch; }
                        while (pi < pts.size() && pts[pi].first == i) {
                            *pts[pi].second = rle_idx;
                            ++pi;
                        }
                    }
                }
            }

            // Resolve hap1/hap2 references to exact all_contigs indices and free duplicate strings before polishing.
            for (auto& c : asm_out.primary_contigs) std::string().swap(c.seq);
            std::vector<std::pair<Hash128, size_t>> hmap(n_ctg);
            for (size_t i = 0; i < n_ctg; ++i) hmap[i] = {carina_ext::fast_hash_seq128(asm_out.all_contigs[i].seq), i};
            std::sort(hmap.begin(), hmap.end(), [](const auto& a, const auto& b) {
                if (!(a.first == b.first)) return a.first < b.first;
                return a.second < b.second;
            });
            size_t ref_misses = 0;
            std::vector<uint8_t> hap_mask(n_ctg, 0u);
            auto capture_refs = [&](std::vector<carina::v10::ContigRecord>& vec, std::vector<SubsetRef>& dst, bool keep, uint8_t hap_bit) {
                const bool need_lookup = keep || (hap_bit != 0u);
                if (need_lookup) {
                    if (keep) dst.reserve(vec.size());
                    for (auto& c : vec) {
                        Hash128 ch = carina_ext::fast_hash_seq128(c.seq);
                        auto it = std::lower_bound(hmap.begin(), hmap.end(), ch,
                            [](const std::pair<Hash128, size_t>& p, const Hash128& k) { return p.first < k; });
                        bool matched = false;
                        while (it != hmap.end() && it->first == ch) {
                            if (asm_out.all_contigs[it->second].seq == c.seq) {
                                if (hap_bit != 0u && c.dosage == 1) hap_mask[it->second] |= hap_bit;
                                if (keep) dst.push_back({it->second, 0u, std::move(c.name), c.is_circular, c.dosage, c.mean_depth, c.n_templates});
                                matched = true;
                                break;
                            }
                            ++it;
                        }
                        if (!matched) {
                            std::string rc = carina::revcomp(c.seq);
                            Hash128 rh = carina_ext::fast_hash_seq128(rc);
                            auto rit = std::lower_bound(hmap.begin(), hmap.end(), rh,
                                [](const std::pair<Hash128, size_t>& p, const Hash128& k) { return p.first < k; });
                            while (rit != hmap.end() && rit->first == rh) {
                                if (asm_out.all_contigs[rit->second].seq == rc) {
                                    if (hap_bit != 0u && c.dosage == 1) hap_mask[rit->second] |= hap_bit;
                                    if (keep) dst.push_back({rit->second, 1u, std::move(c.name), c.is_circular, c.dosage, c.mean_depth, c.n_templates});
                                    matched = true;
                                    break;
                                }
                                ++rit;
                            }
                        }
                        if (!matched) ++ref_misses;
                    }
                }
                std::vector<carina::v10::ContigRecord>().swap(vec);
            };
            capture_refs(asm_out.hap1_contigs, h1_refs, !out_hap1.empty() || infer_owners, 1u);
            capture_refs(asm_out.hap2_contigs, h2_refs, !out_hap2.empty() || infer_owners, 2u);
            std::vector<std::pair<Hash128, size_t>>().swap(hmap);
            if (ref_misses > 0) {
                std::cerr << "[ERROR] Internal contig-index mapping missed " << ref_misses << " subset contig(s).\n";
                raw_store.close_mapping();
                cleanup_tmp();
                return 2;
            }

            // Reuse the string graph's own evidence-backed dosage=1 haplotype ownership universally
            // (1=hap1, 2=hap2, 0=shared/unassigned/balance-only).
            std::vector<uint8_t> contig_hap(n_ctg, 0u);
            const bool have_conf = (asm_out.all_owner_confident.size() == n_ctg);
            for (size_t i = 0; i < n_ctg; ++i) {
                if (have_conf && asm_out.all_owner_confident[i] == 0u) continue;
                if (hap_mask[i] == 1u) contig_hap[i] = 1u;
                else if (hap_mask[i] == 2u) contig_hap[i] = 2u;
            }
            const auto* lay_ptr = (asm_out.all_layouts.size() == n_ctg) ? &asm_out.all_layouts : nullptr;
            std::vector<uint8_t> contig_flipped;
            carina::v10::polish_contigs(
                asm_out.all_contigs, raw_store, n_threads,
                ext_spec.emp_eps_hpc,
                &contig_hap, lay_ptr, &ovl_res, 0ULL, &contig_flipped
            );
            std::vector<carina::v10::ContigLayout>().swap(asm_out.all_layouts);
            for (auto& p : joins) {
                const int kt = (p.contig < contig_flipped.size()) ? (int)contig_flipped[p.contig] : -1;
                carina::v10::relocate(p, asm_out.all_contigs[p.contig], nullptr, kt);
            }
            carina::v10::list_joins(joins, asm_out.all_contigs, join_rows);
            uint32_t n_changes = 0;
            for (size_t i = 0; !out_primary.empty() && i < asm_out.primary_contigs.size(); ++i) {
                std::vector<carina::v10::WrittenPiece> pieces;
                for (auto& p : asm_out.primary_walks[i]) {
                    const int kt = (p.contig < contig_flipped.size()) ? (int)contig_flipped[p.contig] : -1;
                    carina::v10::relocate(p, asm_out.all_contigs[p.contig], kt);
                }
                asm_out.primary_contigs[i].seq = carina::v10::write_walk(asm_out.primary_walks[i], asm_out.all_contigs, &pieces);
                carina::v10::list_joins(joins, pieces, asm_out.primary_contigs[i].name, n_changes, join_rows);
            }
            auto materialize = [&](const std::vector<SubsetRef>& refs, std::vector<carina::v10::ContigRecord>& dst) {
                dst.clear();
                dst.reserve(refs.size());
                for (const auto& r : refs) {
                    carina::v10::ContigRecord rec;
                    rec.name = r.name;
                    rec.seq = r.is_rc ? carina::revcomp(asm_out.all_contigs[r.all_idx].seq) : asm_out.all_contigs[r.all_idx].seq;
                    rec.is_circular = r.is_circular;
                    rec.dosage = r.dosage;
                    rec.mean_depth = r.mean_depth;
                    rec.n_templates = r.n_templates;
                    rec.source = (int64_t)r.all_idx;
                    rec.turned = r.is_rc != 0u;
                    dst.push_back(std::move(rec));
                }
            };
            terminal_span.flipped = std::move(contig_flipped);
            if (!out_hap1.empty() || infer_owners) materialize(h1_refs, asm_out.hap1_contigs);
            if (!out_hap2.empty() || infer_owners) materialize(h2_refs, asm_out.hap2_contigs);
        }
        raw_store.close_mapping();
        uint64_t hic_contact_edges_stat = !phase_ev.hic_contacts.empty() ? (uint64_t)phase_ev.hic_contacts.size() : phase_ev.n_hic_contact_edges_raw;
        if (!h1_paths.empty() || infer_owners) {
            if (infer_owners || !pre_hook_ran) {
                carina::v10::HicGlobalPhaseStats hgs;
                std::vector<carina::v10::ContigRecord> empty_h1, empty_h2;
                if (!carina::v10::phase_haplotypes_with_hic(
                        h1_paths, h2_paths,
                        infer_owners ? asm_out.hap1_contigs : empty_h1,
                        infer_owners ? asm_out.hap2_contigs : empty_h2,
                        n_threads, &hgs, terminal_span)) {
                    cleanup_tmp();
                    return 2;
                }
                if (infer_owners) {
                    n_h1_out = asm_out.hap1_contigs.size();
                    n_h2_out = asm_out.hap2_contigs.size();
                    if (hgs.n_hic_pairs_mapped > 0u || phase_ev.n_hic_pairs_mapped == 0u) {
                        phase_ev.n_hic_pairs_mapped = hgs.n_hic_pairs_mapped;
                        if (hgs.n_contact_edges > 0u || hic_contact_edges_stat == 0u) {
                            hic_contact_edges_stat = hgs.n_contact_edges;
                        }
                    }
                }
                std::cerr << "[CARINA-HIC-PHASE] (" << std::fixed << std::setprecision(2) << elapsed()
                          << "s): 1n=" << hgs.n_1n_contigs
                          << " allelic=" << hgs.n_allelic_edges
                          << " pairs=" << hgs.n_hic_pairs_mapped
                          << " edges=" << hgs.n_contact_edges
                          << " e_hic=" << std::setprecision(4) << hgs.e_hic_global
                          << " z=" << std::setprecision(2) << hgs.z_score
                          << " comps=" << hgs.n_components_phased
                          << " flipped=" << hgs.n_contigs_flipped
                          << " pass=" << (hgs.signal_passed ? 1 : 0) << "\n";
            }
        }

        // Contacts may have moved contigs to the other haplotype.
        if (!out_hap1.empty()) for (const auto& c : asm_out.hap1_contigs) {
            if (c.source >= 0) carina::v10::list_joins(joins, (size_t)c.source, c.name, c.turned, c.seq.size(), join_rows);
        }
        if (!out_hap2.empty()) for (const auto& c : asm_out.hap2_contigs) {
            if (c.source >= 0) carina::v10::list_joins(joins, (size_t)c.source, c.name, c.turned, c.seq.size(), join_rows);
        }

        // Write FASTA and JSON telemetry with strict I/O error checks
        write_ok = carina::v10::write_fasta_records(out_fa, asm_out.all_contigs);
        if (write_ok && !out_primary.empty()) write_ok = carina::v10::write_fasta_records(out_primary, asm_out.primary_contigs);
        if (write_ok && !out_hap1.empty())    write_ok = carina::v10::write_fasta_records(out_hap1, asm_out.hap1_contigs);
        if (write_ok && !out_hap2.empty())    write_ok = carina::v10::write_fasta_records(out_hap2, asm_out.hap2_contigs);
        if (write_ok && !out_joins.empty())   write_ok = carina::v10::write_unphased_joins(out_joins, join_rows);
        if (!write_ok) {
            std::cerr << "[ERROR] Failed writing output assembly file(s)\n";
            cleanup_tmp();
            return 2;
        }

        double total_s = elapsed();
        if (!out_stats.empty()) {
            std::ofstream sfs(out_stats);
            sfs << std::fixed << std::setprecision(5);
            sfs << "{\n"
                << "  \"mode\": \"external_mem_sharded_wgs\",\n"
                << "  \"trio_mode\": \"" << (trio.active ? "full_trio" : "proband_only") << "\",\n"
                << "  \"regimes_M\": " << raw_mix.M << ",\n"
                << "  \"n_contigs\": " << asm_out.all_contigs.size() << ",\n"
                << "  \"n_primary\": " << n_pri_out << ",\n"
                << "  \"n_hap1\": " << n_h1_out << ",\n"
                << "  \"n_hap2\": " << n_h2_out << ",\n"
                << "  \"n_circular\": " << asm_out.n_circular << ",\n"
                << "  \"n_chimeras_cut\": " << ovl_res.n_chim_cut << ",\n"
                << "  \"n_cross_hap_cut\": " << ovl_res.n_cross_cut << ",\n";
            if (has_ul_hic) {
                sfs << "  \"ul_reads_mapped\": " << phase_ev.n_ul_reads_mapped << ",\n"
                    << "  \"ul_bridge_votes\": " << phase_ev.ul_paths.size() << ",\n"
                    << "  \"hic_pairs_mapped\": " << phase_ev.n_hic_pairs_mapped << ",\n"
                    << "  \"hic_contact_pairs\": " << hic_contact_edges_stat << ",\n";
            }
            sfs << "  \"elapsed_s\": " << total_s << "\n"
                << "}\n";
            sfs.flush();
            if (!sfs.good()) {
                std::cerr << "[ERROR] Failed writing stats JSON: " << out_stats << "\n";
                cleanup_tmp();
                return 2;
            }
        }
        cleanup_tmp();
        std::cerr << "[CARINA-EXT] Done in " << std::setprecision(2) << total_s
                  << "s | contigs=" << asm_out.all_contigs.size()
                  << " pri=" << n_pri_out
                  << " h1=" << n_h1_out
                  << " h2=" << n_h2_out
                  << " circular=" << asm_out.n_circular << "\n";
        return 0;
        }
        }
    }


    if (wants_long_read_output()) return 2;
    // -------------------------------------------------------------------------
    // Branch 2: Long-Read, Trio/Duo Phased & Unlabeled Hybrid Streams
    //   Stage A: Canonical load + Unsupervised EM+BIC Regime Mixture (zero flags)
    //   Stage A2: Optional Exact Trio/Duo Canonical k=31 Hap-Mer Spectrum (0/1/2 parents)
    //   Stage B: 2-Round Haplotype-Aware Read Error Correction (Windowed DAG POA)
    //   Stage C: Containment-First High-Depth Phased String Graph + Trio/Duo Locking
    //   Stage D: Haplotype-Partitioned Windowed DAG POA Contig Polishing + Hap1/Hap2 Output
    // -------------------------------------------------------------------------
    auto raw_reads = load_canonical_reads(fq1, fq2);
    if (raw_reads.empty()) {
        std::ofstream ofs(out_fa);
        if (!out_hap1.empty()) { std::ofstream h1(out_hap1); }
        if (!out_hap2.empty()) { std::ofstream h2(out_hap2); }
        if (!out_gfa.empty()) write_gfa1(out_gfa, {});
        return 0;
    }

    RegimeMixture raw_mix = fit_regime_mixture(raw_reads);
    std::cerr << "[CARINA] Loaded " << raw_reads.size() << " reads in " << std::fixed
              << std::setprecision(2) << elapsed() << "s | EM+BIC regimes M=" << raw_mix.M << "\n";
    for (const auto& rp : raw_mix.regimes) {
        std::cerr << "  Regime " << rp.id << ": n=" << rp.count
                  << " meanL=" << std::setprecision(0) << rp.mean_len
                  << " meanQ=" << std::setprecision(1) << rp.mean_q
                  << " short_geom=" << (rp.is_short ? 1 : 0) << "\n";
    }

    // Stage A2: Exact Trio/Duo Canonical k=31 Hap-Mer Index (when 1 or 2 parents supplied)
    TrioHapmerIndex hapmer_idx = build_trio_hapmer_index(raw_reads, maternal_fq, paternal_fq, n_threads);
    const char* trio_mode_str = "proband_only";
    if (hapmer_idx.mode == TrioMode::FULL_TRIO) trio_mode_str = "full_trio";
    else if (hapmer_idx.mode == TrioMode::DUO_MATERNAL) trio_mode_str = "duo_maternal";
    else if (hapmer_idx.mode == TrioMode::DUO_PATERNAL) trio_mode_str = "duo_paternal";
    if (hapmer_idx.mode != TrioMode::NONE) {
        std::cerr << "[CARINA-TRIO] Mode=" << trio_mode_str
                  << " (" << std::setprecision(2) << elapsed() << "s)"
                  << " | pat_hapmers=" << hapmer_idx.n_pat_hapmers
                  << " mat_hapmers=" << hapmer_idx.n_mat_hapmers
                  << " | pat_thr=[" << hapmer_idx.pat_thr.c_min << "," << hapmer_idx.pat_thr.c_max << "]"
                  << " mat_thr=[" << hapmer_idx.mat_thr.c_min << "," << hapmer_idx.mat_thr.c_max << "]\n";
    }

    // Separate short & long indices strictly by geometric EM regime (is_short = mean_len < 1.8 * randstrobe_span;
    // zero error-rate cutoff!) and log any < 400 bp long-regime fragments below overlap length explicitly.
    std::vector<int> short_idx, long_idx;
    size_t n_below_ovl = 0;
    for (int i = 0; i < (int)raw_reads.size(); ++i) {
        const auto& rp = raw_mix.regimes[raw_reads[i].regime];
        if (rp.is_short) {
            short_idx.push_back(i);
        } else if (raw_reads[i].seq.size() >= 400) {
            long_idx.push_back(i);
        } else {
            ++n_below_ovl;
        }
    }
    if (n_below_ovl > 0) {
        std::cerr << "[CARINA] Skipped " << n_below_ovl
                  << " short fragments (< 400 bp) below long-read overlap length\n";
    }

    // Stage B: 2-Round Haplotype-Aware Windowed POA Read Error Correction on a working copy of ONLY long_idx
    // (Avoids copying millions of short Illumina reads in hybrid inputs, and prunes saturated ultra-deep raw_reads before Stage C!)
    std::vector<RawRead> ec_reads;
    ec_reads.reserve(long_idx.size());
    for (int ri : long_idx) ec_reads.push_back(raw_reads[ri]);
    RegimeMixture ec_mix = raw_mix;
    EcStats ec_st = correct_long_reads_poa(ec_reads, ec_mix, n_threads);
    std::cerr << "[CARINA] Read EC (" << std::setprecision(2) << elapsed() << "s): corrected="
              << ec_st.n_reads_corrected << " poly_r1=" << ec_st.poly_sites_r1 << " poly_r2=" << ec_st.poly_sites_r2 << "\n";

    // Build templates: super-reads from short regimes (if hybrid) + error-corrected long reads
    std::vector<Template> templates;
    std::vector<MateHyperedge> mate_edges;
    double est_ins_mean = 400.0, est_ins_std = 80.0;

    const size_t orig_n_raw = raw_reads.size();
    if (!short_idx.empty()) {
        auto sr = compress_short_reads_sa_lcp(raw_reads, short_idx, raw_mix, n_threads);
        est_ins_mean = sr.est_insert_mean;
        est_ins_std = sr.est_insert_std;
        int short_reg = raw_reads[short_idx[0]].regime;
        for (int idx_s : short_idx) {
            int rg = raw_reads[idx_s].regime;
            if (raw_mix.regimes[rg].eps_base < raw_mix.regimes[short_reg].eps_base) short_reg = rg;
        }
        for (auto& st : sr.super_reads) {
            st.regime = short_reg;
            if (!long_idx.empty() && st.seq.size() >= 400) {
                RawRead pr;
                pr.seq = st.seq;
                pr.regime = short_reg;
                pr.h = st.h;
                pr.flipped_canon = st.flipped_canon;
                raw_reads.push_back(std::move(pr));
            }
            templates.push_back(std::move(st));
        }
        mate_edges = std::move(sr.mate_edges);
    }

    std::vector<int> kept_ec;
    kept_ec.reserve(ec_reads.size());
    for (int k = 0; k < (int)ec_reads.size(); ++k) {
        if (ec_reads[k].seq.size() >= 400) kept_ec.push_back(k);
    }
    // Always compact raw_reads uniformly to retained long reads + appended hybrid Illumina super-reads
    // before Stage C overlaps (zero 50% retention discontinuity; raw <= 300 bp short reads are already compressed)!
    if (!kept_ec.empty()) {
        std::vector<uint8_t> keep_raw(raw_reads.size(), 0);
        for (int k : kept_ec) keep_raw[long_idx[k]] = 1;
        for (size_t i = orig_n_raw; i < raw_reads.size(); ++i) keep_raw[i] = 1;
        std::vector<RawRead> pruned_raw;
        pruned_raw.reserve((raw_reads.size() - orig_n_raw) + kept_ec.size());
        for (size_t i = 0; i < raw_reads.size(); ++i) {
            if (keep_raw[i]) pruned_raw.push_back(std::move(raw_reads[i]));
        }
        raw_reads.swap(pruned_raw);
    }
    size_t base_id = templates.size();
    templates.resize(base_id + kept_ec.size());
    #pragma omp parallel for num_threads(n_threads) schedule(static)
    for (int j = 0; j < (int)kept_ec.size(); ++j) {
        int k = kept_ec[j];
        Template tm;
        tm.seq = std::move(ec_reads[k].seq);
        tm.rle = rle_encode(tm.seq);
        tm.regime = ec_reads[k].regime;
        tm.err_rate = std::min(ec_mix.regimes[tm.regime].eps_base, 0.005);
        tm.rle_err_rate = std::min(ec_mix.regimes[tm.regime].eps_rle, 0.004);
        tm.hp_sigma = ec_mix.regimes[tm.regime].hp_sigma;
        tm.weight = 1.0;
        tm.support_reads = 1;
        tm.is_superread = false;
        tm.flipped_canon = ec_reads[k].flipped_canon;
        tm.h = ec_reads[k].h;
        templates[base_id + j] = std::move(tm);
    }
    ec_reads.clear();
    ec_reads.shrink_to_fit();
    for (int i = 0; i < (int)templates.size(); ++i) templates[i].id = i;

    // Stage C: Containment-First High-Depth Phased String Graph + Trio/Duo Hap-Mer Cross-Cutting
    auto [overlaps, phase] = carina_v02::discover_contained_overlaps_and_phase(templates, ec_mix, n_threads, 70);
    int n_trio_cuts = 0;
    std::vector<double> template_hap_llr;
    if (hapmer_idx.mode != TrioMode::NONE) {
        template_hap_llr = apply_trio_hapmer_phasing(templates, overlaps, phase, hapmer_idx, n_threads, n_trio_cuts);
        std::cerr << "[CARINA-TRIO] Applied hap-mer edge phasing: extra_cross_hap_cuts=" << n_trio_cuts << "\n";
    }

    std::array<int, 8> kh = {0};
    for (int k : phase.k_loc) if (k >= 1 && k < 8) kh[k]++;
    std::cerr << "[CARINA] Contained-Overlaps & Phasing (" << std::setprecision(2) << elapsed()
              << "s): ovls=" << overlaps.size()
              << " cross_cut=" << phase.n_cross_hap_cut
              << " chim=" << phase.n_chimeras_cut
              << " K=[1:" << kh[1] << ",2:" << kh[2] << ",3:" << kh[3] << ",4:" << kh[4] << "]\n";

    carina_v02::PhasedGraphOptions gopts;
    gopts.n_threads = n_threads;
    gopts.seed_sat_cap = 70;
    auto [contigs, gstats] = carina_v02::assemble_phased_string_graph(
        templates, overlaps, phase, mate_edges, est_ins_mean, est_ins_std, gopts,
        template_hap_llr.empty() ? nullptr : &template_hap_llr);

    std::cerr << "[CARINA] Phased String Graph (" << std::setprecision(2) << elapsed()
              << "s): active=" << gstats.n_active_templates
              << " non_cont=" << gstats.n_non_contained
              << " ctgs=" << gstats.n_final_contigs
              << " circ=" << gstats.n_circular << "\n";

    overlaps.clear(); overlaps.shrink_to_fit();
    templates.clear(); templates.shrink_to_fit();

    // Stage D: Haplotype-Partitioned Windowed DAG POA Contig Polishing using original raw_reads
    if (!contigs.empty()) {
        PolishPoaStats pst = polish_contigs_poa(contigs, raw_reads, raw_mix, n_threads, 2);
        std::cerr << "[CARINA] Windowed POA Polish (" << std::setprecision(2) << elapsed()
                  << "s): windows=" << pst.windows_polished << " changed=" << pst.bases_changed << "\n";
    }

    // Write deterministic combined FASTA & GFA v1.0
    write_contigs_fasta(out_fa, contigs);
    if (!out_gfa.empty()) write_gfa1(out_gfa, contigs);

    // Optional diploid haplotype-partitioned FASTAs (hap1 = paternal/H1, hap2 = maternal/H2)
    DiploidPartition dip;
    if (!out_hap1.empty() || !out_hap2.empty()) {
        dip = partition_diploid_haplotypes(contigs, hapmer_idx);
        if (!out_hap1.empty()) write_contigs_fasta(out_hap1, dip.hap1);
        if (!out_hap2.empty()) write_contigs_fasta(out_hap2, dip.hap2);
        std::cerr << "[CARINA] Diploid partition: hap1_ctgs=" << dip.hap1.size()
                  << " hap2_ctgs=" << dip.hap2.size()
                  << " (pat=" << dip.n_pat_assigned << ", mat=" << dip.n_mat_assigned
                  << ", hom_shared=" << dip.n_hom_shared << ")\n";
    }

    int final_circ = 0;
    for (const auto& c : contigs) if (c.is_circular) ++final_circ;
    double total_s = elapsed();
    if (!out_stats.empty()) {
        std::ofstream sfs(out_stats);
        sfs << std::fixed << std::setprecision(5);
        sfs << "{\n"
            << "  \"mode\": \"unified_ec_phased_graph_poa\",\n"
            << "  \"trio_mode\": \"" << trio_mode_str << "\",\n"
            << "  \"pat_hapmers\": " << hapmer_idx.n_pat_hapmers << ",\n"
            << "  \"mat_hapmers\": " << hapmer_idx.n_mat_hapmers << ",\n"
            << "  \"trio_cross_hap_cuts\": " << n_trio_cuts << ",\n"
            << "  \"hap1_contigs\": " << dip.hap1.size() << ",\n"
            << "  \"hap2_contigs\": " << dip.hap2.size() << ",\n"
            << "  \"hom_shared_contigs\": " << dip.n_hom_shared << ",\n"
            << "  \"regimes_M\": " << raw_mix.M << ",\n"
            << "  \"n_contigs\": " << contigs.size() << ",\n"
            << "  \"n_circular\": " << final_circ << ",\n"
            << "  \"n_chimeras_cut\": " << phase.n_chimeras_cut << ",\n"
            << "  \"elapsed_s\": " << total_s << ",\n"
            << "  \"regimes\": [\n";
        for (int m = 0; m < (int)raw_mix.regimes.size(); ++m) {
            const auto& rp = raw_mix.regimes[m];
            sfs << "    {\"id\": " << rp.id << ", \"count\": " << rp.count
                << ", \"mean_len\": " << std::setprecision(1) << rp.mean_len
                << ", \"mean_q\": " << rp.mean_q
                << ", \"eps_rle\": " << std::setprecision(5) << rp.eps_rle
                << ", \"phi_bb\": " << rp.phi_bb << "}"
                << (m + 1 < (int)raw_mix.regimes.size() ? "," : "") << "\n";
        }
        sfs << "  ]\n}\n";
    }
    std::cerr << "[CARINA] Done in " << std::setprecision(2) << total_s
              << "s | contigs=" << contigs.size() << " circular=" << final_circ << "\n";
    return 0;
}
