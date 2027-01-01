#include "carina/allelic_contigs.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/carina_short_multik.hpp"
#include "carina/common.hpp"
#include "carina/v10/hpc_seed.hpp"
#include "carina/v10/kmer_spectrum.hpp"
#include "carina/v10/hap_ec.hpp"
#include "carina/v10/ovl_graph.hpp"
#include "carina/v10/string_graph.hpp"
#include "carina/v10/polish.hpp"
#include "carina/v10/gfa_io.hpp"
#include "carina/v10/checkpoint.hpp"
#include <unordered_set>
#include "carina/v10/ul_hic_hooks.hpp"
#include "carina/v10/unphased_joins.hpp"
#include "carina/v10/read_choice.hpp"
#include "carina/v10/read_sources.hpp"

#include <cerrno>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <limits>
#include <optional>
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

using namespace carina;


// Makes `dir` if needed and proves that a file can be made in it: create_directories() alone is content with a
// directory that is there and read-only.
static bool ensure_writable_dir(const std::string& dir) {
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    if (ec || !std::filesystem::is_directory(dir, ec) || ec) {
        std::cerr << "[ERROR] Failed creating directory " << dir << (ec ? ": " + ec.message() : std::string()) << "\n";
        return false;
    }
    const std::string probe = dir + "/.carina_write_probe_" + std::to_string((long)::getpid());
    const int fd = ::open(probe.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0600);
    if (fd < 0) {
        std::cerr << "[ERROR] Directory " << dir << " is not writable: " << std::strerror(errno) << "\n";
        return false;
    }
    const bool closed = ::close(fd) == 0;
    const bool removed = ::unlink(probe.c_str()) == 0;
    if (!closed || !removed) std::cerr << "[ERROR] Directory " << dir << " is not writable: " << std::strerror(errno) << "\n";
    return closed && removed;
}

// A writable --haplotypes-dir without the hap<number>.fa[.gz] of an earlier run, whose ploidy may have been higher.
// Nothing else in it is touched.
static bool prepare_haplotypes_dir(const std::string& dir) {
    if (!ensure_writable_dir(dir)) return false;
    auto is_haplotype_file = [](const std::string& name) {
        if (name.rfind("hap", 0) != 0) return false;
        const size_t end = name.find_first_not_of("0123456789", 3);
        return end != std::string::npos && end > 3 && (name.compare(end, std::string::npos, ".fa") == 0 || name.compare(end, std::string::npos, ".fa.gz") == 0);
    };
    std::error_code ec;
    std::vector<std::filesystem::path> stale;
    for (std::filesystem::directory_iterator it(dir, ec), last; !ec && it != last; it.increment(ec)) {
        std::error_code type_ec;
        const auto type = it->symlink_status(type_ec).type();
        if ((type == std::filesystem::file_type::regular || type == std::filesystem::file_type::symlink) && is_haplotype_file(it->path().filename().string())) stale.push_back(it->path());
    }
    for (const auto& file : stale) if (!ec) std::filesystem::remove(file, ec);
    if (ec) std::cerr << "[ERROR] Failed clearing earlier haplotypes from " << dir << ": " << ec.message() << "\n";
    return !ec;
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
    bool ok = false, has_long = false;
    size_t n_seen = 0;
};

// Looks into a file up to its first read of so many bases.
static PeekFileResult peek_seq_file(const std::string& path, size_t long_enough) {
    PeekFileResult res;
    res.ok = carina_ext::visit_reads(path, [&](std::string&& s, std::string&&) {
        ++res.n_seen;
        res.has_long = s.size() >= long_enough;
        return !res.has_long;
    });
    return res;
}

// How much of some reads contigs hold: of one in 256 of the 31-mers of the reads, how many are in the contigs.
struct HeldWords {
    static constexpr int kWord = 31;
    std::vector<uint64_t> in_contigs;

    template <class Contigs, class Sequence>
    HeldWords(const Contigs& contigs, const Sequence& sequence, [[maybe_unused]] int n_threads) {
        #pragma omp parallel num_threads(n_threads)
        {
            std::vector<uint64_t> mine;
            #pragma omp for schedule(dynamic, 1) nowait
            for (size_t i = 0; i < contigs.size(); ++i) carina_ext::TrioYakFilter::sample_words(sequence(contigs[i]), kWord, [&](uint64_t x) { mine.push_back(x); });
            #pragma omp critical(carina_held_words)
            in_contigs.insert(in_contigs.end(), mine.begin(), mine.end());
        }
        std::sort(in_contigs.begin(), in_contigs.end());
        in_contigs.erase(std::unique(in_contigs.begin(), in_contigs.end()), in_contigs.end());
    }
    struct Count { uint64_t held = 0, all = 0; };
    Count of(const carina_ext::PackedReadStore& reads, [[maybe_unused]] int n_threads) const {
        uint64_t held = 0, all = 0;
        #pragma omp parallel num_threads(n_threads) reduction(+ : held, all)
        {
            std::string s;
            #pragma omp for schedule(dynamic, 128)
            for (uint32_t r = 0; r < (uint32_t)reads.size(); ++r) {
                reads.decode_seq(r, s);
                carina_ext::TrioYakFilter::sample_words(s, kWord, [&](uint64_t x) { ++all; held += std::binary_search(in_contigs.begin(), in_contigs.end(), x); });
            }
        }
        return {held, all};
    }
};

// Files and directories to be gone when the program ends, however it ends.
struct Scratch {
    static inline std::vector<std::string> paths;
    static void remove() noexcept {
        std::error_code ec;
        for (const auto& p : paths) std::filesystem::remove_all(p, ec);
        paths.clear();
    }
    ~Scratch() { remove(); }
};

// A pipe can be read once, but inputs are looked into before they are read: puts what comes out of it into a file in `directory`, or
// where temporary files are kept, and has `path` name that. False if this fails.
static bool is_pipe(const std::string& path) {
    struct stat st{};
    return ::stat(path.c_str(), &st) == 0 && (S_ISFIFO(st.st_mode) || S_ISCHR(st.st_mode));
}
static bool spool_pipe(std::string& path, const std::string& directory) {
    if (!is_pipe(path)) return true;
    std::error_code ec;
    std::filesystem::path base = directory;
    if (!directory.empty()) std::filesystem::create_directories(base, ec);
    else if (base = std::filesystem::temp_directory_path(ec); ec || base.empty()) base = "/tmp";
    std::string file = (base / "carina_fifo.XXXXXX").string();
    const int ofd = ::mkstemp(file.data());
    if (ofd < 0) return false;
    Scratch::paths.push_back(file);
    const int ifd = ::open(path.c_str(), O_RDONLY);
    if (ifd < 0) { ::close(ofd); return false; }
    std::vector<char> buf(1u << 20);
    bool ok = true;
    while (ok) {
        const ssize_t nr = ::read(ifd, buf.data(), buf.size());
        if (nr < 0 && errno == EINTR) continue;
        ok = nr >= 0;
        if (nr <= 0) break;
        for (size_t off = 0; ok && off < (size_t)nr; ) {
            const ssize_t nw = ::write(ofd, buf.data() + off, (size_t)nr - off);
            if (nw > 0) off += (size_t)nw;
            else ok = nw < 0 && errno == EINTR;
        }
    }
    ::close(ifd);
    if (::close(ofd) != 0 || !ok) return false;
    path = file;
    return true;
}

static void print_usage(std::ostream& os) {
    os << "Usage: carina_core --reads <fq1[.gz|.bam]> [--reads2 <fq2[.gz]>] "
          "[--maternal <mat.fq.gz|.bam>] [--paternal <pat.fq.gz|.bam>] "
          "[--hap1-yak <pat.yak> --hap2-yak <mat.yak>] "
          "[--ul <ul.fq.gz>] [--h1 <hic_r1.fq.gz> --h2 <hic_r2.fq.gz>] "
          "--out <out.fa[.gz]|-> [--primary <pri.fa[.gz]>] "
          "[--out-hap1|--hap1 <h1.fa[.gz]>] [--out-hap2|--hap2 <h2.fa[.gz]>] "
          "[--haplotypes-dir <dir>] [--checkpoint-dir <dir>] "
          "[--gfa <out.gfa[.gz]>] [--gfa-noseq <out.noseq.gfa[.gz]>] "
          "[--gfa-hap1 <h1.gfa[.gz]>] [--gfa-hap2 <h2.gfa[.gz]>] "
          "[--unphased-joins <out.bed>] [--stats <out.json>] [--tmp-dir <dir>] "
          "[--external-mem] [--threads N] [--help]\n";
}

// The contigs of the short-read engine, as two haplotype sets: FASTA and GFA, as far as these are wanted.
static bool write_short_haplotypes(const std::vector<carina::v10::ContigRecord>& contigs, const std::array<std::string, 2>& fasta, const std::array<std::string, 2>& gfa) {
    if (fasta[0].empty() && fasta[1].empty() && gfa[0].empty() && gfa[1].empty()) return true;
    const auto sets = split_alleles(contigs);
    for (size_t h = 0; h < 2; ++h) {
        std::vector<carina::v10::GfaSeg> segments;
        std::vector<carina::v10::GfaLink> links;
        for (const auto& c : sets[h]) {
            segments.push_back({c.name, c.seq, (float)c.mean_depth, 1, (int8_t)(h + 1)});
            if (c.is_circular) links.push_back({c.name, '+', c.name, '+', 0});
        }
        const bool sequences = fasta[h].empty() || carina::v10::write_fasta_records(fasta[h], sets[h]);
        if (sequences && (gfa[h].empty() || carina::v10::write_gfa1(gfa[h], segments, links))) continue;
        std::cerr << "[ERROR] Failed writing " << (sequences ? gfa[h] : fasta[h]) << "\n";
        return false;
    }
    return true;
}

static bool read_contigs(const std::string& path, std::vector<carina::v10::ContigRecord>& contigs, const std::vector<double>& depths) {
    return carina_ext::visit_reads(path, [&](std::string&& s, std::string&&) {
        const size_t i = contigs.size();
        contigs.push_back({"ctg_" + std::to_string(i + 1), std::move(s)});
        if (i < depths.size()) contigs.back().mean_depth = depths[i];
        return true;
    });
}

static int run(int argc, char** argv) {
    const Scratch scratch; // outlives all that writes to it
    std::vector<std::string> fq1_list, fq2_list;
    std::vector<std::string> ul_list, h1_list, h2_list;
    std::string out_fa, out_gfa, out_gfa_noseq, out_gfa_hap1, out_gfa_hap2, out_stats;
#if defined(__GLIBC__)
    mallopt(M_MMAP_THRESHOLD, 4 * 1024 * 1024);
#endif
    std::string maternal_fq, paternal_fq, out_hap1, out_hap2, out_haps_dir, out_primary, out_joins;
    std::string hap1_yak, hap2_yak, tmp_dir, ckpt_dir;
    bool force_ext_mem = false;
    int n_threads = std::max(1, omp_get_max_threads());

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--help" || a == "-h") {
            print_usage(std::cout);
            return 0;
        }
        if ((a == "--reads" || a == "-1") && i + 1 < argc) fq1_list.push_back(argv[++i]);
        else if ((a == "--reads2" || a == "-2") && i + 1 < argc) fq2_list.push_back(argv[++i]);
        else if ((a == "--out" || a == "-o") && i + 1 < argc) out_fa = argv[++i];
        else if (a == "--gfa" && i + 1 < argc) out_gfa = argv[++i];
        else if (a == "--gfa-noseq" && i + 1 < argc) out_gfa_noseq = argv[++i];
        else if (a == "--gfa-hap1" && i + 1 < argc) out_gfa_hap1 = argv[++i];
        else if (a == "--gfa-hap2" && i + 1 < argc) out_gfa_hap2 = argv[++i];
        else if (a == "--checkpoint-dir" && i + 1 < argc) ckpt_dir = argv[++i];
        else if (a == "--stats" && i + 1 < argc) out_stats = argv[++i];
        else if (a == "--maternal" && i + 1 < argc) maternal_fq = argv[++i];
        else if (a == "--paternal" && i + 1 < argc) paternal_fq = argv[++i];
        else if ((a == "--out-hap1" || a == "--hap1") && i + 1 < argc) out_hap1 = argv[++i];
        else if ((a == "--out-hap2" || a == "--hap2") && i + 1 < argc) out_hap2 = argv[++i];
        else if (a == "--haplotypes-dir" && i + 1 < argc) out_haps_dir = argv[++i];
        else if (a == "--primary" && i + 1 < argc) out_primary = argv[++i];
        else if (a == "--unphased-joins" && i + 1 < argc) out_joins = argv[++i];
        else if (a == "--hap1-yak" && i + 1 < argc) hap1_yak = argv[++i];
        else if (a == "--hap2-yak" && i + 1 < argc) hap2_yak = argv[++i];
        else if (a == "--ul" && i + 1 < argc) ul_list.push_back(argv[++i]);
        else if (a == "--h1" && i + 1 < argc) h1_list.push_back(argv[++i]);
        else if (a == "--h2" && i + 1 < argc) h2_list.push_back(argv[++i]);
        else if (a == "--tmp-dir" && i + 1 < argc) tmp_dir = argv[++i];
        else if (a == "--external-mem") force_ext_mem = true;
        else if ((a == "--threads" || a == "-t") && i + 1 < argc) {
            const char* raw_t = argv[++i];
            char* end_t = nullptr;
            errno = 0;
            long v = std::strtol(raw_t, &end_t, 10);
            if (errno != 0 || end_t == raw_t || *end_t != '\0' || v < 1 || v > std::numeric_limits<int>::max()) {
                std::cerr << "[ERROR] Invalid --threads value (must be an integer >= 1): " << raw_t << "\n";
                return 2;
            }
            n_threads = (int)v;
        }
        else {
            std::cerr << "[ERROR] Unknown argument: " << a << "\n";
            return 2;
        }
    }
    auto read_paths = split_read_paths(fq1_list);
    auto read2_paths = split_read_paths(fq2_list);
    if (read_paths.empty() || out_fa.empty()) {
        print_usage(std::cerr);
        return 2;
    }
    {
        auto check_out_file = [](const std::string& p, const char* flag) -> bool {
            if (p.empty() || p == "-") return true;
            std::error_code ec;
            if (std::filesystem::is_directory(p, ec) && !ec) {
                std::cerr << "[ERROR] Output path for " << flag << " is an existing directory: " << p << "\n";
                return false;
            }
            return true;
        };
        if (!check_out_file(out_fa, "--out") ||
            !check_out_file(out_primary, "--primary") ||
            !check_out_file(out_hap1, "--out-hap1") ||
            !check_out_file(out_hap2, "--out-hap2") ||
            !check_out_file(out_gfa, "--gfa") ||
            !check_out_file(out_gfa_noseq, "--gfa-noseq") ||
            !check_out_file(out_gfa_hap1, "--gfa-hap1") ||
            !check_out_file(out_gfa_hap2, "--gfa-hap2") ||
            !check_out_file(out_joins, "--unphased-joins") ||
            !check_out_file(out_stats, "--stats")) {
            return 2;
        }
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
    {
        std::vector<std::string*> kept{&maternal_fq, &paternal_fq, &hap1_yak, &hap2_yak}, all; // what a checkpoint would depend on
        for (auto* paths : {&read_paths, &read2_paths}) for (auto& p : *paths) kept.push_back(&p);
        if (!ckpt_dir.empty() && std::any_of(kept.begin(), kept.end(), [](const std::string* p) { return is_pipe(*p); })) {
            std::cerr << "[CARINA-CKPT] Input from a pipe cannot be recognized in another run: nothing is saved to, or resumed from, " << ckpt_dir << "\n";
            ckpt_dir.clear();
        }
        all = kept;
        for (auto* paths : {&ul_paths, &h1_paths, &h2_paths}) for (auto& p : *paths) all.push_back(&p);
        for (std::string* p : all) if (!spool_pipe(*p, tmp_dir)) {
            std::cerr << "[ERROR] Failed spooling stream input: " << *p << "\n";
            return 2;
        }
    }
    if (!hap1_yak.empty() && !carina_ext::TrioYakFilter::validate_yak_headers(hap1_yak, hap2_yak)) {
        return 2;
    }
    auto validate_ul_hic_headers = [&]() -> bool {
        auto check_one = [&](const std::string& rp, const char* label) -> bool {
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
        if (!maternal_fq.empty() && !check_one(maternal_fq, "--maternal")) return false;
        if (!paternal_fq.empty() && !check_one(paternal_fq, "--paternal")) return false;
        return true;
    };

    omp_set_num_threads(n_threads);
    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };

    // 0. Validate incompatible CLI option combinations before streaming peek
    const bool has_raw_parents = (!maternal_fq.empty() || !paternal_fq.empty());
    if (has_raw_parents && !hap1_yak.empty()) {
        std::cerr << "[ERROR] Give the parents once: as reads (--maternal/--paternal) or as k-mer tables (--hap1-yak/--hap2-yak).\n";
        return 2;
    }
    auto wants_long_read_output = [&]() { // files that only the long-read engine writes
        const char* option = !out_primary.empty() ? "--primary" : !out_joins.empty() ? "--unphased-joins" : !out_haps_dir.empty() ? "--haplotypes-dir" : nullptr;
        if (option) std::cerr << "[ERROR] " << option << " requires long reads (>= 605 bp).\n";
        return option != nullptr;
    };

    auto write_nothing = [&]() { // every file that was asked for, without a contig
        bool ok = out_haps_dir.empty() || prepare_haplotypes_dir(out_haps_dir);
        auto each = [&ok](std::initializer_list<const std::string*> files, const auto& write) {
            for (const auto* file : files) if (!file->empty() && !write(*file)) {
                std::cerr << "[ERROR] Failed writing " << *file << "\n";
                ok = false;
            }
        };
        each({&out_fa, &out_primary, &out_hap1, &out_hap2}, [](const std::string& f) { return carina::v10::write_fasta_records(f, {}); });
        each({&out_gfa, &out_gfa_noseq, &out_gfa_hap1, &out_gfa_hap2}, [](const std::string& f) { return carina::v10::write_gfa1(f, {}, {}); });
        each({&out_joins}, [](const std::string& f) { return std::ofstream(f).good(); });
        each({&out_stats}, [](const std::string& f) {
            std::ofstream out(f);
            out << "{\n  \"mode\": \"empty\",\n  \"inferred_ploidy\": 0,\n  \"regimes_M\": 0,\n  \"n_contigs\": 0,\n  \"n_circular\": 0,\n  \"elapsed_s\": 0.0\n}\n";
            return out.flush().good();
        });
        return ok;
    };

    // 1. Fast O(1)-RAM streaming geometric span & quality peek across ALL input files
    //    (supports FASTQ/FASTA/.gz and native BGZF BAM/uBAM with record-geometry validation)
    constexpr size_t GEOM_SPAN_BP = carina_ext::kLongRead;
    bool all_short_geom = true, input_is_bam = false;
    size_t peek_count = 0;

    for (const auto& rp : read_paths) {
        PeekFileResult pr = peek_seq_file(rp, GEOM_SPAN_BP);
        if (!pr.ok) {
            std::cerr << "[ERROR] Cannot open or corrupt/truncated input: " << rp << "\n";
            return 2;
        }
        peek_count += pr.n_seen;
        all_short_geom = all_short_geom && !pr.has_long;
        input_is_bam = input_is_bam || is_bam_file(rp);
    }
    if (!read2_paths.empty()) {
        size_t second_mates = 0;
        for (const auto& rp : read2_paths) {
            PeekFileResult pr2 = peek_seq_file(rp, GEOM_SPAN_BP);
            if (!pr2.ok) {
                std::cerr << "[ERROR] Cannot open or corrupt/truncated paired-end input: " << rp << "\n";
                return 2;
            }
            second_mates += pr2.n_seen;
            all_short_geom = all_short_geom && !pr2.has_long;
        }
        if ((peek_count == 0) != (second_mates == 0)) {
            std::cerr << "[ERROR] Paired-end input mismatch: one of --reads / --reads2 is empty "
                         "while the other is non-empty.\n";
            return 2;
        }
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
        return write_nothing() ? 0 : 2;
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
        if (!read2_paths.empty() && read2_paths.size() != read_paths.size()) {
            std::cerr << "[ERROR] Short-read paired-end lane mismatch: " << read_paths.size() << " R1 files vs " << read2_paths.size() << " R2 files.\n";
            return 2;
        }
        if (wants_long_read_output()) return 2;
        std::vector<double> depths;
        const bool want_short_haps = !out_hap1.empty() || !out_hap2.empty() || !out_gfa_hap1.empty() || !out_gfa_hap2.empty();
        const bool per_haplotype = !out_gfa_hap1.empty() || !out_gfa_hap2.empty();
        const bool sr_stdout = (out_fa == "-" || out_fa == "/dev/stdout");
        std::string sr_out = out_fa;
        if (sr_stdout && want_short_haps) {
            std::error_code ec;
            std::filesystem::path base = tmp_dir;
            if (!tmp_dir.empty()) {
                std::filesystem::create_directories(base, ec);
                if (ec) {
                    std::cerr << "[ERROR] Cannot create temporary directory: " << tmp_dir << "\n";
                    return 2;
                }
            } else if (base = std::filesystem::temp_directory_path(ec); ec || base.empty()) {
                base = "/tmp";
            }
            sr_out = (base / "carina_short_stdout.XXXXXX").string();
            const int sfd = ::mkstemp(sr_out.data());
            if (sfd < 0) {
                std::cerr << "[ERROR] Cannot create temporary stdout spool file in: " << base.string() << "\n";
                return 2;
            }
            ::close(sfd);
            Scratch::paths.push_back(sr_out);
        }
        int rc = carina_short::assemble_short_multik_multi(read_paths, read2_paths, sr_out, out_gfa, out_stats, n_threads, out_gfa_noseq, per_haplotype ? &depths : nullptr);
        if (rc == 0 && want_short_haps) {
            std::vector<carina::v10::ContigRecord> contigs;
            if (!read_contigs(sr_out, contigs, depths) || !write_short_haplotypes(contigs, {out_hap1, out_hap2}, {out_gfa_hap1, out_gfa_hap2})) {
                if (sr_stdout) std::remove(sr_out.c_str());
                return 2;
            }
        }
        if (sr_stdout && want_short_haps) {
            if (rc == 0) {
                std::ifstream fin(sr_out, std::ios::binary);
                if (!fin) { std::remove(sr_out.c_str()); return 2; }
                if (fin.peek() != std::ifstream::traits_type::eof()) std::cout << fin.rdbuf();
                std::cout.flush();
                if (!std::cout.good()) rc = 2;
            }
            std::remove(sr_out.c_str());
        }
        return rc;
    }

    // Upfront header validation for ONT-UL / Hi-C / raw parental reads (fails fast before EC on missing/corrupt files).
    carina::v10::PhaseEvidence phase_ev;
    if (has_ul_hic || has_raw_parents) {
        if (!validate_ul_hic_headers()) {
            return 2;
        }
    }

    // -------------------------------------------------------------------------
    // Branch 2: Long Reads of Any Kind, With or Without Short Ones, on Disk
    // -------------------------------------------------------------------------
    // The files of second mates belong to the last ones of the others, lane by lane.
    if (read2_paths.size() > read_paths.size()) {
        std::cerr << "[ERROR] Paired-end lane mismatch: " << read2_paths.size() << " --reads2 files, but only " << read_paths.size() << " --reads files.\n";
        return 2;
    }
    const std::vector<std::string> first_mates = read_paths;
    const size_t unpaired = first_mates.size() - read2_paths.size();
    read_paths.insert(read_paths.end(), read2_paths.begin(), read2_paths.end());
    {
        bool created_tmp = false;
        bool tmp_already_created = false;
        if (tmp_dir.empty()) {
            if (out_fa == "-" || out_fa.rfind("/dev/", 0) == 0) {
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
        if (created_tmp) Scratch::paths.push_back(tmp_dir);
        auto cleanup_tmp = [] { Scratch::remove(); };

        const bool use_ckpt = !ckpt_dir.empty();
        if (use_ckpt) {
            std::error_code ck_ec;
            std::filesystem::create_directories(ckpt_dir, ck_ec);
            if (ck_ec) {
                std::cerr << "[ERROR] Cannot create checkpoint directory: " << ckpt_dir << "\n";
                cleanup_tmp();
                return 2;
            }
        }
        const std::string store_dir = use_ckpt ? ckpt_dir : tmp_dir;
        uint64_t read_fp = use_ckpt ? carina::v10::CkptIO::fingerprint_files(read_paths) : 0ULL;
        if (read_fp != 0ULL) read_fp = carina::v10::CkptIO::fnv1a_mix(read_fp, &unpaired, sizeof(unpaired)); // which of them are mates
        uint64_t trio_fp = 1ULL;
        if (use_ckpt) {
            std::vector<std::string> tf_files;
            if (!hap1_yak.empty()) { tf_files.push_back(hap1_yak); tf_files.push_back(hap2_yak); }
            if (!maternal_fq.empty()) tf_files.push_back(maternal_fq);
            if (!paternal_fq.empty()) tf_files.push_back(paternal_fq);
            trio_fp = tf_files.empty() ? 1ULL : carina::v10::CkptIO::fingerprint_files(tf_files);
            const std::array<bool, 3> given{!hap1_yak.empty(), !maternal_fq.empty(), !paternal_fq.empty()}; // whose they are
            if (trio_fp > 1ULL) trio_fp = carina::v10::CkptIO::fnv1a_mix(trio_fp, given.data(), sizeof(given));
        }
        // Reads are corrected and compared with what the parents tell of them: both stages depend on both.
        const uint64_t ckpt_fp = (use_ckpt && read_fp != 0ULL && trio_fp != 0ULL)
            ? carina::v10::CkptIO::fnv1a_mix(read_fp, &trio_fp, sizeof(trio_fp))
            : 0ULL;

        carina_ext::PackedReadStore raw_store, short_store, ec_store;
        carina::v10::HpcSpectrum ext_spec;
        carina::v10::EcStats ec_st;
        std::array<uint64_t, 2> long_reads{0, 0}, short_reads{0, 0};
        bool resumed_ec = false;
        if (use_ckpt && ckpt_fp != 0ULL) {
            resumed_ec = carina::v10::CkptIO::load_ec(ckpt_dir, ckpt_fp, long_reads, short_reads, ext_spec, ec_st, raw_store, ec_store, short_store);
            if (resumed_ec) {
                std::cerr << "[CARINA-CKPT] Resumed Stage B (EC) from " << ckpt_dir
                          << " (" << raw_store.size() << " long reads, eps_hpc=" << std::fixed << std::setprecision(4) << ec_st.emp_eps_hpc << ")\n";
            }
        }
        if (!resumed_ec) {
            std::vector<size_t> in_file;
            bool loaded = carina_ext::load_reads(read_paths, store_dir, raw_store, short_store, n_threads, &in_file);
            for (size_t lane = 0; loaded && lane < read2_paths.size(); ++lane) {
                const size_t ours = in_file[unpaired + lane], theirs = in_file[first_mates.size() + lane];
                if (ours == theirs) continue;
                std::cerr << "[ERROR] Paired-end input mismatch: " << ours << " reads in " << first_mates[unpaired + lane] << ", " << theirs << " in " << read2_paths[lane] << "\n";
                loaded = false;
            }
            if (!loaded) {
                raw_store.close_mapping();
                short_store.close_mapping();
                cleanup_tmp();
                return 2;
            }
            if (use_ckpt) {
                raw_store.set_remove_on_destroy(false);
                short_store.set_remove_on_destroy(false);
            }
        }
        // A few long reads among many short ones do not make a genome: one of 605 bases is enough to be here. Where the contigs of the
        // long reads do not hold most of the short ones, these are assembled as well, by themselves, and whichever contigs hold more of
        // all the reads are the result. Nothing: the contigs of the long reads are; otherwise the exit code.
        auto short_reads_instead = [&](const std::vector<carina::v10::ContigRecord>& contigs) -> std::optional<int> {
            if (short_store.empty()) return {};
            const HeldWords by_long(contigs, [](const auto& c) -> const std::string& { return c.seq; }, n_threads);
            const HeldWords::Count held = by_long.of(short_store, n_threads);
            if (2 * held.held >= held.all) return {};
            const std::string fa = tmp_dir + (carina::v10::has_gz_suffix(out_fa) ? "/short.fa.gz" : "/short.fa"),
                              gfa = out_gfa.empty() ? "" : tmp_dir + (carina::v10::has_gz_suffix(out_gfa) ? "/short.gfa.gz" : "/short.gfa"),
                              gfa_noseq = out_gfa_noseq.empty() ? "" : tmp_dir + (carina::v10::has_gz_suffix(out_gfa_noseq) ? "/short.noseq.gfa.gz" : "/short.noseq.gfa"),
                              stats = out_stats.empty() ? "" : tmp_dir + "/short.json";
            struct Remove {
                std::array<std::string, 4> files;
                ~Remove() { std::error_code ec; for (const auto& f : files) if (!f.empty()) std::filesystem::remove(f, ec); }
            } const at_end{{fa, gfa, gfa_noseq, stats}};
            std::vector<carina::v10::ContigRecord> others;
            std::vector<double> depths;
            if (carina_short::assemble_short_part(first_mates, read2_paths, carina_ext::kLongRead, fa, gfa, stats, n_threads, gfa_noseq, !out_gfa_hap1.empty() || !out_gfa_hap2.empty() ? &depths : nullptr) != 0 || !read_contigs(fa, others, depths)) return 2;
            const HeldWords by_short(others, [](const auto& c) -> const std::string& { return c.seq; }, n_threads);
            if (by_short.of(short_store, n_threads).held + by_short.of(raw_store, n_threads).held <= held.held + by_long.of(raw_store, n_threads).held) return {};
            const char* const needs_long = has_raw_parents || !hap1_yak.empty() ? "parental data" : has_ul_hic ? "--ul, --h1 and --h2" : !out_primary.empty() ? "--primary" : !out_joins.empty() ? "--unphased-joins" : !out_haps_dir.empty() ? "--haplotypes-dir" : nullptr;
            if (needs_long) {
                std::cerr << (contigs.empty() ? "[ERROR]" : "[WARNING]") << " The long reads (>= " << carina_ext::kLongRead << " bp) are too few to assemble what the short reads show, and "
                          << needs_long << " cannot be used with short reads alone.\n";
                if (contigs.empty()) return 2;
                return {};
            }
            std::cerr << "[CARINA-EXT] The long reads are too few to assemble what the short reads show: these are assembled by themselves.\n";
            for (const auto& [from, to] : {std::pair(fa, out_fa), std::pair(gfa, out_gfa), std::pair(gfa_noseq, out_gfa_noseq), std::pair(stats, out_stats)}) {
                if (to.empty()) continue;
                std::ifstream in(from, std::ios::binary);
                if (to == "-") {
                    if (in.peek() != std::ifstream::traits_type::eof()) std::cout << in.rdbuf();
                    std::cout.flush();
                    if (!in || !std::cout) { std::cerr << "[ERROR] Failed writing " << to << "\n"; return 2; }
                } else {
                    std::ofstream out(to, std::ios::binary);
                    if (in.peek() != std::ifstream::traits_type::eof()) out << in.rdbuf();
                    out.flush();
                    if (!in || !out) { std::cerr << "[ERROR] Failed writing " << to << "\n"; return 2; }
                }
            }
            return write_short_haplotypes(others, {out_hap1, out_hap2}, {out_gfa_hap1, out_gfa_hap2}) ? 0 : 2;
        };
        // Nothing to assemble: no read has as many runs of equal bases as an overlap needs.
        if (std::none_of(raw_store.meta.begin(), raw_store.meta.end(), [](const auto& r) { return r.rle_len >= 250; })) {
            const auto instead = short_reads_instead({});
            const bool written = instead ? *instead == 0 : write_nothing();
            raw_store.close_mapping();
            short_store.close_mapping();
            cleanup_tmp();
            return written ? 0 : 2;
        }
        if (!resumed_ec) {
            long_reads = {raw_store.size(), raw_store.total_raw_bases};
            short_reads = {short_store.size(), short_store.total_raw_bases};
            ext_spec = carina::v10::estimate_hpc_spectrum_from_store(raw_store, n_threads);
        }
        std::cerr << "[CARINA-EXT] Loaded " << raw_store.size() << " long and " << short_store.size() << " short reads ("
                  << std::fixed << std::setprecision(2) << (raw_store.total_raw_bases / 1e9)
                  << " Gb raw, " << (raw_store.total_rle_bases / 1e9) << " Gb RLE) in "
                  << elapsed() << "s | spectrum modal_cov=" << ext_spec.modal_cov
                  << " valley=" << ext_spec.valley_cov
                  << " eps_hpc=" << std::scientific << std::setprecision(3) << ext_spec.emp_eps_hpc
                  << std::fixed << "\n";

        // What the parents tell of every read, from their k-mer tables or from their reads
        carina_ext::TrioYakFilter trio;
        if (!hap1_yak.empty() || has_raw_parents) {
            const bool ok = has_raw_parents ? trio.learn_from_reads(paternal_fq, maternal_fq, raw_store, n_threads) : trio.load_trio_yaks(hap1_yak, hap2_yak, n_threads);
            if (!ok) {
                raw_store.close_mapping();
                short_store.close_mapping();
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
            // Markers that hardly any read has are from somebody else.
            // Or the child has nothing that only this parent has: it is inbred, both parents share the stretch it has from them, or
            // it is a son's X chromosome. Then what the child shows is in this parent all the same, as in the other one.
            const bool unmarked[2] = {trio.n_hap1_kmers >= 1000 && n_h1 * 200 < Nr, trio.n_hap2_kmers >= 1000 && n_h2 * 200 < Nr};
            for (size_t h = 0; has_raw_parents && h < 2; ++h) {
                if (!unmarked[h] || (h == 0 ? paternal_fq : maternal_fq).empty()) continue;
                const char* const parent = h == 0 ? "paternal" : "maternal";
                if (!trio.may_be_parent(h, raw_store, n_threads)) {
                    std::cerr << "[ERROR] Hardly any read has what is particular to the " << parent << " reads, and most of what the reads show is not in these; is this the right sample?\n";
                    raw_store.close_mapping();
                    short_store.close_mapping();
                    cleanup_tmp();
                    return 2;
                }
                std::cerr << "[WARNING] Hardly any read has what is particular to the " << parent << " reads, but these have what the reads show: "
                             "no haplotype can be told by this parent (homozygous or identical by descent, or a son's X chromosome).\n";
            }
            trio.seen_in = {};
            if (has_raw_parents && unmarked[0] && unmarked[1]) { // the parents tell nothing: as without them
                trio = {};
                for (auto& m : raw_store.meta) m.trio_hap = 0;
            }
        }

        if (!resumed_ec) {
            // Canonical Poisson thinning for ultra-deep (>224x) libraries, then clone raw 2-bit backing file for EC working store.
            if (!carina::v10::maybe_poisson_thin_raw_store(raw_store, store_dir + "/raw_reads.2bit", store_dir + "/raw_thinned.2bit", (double)ext_spec.modal_cov, &ext_spec.read_med_cov, (double)ext_spec.solid_q75_cov)) {
                raw_store.close_mapping();
                cleanup_tmp();
                return 2;
            }
            if (use_ckpt) raw_store.set_remove_on_destroy(false);
            if (!raw_store.clone_to(tmp_dir + "/ec_init.2bit", ec_store, true)) {
                raw_store.close_mapping();
                cleanup_tmp();
                return 2;
            }
            raw_store.release_page_cache();

            // Stage B: CARINA v1.0 3-Round SNP/PSV-Preserving Haplotype-Aware Error Correction
            ec_st = carina::v10::run_hap_ec(ec_store, ext_spec.emp_eps_hpc, tmp_dir, n_threads);
            if (!ec_st.ok) {
                ec_store.close_mapping();
                raw_store.close_mapping();
                cleanup_tmp();
                return 2;
            }

            if (!carina::v10::select_reads(raw_store, ec_store, store_dir + "/validated.2bit", n_threads, ec_st.first)) {
                std::cerr << "[ERROR] Failed writing validated read store (" << store_dir << "/validated.2bit)\n";
                ec_store.close_mapping();
                raw_store.close_mapping();
                cleanup_tmp();
                return 2;
            }
            if (use_ckpt) {
                const std::string val_p = store_dir + "/validated.2bit";
                if (ec_store.backing_path() != val_p) {
                    carina_ext::PackedReadStore persisted_ec;
                    if (!ec_store.clone_to(val_p, persisted_ec, false)) {
                        ec_store.close_mapping();
                        raw_store.close_mapping();
                        cleanup_tmp();
                        return 2;
                    }
                    ec_store = std::move(persisted_ec);
                }
                ec_store.set_remove_on_destroy(false);
                // With one parent only, the reads of the child stand in for the other: of thinned ones other markers would be learned.
                const bool same_markers = !has_raw_parents || (!maternal_fq.empty() && !paternal_fq.empty()) || raw_store.size() == long_reads[0];
                if (ckpt_fp != 0ULL && !same_markers) std::cerr << "[CARINA-CKPT] Not saved: with one parent, a run on thinned reads cannot be resumed.\n";
                if (ckpt_fp != 0ULL && same_markers && carina::v10::CkptIO::save_ec(ckpt_dir, ckpt_fp, long_reads, short_reads, ext_spec, ec_st, raw_store, ec_store, short_store)) {
                    std::cerr << "[CARINA-CKPT] Saved Stage B (EC) checkpoint to " << ckpt_dir << "\n";
                }
            }
        }

        // What the parents tell of the reads once most errors are gone (k-mers over long homopolymers left out)
        if (trio.active) {
            #pragma omp parallel num_threads(n_threads)
            {
                std::string s;
                #pragma omp for schedule(dynamic, 128)
                for (uint32_t i = 0; i < (uint32_t)ec_store.size(); ++i) {
                    ec_store.decode_seq(i, s);
                    const auto counts = trio.count_seq_dual(s, 11, 4);
                    if (const uint8_t label = carina_ext::TrioYakFilter::label_from_counts(counts.r1, counts.r2)) raw_store.meta[i].trio_hap = label;
                }
            }
        }

        // Stage C: CARINA v1.0 Overlap Discovery (resumable via --checkpoint-dir) + Unified Phased String Graph
        carina::v10::OvlGraph ovl_res;
        bool resumed_ovl = false;
        if (use_ckpt && resumed_ec && ckpt_fp != 0ULL) {
            resumed_ovl = carina::v10::CkptIO::load_ovl(ckpt_dir, ckpt_fp, ec_store.size(), ovl_res);
            if (resumed_ovl) {
                std::cerr << "[CARINA-CKPT] Resumed Stage C (OVL) from " << ckpt_dir
                          << " (" << ovl_res.dovetails.size() << " dovetails)\n";
            }
        }
        if (!resumed_ovl) {
            ovl_res = carina::v10::discover_overlaps(ec_store, tmp_dir, n_threads, ec_st.emp_eps_hpc, ec_st.sites, ec_st.lengths, ec_st.first);
            if (!ovl_res.ok) {
                ec_store.close_mapping();
                raw_store.close_mapping();
                cleanup_tmp();
                return 2;
            }
            if (use_ckpt && ckpt_fp != 0ULL) {
                if (carina::v10::CkptIO::save_ovl(ckpt_dir, ckpt_fp, ovl_res)) {
                    std::cerr << "[CARINA-CKPT] Saved Stage C (OVL) checkpoint to " << ckpt_dir << "\n";
                }
            }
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
        auto asm_out = carina::v10::assemble_string_graph(ec_store, ovl_res, trio, n_threads, nullptr, pre_hook);
        const bool trio_was_active = trio.active;
        const uint64_t trio_pat_kmers = trio.n_hap1_kmers, trio_mat_kmers = trio.n_hap2_kmers;
        trio.release_lookup_tables();
        trio = {};
        // Stage E chooses between two haplotypes. Three or more were assigned in the string graph and stay as they are.
        const bool infer_owners = !trio_was_active && asm_out.inferred_ploidy <= 2 &&
            (!out_hap1.empty() || !out_hap2.empty() || !out_haps_dir.empty() ||
             !out_gfa_hap1.empty() || !out_gfa_hap2.empty() ||
             (!h1_paths.empty() && (!out_gfa.empty() || !out_gfa_noseq.empty())));
        carina::v10::origin::Terminals terminal_span;
        if (infer_owners) terminal_span = carina::v10::origin::terminals(asm_out, ovl_res, ec_store);
        ec_store.close_mapping();
        std::vector<carina::v10::OvlEdge>().swap(ovl_res.dovetails);
        std::vector<carina::v10::RepulsivePair>().swap(ovl_res.repulsive_pairs);
        decltype(ovl_res.containers)().swap(ovl_res.containers);
        carina::trim_heap();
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

        // Release pre-polish unitig GFA strings before polishing to keep peak WGS RAM low;
        // final GFA v1.0 (--gfa, --gfa-noseq, --gfa-hap1, --gfa-hap2) is emitted AFTER polishing AND Hi-C phasing!
        bool write_ok = true;
        std::vector<carina::v10::GfaSeg>().swap(asm_out.gfa_segs);
        std::vector<carina::v10::GfaLink>().swap(asm_out.gfa_links);
        carina::trim_heap();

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
        std::vector<std::vector<SubsetRef>> poly_refs;
        const size_t n_pri_out = asm_out.primary_contigs.size();
        size_t n_h1_out = asm_out.hap1_contigs.size();
        size_t n_h2_out = asm_out.hap2_contigs.size();
        std::vector<carina::v10::ContigPlace> joins;
        std::vector<carina::v10::JoinRow> join_rows; // one per contig and output file
        if (!out_joins.empty()) joins = carina::v10::locate_unphased_joins(asm_out);
        const bool want_any_gfa = !out_gfa.empty() || !out_gfa_noseq.empty() || !out_gfa_hap1.empty() || !out_gfa_hap2.empty();
        std::vector<std::pair<double, std::vector<std::pair<int32_t, int32_t>>>> laid; // for a GFA: how long every contig was, and where its reads lay
        if (!asm_out.all_contigs.empty()) {
            const size_t n_ctg = asm_out.all_contigs.size();
            for (size_t ci = 0; want_any_gfa && ci < asm_out.all_layouts.size() && ci < n_ctg; ++ci) {
                laid.push_back({(double)asm_out.all_contigs[ci].seq.size(), {}});
                for (const auto& lr : asm_out.all_layouts[ci].reads) laid.back().second.push_back({lr.c_beg, lr.c_end});
            }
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
            capture_refs(asm_out.hap1_contigs, h1_refs, !out_hap1.empty() || !out_gfa_hap1.empty() || infer_owners, 1u);
            capture_refs(asm_out.hap2_contigs, h2_refs, !out_hap2.empty() || !out_gfa_hap2.empty() || infer_owners, 2u);
            poly_refs.resize(asm_out.haplotypes.size());
            for (size_t hi = 0; hi < asm_out.haplotypes.size(); ++hi) {
                capture_refs(asm_out.haplotypes[hi], poly_refs[hi], !out_haps_dir.empty(), 0u);
            }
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
                &contig_hap, lay_ptr, &ovl_res, 0ULL, &contig_flipped,
                {&short_store, short_store.empty() ? 0.0 : carina::v10::estimate_hpc_spectrum_from_store(short_store, n_threads).emp_eps_hpc, true},
                tmp_dir
            );
            if (!want_any_gfa) std::vector<carina::v10::ContigLayout>().swap(asm_out.all_layouts);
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
            const bool need_h1 = !out_hap1.empty() || !out_gfa_hap1.empty() || !out_gfa.empty() || !out_gfa_noseq.empty() || infer_owners;
            const bool need_h2 = !out_hap2.empty() || !out_gfa_hap2.empty() || !out_gfa.empty() || !out_gfa_noseq.empty() || infer_owners;
            if (need_h1) materialize(h1_refs, asm_out.hap1_contigs);
            if (need_h2) materialize(h2_refs, asm_out.hap2_contigs);
            if (!out_haps_dir.empty()) {
                asm_out.haplotypes.resize(poly_refs.size());
                for (size_t hi = 0; hi < poly_refs.size(); ++hi) materialize(poly_refs[hi], asm_out.haplotypes[hi]);
            }
        }
        const auto instead = short_reads_instead(asm_out.all_contigs);
        // For a GFA: the reads that make up each contig, by the names that the input has for them, and where on the finished contig they lie.
        struct ReadTile { uint32_t source; bool turned; carina::v10::ReadOnContig at; }; // `turned`: against the read of the input
        std::vector<std::vector<ReadTile>> tiles;
        std::vector<carina::v10::ReadSource> sources;
        if (want_any_gfa && !instead) {
            std::vector<uint32_t> wanted;
            for (const auto& l : asm_out.all_layouts) for (const auto& lr : l.reads) wanted.push_back(lr.rid);
            std::sort(wanted.begin(), wanted.end());
            wanted.erase(std::unique(wanted.begin(), wanted.end()), wanted.end());
            if (!carina::v10::find_sources(read_paths, raw_store, wanted, n_threads, sources)) {
                std::cerr << "[ERROR] The input has changed since it was read first: the names of the reads cannot be told.\n";
                raw_store.close_mapping();
                short_store.close_mapping();
                cleanup_tmp();
                return 2;
            }
            const carina::v10::ReadsOnContigs on(asm_out.all_contigs, ext_spec.emp_eps_hpc, (double)raw_store.total_raw_bases / (double)std::max<size_t>(1, raw_store.size()), n_threads);
            tiles.resize(asm_out.all_layouts.size());
            std::vector<std::pair<uint32_t, uint32_t>> jobs; // contig, read
            for (uint32_t c = 0; c < tiles.size(); ++c) {
                tiles[c].resize(asm_out.all_layouts[c].reads.size());
                for (uint32_t i = 0; i < tiles[c].size(); ++i) jobs.push_back({c, i});
            }
            #pragma omp parallel num_threads(n_threads)
            {
                std::string read;
                #pragma omp for schedule(dynamic, 64)
                for (size_t j = 0; j < jobs.size(); ++j) {
                    const auto [c, i] = jobs[j];
                    const auto& lr = asm_out.all_layouts[c].reads[i];
                    const bool contig_turned = c < terminal_span.flipped.size() && terminal_span.flipped[c] != 0u, rc = (lr.rc != 0u) != contig_turned;
                    const auto source = (uint32_t)(std::lower_bound(wanted.begin(), wanted.end(), lr.rid) - wanted.begin());
                    raw_store.decode_seq(lr.rid, read);
                    if (rc) read = carina::revcomp(read);
                    const auto& [was, places] = laid[c];
                    const double now = (double)asm_out.all_contigs[c].seq.size(), scale = now / std::max(1.0, was);
                    const int64_t about = asm_out.all_contigs[c].is_circular ? -1 : std::llround(contig_turned ? now - scale * places[i].second : scale * places[i].first);
                    ReadTile& t = tiles[c][i];
                    t.source = source;
                    t.turned = rc != sources[source].flipped;
                    t.at = on.find(c, read, about);
                    if (t.turned) t.at = {t.at.beg, t.at.end, (int32_t)read.size() - t.at.to, (int32_t)read.size() - t.at.from};
                    t.at.from += (int32_t)sources[source].from;
                    t.at.to += (int32_t)sources[source].from;
                }
            }
        }
        decltype(laid)().swap(laid);
        raw_store.close_mapping();
        short_store.close_mapping();
        if (instead) {
            cleanup_tmp();
            return *instead;
        }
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

        // Build & write post-polish, post-Hi-C GFA v1.0 with rd:i:, KC:i:, dp:f:, cc:i:, hp:i:, circular L links, and A read-tiling lines!
        if (want_any_gfa) {
            std::vector<uint8_t> in_h1(asm_out.all_contigs.size(), 0u), in_h2(asm_out.all_contigs.size(), 0u);
            for (const auto& c : asm_out.hap1_contigs) if (c.source >= 0 && (size_t)c.source < in_h1.size()) in_h1[(size_t)c.source] = 1u;
            for (const auto& c : asm_out.hap2_contigs) if (c.source >= 0 && (size_t)c.source < in_h2.size()) in_h2[(size_t)c.source] = 1u;
            auto emit_contig_gfa = [&](const std::string& path, const std::vector<carina::v10::ContigRecord>& ctgs,
                                       int8_t forced_hap, bool noseq) -> bool {
                if (path.empty()) return true;
                std::vector<carina::v10::GfaSeg> segs;
                std::vector<carina::v10::GfaLink> links;
                std::vector<carina::v10::GfaAlign> aligns;
                segs.reserve(ctgs.size());
                for (size_t i = 0; i < ctgs.size(); ++i) {
                    const auto& c = ctgs[i];
                    if (c.seq.empty()) continue;
                    int8_t hp = forced_hap;
                    if (hp < 0) {
                        const size_t src = (c.source >= 0 && (size_t)c.source < in_h1.size()) ? (size_t)c.source : i;
                        if (asm_out.inferred_ploidy >= 3 && src < asm_out.all_contig_hap.size()) {
                            hp = (int8_t)asm_out.all_contig_hap[src];
                        } else {
                            const bool a1 = src < in_h1.size() && in_h1[src] != 0u;
                            const bool a2 = src < in_h2.size() && in_h2[src] != 0u;
                            hp = (a1 && !a2) ? (int8_t)1 : (a2 && !a1) ? (int8_t)2 : (int8_t)0;
                        }
                    }
                    const uint8_t cc = (uint8_t)std::clamp(c.dosage, 1, 3);
                    segs.push_back({c.name, c.seq, (float)std::max(0.0, c.mean_depth), cc, hp});
                    if (c.is_circular) links.push_back({c.name, '+', c.name, '+', 0});
                    const size_t lay_idx = (c.source >= 0 && (size_t)c.source < tiles.size())
                        ? (size_t)c.source : (i < tiles.size() ? i : SIZE_MAX);
                    if (lay_idx == SIZE_MAX) continue;
                    const int64_t clen = (int64_t)c.seq.size();
                    for (const auto& t : tiles[lay_idx]) {
                        const int64_t pos = !c.turned ? t.at.beg : c.is_circular ? (2 * clen - t.at.end % clen) % clen : clen - t.at.end;
                        aligns.push_back({c.name, (uint64_t)std::max<int64_t>(0, pos), t.turned != c.turned ? '-' : '+', &sources[t.source].name, (uint32_t)t.at.from, (uint32_t)t.at.to});
                    }
                }
                return carina::v10::write_gfa1(path, segs, links, noseq, &aligns);
            };
            write_ok = emit_contig_gfa(out_gfa, asm_out.all_contigs, -1, false)
                    && emit_contig_gfa(out_gfa_noseq, asm_out.all_contigs, -1, true)
                    && emit_contig_gfa(out_gfa_hap1, asm_out.hap1_contigs, 1, false)
                    && emit_contig_gfa(out_gfa_hap2, asm_out.hap2_contigs, 2, false);
            if (!write_ok) {
                std::cerr << "[ERROR] Failed writing post-polish GFA output file(s)\n";
                cleanup_tmp();
                return 2;
            }
        }

        // Write FASTA (plain or native .gz) and JSON telemetry with strict I/O error checks
        const bool haps_dir_ok = out_haps_dir.empty() || prepare_haplotypes_dir(out_haps_dir); // before any FASTA, which may go there
        write_ok = carina::v10::write_fasta_records(out_fa, asm_out.all_contigs);
        if (write_ok && !out_primary.empty()) write_ok = carina::v10::write_fasta_records(out_primary, asm_out.primary_contigs);
        if (write_ok && !out_hap1.empty())    write_ok = carina::v10::write_fasta_records(out_hap1, asm_out.hap1_contigs);
        if (write_ok && !out_hap2.empty())    write_ok = carina::v10::write_fasta_records(out_hap2, asm_out.hap2_contigs);
        write_ok = write_ok && haps_dir_ok;
        if (write_ok && !out_haps_dir.empty()) {
            const bool gz_out = carina::v10::has_gz_suffix(out_fa);
            const std::string ext = gz_out ? ".fa.gz" : ".fa";
            if (asm_out.inferred_ploidy == 2 && infer_owners) { // Stage E may have moved contigs
                asm_out.haplotypes = {asm_out.hap1_contigs, asm_out.hap2_contigs};
            }
            for (size_t hi = 0; write_ok && hi < asm_out.haplotypes.size(); ++hi) {
                const std::string hp_path = (std::filesystem::path(out_haps_dir) / ("hap" + std::to_string(hi + 1) + ext)).string();
                write_ok = carina::v10::write_fasta_records(hp_path, asm_out.haplotypes[hi]);
            }
        }
        if (write_ok && !out_joins.empty())   write_ok = carina::v10::write_unphased_joins(out_joins, join_rows);
        if (!write_ok) {
            std::cerr << "[ERROR] Failed writing output assembly file(s)\n";
            cleanup_tmp();
            return 2;
        }

        double total_s = elapsed();
        if (!out_stats.empty()) {
            std::vector<uint64_t> all_lens;
            all_lens.reserve(asm_out.all_contigs.size());
            uint64_t all_tot_bp = 0, all_n50 = 0;
            for (const auto& c : asm_out.all_contigs) { all_lens.push_back(c.seq.size()); all_tot_bp += c.seq.size(); }
            std::sort(all_lens.begin(), all_lens.end(), std::greater<uint64_t>());
            uint64_t acc_bp = 0;
            for (uint64_t l : all_lens) { acc_bp += l; if (acc_bp * 2ULL >= all_tot_bp) { all_n50 = l; break; } }
            std::ofstream sfs(out_stats);
            sfs << std::fixed << std::setprecision(5);
            sfs << "{\n"
                << "  \"mode\": \"external_mem_sharded_wgs\",\n"
                << "  \"inferred_ploidy\": " << asm_out.inferred_ploidy << ",\n"
                << "  \"trio_mode\": \"" << (!trio_was_active ? "proband_only" : !has_raw_parents || (!paternal_fq.empty() && !maternal_fq.empty()) ? "full_trio" : maternal_fq.empty() ? "duo_paternal" : "duo_maternal") << "\",\n"
                << "  \"pat_hapmers\": " << trio_pat_kmers << ",\n"
                << "  \"mat_hapmers\": " << trio_mat_kmers << ",\n"
                << "  \"regimes_M\": " << (short_reads[0] > 0 ? 2 : 1) << ",\n"
                << "  \"n_long_reads\": " << long_reads[0] << ",\n"
                << "  \"long_bases\": " << long_reads[1] << ",\n"
                << "  \"n_short_reads\": " << short_reads[0] << ",\n"
                << "  \"short_bases\": " << short_reads[1] << ",\n"
                << "  \"n_contigs\": " << asm_out.all_contigs.size() << ",\n"
                << "  \"total_bp\": " << all_tot_bp << ",\n"
                << "  \"n50\": " << all_n50 << ",\n"
                << "  \"n_primary\": " << n_pri_out << ",\n"
                << "  \"n_hap1\": " << n_h1_out << ",\n"
                << "  \"n_hap2\": " << n_h2_out << ",\n"
                << "  \"n_circular\": " << asm_out.n_circular << ",\n"
                << "  \"n_reads_cut\": " << ec_st.reads_cut << ",\n"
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

int main(int argc, char** argv) {
    std::atexit(Scratch::remove); // OpenMP exits by itself where it gets no threads
    // What is thrown among threads ends the program here, not in the handler below: it ends as an error all the same.
    std::set_terminate([] {
        try {
            if (const auto e = std::current_exception()) std::rethrow_exception(e);
            std::cerr << "[ERROR] Terminated\n";
        } catch (const std::exception& e) {
            std::cerr << "[ERROR] " << e.what() << "\n";
        } catch (...) {
            std::cerr << "[ERROR] Unknown exception\n";
        }
        Scratch::remove();
        std::_Exit(2);
    });
    try {
        return run(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "[ERROR] " << e.what() << "\n";
        return 2;
    }
}
