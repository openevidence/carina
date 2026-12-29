#pragma once

#include "carina/common.hpp"
#include "carina/carina_ext_store.hpp"

#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <istream>
#include <limits>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>
#include <utility>
#include <vector>
#include <zlib.h>

namespace carina::v10 {

struct HpcSpectrum {
    uint64_t total_acgt = 0;
    uint64_t total_rle = 0;
    uint64_t n_reads = 0;
    uint64_t n_reads_long = 0;
    uint64_t samp_occ = 0;
    uint64_t samp_uniq = 0;
    uint64_t modal_cov = 0;
    uint64_t valley_cov = 0;
    uint64_t solid_q25_cov = 0;
    uint64_t solid_q75_cov = 0;
    double f_err = 0.0;
    std::vector<uint32_t> read_med_cov; // populated ONLY when modal_cov > 224 && solid_q75_cov > 224
    double emp_eps_hpc = 0.004;
    bool ok = false;
};

namespace spec_detail {

static inline uint64_t mix64_spec(uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline int base_code_spec(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

} // namespace spec_detail

namespace mem_detail {

// Sentinel filtering Linux cgroup v1 unlimited values (e.g. PAGE_COUNTER_MAX ~ 2^63).
static constexpr uint64_t kCgroupUnlimitedSentinel = 1ULL << 60;

// Parse MemTotal (in KiB) line-by-line from /proc/meminfo format. Safe against
// two-token lines (e.g. HugePages_Total: 0) that desync operator>> triplet loops.
static inline uint64_t parse_memtotal_bytes(std::istream& is) {
    std::string line;
    while (std::getline(is, line)) {
        if (line.compare(0, 9, "MemTotal:") == 0) {
            std::istringstream iss(line.substr(9));
            uint64_t kb = 0;
            if (iss >> kb) {
                if (kb > std::numeric_limits<uint64_t>::max() / 1024ULL) return 0ULL;
                return kb * 1024ULL;
            }
            return 0ULL;
        }
    }
    return 0ULL;
}

static inline bool read_u64_limit_file(const std::string& path, uint64_t& out) {
    std::ifstream f(path);
    std::string tok;
    if (!(f >> tok) || tok.empty() || tok == "max" || !std::isdigit((unsigned char)tok[0])) return false;
    char* endp = nullptr;
    unsigned long long v = std::strtoull(tok.c_str(), &endp, 10);
    if (!endp || *endp != '\0') return false;
    if ((uint64_t)v == 0ULL || (uint64_t)v >= kCgroupUnlimitedSentinel) return false;
    out = (uint64_t)v;
    return true;
}

static inline std::string parse_cgroup_v2_relpath(std::istream& is) {
    std::string line;
    while (std::getline(is, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.compare(0, 3, "0::") == 0) return line.substr(3);
    }
    return "/";
}

static inline std::string parse_cgroup_v1_mem_relpath(std::istream& is) {
    std::string line;
    while (std::getline(is, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const size_t c1 = line.find(':');
        if (c1 == std::string::npos) continue;
        const size_t c2 = line.find(':', c1 + 1);
        if (c2 == std::string::npos) continue;
        const std::string ctrls = line.substr(c1 + 1, c2 - c1 - 1);
        size_t p = 0;
        while (p <= ctrls.size()) {
            const size_t q = ctrls.find(',', p);
            const std::string tok = (q == std::string::npos) ? ctrls.substr(p) : ctrls.substr(p, q - p);
            if (tok == "memory") return line.substr(c2 + 1);
            if (q == std::string::npos) break;
            p = q + 1;
        }
    }
    return "/";
}

static inline uint64_t walk_cgroup_limit(
    const std::string& root,
    const std::string& relpath,
    const char* filename
) {
    std::string rel = relpath;
    while (!rel.empty() && rel.front() == '/') rel.erase(rel.begin());
    while (!rel.empty() && rel.back() == '/') rel.pop_back();
    // Reject any path containing a '..' traversal component so a namespace-external cgroup
    // path cannot step outside root.
    for (size_t p = 0; p < rel.size(); ) {
        const size_t q = rel.find('/', p);
        const size_t len = (q == std::string::npos) ? (rel.size() - p) : (q - p);
        if (len == 2 && rel[p] == '.' && rel[p + 1] == '.') { rel.clear(); break; }
        if (q == std::string::npos) break;
        p = q + 1;
    }
    uint64_t tightest = 0ULL;
    auto check_dir = [&](const std::string& dir) {
        uint64_t v = 0ULL;
        if (read_u64_limit_file(dir + "/" + filename, v)) {
            if (tightest == 0ULL || v < tightest) tightest = v;
        }
    };
    while (true) {
        check_dir(rel.empty() ? root : (root + "/" + rel));
        if (rel.empty()) break;
        const size_t sl = rel.rfind('/');
        if (sl == std::string::npos) rel.clear();
        else rel.erase(sl);
    }
    return tightest;
}

// Deterministic static memory ceiling for the calling process. Reads only fixed
// host/cgroup/rlimit limits (MemTotal, nested cgroup v2 memory.max, nested cgroup v1
// memory.limit_in_bytes, and RLIMIT_AS) and never volatile free RAM or page cache.
static inline uint64_t fixed_memory_limit_bytes() {
    uint64_t lim = 0ULL;
    auto cap = [&](uint64_t v) {
        if (v > 0ULL && (lim == 0ULL || v < lim)) lim = v;
    };
#ifdef __linux__
    {
        std::ifstream mf("/proc/meminfo");
        if (mf.good()) cap(parse_memtotal_bytes(mf));
    }
    {
        std::string v2_rel = "/";
        std::string v1_rel = "/";
        std::ifstream cf("/proc/self/cgroup");
        if (cf.good()) {
            std::ostringstream ss;
            ss << cf.rdbuf();
            const std::string body = ss.str();
            { std::istringstream s2(body); v2_rel = parse_cgroup_v2_relpath(s2); }
            { std::istringstream s1(body); v1_rel = parse_cgroup_v1_mem_relpath(s1); }
        }
        cap(walk_cgroup_limit("/sys/fs/cgroup", v2_rel, "memory.max"));
        cap(walk_cgroup_limit("/sys/fs/cgroup/memory", v1_rel, "memory.limit_in_bytes"));
    }
#endif
    if (lim == 0ULL) {
        long pages = ::sysconf(_SC_PHYS_PAGES);
        long ps = ::sysconf(_SC_PAGESIZE);
        if (pages > 0 && ps > 0) cap((uint64_t)pages * (uint64_t)ps);
    }
    struct rlimit rl{};
    if (::getrlimit(RLIMIT_AS, &rl) == 0 && rl.rlim_cur != RLIM_INFINITY && rl.rlim_cur > 0) {
        cap((uint64_t)rl.rlim_cur);
    }
    return lim;
}

} // namespace mem_detail

// Quality-independent, compression-independent, order- and RC-invariant canonical
// HPC k=21 spectrum error-rate estimator using a deterministic hash subsample
// (default 1/256; stride 1 exact fallback on tiny genomes).
// A doubling compaction watermark keeps merge work O(N log N); peak RAM is
// ~0.5-1 GiB during merges on 100-Gb diploid WGS and <5 MiB on single chromosomes.
class HpcSpectrumAccumulator {
public:
    static constexpr int kSpecK = 21;                     // canonical HPC k-mer length (42 bits)
    static constexpr size_t kMinLongReadBp = 605u;        // minimum contiguous ACGT span for long-read routing
    static constexpr size_t kMinLongReadRle = 250u;       // minimum RLE length matching v10 read floor
    static constexpr uint64_t kSpecMask = (1ULL << 42) - 1ULL;
    static constexpr uint64_t kSubsampleMask = 255ULL;    // default deterministic 1/256 hash subsample
    static constexpr size_t kFlushRawCount = 1ULL << 22;  // initial flush threshold (4M occs = 32 MiB)
    static constexpr int kMinModeCov = 4;                 // skip c <= 3 error tail when finding solid peak
    static constexpr uint64_t kMinSampUniq = 16ULL;       // min distinct sampled k-mers before fallback
    static constexpr uint64_t kTinyStoreRle = 65536ULL;   // use exact stride=1 below 64k RLE tokens
    static constexpr uint64_t kTinyRetryRle = 1000000ULL; // retry exact stride=1 if <16 distinct under 1M RLE
    static constexpr double kMinEpsHpc = 1e-5;            // numeric lower bound matching polish.hpp
    static constexpr double kMaxEpsHpc = 0.25;            // numeric upper bound matching polish.hpp
    static constexpr double kDefaultEpsHpc = 0.004;       // fallback when spectrum has < kMinSampUniq keys
    static constexpr double kNoPeakEpsHpc = 0.05;         // fallback when no solid peak exists at c >= 4
    static constexpr int kMaxSpecThreads = 32;            // cap parallel spectrum workers (~1 GiB peak raw buffers)

    explicit HpcSpectrumAccumulator(uint64_t subsample_mask = kSubsampleMask,
                                    size_t init_flush_count = kFlushRawCount)
        : subsample_mask_(subsample_mask),
          init_flush_(std::max<size_t>(1, init_flush_count)),
          next_flush_(std::max<size_t>(1, init_flush_count)) {
        raw_buf_.reserve(std::min<size_t>(1ULL << 16, init_flush_));
    }

    void add_seq(const char* p, size_t len) {
        uint64_t kf = 0, kr = 0;
        int run = 0;
        int prev = -1;
        size_t acgt_run = 0, max_acgt_run = 0, read_rle = 0;
        for (size_t i = 0; i < len; ++i) {
            const int b = spec_detail::base_code_spec(p[i]);
            if (b < 0) { run = 0; prev = -1; acgt_run = 0; continue; }
            if (++acgt_run > max_acgt_run) max_acgt_run = acgt_run;
            ++total_acgt_;
            if (b == prev) continue;
            prev = b;
            ++total_rle_;
            ++read_rle;
            kf = ((kf << 2) | (uint64_t)b) & kSpecMask;
            kr = (kr >> 2) | ((3ULL - (uint64_t)b) << 40);
            if (++run >= kSpecK) {
                const uint64_t ck = (kf < kr) ? kf : kr;
                if (subsample_mask_ == 0ULL || (spec_detail::mix64_spec(ck) & subsample_mask_) == 0ULL) {
                    raw_buf_.push_back(ck);
                    if (raw_buf_.size() >= next_flush_) flush_();
                }
            }
        }
        ++n_reads_;
        if (max_acgt_run >= kMinLongReadBp && read_rle >= kMinLongReadRle) ++n_reads_long_;
    }

    // Deterministic sorted merge of (key, count) histograms with UINT32_MAX saturating addition.
    // Releases src's backing buffer after merging.
    static void merge_sorted_counts(
        std::vector<std::pair<uint64_t, uint32_t>>& dst,
        std::vector<std::pair<uint64_t, uint32_t>>& src
    ) {
        if (src.empty()) return;
        if (dst.empty()) {
            dst.swap(src);
            std::vector<std::pair<uint64_t, uint32_t>>().swap(src);
            return;
        }
        std::vector<std::pair<uint64_t, uint32_t>> merged;
        merged.reserve(dst.size() + src.size());
        size_t a = 0, b = 0;
        while (a < dst.size() && b < src.size()) {
            if (dst[a].first < src[b].first) {
                merged.push_back(dst[a++]);
            } else if (src[b].first < dst[a].first) {
                merged.push_back(src[b++]);
            } else {
                const uint64_t s = (uint64_t)dst[a].second + (uint64_t)src[b].second;
                merged.emplace_back(dst[a].first, (uint32_t)std::min<uint64_t>((uint64_t)UINT32_MAX, s));
                ++a; ++b;
            }
        }
        while (a < dst.size()) merged.push_back(dst[a++]);
        while (b < src.size()) merged.push_back(src[b++]);
        dst.swap(merged);
        std::vector<std::pair<uint64_t, uint32_t>>().swap(src);
    }

    // Flush and consume another accumulator (commutative & associative; releases other's buffers).
    void merge_from(HpcSpectrumAccumulator& other) {
        if (&other == this) return;
        flush_();
        std::vector<uint64_t>().swap(raw_buf_);
        other.flush_();
        std::vector<uint64_t>().swap(other.raw_buf_);
        merge_sorted_counts(counts_, other.counts_);
        total_acgt_ += other.total_acgt_;
        total_rle_ += other.total_rle_;
        n_reads_ += other.n_reads_;
        n_reads_long_ += other.n_reads_long_;
        other.total_acgt_ = 0;
        other.total_rle_ = 0;
        other.n_reads_ = 0;
        other.n_reads_long_ = 0;
        next_flush_ = std::max(init_flush_, counts_.size() / 2);
    }

    uint32_t lookup_count_(uint64_t ck) const noexcept {
        auto it = std::lower_bound(counts_.begin(), counts_.end(), ck,
            [](const std::pair<uint64_t, uint32_t>& kv, uint64_t k) { return kv.first < k; });
        return (it != counts_.end() && it->first == ck) ? it->second : 0u;
    }

    // Exact strand-symmetric canonical q75 k-mer count d(r) per read (computed ONLY when modal_cov > 224 && solid_q75_cov > 224):
    void compute_read_medians(const carina_ext::PackedReadStore& store, [[maybe_unused]] int n_threads, std::vector<uint32_t>& out_med) const {
        const size_t N = store.size();
        out_med.assign(N, 0u);
        if (counts_.empty() || N == 0) return;
        #pragma omp parallel num_threads(std::max(1, n_threads))
        {
            std::string s;
            std::vector<uint32_t> occs;
            #pragma omp for schedule(dynamic, 64)
            for (size_t i = 0; i < N; ++i) {
                store.decode_seq((uint32_t)i, s);
                occs.clear();
                uint64_t kf = 0, kr = 0;
                int prev = -1, run = 0;
                for (size_t p = 0; p < s.size(); ++p) {
                    const int b = spec_detail::base_code_spec(s[p]);
                    if (b < 0) { prev = -1; run = 0; kf = kr = 0; continue; }
                    if (b == prev) continue;
                    prev = b;
                    kf = ((kf << 2) | (uint64_t)b) & kSpecMask;
                    kr = (kr >> 2) | ((3ULL - (uint64_t)b) << 40);
                    if (++run >= kSpecK) {
                        const uint64_t ck = (kf < kr) ? kf : kr;
                        if (subsample_mask_ == 0ULL || (spec_detail::mix64_spec(ck) & subsample_mask_) == 0ULL) {
                            const uint32_t c = lookup_count_(ck);
                            if (c > 0u) occs.push_back(c);
                        }
                    }
                }
                if (!occs.empty()) {
                    const size_t q3 = (occs.size() * 3u) / 4u;
                    std::nth_element(occs.begin(), occs.begin() + (ptrdiff_t)q3, occs.end());
                    out_med[i] = occs[q3];
                }
            }
        }
    }

    HpcSpectrum finalize() {
        flush_();
        HpcSpectrum out{};
        out.total_acgt = total_acgt_;
        out.total_rle = total_rle_;
        out.n_reads = n_reads_;
        out.n_reads_long = n_reads_long_;
        out.emp_eps_hpc = kDefaultEpsHpc;
        out.ok = true;
        if (counts_.empty()) return out;

        // Build exact sparse histogram (c, n_distinct) with no coverage ceiling.
        std::vector<uint32_t> vals;
        vals.reserve(counts_.size());
        uint64_t tot_occ = 0;
        for (const auto& kv : counts_) {
            if (kv.second == 0u) continue;
            tot_occ += (uint64_t)kv.second;
            vals.push_back(kv.second);
        }
        out.samp_occ = tot_occ;
        out.samp_uniq = (uint64_t)vals.size();
        if (tot_occ == 0ULL || out.samp_uniq < kMinSampUniq) return out;
        std::sort(vals.begin(), vals.end());
        std::vector<std::pair<uint32_t, uint64_t>> hist;
        for (size_t i = 0; i < vals.size(); ) {
            size_t j = i + 1;
            while (j < vals.size() && vals[j] == vals[i]) ++j;
            hist.emplace_back(vals[i], (uint64_t)(j - i));
            i = j;
        }
        std::vector<uint32_t>().swap(vals);

        // Single uncapped Poisson-width mass-mode rule: aggregate occurrence mass (c * n_distinct)
        // over each candidate count's Poisson +/-floor(sqrt(c)) interval (zero arbitrary cap or
        // width parameter), then select the peak distinct-k-mer count inside the winning interval.
        // Breaking exact ties deterministically in favor of the smaller coverage c prevents a lone
        // high-copy satellite k-mer from hijacking the mode while tracking ultra-high-coverage peaks.
        const uint64_t min_c = (uint64_t)kMinModeCov;
        size_t start_i = 0;
        while (start_i < hist.size() && (uint64_t)hist[start_i].first < min_c) ++start_i;
        size_t wl = start_i, wr = start_i;
        unsigned __int128 win_mass = 0, best_mass = 0;
        size_t best_wl = start_i, best_wr = start_i;
        for (size_t i = start_i; i < hist.size(); ++i) {
            const uint64_t c = (uint64_t)hist[i].first;
            const uint64_t rad = (uint64_t)std::floor(std::sqrt((double)c));
            const uint64_t lo = (c > min_c + rad) ? (c - rad) : min_c;
            const uint64_t hi = c + rad;
            while (wr < hist.size() && (uint64_t)hist[wr].first <= hi) {
                win_mass += (unsigned __int128)hist[wr].first * (unsigned __int128)hist[wr].second;
                ++wr;
            }
            while (wl < wr && (uint64_t)hist[wl].first < lo) {
                win_mass -= (unsigned __int128)hist[wl].first * (unsigned __int128)hist[wl].second;
                ++wl;
            }
            if (win_mass > best_mass) {
                best_mass = win_mass;
                best_wl = wl;
                best_wr = wr;
            }
        }
        uint64_t mode_c = 0;
        uint64_t best_nd = 0;
        for (size_t i = best_wl; i < best_wr; ++i) {
            if (hist[i].second > best_nd) {
                best_nd = hist[i].second;
                mode_c = (uint64_t)hist[i].first;
            }
        }
        if (mode_c < min_c || best_mass == 0) {
            out.f_err = 1.0;
            out.emp_eps_hpc = kNoPeakEpsHpc;
            return out;
        }
        // Exact valley scan over 1 <= c < max(2, mode_c / 2) (including absent counts, where
        // n_distinct == 0 immediately attains the global minimum). Capping below mode_c / 2 keeps
        // the error valley strictly left of a diploid 1n heterozygous peak (at mode_c / 2) so the
        // inter-ploidy 1n-2n dip cannot be mistaken for the sequencing-error valley.
        // The mode holds the most reads, not the least depth: a plasmid may be read far more often than
        // the chromosome beside it. So the scan also ends once the distinct k-mers have risen again, from
        // the least count so far to the lowest peak, and the valley is the one before that peak.
        const uint64_t max_valley = std::max<uint64_t>(2ULL, mode_c / 2ULL);
        uint64_t valley = 1;
        uint64_t min_h = std::numeric_limits<uint64_t>::max();
        uint64_t since = 0; // distinct k-mers at the counts passed after the least one
        size_t hp = 0;
        for (uint64_t c = 1; c < max_valley; ++c) {
            while (hp < hist.size() && (uint64_t)hist[hp].first < c) ++hp;
            const uint64_t nd = (hp < hist.size() && (uint64_t)hist[hp].first == c) ? hist[hp].second : 0ULL;
            if (nd < min_h) { min_h = nd; valley = c; since = 0; }
            else since += nd;
            if (nd == 0ULL || risen(min_h, since, c - valley, out.samp_uniq)) break;
        }
        uint64_t err_occ = 0, solid_uniq = 0;
        for (const auto& [c32, nd] : hist) {
            if ((uint64_t)c32 <= valley) err_occ += nd * (uint64_t)c32;
            else solid_uniq += nd;
        }
        uint64_t solid_q25 = mode_c, solid_q75 = mode_c, acc_solid = 0;
        if (solid_uniq > 0ULL) {
            bool got_q25 = false, got_q75 = false;
            for (const auto& [c32, nd] : hist) {
                if ((uint64_t)c32 <= valley) continue;
                acc_solid += nd;
                if (!got_q25 && acc_solid * 4ULL >= solid_uniq) { solid_q25 = (uint64_t)c32; got_q25 = true; }
                if (!got_q75 && acc_solid * 4ULL >= 3ULL * solid_uniq) { solid_q75 = (uint64_t)c32; got_q75 = true; break; }
            }
        }
        const double f_err = (double)err_occ / (double)tot_occ;
        const double eps_raw = -std::log(std::max(1e-9, 1.0 - f_err)) / (double)kSpecK;
        out.modal_cov = mode_c;
        out.valley_cov = valley;
        out.solid_q25_cov = solid_q25;
        out.solid_q75_cov = solid_q75;
        out.f_err = f_err;
        out.emp_eps_hpc = std::clamp(eps_raw, kMinEpsHpc, kMaxEpsHpc);
        return out;
    }

private:
    // Are there more distinct k-mers at each of the `n` counts after the least one than at that one? Log-likelihood
    // ratio of two Poisson rates against a common one, which has to exceed what naming one of all k-mers takes: fewer
    // than one false rise is expected in the whole spectrum.
    static bool risen(uint64_t least, uint64_t after, uint64_t n, uint64_t all) {
        const double a = (double)least, b = (double)after, m = (double)n;
        if (n == 0ULL || !(b > a * m)) return false;
        const double common = (a + b) / (m + 1.0);
        return b * std::log(b / (m * common)) + (a > 0.0 ? a * std::log(a / common) : 0.0) > std::log((double)all);
    }

    void flush_() {
        if (raw_buf_.empty()) return;
        std::sort(raw_buf_.begin(), raw_buf_.end());
        std::vector<std::pair<uint64_t, uint32_t>> run_cnt;
        run_cnt.reserve(raw_buf_.size() / 4 + 16);
        for (size_t i = 0; i < raw_buf_.size(); ) {
            size_t j = i + 1;
            while (j < raw_buf_.size() && raw_buf_[j] == raw_buf_[i]) ++j;
            const uint32_t c = (uint32_t)std::min<size_t>((size_t)UINT32_MAX, j - i);
            run_cnt.emplace_back(raw_buf_[i], c);
            i = j;
        }
        raw_buf_.clear();
        merge_sorted_counts(counts_, run_cnt);
        next_flush_ = std::max(init_flush_, counts_.size() / 2);
    }

    uint64_t subsample_mask_ = kSubsampleMask;
    size_t init_flush_ = kFlushRawCount;
    size_t next_flush_ = kFlushRawCount;
    uint64_t total_acgt_ = 0;
    uint64_t total_rle_ = 0;
    uint64_t n_reads_ = 0;
    uint64_t n_reads_long_ = 0;
    std::vector<uint64_t> raw_buf_;
    std::vector<std::pair<uint64_t, uint32_t>> counts_;
};

static inline HpcSpectrum estimate_hpc_spectrum_from_file_masked(const std::string& path, uint64_t mask) {
    HpcSpectrum bad{};
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return bad;
    gzbuffer(gz, 4 << 20);
    std::vector<char> buf(65536);
    std::string line, seq, plus, qual;
    HpcSpectrumAccumulator acc(mask);
    bool trunc = false;
    while (carina::gz_readline(gz, line, buf)) {
        if (line.empty()) continue;
        if (line[0] == '@') {
            if (!carina::gz_readline(gz, seq, buf) ||
                !carina::gz_readline(gz, plus, buf) ||
                !carina::gz_readline(gz, qual, buf)) { trunc = true; break; }
            if (!seq.empty()) acc.add_seq(seq.data(), seq.size());
        } else if (line[0] == '>') {
            seq.clear();
            while (carina::gz_readline(gz, line, buf)) {
                if (line.empty()) continue;
                if (line[0] == '>') {
                    if (!seq.empty()) acc.add_seq(seq.data(), seq.size());
                    seq.clear();
                } else {
                    seq += line;
                }
            }
            if (!seq.empty()) acc.add_seq(seq.data(), seq.size());
            break;
        }
    }
    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    const bool eof_ok = (gzeof(gz) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END);
    const int crc = gzclose(gz);
    if (trunc || !eof_ok || crc != Z_OK) return bad;
    return acc.finalize();
}

static inline HpcSpectrum estimate_hpc_spectrum_from_file(const std::string& path) {
    HpcSpectrum s = estimate_hpc_spectrum_from_file_masked(path, HpcSpectrumAccumulator::kSubsampleMask);
    if (s.ok && s.samp_uniq < HpcSpectrumAccumulator::kMinSampUniq &&
        s.total_rle >= (uint64_t)HpcSpectrumAccumulator::kSpecK &&
        s.total_rle < HpcSpectrumAccumulator::kTinyRetryRle) {
        return estimate_hpc_spectrum_from_file_masked(path, 0ULL);
    }
    return s;
}

static inline HpcSpectrum estimate_hpc_spectrum_from_store(
    const carina_ext::PackedReadStore& store,
    int n_threads = 1
) {
    auto run_mask = [&](uint64_t mask) {
        const size_t N = store.size();
        int n_workers = std::max(1, std::min(n_threads, HpcSpectrumAccumulator::kMaxSpecThreads));
        if (N < (size_t)n_workers) n_workers = std::max(1, (int)N);
        if (n_workers <= 1) {
            HpcSpectrumAccumulator acc(mask);
            std::string s;
            for (size_t i = 0; i < N; ++i) {
                store.decode_seq(i, s);
                if (!s.empty()) acc.add_seq(s.data(), s.size());
            }
            HpcSpectrum sp = acc.finalize();
            if (sp.modal_cov > 224u && sp.solid_q75_cov > 224u) acc.compute_read_medians(store, 1, sp.read_med_cov);
            return sp;
        }
        // Process reads in RLE-budgeted chunks (~kFlushRawCount/2 expected sampled occs per worker
        // per chunk, i.e. ~16 MiB raw_buf + <=32 MiB sorted counts = <50 MiB/worker peak, so 32
        // workers stay well under 3 GiB even on 100+ Gb WGS), folding each chunk into global_acc.
        const uint64_t occ_scale = (mask == 0ULL) ? 1ULL : std::max<uint64_t>(1ULL, (mask / 2ULL));
        const uint64_t per_worker_rle = (uint64_t)HpcSpectrumAccumulator::kFlushRawCount * occ_scale;
        const uint64_t chunk_rle_budget = per_worker_rle * (uint64_t)n_workers;
        HpcSpectrumAccumulator global_acc(mask);
        for (size_t cb = 0; cb < N; ) {
            size_t ce = cb;
            uint64_t c_rle = 0;
            while (ce < N) {
                const uint64_t rl = (uint64_t)store.meta[ce].rle_len;
                if (ce > cb && c_rle + rl > chunk_rle_budget) break;
                c_rle += rl;
                ++ce;
            }
            const int cw = std::min(n_workers, std::max(1, (int)(ce - cb)));
            std::vector<HpcSpectrumAccumulator> tls;
            tls.reserve((size_t)cw);
            for (int t = 0; t < cw; ++t) tls.emplace_back(mask);
            #pragma omp parallel num_threads(cw)
            {
#ifdef _OPENMP
                const int tid = omp_get_thread_num();
#else
                const int tid = 0;
#endif
                auto& acc = tls[(size_t)tid];
                std::string s;
                #pragma omp for schedule(static)
                for (size_t i = cb; i < ce; ++i) {
                    store.decode_seq(i, s);
                    if (!s.empty()) acc.add_seq(s.data(), s.size());
                }
            }
            for (int stride = 1; stride < cw; stride <<= 1) {
                #pragma omp parallel for num_threads(std::max(1, (cw - stride + (stride << 1) - 1) / (stride << 1))) schedule(static)
                for (int t = 0; t < cw - stride; t += (stride << 1)) {
                    tls[(size_t)t].merge_from(tls[(size_t)(t + stride)]);
                }
            }
            global_acc.merge_from(tls[0]);
            cb = ce;
        }
        HpcSpectrum sp = global_acc.finalize();
        if (sp.modal_cov > 224u && sp.solid_q75_cov > 224u) global_acc.compute_read_medians(store, n_workers, sp.read_med_cov);
        return sp;
    };
    const uint64_t init_mask = (store.total_rle_bases < HpcSpectrumAccumulator::kTinyStoreRle)
        ? 0ULL : HpcSpectrumAccumulator::kSubsampleMask;
    HpcSpectrum s = run_mask(init_mask);
    if (init_mask != 0ULL && s.samp_uniq < HpcSpectrumAccumulator::kMinSampUniq &&
        store.total_rle_bases < HpcSpectrumAccumulator::kTinyRetryRle) {
        return run_mask(0ULL);
    }
    return s;
}

} // namespace carina::v10
