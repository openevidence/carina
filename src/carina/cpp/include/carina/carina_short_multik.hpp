#pragma once

// CARINA v0.2 Short-Read Engine: Zero-Tuning Iterative Multi-k Base-Space Compacted dBG
// + Multi-Hop exSPAnder-Style Paired-End Repeat Threading
//
// First-principles C++20/OpenMP short-read genome assembler:
//   1. Native zlib FASTQ/FASTA streaming I/O with strict validation (exit code 2 on error).
//   2. Spectral 21-mer calibration: statistical null test, haploid/diploid coverage mode,
//      Poisson error-tail threshold, and auto-derived odd multi-k ladder (k0 .. k_max <= 251).
//   3. Strand-symmetric, full-window solid-k-mer 1-bp read error correction (strictly diploid-safe;
//      mathematically incapable of introducing unseen k_ec-mers).
//   4. Iterative base-space multi-k compacted bidirected dBG:
//      - k0 graph + dead-end-to-dead-end mercy k-mer bridging (recovers depth-1 valleys with
//        zero error admission).
//      - Rounds t >= 1: depth-calibrated previous-round unitig bridges + maximal G_{t-1}-verified
//        clean read sub-intervals (eliminates re-injection of pruned sequencing/PCR errors).
//      - Scale-free iterative dead-end tip clipping, 1-hop & 2-hop Bayesian error-only bubble
//        popping (strictly preserving 1:1 diploid alleles), and low-coverage cross-link pruning.
//   5. Exact unbiased per-kmer depth copy-number calibration + topological repeat identification
//      + two-tier multi-hop reciprocal exSPAnder-style paired-end repeat threading + multi-anchor
//      reciprocal exact-overlap dead-end closure.
//   6. Bit-exact read-order, reverse-complement, and thread-count invariance.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#else
#ifndef CARINA_OMP_STUBS_DEFINED
#define CARINA_OMP_STUBS_DEFINED
static inline int omp_get_thread_num() { return 0; }
static inline int omp_get_max_threads() { return 1; }
static inline void omp_set_num_threads(int) {}
#endif
#endif
#include <zlib.h>

#include "common.hpp"

namespace carina_short {

namespace detail {

// ============================================================================
// DNA base encoding & helpers
// ============================================================================
static constexpr uint8_t BASE_N = 4;

inline uint8_t char_to_base(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return BASE_N;
    }
}

inline char base_to_char(uint8_t b) noexcept {
    static constexpr char LUT[5] = {'A', 'C', 'G', 'T', 'N'};
    return LUT[b < 4 ? b : 4];
}

inline char comp_char(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

inline std::string revcomp_str(const std::string& s) {
    std::string r(s.size(), 'N');
    const size_t n = s.size();
    for (size_t i = 0; i < n; ++i) r[n - 1 - i] = comp_char(s[i]);
    return r;
}

inline std::string canonical_str(const std::string& s) {
    std::string rc = revcomp_str(s);
    return (s <= rc) ? s : rc;
}

inline uint64_t mix64(uint64_t x) noexcept {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

// ============================================================================
// Fixed-width arbitrary-k Kmer<NW> (supports k <= 32*NW, exact NW = (2*k+63)/64)
// ============================================================================
template <int NW>
struct Kmer {
    uint64_t w[NW];

    inline void clear() noexcept {
        for (int i = 0; i < NW; ++i) w[i] = 0;
    }

    inline bool operator==(const Kmer<NW>& o) const noexcept {
        for (int i = 0; i < NW; ++i) {
            if (w[i] != o.w[i]) return false;
        }
        return true;
    }

    inline bool operator!=(const Kmer<NW>& o) const noexcept { return !(*this == o); }

    inline bool operator<(const Kmer<NW>& o) const noexcept {
        for (int i = 0; i < NW; ++i) {
            if (w[i] != o.w[i]) return w[i] < o.w[i];
        }
        return false;
    }

    inline uint64_t hash() const noexcept {
        uint64_t h = mix64(w[0] ^ 0x9e3779b97f4a7c15ULL);
        for (int i = 1; i < NW; ++i) {
            h = mix64(h ^ (w[i] + 0x9e3779b97f4a7c15ULL * static_cast<uint64_t>(i + 1)));
        }
        return h;
    }

    inline void push_back(uint8_t b, uint64_t top_mask) noexcept {
        for (int i = 0; i < NW - 1; ++i) {
            w[i] = (w[i] << 2) | (w[i + 1] >> 62);
        }
        w[NW - 1] = (w[NW - 1] << 2) | static_cast<uint64_t>(b & 3U);
        w[0] &= top_mask;
    }

    inline void push_front(uint8_t b, int top_shift) noexcept {
        for (int i = NW - 1; i > 0; --i) {
            w[i] = (w[i] >> 2) | (w[i - 1] << 62);
        }
        w[0] = (w[0] >> 2) | (static_cast<uint64_t>(b & 3U) << top_shift);
    }

    inline uint8_t last_base() const noexcept {
        return static_cast<uint8_t>(w[NW - 1] & 3ULL);
    }
};

struct KmerGeom {
    int k;
    int top_bits;
    int top_shift;
    uint64_t top_mask;

    static inline KmerGeom make(int k_val, int nw) noexcept {
        KmerGeom g{};
        g.k = k_val;
        g.top_bits = 2 * k_val - 64 * (nw - 1);
        g.top_shift = g.top_bits - 2;
        g.top_mask = (g.top_bits >= 64) ? ~uint64_t(0) : ((uint64_t(1) << g.top_bits) - 1ULL);
        return g;
    }
};

template <int NW>
inline Kmer<NW> revcomp_kmer(const Kmer<NW>& x, const KmerGeom& g) noexcept {
    Kmer<NW> fwd = x;
    Kmer<NW> rc;
    rc.clear();
    for (int i = 0; i < g.k; ++i) {
        uint8_t b = fwd.last_base();
        for (int j = NW - 1; j > 0; --j) {
            fwd.w[j] = (fwd.w[j] >> 2) | (fwd.w[j - 1] << 62);
        }
        fwd.w[0] >>= 2;
        rc.push_back(static_cast<uint8_t>(b ^ 3U), g.top_mask);
    }
    return rc;
}

template <int NW>
inline std::string kmer_to_str(const Kmer<NW>& x, const KmerGeom& g) {
    std::string s(static_cast<size_t>(g.k), 'A');
    Kmer<NW> tmp = x;
    for (int i = g.k - 1; i >= 0; --i) {
        s[static_cast<size_t>(i)] = base_to_char(tmp.last_base());
        for (int j = NW - 1; j > 0; --j) {
            tmp.w[j] = (tmp.w[j] >> 2) | (tmp.w[j - 1] << 62);
        }
        tmp.w[0] >>= 2;
    }
    return s;
}

// ============================================================================
// Streaming zlib FASTQ/FASTA reader
// ============================================================================
inline bool gz_readline(gzFile gz, std::string& out, std::vector<char>& buf) {
    out.clear();
    while (true) {
        char* p = gzgets(gz, buf.data(), static_cast<int>(buf.size()));
        if (!p) return !out.empty();
        size_t len = std::strlen(p);
        out.append(p, len);
        if (len > 0 && p[len - 1] == '\n') break;
        if (len < buf.size() - 1) break;
    }
    while (!out.empty() && (out.back() == '\n' || out.back() == '\r')) out.pop_back();
    return true;
}

struct ReadPool {
    std::vector<uint8_t> bases;
    std::vector<uint64_t> offsets;
    bool is_paired = false;
    size_t n_pairs = 0;

    inline size_t n_reads() const noexcept { return offsets.empty() ? 0 : offsets.size() - 1; }
    inline uint32_t read_len(size_t i) const noexcept {
        return static_cast<uint32_t>(offsets[i + 1] - offsets[i]);
    }
    inline const uint8_t* read_ptr(size_t i) const noexcept { return bases.data() + offsets[i]; }
    inline uint8_t* read_ptr_mut(size_t i) noexcept { return bases.data() + offsets[i]; }
};

inline bool load_single_seqfile(const std::string& path,
                                std::vector<uint8_t>& bases,
                                std::vector<uint64_t>& offsets) {
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return false;
    gzbuffer(gz, 1 << 20);
    std::vector<char> buf(65536);
    std::string line, seq, qual;

    bool bad_rec = false;
    bool first_seen = false;
    bool is_fastq = true;
    while (gz_readline(gz, line, buf)) {
        if (line.empty()) continue;
        if (!first_seen) {
            first_seen = true;
            if (line[0] == '@') is_fastq = true;
            else if (line[0] == '>') is_fastq = false;
            else { bad_rec = true; break; }
        }
        if (is_fastq) {
            if (line[0] != '@' || !carina::gz_read_fastq_body(gz, seq, qual, buf)) { bad_rec = true; break; }
            for (char c : seq) bases.push_back(char_to_base(c));
            offsets.push_back(bases.size());
        } else {
            break;
        }
    }

    if (!bad_rec && first_seen && !is_fastq) {
        gzrewind(gz);
        bool in_rec = false;
        while (gz_readline(gz, line, buf)) {
            if (line.empty()) continue;
            if (line[0] == '>') {
                if (in_rec) offsets.push_back(bases.size());
                in_rec = true;
            } else if (line[0] == '@') {
                bad_rec = true; // FASTQ record inside FASTA
                break;
            } else if (in_rec) {
                for (char c : line) {
                    if (c != ' ' && c != '\t') bases.push_back(char_to_base(c));
                }
            }
        }
        if (!bad_rec && in_rec) offsets.push_back(bases.size());
    }

    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    bool eof_ok = (gzeof(gz) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END);
    int close_rc = gzclose(gz);
    if (bad_rec || !eof_ok || close_rc != Z_OK) {
        std::cerr << "[ERROR] Corrupt or truncated input: " << path << "\n";
        return false;
    }
    return true;
}

inline int load_read_pool(const std::string& fq1, const std::string& fq2, ReadPool& pool) {
    pool.bases.clear();
    pool.offsets.clear();
    pool.offsets.push_back(0);
    pool.is_paired = !fq2.empty();
    pool.n_pairs = 0;

    if (!pool.is_paired) {
        if (!load_single_seqfile(fq1, pool.bases, pool.offsets)) {
            std::cerr << "[ERROR] Cannot open or parse input file: " << fq1 << "\n";
            return 2;
        }
        return 0;
    }

    std::vector<uint8_t> b1, b2;
    std::vector<uint64_t> o1{0}, o2{0};
    bool ok1 = false, ok2 = false;

    #pragma omp parallel sections num_threads(2)
    {
        #pragma omp section
        { ok1 = load_single_seqfile(fq1, b1, o1); }
        #pragma omp section
        { ok2 = load_single_seqfile(fq2, b2, o2); }
    }

    if (!ok1) {
        std::cerr << "[ERROR] Cannot open or parse R1 input file: " << fq1 << "\n";
        return 2;
    }
    if (!ok2) {
        std::cerr << "[ERROR] Cannot open or parse R2 input file: " << fq2 << "\n";
        return 2;
    }
    size_t n1 = o1.size() - 1;
    size_t n2 = o2.size() - 1;
    if (n1 != n2) {
        std::cerr << "[ERROR] Mismatched paired-end read counts: R1=" << n1 << " vs R2=" << n2 << "\n";
        return 2;
    }

    pool.n_pairs = n1;
    pool.bases.reserve(b1.size() + b2.size());
    pool.offsets.reserve(2 * n1 + 1);
    for (size_t i = 0; i < n1; ++i) {
        pool.bases.insert(pool.bases.end(), b1.begin() + static_cast<ptrdiff_t>(o1[i]),
                          b1.begin() + static_cast<ptrdiff_t>(o1[i + 1]));
        pool.offsets.push_back(pool.bases.size());
        pool.bases.insert(pool.bases.end(), b2.begin() + static_cast<ptrdiff_t>(o2[i]),
                          b2.begin() + static_cast<ptrdiff_t>(o2[i + 1]));
        pool.offsets.push_back(pool.bases.size());
    }
    return 0;
}

// ============================================================================
// Partitioned Open-Addressing Solid K-mer Table (256 shards, parallel build, 100% deterministic)
// ============================================================================
template <int NW>
struct SolidKmerEntry {
    Kmer<NW> key;
    uint32_t read_cnt;
    float cov;
    uint8_t flags;
};

template <int NW>
struct SolidKmerTable {
    static constexpr int N_SHARDS = 256;
    static constexpr uint32_t EMPTY_SLOT = 0xFFFFFFFFU;

    KmerGeom geom{};
    std::vector<SolidKmerEntry<NW>> entries;
    std::array<uint32_t, N_SHARDS + 1> shard_off{};

    struct ShardHash {
        std::vector<uint32_t> slots;
        uint32_t mask = 0;
    };
    std::array<ShardHash, N_SHARDS> hashes;

    inline uint32_t find_idx(const Kmer<NW>& canon) const noexcept {
        uint64_t h = canon.hash();
        uint32_t sh = static_cast<uint32_t>(h >> 56);
        const auto& ht = hashes[sh];
        if (ht.slots.empty()) return EMPTY_SLOT;
        uint32_t pos = static_cast<uint32_t>(h) & ht.mask;
        while (true) {
            uint32_t idx = ht.slots[pos];
            if (idx == EMPTY_SLOT) return EMPTY_SLOT;
            if (entries[idx].key == canon) return idx;
            pos = (pos + 1U) & ht.mask;
        }
    }

    void build_hashes() {
        #pragma omp parallel for schedule(dynamic, 4)
        for (int sh = 0; sh < N_SHARDS; ++sh) {
            uint32_t beg = shard_off[static_cast<size_t>(sh)];
            uint32_t end = shard_off[static_cast<size_t>(sh + 1)];
            uint32_t cnt = end - beg;
            auto& ht = hashes[static_cast<size_t>(sh)];
            ht.slots.clear();
            ht.mask = 0;
            if (cnt == 0) continue;
            uint32_t cap = 16;
            while (cap < cnt * 2U) cap <<= 1U;
            ht.slots.assign(cap, EMPTY_SLOT);
            ht.mask = cap - 1U;
            for (uint32_t idx = beg; idx < end; ++idx) {
                uint64_t h = entries[idx].key.hash();
                uint32_t pos = static_cast<uint32_t>(h) & ht.mask;
                while (ht.slots[pos] != EMPTY_SLOT) pos = (pos + 1U) & ht.mask;
                ht.slots[pos] = idx;
            }
        }
    }
};

// ============================================================================
// Stage 1: Spectral 21-mer Calibration + Poisson Solid Bound + Multi-k Ladder
// ============================================================================
struct SpectralProfile {
    bool is_null_noise = false;
    uint32_t l_p10 = 0, l_p50 = 0, l_p90 = 0, l_max = 0;
    uint64_t total_bp = 0;
    uint64_t n_reads = 0;
    uint32_t solid_valley = 2;
    uint32_t min_solid_k0 = 2;
    double lambda_hap = 0.0;
    double lambda_peak = 0.0;
    bool diploid_signal = false;
    double g_eff = 0.0;
    double est_err_rate = 0.005;
    std::vector<int> k_ladder;
    std::vector<double> avail_k;
};

inline double poisson_upper_tail(double mu, int m) noexcept {
    if (mu <= 0.0) return (m <= 0) ? 1.0 : 0.0;
    double term = std::exp(-mu);
    double cdf = term;
    for (int i = 1; i < m; ++i) {
        term *= mu / static_cast<double>(i);
        cdf += term;
    }
    return std::max(0.0, 1.0 - cdf);
}

inline SpectralProfile calibrate_spectrum(const ReadPool& pool, int n_threads) {
    SpectralProfile sp{};
    sp.n_reads = pool.n_reads();
    if (sp.n_reads == 0) { sp.is_null_noise = true; return sp; }

    std::vector<uint32_t> lens(sp.n_reads);
    uint64_t tot_bp = 0;
    for (size_t i = 0; i < sp.n_reads; ++i) {
        uint32_t l = pool.read_len(i);
        lens[i] = l;
        tot_bp += l;
    }
    sp.total_bp = tot_bp;
    std::sort(lens.begin(), lens.end());
    sp.l_p10 = lens[static_cast<size_t>(0.10 * static_cast<double>(lens.size() - 1))];
    sp.l_p50 = lens[static_cast<size_t>(0.50 * static_cast<double>(lens.size() - 1))];
    sp.l_p90 = lens[static_cast<size_t>(0.90 * static_cast<double>(lens.size() - 1))];
    sp.l_max = lens.back();

    if (sp.l_p90 < 21) { sp.is_null_noise = true; return sp; }

    constexpr int K0 = 21;
    constexpr int N_SHARDS = 256;
    const KmerGeom g0 = KmerGeom::make(K0, 1);

    int T = std::max(1, n_threads);
    std::vector<std::array<std::vector<uint64_t>, N_SHARDS>> tbufs(static_cast<size_t>(T));

    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        auto& local = tbufs[static_cast<size_t>(tid)];
        #pragma omp for schedule(dynamic, 4096)
        for (size_t ri = 0; ri < sp.n_reads; ++ri) {
            uint32_t rlen = pool.read_len(ri);
            if (rlen < static_cast<uint32_t>(K0)) continue;
            const uint8_t* ptr = pool.read_ptr(ri);
            uint64_t fwd = 0, rc = 0;
            int valid = 0;
            for (uint32_t j = 0; j < rlen; ++j) {
                uint8_t b = ptr[j];
                if (b >= 4) { valid = 0; fwd = 0; rc = 0; continue; }
                fwd = ((fwd << 2) | b) & g0.top_mask;
                rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << g0.top_shift);
                if (++valid >= K0) {
                    uint64_t ck = (fwd < rc) ? fwd : rc;
                    local[static_cast<size_t>(mix64(ck) >> 56)].push_back(ck);
                }
            }
        }
    }

    constexpr uint32_t MAX_HIST = 4096;
    std::vector<std::array<uint64_t, MAX_HIST + 1>> thist(static_cast<size_t>(T));
    for (auto& h : thist) h.fill(0);
    std::vector<uint64_t> t_over_cnt(static_cast<size_t>(T), 0);
    std::vector<uint64_t> t_over_mass(static_cast<size_t>(T), 0);
    std::vector<std::vector<uint64_t>> t_over_vals(static_cast<size_t>(T));

    #pragma omp parallel for num_threads(T) schedule(dynamic, 4)
    for (int sh = 0; sh < N_SHARDS; ++sh) {
        int tid = omp_get_thread_num();
        size_t sz = 0;
        for (int t = 0; t < T; ++t) sz += tbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)].size();
        std::vector<uint64_t> bucket;
        bucket.reserve(sz);
        for (int t = 0; t < T; ++t) {
            auto& v = tbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)];
            bucket.insert(bucket.end(), v.begin(), v.end());
            std::vector<uint64_t>().swap(v);
        }
        std::sort(bucket.begin(), bucket.end());
        size_t i = 0;
        while (i < bucket.size()) {
            size_t j = i + 1;
            while (j < bucket.size() && bucket[j] == bucket[i]) ++j;
            uint64_t c = static_cast<uint64_t>(j - i);
            if (c <= MAX_HIST) thist[static_cast<size_t>(tid)][static_cast<size_t>(c)]++;
            else {
                t_over_cnt[static_cast<size_t>(tid)]++;
                t_over_mass[static_cast<size_t>(tid)] += c;
                t_over_vals[static_cast<size_t>(tid)].push_back(c);
            }
            i = j;
        }
    }

    std::array<uint64_t, MAX_HIST + 1> hist{};
    hist.fill(0);
    uint64_t over_cnt = 0, over_mass = 0;
    std::vector<uint64_t> over_vals;
    for (int t = 0; t < T; ++t) {
        for (uint32_t c = 0; c <= MAX_HIST; ++c) hist[c] += thist[static_cast<size_t>(t)][c];
        over_cnt += t_over_cnt[static_cast<size_t>(t)];
        over_mass += t_over_mass[static_cast<size_t>(t)];
        over_vals.insert(over_vals.end(), t_over_vals[static_cast<size_t>(t)].begin(),
                         t_over_vals[static_cast<size_t>(t)].end());
    }

    uint64_t total_mass = over_mass;
    for (uint32_t c = 1; c <= MAX_HIST; ++c) {
        total_mass += static_cast<uint64_t>(c) * hist[c];
    }

    // Scale-invariant Poisson-tail null test:
    // Under uniform random DNA, canonical 21-mer count follows Poisson(lam_null = total_mass / 2^41).
    // For lam_null < 0.05 (up to ~10^11 k-mers), P_null(C >= 2 | C >= 1) < 0.05 so c_null_thr = 2;
    // for larger corpora, c_null_thr tracks the exact upper tail lam_null + 6*sqrt(lam_null) + 2.
    double lam_null = static_cast<double>(total_mass) / static_cast<double>(1ULL << 41);
    uint64_t c_null_thr = (lam_null < 0.05)
        ? 2ULL
        : static_cast<uint64_t>(std::ceil(lam_null + 6.0 * std::sqrt(lam_null) + 2.0));
    uint64_t n_above_null = 0, mass_above_null = 0;
    for (uint64_t cv : over_vals) {
        if (cv >= c_null_thr) { n_above_null++; mass_above_null += cv; }
    }
    for (uint32_t c = static_cast<uint32_t>(std::min<uint64_t>(c_null_thr, MAX_HIST + 1)); c <= MAX_HIST; ++c) {
        n_above_null += hist[c];
        mass_above_null += static_cast<uint64_t>(c) * hist[c];
    }
    double null_tail_frac = (lam_null < 0.05) ? lam_null : 1e-4;
    if (total_mass == 0 || n_above_null < 100 ||
        static_cast<double>(mass_above_null) / static_cast<double>(total_mass) < std::max(0.05, 5.0 * null_tail_frac)) {
        sp.is_null_noise = true;
        return sp;
    }

    // Pure global noise floor (NEVER drops lower-depth replicons alongside ultra-deep plasmids):
    // Sequencing errors are removed by LOCAL relative coverage in read correction and graph simplification.
    sp.solid_valley = 2;
    sp.min_solid_k0 = 2;
    sp.diploid_signal = false;

    // Unbounded unique-kmer-weighted depth estimate (strictly for multi-k ladder sizing; never used as a filter):
    uint64_t solid_uniq = over_cnt;
    for (uint32_t c = 2; c <= MAX_HIST; ++c) solid_uniq += hist[c];
    uint64_t err_mass = hist[1];
    double f_err = static_cast<double>(err_mass) / std::max(1.0, static_cast<double>(total_mass));
    sp.est_err_rate = std::clamp(1.0 - std::pow(std::max(0.01, 1.0 - f_err), 1.0 / K0), 0.0005, 0.05);
    sp.g_eff = static_cast<double>(solid_uniq);

    // Occurrence-weighted median depth across c >= 2 (unbounded: hist[2..4096] + sorted over_vals):
    // Immune to recurring error k-mers even at 500x-20,000x with 1-2% errors; used solely for k_ladder sizing.
    uint64_t solid_mass = over_mass;
    for (uint32_t c = 2; c <= MAX_HIST; ++c) solid_mass += static_cast<uint64_t>(c) * hist[c];
    uint64_t med_depth = 2;
    if (solid_mass > 0) {
        uint64_t acc = 0;
        bool found = false;
        for (uint32_t c = 2; c <= MAX_HIST; ++c) {
            acc += static_cast<uint64_t>(c) * hist[c];
            if (acc * 2 >= solid_mass) { med_depth = c; found = true; break; }
        }
        if (!found && !over_vals.empty()) {
            std::sort(over_vals.begin(), over_vals.end());
            for (uint64_t cv : over_vals) {
                acc += cv;
                if (acc * 2 >= solid_mass) { med_depth = cv; break; }
            }
        }
    }
    sp.lambda_peak = static_cast<double>(med_depth);
    sp.lambda_hap = static_cast<double>(med_depth);

    int k0 = static_cast<int>(std::ceil(std::log(std::max(1e4, sp.g_eff) / 1e-3) / std::log(4.0)));
    if (k0 < 21) k0 = 21;
    if ((k0 & 1) == 0) k0++;

    double eff_eps = std::max(0.0008, sp.est_err_rate * 0.45);
    int k_cap = std::min(251, static_cast<int>(std::floor(0.78 * static_cast<double>(sp.l_p50))));
    if ((k_cap & 1) == 0) k_cap--;
    if (k_cap < k0) k_cap = k0;

    auto calc_avail = [&](int kc) -> double {
        double a = 0.0;
        for (uint32_t l : lens) {
            if (l >= static_cast<uint32_t>(kc)) a += static_cast<double>(l - kc + 1);
        }
        return std::max(1.0, a);
    };
    double k0_avail = calc_avail(K0);

    int k_max = k0;
    for (int kc = k0; kc <= k_cap; kc += 2) {
        double ratio = calc_avail(kc) / k0_avail;
        double d_hap = sp.lambda_hap * ratio * std::pow(1.0 - eff_eps, static_cast<double>(kc - K0));
        if (d_hap >= 5.0) k_max = kc;
    }

    sp.k_ladder.clear();
    sp.k_ladder.push_back(k0);
    if (k_max > k0) {
        int span = k_max - k0;
        int n_steps = 3;
        if (span <= 24) n_steps = 2;
        else if (span <= 50) n_steps = 3;
        else if (span <= 120) n_steps = 4;
        else n_steps = 5;
        double r = std::pow(static_cast<double>(k_max) / static_cast<double>(k0), 1.0 / n_steps);
        for (int s = 1; s < n_steps; ++s) {
            int ks = static_cast<int>(std::round(static_cast<double>(k0) * std::pow(r, s)));
            if ((ks & 1) == 0) ks++;
            if (ks > sp.k_ladder.back() + 6 && ks < k_max - 6) sp.k_ladder.push_back(ks);
        }
        if (sp.k_ladder.back() != k_max) sp.k_ladder.push_back(k_max);
    }

    sp.avail_k.clear();
    for (int kc : sp.k_ladder) sp.avail_k.push_back(calc_avail(kc));
    return sp;
}

// ============================================================================
// Stage 2: Strand-Symmetric Full-Window Solid-k-mer 1-bp Read Error Correction
// ============================================================================
inline uint64_t correct_reads_solid_kmer(ReadPool& pool, const SpectralProfile& sp, int n_threads) {
    int k_ec = static_cast<int>(std::floor(0.42 * static_cast<double>(sp.l_p50)));
    k_ec = std::clamp(k_ec, 21, 31);
    if ((k_ec & 1) == 0) k_ec--;
    if (static_cast<uint32_t>(k_ec) > sp.l_p50) return 0;

    const KmerGeom g = KmerGeom::make(k_ec, 1);
    constexpr int N_SHARDS = 256;
    const int T = std::max(1, n_threads);
    const size_t n_reads = pool.n_reads();

    std::vector<std::array<std::vector<uint64_t>, N_SHARDS>> tbufs(static_cast<size_t>(T));
    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        auto& local = tbufs[static_cast<size_t>(tid)];
        #pragma omp for schedule(dynamic, 4096)
        for (size_t ri = 0; ri < n_reads; ++ri) {
            uint32_t rlen = pool.read_len(ri);
            if (rlen < static_cast<uint32_t>(k_ec)) continue;
            const uint8_t* ptr = pool.read_ptr(ri);
            uint64_t fwd = 0, rc = 0;
            int valid = 0;
            for (uint32_t j = 0; j < rlen; ++j) {
                uint8_t b = ptr[j];
                if (b >= 4) { valid = 0; fwd = 0; rc = 0; continue; }
                fwd = ((fwd << 2) | b) & g.top_mask;
                rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << g.top_shift);
                if (++valid >= k_ec) {
                    uint64_t ck = (fwd < rc) ? fwd : rc;
                    local[static_cast<size_t>(mix64(ck) >> 56)].push_back(ck);
                }
            }
        }
    }

    const uint32_t c_weak = 2U;
    const uint32_t c_confirm = 3U;

    struct ECShard {
        std::vector<uint64_t> keys;
        std::vector<uint32_t> vals;
        uint32_t mask = 0;
        inline uint32_t lookup(uint64_t ck) const noexcept {
            if (keys.empty()) return 0;
            uint32_t pos = static_cast<uint32_t>(mix64(ck)) & mask;
            while (true) {
                uint64_t k = keys[pos];
                if (k == 0xFFFFFFFFFFFFFFFFULL) return 0;
                if (k == ck) return vals[pos];
                pos = (pos + 1U) & mask;
            }
        }
    };
    std::array<ECShard, N_SHARDS> table;

    #pragma omp parallel for num_threads(T) schedule(dynamic, 4)
    for (int sh = 0; sh < N_SHARDS; ++sh) {
        size_t sz = 0;
        for (int t = 0; t < T; ++t) sz += tbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)].size();
        std::vector<uint64_t> bucket;
        bucket.reserve(sz);
        for (int t = 0; t < T; ++t) {
            auto& v = tbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)];
            bucket.insert(bucket.end(), v.begin(), v.end());
            std::vector<uint64_t>().swap(v);
        }
        std::sort(bucket.begin(), bucket.end());
        std::vector<std::pair<uint64_t, uint32_t>> solid;
        size_t i = 0;
        while (i < bucket.size()) {
            size_t j = i + 1;
            while (j < bucket.size() && bucket[j] == bucket[i]) ++j;
            uint32_t cnt = static_cast<uint32_t>(std::min<size_t>(j - i, 1000000U));
            if (cnt >= c_weak) solid.emplace_back(bucket[i], cnt);
            i = j;
        }
        if (solid.empty()) continue;
        uint32_t cap = 16;
        while (cap < solid.size() * 2U) cap <<= 1U;
        auto& ht = table[static_cast<size_t>(sh)];
        ht.keys.assign(cap, 0xFFFFFFFFFFFFFFFFULL);
        ht.vals.assign(cap, 0);
        ht.mask = cap - 1U;
        for (const auto& kv : solid) {
            uint32_t pos = static_cast<uint32_t>(mix64(kv.first)) & ht.mask;
            while (ht.keys[pos] != 0xFFFFFFFFFFFFFFFFULL) pos = (pos + 1U) & ht.mask;
            ht.keys[pos] = kv.first;
            ht.vals[pos] = kv.second;
        }
    }

    auto query_kmer = [&](const uint8_t* s, int pos) noexcept -> uint32_t {
        uint64_t fwd = 0, rc = 0;
        for (int i = 0; i < k_ec; ++i) {
            uint8_t b = s[pos + i];
            if (b >= 4) return 0;
            fwd = ((fwd << 2) | b) & g.top_mask;
            rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << g.top_shift);
        }
        uint64_t ck = (fwd < rc) ? fwd : rc;
        return table[static_cast<size_t>(mix64(ck) >> 56)].lookup(ck);
    };

    std::vector<uint64_t> t_fixed(static_cast<size_t>(T), 0);

    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        std::vector<uint8_t> work;
        std::vector<uint32_t> kcnt;
        #pragma omp for schedule(dynamic, 2048)
        for (size_t ri = 0; ri < n_reads; ++ri) {
            int rlen = static_cast<int>(pool.read_len(ri));
            if (rlen < k_ec + 2) continue;
            uint8_t* orig = pool.read_ptr_mut(ri);

            bool flipped = false;
            for (int i = 0; i < rlen; ++i) {
                uint8_t a = orig[i];
                uint8_t b = (orig[rlen - 1 - i] < 4) ? static_cast<uint8_t>(orig[rlen - 1 - i] ^ 3U) : BASE_N;
                if (a != b) { if (b < a) flipped = true; break; }
            }
            work.resize(static_cast<size_t>(rlen));
            if (!flipped) std::memcpy(work.data(), orig, static_cast<size_t>(rlen));
            else {
                for (int i = 0; i < rlen; ++i) {
                    uint8_t b = orig[rlen - 1 - i];
                    work[static_cast<size_t>(i)] = (b < 4) ? static_cast<uint8_t>(b ^ 3U) : BASE_N;
                }
            }

            int n_km = rlen - k_ec + 1;
            kcnt.resize(static_cast<size_t>(n_km));
            std::vector<uint32_t> tmp_c(static_cast<size_t>(n_km));
            for (int i = 0; i < n_km; ++i) {
                uint32_t c = query_kmer(work.data(), i);
                kcnt[static_cast<size_t>(i)] = c;
                tmp_c[static_cast<size_t>(i)] = c;
            }
            std::nth_element(tmp_c.begin(), tmp_c.begin() + (n_km / 2), tmp_c.end());
            uint32_t r_med = tmp_c[static_cast<size_t>(n_km / 2)];
            // Local relative-coverage error threshold for this read (15x below the read's own median depth, min 2):
            // handles 30x chromosomes and 50,000x 1%-error plasmids simultaneously in the same library!
            uint32_t loc_weak = std::max<uint32_t>(c_weak, r_med / 15U);
            uint32_t loc_confirm = std::max<uint32_t>(c_confirm, r_med / 4U);
            int n_solid = 0;
            for (int i = 0; i < n_km; ++i) if (kcnt[static_cast<size_t>(i)] >= loc_weak) n_solid++;
            if (n_solid == 0 || n_solid == n_km) continue;

            int max_fixes = std::max(2, rlen / 25);
            int fixes = 0;

            auto try_fix_pos = [&](int p) -> bool {
                uint8_t cur_b = work[static_cast<size_t>(p)];
                int k_lo = std::max(0, p - k_ec + 1);
                int k_hi = std::min(n_km - 1, p);
                for (int ki = k_lo; ki <= k_hi; ++ki) {
                    if (kcnt[static_cast<size_t>(ki)] >= loc_weak) return false;
                }
                int best_b = -1, n_good = 0;
                for (uint8_t alt = 0; alt < 4; ++alt) {
                    if (alt == cur_b) continue;
                    work[static_cast<size_t>(p)] = alt;
                    bool all_solid = true;
                    uint32_t max_c = 0;
                    for (int ki = k_lo; ki <= k_hi; ++ki) {
                        uint32_t c = query_kmer(work.data(), ki);
                        if (c < loc_weak) { all_solid = false; break; }
                        if (c > max_c) max_c = c;
                    }
                    if (all_solid && max_c >= loc_confirm) { n_good++; best_b = static_cast<int>(alt); }
                }
                work[static_cast<size_t>(p)] = cur_b;
                if (n_good == 1 && best_b >= 0) {
                    work[static_cast<size_t>(p)] = static_cast<uint8_t>(best_b);
                    for (int ki = k_lo; ki <= k_hi; ++ki) kcnt[static_cast<size_t>(ki)] = query_kmer(work.data(), ki);
                    return true;
                }
                return false;
            };

            for (int pass = 0; pass < 2 && fixes < max_fixes; ++pass) {
                bool changed = false;
                for (int i = 0; i + 1 < n_km && fixes < max_fixes; ++i) {
                    if (kcnt[static_cast<size_t>(i)] >= loc_weak && kcnt[static_cast<size_t>(i + 1)] < loc_weak) {
                        int p = i + k_ec;
                        if (p < rlen && try_fix_pos(p)) { fixes++; changed = true; }
                    }
                }
                for (int i = n_km - 1; i > 0 && fixes < max_fixes; --i) {
                    if (kcnt[static_cast<size_t>(i)] >= loc_weak && kcnt[static_cast<size_t>(i - 1)] < loc_weak) {
                        int p = i - 1;
                        if (p >= 0 && try_fix_pos(p)) { fixes++; changed = true; }
                    }
                }
                if (!changed) break;
            }

            if (fixes > 0) {
                t_fixed[static_cast<size_t>(tid)] += static_cast<uint64_t>(fixes);
                if (!flipped) std::memcpy(orig, work.data(), static_cast<size_t>(rlen));
                else {
                    for (int i = 0; i < rlen; ++i) {
                        uint8_t b = work[static_cast<size_t>(rlen - 1 - i)];
                        orig[i] = (b < 4) ? static_cast<uint8_t>(b ^ 3U) : BASE_N;
                    }
                }
            }
        }
    }

    uint64_t tot = 0;
    for (auto v : t_fixed) tot += v;
    return tot;
}

// ============================================================================
// Stage 3 & 4: Bidirected Compacted Unitig Graph + Mercy Bridges + Simplification
// ============================================================================
struct Unitig {
    std::string seq;
    float cov = 1.0f;
    bool is_circular = false;
};

struct BidirectedGraph {
    int k = 21;
    std::vector<Unitig> unitigs;
    std::vector<std::vector<uint32_t>> out_adj;
    std::vector<std::vector<uint32_t>> in_adj;

    inline size_t n_unitigs() const noexcept { return unitigs.size(); }
    inline uint32_t len_dir(uint32_t d) const noexcept {
        return static_cast<uint32_t>(unitigs[d >> 1].seq.size());
    }
    inline float cov_dir(uint32_t d) const noexcept { return unitigs[d >> 1].cov; }
    inline std::string seq_dir(uint32_t d) const {
        return (d & 1U) ? revcomp_str(unitigs[d >> 1].seq) : unitigs[d >> 1].seq;
    }

    void rebuild_edges() {
        const size_t U = unitigs.size();
        const size_t D = 2 * U;
        out_adj.assign(D, {});
        in_adj.assign(D, {});
        if (U == 0) return;

        const int ov = k - 1;
        struct PrefEntry { uint64_t h1, h2; uint32_t dir_id; };
        auto hash_sv = [](const std::string& s, size_t off, int len) noexcept -> std::pair<uint64_t, uint64_t> {
            uint64_t h1 = 14695981039346656037ULL;
            uint64_t h2 = 0x9e3779b97f4a7c15ULL;
            for (int i = 0; i < len; ++i) {
                uint64_t b = char_to_base(s[off + static_cast<size_t>(i)]);
                h1 = (h1 ^ b) * 1099511628211ULL;
                h2 = mix64(h2 ^ (b + 0x517cc1b727220a95ULL * static_cast<uint64_t>(i + 1)));
            }
            return {h1, h2};
        };

        std::vector<std::string> dir_seqs(D);
        std::vector<PrefEntry> prefs(D);
        #pragma omp parallel for schedule(static)
        for (size_t u = 0; u < U; ++u) {
            dir_seqs[2 * u] = unitigs[u].seq;
            dir_seqs[2 * u + 1] = revcomp_str(unitigs[u].seq);
            auto p0 = hash_sv(dir_seqs[2 * u], 0, ov);
            prefs[2 * u] = {p0.first, p0.second, static_cast<uint32_t>(2 * u)};
            auto p1 = hash_sv(dir_seqs[2 * u + 1], 0, ov);
            prefs[2 * u + 1] = {p1.first, p1.second, static_cast<uint32_t>(2 * u + 1)};
        }

        std::sort(prefs.begin(), prefs.end(), [](const PrefEntry& a, const PrefEntry& b) {
            if (a.h1 != b.h1) return a.h1 < b.h1;
            if (a.h2 != b.h2) return a.h2 < b.h2;
            return a.dir_id < b.dir_id;
        });

        #pragma omp parallel for schedule(dynamic, 1024)
        for (size_t d = 0; d < D; ++d) {
            const auto& s = dir_seqs[d];
            if (static_cast<int>(s.size()) < k) continue;
            size_t suf_off = s.size() - static_cast<size_t>(ov);
            auto sh = hash_sv(s, suf_off, ov);
            PrefEntry key{sh.first, sh.second, 0};
            auto it = std::lower_bound(prefs.begin(), prefs.end(), key,
                [](const PrefEntry& a, const PrefEntry& b) {
                    if (a.h1 != b.h1) return a.h1 < b.h1;
                    return a.h2 < b.h2;
                });
            while (it != prefs.end() && it->h1 == sh.first && it->h2 == sh.second) {
                uint32_t d2 = it->dir_id;
                if (d2 != (static_cast<uint32_t>(d) ^ 1U)) {
                    const auto& s2 = dir_seqs[d2];
                    if (std::memcmp(s.data() + suf_off, s2.data(), static_cast<size_t>(ov)) == 0) {
                        out_adj[d].push_back(d2);
                    }
                }
                ++it;
            }
            std::sort(out_adj[d].begin(), out_adj[d].end());
        }

        for (size_t d = 0; d < D; ++d) {
            for (uint32_t d2 : out_adj[d]) in_adj[d2].push_back(static_cast<uint32_t>(d));
        }
        for (size_t d = 0; d < D; ++d) std::sort(in_adj[d].begin(), in_adj[d].end());
    }

    void compact(const std::vector<uint8_t>& alive) {
        const size_t U = unitigs.size();
        const int ov = k - 1;

        auto alive_out = [&](uint32_t d, uint32_t& uniq) -> int {
            int cnt = 0;
            for (uint32_t nb : out_adj[d]) if (alive[nb >> 1]) { uniq = nb; cnt++; }
            return cnt;
        };
        auto alive_in = [&](uint32_t d, uint32_t& uniq) -> int {
            int cnt = 0;
            for (uint32_t nb : in_adj[d]) if (alive[nb >> 1]) { uniq = nb; cnt++; }
            return cnt;
        };

        std::vector<uint8_t> visited(U, 0);
        std::vector<Unitig> next_unitigs;
        next_unitigs.reserve(U);

        auto is_linear_step = [&](uint32_t a, uint32_t& b) -> bool {
            uint32_t uo = 0, ui = 0;
            if (alive_out(a, uo) != 1) return false;
            if ((uo >> 1) == (a >> 1)) return false;
            if (alive_in(uo, ui) != 1 || ui != a) return false;
            b = uo;
            return true;
        };
        auto is_chain_start = [&](uint32_t d) -> bool {
            uint32_t ui = 0;
            if (alive_in(d, ui) != 1) return true;
            if ((ui >> 1) == (d >> 1)) return true;
            uint32_t uo = 0;
            if (alive_out(ui, uo) != 1 || uo != d) return true;
            return false;
        };

        auto emit_chain = [&](const std::vector<uint32_t>& chain, bool circ) {
            std::string seq = seq_dir(chain[0]);
            double wcov = static_cast<double>(len_dir(chain[0]) - static_cast<uint32_t>(ov)) * cov_dir(chain[0]);
            double wlen = static_cast<double>(len_dir(chain[0]) - static_cast<uint32_t>(ov));
            for (size_t i = 1; i < chain.size(); ++i) {
                std::string s = seq_dir(chain[i]);
                seq.append(s.data() + ov, s.size() - static_cast<size_t>(ov));
                double km = static_cast<double>(s.size() - static_cast<size_t>(ov));
                wcov += km * cov_dir(chain[i]);
                wlen += km;
            }
            Unitig utg;
            utg.seq = canonical_str(seq);
            utg.cov = static_cast<float>(wcov / std::max(1.0, wlen));
            utg.is_circular = circ;
            next_unitigs.push_back(std::move(utg));
        };

        for (size_t u = 0; u < U; ++u) {
            if (!alive[u] || visited[u]) continue;
            for (uint32_t s = 0; s < 2; ++s) {
                uint32_t d = static_cast<uint32_t>(2 * u + s);
                if (visited[u]) break;
                if (!is_chain_start(d)) continue;
                std::vector<uint32_t> chain;
                uint32_t cur = d;
                while (true) {
                    if (visited[cur >> 1]) break;
                    visited[cur >> 1] = 1;
                    chain.push_back(cur);
                    uint32_t nxt = 0;
                    if (!is_linear_step(cur, nxt)) break;
                    if (visited[nxt >> 1]) break;
                    cur = nxt;
                }
                if (!chain.empty()) emit_chain(chain, false);
            }
        }

        for (size_t u = 0; u < U; ++u) {
            if (!alive[u] || visited[u]) continue;
            std::vector<uint32_t> cyc;
            uint32_t cur = static_cast<uint32_t>(2 * u);
            while (!visited[cur >> 1]) {
                visited[cur >> 1] = 1;
                cyc.push_back(cur);
                uint32_t nxt = 0;
                if (!is_linear_step(cur, nxt)) break;
                cur = nxt;
            }
            if (!cyc.empty()) {
                if (cyc.size() > 1) {
                    size_t best_rot = 0;
                    std::string best_s = seq_dir(cyc[0]);
                    for (size_t r = 1; r < cyc.size(); ++r) {
                        std::string sr = seq_dir(cyc[r]);
                        if (sr < best_s) { best_s = std::move(sr); best_rot = r; }
                    }
                    std::rotate(cyc.begin(), cyc.begin() + static_cast<ptrdiff_t>(best_rot), cyc.end());
                }
                emit_chain(cyc, true);
            }
        }

        std::sort(next_unitigs.begin(), next_unitigs.end(),
                  [](const Unitig& a, const Unitig& b) { return a.seq < b.seq; });
        unitigs = std::move(next_unitigs);
        rebuild_edges();
    }
};

struct CleanSpan { uint16_t beg = 0; uint16_t end = 0; };
struct ReadCleanSpans {
    std::vector<CleanSpan> spans; // size = n_reads (1 longest clean span per read; zero malloc contention!)
};

template <int NW>
inline SolidKmerTable<NW> index_unitigs_table(const std::vector<Unitig>& unitigs, int k, int n_threads) {
    SolidKmerTable<NW> tbl;
    tbl.geom = KmerGeom::make(k, NW);
    constexpr int N_SHARDS = SolidKmerTable<NW>::N_SHARDS;
    const int T = std::max(1, n_threads);

    std::vector<std::array<std::vector<Kmer<NW>>, N_SHARDS>> tbufs(static_cast<size_t>(T));
    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        auto& local = tbufs[static_cast<size_t>(tid)];
        #pragma omp for schedule(dynamic, 128)
        for (size_t ui = 0; ui < unitigs.size(); ++ui) {
            const auto& s = unitigs[ui].seq;
            if (static_cast<int>(s.size()) < k) continue;
            Kmer<NW> fwd, rc;
            fwd.clear(); rc.clear();
            int valid = 0;
            for (size_t j = 0; j < s.size(); ++j) {
                uint8_t b = char_to_base(s[j]);
                if (b >= 4) { valid = 0; fwd.clear(); rc.clear(); continue; }
                fwd.push_back(b, tbl.geom.top_mask);
                rc.push_front(static_cast<uint8_t>(b ^ 3U), tbl.geom.top_shift);
                if (++valid >= k) {
                    Kmer<NW> ck = (fwd < rc) ? fwd : rc;
                    local[static_cast<size_t>(ck.hash() >> 56)].push_back(ck);
                }
            }
        }
    }

    std::array<std::vector<SolidKmerEntry<NW>>, N_SHARDS> sh_entries;
    #pragma omp parallel for num_threads(T) schedule(dynamic, 4)
    for (int sh = 0; sh < N_SHARDS; ++sh) {
        size_t sz = 0;
        for (int t = 0; t < T; ++t) sz += tbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)].size();
        std::vector<Kmer<NW>> bucket;
        bucket.reserve(sz);
        for (int t = 0; t < T; ++t) {
            auto& v = tbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)];
            bucket.insert(bucket.end(), v.begin(), v.end());
            std::vector<Kmer<NW>>().swap(v);
        }
        std::sort(bucket.begin(), bucket.end());
        bucket.erase(std::unique(bucket.begin(), bucket.end()), bucket.end());
        auto& out = sh_entries[static_cast<size_t>(sh)];
        out.reserve(bucket.size());
        for (const auto& km : bucket) out.push_back({km, 1U, 1.0f, 1U});
    }

    uint32_t off = 0;
    for (int sh = 0; sh < N_SHARDS; ++sh) {
        tbl.shard_off[static_cast<size_t>(sh)] = off;
        off += static_cast<uint32_t>(sh_entries[static_cast<size_t>(sh)].size());
    }
    tbl.shard_off[N_SHARDS] = off;
    tbl.entries.resize(off);
    #pragma omp parallel for num_threads(T) schedule(dynamic, 4)
    for (int sh = 0; sh < N_SHARDS; ++sh) {
        uint32_t beg = tbl.shard_off[static_cast<size_t>(sh)];
        const auto& src = sh_entries[static_cast<size_t>(sh)];
        if (!src.empty()) std::memcpy(tbl.entries.data() + beg, src.data(), src.size() * sizeof(SolidKmerEntry<NW>));
    }
    tbl.build_hashes();
    return tbl;
}

// ============================================================================
// First-Principles Mercy K-mer Dead-End-to-Dead-End Bridging (100% strand- & order-invariant!)
// Finds reads spanning a right dead-end (out_deg==0) to a left dead-end (in_deg==0) in G_{k0},
// recovering true depth-1 genomic valleys with ZERO sequencing error admission!
// ============================================================================
inline std::vector<Unitig> extract_mercy_bridges_k0(
    const ReadPool& pool,
    const BidirectedGraph& G0,
    int n_threads)
{
    const int k = G0.k;
    if (k > 31 || G0.unitigs.empty()) return {};
    const KmerGeom g = KmerGeom::make(k, 1);
    const size_t U = G0.n_unitigs();

    // Collect ONLY boundary k-mers of dead-end unitigs!
    // For each directed unitig d:
    //   if out_adj[d].empty() -> its LAST k-mer (directed!) is a RIGHT_DEAD_END
    //   if in_adj[d].empty()  -> its FIRST k-mer (directed!) is a LEFT_DEAD_END
    // Notice: if d has out_adj[d].empty(), then d^1 has in_adj[d^1].empty(), and revcomp(last(d)) == first(d^1)!
    // So storing directed boundary k-mers in a tiny hash table is 100% strand-symmetric!
    struct DeadEndSet {
        std::vector<uint64_t> keys;
        std::vector<uint8_t> flags; // bit 0: right dead-end (out_deg==0), bit 1: left dead-end (in_deg==0)
        uint32_t mask = 0;
        inline uint8_t query(uint64_t dk) const noexcept {
            if (keys.empty()) return 0;
            uint32_t p = static_cast<uint32_t>(mix64(dk)) & mask;
            while (true) {
                uint64_t x = keys[p];
                if (x == 0xFFFFFFFFFFFFFFFFULL) return 0;
                if (x == dk) return flags[p];
                p = (p + 1U) & mask;
            }
        }
    };

    auto encode_dir_kmer = [&](const std::string& s, size_t off) noexcept -> uint64_t {
        uint64_t v = 0;
        for (int i = 0; i < k; ++i) {
            uint8_t b = char_to_base(s[off + static_cast<size_t>(i)]);
            if (b >= 4) return 0xFFFFFFFFFFFFFFFFULL;
            v = ((v << 2) | b) & g.top_mask;
        }
        return v;
    };

    std::vector<std::pair<uint64_t, uint8_t>> de_list;
    de_list.reserve(U * 2);
    for (size_t u = 0; u < U; ++u) {
        if (static_cast<int>(G0.unitigs[u].seq.size()) < k) continue;
        for (uint32_t sr = 0; sr < 2; ++sr) {
            uint32_t d = static_cast<uint32_t>(2 * u + sr);
            bool rd = G0.out_adj[d].empty();
            bool ld = G0.in_adj[d].empty();
            if (!rd && !ld) continue;
            std::string s = G0.seq_dir(d);
            if (rd) {
                uint64_t dk = encode_dir_kmer(s, s.size() - static_cast<size_t>(k));
                if (dk != 0xFFFFFFFFFFFFFFFFULL) de_list.emplace_back(dk, 1U);
            }
            if (ld) {
                uint64_t dk = encode_dir_kmer(s, 0);
                if (dk != 0xFFFFFFFFFFFFFFFFULL) de_list.emplace_back(dk, 2U);
            }
        }
    }
    if (de_list.empty()) return {};

    DeadEndSet dset;
    uint32_t cap = 64;
    while (cap < de_list.size() * 4U) cap <<= 1U;
    dset.keys.assign(cap, 0xFFFFFFFFFFFFFFFFULL);
    dset.flags.assign(cap, 0);
    dset.mask = cap - 1U;
    for (const auto& kv : de_list) {
        uint32_t p = static_cast<uint32_t>(mix64(kv.first)) & dset.mask;
        while (dset.keys[p] != 0xFFFFFFFFFFFFFFFFULL && dset.keys[p] != kv.first) p = (p + 1U) & dset.mask;
        dset.keys[p] = kv.first;
        dset.flags[p] |= kv.second;
    }

    // Also build solid k0-mer table to verify intermediate k-mers are truly non-solid (absent from G0)
    SolidKmerTable<1> solid_tbl = index_unitigs_table<1>(G0.unitigs, k, n_threads);

    const int T = std::max(1, n_threads);
    const size_t n_reads = pool.n_reads();
    std::vector<std::vector<std::string>> t_bridges(static_cast<size_t>(T));

    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        auto& loc = t_bridges[static_cast<size_t>(tid)];
        std::vector<uint64_t> fwd_ks;
        std::vector<uint8_t> is_sol;
        std::vector<uint8_t> de_fl;

        #pragma omp for schedule(dynamic, 4096)
        for (size_t ri = 0; ri < n_reads; ++ri) {
            uint32_t rlen = pool.read_len(ri);
            if (rlen <= static_cast<uint32_t>(k + 1)) continue;
            const uint8_t* ptr = pool.read_ptr(ri);
            int n_km = static_cast<int>(rlen) - k + 1;
            fwd_ks.assign(static_cast<size_t>(n_km), 0xFFFFFFFFFFFFFFFFULL);
            is_sol.assign(static_cast<size_t>(n_km), 0);
            de_fl.assign(static_cast<size_t>(n_km), 0);

            uint64_t fwd = 0, rc = 0;
            int valid = 0;
            int n_de = 0;
            for (uint32_t j = 0; j < rlen; ++j) {
                uint8_t b = ptr[j];
                if (b >= 4) { valid = 0; fwd = 0; rc = 0; continue; }
                fwd = ((fwd << 2) | b) & g.top_mask;
                rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << g.top_shift);
                if (++valid >= k) {
                    int ki = static_cast<int>(j) + 1 - k;
                    fwd_ks[static_cast<size_t>(ki)] = fwd;
                    Kmer<1> ck;
                    ck.w[0] = (fwd < rc) ? fwd : rc;
                    if (solid_tbl.find_idx(ck) != SolidKmerTable<1>::EMPTY_SLOT) {
                        is_sol[static_cast<size_t>(ki)] = 1;
                        uint8_t fl = dset.query(fwd);
                        if (fl) { de_fl[static_cast<size_t>(ki)] = fl; n_de++; }
                    }
                }
            }
            if (n_de < 2) continue;

            // Find pairs (i, j) where i is a right dead-end (bit 0), j > i is a left dead-end (bit 1),
            // and EVERY position in (i+1 .. j-1) is valid (non-N) and non-solid!
            int i = 0;
            while (i < n_km) {
                if (de_fl[static_cast<size_t>(i)] & 1U) {
                    int j = i + 1;
                    bool gap_ok = true;
                    while (j < n_km && !is_sol[static_cast<size_t>(j)]) {
                        if (fwd_ks[static_cast<size_t>(j)] == 0xFFFFFFFFFFFFFFFFULL) { gap_ok = false; break; }
                        j++;
                    }
                    if (gap_ok && j > i + 1 && j < n_km && (de_fl[static_cast<size_t>(j)] & 2U)) {
                        // Extract exact bridging substring [i .. j + k - 1]
                        int slen = (j + k) - i;
                        std::string sub(static_cast<size_t>(slen), 'A');
                        for (int p = 0; p < slen; ++p) sub[static_cast<size_t>(p)] = base_to_char(ptr[i + p]);
                        loc.push_back(canonical_str(sub));
                    }
                    i = std::max(i + 1, j);
                } else {
                    i++;
                }
            }
        }
    }

    std::vector<std::string> all_b;
    for (auto& v : t_bridges) all_b.insert(all_b.end(), v.begin(), v.end());
    std::sort(all_b.begin(), all_b.end());
    all_b.erase(std::unique(all_b.begin(), all_b.end()), all_b.end());

    std::vector<Unitig> out;
    out.reserve(all_b.size());
    for (auto& s : all_b) out.push_back({std::move(s), 1.5f, false});
    return out;
}

template <int NW>
inline ReadCleanSpans find_clean_read_spans_impl(
    const ReadPool& pool,
    const std::vector<Unitig>& prev_unitigs,
    int k_prev,
    int k_next,
    int n_threads)
{
    ReadCleanSpans out;
    const size_t n_reads = pool.n_reads();
    out.spans.assign(n_reads, CleanSpan{0, 0});
    if (prev_unitigs.empty() || n_reads == 0) return out;

    SolidKmerTable<NW> tbl = index_unitigs_table<NW>(prev_unitigs, k_prev, n_threads);
    const KmerGeom g = tbl.geom;
    const int T = std::max(1, n_threads);
    (void)T;

    #pragma omp parallel for num_threads(T) schedule(dynamic, 4096)
    for (size_t ri = 0; ri < n_reads; ++ri) {
        uint32_t rlen = pool.read_len(ri);
        if (rlen < static_cast<uint32_t>(k_next)) continue;
        const uint8_t* ptr = pool.read_ptr(ri);
        Kmer<NW> fwd, rc;
        fwd.clear(); rc.clear();
        int valid = 0, run_beg = -1, run_end = -1;
        int best_beg = 0, best_end = 0;

        auto commit_run = [&]() {
            if (run_beg >= 0 && (run_end - run_beg) >= k_next && (run_end - run_beg) > (best_end - best_beg)) {
                best_beg = run_beg;
                best_end = run_end;
            }
            run_beg = -1;
        };

        for (uint32_t j = 0; j < rlen; ++j) {
            uint8_t b = ptr[j];
            if (b >= 4) { commit_run(); valid = 0; fwd.clear(); rc.clear(); continue; }
            fwd.push_back(b, g.top_mask);
            rc.push_front(static_cast<uint8_t>(b ^ 3U), g.top_shift);
            if (++valid >= k_prev) {
                Kmer<NW> ck = (fwd < rc) ? fwd : rc;
                bool hit = (tbl.find_idx(ck) != SolidKmerTable<NW>::EMPTY_SLOT);
                int km_start = static_cast<int>(j) + 1 - k_prev;
                int km_end = static_cast<int>(j) + 1;
                if (hit) {
                    if (run_beg < 0) run_beg = km_start;
                    run_end = km_end;
                } else {
                    commit_run();
                }
            }
        }
        commit_run();
        if (best_end - best_beg >= k_next) {
            out.spans[ri] = {static_cast<uint16_t>(best_beg), static_cast<uint16_t>(best_end)};
        }
    }
    return out;
}

template <int NW>
inline BidirectedGraph build_dbg_round_impl(
    const ReadPool& pool,
    const std::vector<Unitig>& prev_unitigs,
    const ReadCleanSpans& clean_spans,
    int k,
    uint32_t min_solid_k,
    bool require_prev_verified,
    float cov_scale_from_prev,
    int n_threads)
{
    SolidKmerTable<NW> tbl;
    tbl.geom = KmerGeom::make(k, NW);
    constexpr int N_SHARDS = SolidKmerTable<NW>::N_SHARDS;
    const int T = std::max(1, n_threads);
    const size_t n_reads = pool.n_reads();
    const bool has_spans = (clean_spans.spans.size() == n_reads);

    struct TaggedKmer { Kmer<NW> key; uint8_t src; };
    struct UtgKmer { Kmer<NW> key; float cov; };

    std::vector<std::array<std::vector<TaggedKmer>, N_SHARDS>> rbufs(static_cast<size_t>(T));
    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        auto& local = rbufs[static_cast<size_t>(tid)];
        #pragma omp for schedule(dynamic, 4096)
        for (size_t ri = 0; ri < n_reads; ++ri) {
            uint32_t rlen = pool.read_len(ri);
            if (rlen < static_cast<uint32_t>(k)) continue;
            const uint8_t* ptr = pool.read_ptr(ri);

            if (require_prev_verified) {
                if (!has_spans) continue;
                uint32_t b0 = clean_spans.spans[ri].beg;
                uint32_t e0 = clean_spans.spans[ri].end;
                if (e0 - b0 < static_cast<uint32_t>(k)) continue;
                Kmer<NW> fwd, rc;
                fwd.clear(); rc.clear();
                int valid = 0;
                for (uint32_t j = b0; j < e0; ++j) {
                    uint8_t b = ptr[j];
                    if (b >= 4) { valid = 0; fwd.clear(); rc.clear(); continue; }
                    fwd.push_back(b, tbl.geom.top_mask);
                    rc.push_front(static_cast<uint8_t>(b ^ 3U), tbl.geom.top_shift);
                    if (++valid >= k) {
                        Kmer<NW> ck = (fwd < rc) ? fwd : rc;
                        local[static_cast<size_t>(ck.hash() >> 56)].push_back({ck, 1U});
                    }
                }
            } else {
                Kmer<NW> fwd, rc;
                fwd.clear(); rc.clear();
                int valid = 0;
                for (uint32_t j = 0; j < rlen; ++j) {
                    uint8_t b = ptr[j];
                    if (b >= 4) { valid = 0; fwd.clear(); rc.clear(); continue; }
                    fwd.push_back(b, tbl.geom.top_mask);
                    rc.push_front(static_cast<uint8_t>(b ^ 3U), tbl.geom.top_shift);
                    if (++valid >= k) {
                        Kmer<NW> ck = (fwd < rc) ? fwd : rc;
                        local[static_cast<size_t>(ck.hash() >> 56)].push_back({ck, 0U});
                    }
                }
            }
        }
    }

    std::vector<std::array<std::vector<UtgKmer>, N_SHARDS>> ubufs(static_cast<size_t>(T));
    if (!prev_unitigs.empty()) {
        #pragma omp parallel num_threads(T)
        {
            int tid = omp_get_thread_num();
            auto& local = ubufs[static_cast<size_t>(tid)];
            #pragma omp for schedule(dynamic, 128)
            for (size_t ui = 0; ui < prev_unitigs.size(); ++ui) {
                const auto& s = prev_unitigs[ui].seq;
                if (static_cast<int>(s.size()) < k) continue;
                float ucov = std::max(1.0f, prev_unitigs[ui].cov * cov_scale_from_prev);
                Kmer<NW> fwd, rc;
                fwd.clear(); rc.clear();
                int valid = 0;
                for (size_t j = 0; j < s.size(); ++j) {
                    uint8_t b = char_to_base(s[j]);
                    if (b >= 4) { valid = 0; fwd.clear(); rc.clear(); continue; }
                    fwd.push_back(b, tbl.geom.top_mask);
                    rc.push_front(static_cast<uint8_t>(b ^ 3U), tbl.geom.top_shift);
                    if (++valid >= k) {
                        Kmer<NW> ck = (fwd < rc) ? fwd : rc;
                        local[static_cast<size_t>(ck.hash() >> 56)].push_back({ck, ucov});
                    }
                }
            }
        }
    }

    std::array<std::vector<SolidKmerEntry<NW>>, N_SHARDS> sh_entries;
    #pragma omp parallel for num_threads(T) schedule(dynamic, 4)
    for (int sh = 0; sh < N_SHARDS; ++sh) {
        size_t rsz = 0, usz = 0;
        for (int t = 0; t < T; ++t) {
            rsz += rbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)].size();
            usz += ubufs[static_cast<size_t>(t)][static_cast<size_t>(sh)].size();
        }
        std::vector<TaggedKmer> rb;
        rb.reserve(rsz);
        for (int t = 0; t < T; ++t) {
            auto& v = rbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)];
            rb.insert(rb.end(), v.begin(), v.end());
            std::vector<TaggedKmer>().swap(v);
        }
        std::sort(rb.begin(), rb.end(), [](const TaggedKmer& a, const TaggedKmer& b) { return a.key < b.key; });

        std::vector<UtgKmer> ub;
        ub.reserve(usz);
        for (int t = 0; t < T; ++t) {
            auto& v = ubufs[static_cast<size_t>(t)][static_cast<size_t>(sh)];
            ub.insert(ub.end(), v.begin(), v.end());
            std::vector<UtgKmer>().swap(v);
        }
        std::sort(ub.begin(), ub.end(), [](const UtgKmer& a, const UtgKmer& b) { return a.key < b.key; });

        auto& out = sh_entries[static_cast<size_t>(sh)];
        size_t ri = 0, ui = 0;
        while (ri < rb.size() || ui < ub.size()) {
            Kmer<NW> cur_k;
            if (ui >= ub.size() || (ri < rb.size() && rb[ri].key < ub[ui].key)) cur_k = rb[ri].key;
            else cur_k = ub[ui].key;

            uint32_t rcnt = 0;
            uint8_t flags = 0;
            while (ri < rb.size() && rb[ri].key == cur_k) {
                rcnt++;
                if (rb[ri].src) flags |= 2U;
                ri++;
            }
            float ucov_max = 0.0f;
            bool in_utg = false;
            while (ui < ub.size() && ub[ui].key == cur_k) {
                in_utg = true;
                if (ub[ui].cov > ucov_max) ucov_max = ub[ui].cov;
                ui++;
            }
            if (in_utg) flags |= 1U;

            bool keep = in_utg ||
                        (require_prev_verified ? ((flags & 2U) && rcnt >= 1) : (rcnt >= min_solid_k));
            if (keep) {
                float cov = (rcnt >= min_solid_k)
                    ? static_cast<float>(rcnt)
                    : (in_utg ? std::max(static_cast<float>(rcnt), ucov_max) : static_cast<float>(rcnt));
                out.push_back({cur_k, rcnt, cov, flags});
            }
        }
    }

    uint32_t total_n = 0;
    for (int sh = 0; sh < N_SHARDS; ++sh) {
        tbl.shard_off[static_cast<size_t>(sh)] = total_n;
        total_n += static_cast<uint32_t>(sh_entries[static_cast<size_t>(sh)].size());
    }
    tbl.shard_off[N_SHARDS] = total_n;
    tbl.entries.resize(total_n);
    #pragma omp parallel for num_threads(T) schedule(dynamic, 4)
    for (int sh = 0; sh < N_SHARDS; ++sh) {
        uint32_t beg = tbl.shard_off[static_cast<size_t>(sh)];
        const auto& src = sh_entries[static_cast<size_t>(sh)];
        if (!src.empty()) std::memcpy(tbl.entries.data() + beg, src.data(), src.size() * sizeof(SolidKmerEntry<NW>));
    }
    tbl.build_hashes();

    BidirectedGraph G;
    G.k = k;
    if (total_n == 0) return G;

    std::vector<uint8_t> out_mask(total_n, 0), in_mask(total_n, 0);
    const KmerGeom g = tbl.geom;

    #pragma omp parallel for num_threads(T) schedule(dynamic, 8192)
    for (uint32_t idx = 0; idx < total_n; ++idx) {
        Kmer<NW> fwd = tbl.entries[idx].key;
        Kmer<NW> rc = revcomp_kmer(fwd, g);
        uint8_t om = 0, im = 0;
        for (uint8_t b = 0; b < 4; ++b) {
            Kmer<NW> nf = fwd, nr = rc;
            nf.push_back(b, g.top_mask);
            nr.push_front(static_cast<uint8_t>(b ^ 3U), g.top_shift);
            if (tbl.find_idx((nf < nr) ? nf : nr) != SolidKmerTable<NW>::EMPTY_SLOT) om |= static_cast<uint8_t>(1U << b);

            Kmer<NW> pf = fwd, pr = rc;
            pf.push_front(b, g.top_shift);
            pr.push_back(static_cast<uint8_t>(b ^ 3U), g.top_mask);
            if (tbl.find_idx((pf < pr) ? pf : pr) != SolidKmerTable<NW>::EMPTY_SLOT) im |= static_cast<uint8_t>(1U << b);
        }
        out_mask[idx] = om;
        in_mask[idx] = im;
    }

    auto get_out_mask = [&](uint32_t idx, bool rev) noexcept -> uint8_t {
        if (!rev) return out_mask[idx];
        uint8_t im = in_mask[idx], r = 0;
        if (im & 1U) r |= 8U;
        if (im & 2U) r |= 4U;
        if (im & 4U) r |= 2U;
        if (im & 8U) r |= 1U;
        return r;
    };
    auto get_in_mask = [&](uint32_t idx, bool rev) noexcept -> uint8_t {
        if (!rev) return in_mask[idx];
        uint8_t om = out_mask[idx], r = 0;
        if (om & 1U) r |= 8U;
        if (om & 2U) r |= 4U;
        if (om & 4U) r |= 2U;
        if (om & 8U) r |= 1U;
        return r;
    };
    auto popcnt4 = [](uint8_t m) noexcept -> int { return __builtin_popcount(static_cast<unsigned>(m)); };
    auto first_bit4 = [](uint8_t m) noexcept -> uint8_t { return static_cast<uint8_t>(__builtin_ctz(static_cast<unsigned>(m))); };

    auto step_fwd = [&](const Kmer<NW>& cur_fwd, const Kmer<NW>& cur_rc, uint8_t b,
                        Kmer<NW>& nxt_fwd, Kmer<NW>& nxt_rc, uint32_t& nxt_idx, bool& nxt_rev) noexcept -> bool {
        nxt_fwd = cur_fwd; nxt_rc = cur_rc;
        nxt_fwd.push_back(b, g.top_mask);
        nxt_rc.push_front(static_cast<uint8_t>(b ^ 3U), g.top_shift);
        if (nxt_fwd < nxt_rc) { nxt_idx = tbl.find_idx(nxt_fwd); nxt_rev = false; }
        else { nxt_idx = tbl.find_idx(nxt_rc); nxt_rev = true; }
        return nxt_idx != SolidKmerTable<NW>::EMPTY_SLOT;
    };

    auto is_start_dir = [&](uint32_t idx, bool rev) noexcept -> bool {
        uint8_t im = get_in_mask(idx, rev);
        if (popcnt4(im) != 1) return true;
        uint8_t pb = first_bit4(im);
        Kmer<NW> fwd = rev ? revcomp_kmer(tbl.entries[idx].key, g) : tbl.entries[idx].key;
        Kmer<NW> rc = rev ? tbl.entries[idx].key : revcomp_kmer(tbl.entries[idx].key, g);
        fwd.push_front(pb, g.top_shift);
        rc.push_back(static_cast<uint8_t>(pb ^ 3U), g.top_mask);
        bool prev_rev = !(fwd < rc);
        uint32_t prev_idx = tbl.find_idx(prev_rev ? rc : fwd);
        if (prev_idx == SolidKmerTable<NW>::EMPTY_SLOT || prev_idx == idx) return true;
        return popcnt4(get_out_mask(prev_idx, prev_rev)) != 1;
    };

    std::vector<uint8_t> visited(total_n, 0);

    for (uint32_t idx = 0; idx < total_n; ++idx) {
        if (visited[idx]) continue;
        for (int sr = 0; sr < 2; ++sr) {
            if (visited[idx]) break;
            bool rev = (sr == 1);
            if (!is_start_dir(idx, rev)) continue;

            Kmer<NW> cur_fwd = rev ? revcomp_kmer(tbl.entries[idx].key, g) : tbl.entries[idx].key;
            Kmer<NW> cur_rc = rev ? tbl.entries[idx].key : revcomp_kmer(tbl.entries[idx].key, g);
            std::string seq = kmer_to_str(cur_fwd, g);
            double cov_sum = tbl.entries[idx].cov;
            uint32_t n_km = 1;
            visited[idx] = 1;

            uint32_t c_idx = idx;
            bool c_rev = rev;
            while (true) {
                uint8_t om = get_out_mask(c_idx, c_rev);
                if (popcnt4(om) != 1) break;
                uint8_t nb = first_bit4(om);
                Kmer<NW> nf, nr;
                uint32_t n_idx = 0;
                bool n_rev = false;
                if (!step_fwd(cur_fwd, cur_rc, nb, nf, nr, n_idx, n_rev)) break;
                if (n_idx == c_idx || visited[n_idx]) break;
                if (popcnt4(get_in_mask(n_idx, n_rev)) != 1) break;

                visited[n_idx] = 1;
                seq.push_back(base_to_char(nb));
                cov_sum += tbl.entries[n_idx].cov;
                n_km++;
                cur_fwd = nf; cur_rc = nr; c_idx = n_idx; c_rev = n_rev;
            }

            Unitig u;
            u.seq = canonical_str(seq);
            u.cov = static_cast<float>(cov_sum / static_cast<double>(n_km));
            u.is_circular = false;
            G.unitigs.push_back(std::move(u));
        }
    }

    for (uint32_t idx = 0; idx < total_n; ++idx) {
        if (visited[idx]) continue;
        std::vector<uint8_t> bases;
        std::vector<Kmer<NW>> kmers;
        double cov_sum = 0.0;

        uint32_t c_idx = idx;
        bool c_rev = false;
        Kmer<NW> cur_fwd = tbl.entries[idx].key;
        Kmer<NW> cur_rc = revcomp_kmer(cur_fwd, g);

        while (!visited[c_idx]) {
            visited[c_idx] = 1;
            kmers.push_back(cur_fwd);
            cov_sum += tbl.entries[c_idx].cov;
            uint8_t om = get_out_mask(c_idx, c_rev);
            if (popcnt4(om) != 1) break;
            uint8_t nb = first_bit4(om);
            bases.push_back(nb);
            Kmer<NW> nf, nr;
            uint32_t n_idx = 0;
            bool n_rev = false;
            if (!step_fwd(cur_fwd, cur_rc, nb, nf, nr, n_idx, n_rev)) break;
            cur_fwd = nf; cur_rc = nr; c_idx = n_idx; c_rev = n_rev;
        }
        if (kmers.empty()) continue;
        size_t best_r = 0;
        for (size_t r = 1; r < kmers.size(); ++r) if (kmers[r] < kmers[best_r]) best_r = r;
        std::string seq = kmer_to_str(kmers[best_r], g);
        for (size_t step = 0; step + 1 < kmers.size(); ++step) {
            seq.push_back(base_to_char(bases[(best_r + step) % bases.size()]));
        }
        Unitig u;
        u.seq = canonical_str(seq);
        u.cov = static_cast<float>(cov_sum / static_cast<double>(kmers.size()));
        u.is_circular = true;
        G.unitigs.push_back(std::move(u));
    }

    std::sort(G.unitigs.begin(), G.unitigs.end(),
              [](const Unitig& a, const Unitig& b) { return a.seq < b.seq; });
    G.rebuild_edges();
    return G;
}

inline int nw_for_k(int k) noexcept { return (2 * k + 63) / 64; }

inline ReadCleanSpans find_clean_read_spans(
    const ReadPool& pool, const std::vector<Unitig>& prev_unitigs,
    int k_prev, int k_next, int n_threads)
{
    switch (nw_for_k(k_prev)) {
        case 1: return find_clean_read_spans_impl<1>(pool, prev_unitigs, k_prev, k_next, n_threads);
        case 2: return find_clean_read_spans_impl<2>(pool, prev_unitigs, k_prev, k_next, n_threads);
        case 3: return find_clean_read_spans_impl<3>(pool, prev_unitigs, k_prev, k_next, n_threads);
        case 4: return find_clean_read_spans_impl<4>(pool, prev_unitigs, k_prev, k_next, n_threads);
        case 5: return find_clean_read_spans_impl<5>(pool, prev_unitigs, k_prev, k_next, n_threads);
        case 6: return find_clean_read_spans_impl<6>(pool, prev_unitigs, k_prev, k_next, n_threads);
        case 7: return find_clean_read_spans_impl<7>(pool, prev_unitigs, k_prev, k_next, n_threads);
        default: return find_clean_read_spans_impl<8>(pool, prev_unitigs, k_prev, k_next, n_threads);
    }
}

inline BidirectedGraph build_dbg_round(
    const ReadPool& pool,
    const std::vector<Unitig>& prev_unitigs,
    const ReadCleanSpans& clean_spans,
    int k,
    uint32_t min_solid_k,
    bool require_prev_verified,
    float cov_scale_from_prev,
    int n_threads)
{
    switch (nw_for_k(k)) {
        case 1: return build_dbg_round_impl<1>(pool, prev_unitigs, clean_spans, k, min_solid_k, require_prev_verified, cov_scale_from_prev, n_threads);
        case 2: return build_dbg_round_impl<2>(pool, prev_unitigs, clean_spans, k, min_solid_k, require_prev_verified, cov_scale_from_prev, n_threads);
        case 3: return build_dbg_round_impl<3>(pool, prev_unitigs, clean_spans, k, min_solid_k, require_prev_verified, cov_scale_from_prev, n_threads);
        case 4: return build_dbg_round_impl<4>(pool, prev_unitigs, clean_spans, k, min_solid_k, require_prev_verified, cov_scale_from_prev, n_threads);
        case 5: return build_dbg_round_impl<5>(pool, prev_unitigs, clean_spans, k, min_solid_k, require_prev_verified, cov_scale_from_prev, n_threads);
        case 6: return build_dbg_round_impl<6>(pool, prev_unitigs, clean_spans, k, min_solid_k, require_prev_verified, cov_scale_from_prev, n_threads);
        case 7: return build_dbg_round_impl<7>(pool, prev_unitigs, clean_spans, k, min_solid_k, require_prev_verified, cov_scale_from_prev, n_threads);
        default: return build_dbg_round_impl<8>(pool, prev_unitigs, clean_spans, k, min_solid_k, require_prev_verified, cov_scale_from_prev, n_threads);
    }
}

// ============================================================================
// Graph Simplification: Tips + 1-hop & 2-hop Diploid-Safe Bubbles + Cross-Links
// ============================================================================
inline double estimate_graph_lambda_1x(const BidirectedGraph& G) {
    std::vector<std::pair<double, uint64_t>> items;
    uint64_t tot_len = 0;
    size_t min_len = static_cast<size_t>(std::max(500, 3 * G.k));
    for (const auto& u : G.unitigs) {
        if (u.seq.size() >= min_len) {
            items.emplace_back(u.cov, u.seq.size());
            tot_len += u.seq.size();
        }
    }
    if (items.size() < 5) {
        items.clear(); tot_len = 0;
        for (const auto& u : G.unitigs) {
            items.emplace_back(u.cov, u.seq.size());
            tot_len += u.seq.size();
        }
    }
    if (items.empty()) return 1.0;
    std::sort(items.begin(), items.end());
    uint64_t acc = 0;
    for (const auto& it : items) {
        acc += it.second;
        if (acc * 2 >= tot_len) return std::max(1.0, it.first);
    }
    return std::max(1.0, items.back().first);
}

inline bool similar_bubble_seqs(const std::string& a, const std::string& b, double max_div = 0.12) {
    size_t la = a.size(), lb = b.size();
    if (la == 0 || lb == 0) return false;
    size_t lmax = std::max(la, lb);
    size_t max_ed = std::max<size_t>(2, static_cast<size_t>(std::ceil(max_div * static_cast<double>(lmax))));
    if (la > lb ? (la - lb > max_ed) : (lb - la > max_ed)) return false;

    if (la == lb) {
        size_t diff = 0;
        for (size_t i = 0; i < la; ++i) if (a[i] != b[i] && ++diff > max_ed) return false;
        return true;
    }

    const int band = static_cast<int>(max_ed);
    std::vector<int> prev(lb + 1, band + 1), cur(lb + 1, band + 1);
    for (size_t j = 0; j <= std::min(lb, static_cast<size_t>(band)); ++j) prev[j] = static_cast<int>(j);
    for (size_t i = 1; i <= la; ++i) {
        int j_lo = std::max(1, static_cast<int>(i) - band);
        int j_hi = std::min(static_cast<int>(lb), static_cast<int>(i) + band);
        std::fill(cur.begin() + std::max(0, j_lo - 1),
                  cur.begin() + std::min<int>(static_cast<int>(lb) + 1, j_hi + 2), band + 1);
        if (static_cast<int>(i) <= band) cur[0] = static_cast<int>(i);
        int row_min = band + 1;
        for (int j = j_lo; j <= j_hi; ++j) {
            int cost = (a[i - 1] == b[static_cast<size_t>(j - 1)]) ? 0 : 1;
            int v = std::min({prev[static_cast<size_t>(j)] + 1,
                              cur[static_cast<size_t>(j - 1)] + 1,
                              prev[static_cast<size_t>(j - 1)] + cost});
            cur[static_cast<size_t>(j)] = v;
            if (v < row_min) row_min = v;
        }
        if (row_min > band) return false;
        std::swap(prev, cur);
    }
    return prev[lb] <= band;
}

inline bool is_error_bubble_minor(double cov_major, double cov_minor) noexcept {
    if (cov_minor <= 0.0) return true;
    if (cov_minor >= cov_major) return false;
    double tot = cov_major + cov_minor;
    double f = cov_minor / tot;
    if (f >= 0.20) return false;
    double scale = (tot > 80.0) ? (80.0 / tot) : 1.0;
    double a = cov_major * scale;
    double b = cov_minor * scale;
    double llr = b * std::log(10.0) + a * std::log(0.5 / 0.95);
    return llr < -4.605;
}

inline void simplify_dbg(BidirectedGraph& G, bool is_final_round) {
    if (G.unitigs.empty()) return;
    const int k = G.k;
    const int ov = k - 1;

    for (int iter = 0; iter < 10; ++iter) {
        const size_t U = G.n_unitigs();
        if (U == 0) break;
        const double lam1x = std::max(1.5, estimate_graph_lambda_1x(G));

        std::vector<uint8_t> alive(U, 1);
        size_t removed = 0;

        // (a) Dead-end tip clipping
        const uint32_t tip_max_len = static_cast<uint32_t>(2 * k + 10);
        const uint32_t tip_lowcov_len = static_cast<uint32_t>(3 * k + 20);
        for (size_t u = 0; u < U; ++u) {
            uint32_t l = static_cast<uint32_t>(G.unitigs[u].seq.size());
            if (l > tip_lowcov_len) continue;
            float cov_u = G.unitigs[u].cov;

            bool clip = false;
            for (uint32_t s = 0; s < 2 && !clip; ++s) {
                uint32_t d = static_cast<uint32_t>(2 * u + s);
                if (!G.out_adj[d].empty()) continue;
                if (G.in_adj[d].empty()) {
                    if (l < static_cast<uint32_t>(2 * k) && cov_u < static_cast<float>(std::max(2.5, 0.30 * lam1x))) {
                        clip = true;
                    }
                    continue;
                }
                for (uint32_t p : G.in_adj[d]) {
                    if (G.out_adj[p].size() < 2) continue;
                    for (uint32_t sib : G.out_adj[p]) {
                        if (sib == d || (sib >> 1) == u) continue;
                        uint32_t lsib = G.len_dir(sib);
                        float csib = G.cov_dir(sib);
                        bool sib_better = (!G.out_adj[sib].empty() && (lsib >= l || csib >= cov_u)) ||
                                          (lsib > l && csib >= cov_u * 0.8f);
                        if (sib_better) {
                            if (l <= tip_max_len && (cov_u <= csib || cov_u < static_cast<float>(0.75 * lam1x))) {
                                clip = true; break;
                            }
                            if (l <= tip_lowcov_len && cov_u < static_cast<float>(0.35 * csib)) {
                                clip = true; break;
                            }
                        }
                    }
                    if (clip) break;
                }
            }
            if (clip) { alive[u] = 0; removed++; }
        }

        // (b) Error-only bubble popping (1-hop & 2-hop, strictly diploid-safe!)
        const uint32_t max_bub_len = static_cast<uint32_t>(2 * k + 80);
        const size_t D = 2 * U;
        for (size_t s = 0; s < D; ++s) {
            if (!alive[s >> 1] || G.out_adj[s].size() < 2) continue;
            struct Arm { uint32_t d1, d2, sink, len; float cov; };
            std::vector<Arm> arms;
            for (uint32_t a : G.out_adj[s]) {
                if (!alive[a >> 1] || (a >> 1) == (s >> 1)) continue;
                uint32_t la = G.len_dir(a);
                if (la > max_bub_len) continue;
                if (G.in_adj[a].size() == 1 && G.out_adj[a].size() == 1) {
                    uint32_t sink = G.out_adj[a][0];
                    if (alive[sink >> 1] && (sink >> 1) != (s >> 1) && (sink >> 1) != (a >> 1)) {
                        arms.push_back({a, 0xFFFFFFFFU, sink, la, G.cov_dir(a)});
                        if (G.in_adj[sink].size() == 1 && G.out_adj[sink].size() == 1) {
                            uint32_t t2 = G.out_adj[sink][0];
                            uint32_t l2 = la + G.len_dir(sink) - static_cast<uint32_t>(ov);
                            if (l2 <= max_bub_len && alive[t2 >> 1] && (t2 >> 1) != (s >> 1) &&
                                (t2 >> 1) != (a >> 1) && (t2 >> 1) != (sink >> 1)) {
                                arms.push_back({a, sink, t2, l2, std::max(G.cov_dir(a), G.cov_dir(sink))});
                            }
                        }
                    }
                }
            }
            if (arms.size() < 2) continue;
            std::sort(arms.begin(), arms.end(), [&](const Arm& x, const Arm& y) {
                if (x.sink != y.sink) return x.sink < y.sink;
                if (x.cov != y.cov) return x.cov > y.cov;
                if (x.d1 != y.d1) return G.unitigs[x.d1 >> 1].seq < G.unitigs[y.d1 >> 1].seq;
                return x.d2 < y.d2;
            });
            auto arm_seq = [&](const Arm& ar) -> std::string {
                std::string sq = G.seq_dir(ar.d1);
                if (ar.d2 != 0xFFFFFFFFU) {
                    std::string s2 = G.seq_dir(ar.d2);
                    sq.append(s2.data() + ov, s2.size() - static_cast<size_t>(ov));
                }
                return sq;
            };

            size_t i = 0;
            while (i < arms.size()) {
                size_t j = i + 1;
                while (j < arms.size() && arms[j].sink == arms[i].sink) ++j;
                if (j - i >= 2) {
                    for (size_t m = i + 1; m < j; ++m) {
                        if (!alive[arms[m].d1 >> 1]) continue;
                        if (arms[m].d2 != 0xFFFFFFFFU && !alive[arms[m].d2 >> 1]) continue;
                        std::string sm_seq = arm_seq(arms[m]);
                        for (size_t maj = i; maj < m; ++maj) {
                            if (!alive[arms[maj].d1 >> 1]) continue;
                            if (arms[maj].d2 != 0xFFFFFFFFU && !alive[arms[maj].d2 >> 1]) continue;
                            if ((arms[maj].d1 >> 1) == (arms[m].d1 >> 1)) continue;
                            if (!is_error_bubble_minor(arms[maj].cov, arms[m].cov)) continue;
                            if (similar_bubble_seqs(arm_seq(arms[maj]), sm_seq, 0.12)) {
                                alive[arms[m].d1 >> 1] = 0;
                                removed++;
                                if (arms[m].d2 != 0xFFFFFFFFU && alive[arms[m].d2 >> 1]) {
                                    alive[arms[m].d2 >> 1] = 0;
                                    removed++;
                                }
                                break;
                            }
                        }
                    }
                }
                i = j;
            }
        }

        // (c) Low-coverage chimeric cross-link pruning
        const uint32_t max_xlink_len = static_cast<uint32_t>(2 * k + 15);
        for (size_t u = 0; u < U; ++u) {
            if (!alive[u]) continue;
            uint32_t l = static_cast<uint32_t>(G.unitigs[u].seq.size());
            if (l > max_xlink_len) continue;
            float cov_u = G.unitigs[u].cov;
            uint32_t d = static_cast<uint32_t>(2 * u);
            if (G.in_adj[d].empty() || G.out_adj[d].empty()) continue;

            // Pure local relative-coverage cross-link check (no global lam1x ceiling!):
            // Prunes low-ratio error cross-links at BOTH 30x and 50,000x without harming lower-depth replicons.
            bool left_has_strong = true;
            for (uint32_t p : G.in_adj[d]) {
                if (!alive[p >> 1]) continue;
                float best_alt = 0.0f;
                for (uint32_t sib : G.out_adj[p]) {
                    if ((sib >> 1) != u && alive[sib >> 1]) best_alt = std::max(best_alt, G.cov_dir(sib));
                }
                if (best_alt < std::max(cov_u * 8.0f, 3.0f)) {
                    left_has_strong = false; break;
                }
            }
            bool right_has_strong = true;
            for (uint32_t q : G.out_adj[d]) {
                if (!alive[q >> 1]) continue;
                float best_alt = 0.0f;
                for (uint32_t sib : G.in_adj[q]) {
                    if ((sib >> 1) != u && alive[sib >> 1]) best_alt = std::max(best_alt, G.cov_dir(sib));
                }
                if (best_alt < std::max(cov_u * 8.0f, 3.0f)) {
                    right_has_strong = false; break;
                }
            }
            if (left_has_strong && right_has_strong) { alive[u] = 0; removed++; }
        }

        if (removed == 0) break;
        G.compact(alive);
    }

    if (is_final_round && !G.unitigs.empty()) {
        std::vector<uint8_t> alive(G.n_unitigs(), 1);
        size_t removed = 0;
        for (size_t u = 0; u < G.n_unitigs(); ++u) {
            uint32_t d = static_cast<uint32_t>(2 * u);
            if (G.in_adj[d].empty() && G.out_adj[d].empty()) {
                if (G.unitigs[u].seq.size() < static_cast<size_t>(std::max(180, 2 * k)) &&
                    G.unitigs[u].cov < 2.5f) {
                    alive[u] = 0;
                    removed++;
                }
            }
        }
        if (removed > 0) G.compact(alive);
    }
}

// ============================================================================
// Stage 5: Unbiased Per-Kmer Depth + Topological Repeats + Two-Tier exSPAnder
// ============================================================================
struct ReadHit {
    uint32_t dir_u = 0xFFFFFFFFU;
    int32_t start = 0;
    uint32_t dir_u2 = 0xFFFFFFFFU;
    int32_t start2 = 0;
    inline bool valid() const noexcept { return dir_u != 0xFFFFFFFFU; }
};

struct InsertStats {
    bool valid = false;
    bool is_rf = false;
    double mu = 300.0;
    double sigma = 50.0;
    double ins_lo = 50.0;
    double ins_hi = 500.0;
    double d_max = 500.0;
    uint64_t n_concordant = 0;
};

struct MateLink { uint32_t target; int32_t slack; };

struct ContigResult {
    std::vector<std::string> contigs;
    InsertStats ins_stats;
    double lambda_k1x = 1.0;
    size_t n_unitigs_pre_pe = 0;
    size_t n_anchors = 0;
    size_t n_resolved_joins = 0;
    size_t n_overlap_joins = 0;
};

template <int NW>
inline void map_reads_to_graph_impl(
    const ReadPool& pool,
    const BidirectedGraph& G,
    int n_threads,
    std::vector<ReadHit>& hits,
    std::vector<std::array<uint32_t, 3>>& single_read_triples,
    std::vector<uint64_t>& unitig_kmer_hits)
{
    const int k = G.k;
    const size_t U = G.n_unitigs();
    const size_t n_reads = pool.n_reads();
    hits.assign(n_reads, ReadHit{});
    single_read_triples.clear();
    unitig_kmer_hits.assign(U, 0);
    if (U == 0 || n_reads == 0) return;

    const KmerGeom g = KmerGeom::make(k, NW);
    constexpr int N_SHARDS = 256;
    const int T = std::max(1, n_threads);

    // 1. Exact k_max-mer -> (dir_u, pos) index
    struct KPos { Kmer<NW> key; uint32_t dir_u; uint32_t pos; };
    std::vector<std::array<std::vector<KPos>, N_SHARDS>> tbufs(static_cast<size_t>(T));
    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        auto& local = tbufs[static_cast<size_t>(tid)];
        #pragma omp for schedule(dynamic, 128)
        for (size_t u = 0; u < U; ++u) {
            const auto& s = G.unitigs[u].seq;
            if (static_cast<int>(s.size()) < k) continue;
            Kmer<NW> fwd, rc;
            fwd.clear(); rc.clear();
            int valid = 0;
            for (size_t j = 0; j < s.size(); ++j) {
                uint8_t b = char_to_base(s[j]);
                if (b >= 4) { valid = 0; fwd.clear(); rc.clear(); continue; }
                fwd.push_back(b, g.top_mask);
                rc.push_front(static_cast<uint8_t>(b ^ 3U), g.top_shift);
                if (++valid >= k) {
                    uint32_t upos = static_cast<uint32_t>(j + 1 - static_cast<size_t>(k));
                    if (fwd < rc) {
                        local[static_cast<size_t>(fwd.hash() >> 56)].push_back({fwd, static_cast<uint32_t>(2 * u), upos});
                    } else {
                        uint32_t rpos = static_cast<uint32_t>(s.size() - upos - static_cast<size_t>(k));
                        local[static_cast<size_t>(rc.hash() >> 56)].push_back({rc, static_cast<uint32_t>(2 * u + 1), rpos});
                    }
                }
            }
        }
    }

    struct KShard {
        enum : uint32_t { EMPTY = 0xFFFFFFFFU };
        std::vector<KPos> slots;
        uint32_t mask = 0;
        inline bool lookup(const Kmer<NW>& ck, uint32_t& dir_u, uint32_t& pos) const noexcept {
            if (slots.empty()) return false;
            uint32_t p = static_cast<uint32_t>(ck.hash()) & mask;
            while (true) {
                if (slots[p].dir_u == EMPTY) return false;
                if (slots[p].key == ck) { dir_u = slots[p].dir_u; pos = slots[p].pos; return true; }
                p = (p + 1U) & mask;
            }
        }
    };
    std::array<KShard, N_SHARDS> ktable;
    #pragma omp parallel for num_threads(T) schedule(dynamic, 4)
    for (int sh = 0; sh < N_SHARDS; ++sh) {
        size_t sz = 0;
        for (int t = 0; t < T; ++t) sz += tbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)].size();
        if (sz == 0) continue;
        uint32_t cap = 16;
        while (cap < sz * 2U) cap <<= 1U;
        auto& ht = ktable[static_cast<size_t>(sh)];
        ht.slots.resize(cap);
        for (auto& sl : ht.slots) sl.dir_u = KShard::EMPTY;
        ht.mask = cap - 1U;
        for (int t = 0; t < T; ++t) {
            auto& v = tbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)];
            for (const auto& kp : v) {
                uint32_t p = static_cast<uint32_t>(kp.key.hash()) & ht.mask;
                while (ht.slots[p].dir_u != KShard::EMPTY && !(ht.slots[p].key == kp.key)) p = (p + 1U) & ht.mask;
                if (ht.slots[p].dir_u == KShard::EMPTY) ht.slots[p] = kp;
            }
            std::vector<KPos>().swap(v);
        }
    }

    // 2. Unique 31-mer fallback index
    const int ks = std::min(31, k);
    const KmerGeom gs = KmerGeom::make(ks, 1);
    struct SPos { uint64_t key; uint32_t dir_u; uint32_t pos; };
    struct SShard {
        enum : uint32_t { EMPTY = 0xFFFFFFFFU };
        std::vector<SPos> slots;
        uint32_t mask = 0;
        inline bool lookup(uint64_t ck, uint32_t& dir_u, uint32_t& pos) const noexcept {
            if (slots.empty()) return false;
            uint32_t p = static_cast<uint32_t>(mix64(ck)) & mask;
            while (true) {
                uint32_t d = slots[p].dir_u;
                if (d == EMPTY) return false;
                if (slots[p].key == ck) { dir_u = d; pos = slots[p].pos; return true; }
                p = (p + 1U) & mask;
            }
        }
    };
    std::array<SShard, N_SHARDS> stable;
    {
        std::vector<std::array<std::vector<SPos>, N_SHARDS>> sbufs(static_cast<size_t>(T));
        #pragma omp parallel num_threads(T)
        {
            int tid = omp_get_thread_num();
            auto& local = sbufs[static_cast<size_t>(tid)];
            #pragma omp for schedule(dynamic, 128)
            for (size_t u = 0; u < U; ++u) {
                const auto& s = G.unitigs[u].seq;
                if (static_cast<int>(s.size()) < ks) continue;
                uint64_t fwd = 0, rc = 0;
                int valid = 0;
                for (size_t j = 0; j < s.size(); ++j) {
                    uint8_t b = char_to_base(s[j]);
                    if (b >= 4) { valid = 0; fwd = 0; rc = 0; continue; }
                    fwd = ((fwd << 2) | b) & gs.top_mask;
                    rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << gs.top_shift);
                    if (++valid >= ks) {
                        uint32_t upos = static_cast<uint32_t>(j + 1 - static_cast<size_t>(ks));
                        if (fwd < rc) {
                            local[static_cast<size_t>(mix64(fwd) >> 56)].push_back({fwd, static_cast<uint32_t>(2 * u), upos});
                        } else {
                            uint32_t rpos = static_cast<uint32_t>(s.size() - upos - static_cast<size_t>(ks));
                            local[static_cast<size_t>(mix64(rc) >> 56)].push_back({rc, static_cast<uint32_t>(2 * u + 1), rpos});
                        }
                    }
                }
            }
        }
        #pragma omp parallel for num_threads(T) schedule(dynamic, 4)
        for (int sh = 0; sh < N_SHARDS; ++sh) {
            size_t sz = 0;
            for (int t = 0; t < T; ++t) sz += sbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)].size();
            if (sz == 0) continue;
            std::vector<SPos> v;
            v.reserve(sz);
            for (int t = 0; t < T; ++t) {
                auto& b = sbufs[static_cast<size_t>(t)][static_cast<size_t>(sh)];
                v.insert(v.end(), b.begin(), b.end());
                std::vector<SPos>().swap(b);
            }
            std::sort(v.begin(), v.end(), [](const SPos& a, const SPos& b) { return a.key < b.key; });
            std::vector<SPos> uniq;
            uniq.reserve(v.size());
            size_t i = 0;
            while (i < v.size()) {
                size_t j = i + 1;
                while (j < v.size() && v[j].key == v[i].key) ++j;
                if (j - i == 1) uniq.push_back(v[i]);
                i = j;
            }
            if (uniq.empty()) continue;
            uint32_t cap = 16;
            while (cap < uniq.size() * 2U) cap <<= 1U;
            auto& ht = stable[static_cast<size_t>(sh)];
            ht.slots.resize(cap);
            for (auto& sl : ht.slots) sl.dir_u = SShard::EMPTY;
            ht.mask = cap - 1U;
            for (const auto& sp : uniq) {
                uint32_t p = static_cast<uint32_t>(mix64(sp.key)) & ht.mask;
                while (ht.slots[p].dir_u != SShard::EMPTY) p = (p + 1U) & ht.mask;
                ht.slots[p] = sp;
            }
        }
    }

    // 3. Map every read in parallel & count EVERY exact k_max-mer hit (100% length-unbiased!)
    std::vector<std::vector<std::array<uint32_t, 3>>> t_triples(static_cast<size_t>(T));
    std::vector<std::vector<uint64_t>> t_km(static_cast<size_t>(T), std::vector<uint64_t>(U, 0));

    #pragma omp parallel num_threads(T)
    {
        int tid = omp_get_thread_num();
        auto& loc_trip = t_triples[static_cast<size_t>(tid)];
        auto& loc_km = t_km[static_cast<size_t>(tid)];
        std::vector<std::pair<uint32_t, int32_t>> path_hits;

        #pragma omp for schedule(dynamic, 4096)
        for (size_t ri = 0; ri < n_reads; ++ri) {
            uint32_t rlen = pool.read_len(ri);
            const uint8_t* ptr = pool.read_ptr(ri);
            ReadHit best{};
            path_hits.clear();

            if (rlen >= static_cast<uint32_t>(k)) {
                Kmer<NW> fwd, rc;
                fwd.clear(); rc.clear();
                int valid = 0;

                for (uint32_t j = 0; j < rlen; ++j) {
                    uint8_t b = ptr[j];
                    if (b >= 4) { valid = 0; fwd.clear(); rc.clear(); continue; }
                    fwd.push_back(b, g.top_mask);
                    rc.push_front(static_cast<uint8_t>(b ^ 3U), g.top_shift);
                    if (++valid >= k) {
                        uint32_t rpos = j + 1 - static_cast<uint32_t>(k);
                        bool is_fwd_canon = (fwd < rc);
                        const Kmer<NW>& ck = is_fwd_canon ? fwd : rc;
                        uint32_t du = 0, upos = 0;
                        if (ktable[static_cast<size_t>(ck.hash() >> 56)].lookup(ck, du, upos)) {
                            loc_km[du >> 1]++; // EXACT per-kmer hit count (unbiased for short repeats!)
                            uint32_t mapped_du = is_fwd_canon ? du : (du ^ 1U);
                            int32_t mapped_start = is_fwd_canon
                                ? (static_cast<int32_t>(upos) - static_cast<int32_t>(rpos))
                                : (static_cast<int32_t>(G.len_dir(du) - upos - static_cast<uint32_t>(k)) -
                                   static_cast<int32_t>(rpos));
                            if (path_hits.empty() || path_hits.back().first != mapped_du) {
                                path_hits.emplace_back(mapped_du, mapped_start);
                            }
                        }
                    }
                }
                if (!path_hits.empty()) {
                    best.dir_u = path_hits.front().first;
                    best.start = path_hits.front().second;
                    if (path_hits.size() >= 2 && path_hits.back().first != best.dir_u) {
                        best.dir_u2 = path_hits.back().first;
                        best.start2 = path_hits.back().second;
                    }
                    if (path_hits.size() >= 3 && path_hits.size() <= 8) {
                        for (size_t pi = 0; pi + 2 < path_hits.size(); ++pi) {
                            uint32_t a = path_hits[pi].first;
                            uint32_t b = path_hits[pi + 1].first;
                            uint32_t c = path_hits[pi + 2].first;
                            loc_trip.push_back({a, b, c});
                            loc_trip.push_back({c ^ 1U, b ^ 1U, a ^ 1U});
                        }
                    }
                }
            }

            if (!best.valid() && rlen >= static_cast<uint32_t>(ks)) {
                uint64_t fwd = 0, rc = 0;
                int valid = 0;
                uint32_t cand_du = SShard::EMPTY;
                int32_t cand_start = 0;
                int agree = 0;
                for (uint32_t j = 0; j < rlen; ++j) {
                    uint8_t b = ptr[j];
                    if (b >= 4) { valid = 0; fwd = 0; rc = 0; continue; }
                    fwd = ((fwd << 2) | b) & gs.top_mask;
                    rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << gs.top_shift);
                    if (++valid >= ks) {
                        uint32_t rpos = j + 1 - static_cast<uint32_t>(ks);
                        bool is_fwd_canon = (fwd < rc);
                        uint64_t ck = is_fwd_canon ? fwd : rc;
                        uint32_t du = 0, upos = 0;
                        if (stable[static_cast<size_t>(mix64(ck) >> 56)].lookup(ck, du, upos)) {
                            uint32_t mapped_du = is_fwd_canon ? du : (du ^ 1U);
                            int32_t mapped_start = is_fwd_canon
                                ? (static_cast<int32_t>(upos) - static_cast<int32_t>(rpos))
                                : (static_cast<int32_t>(G.len_dir(du) - upos - static_cast<uint32_t>(ks)) -
                                   static_cast<int32_t>(rpos));
                            if (cand_du == SShard::EMPTY) {
                                cand_du = mapped_du; cand_start = mapped_start; agree = 1;
                            } else if (mapped_du == cand_du && std::abs(mapped_start - cand_start) <= 2) {
                                agree++;
                                if (agree >= 3) break;
                            }
                        }
                    }
                }
                if (agree >= 2) { best.dir_u = cand_du; best.start = cand_start; }
            }

            hits[ri] = best;
        }
    }

    for (int t = 0; t < T; ++t) {
        for (size_t u = 0; u < U; ++u) unitig_kmer_hits[u] += t_km[static_cast<size_t>(t)][u];
    }

    size_t tot_t = 0;
    for (const auto& v : t_triples) tot_t += v.size();
    single_read_triples.reserve(tot_t);
    for (auto& v : t_triples) single_read_triples.insert(single_read_triples.end(), v.begin(), v.end());
    std::sort(single_read_triples.begin(), single_read_triples.end());
}

inline void map_reads_to_graph(
    const ReadPool& pool,
    const BidirectedGraph& G,
    int n_threads,
    std::vector<ReadHit>& hits,
    std::vector<std::array<uint32_t, 3>>& single_read_triples,
    std::vector<uint64_t>& unitig_kmer_hits)
{
    switch (nw_for_k(G.k)) {
        case 1: map_reads_to_graph_impl<1>(pool, G, n_threads, hits, single_read_triples, unitig_kmer_hits); break;
        case 2: map_reads_to_graph_impl<2>(pool, G, n_threads, hits, single_read_triples, unitig_kmer_hits); break;
        case 3: map_reads_to_graph_impl<3>(pool, G, n_threads, hits, single_read_triples, unitig_kmer_hits); break;
        case 4: map_reads_to_graph_impl<4>(pool, G, n_threads, hits, single_read_triples, unitig_kmer_hits); break;
        case 5: map_reads_to_graph_impl<5>(pool, G, n_threads, hits, single_read_triples, unitig_kmer_hits); break;
        case 6: map_reads_to_graph_impl<6>(pool, G, n_threads, hits, single_read_triples, unitig_kmer_hits); break;
        case 7: map_reads_to_graph_impl<7>(pool, G, n_threads, hits, single_read_triples, unitig_kmer_hits); break;
        default: map_reads_to_graph_impl<8>(pool, G, n_threads, hits, single_read_triples, unitig_kmer_hits); break;
    }
}

// ============================================================================
// Two-Tier Multi-Hop Reciprocal exSPAnder Repeat Threading
// ============================================================================
// Collapse strictly allelic 2-arm bubbles that cannot be physically phased by paired-end fragments
// because an adjacent homozygous flank exceeds the inferred insert span `max_bridge_span`.
// High-heterozygosity phased diploids (1.5%-5% het, flanks < insert span) and non-allelic repeats
// (similar_bubble_seqs == false) are left 100% untouched.
inline size_t collapse_unphasable_bubbles(BidirectedGraph& G, size_t max_bridge_span) {
    size_t total_popped = 0;
    const int k = G.k;
    const size_t max_arm_len = static_cast<size_t>(2 * k + 160);
    for (int iter = 0; iter < 32; ++iter) {
        const size_t U = G.n_unitigs();
        if (U < 4) break;
        std::vector<uint8_t> alive(U, 1);
        size_t popped = 0;
        const size_t D = 2 * U;
        for (size_t s = 0; s < D; ++s) {
            if (!alive[s >> 1] || G.out_adj[s].size() != 2) continue;
            uint32_t a = G.out_adj[s][0], b = G.out_adj[s][1];
            uint32_t ua = a >> 1, ub = b >> 1;
            if (ua == ub || ua == (s >> 1) || ub == (s >> 1) || !alive[ua] || !alive[ub]) continue;
            if (G.in_adj[a].size() != 1 || G.out_adj[a].size() != 1) continue;
            if (G.in_adj[b].size() != 1 || G.out_adj[b].size() != 1) continue;
            uint32_t sink = G.out_adj[a][0];
            if (G.out_adj[b][0] != sink) continue;
            uint32_t usink = sink >> 1;
            if (usink == (s >> 1) || usink == ua || usink == ub || !alive[usink]) continue;
            if (G.in_adj[sink].size() != 2) continue;

            // Physical linkage criterion: at least one homozygous flank exceeds the paired-end fragment span!
            size_t len_s = G.unitigs[s >> 1].seq.size();
            size_t len_t = G.unitigs[usink].seq.size();
            if (len_s <= max_bridge_span && len_t <= max_bridge_span) continue;

            std::string sa = G.seq_dir(a), sb = G.seq_dir(b);
            if (sa.size() > max_arm_len || sb.size() > max_arm_len) continue;
            if (!similar_bubble_seqs(sa, sb, 0.12)) continue;

            // Collapse lower-coverage arm (canonical deterministic tie-break)
            bool drop_b = (G.unitigs[ua].cov > G.unitigs[ub].cov + 1e-3f) ||
                          (std::abs(G.unitigs[ua].cov - G.unitigs[ub].cov) <= 1e-3f && sa < sb);
            alive[drop_b ? ub : ua] = 0;
            popped++;
        }
        if (popped == 0) break;
        total_popped += popped;
        G.compact(alive);
    }
    return total_popped;
}

inline ContigResult resolve_repeats_expander(
    const ReadPool& pool,
    BidirectedGraph G,
    int n_threads,
    bool allow_linkage_collapse = true)
{
    ContigResult res;
    res.n_unitigs_pre_pe = G.n_unitigs();
    if (G.n_unitigs() == 0) return res;

    const size_t U = G.n_unitigs();
    const size_t D = 2 * U;
    const int k = G.k;
    const int ov = k - 1;

    // 1. Map reads & compute EXACT length-unbiased per-kmer depth for EVERY unitig!
    std::vector<ReadHit> hits;
    std::vector<std::array<uint32_t, 3>> sr_triples;
    std::vector<uint64_t> unitig_kmer_hits;
    map_reads_to_graph(pool, G, n_threads, hits, sr_triples, unitig_kmer_hits);

    std::vector<double> kmer_cov(U, 0.0);
    {
        std::vector<std::pair<double, uint64_t>> items;
        uint64_t tot_len = 0;
        size_t min_len = static_cast<size_t>(std::max(1000, 3 * k));
        for (size_t u = 0; u < U; ++u) {
            double n_km = std::max(1.0, static_cast<double>(G.unitigs[u].seq.size()) - static_cast<double>(ov));
            double c = static_cast<double>(unitig_kmer_hits[u]) / n_km;
            kmer_cov[u] = c;
            if (G.unitigs[u].seq.size() >= min_len && c > 0.25) {
                items.emplace_back(c, G.unitigs[u].seq.size());
                tot_len += G.unitigs[u].seq.size();
            }
        }
        if (items.size() < 5) {
            items.clear(); tot_len = 0;
            for (size_t u = 0; u < U; ++u) {
                if (kmer_cov[u] > 0.25) {
                    items.emplace_back(kmer_cov[u], G.unitigs[u].seq.size());
                    tot_len += G.unitigs[u].seq.size();
                }
            }
        }
        if (!items.empty()) {
            std::sort(items.begin(), items.end());
            uint64_t acc = 0;
            res.lambda_k1x = items.back().first;
            for (const auto& it : items) {
                acc += it.second;
                if (acc * 2 >= tot_len) { res.lambda_k1x = std::max(0.5, it.first); break; }
            }
        } else {
            res.lambda_k1x = estimate_graph_lambda_1x(G);
        }
    }

    struct TripleCnt { uint32_t a, b, c, cnt; };
    std::vector<TripleCnt> sr_counts;
    {
        size_t i = 0;
        while (i < sr_triples.size()) {
            size_t j = i + 1;
            while (j < sr_triples.size() && sr_triples[j] == sr_triples[i]) ++j;
            sr_counts.push_back({sr_triples[i][0], sr_triples[i][1], sr_triples[i][2],
                                 static_cast<uint32_t>(j - i)});
            i = j;
        }
    }
    auto query_sr_triple = [&](uint32_t a, uint32_t b, uint32_t c) noexcept -> uint32_t {
        TripleCnt key{a, b, c, 0};
        auto it = std::lower_bound(sr_counts.begin(), sr_counts.end(), key,
            [](const TripleCnt& x, const TripleCnt& y) {
                if (x.a != y.a) return x.a < y.a;
                if (x.b != y.b) return x.b < y.b;
                return x.c < y.c;
            });
        if (it != sr_counts.end() && it->a == a && it->b == b && it->c == c) return it->cnt;
        return 0;
    };

    // 2. Empirical insert distribution
    InsertStats ins{};
    std::vector<std::vector<MateLink>> mate_links(D);

    if (pool.is_paired && pool.n_pairs > 0) {
        std::vector<int32_t> fr_lens, rf_lens;
        fr_lens.reserve(std::min<size_t>(pool.n_pairs, 500000));
        for (size_t pi = 0; pi < pool.n_pairs; ++pi) {
            const ReadHit& h1 = hits[2 * pi];
            const ReadHit& h2 = hits[2 * pi + 1];
            if (!h1.valid() || !h2.valid()) continue;
            if ((h1.dir_u ^ 1U) == h2.dir_u) {
                int32_t L = static_cast<int32_t>(G.len_dir(h1.dir_u));
                int32_t r1 = static_cast<int32_t>(pool.read_len(2 * pi));
                int32_t r2 = static_cast<int32_t>(pool.read_len(2 * pi + 1));
                int32_t fr = (L - h2.start) - h1.start;
                int32_t rf = (h1.start + r1) - (L - h2.start - r2);
                if (fr >= 40 && fr <= 15000) fr_lens.push_back(fr);
                else if (rf >= 40 && rf <= 15000) rf_lens.push_back(rf);
            }
        }
        bool use_rf = (rf_lens.size() > fr_lens.size() * 2);
        auto& lens = use_rf ? rf_lens : fr_lens;
        if (lens.size() >= 50) {
            std::sort(lens.begin(), lens.end());
            int32_t med = lens[lens.size() / 2];
            int32_t cap_hi = std::max(med * 4, med + 1000);
            std::vector<int32_t> clean;
            clean.reserve(lens.size());
            for (int32_t v : lens) if (v <= cap_hi) clean.push_back(v);
            if (clean.size() >= 30) {
                double sum = 0.0;
                for (int32_t v : clean) sum += static_cast<double>(v);
                double mu = sum / static_cast<double>(clean.size());
                double vsum = 0.0;
                for (int32_t v : clean) { double d = static_cast<double>(v) - mu; vsum += d * d; }
                double sd = std::sqrt(vsum / static_cast<double>(clean.size()));
                double q01 = static_cast<double>(clean[static_cast<size_t>(0.01 * static_cast<double>(clean.size() - 1))]);
                double q995 = static_cast<double>(clean[static_cast<size_t>(0.995 * static_cast<double>(clean.size() - 1))]);
                ins.valid = true;
                ins.is_rf = use_rf;
                ins.mu = mu;
                ins.sigma = std::clamp(sd, 15.0, std::max(100.0, 0.75 * mu));
                ins.ins_lo = std::max(20.0, std::min(q01 - 25.0, mu - 3.5 * ins.sigma));
                ins.ins_hi = std::max(q995 + 60.0, mu + 3.5 * ins.sigma);
                ins.d_max = ins.ins_hi;
                ins.n_concordant = clean.size();
            }
        }

        if (ins.valid) {
            const int32_t max_slack = static_cast<int32_t>(std::ceil(ins.d_max)) + ov + 80;
            auto emit_pair_link = [&](uint32_t u1, int32_t s1, int32_t r1,
                                      uint32_t u2, int32_t s2, int32_t r2) {
                if ((u1 >> 1) == (u2 >> 1)) return;
                uint32_t d1 = 0, d2 = 0;
                int32_t tail1 = 0, head2 = 0;
                if (!ins.is_rf) {
                    d1 = u1; d2 = u2 ^ 1U;
                    tail1 = static_cast<int32_t>(G.len_dir(d1)) - s1;
                    head2 = static_cast<int32_t>(G.len_dir(d2)) - s2;
                } else {
                    d1 = u1 ^ 1U; d2 = u2;
                    tail1 = s1 + r1; head2 = s2 + r2;
                }
                int32_t slack = tail1 + head2;
                if (tail1 >= -r1 && head2 >= -r2 && slack >= -ov && slack <= max_slack) {
                    mate_links[d1].push_back({d2, slack});
                    mate_links[d2 ^ 1U].push_back({d1 ^ 1U, slack});
                }
            };

            for (size_t pi = 0; pi < pool.n_pairs; ++pi) {
                const ReadHit& h1 = hits[2 * pi];
                const ReadHit& h2 = hits[2 * pi + 1];
                if (!h1.valid() || !h2.valid()) continue;
                int32_t r1 = static_cast<int32_t>(pool.read_len(2 * pi));
                int32_t r2 = static_cast<int32_t>(pool.read_len(2 * pi + 1));
                emit_pair_link(h1.dir_u, h1.start, r1, h2.dir_u, h2.start, r2);
                if (h1.dir_u2 != 0xFFFFFFFFU) emit_pair_link(h1.dir_u2, h1.start2, r1, h2.dir_u, h2.start, r2);
                if (h2.dir_u2 != 0xFFFFFFFFU) emit_pair_link(h1.dir_u, h1.start, r1, h2.dir_u2, h2.start2, r2);
            }
            #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 256)
            for (size_t d = 0; d < D; ++d) {
                std::sort(mate_links[d].begin(), mate_links[d].end(),
                          [](const MateLink& a, const MateLink& b) {
                              if (a.target != b.target) return a.target < b.target;
                              return a.slack < b.slack;
                          });
            }
        }
    }
    res.ins_stats = ins;

    auto count_concordant = [&](uint32_t d1, uint32_t d2, int32_t internal_dist) noexcept -> int {
        const auto& v = mate_links[d1];
        if (v.empty()) return 0;
        MateLink key{d2, std::numeric_limits<int32_t>::min()};
        auto it = std::lower_bound(v.begin(), v.end(), key,
            [](const MateLink& a, const MateLink& b) { return a.target < b.target; });
        int cnt = 0;
        while (it != v.end() && it->target == d2) {
            double est_ins = static_cast<double>(it->slack + internal_dist);
            if (est_ins >= ins.ins_lo && est_ins <= ins.ins_hi) cnt++;
            ++it;
        }
        return cnt;
    };

    if (allow_linkage_collapse) {
        size_t span_lim = ins.valid
            ? static_cast<size_t>(std::ceil(ins.mu + 2.5 * ins.sigma))
            : static_cast<size_t>(std::max(300, 3 * k));
        if (collapse_unphasable_bubbles(G, span_lim) > 0) {
            return resolve_repeats_expander(pool, std::move(G), n_threads, false);
        }
    }

    // 3. Classify unique anchors vs repeats using graph topology and unbiased per-k-mer depth
    std::vector<uint8_t> is_unique(U, 0);
    const size_t dmax_len = static_cast<size_t>(std::ceil(ins.d_max)) + 20;
    for (size_t u = 0; u < U; ++u) {
        uint32_t d = static_cast<uint32_t>(2 * u);
        bool two_in = (G.in_adj[d].size() >= 2);
        bool two_out = (G.out_adj[d].size() >= 2);
        bool is_long_repeat = (two_in && two_out && kmer_cov[u] > 1.75 * res.lambda_k1x);
        bool is_short_repeat = (G.unitigs[u].seq.size() <= dmax_len) &&
                               ((two_in && two_out) || (kmer_cov[u] > 1.55 * res.lambda_k1x));
        if (!is_long_repeat && !is_short_repeat) {
            is_unique[u] = 1;
        }
    }

    struct ActivePath {
        std::vector<uint32_t> nodes;
        uint32_t total_len = 0;
        bool is_circular = false;
    };
    auto path_rev = [](const std::vector<uint32_t>& nodes) {
        std::vector<uint32_t> r(nodes.size());
        for (size_t i = 0; i < nodes.size(); ++i) r[nodes.size() - 1 - i] = nodes[i] ^ 1U;
        return r;
    };
    auto compute_path_len = [&](const std::vector<uint32_t>& nodes) -> uint32_t {
        if (nodes.empty()) return 0;
        uint32_t L = G.len_dir(nodes[0]);
        for (size_t i = 1; i < nodes.size(); ++i) L += G.len_dir(nodes[i]) - static_cast<uint32_t>(ov);
        return L;
    };

    // Two-tier active anchors:
    // Tier 0: long unique anchors (len >= tier0_min) -> walks right through short intermediate segments
    //         sandwiched between consecutive repeats!
    // Tier 1: promote all remaining unused unique unitigs (len >= k + 10) -> resolves short terminal/het arms!
    const size_t tier0_min = static_cast<size_t>(
        std::min<int>(350, std::max<int>(k + 30, static_cast<int>(std::round(0.8 * ins.mu)))));
    const size_t tier1_min = static_cast<size_t>(k + 10);

    std::vector<uint8_t> is_anchor(U, 0);
    std::vector<ActivePath> paths;
    for (size_t u = 0; u < U; ++u) {
        if (is_unique[u] && G.unitigs[u].seq.size() >= tier0_min) {
            is_anchor[u] = 1;
            res.n_anchors++;
            ActivePath ap;
            ap.nodes = {static_cast<uint32_t>(2 * u)};
            ap.total_len = static_cast<uint32_t>(G.unitigs[u].seq.size());
            ap.is_circular = G.unitigs[u].is_circular;
            paths.push_back(std::move(ap));
        }
    }

    auto run_expander_rounds = [&](int max_rounds) {
        if (!ins.valid || paths.empty()) return;
        const int32_t max_repeat_span = static_cast<int32_t>(std::ceil(ins.d_max)) + 20;

        for (int round = 0; round < max_rounds; ++round) {
            const size_t P = paths.size();
            const size_t DP = 2 * P;

            std::vector<uint32_t> start_to_dpath(D, 0xFFFFFFFFU);
            for (size_t p = 0; p < P; ++p) {
                if (paths[p].is_circular) continue;
                start_to_dpath[paths[p].nodes.front()] = static_cast<uint32_t>(2 * p);
                start_to_dpath[paths[p].nodes.back() ^ 1U] = static_cast<uint32_t>(2 * p + 1);
            }

            auto get_dpath_nodes = [&](uint32_t dp) -> std::vector<uint32_t> {
                const auto& base = paths[dp >> 1].nodes;
                return (dp & 1U) ? path_rev(base) : base;
            };

            struct Proposal {
                uint32_t target_dp = 0xFFFFFFFFU;
                std::vector<uint32_t> mid_nodes;
                int support = 0;
            };
            std::vector<Proposal> props(DP);

            #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 32)
            for (size_t dp = 0; dp < DP; ++dp) {
                if (paths[dp >> 1].is_circular) continue;
                std::vector<uint32_t> W = get_dpath_nodes(static_cast<uint32_t>(dp));
                std::vector<uint32_t> mid;

                // Collect ALL unique (1x) unitigs in the suffix of W within max_repeat_span
                auto collect_prefix_unique = [&](const std::vector<uint32_t>& curW) {
                    std::vector<std::pair<uint32_t, int32_t>> anc;
                    int32_t dist_back = 0;
                    for (int idx = static_cast<int>(curW.size()) - 1; idx >= 0; --idx) {
                        uint32_t du = curW[static_cast<size_t>(idx)];
                        if (is_unique[du >> 1]) anc.emplace_back(du, dist_back);
                        if (idx > 0) {
                            dist_back += static_cast<int32_t>(G.len_dir(du)) - ov;
                            if (dist_back > max_repeat_span) break;
                        }
                    }
                    return anc;
                };

                int32_t added_span = 0;
                bool found_target = false;
                uint32_t target_dp = 0xFFFFFFFFU;
                int target_support = 0;

                for (int hop = 0; hop < 20; ++hop) {
                    uint32_t cur = W.back();
                    const auto& outs = G.out_adj[cur];
                    if (outs.empty()) break;

                    uint32_t chosen = 0xFFFFFFFFU;
                    int chosen_score = 0;

                    if (outs.size() == 1) {
                        chosen = outs[0];
                        chosen_score = 1;
                    } else {
                        auto prefix_anc = collect_prefix_unique(W);
                        if (prefix_anc.empty()) break;

                        struct ReachTarget { uint32_t target_du; int32_t dist_from_cur_end; };
                        std::vector<std::vector<ReachTarget>> branch_targets(outs.size());

                        for (size_t bi = 0; bi < outs.size(); ++bi) {
                            uint32_t c = outs[bi];
                            struct State { uint32_t du; int32_t dist_before; int depth; };
                            std::vector<State> stk;
                            stk.push_back({c, -ov, 0});
                            int states_explored = 0;
                            while (!stk.empty() && states_explored < 180) {
                                State st = stk.back();
                                stk.pop_back();
                                states_explored++;

                                if (is_unique[st.du >> 1]) {
                                    branch_targets[bi].push_back({st.du, st.dist_before});
                                }
                                int32_t next_dist = st.dist_before + static_cast<int32_t>(G.len_dir(st.du)) - ov;
                                if (next_dist > max_repeat_span || st.depth >= 12) continue;
                                for (uint32_t nb : G.out_adj[st.du]) {
                                    if (nb == st.du) continue;
                                    stk.push_back({nb, next_dist, st.depth + 1});
                                }
                            }
                            auto& bt = branch_targets[bi];
                            std::sort(bt.begin(), bt.end(), [](const ReachTarget& a, const ReachTarget& b) {
                                if (a.target_du != b.target_du) return a.target_du < b.target_du;
                                return a.dist_from_cur_end < b.dist_from_cur_end;
                            });
                            bt.erase(std::unique(bt.begin(), bt.end(), [](const ReachTarget& a, const ReachTarget& b) {
                                return a.target_du == b.target_du && std::abs(a.dist_from_cur_end - b.dist_from_cur_end) < 25;
                            }), bt.end());
                        }

                        std::vector<int> scores(outs.size(), 0);
                        uint32_t prev_node = (W.size() >= 2) ? W[W.size() - 2] : 0xFFFFFFFFU;

                        for (size_t bi = 0; bi < outs.size(); ++bi) {
                            int sc = 0;
                            if (prev_node != 0xFFFFFFFFU) {
                                sc += 2 * static_cast<int>(query_sr_triple(prev_node, cur, outs[bi]));
                            }
                            for (const auto& rt : branch_targets[bi]) {
                                bool shared_target = false;
                                for (size_t bj = 0; bj < outs.size(); ++bj) {
                                    if (bj == bi) continue;
                                    for (const auto& rt2 : branch_targets[bj]) {
                                        if (rt2.target_du == rt.target_du &&
                                            std::abs(rt2.dist_from_cur_end - rt.dist_from_cur_end) <=
                                                static_cast<int32_t>(3.0 * ins.sigma)) {
                                            shared_target = true; break;
                                        }
                                    }
                                    if (shared_target) break;
                                }
                                if (shared_target) continue;

                                for (const auto& pa : prefix_anc) {
                                    if ((pa.first >> 1) == (rt.target_du >> 1)) continue;
                                    int32_t internal_dist = pa.second + rt.dist_from_cur_end;
                                    if (internal_dist > max_repeat_span) continue;
                                    sc += count_concordant(pa.first, rt.target_du, internal_dist);
                                }
                            }
                            scores[bi] = sc;
                        }

                        int best_sc = -1, second_sc = 0;
                        size_t best_bi = 0;
                        for (size_t bi = 0; bi < outs.size(); ++bi) {
                            if (scores[bi] > best_sc) {
                                second_sc = std::max(0, best_sc);
                                best_sc = scores[bi];
                                best_bi = bi;
                            } else if (scores[bi] > second_sc) {
                                second_sc = scores[bi];
                            }
                        }

                        int min_req = (second_sc == 0) ? 2 : 4;
                        bool pass = (best_sc >= min_req) &&
                                    (best_sc >= 3 * std::max(1, second_sc)) &&
                                    (static_cast<double>(best_sc) / static_cast<double>(best_sc + second_sc) >= 0.85);
                        if (pass) { chosen = outs[best_bi]; chosen_score = best_sc; }
                        else break;
                    }

                    if (is_anchor[chosen >> 1]) {
                        uint32_t tdp = start_to_dpath[chosen];
                        if (tdp != 0xFFFFFFFFU) {
                            if ((tdp >> 1) == (dp >> 1) && tdp != static_cast<uint32_t>(dp)) break;
                            bool confirmed = true;
                            if (!mid.empty() && chosen_score < 2) {
                                auto prefix_anc = collect_prefix_unique(W);
                                int direct_sup = 0;
                                for (const auto& pa : prefix_anc) {
                                    if ((pa.first >> 1) == (chosen >> 1)) continue;
                                    direct_sup += count_concordant(pa.first, chosen, pa.second - ov);
                                }
                                if (W.size() >= 2) {
                                    direct_sup += 2 * static_cast<int>(query_sr_triple(W[W.size() - 2], cur, chosen));
                                }
                                chosen_score = direct_sup;
                                confirmed = (direct_sup >= 2);
                            }
                            if (confirmed) {
                                found_target = true;
                                target_dp = tdp;
                                target_support = chosen_score;
                            }
                        }
                        break;
                    }

                    bool in_mid = false;
                    for (uint32_t m : mid) if (m == chosen) { in_mid = true; break; }
                    if (in_mid) break;
                    int32_t step_add = static_cast<int32_t>(G.len_dir(chosen)) - ov;
                    if (added_span + step_add > max_repeat_span) break;
                    added_span += step_add;
                    mid.push_back(chosen);
                    W.push_back(chosen);
                }

                if (found_target) props[dp] = {target_dp, std::move(mid), target_support};
            }

            std::vector<uint32_t> next_dp(DP, 0xFFFFFFFFU);
            std::vector<uint32_t> prev_dp(DP, 0xFFFFFFFFU);
            std::vector<std::vector<uint32_t>> link_mid(DP);
            size_t round_joins = 0;

            for (size_t dp = 0; dp < DP; ++dp) {
                uint32_t tdp = props[dp].target_dp;
                if (tdp == 0xFFFFFFFFU) continue;
                uint32_t r_tdp = tdp ^ 1U;
                uint32_t r_dp = static_cast<uint32_t>(dp) ^ 1U;
                if (props[r_tdp].target_dp != r_dp) continue;
                if (path_rev(props[dp].mid_nodes) != props[r_tdp].mid_nodes) continue;
                if (next_dp[dp] != 0xFFFFFFFFU || prev_dp[tdp] != 0xFFFFFFFFU) continue;
                next_dp[dp] = tdp;
                prev_dp[tdp] = static_cast<uint32_t>(dp);
                link_mid[dp] = props[dp].mid_nodes;
                if (dp < r_tdp) round_joins++;
            }

            if (round_joins == 0) break;
            res.n_resolved_joins += round_joins;

            std::vector<uint8_t> used_p(P, 0);
            std::vector<ActivePath> next_paths;
            next_paths.reserve(P);

            auto canonicalize_path = [&](ActivePath& ap) {
                auto rv = path_rev(ap.nodes);
                if (rv < ap.nodes) ap.nodes = std::move(rv);
                ap.total_len = compute_path_len(ap.nodes);
            };

            for (size_t p = 0; p < P; ++p) {
                if (used_p[p]) continue;
                if (paths[p].is_circular) { used_p[p] = 1; next_paths.push_back(paths[p]); continue; }
                for (uint32_t s = 0; s < 2; ++s) {
                    if (used_p[p]) break;
                    uint32_t start = static_cast<uint32_t>(2 * p + s);
                    if (prev_dp[start] != 0xFFFFFFFFU) continue;
                    ActivePath merged;
                    uint32_t cur = start;
                    while (true) {
                        if (used_p[cur >> 1]) break;
                        used_p[cur >> 1] = 1;
                        auto cur_nodes = get_dpath_nodes(cur);
                        merged.nodes.insert(merged.nodes.end(), cur_nodes.begin(), cur_nodes.end());
                        uint32_t nxt = next_dp[cur];
                        if (nxt == 0xFFFFFFFFU || used_p[nxt >> 1]) break;
                        merged.nodes.insert(merged.nodes.end(), link_mid[cur].begin(), link_mid[cur].end());
                        cur = nxt;
                    }
                    canonicalize_path(merged);
                    next_paths.push_back(std::move(merged));
                }
            }

            for (size_t p = 0; p < P; ++p) {
                if (used_p[p]) continue;
                ActivePath merged;
                merged.is_circular = true;
                uint32_t start = static_cast<uint32_t>(2 * p);
                uint32_t cur = start;
                while (!used_p[cur >> 1]) {
                    used_p[cur >> 1] = 1;
                    auto cur_nodes = get_dpath_nodes(cur);
                    merged.nodes.insert(merged.nodes.end(), cur_nodes.begin(), cur_nodes.end());
                    uint32_t nxt = next_dp[cur];
                    if (nxt == 0xFFFFFFFFU) break;
                    if (nxt == start) {
                        merged.nodes.insert(merged.nodes.end(), link_mid[cur].begin(), link_mid[cur].end());
                        break;
                    }
                    if (used_p[nxt >> 1]) break;
                    merged.nodes.insert(merged.nodes.end(), link_mid[cur].begin(), link_mid[cur].end());
                    cur = nxt;
                }
                canonicalize_path(merged);
                next_paths.push_back(std::move(merged));
            }

            std::sort(next_paths.begin(), next_paths.end(),
                      [](const ActivePath& a, const ActivePath& b) { return a.nodes < b.nodes; });
            paths = std::move(next_paths);
        }
    };

    // Tier 0: long unique anchors (walks cleanly through short sandwiched segments!)
    run_expander_rounds(6);

    // Tier 1: promote remaining unused short unique unitigs (len >= k + 10) into active anchors
    {
        std::vector<uint8_t> in_path(U, 0);
        for (const auto& ap : paths) {
            for (uint32_t nd : ap.nodes) in_path[nd >> 1] = 1;
        }
        bool added_any = false;
        for (size_t u = 0; u < U; ++u) {
            if (is_unique[u] && !in_path[u] && G.unitigs[u].seq.size() >= tier1_min) {
                is_anchor[u] = 1;
                res.n_anchors++;
                ActivePath ap;
                ap.nodes = {static_cast<uint32_t>(2 * u)};
                ap.total_len = static_cast<uint32_t>(G.unitigs[u].seq.size());
                ap.is_circular = G.unitigs[u].is_circular;
                paths.push_back(std::move(ap));
                added_any = true;
            }
        }
        if (added_any) {
            std::sort(paths.begin(), paths.end(),
                      [](const ActivePath& a, const ActivePath& b) { return a.nodes < b.nodes; });
            run_expander_rounds(4);
        }
    }

    // 5. Materialize path sequences + track used unitigs
    std::vector<uint8_t> unitig_used(U, 0);
    struct SeqPiece {
        std::string seq;
        std::vector<std::pair<uint32_t, int32_t>> right_anchors;
        std::vector<std::pair<uint32_t, int32_t>> left_anchors;
        bool left_dead = false;
        bool right_dead = false;
        bool is_circular = false;
    };

    const int32_t end_window = static_cast<int32_t>(std::ceil(ins.d_max)) + 50;
    std::vector<SeqPiece> pieces;
    pieces.reserve(paths.size());

    for (const auto& ap : paths) {
        if (ap.nodes.empty()) continue;
        SeqPiece pc;
        pc.is_circular = ap.is_circular;
        pc.seq = G.seq_dir(ap.nodes[0]);
        unitig_used[ap.nodes[0] >> 1] = 1;

        std::vector<int32_t> node_starts(ap.nodes.size(), 0);
        for (size_t i = 1; i < ap.nodes.size(); ++i) {
            unitig_used[ap.nodes[i] >> 1] = 1;
            node_starts[i] = static_cast<int32_t>(pc.seq.size()) - ov;
            std::string s = G.seq_dir(ap.nodes[i]);
            pc.seq.append(s.data() + ov, s.size() - static_cast<size_t>(ov));
        }
        int32_t total_L = static_cast<int32_t>(pc.seq.size());
        pc.left_dead = G.in_adj[ap.nodes.front()].empty();
        pc.right_dead = G.out_adj[ap.nodes.back()].empty();

        for (size_t i = 0; i < ap.nodes.size(); ++i) {
            uint32_t du = ap.nodes[i];
            if (!is_unique[du >> 1]) continue;
            if (node_starts[i] <= end_window) pc.left_anchors.emplace_back(du, node_starts[i]);
            int32_t end_pos = node_starts[i] + static_cast<int32_t>(G.len_dir(du));
            if (total_L - end_pos <= end_window) pc.right_anchors.emplace_back(du, total_L - end_pos);
        }
        pieces.push_back(std::move(pc));
    }

    // 6. Iterative Multi-Anchor Reciprocal Exact-Overlap + Single-Read + Local Read-Cloud Gap Closure (ZERO N's!)
    if (pieces.size() >= 2) {
        const int32_t anchor_margin = ins.valid ? (static_cast<int32_t>(std::ceil(ins.d_max)) + 50) : 400;
        std::vector<std::vector<uint32_t>> outward_reads(D);
        if (ins.valid) {
            for (size_t pi = 0; pi < pool.n_pairs; ++pi) {
                const ReadHit& h1 = hits[2 * pi];
                const ReadHit& h2 = hits[2 * pi + 1];
                auto add_end = [&](const ReadHit& h, uint32_t mate_ri, uint32_t self_ri) {
                    if (!h.valid()) return;
                    int32_t rlen = static_cast<int32_t>(pool.read_len(self_ri));
                    // 1) Outward-pointing mate reads for pair anchoring
                    uint32_t d = ins.is_rf ? (h.dir_u ^ 1U) : h.dir_u;
                    int32_t L = static_cast<int32_t>(G.len_dir(d));
                    int32_t tail = ins.is_rf ? (h.start + rlen) : (L - h.start);
                    if (tail >= -rlen && tail <= anchor_margin) {
                        outward_reads[d].push_back(mate_ri);
                    }
                    // 2) ANY read touching the right 320 bp of h.dir_u OR the left 320 bp of h.dir_u
                    //    (which is the right 320 bp of h.dir_u ^ 1U!) directly covers the boundary/gap!
                    int32_t L0 = static_cast<int32_t>(G.len_dir(h.dir_u));
                    if (L0 - h.start <= 320 + rlen) outward_reads[h.dir_u].push_back(self_ri);
                    if (h.start <= 320) outward_reads[h.dir_u ^ 1U].push_back(self_ri);
                };
                add_end(h1, static_cast<uint32_t>(2 * pi + 1), static_cast<uint32_t>(2 * pi));
                add_end(h2, static_cast<uint32_t>(2 * pi), static_cast<uint32_t>(2 * pi + 1));
            }
        }

        // Local read-cloud gap closer:
        // Tries exact tips (trim=0) then interior-anchored (trim=35, bypassing 1-bp homopolymer/microsatellite
        // slippage artifacts at dead ends!) across k_loc in {31, 21, 15}.
        // Replaces sa[sa.size()-trim_a ..) and sb[0 .. trim_b) with bridge_seq!
        // Maximum physically bridgeable gap derived once from empirical insert-size upper bound
        // (ins.ins_hi), or longest read length when no paired-end insert estimate is available;
        // bounded to [200, 4096] bp solely as an operational safety envelope on local BFS.
        size_t max_read_len = 0;
        for (size_t ri = 0; ri < pool.n_reads(); ++ri) {
            if (pool.read_len(ri) > max_read_len) max_read_len = pool.read_len(ri);
        }
        const double max_bridge_gap = (ins.valid && std::isfinite(ins.ins_hi))
            ? std::clamp(ins.ins_hi, 200.0, 4096.0)
            : std::clamp(static_cast<double>(max_read_len), 200.0, 4096.0);
        const int max_bridge_gap_int = static_cast<int>(std::ceil(max_bridge_gap));

        auto try_local_gap_close = [&](const std::string& sa, const std::string& sb,
                                       const std::vector<uint32_t>& local_rids,
                                       double est_gap,
                                       int min_k_loc,
                                       int& trim_a_out,
                                       int& trim_b_out,
                                       std::string& bridge_out) -> bool {
            trim_a_out = 0;
            trim_b_out = 0;
            bridge_out.clear();
            if (local_rids.size() < 2 || sa.size() < 40 || sb.size() < 40) return false;

            const double sig = ins.valid ? ins.sigma : 60.0;
            const int max_gap = std::min(max_bridge_gap_int, std::max(120, static_cast<int>(std::ceil(est_gap + 3.5 * sig))));
            const int min_gap = std::max(-120, static_cast<int>(std::floor(est_gap - 3.5 * sig)));

            // Single-pass local overlap gap closure
            for (int trim : {0}) {
                for (int k_loc : {21}) {
                    if (k_loc < min_k_loc) continue;
                    if (static_cast<int>(sa.size()) < trim + k_loc + 4 ||
                        static_cast<int>(sb.size()) < trim + k_loc + 4) continue;
                    const KmerGeom gl = KmerGeom::make(k_loc, 1);

                    std::vector<uint64_t> km_bag;
                    km_bag.reserve(local_rids.size() * 120 + 300);
                    auto add_str_km = [&](const std::string& str, int mult) {
                        uint64_t fwd = 0, rc = 0;
                        int valid = 0;
                        for (char c : str) {
                            uint8_t b = char_to_base(c);
                            if (b >= 4) { valid = 0; fwd = 0; rc = 0; continue; }
                            fwd = ((fwd << 2) | b) & gl.top_mask;
                            rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << gl.top_shift);
                            if (++valid >= k_loc) {
                                uint64_t ck = (fwd < rc) ? fwd : rc;
                                for (int m = 0; m < mult; ++m) km_bag.push_back(ck);
                            }
                        }
                    };
                    for (uint32_t ri : local_rids) {
                        uint32_t rlen = pool.read_len(ri);
                        if (rlen < static_cast<uint32_t>(k_loc)) continue;
                        const uint8_t* ptr = pool.read_ptr(ri);
                        uint64_t fwd = 0, rc = 0;
                        int valid = 0;
                        for (uint32_t j = 0; j < rlen; ++j) {
                            uint8_t b = ptr[j];
                            if (b >= 4) { valid = 0; fwd = 0; rc = 0; continue; }
                            fwd = ((fwd << 2) | b) & gl.top_mask;
                            rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << gl.top_shift);
                            if (++valid >= k_loc) km_bag.push_back((fwd < rc) ? fwd : rc);
                        }
                    }
                    // Include anchor flanks (only up to trim boundary when trim > 0 so noisy tips don't pollute!)
                    size_t sa_end = sa.size() - static_cast<size_t>(trim);
                    size_t sa_beg = (sa_end > 80) ? (sa_end - 80) : 0;
                    size_t sb_beg = static_cast<size_t>(trim);
                    size_t sb_end = std::min(sb.size(), sb_beg + 80);
                    add_str_km(sa.substr(sa_beg, sa_end - sa_beg), 2);
                    add_str_km(sb.substr(sb_beg, sb_end - sb_beg), 2);

                    std::sort(km_bag.begin(), km_bag.end());
                    std::vector<std::pair<uint64_t, uint16_t>> kcnts;
                    kcnts.reserve(km_bag.size() / 2 + 16);
                    size_t bi = 0;
                    while (bi < km_bag.size()) {
                        size_t bj = bi + 1;
                        while (bj < km_bag.size() && km_bag[bj] == km_bag[bi]) ++bj;
                        kcnts.emplace_back(km_bag[bi], static_cast<uint16_t>(std::min<size_t>(bj - bi, 65535U)));
                        bi = bj;
                    }
                    auto get_cnt = [&](uint64_t fwd, uint64_t rc) noexcept -> uint16_t {
                        uint64_t ck = (fwd < rc) ? fwd : rc;
                        auto it = std::lower_bound(kcnts.begin(), kcnts.end(), std::make_pair(ck, uint16_t(0)),
                            [](const auto& a, const auto& b) { return a.first < b.first; });
                        return (it != kcnts.end() && it->first == ck) ? it->second : 0;
                    };

                    auto enc_k = [&](const std::string& s, size_t off, uint64_t& fwd, uint64_t& rc) -> bool {
                        fwd = 0; rc = 0;
                        for (int i = 0; i < k_loc; ++i) {
                            uint8_t b = char_to_base(s[off + static_cast<size_t>(i)]);
                            if (b >= 4) return false;
                            fwd = ((fwd << 2) | b) & gl.top_mask;
                            rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << gl.top_shift);
                        }
                        return true;
                    };
                    uint64_t s_fwd = 0, s_rc = 0, t_fwd = 0, t_rc = 0;
                    if (!enc_k(sa, sa_end - static_cast<size_t>(k_loc), s_fwd, s_rc)) continue;
                    if (!enc_k(sb, sb_beg, t_fwd, t_rc)) continue;

                    // Target distance in steps = (gap + 2*trim) + k_loc!
                    int max_steps = max_gap + 2 * trim + k_loc;
                    int min_steps = std::max(1, min_gap + 2 * trim + k_loc);
                    int exp_steps = static_cast<int>(std::round(est_gap)) + 2 * trim + k_loc;

                    for (uint16_t min_c : {uint16_t(3), uint16_t(2), uint16_t(1)}) {
                        struct BNode {
                            uint64_t fwd, rc;
                            int32_t parent;
                            uint16_t dist;
                            uint16_t min_cov;
                            uint8_t base;
                        };
                        std::vector<BNode> nodes;
                        nodes.reserve(2048);
                        nodes.push_back({s_fwd, s_rc, -1, 0, 1000, 0});

                        constexpr uint32_t VCAP = 16384;
                        std::vector<uint64_t> vis_k(VCAP, 0xFFFFFFFFFFFFFFFFULL);
                        auto mark_vis = [&](uint64_t fk) -> bool {
                            uint32_t p = static_cast<uint32_t>(mix64(fk)) & (VCAP - 1U);
                            while (true) {
                                if (vis_k[p] == 0xFFFFFFFFFFFFFFFFULL) { vis_k[p] = fk; return true; }
                                if (vis_k[p] == fk) return false;
                                p = (p + 1U) & (VCAP - 1U);
                            }
                        };
                        mark_vis(s_fwd);

                        int found_idx = -1;
                        uint16_t best_mcov = 0;
                        int best_dist_err = 1000000;
                        int min_hit_steps = 1000000, max_hit_steps = -1;

                        for (size_t qi = 0; qi < nodes.size() && nodes.size() < 6000; ++qi) {
                            uint16_t d = nodes[qi].dist;
                            if (d >= static_cast<uint16_t>(max_steps)) continue;
                            uint64_t cf = nodes[qi].fwd;
                            uint64_t cr = nodes[qi].rc;
                            for (uint8_t b = 0; b < 4; ++b) {
                                uint64_t nf = ((cf << 2) | b) & gl.top_mask;
                                uint64_t nr = (cr >> 2) | (static_cast<uint64_t>(b ^ 3U) << gl.top_shift);
                                uint16_t c = get_cnt(nf, nr);
                                if (c < min_c) continue;
                                uint16_t nd = static_cast<uint16_t>(d + 1);
                                uint16_t mc = std::min(nodes[qi].min_cov, c);
                                if (nf == t_fwd && nd >= static_cast<uint16_t>(min_steps)) {
                                    int derr = std::abs(static_cast<int>(nd) - exp_steps);
                                    if (static_cast<int>(nd) < min_hit_steps) min_hit_steps = static_cast<int>(nd);
                                    if (static_cast<int>(nd) > max_hit_steps) max_hit_steps = static_cast<int>(nd);
                                    if (found_idx < 0 || mc > best_mcov || (mc == best_mcov && derr < best_dist_err)) {
                                        nodes.push_back({nf, nr, static_cast<int32_t>(qi), nd, mc, b});
                                        found_idx = static_cast<int>(nodes.size() - 1);
                                        best_mcov = mc;
                                        best_dist_err = derr;
                                    }
                                    continue;
                                }
                                if (nodes.size() < 6000 && mark_vis(nf)) {
                                    nodes.push_back({nf, nr, static_cast<int32_t>(qi), nd, mc, b});
                                }
                            }
                        }

                        // Accept if all reached paths agree in length within +/-12 bp AND no explored
                        // start->target walk can traverse a directed cycle (tandem repeat whose copy number
                        // cannot be determined by single-visit BFS). Because every node in `nodes` is
                        // reachable from `s_fwd`, reverse-BFS from `t_fwd` followed by Kahn's topological
                        // peel on the co-reachable subgraph detects all such cycles in O(|V|) time.
                        if (found_idx >= 0 && (max_hit_steps - min_hit_steps) <= 12) {
                            std::unordered_map<uint64_t, uint32_t> kmer_id;
                            kmer_id.reserve(nodes.size() * 2 + 16);
                            std::vector<uint64_t> u_fwd, u_rc;
                            u_fwd.reserve(nodes.size());
                            u_rc.reserve(nodes.size());
                            for (const auto& nd : nodes) {
                                auto [it, ins_ok] = kmer_id.emplace(nd.fwd, static_cast<uint32_t>(u_fwd.size()));
                                if (ins_ok) {
                                    u_fwd.push_back(nd.fwd);
                                    u_rc.push_back(nd.rc);
                                }
                            }
                            const size_t nv = u_fwd.size();
                            const uint32_t end_v = kmer_id.at(nodes[static_cast<size_t>(found_idx)].fwd);
                            std::vector<std::array<int32_t, 4>> out_nb(nv, {-1, -1, -1, -1});
                            std::vector<uint8_t> out_deg(nv, 0);
                            std::vector<uint32_t> rev_deg(nv, 0);
                            for (size_t u = 0; u < nv; ++u) {
                                uint64_t cf = u_fwd[u], cr = u_rc[u];
                                for (uint8_t b = 0; b < 4; ++b) {
                                    uint64_t nf = ((cf << 2) | b) & gl.top_mask;
                                    uint64_t nr = (cr >> 2) | (static_cast<uint64_t>(b ^ 3U) << gl.top_shift);
                                    if (get_cnt(nf, nr) < min_c) continue;
                                    auto it = kmer_id.find(nf);
                                    if (it == kmer_id.end()) continue;
                                    uint32_t v = it->second;
                                    out_nb[u][out_deg[u]++] = static_cast<int32_t>(v);
                                    ++rev_deg[v];
                                }
                            }
                            std::vector<uint32_t> rev_off(nv + 1, 0);
                            for (size_t u = 0; u < nv; ++u) rev_off[u + 1] = rev_off[u] + rev_deg[u];
                            std::vector<uint32_t> rev_adj(rev_off[nv], 0);
                            std::vector<uint32_t> rev_cur = rev_off;
                            for (size_t u = 0; u < nv; ++u) {
                                for (uint8_t k_i = 0; k_i < out_deg[u]; ++k_i) {
                                    rev_adj[rev_cur[static_cast<size_t>(out_nb[u][k_i])]++] = static_cast<uint32_t>(u);
                                }
                            }
                            std::vector<uint8_t> co_reach(nv, 0);
                            std::vector<uint32_t> q;
                            q.reserve(nv);
                            co_reach[end_v] = 1;
                            q.push_back(end_v);
                            for (size_t qi = 0; qi < q.size(); ++qi) {
                                uint32_t v = q[qi];
                                for (uint32_t ei = rev_off[v]; ei < rev_off[v + 1]; ++ei) {
                                    uint32_t p = rev_adj[ei];
                                    if (!co_reach[p]) { co_reach[p] = 1; q.push_back(p); }
                                }
                            }
                            const size_t s_count = q.size();
                            std::vector<uint32_t> indeg(nv, 0);
                            for (size_t qi = 0; qi < s_count; ++qi) {
                                uint32_t u = q[qi];
                                for (uint8_t k_i = 0; k_i < out_deg[u]; ++k_i) {
                                    uint32_t v = static_cast<uint32_t>(out_nb[u][k_i]);
                                    if (co_reach[v]) ++indeg[v];
                                }
                            }
                            std::vector<uint32_t> kq;
                            kq.reserve(s_count);
                            for (size_t qi = 0; qi < s_count; ++qi) {
                                if (indeg[q[qi]] == 0) kq.push_back(q[qi]);
                            }
                            for (size_t qi = 0; qi < kq.size(); ++qi) {
                                uint32_t u = kq[qi];
                                for (uint8_t k_i = 0; k_i < out_deg[u]; ++k_i) {
                                    uint32_t v = static_cast<uint32_t>(out_nb[u][k_i]);
                                    if (co_reach[v] && --indeg[v] == 0) kq.push_back(v);
                                }
                            }
                            if (kq.size() < s_count) continue;
                            int steps = static_cast<int>(nodes[static_cast<size_t>(found_idx)].dist);
                            std::string path_bases(static_cast<size_t>(steps), 'A');
                            int cur = found_idx;
                            for (int idx = steps - 1; idx >= 0; --idx) {
                                path_bases[static_cast<size_t>(idx)] = base_to_char(nodes[static_cast<size_t>(cur)].base);
                                cur = nodes[static_cast<size_t>(cur)].parent;
                            }
                            if (steps >= k_loc) {
                                trim_a_out = trim;
                                trim_b_out = trim;
                                bridge_out = path_bases.substr(0, static_cast<size_t>(steps - k_loc));
                                return true;
                            } else {
                                int ol = k_loc - steps;
                                if (ol > 0 && ol < static_cast<int>(sa_end) &&
                                    sb_beg + static_cast<size_t>(ol) <= sb.size() &&
                                    std::memcmp(sa.data() + sa_end - static_cast<size_t>(ol),
                                                sb.data() + sb_beg, static_cast<size_t>(ol)) == 0) {
                                    trim_a_out = trim;
                                    trim_b_out = trim + ol;
                                    bridge_out.clear();
                                    return true;
                                }
                            }
                        }
                    }
                }
            }
            return false;
        };

        for (int ov_round = 0; ov_round < 6; ++ov_round) {
            const size_t M = pieces.size();
            const size_t DM = 2 * M;

            // (A) Single-read piece-end spanning index (unique 21-mers in first/last 260 bp of each piece!)
            // Directly discovers single reads bridging two piece ends (crucial when read_len >= insert_mu!)
            std::vector<std::vector<std::pair<uint32_t, int32_t>>> sr_links(DM); // (target_dp, implied_gap)
            std::vector<std::vector<uint32_t>> sr_end_reads(DM);
            {
                constexpr int K_END = 21;
                const KmerGeom ge = KmerGeom::make(K_END, 1);
                const size_t END_WIN = 360;

                struct EndSeed {
                    uint64_t ck;
                    uint32_t dp;   // piece orientation on which ck occurs in forward strand
                    int32_t off;   // offset from start of seq(dp) (or negative = offset from end)
                    uint8_t is_right; // 0 = near start of dp, 1 = near end of dp
                };
                std::vector<EndSeed> seeds;
                seeds.reserve(M * END_WIN * 2);

                auto add_end_seeds = [&](uint32_t m, const std::string& seq) {
                    const size_t L = seq.size();
                    auto scan_win = [&](size_t b0, size_t e0, uint8_t is_r) {
                        if (e0 <= b0 || e0 - b0 < static_cast<size_t>(K_END)) return;
                        uint64_t fwd = 0, rc = 0;
                        int valid = 0;
                        for (size_t j = b0; j < e0; ++j) {
                            uint8_t b = char_to_base(seq[j]);
                            if (b >= 4) { valid = 0; fwd = 0; rc = 0; continue; }
                            fwd = ((fwd << 2) | b) & ge.top_mask;
                            rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << ge.top_shift);
                            if (++valid >= K_END) {
                                size_t pos = j + 1 - static_cast<size_t>(K_END);
                                if (fwd < rc) {
                                    int32_t dist = is_r ? static_cast<int32_t>(L - pos) : static_cast<int32_t>(pos);
                                    seeds.push_back({fwd, 2U * m, dist, is_r});
                                } else {
                                    // On twin 2*m + 1, position pos..pos+K becomes L-pos-K..L-pos
                                    size_t rpos = L - pos - static_cast<size_t>(K_END);
                                    uint8_t tw_r = is_r ? 0U : 1U;
                                    int32_t dist = tw_r ? static_cast<int32_t>(L - rpos) : static_cast<int32_t>(rpos);
                                    seeds.push_back({rc, 2U * m + 1U, dist, tw_r});
                                }
                            }
                        }
                    };
                    size_t w = std::min(L, END_WIN);
                    scan_win(0, w, 0);
                    if (L > END_WIN) scan_win(L - w, L, 1);
                    else scan_win(0, L, 1);
                };

                for (size_t m = 0; m < M; ++m) {
                    if (!pieces[m].is_circular) add_end_seeds(static_cast<uint32_t>(m), pieces[m].seq);
                }
                std::sort(seeds.begin(), seeds.end(), [](const EndSeed& a, const EndSeed& b) { return a.ck < b.ck; });
                // Keep ONLY unique 21-mers (not occurring on >1 piece end) in an open-addressing hash table!
                std::vector<EndSeed> uniq_seeds;
                uniq_seeds.reserve(seeds.size());
                size_t si = 0;
                while (si < seeds.size()) {
                    size_t sj = si + 1;
                    while (sj < seeds.size() && seeds[sj].ck == seeds[si].ck) ++sj;
                    if (sj - si == 1) uniq_seeds.push_back(seeds[si]);
                    si = sj;
                }

                if (!uniq_seeds.empty()) {
                    uint32_t cap = 64;
                    while (cap < uniq_seeds.size() * 2U) cap <<= 1U;
                    std::vector<EndSeed> ht(cap);
                    for (auto& sl : ht) sl.dp = 0xFFFFFFFFU;
                    uint32_t mask = cap - 1U;
                    for (const auto& es : uniq_seeds) {
                        uint32_t p = static_cast<uint32_t>(mix64(es.ck)) & mask;
                        while (ht[p].dp != 0xFFFFFFFFU) p = (p + 1U) & mask;
                        ht[p] = es;
                    }
                    auto lookup_end = [&](uint64_t ck, EndSeed& out_es) noexcept -> bool {
                        uint32_t p = static_cast<uint32_t>(mix64(ck)) & mask;
                        while (true) {
                            if (ht[p].dp == 0xFFFFFFFFU) return false;
                            if (ht[p].ck == ck) { out_es = ht[p]; return true; }
                            p = (p + 1U) & mask;
                        }
                    };

                    const int T = std::max(1, n_threads);
                    struct SRBridge { uint32_t d1, d2; int32_t gap; uint32_t ri; };
                    std::vector<std::vector<SRBridge>> t_sr(static_cast<size_t>(T));

                    #pragma omp parallel num_threads(T)
                    {
                        int tid = omp_get_thread_num();
                        auto& loc = t_sr[static_cast<size_t>(tid)];
                        #pragma omp for schedule(dynamic, 4096)
                        for (size_t ri = 0; ri < pool.n_reads(); ++ri) {
                            uint32_t rlen = pool.read_len(ri);
                            if (rlen < static_cast<uint32_t>(K_END + 10)) continue;
                            const uint8_t* ptr = pool.read_ptr(ri);
                            uint64_t fwd = 0, rc = 0;
                            int valid = 0;

                            // Find earliest right-end hit (d_left, tail_left, rpos_left) and
                            // latest left-end hit (d_right, head_right, rpos_right) on different pieces!
                            uint32_t best_dl = 0xFFFFFFFFU, best_dr = 0xFFFFFFFFU;
                            int32_t tail_l = 0, head_r = 0;
                            int32_t rpos_l = 0, rpos_r = 0;
                            int cnt_l = 0, cnt_r = 0;

                            for (uint32_t j = 0; j < rlen; ++j) {
                                uint8_t b = ptr[j];
                                if (b >= 4) { valid = 0; fwd = 0; rc = 0; continue; }
                                fwd = ((fwd << 2) | b) & ge.top_mask;
                                rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << ge.top_shift);
                                if (++valid >= K_END) {
                                    int32_t rpos = static_cast<int32_t>(j) + 1 - K_END;
                                    bool is_fc = (fwd < rc);
                                    uint64_t ck = is_fc ? fwd : rc;
                                    EndSeed es{};
                                    if (lookup_end(ck, es)) {
                                        // Mapped orientation of read on piece:
                                        // if is_fc: read aligns forward to es.dp; is_r = es.is_right, dist = es.off
                                        // if !is_fc: read aligns forward to (es.dp ^ 1); is_r = !es.is_right
                                        uint32_t m_dp = is_fc ? es.dp : (es.dp ^ 1U);
                                        uint8_t m_isr = is_fc ? es.is_right : (es.is_right ^ 1U);
                                        // On es.dp: if es.is_right==1, es.off = L - pos_k -> on es.dp^1, pos_k_rc = L - pos_k - K = es.off - K!
                                        //           if es.is_right==0, es.off = pos_k -> on es.dp^1, tail_rc = L - (L - pos_k - K) = pos_k + K = es.off + K!
                                        int32_t m_dist = is_fc ? es.off : (es.is_right ? (es.off - K_END) : (es.off + K_END));
                                        if (m_isr == 1) {
                                            if (best_dl == 0xFFFFFFFFU) {
                                                best_dl = m_dp; tail_l = m_dist; rpos_l = rpos; cnt_l = 1;
                                            } else if (m_dp == best_dl) {
                                                cnt_l++;
                                            }
                                        } else {
                                            if (best_dr == 0xFFFFFFFFU || m_dp == best_dr) {
                                                best_dr = m_dp; head_r = m_dist; rpos_r = rpos; cnt_r++;
                                            }
                                        }
                                    }
                                }
                            }
                            if (best_dl != 0xFFFFFFFFU && best_dr != 0xFFFFFFFFU &&
                                (best_dl >> 1) != (best_dr >> 1) && cnt_l >= 3 && cnt_r >= 3 && rpos_r > rpos_l) {
                                // Read position rpos_l sits at distance tail_l before end of best_dl;
                                // read position rpos_r sits at distance head_r after start of best_dr!
                                // Distance along read from rpos_l to rpos_r = (rpos_r - rpos_l) = tail_l + gap + head_r!
                                int32_t gap = (rpos_r - rpos_l) - tail_l - head_r;
                                if (gap >= -static_cast<int32_t>(k) && gap <= static_cast<int32_t>(rlen)) {
                                    loc.push_back({best_dl, best_dr, gap, static_cast<uint32_t>(ri)});
                                    loc.push_back({best_dr ^ 1U, best_dl ^ 1U, gap, static_cast<uint32_t>(ri)});
                                }
                            }
                        }
                    }

                    for (const auto& v : t_sr) {
                        for (const auto& br : v) {
                            sr_links[br.d1].emplace_back(br.d2, br.gap);
                            sr_end_reads[br.d1].push_back(br.ri);
                        }
                    }
                }
            }

            // (B) Map ALL linear piece left-end anchors for paired-end links
            std::vector<std::vector<std::pair<uint32_t, int32_t>>> anc_to_left_dp(D);
            if (ins.valid) {
                for (size_t m = 0; m < M; ++m) {
                    if (pieces[m].is_circular) continue;
                    for (const auto& la : pieces[m].left_anchors) {
                        anc_to_left_dp[la.first].emplace_back(static_cast<uint32_t>(2 * m), la.second);
                    }
                    for (const auto& ra : pieces[m].right_anchors) {
                        anc_to_left_dp[ra.first ^ 1U].emplace_back(static_cast<uint32_t>(2 * m + 1), ra.second);
                    }
                }
            }

            auto seq_of_dp = [&](uint32_t dp) -> std::string {
                return (dp & 1U) ? revcomp_str(pieces[dp >> 1].seq) : pieces[dp >> 1].seq;
            };

            struct MateProposal {
                uint32_t target_dp = 0xFFFFFFFFU;
                double est_gap = 0.0;
                int cnt = 0;
                int sr_cnt = 0;
                int exact_ov = 0;
            };
            std::vector<MateProposal> mprops(DM);

            #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 32)
            for (size_t dp = 0; dp < DM; ++dp) {
                if (pieces[dp >> 1].is_circular) continue;

                // Combine single-read direct spanning links (weight 2x!) + distance-filtered paired-end links!
                struct CandLink { uint32_t tdp; int32_t est_g; uint8_t is_sr; };
                std::vector<CandLink> cands;

                for (const auto& sl : sr_links[dp]) {
                    cands.push_back({sl.first, sl.second, 1U});
                }

                if (ins.valid) {
                    std::vector<std::pair<uint32_t, int32_t>> r_anc;
                    if ((dp & 1U) == 0) r_anc = pieces[dp >> 1].right_anchors;
                    else {
                        for (const auto& la : pieces[dp >> 1].left_anchors) r_anc.emplace_back(la.first ^ 1U, la.second);
                    }
                    const int32_t max_g_filt = static_cast<int32_t>(max_bridge_gap_int);
                    const int32_t min_g_filt = -k - static_cast<int32_t>(3.0 * ins.sigma);
                    for (const auto& ra : r_anc) {
                        for (const auto& ml : mate_links[ra.first]) {
                            for (const auto& tinfo : anc_to_left_dp[ml.target]) {
                                uint32_t tdp = tinfo.first;
                                if ((tdp >> 1) == (dp >> 1)) continue;
                                int32_t piece_slack = ml.slack + ra.second + tinfo.second;
                                int32_t eg = static_cast<int32_t>(std::round(ins.mu)) - piece_slack;
                                if (eg >= min_g_filt && eg <= max_g_filt) {
                                    cands.push_back({tdp, eg, 0U});
                                }
                            }
                        }
                    }
                }
                if (cands.empty()) continue;
                std::sort(cands.begin(), cands.end(), [](const CandLink& a, const CandLink& b) {
                    if (a.tdp != b.tdp) return a.tdp < b.tdp;
                    return a.est_g < b.est_g;
                });

                uint32_t best_tdp = 0xFFFFFFFFU;
                int best_w = 0, second_w = 0, best_sr = 0;
                std::vector<int32_t> best_gaps;

                size_t i = 0;
                while (i < cands.size()) {
                    uint32_t tdp = cands[i].tdp;
                    size_t j = i + 1;
                    int w = 0, sr_c = 0;
                    while (j < cands.size() && cands[j].tdp == tdp) ++j;
                    for (size_t q = i; q < j; ++q) {
                        if (cands[q].is_sr) { w += 2; sr_c++; }
                        else w += 1;
                    }
                    if (w > best_w) {
                        second_w = best_w; best_w = w; best_tdp = tdp; best_sr = sr_c;
                        best_gaps.clear();
                        for (size_t q = i; q < j; ++q) best_gaps.push_back(cands[q].est_g);
                    } else if (w > second_w) {
                        second_w = w;
                    }
                    i = j;
                }

                // Require strong support (>= 3 links with >= 3x dominance); allow uncontested
                // best_w == 2 (second_w == 0) ONLY at true dead ends (never at repeat forks!)
                bool dp_rdead = (dp & 1U) ? pieces[dp >> 1].left_dead : pieces[dp >> 1].right_dead;
                bool tdp_ldead = (best_tdp != 0xFFFFFFFFU)
                    ? ((best_tdp & 1U) ? pieces[best_tdp >> 1].right_dead : pieces[best_tdp >> 1].left_dead)
                    : false;
                bool strong = ((best_w >= 3) &&
                               (best_w >= 3 * std::max(1, second_w)) &&
                               (static_cast<double>(best_w) / static_cast<double>(best_w + second_w) >= 0.80)) ||
                              (best_w == 2 && second_w == 0 && dp_rdead && tdp_ldead);
                if (strong && best_tdp != 0xFFFFFFFFU) {
                    std::sort(best_gaps.begin(), best_gaps.end());
                    double est_gap = static_cast<double>(best_gaps[best_gaps.size() / 2]);
                    if (est_gap <= max_bridge_gap && est_gap >= -static_cast<double>(k) - 3.0 * (ins.valid ? ins.sigma : 50.0)) {
                        int found_ov = 0;
                        std::string sa = seq_of_dp(static_cast<uint32_t>(dp));
                        std::string sb = seq_of_dp(best_tdp);
                        int max_ov = std::min({k, static_cast<int>(sa.size()) - 1, static_cast<int>(sb.size()) - 1});
                        int min_ov = (best_w >= 8) ? 12 : ((best_w >= 4) ? 15 : 21);
                        for (int ol = max_ov; ol >= min_ov; --ol) {
                            if (std::memcmp(sa.data() + sa.size() - static_cast<size_t>(ol),
                                            sb.data(), static_cast<size_t>(ol)) == 0) {
                                if (ol >= 21 || std::abs(est_gap - (-static_cast<double>(ol))) <= 2.5 * (ins.valid ? ins.sigma : 50.0)) {
                                    found_ov = ol; break;
                                }
                            }
                        }
                        mprops[dp] = {best_tdp, est_gap, best_w, best_sr, found_ov};
                    }
                }
            }

            // Reciprocal verification + local read-cloud gap closing!
            std::vector<uint32_t> nxt_m(DM, 0xFFFFFFFFU), prv_m(DM, 0xFFFFFFFFU);
            std::vector<int> trim_a_m(DM, 0), trim_b_m(DM, 0);
            std::vector<std::string> ins_m(DM);
            size_t round_joins = 0;

            struct RecipPair { uint32_t dp, tdp; int exact_ov; double est_gap; int cnt; int sr_cnt; };
            std::vector<RecipPair> rpairs;
            for (size_t dp = 0; dp < DM; ++dp) {
                uint32_t tdp = mprops[dp].target_dp;
                if (tdp == 0xFFFFFFFFU) continue;
                uint32_t r_tdp = tdp ^ 1U, r_dp = static_cast<uint32_t>(dp) ^ 1U;
                if (mprops[r_tdp].target_dp != r_dp) continue;
                if (dp > r_tdp) continue;
                int eov = (mprops[dp].exact_ov == mprops[r_tdp].exact_ov) ? mprops[dp].exact_ov : 0;
                double egap = 0.5 * (mprops[dp].est_gap + mprops[r_tdp].est_gap);
                int min_cnt = std::min(mprops[dp].cnt, mprops[r_tdp].cnt);
                int min_sr = std::min(mprops[dp].sr_cnt, mprops[r_tdp].sr_cnt);
                bool both_dead = ((dp & 1U) ? pieces[dp >> 1].left_dead : pieces[dp >> 1].right_dead) &&
                                 ((tdp & 1U) ? pieces[tdp >> 1].right_dead : pieces[tdp >> 1].left_dead);
                if (eov > 0 || min_cnt >= 4 || min_sr >= 2 || (both_dead && min_cnt >= 2)) {
                    rpairs.push_back({static_cast<uint32_t>(dp), tdp, eov, egap, min_cnt, min_sr});
                }
            }

            struct ClosedPair { bool ok = false; int trim_a = 0; int trim_b = 0; std::string bridge; };
            std::vector<ClosedPair> closed(rpairs.size());

            #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 4)
            for (size_t i = 0; i < rpairs.size(); ++i) {
                const auto& rp = rpairs[i];
                if (rp.exact_ov > 0) {
                    closed[i] = {true, 0, rp.exact_ov, {}};
                    continue;
                }
                std::vector<uint32_t> local_rids;
                auto gather = [&](uint32_t end_dp) {
                    const auto& sr = sr_end_reads[end_dp];
                    local_rids.insert(local_rids.end(), sr.begin(), sr.end());
                    if ((end_dp & 1U) == 0) {
                        for (const auto& ra : pieces[end_dp >> 1].right_anchors) {
                            const auto& r = outward_reads[ra.first];
                            local_rids.insert(local_rids.end(), r.begin(), r.end());
                        }
                    } else {
                        for (const auto& la : pieces[end_dp >> 1].left_anchors) {
                            const auto& r = outward_reads[la.first ^ 1U];
                            local_rids.insert(local_rids.end(), r.begin(), r.end());
                        }
                    }
                };
                gather(rp.dp);
                gather(rp.tdp ^ 1U);
                std::sort(local_rids.begin(), local_rids.end());
                local_rids.erase(std::unique(local_rids.begin(), local_rids.end()), local_rids.end());

                std::string sa = seq_of_dp(rp.dp);
                std::string sb = seq_of_dp(rp.tdp);
                int ta = 0, tb = 0;
                std::string bseq;
                int min_kl = (rp.cnt >= 4 || rp.sr_cnt >= 2) ? 15 : 21;
                if (try_local_gap_close(sa, sb, local_rids, rp.est_gap, min_kl, ta, tb, bseq)) {
                    closed[i] = {true, ta, tb, std::move(bseq)};
                }
            }

            for (size_t i = 0; i < rpairs.size(); ++i) {
                if (!closed[i].ok) continue;
                uint32_t dp = rpairs[i].dp;
                uint32_t tdp = rpairs[i].tdp;
                uint32_t r_tdp = tdp ^ 1U;
                uint32_t r_dp = dp ^ 1U;
                if (nxt_m[dp] != 0xFFFFFFFFU || prv_m[tdp] != 0xFFFFFFFFU ||
                    nxt_m[r_tdp] != 0xFFFFFFFFU || prv_m[r_dp] != 0xFFFFFFFFU) continue;
                nxt_m[dp] = tdp; prv_m[tdp] = dp;
                trim_a_m[dp] = closed[i].trim_a;
                trim_b_m[dp] = closed[i].trim_b;
                ins_m[dp] = closed[i].bridge;
                nxt_m[r_tdp] = r_dp; prv_m[r_dp] = r_tdp;
                trim_a_m[r_tdp] = closed[i].trim_b;
                trim_b_m[r_tdp] = closed[i].trim_a;
                ins_m[r_tdp] = revcomp_str(closed[i].bridge);
                round_joins++;
            }

            if (round_joins == 0) break;
            res.n_overlap_joins += round_joins;

            std::vector<uint8_t> used_m(M, 0);
            std::vector<SeqPiece> next_pieces;
            next_pieces.reserve(M);

            auto canonicalize_piece = [&](SeqPiece& pc) {
                std::string rc = revcomp_str(pc.seq);
                if (rc < pc.seq) {
                    pc.seq = std::move(rc);
                    std::swap(pc.left_dead, pc.right_dead);
                    std::vector<std::pair<uint32_t, int32_t>> new_l, new_r;
                    for (const auto& ra : pc.right_anchors) new_l.emplace_back(ra.first ^ 1U, ra.second);
                    for (const auto& la : pc.left_anchors) new_r.emplace_back(la.first ^ 1U, la.second);
                    pc.left_anchors = std::move(new_l);
                    pc.right_anchors = std::move(new_r);
                }
            };

            for (size_t m = 0; m < M; ++m) {
                if (used_m[m]) continue;
                if (pieces[m].is_circular) { used_m[m] = 1; next_pieces.push_back(pieces[m]); continue; }
                for (uint32_t s = 0; s < 2; ++s) {
                    if (used_m[m]) break;
                    uint32_t start = static_cast<uint32_t>(2 * m + s);
                    if (prv_m[start] != 0xFFFFFFFFU) continue;

                    std::vector<uint32_t> chain;
                    std::vector<int> cta, ctb;
                    std::vector<std::string> cbr;
                    uint32_t cur = start;
                    while (true) {
                        if (used_m[cur >> 1]) break;
                        used_m[cur >> 1] = 1;
                        chain.push_back(cur);
                        uint32_t nx = nxt_m[cur];
                        if (nx == 0xFFFFFFFFU || used_m[nx >> 1]) break;
                        cta.push_back(trim_a_m[cur]);
                        ctb.push_back(trim_b_m[cur]);
                        cbr.push_back(ins_m[cur]);
                        cur = nx;
                    }

                    SeqPiece merged;
                    merged.is_circular = false;
                    merged.seq = seq_of_dp(chain[0]);
                    merged.left_dead = (chain[0] & 1U) ? pieces[chain[0] >> 1].right_dead : pieces[chain[0] >> 1].left_dead;
                    merged.right_dead = (chain.back() & 1U) ? pieces[chain.back() >> 1].left_dead : pieces[chain.back() >> 1].right_dead;

                    // Track exact piece start offsets along merged.seq so we preserve ALL anchors within end_window!
                    std::vector<int32_t> p_starts(chain.size(), 0);
                    std::vector<int32_t> p_ends(chain.size(), 0);
                    p_ends[0] = static_cast<int32_t>(merged.seq.size());

                    for (size_t ci = 1; ci < chain.size(); ++ci) {
                        std::string ns = seq_of_dp(chain[ci]);
                        int ta = cta[ci - 1];
                        int tb = ctb[ci - 1];
                        if (ta > 0 && static_cast<size_t>(ta) < merged.seq.size()) {
                            merged.seq.resize(merged.seq.size() - static_cast<size_t>(ta));
                        }
                        if (!cbr[ci - 1].empty()) merged.seq.append(cbr[ci - 1]);
                        p_starts[ci] = static_cast<int32_t>(merged.seq.size()) - tb;
                        if (tb >= 0 && static_cast<size_t>(tb) < ns.size()) {
                            merged.seq.append(ns.data() + tb, ns.size() - static_cast<size_t>(tb));
                        }
                        p_ends[ci] = static_cast<int32_t>(merged.seq.size());
                    }

                    int32_t totL = static_cast<int32_t>(merged.seq.size());
                    for (size_t ci = 0; ci < chain.size(); ++ci) {
                        uint32_t dp = chain[ci];
                        if (p_starts[ci] <= end_window) {
                            if ((dp & 1U) == 0) {
                                for (const auto& la : pieces[dp >> 1].left_anchors) {
                                    int32_t d0 = p_starts[ci] + la.second;
                                    if (d0 >= 0 && d0 <= end_window) merged.left_anchors.emplace_back(la.first, d0);
                                }
                            } else {
                                for (const auto& ra : pieces[dp >> 1].right_anchors) {
                                    int32_t d0 = p_starts[ci] + ra.second;
                                    if (d0 >= 0 && d0 <= end_window) merged.left_anchors.emplace_back(ra.first ^ 1U, d0);
                                }
                            }
                        }
                        if (totL - p_ends[ci] <= end_window) {
                            if ((dp & 1U) == 0) {
                                for (const auto& ra : pieces[dp >> 1].right_anchors) {
                                    int32_t d1 = (totL - p_ends[ci]) + ra.second;
                                    if (d1 >= 0 && d1 <= end_window) merged.right_anchors.emplace_back(ra.first, d1);
                                }
                            } else {
                                for (const auto& la : pieces[dp >> 1].left_anchors) {
                                    int32_t d1 = (totL - p_ends[ci]) + la.second;
                                    if (d1 >= 0 && d1 <= end_window) merged.right_anchors.emplace_back(la.first ^ 1U, d1);
                                }
                            }
                        }
                    }

                    canonicalize_piece(merged);
                    next_pieces.push_back(std::move(merged));
                }
            }
            for (size_t m = 0; m < M; ++m) if (!used_m[m]) next_pieces.push_back(pieces[m]);
            std::sort(next_pieces.begin(), next_pieces.end(),
                      [](const SeqPiece& a, const SeqPiece& b) { return a.seq < b.seq; });
            pieces = std::move(next_pieces);
        }
    }

    for (const auto& pc : pieces) res.contigs.push_back(canonical_str(pc.seq));
    for (size_t u = 0; u < U; ++u) {
        if (!unitig_used[u]) res.contigs.push_back(canonical_str(G.unitigs[u].seq));
    }

    const size_t min_emit_len = static_cast<size_t>(std::max(200, k + 1));
    std::vector<std::string> filtered;
    filtered.reserve(res.contigs.size());
    for (auto& s : res.contigs) if (s.size() >= min_emit_len) filtered.push_back(std::move(s));
    if (!filtered.empty()) res.contigs = std::move(filtered);

    std::sort(res.contigs.begin(), res.contigs.end(), [](const std::string& a, const std::string& b) {
        if (a.size() != b.size()) return a.size() > b.size();
        return a < b;
    });
    res.contigs.erase(std::unique(res.contigs.begin(), res.contigs.end()), res.contigs.end());
    return res;
}

inline uint64_t calc_n50(const std::vector<std::string>& ctgs) {
    uint64_t tot = 0;
    for (const auto& s : ctgs) tot += s.size();
    uint64_t acc = 0;
    for (const auto& s : ctgs) {
        acc += s.size();
        if (acc * 2 >= tot) return s.size();
    }
    return 0;
}

inline bool write_fasta(const std::string& path, const std::vector<std::string>& ctgs) {
    std::ofstream out(path);
    if (!out.is_open()) {
        std::cerr << "[ERROR] Cannot write output FASTA: " << path << "\n";
        return false;
    }
    for (size_t i = 0; i < ctgs.size(); ++i) {
        out << ">ctg" << (i + 1) << " LN=" << ctgs[i].size() << "\n";
        const auto& s = ctgs[i];
        for (size_t p = 0; p < s.size(); p += 80) {
            out.write(s.data() + p, static_cast<std::streamsize>(std::min<size_t>(80, s.size() - p)));
            out.put('\n');
        }
    }
    out.flush();
    return out.good();
}

inline void write_gfa(const std::string& path, const std::vector<std::string>& ctgs) {
    if (path.empty()) return;
    std::ofstream out(path);
    out << "H\tVN:Z:1.0\n";
    for (size_t i = 0; i < ctgs.size(); ++i) {
        out << "S\tctg" << (i + 1) << "\t" << ctgs[i] << "\tLN:i:" << ctgs[i].size() << "\n";
    }
}

} // namespace detail

// ============================================================================
// Public Entry Point
// ============================================================================
inline int assemble_short_multik(
    const std::string& fq1,
    const std::string& fq2,
    const std::string& out_fa,
    const std::string& out_gfa,
    const std::string& out_stats,
    int n_threads = 16)
{
    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };

    n_threads = std::max(1, n_threads);
    omp_set_num_threads(n_threads);

    detail::ReadPool pool;
    int io_rc = detail::load_read_pool(fq1, fq2, pool);
    if (io_rc != 0) return io_rc;

    detail::SpectralProfile sp = detail::calibrate_spectrum(pool, n_threads);
    if (sp.is_null_noise || sp.k_ladder.empty()) {
        { std::ofstream fo(out_fa); if (!fo.is_open()) { std::cerr << "[ERROR] Cannot write output FASTA: " << out_fa << "\n"; return 2; } }
        if (!out_gfa.empty()) { std::ofstream gf(out_gfa); gf << "H\tVN:Z:1.0\n"; }
        if (!out_stats.empty()) {
            std::ofstream sf(out_stats);
            sf << "{\n  \"mode\": \"short_multik_expander\",\n  \"regimes_M\": 1,\n  \"status\": \"null_noise\",\n  \"n_contigs\": 0,\n  \"n_circular\": 0,\n  \"total_len\": 0,\n  \"n50\": 0,\n  \"wall_s\": "
               << std::fixed << std::setprecision(2) << elapsed() << "\n}\n";
        }
        return 0;
    }

    std::cerr << "[carina_short] reads=" << sp.n_reads
              << " bp=" << sp.total_bp
              << " L(p50/p90)=" << sp.l_p50 << "/" << sp.l_p90
              << " val=" << sp.solid_valley
              << " min_k0=" << sp.min_solid_k0
              << " lam_hap=" << std::fixed << std::setprecision(1) << sp.lambda_hap
              << (sp.diploid_signal ? " (diploid)" : " (haploid)")
              << " G_eff=" << static_cast<uint64_t>(sp.g_eff)
              << " eps=" << std::setprecision(4) << sp.est_err_rate
              << " k_ladder=[";
    for (size_t i = 0; i < sp.k_ladder.size(); ++i) { if (i) std::cerr << ","; std::cerr << sp.k_ladder[i]; }
    std::cerr << "] (" << std::setprecision(2) << elapsed() << "s)\n";

    uint64_t ec_fixes = detail::correct_reads_solid_kmer(pool, sp, n_threads);
    std::cerr << "[carina_short] solid-kmer EC fixed " << ec_fixes
              << " bases (" << std::setprecision(2) << elapsed() << "s)\n";

    detail::BidirectedGraph G;
    std::vector<detail::Unitig> prev_unitigs;
    detail::ReadCleanSpans clean_spans;
    int prev_k = 0;

    for (size_t ri = 0; ri < sp.k_ladder.size(); ++ri) {
        int k = sp.k_ladder[ri];
        bool is_final = (ri + 1 == sp.k_ladder.size());
        uint32_t min_solid_k = (ri == 0) ? sp.min_solid_k0 : 2U;
        float cov_scale = (ri == 0) ? 1.0f : static_cast<float>(sp.avail_k[ri] / std::max(1.0, sp.avail_k[ri - 1]));

        if (ri > 0 && !prev_unitigs.empty()) {
            clean_spans = detail::find_clean_read_spans(pool, prev_unitigs, prev_k, k, n_threads);
        }

        G = detail::build_dbg_round(pool, prev_unitigs, clean_spans, k, min_solid_k, (ri > 0), cov_scale, n_threads);
        size_t pre_u = G.n_unitigs();
        detail::simplify_dbg(G, is_final);

        // At k0: run first-principles dead-end-to-dead-end mercy k-mer bridging!
        size_t n_mercy = 0;
        if (ri == 0 && !G.unitigs.empty()) {
            auto mercy = detail::extract_mercy_bridges_k0(pool, G, n_threads);
            n_mercy = mercy.size();
            if (!mercy.empty()) {
                std::vector<detail::Unitig> comb = G.unitigs;
                comb.insert(comb.end(), mercy.begin(), mercy.end());
                detail::ReadPool empty_pool;
                detail::ReadCleanSpans empty_spans;
                G = detail::build_dbg_round(empty_pool, comb, empty_spans, k, 1U, false, 1.0f, n_threads);
                detail::simplify_dbg(G, is_final);
            }
        }

        uint64_t tot_u = 0;
        for (const auto& u : G.unitigs) tot_u += u.seq.size();
        std::cerr << "[carina_short] k=" << k
                  << " unitigs=" << pre_u << "->" << G.n_unitigs()
                  << (ri == 0 ? (" (mercy=" + std::to_string(n_mercy) + ")") : "")
                  << " tot_bp=" << tot_u
                  << " (" << std::setprecision(2) << elapsed() << "s)\n";

        prev_unitigs = G.unitigs;
        prev_k = k;
    }

    detail::ContigResult res = detail::resolve_repeats_expander(pool, G, n_threads);
    uint64_t tot_len = 0;
    for (const auto& s : res.contigs) tot_len += s.size();
    uint64_t n50 = detail::calc_n50(res.contigs);

    std::cerr << "[carina_short] exSPAnder: ins=" << std::setprecision(1) << res.ins_stats.mu
              << "+/-" << res.ins_stats.sigma
              << " [" << res.ins_stats.ins_lo << "," << res.ins_stats.ins_hi << "]"
              << (res.ins_stats.is_rf ? " (RF)" : " (FR)")
              << " lam_k1x=" << res.lambda_k1x
              << " anchors=" << res.n_anchors << "/" << res.n_unitigs_pre_pe
              << " pe_joins=" << res.n_resolved_joins
              << " ov_joins=" << res.n_overlap_joins
              << " -> ctgs=" << res.contigs.size()
              << " tot=" << tot_len
              << " N50=" << n50
              << " (" << std::setprecision(2) << elapsed() << "s)\n";

    if (!detail::write_fasta(out_fa, res.contigs)) return 2;
    detail::write_gfa(out_gfa, res.contigs);

    if (!out_stats.empty()) {
        std::ofstream sf(out_stats);
        sf << "{\n"
           << "  \"mode\": \"short_multik_expander\",\n"
           << "  \"regimes_M\": 1,\n"
           << "  \"n_circular\": 0,\n"
           << "  \"status\": \"ok\",\n"
           << "  \"n_reads\": " << sp.n_reads << ",\n"
           << "  \"total_bp\": " << sp.total_bp << ",\n"
           << "  \"l_p50\": " << sp.l_p50 << ",\n"
           << "  \"l_p90\": " << sp.l_p90 << ",\n"
           << "  \"lambda_hap\": " << std::fixed << std::setprecision(2) << sp.lambda_hap << ",\n"
           << "  \"ec_fixes\": " << ec_fixes << ",\n"
           << "  \"k_ladder\": [";
        for (size_t i = 0; i < sp.k_ladder.size(); ++i) { if (i) sf << ", "; sf << sp.k_ladder[i]; }
        sf << "],\n"
           << "  \"insert_mu\": " << std::setprecision(1) << res.ins_stats.mu << ",\n"
           << "  \"insert_sigma\": " << std::setprecision(1) << res.ins_stats.sigma << ",\n"
           << "  \"pe_joins\": " << res.n_resolved_joins << ",\n"
           << "  \"ov_joins\": " << res.n_overlap_joins << ",\n"
           << "  \"n_contigs\": " << res.contigs.size() << ",\n"
           << "  \"total_len\": " << tot_len << ",\n"
           << "  \"n50\": " << n50 << ",\n"
           << "  \"wall_s\": " << std::setprecision(2) << elapsed() << "\n"
           << "}\n";
    }
    return 0;
}

} // namespace carina_short
