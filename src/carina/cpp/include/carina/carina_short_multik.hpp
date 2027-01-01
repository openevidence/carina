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
#include <unordered_set>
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
#include "carina/v10/read_files.hpp"
#if defined(__GLIBC__)
#include <malloc.h>
#endif

#include "carina/carina_ext_store.hpp"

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
                                std::vector<uint64_t>& offsets,
                                int n_threads = 1) {
    carina::v10::ReadFile in;
    if (!in.open(path, n_threads)) return false;
    for (std::string s, q; in.next(s, q); ) {
        for (const char c : s) if (c != ' ' && c != '\t') bases.push_back(char_to_base(c));
        offsets.push_back(bases.size());
    }
    return in.ok() && offsets.size() > 1;
}

inline int load_read_pool(const std::string& fq1, const std::string& fq2, ReadPool& pool) {
    pool.bases.clear();
    pool.offsets.clear();
    pool.offsets.push_back(0);
    pool.is_paired = !fq2.empty();
    pool.n_pairs = 0;

    if (!pool.is_paired) {
        if (!load_single_seqfile(fq1, pool.bases, pool.offsets, omp_get_max_threads())) {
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
        { ok1 = load_single_seqfile(fq1, b1, o1, std::max(1, omp_get_max_threads() / 2)); }
        #pragma omp section
        { ok2 = load_single_seqfile(fq2, b2, o2, std::max(1, omp_get_max_threads() / 2)); }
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
    constexpr int SHARDS_PER_PASS = 32;
    constexpr uint32_t MAX_HIST = 4096;
    std::vector<std::array<uint64_t, MAX_HIST + 1>> thist(static_cast<size_t>(T));
    for (auto& h : thist) h.fill(0);
    std::vector<uint64_t> t_over_cnt(static_cast<size_t>(T), 0);
    std::vector<uint64_t> t_over_mass(static_cast<size_t>(T), 0);
    std::vector<std::vector<uint64_t>> t_over_vals(static_cast<size_t>(T));

    for (int sb = 0; sb < N_SHARDS; sb += SHARDS_PER_PASS) {
        const int se = std::min(N_SHARDS, sb + SHARDS_PER_PASS);
        std::vector<std::array<std::vector<uint64_t>, SHARDS_PER_PASS>> tbufs(static_cast<size_t>(T));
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
                        int sh = static_cast<int>(mix64(ck) >> 56);
                        if (sh >= sb && sh < se) local[static_cast<size_t>(sh - sb)].push_back(ck);
                    }
                }
            }
        }
        #pragma omp parallel for num_threads(T) schedule(dynamic, 1)
        for (int sh = sb; sh < se; ++sh) {
            int tid = omp_get_thread_num();
            const size_t ls = static_cast<size_t>(sh - sb);
            size_t sz = 0;
            for (int t = 0; t < T; ++t) sz += tbufs[static_cast<size_t>(t)][ls].size();
            std::vector<uint64_t> bucket;
            bucket.reserve(sz);
            for (int t = 0; t < T; ++t) {
                auto& v = tbufs[static_cast<size_t>(t)][ls];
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
    }
    carina::trim_heap();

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
    constexpr int SHARDS_PER_PASS = 32;

    for (int sb = 0; sb < N_SHARDS; sb += SHARDS_PER_PASS) {
        const int se = std::min(N_SHARDS, sb + SHARDS_PER_PASS);
        std::vector<std::array<std::vector<uint64_t>, SHARDS_PER_PASS>> tbufs(static_cast<size_t>(T));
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
                        int sh = static_cast<int>(mix64(ck) >> 56);
                        if (sh >= sb && sh < se) local[static_cast<size_t>(sh - sb)].push_back(ck);
                    }
                }
            }
        }
        #pragma omp parallel for num_threads(T) schedule(dynamic, 1)
        for (int sh = sb; sh < se; ++sh) {
            const size_t ls = static_cast<size_t>(sh - sb);
            size_t sz = 0;
            for (int t = 0; t < T; ++t) sz += tbufs[static_cast<size_t>(t)][ls].size();
            std::vector<uint64_t> bucket;
            bucket.reserve(sz);
            for (int t = 0; t < T; ++t) {
                auto& v = tbufs[static_cast<size_t>(t)][ls];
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
    }
    carina::trim_heap();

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
    constexpr int SHARDS_PER_PASS = 32;
    for (int sb = 0; sb < N_SHARDS; sb += SHARDS_PER_PASS) {
        const int se = std::min(N_SHARDS, sb + SHARDS_PER_PASS);
        std::vector<std::array<std::vector<TaggedKmer>, SHARDS_PER_PASS>> rbufs(static_cast<size_t>(T));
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
                            int sh = static_cast<int>(ck.hash() >> 56);
                            if (sh >= sb && sh < se) local[static_cast<size_t>(sh - sb)].push_back({ck, 1U});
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
                            int sh = static_cast<int>(ck.hash() >> 56);
                            if (sh >= sb && sh < se) local[static_cast<size_t>(sh - sb)].push_back({ck, 0U});
                        }
                    }
                }
            }
        }
        #pragma omp parallel for num_threads(T) schedule(dynamic, 1)
        for (int sh = sb; sh < se; ++sh) {
            const size_t ls = static_cast<size_t>(sh - sb);
            size_t rsz = 0, usz = 0;
            for (int t = 0; t < T; ++t) {
                rsz += rbufs[static_cast<size_t>(t)][ls].size();
                usz += ubufs[static_cast<size_t>(t)][static_cast<size_t>(sh)].size();
            }
            std::vector<TaggedKmer> rb;
            rb.reserve(rsz);
            for (int t = 0; t < T; ++t) {
                auto& v = rbufs[static_cast<size_t>(t)][ls];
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
                        (require_prev_verified ? ((flags & 2U) && rcnt >= std::max<uint32_t>(1U, min_solid_k)) : (rcnt >= min_solid_k));
            if (keep) {
                float cov = (rcnt >= min_solid_k)
                    ? static_cast<float>(rcnt)
                    : (in_utg ? std::max(static_cast<float>(rcnt), ucov_max) : static_cast<float>(rcnt));
                out.push_back({cur_k, rcnt, cov, flags});
            }
        }
        }
    }
    carina::trim_heap();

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

// Can the reads of the lesser arm of a bubble be those of the greater one with an error? Of `cov_major` reads
// cov_major * err_rate / 3 are expected to have the same wrong base at a site. That is a mean over all sites; the rate
// at any one is not known, and given its mean alone it is distributed exponentially (maximum entropy). Poisson counts
// at such rates are geometric: P(at least m) = (mean / (1 + mean))^m. There are three wrong bases at each of `sites`.
// The arm is an error unless less than one of all these would be read so often by chance. All depths are of reads.
inline bool is_error_bubble_minor(double cov_major, double cov_minor, double err_rate, double sites) noexcept {
    if (cov_minor <= 0.0) return true;
    if (cov_minor >= cov_major) return false;
    const double mean = cov_major * err_rate / 3.0;
    return std::log(3.0 * std::max(1.0, sites)) - cov_minor * std::log1p(1.0 / mean) >= 0.0;
}

// Exact left-truncated Poisson majority-survival threshold (0 tuning constants):
// is_error_bubble_minor() truncates minor arms below k_cut = ceil(ln(3*sites) / ln(1 + 3/(cov_major*err_rate))).
// Under X ~ Pois(lam) truncated to X >= k_cut, P(X >= k_cut) > 0.5 iff E[X | X >= k_cut] > mu_50(k_cut).
// Below mu_50, strictly >50% of minor variant sites dropped out into shared major spacers, so unspanned spacer
// chaining would emit a mis-phased chimeric duplicate of the major strain rather than the minor strain.
inline double truncated_poisson_majority_mean(double cov_major, double err_rate, double sites) noexcept {
    const double mean = std::max(1e-9, cov_major * std::max(1e-6, err_rate) / 3.0);
    const double c_cut = std::log(3.0 * std::max(1.0, sites)) / std::log1p(1.0 / mean);
    const int k_cut = std::max(2, static_cast<int>(std::ceil(c_cut)));
    auto pois_tail = [](double lam, int m) noexcept -> double {
        if (m <= 0) return 1.0;
        if (lam <= 0.0) return 0.0;
        // Summed from m away from the mode, until a term no longer counts: exp(-lam) alone is 0 beyond lam = 745.
        auto pmf = [lam](int j) noexcept { return std::exp(j * std::log(lam) - lam - std::lgamma(j + 1.0)); };
        double sum = 0.0;
        if (m > static_cast<int>(lam)) {
            double term = pmf(m);
            for (int j = m; sum + term > sum; term *= lam / static_cast<double>(++j)) sum += term;
            return std::min(1.0, sum);
        }
        double term = pmf(m - 1);
        for (int j = m - 1; j >= 0 && sum + term > sum; term *= static_cast<double>(j--) / lam) sum += term;
        return std::clamp(1.0 - sum, 0.0, 1.0);
    };
    double lo = 0.0, hi = static_cast<double>(k_cut) + 4.0;
    for (int it = 0; it < 40; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (pois_tail(mid, k_cut) < 0.5) lo = mid; else hi = mid;
    }
    const double lam50 = 0.5 * (lo + hi);
    const double p_k = std::max(1e-12, pois_tail(lam50, k_cut));
    const double p_km1 = pois_tail(lam50, k_cut - 1);
    return lam50 * (p_km1 / p_k);
}

// `reads_per_word`: how many reads there are over a place for each that has a whole word of k bases there.
inline void simplify_dbg(BidirectedGraph& G, bool is_final_round, double err_rate, double reads_per_word) {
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
        double sites = 0.0; // distinct k-mers
        for (const auto& u : G.unitigs) sites += static_cast<double>(u.seq.size()) - static_cast<double>(ov);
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
                            if (!is_error_bubble_minor(reads_per_word * arms[maj].cov, reads_per_word * arms[m].cov, err_rate, sites)) continue;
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
            // A cross-link leads from one sequence to another. What leaves a sequence and comes back to it beside one
            // stronger unitig is a version of that one: an error only if it is read as rarely as errors are.
            // So is what leads from one strain to another that is not eight times as deep: a read of the one with the
            // base of the other where they differ. Without it both strains still go on.
            struct Side { bool strong = true, all = true; float least = 0.0f; uint32_t beside = 0xFFFFFFFFU; };
            auto look = [&](const std::vector<uint32_t>& ends, const std::vector<std::vector<uint32_t>>& back) {
                Side side;
                for (uint32_t p : ends) {
                    if (!alive[p >> 1]) continue;
                    float best_alt = 0.0f;
                    for (uint32_t sib : back[p]) {
                        if ((sib >> 1) != u && alive[sib >> 1] && G.cov_dir(sib) > best_alt) { best_alt = G.cov_dir(sib); side.beside = sib; }
                    }
                    side.strong = side.strong && best_alt >= std::max(cov_u * 8.0f, 3.0f);
                    side.all = side.all && best_alt > 0.0f;
                    side.least = side.least > 0.0f ? std::min(side.least, best_alt) : best_alt;
                }
                return side;
            };
            const Side left = look(G.in_adj[d], G.out_adj), right = look(G.out_adj[d], G.in_adj);
            const bool one_each = G.in_adj[d].size() == 1 && G.out_adj[d].size() == 1;
            const bool version = one_each && left.beside == right.beside && left.beside != 0xFFFFFFFFU;
            const bool error = one_each && left.all && right.all && is_error_bubble_minor(reads_per_word * std::max(left.least, right.least), reads_per_word * cov_u, err_rate, sites);
            if (version ? left.strong && right.strong && error : (left.strong && right.strong) || error) { alive[u] = 0; removed++; }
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
            const size_t full_ov = static_cast<size_t>(std::max(0, k - 1));
            const size_t half_ov = static_cast<size_t>(std::max(0, (k - ks) / 2));
            #pragma omp for schedule(dynamic, 128)
            for (size_t u = 0; u < U; ++u) {
                const auto& s = G.unitigs[u].seq;
                if (static_cast<int>(s.size()) < ks) continue;
                // At 1-to-many forks A -> {B1, B2}, B_i trims its redundant full_ov prefix so A keeps 100% of its unique 31-mers up to the fork;
                // at many-to-1 joins {A1, A2} -> B, A_i trims its redundant full_ov suffix so B keeps 100% of its unique 31-mers from base 0!
                const bool in_from_fork = (G.in_adj[2 * u].size() == 1 && G.out_adj[G.in_adj[2 * u][0]].size() >= 2);
                const bool out_to_join  = (G.out_adj[2 * u].size() == 1 && G.in_adj[G.out_adj[2 * u][0]].size() >= 2);
                size_t trim_l = 0, trim_r = 0;
                if (in_from_fork && s.size() > full_ov + static_cast<size_t>(ks)) trim_l = full_ov;
                else if (G.in_adj[2 * u].size() == 1 && G.out_adj[G.in_adj[2 * u][0]].size() == 1 && s.size() > 2 * half_ov + static_cast<size_t>(ks)) trim_l = half_ov;
                if (out_to_join && s.size() > trim_l + full_ov + static_cast<size_t>(ks)) trim_r = full_ov;
                else if (G.out_adj[2 * u].size() == 1 && G.in_adj[G.out_adj[2 * u][0]].size() == 1 && s.size() > trim_l + half_ov + static_cast<size_t>(ks)) trim_r = half_ov;
                const size_t j_end = s.size() - trim_r;
                uint64_t fwd = 0, rc = 0;
                int valid = 0;
                for (size_t j = trim_l; j < j_end; ++j) {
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
                    if (path_hits.size() >= 3) {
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
                uint32_t cand_du = SShard::EMPTY, cand2_du = SShard::EMPTY;
                int32_t cand_start = 0, cand2_start = 0;
                int agree = 0, agree2 = 0;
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
                            } else if (mapped_du != cand_du) {
                                if (cand2_du == SShard::EMPTY || mapped_du != cand2_du) {
                                    cand2_du = mapped_du; cand2_start = mapped_start; agree2 = 1;
                                } else if (std::abs(mapped_start - cand2_start) <= 2) {
                                    agree2++;
                                }
                            }
                        }
                    }
                }
                if (agree >= 2) {
                    best.dir_u = cand_du; best.start = cand_start;
                    if (agree2 >= 2 && cand2_du != cand_du) { best.dir_u2 = cand2_du; best.start2 = cand2_start; }
                }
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
// G_0-Tandem-Safe Overlapping Paired-End 5'-Consensus Super-Read Merger
// ============================================================================
// Merges overlapping paired-end mates (R1, R2) into 5'-consensus super-reads M ONLY when:
//   (1) bitplane-verified overlap ov >= 25 (or adapter-trimming read-through F >= 50) achieves >= 95% identity
//       with unique best score (best_score >= second_best + 10),
//   (2) exact center tie mismatches (p1 == p2 && b1 != b2) are rejected so M(R2, R1) == rc(M(R1, R2)) bit-for-bit,
//   (3) FR vs RF library polarity is auto-detected symmetrically so 100%-RC (FR <-> RF) produces bit-identical M, and
//   (4) at least one k0-mer inside the overlap belongs to a G_0 unitig that CANNOT reach itself within <= 800 bp
//       in G_0 (mathematically preventing local tandem-repeat copy collapse!).
inline size_t merge_overlapping_pairs_tandem_safe(
    const ReadPool& pool,
    const BidirectedGraph& G0,
    int k0,
    ReadPool& dbg_pool,
    int n_threads)
{
    dbg_pool = ReadPool{};
    if (!pool.is_paired || pool.n_pairs == 0 || G0.unitigs.empty() || k0 < 15 || k0 > 31) return 0;

    const int T = std::max(1, n_threads);
    const size_t U0 = G0.n_unitigs();
    const int ov0 = k0 - 1;
    constexpr int32_t MAX_TANDEM_SPAN = 800;

    // 1. Identify short local tandem-cycle unitigs in G0 via bounded 800-bp BFS from each directed unitig 2*u
    std::vector<uint8_t> is_tandem(U0, 0U);
    #pragma omp parallel for num_threads(T) schedule(dynamic, 64)
    for (size_t u = 0; u < U0; ++u) {
        if (G0.unitigs[u].seq.size() > static_cast<size_t>(MAX_TANDEM_SPAN + ov0)) continue;
        const uint32_t start_d = static_cast<uint32_t>(2 * u);
        if (G0.out_adj[start_d].empty() || G0.in_adj[start_d].empty()) continue;
        std::vector<std::pair<uint32_t, int32_t>> q;
        std::unordered_map<uint32_t, int32_t> best_d;
        for (uint32_t nxt : G0.out_adj[start_d]) {
            if (nxt == start_d) { is_tandem[u] = 1U; break; }
            int32_t step = std::max<int32_t>(1, static_cast<int32_t>(G0.len_dir(nxt)) - ov0);
            if (step <= MAX_TANDEM_SPAN) { best_d[nxt] = step; q.push_back({nxt, step}); }
        }
        size_t qi = 0;
        while (!is_tandem[u] && qi < q.size() && q.size() < 256) {
            auto [cur, dist] = q[qi++];
            for (uint32_t nxt : G0.out_adj[cur]) {
                if (nxt == start_d) { is_tandem[u] = 1U; break; }
                int32_t nd = dist + std::max<int32_t>(1, static_cast<int32_t>(G0.len_dir(nxt)) - ov0);
                if (nd > MAX_TANDEM_SPAN) continue;
                auto it = best_d.find(nxt);
                if (it == best_d.end() || nd < it->second) {
                    best_d[nxt] = nd;
                    q.push_back({nxt, nd});
                }
            }
        }
    }

    // 2. Build fast 64-shard open-addressing set of strictly 1x single-copy (occ==1, non-tandem, cov <= 1.65*lam_1x) G0 k0-mers
    const double lam_1x_g0 = std::max(1.0, estimate_graph_lambda_1x(G0));
    const KmerGeom g0 = KmerGeom::make(k0, 1);
    constexpr int N_SH = 64;
    std::vector<std::array<std::vector<uint64_t>, N_SH>> t_km(static_cast<size_t>(T));
    #pragma omp parallel num_threads(T)
    {
        auto& loc = t_km[static_cast<size_t>(omp_get_thread_num())];
        #pragma omp for schedule(dynamic, 128)
        for (size_t u = 0; u < U0; ++u) {
            if (is_tandem[u] || static_cast<double>(G0.unitigs[u].cov) > 1.65 * lam_1x_g0) continue;
            const auto& s = G0.unitigs[u].seq;
            if (static_cast<int>(s.size()) < k0) continue;
            uint64_t fwd = 0, rc = 0;
            int valid = 0;
            for (char ch : s) {
                uint8_t b = char_to_base(ch);
                if (b >= 4) { valid = 0; fwd = rc = 0; continue; }
                fwd = ((fwd << 2) | b) & g0.top_mask;
                rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << g0.top_shift);
                if (++valid >= k0) {
                    uint64_t ck = (fwd < rc) ? fwd : rc;
                    loc[static_cast<size_t>(mix64(ck) >> 58)].push_back(ck);
                }
            }
        }
    }
    struct K0SetShard {
        std::vector<uint64_t> slots;
        uint32_t mask = 0;
        inline bool contains(uint64_t ck) const noexcept {
            if (slots.empty()) return false;
            uint32_t p = static_cast<uint32_t>(mix64(ck)) & mask;
            while (true) {
                uint64_t v = slots[p];
                if (v == ~0ULL) return false;
                if (v == ck) return true;
                p = (p + 1U) & mask;
            }
        }
    };
    std::array<K0SetShard, N_SH> non_tandem_k0;
    #pragma omp parallel for num_threads(T) schedule(dynamic, 1)
    for (int sh = 0; sh < N_SH; ++sh) {
        size_t sz = 0;
        for (int t = 0; t < T; ++t) sz += t_km[static_cast<size_t>(t)][static_cast<size_t>(sh)].size();
        std::vector<uint64_t> v;
        v.reserve(sz);
        for (int t = 0; t < T; ++t) {
            auto& tv = t_km[static_cast<size_t>(t)][static_cast<size_t>(sh)];
            v.insert(v.end(), tv.begin(), tv.end());
            std::vector<uint64_t>().swap(tv);
        }
        std::sort(v.begin(), v.end());
        std::vector<uint64_t> uniq1;
        uniq1.reserve(v.size());
        for (size_t i = 0; i < v.size(); ) {
            size_t j = i + 1;
            while (j < v.size() && v[j] == v[i]) ++j;
            if (j - i == 1) uniq1.push_back(v[i]);
            i = j;
        }
        if (uniq1.empty()) continue;
        uint32_t cap = 16U;
        while (cap < uniq1.size() * 2U) cap <<= 1U;
        auto& hs = non_tandem_k0[static_cast<size_t>(sh)];
        hs.slots.assign(cap, ~0ULL);
        hs.mask = cap - 1U;
        for (uint64_t ck : uniq1) {
            if (ck == ~0ULL) continue;
            uint32_t p = static_cast<uint32_t>(mix64(ck)) & hs.mask;
            while (hs.slots[p] != ~0ULL) p = (p + 1U) & hs.mask;
            hs.slots[p] = ck;
        }
    }
    auto has_non_tandem_k0 = [&](const uint8_t* seq, int len) noexcept -> bool {
        if (len < k0) return false;
        uint64_t fwd = 0, rc = 0;
        int valid = 0;
        for (int i = 0; i < len; ++i) {
            uint8_t b = seq[i];
            if (b >= 4) { valid = 0; fwd = rc = 0; continue; }
            fwd = ((fwd << 2) | b) & g0.top_mask;
            rc = (rc >> 2) | (static_cast<uint64_t>(b ^ 3U) << g0.top_shift);
            if (++valid >= k0) {
                uint64_t ck = (fwd < rc) ? fwd : rc;
                if (non_tandem_k0[static_cast<size_t>(mix64(ck) >> 58)].contains(ck)) return true;
            }
        }
        return false;
    };

    // Fast planar bitplane overlap matcher for one (A, S2) orientation (L1, L2 <= 512, 0 Ns)
    struct BitPlanes {
        uint64_t lo[9]{}, hi[9]{};
        int len = 0;
        bool clean = true;
        inline void pack(const uint8_t* p, int n, bool do_rc) noexcept {
            len = n;
            clean = (n >= 25 && n <= 512);
            if (!clean) return;
            const int nw = (n + 63) >> 6;
            for (int w = 0; w <= nw; ++w) lo[w] = hi[w] = 0ULL;
            for (int i = 0; i < n; ++i) {
                uint8_t b = do_rc ? static_cast<uint8_t>(p[n - 1 - i] ^ 3U) : p[i];
                if (p[do_rc ? (n - 1 - i) : i] >= 4U) { clean = false; return; }
                const uint64_t bit = 1ULL << (i & 63);
                if (b & 1U) lo[i >> 6] |= bit;
                if (b & 2U) hi[i >> 6] |= bit;
            }
        }
        inline void word64(int off, uint64_t& w_lo, uint64_t& w_hi) const noexcept {
            const int w = off >> 6, sh = off & 63;
            if (sh == 0) { w_lo = lo[w]; w_hi = hi[w]; }
            else {
                w_lo = (lo[w] >> sh) | (lo[w + 1] << (64 - sh));
                w_hi = (hi[w] >> sh) | (hi[w + 1] << (64 - sh));
            }
        }
    };
    auto count_mism = [](const BitPlanes& A, int offA, const BitPlanes& B, int offB, int len, int max_mism) noexcept -> int {
        int mism = 0, pos = 0;
        while (pos + 64 <= len) {
            uint64_t alo, ahi, blo, bhi;
            A.word64(offA + pos, alo, ahi);
            B.word64(offB + pos, blo, bhi);
            mism += __builtin_popcountll((alo ^ blo) | (ahi ^ bhi));
            if (mism > max_mism) return mism;
            pos += 64;
        }
        const int rem = len - pos;
        if (rem > 0) {
            uint64_t alo, ahi, blo, bhi;
            A.word64(offA + pos, alo, ahi);
            B.word64(offB + pos, blo, bhi);
            const uint64_t mask = (1ULL << rem) - 1ULL;
            mism += __builtin_popcountll(((alo ^ blo) | (ahi ^ bhi)) & mask);
        }
        return mism;
    };

    // 3. Auto-detect FR vs RF library orientation across a deterministic stride of pairs (exact D_2 100%-RC invariance!)
    uint64_t fr_hits = 0, rf_hits = 0;
    const size_t sample_step = std::max<size_t>(1, pool.n_pairs / 32768);
    #pragma omp parallel for num_threads(T) reduction(+:fr_hits, rf_hits) schedule(static)
    for (size_t pi = 0; pi < pool.n_pairs; pi += sample_step) {
        const int L1 = static_cast<int>(pool.read_len(2 * pi));
        const int L2 = static_cast<int>(pool.read_len(2 * pi + 1));
        const uint8_t* p1 = pool.read_ptr(2 * pi);
        const uint8_t* p2 = pool.read_ptr(2 * pi + 1);
        BitPlanes b1_f, b2_rc, b1_rc, b2_f;
        b1_f.pack(p1, L1, false); b2_rc.pack(p2, L2, true);
        if (b1_f.clean && b2_rc.clean) {
            const int lim = std::min(L1, L2);
            for (int ov = 25; ov <= lim; ++ov) {
                const int max_m = ov / 20;
                if (count_mism(b1_f, L1 - ov, b2_rc, 0, ov, max_m) <= max_m) { fr_hits++; break; }
            }
        }
        b1_rc.pack(p1, L1, true); b2_f.pack(p2, L2, false);
        if (b1_rc.clean && b2_f.clean) {
            const int lim = std::min(L1, L2);
            for (int ov = 25; ov <= lim; ++ov) {
                const int max_m = ov / 20;
                if (count_mism(b1_rc, L1 - ov, b2_f, 0, ov, max_m) <= max_m) { rf_hits++; break; }
            }
        }
    }
    if (fr_hits < 32 && rf_hits < 32) return 0;
    const bool is_rf = (rf_hits > fr_hits * 2);

    // 4. Parallel deterministic pair merging into thread-chunked buffers, concatenated in exact pair index order
    const size_t n_chunks = std::max<size_t>(1, static_cast<size_t>(T) * 4);
    std::vector<std::vector<uint8_t>> ch_bases(n_chunks);
    std::vector<std::vector<uint32_t>> ch_lens(n_chunks);
    size_t n_merged = 0;

    #pragma omp parallel for num_threads(T) reduction(+:n_merged) schedule(dynamic, 1)
    for (size_t ci = 0; ci < n_chunks; ++ci) {
        const size_t p_lo = (ci * pool.n_pairs) / n_chunks;
        const size_t p_hi = ((ci + 1) * pool.n_pairs) / n_chunks;
        auto& out_b = ch_bases[ci];
        auto& out_l = ch_lens[ci];
        out_b.reserve((p_hi - p_lo) * 220);
        out_l.reserve((p_hi - p_lo) * 2);
        uint8_t a_seq[512], s2_seq[512], m_seq[1024];
        BitPlanes bpA, bpS2;

        for (size_t pi = p_lo; pi < p_hi; ++pi) {
            const int L1 = static_cast<int>(pool.read_len(2 * pi));
            const int L2 = static_cast<int>(pool.read_len(2 * pi + 1));
            const uint8_t* r1 = pool.read_ptr(2 * pi);
            const uint8_t* r2 = pool.read_ptr(2 * pi + 1);

            bool merged_ok = false;
            int merged_len = 0;
            bpA.pack(r1, L1, is_rf);
            bpS2.pack(r2, L2, !is_rf);
            if (bpA.clean && bpS2.clean) {
                const int lim = std::min(L1, L2);
                int best_sc = -1000000, sec_sc = -1000000, best_mode = 0, best_ov = 0;
                // Scan all overlaps >= k0 with <= 1 mismatch to veto any pair with >= 2 competing alignments,
                // while accepting ONLY exact 0-mismatch overlaps >= max(42, 2*k0) anchored on a verified 1x G0 k0-mer!
                const int min_accept_ov = std::max(42, 2 * k0);
                for (int ov = std::max(21, k0); ov <= lim; ++ov) {
                    const int m = count_mism(bpA, L1 - ov, bpS2, 0, ov, 1);
                    if (m == 0 && ov >= min_accept_ov) {
                        if (ov > best_sc) { sec_sc = best_sc; best_sc = ov; best_mode = 1; best_ov = ov; }
                        else if (ov > sec_sc) { sec_sc = ov; }
                    } else if (m <= 1) {
                        sec_sc = std::max(sec_sc, ov - 5 * m);
                    }
                }
                for (int F = std::max(50, 2 * k0); F < lim; ++F) {
                    const int m = count_mism(bpA, 0, bpS2, L2 - F, F, 1);
                    if (m == 0) {
                        if (F > best_sc) { sec_sc = best_sc; best_sc = F; best_mode = 2; best_ov = F; }
                        else if (F > sec_sc) { sec_sc = F; }
                    } else if (m <= 1) {
                        sec_sc = std::max(sec_sc, F - 5 * m);
                    }
                }

                if (best_mode != 0 && sec_sc < 0) {
                    for (int i = 0; i < L1; ++i) a_seq[i] = is_rf ? static_cast<uint8_t>(r1[L1 - 1 - i] ^ 3U) : r1[i];
                    for (int i = 0; i < L2; ++i) s2_seq[i] = (!is_rf) ? static_cast<uint8_t>(r2[L2 - 1 - i] ^ 3U) : r2[i];
                    bool center_tie = false;
                    if (best_mode == 1) {
                        const int ov = best_ov;
                        for (int i = 0; i < L1 - ov; ++i) m_seq[i] = a_seq[i];
                        for (int i = 0; i < ov; ++i) {
                            const int d1 = L1 - ov + i;      // 5' distance in A
                            const int d2 = L2 - 1 - i;       // 5' distance in original mate B
                            const uint8_t b1 = a_seq[d1], b2 = s2_seq[i];
                            if (b1 == b2) m_seq[d1] = b1;
                            else if (d1 < d2) m_seq[d1] = b1;
                            else if (d2 < d1) m_seq[d1] = b2;
                            else { center_tie = true; break; }
                        }
                        if (!center_tie && has_non_tandem_k0(m_seq + (L1 - ov), ov)) {
                            for (int i = ov; i < L2; ++i) m_seq[L1 - ov + i] = s2_seq[i];
                            merged_len = L1 + L2 - ov;
                            merged_ok = true;
                        }
                    } else {
                        const int F = best_ov;
                        for (int i = 0; i < F; ++i) {
                            const int d1 = i;
                            const int d2 = F - 1 - i;
                            const uint8_t b1 = a_seq[i], b2 = s2_seq[L2 - F + i];
                            if (b1 == b2) m_seq[i] = b1;
                            else if (d1 < d2) m_seq[i] = b1;
                            else if (d2 < d1) m_seq[i] = b2;
                            else { center_tie = true; break; }
                        }
                        if (!center_tie && has_non_tandem_k0(m_seq, F)) {
                            merged_len = F;
                            merged_ok = true;
                        }
                    }
                }
            }

            if (merged_ok) {
                out_b.insert(out_b.end(), m_seq, m_seq + merged_len);
                out_l.push_back(static_cast<uint32_t>(merged_len));
                ++n_merged;
            } else {
                out_b.insert(out_b.end(), r1, r1 + L1);
                out_l.push_back(static_cast<uint32_t>(L1));
                out_b.insert(out_b.end(), r2, r2 + L2);
                out_l.push_back(static_cast<uint32_t>(L2));
            }
        }
    }

    size_t tot_reads = 0, tot_bases = 0;
    for (size_t ci = 0; ci < n_chunks; ++ci) {
        tot_reads += ch_lens[ci].size();
        tot_bases += ch_bases[ci].size();
    }
    dbg_pool.is_paired = false;
    dbg_pool.n_pairs = 0;
    dbg_pool.bases.reserve(tot_bases);
    dbg_pool.offsets.reserve(tot_reads + 1);
    dbg_pool.offsets.push_back(0);
    uint64_t cur_off = 0;
    for (size_t ci = 0; ci < n_chunks; ++ci) {
        dbg_pool.bases.insert(dbg_pool.bases.end(), ch_bases[ci].begin(), ch_bases[ci].end());
        std::vector<uint8_t>().swap(ch_bases[ci]);
        for (uint32_t l : ch_lens[ci]) {
            cur_off += l;
            dbg_pool.offsets.push_back(cur_off);
        }
        std::vector<uint32_t>().swap(ch_lens[ci]);
    }
    return n_merged;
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

inline void sort_contigs(std::vector<std::string>& contigs) {
    std::sort(contigs.begin(), contigs.end(), [](const std::string& a, const std::string& b) {
        if (a.size() != b.size()) return a.size() > b.size();
        return a < b;
    });
    contigs.erase(std::unique(contigs.begin(), contigs.end()), contigs.end());
}

// Two strains of unlike abundance: where they differ the graph has two arms, and the deeper one is always of the more
// abundant strain, however far apart these places are. (The two alleles of a diploid genome are equally deep.)
// Of every oriented unitig from which two such arms lead to one other: these.
// That two arms are unlike is told by the reads on them, `words_per_read` k-mers each: the likelihood ratio of two Poisson
// depths against a common one, with a mistake among all arms expected in less than one graph of 20. Around a repeat the
// depth of an arm is the number of its copies: that says nothing about strains.
struct StrainArms {
    static constexpr uint32_t kNone = 0xFFFFFFFFU;
    struct Fork { uint32_t more = kNone, less = kNone, sink = kNone; };
    std::vector<Fork> at;
    size_t n = 0; // each is there twice, once on either strand
    bool global_strain = false;
    double theta = 1.0;
    double d_mode = 0.0;
    size_t max_unspanned_spacer = 0;

    bool has(uint32_t d) const { return at[d].sink != kNone; }
    // Exact 3-way Poisson Bayes minor-strain classification (0 magic constants):
    // cb is closer to theta * ca than BOTH major rate ca AND 1-read sequencing-error floor 1.0!
    bool is_minor_rate(double ca, double cb) const noexcept {
        if (!(global_strain && theta > 0.0 && theta < 1.0 && ca > 0.0 && cb > 0.0)) return false;
        const double lam_m = theta * ca;
        if (!(lam_m > 1.0)) return false;
        const bool below_major = cb * (-std::log(theta)) < ca * (1.0 - theta);
        const bool above_error = cb * std::log(lam_m) > (lam_m - 1.0);
        return below_major && above_error;
    }
    bool is_single_copy(double c) const noexcept {
        return !(d_mode > 0.0) || (c * std::log(2.0) < d_mode);
    }
};
inline StrainArms find_strain_arms(const BidirectedGraph& G, double words_per_read, const std::vector<double>* exact_cov = nullptr, double span_ref = 0.0, double err_rate = 0.0) {
    const size_t D = 2 * G.n_unitigs(), ov = static_cast<size_t>(G.k - 1);
    auto cov_of = [&](uint32_t d) noexcept -> double {
        return exact_cov ? (*exact_cov)[d >> 1] : static_cast<double>(G.cov_dir(d));
    };
    StrainArms arms;
    arms.at.resize(D);
    for (size_t s = 0; s < D; ++s) {
        if (G.out_adj[s].size() != 2) continue;
        uint32_t a = G.out_adj[s][0], b = G.out_adj[s][1];
        if (G.in_adj[a].size() != 1 || G.in_adj[b].size() != 1 || G.out_adj[a].size() != 1 || G.out_adj[b].size() != 1) continue;
        const uint32_t sink = G.out_adj[a][0];
        if (G.out_adj[b][0] != sink || G.in_adj[sink].size() != 2) continue;
        const uint32_t us = static_cast<uint32_t>(s >> 1), ut = sink >> 1;
        if ((a >> 1) == (b >> 1) || us == ut || us == (a >> 1) || us == (b >> 1) || ut == (a >> 1) || ut == (b >> 1)) continue;
        if (!similar_bubble_seqs(G.seq_dir(a), G.seq_dir(b), 0.12)) continue;
        const double ca = cov_of(a), cb = cov_of(b);
        if (cb > ca || (cb == ca && G.seq_dir(b) < G.seq_dir(a))) std::swap(a, b);
        arms.at[s] = {a, b, sink};
        ++arms.n;
    }
    auto plain_beyond = [&](uint32_t d) { return G.out_adj[d].size() <= 1 || arms.has(d); };
    auto places = [&](uint32_t d) { return std::max(1.0, static_cast<double>(G.len_dir(d)) - static_cast<double>(ov)); };
    auto reads = [&](uint32_t d) { return std::max(1e-9, cov_of(d) * places(d) / std::max(1.0, words_per_read)); };

    // Estimate single-copy modal backbone depth D_mode (length-weighted median of unitig coverages)
    // and total single-copy backbone length L_1x (exact Poi(D_mode) vs Poi(2*D_mode) crossover: c*log(2) < D_mode).
    double l_1x = 0.0;
    {
        std::vector<std::pair<double, double>> cov_len;
        cov_len.reserve(G.n_unitigs());
        double tot_l = 0.0;
        for (size_t u = 0; u < G.n_unitigs(); ++u) {
            const double l = std::max(1.0, static_cast<double>(G.unitigs[u].seq.size()) - static_cast<double>(ov));
            const double c = exact_cov ? (*exact_cov)[u] : static_cast<double>(G.unitigs[u].cov);
            if (c > 0.0) { cov_len.push_back({c, l}); tot_l += l; }
        }
        if (!cov_len.empty() && tot_l > 0.0) {
            std::sort(cov_len.begin(), cov_len.end());
            double acc = 0.0;
            for (const auto& [c, l] : cov_len) {
                acc += l;
                if (acc * 2.0 >= tot_l) { arms.d_mode = c; break; }
            }
            for (const auto& [c, l] : cov_len) {
                if (arms.is_single_copy(c)) l_1x += l;
            }
        }
        if (l_1x < 1.0) l_1x = std::max(1.0, tot_l);
    }

    // Canonical unconstrained 1-parameter global folded-Binomial mixture BIC test over theta in (0, 1):
    // Strictly on SINGLE-COPY Kirchhoff bubbles (c_flank * log(2) < D_mode && (ca+cb) * log(2) < D_mode),
    // rejecting multi-copy repeat/rRNA diverged copies on single isolates (0 magic constants!).
    struct BubObs { double ra, rb, pa, pb, ell0, ca, cb; };
    std::vector<BubObs> clean_bubs;
    for (uint32_t s = 0; s < D; ++s) {
        if (!arms.has(s) || s > (arms.at[s].sink ^ 1U)) continue;
        if (!plain_beyond(s ^ 1U) || !plain_beyond(arms.at[s].sink)) continue;
        const uint32_t a = arms.at[s].more, b = arms.at[s].less, sink = arms.at[s].sink;
        const double ca = cov_of(a), cb = cov_of(b);
        const double d_flank = 0.5 * (cov_of(s) + cov_of(sink));
        if (!arms.is_single_copy(d_flank) || !arms.is_single_copy(ca + cb)) continue;
        const double ra = reads(a), rb = reads(b), pa = places(a), pb = places(b);
        const double p0 = pa / (pa + pb), q0 = 1.0 - p0;
        const double x0 = ra * std::log(p0) + rb * std::log(q0);
        const double y0 = ra * std::log(q0) + rb * std::log(p0);
        const double ell0 = std::max(x0, y0) + std::log1p(std::exp(-std::abs(x0 - y0)));
        clean_bubs.push_back({ra, rb, pa, pb, ell0, ca, cb});
    }
    if (clean_bubs.size() >= 2u) {
        auto eval_ll = [&](double th) -> double {
            double ll = 0.0;
            for (const auto& bo : clean_bubs) {
                const double q1 = (th * bo.pb) / (bo.pa + th * bo.pb), p1 = 1.0 - q1;
                const double x1 = bo.ra * std::log(p1) + bo.rb * std::log(q1);
                const double y1 = bo.ra * std::log(q1) + bo.rb * std::log(p1);
                ll += (std::max(x1, y1) + std::log1p(std::exp(-std::abs(x1 - y1)))) - bo.ell0;
            }
            return ll;
        };
        const double inv_phi = 0.6180339887498949;
        double lo = std::log(1e-4), hi = 0.0;
        double c = hi - inv_phi * (hi - lo), d = lo + inv_phi * (hi - lo);
        double fc = eval_ll(std::exp(c)), fd = eval_ll(std::exp(d));
        for (int it = 0; it < 40; ++it) {
            if (fc < fd) { lo = c; c = d; fc = fd; d = lo + inv_phi * (hi - lo); fd = eval_ll(std::exp(d)); }
            else         { hi = d; d = c; fd = fc; c = hi - inv_phi * (hi - lo); fc = eval_ll(std::exp(c)); }
        }
        const double best_th = std::exp(0.5 * (lo + hi));
        const double best_ll = eval_ll(best_th);
        size_t n_favor = 0;
        double ll_vs_err = 0.0;
        std::vector<double> rbs;
        rbs.reserve(clean_bubs.size());
        for (const auto& bo : clean_bubs) {
            const double q1 = (best_th * bo.pb) / (bo.pa + best_th * bo.pb), p1 = 1.0 - q1;
            const double x1 = bo.ra * std::log(p1) + bo.rb * std::log(q1);
            const double y1 = bo.ra * std::log(q1) + bo.rb * std::log(p1);
            if ((std::max(x1, y1) + std::log1p(std::exp(-std::abs(x1 - y1)))) > bo.ell0) ++n_favor;
            // Exact Poisson LLR of minor reads rb under H_strain(lam_m) vs 1-read error floor H_err(1.0)
            const double lam_m = std::max(1e-9, best_th * bo.ra * (bo.pb / bo.pa));
            ll_vs_err += bo.rb * std::log(lam_m) - (lam_m - 1.0);
            rbs.push_back(bo.rb);
        }
        std::nth_element(rbs.begin(), rbs.begin() + rbs.size() / 2u, rbs.end());
        const double med_rb = rbs[rbs.size() / 2u];
        const double n_c = static_cast<double>(clean_bubs.size());
        const double bic_bar = 0.5 * (std::log(20.0) + std::log(n_c));
        // Whole-genome PE-span linkage test (0 magic constants): expected adjacent single-copy bubbles
        // within one sequencing span_ref (measured insert span or 2*k) must exceed log(20), excluding
        // single isolates with a handful of isolated sub-clone SNPs!
        const double eff_span = span_ref > 0.0 ? span_ref : static_cast<double>(2 * G.k);
        const double expected_linked = n_c * (-std::expm1(-n_c * eff_span / l_1x));
        // Exact truncated-Poisson majority-survival check (0 tuning constants):
        bool majority_survived = true;
        if (err_rate > 0.0) {
            const double rpw = (words_per_read + static_cast<double>(G.k - 1)) / std::max(1.0, words_per_read);
            double sum_ca = 0.0, sum_cb = 0.0;
            for (const auto& bo : clean_bubs) { sum_ca += bo.ca; sum_cb += bo.cb; }
            const double mean_maj_reads = rpw * (sum_ca / n_c);
            const double mean_min_reads = rpw * (sum_cb / n_c);
            const double mu_50 = truncated_poisson_majority_mean(mean_maj_reads, err_rate, l_1x);
            majority_survived = (mean_min_reads > mu_50);
        }
        if (best_ll > bic_bar && ll_vs_err > bic_bar && 2u * n_favor > clean_bubs.size() &&
            med_rb > 1.0 && best_th < 1.0 && expected_linked > std::log(20.0) && majority_survived) {
            arms.global_strain = true;
            arms.theta = best_th;
            // Exact 95% exponential quantile of inter-SNP spacing under observed single-copy bubble density
            arms.max_unspanned_spacer = static_cast<size_t>(std::ceil((l_1x / n_c) * std::log(20.0)));
        }
    }

    std::vector<uint8_t> told(D, 0);
    for (uint32_t s = 0; s < D; ++s) {
        if (!arms.has(s)) continue;
        const bool is_plain = plain_beyond(s ^ 1U) && plain_beyond(arms.at[s].sink);
        const uint32_t a = arms.at[s].more, b = arms.at[s].less;
        const double ra = reads(a), rb = reads(b), pa = places(a), pb = places(b);
        if (is_plain) {
            const double depth = (ra + rb) / (pa + pb);
            const double unlike = ra * std::log(ra / (pa * depth)) + rb * std::log(rb / (pb * depth));
            if (unlike > std::log(20.0 * 0.5 * static_cast<double>(arms.n))) told[s] = 1u;
        }
        if (arms.global_strain) {
            const double q1 = (arms.theta * pb) / (pa + arms.theta * pb), p1 = 1.0 - q1;
            const double sep_llr = (ra * std::log(p1) + rb * std::log(q1)) - (ra * std::log(q1) + rb * std::log(p1));
            // Exact Bayes MAP (> 1:1 on plain bubbles, > 2:1 on repeat-adjacent bubbles under BIC-certified global strain)
            if (sep_llr > (is_plain ? 0.0 : std::log(2.0))) told[s] = 1u;
        }
    }
    // Enforce exact strand-twin symmetry
    for (uint32_t s = 0; s < D; ++s) {
        if (!arms.has(s)) continue;
        const uint32_t rev_s = arms.at[s].sink ^ 1U;
        if (arms.has(rev_s) && (told[s] || told[rev_s])) told[s] = told[rev_s] = 1u;
    }
    for (uint32_t s = 0; s < D; ++s) if (!told[s]) arms.at[s] = {};
    return arms;
}
// The lesser of the two arms after `s`, or a run of them that ends before `sink`, with up to so many bases of what is
// before and after it. No other way leads there, so that is what every molecule with this arm has.
inline std::string with_flanks(const BidirectedGraph& G, uint32_t s, const std::string& run, uint32_t sink, size_t more) {
    const size_t ov = static_cast<size_t>(G.k - 1);
    const std::string left = G.seq_dir(s), right = G.seq_dir(sink);
    const size_t l = std::min(more, left.size() - ov);
    return canonical_str(left.substr(left.size() - ov - l, l) + run + right.substr(ov, more));
}
inline double mean_words_per_read(const ReadPool& pool, int k) {
    double words = 0.0, reads = 0.0;
    for (size_t ri = 0; ri < pool.n_reads(); ++ri) if (pool.read_len(ri) >= static_cast<uint32_t>(k)) { words += static_cast<double>(pool.read_len(ri)) - k + 1; reads += 1.0; }
    return std::max(1.0, words / std::max(1.0, reads));
}
// For the graph of the next, longer k: the lesser arms with all words that contain one of theirs of this k. A strain that is
// read rarely does not show all of these in one read each, and would be broken there.
inline std::vector<Unitig> strain_arms_for(const BidirectedGraph& G, int next_k, double words_per_read, double err_rate = 0.0) {
    const StrainArms arms = find_strain_arms(G, words_per_read, nullptr, 0.0, err_rate);
    std::vector<Unitig> out;
    const size_t ov = static_cast<size_t>(G.k - 1), more = static_cast<size_t>(next_k - G.k);
    auto chain_next = [&](uint32_t d) noexcept -> bool {
        return arms.global_strain && arms.has(d) && arms.has(d ^ 1U) &&
               G.in_adj[d].size() == 2u && G.out_adj[d].size() == 2u &&
               G.len_dir(d) < ov + more;
    };
    std::vector<uint8_t> done_u(G.n_unitigs(), 0u);
    for (const bool closed : {false, true}) {
        for (uint32_t first = 0; first < arms.at.size(); ++first) {
            if (!arms.has(first) || done_u[arms.at[first].less >> 1]) continue;
            if (!closed && chain_next(first)) continue;
            std::string run;
            double cov_sum = 0.0;
            size_t n_seg = 0;
            uint32_t s = first;
            for (;;) {
                if (s != first) run.append(G.seq_dir(s), ov);
                const uint32_t l_dir = arms.at[s].less;
                const std::string arm = G.seq_dir(l_dir);
                run.append(arm, run.empty() ? 0u : ov);
                done_u[l_dir >> 1] = 1u;
                cov_sum += G.cov_dir(l_dir);
                ++n_seg;
                const uint32_t sink = arms.at[s].sink;
                if (chain_next(sink) && !done_u[arms.at[sink].less >> 1]) { s = sink; continue; }
                Unitig u;
                u.seq = with_flanks(G, first, run, sink, more);
                u.cov = static_cast<float>(cov_sum / (double)n_seg);
                out.push_back(std::move(u));
                break;
            }
        }
    }
    if (arms.global_strain) {
        for (size_t s = 0; s < 2 * G.n_unitigs(); ++s) {
            if (G.out_adj[s].size() != 2u) continue;
            uint32_t a = G.out_adj[s][0], b = G.out_adj[s][1];
            auto is_tip = [&](uint32_t x, uint32_t y) {
                return (x >> 1) != (s >> 1) && (x >> 1) != (y >> 1) && G.in_adj[x].size() == 1u && G.out_adj[x].empty() && !G.out_adj[y].empty();
            };
            if (!is_tip(b, a)) { if (is_tip(a, b)) std::swap(a, b); else continue; }
            const double ca = G.cov_dir(a), cb = G.cov_dir(b);
            if (arms.is_minor_rate(ca, cb)) {
                const std::string left = G.seq_dir(static_cast<uint32_t>(s));
                const size_t take_l = std::min(more, left.size() - ov);
                Unitig u;
                u.seq = canonical_str(left.substr(left.size() - ov - take_l, take_l) + G.seq_dir(b));
                u.cov = static_cast<float>(cb);
                out.push_back(std::move(u));
            }
        }
    }
    return out;
}
template <class Seen, class Contradicts>
inline std::vector<std::string> part_strains(
    BidirectedGraph& G,
    size_t min_len,
    double words_per_read,
    const std::vector<double>* exact_cov,
    const Seen& seen_together,
    const Contradicts& contradicts,
    double span_ref = 0.0,
    double err_rate = 0.0
) {
    const StrainArms arms = find_strain_arms(G, words_per_read, exact_cov, span_ref, err_rate);
    std::vector<std::string> apart;
    std::vector<uint8_t> alive(G.n_unitigs(), 1);
    auto goes_on = [&](uint32_t d) {
        if (!arms.has(d) || !arms.has(d ^ 1U)) return false;
        const uint32_t less_prev = arms.at[d ^ 1U].less ^ 1U;
        const uint32_t more_prev = arms.at[d ^ 1U].more ^ 1U;
        const uint32_t less_next = arms.at[d].less;
        const uint32_t more_next = arms.at[d].more;
        if (seen_together(less_prev, d, less_next, more_prev, more_next)) return true;
        if (arms.global_strain && G.in_adj[d].size() == 2u && G.out_adj[d].size() == 2u &&
            G.len_dir(d) <= static_cast<size_t>(G.k - 1) + arms.max_unspanned_spacer &&
            !contradicts(less_prev, d, less_next, more_prev, more_next)) {
            return true;
        }
        return false;
    };
    auto follow = [&](uint32_t first) {
        std::string run;
        for (uint32_t s = first; ; s = arms.at[s].sink) {
            if (s != first) run.append(G.seq_dir(s), static_cast<size_t>(G.k - 1));
            const std::string arm = G.seq_dir(arms.at[s].less);
            run.append(arm, run.empty() ? 0 : static_cast<size_t>(G.k - 1));
            alive[arms.at[s].less >> 1] = 0;
            const uint32_t sink = arms.at[s].sink;
            if (!goes_on(sink) || !alive[arms.at[sink].less >> 1]) {
                apart.push_back(with_flanks(G, first, run, sink, run.size() < min_len ? (min_len - run.size() + 1) / 2 : 0));
                return;
            }
        }
    };
    for (bool closed : {false, true}) {
        for (uint32_t s = 0; s < arms.at.size(); ++s) if (arms.has(s) && alive[arms.at[s].less >> 1] && (closed || !goes_on(s))) follow(s);
    }
    if (!apart.empty()) G.compact(alive);

    if (arms.global_strain && G.n_unitigs() > 0) {
        const size_t ov = static_cast<size_t>(G.k - 1);
        for (int pass = 0; pass < 4; ++pass) {
            std::vector<uint8_t> keep_u(G.n_unitigs(), 1u);
            size_t detached = 0;
            for (size_t s = 0; s < 2 * G.n_unitigs(); ++s) {
                if (!keep_u[s >> 1] || G.out_adj[s].size() != 2u) continue;
                uint32_t a = G.out_adj[s][0], b = G.out_adj[s][1];
                auto is_dead_tip = [&](uint32_t x, uint32_t y) {
                    return keep_u[x >> 1] && keep_u[y >> 1] &&
                           (x >> 1) != (s >> 1) && (x >> 1) != (y >> 1) &&
                           G.in_adj[x].size() == 1u && G.out_adj[x].empty() && !G.out_adj[y].empty();
                };
                if (!is_dead_tip(b, a)) {
                    if (is_dead_tip(a, b)) std::swap(a, b);
                    else continue;
                }
                if (arms.is_single_copy(G.cov_dir(static_cast<uint32_t>(s))) && arms.is_minor_rate(G.cov_dir(a), G.cov_dir(b))) {
                    const std::string left = G.seq_dir(static_cast<uint32_t>(s));
                    const std::string tip = G.seq_dir(b);
                    const size_t need = tip.size() < min_len ? (min_len - tip.size()) : 0u;
                    const size_t take_l = std::min(need, left.size() - ov);
                    std::string ext = left.substr(left.size() - ov - take_l, take_l) + tip;
                    if (ext.size() >= min_len) apart.push_back(canonical_str(ext));
                    keep_u[b >> 1] = 0u;
                    ++detached;
                }
            }
            if (detached == 0) break;
            G.compact(keep_u);
        }
        // Re-thread newly exposed 1-unitig bubbles cleanly
        {
            const StrainArms arms2 = find_strain_arms(G, words_per_read, nullptr, span_ref, err_rate);
            if (arms2.n > 0u) {
                std::vector<uint8_t> alive2(G.n_unitigs(), 1u);
                auto goes2 = [&](uint32_t d) noexcept -> bool {
                    return arms2.has(d) && arms2.has(d ^ 1U) && G.in_adj[d].size() == 2u && G.out_adj[d].size() == 2u && G.len_dir(d) <= ov + arms2.max_unspanned_spacer;
                };
                bool any2 = false;
                for (const bool closed : {false, true}) {
                    for (uint32_t first = 0; first < arms2.at.size(); ++first) {
                        if (!arms2.has(first) || !alive2[arms2.at[first].less >> 1] || (!closed && goes2(first))) continue;
                        std::string run;
                        for (uint32_t s = first; ; ) {
                            if (s != first) run.append(G.seq_dir(s), ov);
                            const std::string arm = G.seq_dir(arms2.at[s].less);
                            run.append(arm, run.empty() ? 0u : ov);
                            alive2[arms2.at[s].less >> 1] = 0u;
                            any2 = true;
                            const uint32_t sink = arms2.at[s].sink;
                            if (goes2(sink) && alive2[arms2.at[sink].less >> 1]) { s = sink; continue; }
                            apart.push_back(with_flanks(G, first, run, sink, run.size() < min_len ? (min_len - run.size() + 1u) / 2u : 0u));
                            break;
                        }
                    }
                }
                if (any2) G.compact(alive2);
            }
        }
        // Part remaining closed 2-arm minor superbubbles confirmed by exact Poisson Bayes boundary
        for (int pass = 0; pass < 8 && G.n_unitigs() >= 4u; ++pass) {
            std::vector<uint8_t> keep_u(G.n_unitigs(), 1u);
            size_t parted = 0;
            for (size_t s = 0; s < 2 * G.n_unitigs(); ++s) {
                if (!keep_u[s >> 1] || G.out_adj[s].size() != 2u) continue;
                auto trace_linear = [&](uint32_t start_d, std::vector<uint32_t>& path, std::string& seq_out, double& wcov) -> uint32_t {
                    path.clear(); seq_out.clear();
                    double cov_bp = 0.0, tot_bp = 0.0;
                    uint32_t cur = start_d;
                    for (int hop = 0; hop < 4; ++hop) {
                        if (!keep_u[cur >> 1] || G.in_adj[cur].size() != 1u || G.out_adj[cur].size() != 1u) return StrainArms::kNone;
                        for (uint32_t prev : path) if ((prev >> 1) == (cur >> 1)) return StrainArms::kNone;
                        path.push_back(cur);
                        const std::string us = G.seq_dir(cur);
                        seq_out.append(us, seq_out.empty() ? 0u : ov);
                        const double bp = std::max(1.0, (double)us.size() - (double)ov);
                        cov_bp += (double)G.cov_dir(cur) * bp;
                        tot_bp += bp;
                        const uint32_t nxt = G.out_adj[cur][0];
                        if (G.in_adj[nxt].size() == 2u) { wcov = cov_bp / tot_bp; return nxt; }
                        cur = nxt;
                    }
                    return StrainArms::kNone;
                };
                std::vector<uint32_t> pa, pb;
                std::string sa, sb;
                double ca = 0.0, cb = 0.0;
                const uint32_t sink_a = trace_linear(G.out_adj[s][0], pa, sa, ca);
                const uint32_t sink_b = trace_linear(G.out_adj[s][1], pb, sb, cb);
                if (sink_a == StrainArms::kNone || sink_a != sink_b || (sink_a >> 1) == (s >> 1) || !keep_u[sink_a >> 1]) continue;
                bool disj = true;
                for (uint32_t x : pa) for (uint32_t y : pb) if ((x >> 1) == (y >> 1)) disj = false;
                if (!disj || !similar_bubble_seqs(sa, sb, 0.12)) continue;
                if (cb > ca || (cb == ca && sb < sa)) { std::swap(pa, pb); std::swap(sa, sb); std::swap(ca, cb); }
                if (arms.is_minor_rate(ca, cb)) {
                    const size_t more = sb.size() < min_len ? (min_len - sb.size() + 1u) / 2u : 0u;
                    apart.push_back(with_flanks(G, static_cast<uint32_t>(s), sb, sink_a, more));
                    for (uint32_t y : pb) keep_u[y >> 1] = 0u;
                    ++parted;
                }
            }
            if (parted == 0) break;
            G.compact(keep_u);
        }
    }
    return apart;
}

inline ContigResult resolve_repeats_expander(
    const ReadPool& pool,
    BidirectedGraph G,
    int n_threads,
    bool allow_linkage_collapse = true,
    ReadPool* super_pool = nullptr,
    double err_rate = 0.0)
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
    bool used_sup_cov = false;
    if (super_pool != nullptr && super_pool->n_reads() > 0) {
        std::vector<ReadHit> sup_hits;
        std::vector<std::array<uint32_t, 3>> sup_triples;
        std::vector<uint64_t> sup_km_hits;
        map_reads_to_graph(*super_pool, G, n_threads, sup_hits, sup_triples, sup_km_hits);
        sr_triples.insert(sr_triples.end(), sup_triples.begin(), sup_triples.end());
        // Use super-read k-mer coverage when k > unmerged read length (where unmerged reads have 0 k-mers!)
        uint64_t tot_orig_km = 0, tot_sup_km = 0;
        for (uint64_t x : unitig_kmer_hits) tot_orig_km += x;
        for (uint64_t x : sup_km_hits) tot_sup_km += x;
        if (tot_sup_km > tot_orig_km) { unitig_kmer_hits.swap(sup_km_hits); used_sup_cov = true; }
        // If this is the post-bubble-collapse final pass, release super_pool immediately before mate_links allocate!
        if (!allow_linkage_collapse) {
            std::vector<uint8_t>().swap(super_pool->bases);
            std::vector<uint64_t>().swap(super_pool->offsets);
            carina::trim_heap();
        }
    }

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
        auto collect_same_utg = [&](int32_t min_utg_len, std::vector<int32_t>& fr_out, std::vector<int32_t>& rf_out) {
            fr_out.clear(); rf_out.clear();
            for (size_t pi = 0; pi < pool.n_pairs; ++pi) {
                const ReadHit& h1 = hits[2 * pi];
                const ReadHit& h2 = hits[2 * pi + 1];
                if (!h1.valid() || !h2.valid()) continue;
                if ((h1.dir_u ^ 1U) == h2.dir_u) {
                    int32_t L = static_cast<int32_t>(G.len_dir(h1.dir_u));
                    if (L < min_utg_len) continue;
                    int32_t r1 = static_cast<int32_t>(pool.read_len(2 * pi));
                    int32_t r2 = static_cast<int32_t>(pool.read_len(2 * pi + 1));
                    int32_t fr = (L - h2.start) - h1.start;
                    int32_t rf = (h1.start + r1) - (L - h2.start - r2);
                    if (fr >= 40 && fr <= 15000) fr_out.push_back(fr);
                    else if (rf >= 40 && rf <= 15000) rf_out.push_back(rf);
                }
            }
        };
        std::vector<int32_t> fr_lens, rf_lens;
        collect_same_utg(4000, fr_lens, rf_lens);
        if (std::max(fr_lens.size(), rf_lens.size()) < 200) collect_same_utg(1500, fr_lens, rf_lens);
        if (std::max(fr_lens.size(), rf_lens.size()) < 50) collect_same_utg(0, fr_lens, rf_lens);

        bool use_rf = (rf_lens.size() > fr_lens.size() * 2);
        auto& lens = use_rf ? rf_lens : fr_lens;
        if (lens.size() >= 50) {
            std::sort(lens.begin(), lens.end());
            int32_t med = lens[lens.size() / 2];
            int32_t cap_hi = std::max(med * 3, med + 750);
            std::vector<int32_t> clean;
            clean.reserve(lens.size());
            for (int32_t v : lens) if (v <= cap_hi) clean.push_back(v);
            if (clean.size() >= 30) {
                const double med_c = static_cast<double>(clean[clean.size() / 2]);
                std::vector<double> abs_dev(clean.size());
                for (size_t i = 0; i < clean.size(); ++i) abs_dev[i] = std::abs(static_cast<double>(clean[i]) - med_c);
                std::nth_element(abs_dev.begin(), abs_dev.begin() + abs_dev.size() / 2, abs_dev.end());
                const double mad_sd = 1.482623 * abs_dev[abs_dev.size() / 2];
                const double q01 = static_cast<double>(clean[static_cast<size_t>(0.01 * static_cast<double>(clean.size() - 1))]);
                const double q99 = static_cast<double>(clean[static_cast<size_t>(0.99 * static_cast<double>(clean.size() - 1))]);
                ins.valid = true;
                ins.is_rf = use_rf;
                ins.mu = med_c;
                ins.sigma = std::clamp(mad_sd, 15.0, std::max(80.0, 0.50 * med_c));
                ins.ins_lo = std::max(20.0, std::min(q01 - 20.0, med_c - 3.8 * ins.sigma));
                ins.ins_hi = std::max(q99 + 50.0, med_c + 3.8 * ins.sigma);
                ins.d_max = ins.ins_hi;
                ins.n_concordant = clean.size();
            }
        }

        if (ins.valid) {
            const int32_t max_slack = static_cast<int32_t>(std::ceil(ins.d_max)) + 2 * ov + 160;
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
        const double eff_wpr = (used_sup_cov && super_pool != nullptr && super_pool->n_reads() > 0)
            ? mean_words_per_read(*super_pool, k)
            : mean_words_per_read(pool, k);
        auto sr_or_pe_links = [&](uint32_t before, uint32_t between, uint32_t after, uint32_t more_bef, uint32_t more_aft) {
            const uint32_t c_ll = query_sr_triple(before, between, after);
            const uint32_t c_lm = query_sr_triple(before, between, more_aft);
            const uint32_t c_ml = query_sr_triple(more_bef, between, after);
            if (c_ll >= 2u || (c_ll >= 1u && c_lm == 0u && c_ml == 0u)) return true;
            if (ins.valid) {
                const int32_t dist = static_cast<int32_t>(G.len_dir(between)) - 2 * ov;
                const int pe_ll = count_concordant(before, after, dist);
                const int pe_lm = count_concordant(before, more_aft, dist);
                const int pe_ml = count_concordant(more_bef, after, dist);
                if (pe_ll >= 2 && pe_lm == 0 && pe_ml == 0) return true;
            }
            return false;
        };
        auto sr_or_pe_contra = [&](uint32_t before, uint32_t between, uint32_t after, uint32_t more_bef, uint32_t more_aft) {
            if (query_sr_triple(before, between, more_aft) > query_sr_triple(before, between, after)) return true;
            if (query_sr_triple(more_bef, between, after) > query_sr_triple(before, between, after)) return true;
            if (ins.valid) {
                const int32_t dist = static_cast<int32_t>(G.len_dir(between)) - 2 * ov;
                const int pe_ll = count_concordant(before, after, dist);
                if (count_concordant(before, more_aft, dist) > pe_ll + 1) return true;
                if (count_concordant(more_bef, after, dist) > pe_ll + 1) return true;
            }
            return false;
        };
        std::vector<std::string> strain = part_strains(G, static_cast<size_t>(std::max(200, k + 1)), eff_wpr, &kmer_cov,
                                                       sr_or_pe_links, sr_or_pe_contra, static_cast<double>(span_lim), err_rate);
        if (collapse_unphasable_bubbles(G, span_lim) > 0 || !strain.empty()) {
            res = resolve_repeats_expander(pool, std::move(G), n_threads, false, super_pool, err_rate);
            if (!strain.empty() && !res.contigs.empty() && k >= 31) {
                // Exact 100% canonical 31-mer subset dedup (zero heuristic thresholds!)
                constexpr size_t kd = 31u;
                constexpr uint64_t km = (1ULL << 62) - 1ULL;
                std::unordered_set<uint64_t> covered;
                size_t tot_k = 0;
                for (const auto& c : res.contigs) tot_k += c.size();
                covered.reserve(tot_k);
                auto hash31_all = [&](const std::string& s, bool insert_mode) -> bool {
                    if (s.size() < kd) return true;
                    uint64_t f = 0, r = 0;
                    for (size_t i = 0; i < s.size(); ++i) {
                        const uint64_t b = static_cast<uint64_t>(char_to_base(s[i])) & 3ULL;
                        f = ((f << 2) | b) & km;
                        r = (r >> 2) | ((3ULL - b) << 60);
                        if (i + 1u >= kd) {
                            const uint64_t h = carina::splitmix64(std::min(f, r));
                            if (insert_mode) covered.insert(h);
                            else if (covered.find(h) == covered.end()) return false;
                        }
                    }
                    return true;
                };
                for (const auto& c : res.contigs) hash31_all(c, true);
                sort_contigs(strain);
                for (const auto& c : strain) {
                    if (!hash31_all(c, false)) {
                        res.contigs.push_back(c);
                        hash31_all(c, true);
                    }
                }
            } else {
                res.contigs.insert(res.contigs.end(), strain.begin(), strain.end());
            }
            sort_contigs(res.contigs);
            carina::trim_heap();
            return res;
        }
        if (super_pool != nullptr) {
            std::vector<uint8_t>().swap(super_pool->bases);
            std::vector<uint64_t>().swap(super_pool->offsets);
            carina::trim_heap();
        }
    }

    // 3. Classify unique anchors vs repeats using graph topology and LOCAL neighbor-relative depth
    //    (immune to oriC-to-ter bacterial replication gradients and 67%-GC PCR bias!).
    std::vector<uint8_t> is_unique(U, 0);
    std::vector<double> local_1x_vec(U, res.lambda_k1x);
    const size_t dmax_len = static_cast<size_t>(std::ceil(ins.d_max)) + 20;
    for (size_t u = 0; u < U; ++u) {
        uint32_t d = static_cast<uint32_t>(2 * u);
        bool two_in = (G.in_adj[d].size() >= 2);
        bool two_out = (G.out_adj[d].size() >= 2);
        bool has_branch = (G.in_adj[d].size() + G.out_adj[d].size() >= 3);

        // Estimate local 1x baseline from adjacent longer (> dmax_len, non-hub) neighbors within 2 hops
        std::vector<double> nb_covs;
        auto gather_nb = [&](uint32_t dir) {
            for (uint32_t x1 : G.out_adj[dir]) {
                size_t u1 = x1 >> 1;
                if (u1 != u && G.unitigs[u1].seq.size() > dmax_len &&
                    !(G.in_adj[2 * u1].size() >= 2 && G.out_adj[2 * u1].size() >= 2) && kmer_cov[u1] > 0.25) {
                    nb_covs.push_back(kmer_cov[u1]);
                }
                for (uint32_t x2 : G.out_adj[x1]) {
                    size_t u2 = x2 >> 1;
                    if (u2 != u && G.unitigs[u2].seq.size() > dmax_len &&
                        !(G.in_adj[2 * u2].size() >= 2 && G.out_adj[2 * u2].size() >= 2) && kmer_cov[u2] > 0.25) {
                        nb_covs.push_back(kmer_cov[u2]);
                    }
                }
            }
        };
        gather_nb(d);
        gather_nb(d ^ 1U);
        double local_1x = res.lambda_k1x;
        if (!nb_covs.empty()) {
            std::sort(nb_covs.begin(), nb_covs.end());
            local_1x = std::max(0.5 * res.lambda_k1x, nb_covs[nb_covs.size() / 2]);
        }
        local_1x_vec[u] = local_1x;

        bool is_long_repeat = (two_in && two_out && kmer_cov[u] > 1.70 * local_1x);
        bool is_short_repeat = (G.unitigs[u].seq.size() <= dmax_len) &&
                               ((two_in && two_out) ||
                                (has_branch && kmer_cov[u] > 1.60 * local_1x) ||
                                (kmer_cov[u] > 2.15 * local_1x));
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
                            while (!stk.empty() && states_explored < 400) {
                                State st = stk.back();
                                stk.pop_back();
                                states_explored++;

                                if (is_unique[st.du >> 1]) {
                                    branch_targets[bi].push_back({st.du, st.dist_before});
                                }
                                int32_t next_dist = st.dist_before + static_cast<int32_t>(G.len_dir(st.du)) - ov;
                                if (next_dist > max_repeat_span || st.depth >= 20) continue;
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

            // Kirchhoff Eulerian Exclusion: when direct PE/SR extension stabilizes, any repeat unitig `r_du`
            // (`in_deg == out_deg >= 2`, copy number consistent with degree) where ALL BUT ONE incoming edge `a -> r_du`
            // and ALL BUT ONE outgoing edge `r_du -> b` are already consumed inside active paths forces `a -> r_du -> b`!
            if (round_joins == 0) {
                std::vector<uint32_t> end_to_dpath(D, 0xFFFFFFFFU);
                for (size_t p = 0; p < P; ++p) {
                    if (paths[p].is_circular) continue;
                    end_to_dpath[paths[p].nodes.back()] = static_cast<uint32_t>(2 * p);
                    end_to_dpath[paths[p].nodes.front() ^ 1U] = static_cast<uint32_t>(2 * p + 1);
                }
                std::vector<uint64_t> used_edges;
                for (const auto& ap : paths) {
                    for (size_t i = 0; i + 1 < ap.nodes.size(); ++i) {
                        uint32_t x = ap.nodes[i], y = ap.nodes[i + 1];
                        used_edges.push_back((static_cast<uint64_t>(x) << 32) | y);
                        used_edges.push_back((static_cast<uint64_t>(y ^ 1U) << 32) | (x ^ 1U));
                    }
                }
                std::sort(used_edges.begin(), used_edges.end());
                used_edges.erase(std::unique(used_edges.begin(), used_edges.end()), used_edges.end());
                auto is_edge_used = [&](uint32_t x, uint32_t y) noexcept -> bool {
                    uint64_t key = (static_cast<uint64_t>(x) << 32) | y;
                    return std::binary_search(used_edges.begin(), used_edges.end(), key);
                };

                std::vector<Proposal> excl_props(DP);
                for (uint32_t r_du = 0; r_du < static_cast<uint32_t>(D); ++r_du) {
                    const size_t ru = r_du >> 1;
                    if (is_anchor[ru]) continue;
                    const size_t deg_in = G.in_adj[r_du].size(), deg_out = G.out_adj[r_du].size();
                    if (deg_in < 2 || deg_in != deg_out || deg_in > 6) continue;
                    if (kmer_cov[ru] > (static_cast<double>(deg_in) + 0.65) * std::max(1.0, local_1x_vec[ru])) continue;
                    bool self_adj = false;
                    std::vector<uint32_t> rem_in, rem_out;
                    for (uint32_t a : G.in_adj[r_du]) {
                        if ((a >> 1) == ru) { self_adj = true; break; }
                        if (!is_edge_used(a, r_du)) rem_in.push_back(a);
                    }
                    if (self_adj || rem_in.size() != 1) continue;
                    for (uint32_t b : G.out_adj[r_du]) {
                        if ((b >> 1) == ru) { self_adj = true; break; }
                        if (!is_edge_used(r_du, b)) rem_out.push_back(b);
                    }
                    if (self_adj || rem_out.size() != 1) continue;
                    const uint32_t dp_from = end_to_dpath[rem_in[0]];
                    const uint32_t dp_to = start_to_dpath[rem_out[0]];
                    if (dp_from == 0xFFFFFFFFU || dp_to == 0xFFFFFFFFU || (dp_from >> 1) == (dp_to >> 1)) continue;
                    if (excl_props[dp_from].target_dp == 0xFFFFFFFFU) {
                        excl_props[dp_from] = {dp_to, {r_du}, 1};
                    } else if (excl_props[dp_from].target_dp != dp_to) {
                        excl_props[dp_from].target_dp = 0xFFFFFFFEU; // ambiguous conflict -> abstain
                    }
                }
                for (size_t dp = 0; dp < DP; ++dp) {
                    uint32_t tdp = excl_props[dp].target_dp;
                    if (tdp >= 0xFFFFFFFEU) continue;
                    uint32_t r_tdp = tdp ^ 1U, r_dp = static_cast<uint32_t>(dp) ^ 1U;
                    if (excl_props[r_tdp].target_dp != r_dp) continue;
                    if (path_rev(excl_props[dp].mid_nodes) != excl_props[r_tdp].mid_nodes) continue;
                    if (next_dp[dp] != 0xFFFFFFFFU || prev_dp[tdp] != 0xFFFFFFFFU) continue;
                    next_dp[dp] = tdp;
                    prev_dp[tdp] = static_cast<uint32_t>(dp);
                    link_mid[dp] = excl_props[dp].mid_nodes;
                    if (dp < r_tdp) round_joins++;
                }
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
            const int min_gap = std::max(-2 * k - 80, static_cast<int>(std::floor(est_gap - 3.5 * sig)));

            // Multi-scale DAG-verified local read-cloud gap closure: step from exact tip up to k + 36 bp behind
            // any unpopped k-mer dead-end tip, bubble tail, or 1-SNP unmerged overlap!
            const std::array<int, 3> trims = {0, 18, std::max(36, k / 2)};
            for (int trim : trims) {
                for (int k_loc : {31, 21, 17}) {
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

                        constexpr uint32_t VCAP = 32768;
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

                        for (size_t qi = 0; qi < nodes.size() && nodes.size() < 16000; ++qi) {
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
                                if (nodes.size() < 16000 && mark_vis(nf)) {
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
            std::vector<std::vector<std::pair<uint32_t, int32_t>>> pe_end_links(DM);
            {
                constexpr int K_END = 21;
                const KmerGeom ge = KmerGeom::make(K_END, 1);
                const size_t END_WIN = std::max<size_t>(360, static_cast<size_t>(k) + 180);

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
                    const size_t half_ov = static_cast<size_t>(std::max(0, (k - K_END) / 2));
                    const size_t tl = (!pieces[m].left_dead && L > 2 * half_ov + 120) ? half_ov : 0;
                    const size_t tr = (!pieces[m].right_dead && L > tl + half_ov + 120) ? half_ov : 0;
                    const size_t w0 = std::min(L - tr, tl + END_WIN);
                    scan_win(tl, w0, 0);
                    const size_t r_beg = (L - tr > END_WIN) ? std::max(tl, (L - tr) - END_WIN) : tl;
                    scan_win(r_beg, L - tr, 1);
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
                    struct EndReadHit { uint32_t dp = 0xFFFFFFFFU; int32_t slack = 0; uint8_t is_r = 0; };
                    std::vector<std::vector<SRBridge>> t_sr(static_cast<size_t>(T));
                    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> t_end_r(static_cast<size_t>(T));
                    std::vector<EndReadHit> end_hit(pool.n_reads());

                    #pragma omp parallel num_threads(T)
                    {
                        int tid = omp_get_thread_num();
                        auto& loc = t_sr[static_cast<size_t>(tid)];
                        auto& loc_er = t_end_r[static_cast<size_t>(tid)];
                        #pragma omp for schedule(dynamic, 4096)
                        for (size_t ri = 0; ri < pool.n_reads(); ++ri) {
                            uint32_t rlen = pool.read_len(ri);
                            if (rlen < static_cast<uint32_t>(K_END + 10)) continue;
                            const uint8_t* ptr = pool.read_ptr(ri);
                            uint64_t fwd = 0, rc = 0;
                            int valid = 0;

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
                                        uint32_t m_dp = is_fc ? es.dp : (es.dp ^ 1U);
                                        uint8_t m_isr = is_fc ? es.is_right : (es.is_right ^ 1U);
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
                            const bool ok_l = (best_dl != 0xFFFFFFFFU && cnt_l >= 3);
                            const bool ok_r = (best_dr != 0xFFFFFFFFU && cnt_r >= 3);
                            if (ok_l && (!ok_r || cnt_l > cnt_r)) {
                                loc_er.emplace_back(best_dl, static_cast<uint32_t>(ri));
                                if (pool.is_paired) loc_er.emplace_back(best_dl, static_cast<uint32_t>(ri ^ 1ULL));
                                end_hit[ri] = {best_dl, tail_l + rpos_l, 1U};
                            } else if (ok_r && (!ok_l || cnt_r > cnt_l)) {
                                loc_er.emplace_back(best_dr ^ 1U, static_cast<uint32_t>(ri));
                                if (pool.is_paired) loc_er.emplace_back(best_dr ^ 1U, static_cast<uint32_t>(ri ^ 1ULL));
                                end_hit[ri] = {best_dr, head_r + (static_cast<int32_t>(rlen) - rpos_r), 0U};
                            }
                            if (best_dl != 0xFFFFFFFFU && best_dr != 0xFFFFFFFFU &&
                                (best_dl >> 1) != (best_dr >> 1) && cnt_l >= 3 && cnt_r >= 3 && rpos_r > rpos_l) {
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
                    for (const auto& v : t_end_r) {
                        for (const auto& er : v) sr_end_reads[er.first].push_back(er.second);
                    }
                    if (pool.is_paired && ins.valid) {
                        const int32_t max_g_filt = static_cast<int32_t>(max_bridge_gap_int);
                        const int32_t min_g_filt = -k - static_cast<int32_t>(3.0 * ins.sigma);
                        const uint8_t want_isr = ins.is_rf ? 0U : 1U;
                        auto try_pe_end = [&](const EndReadHit& a, const EndReadHit& b) {
                            if (a.dp == 0xFFFFFFFFU || b.dp == 0xFFFFFFFFU) return;
                            if (a.is_r == want_isr && b.is_r == want_isr && (a.dp >> 1) != (b.dp >> 1)) {
                                const uint32_t d1 = ins.is_rf ? (a.dp ^ 1U) : a.dp;
                                const uint32_t d2 = ins.is_rf ? b.dp : (b.dp ^ 1U);
                                const int32_t eg = static_cast<int32_t>(std::round(ins.mu)) - (a.slack + b.slack);
                                if (eg >= min_g_filt && eg <= max_g_filt) {
                                    pe_end_links[d1].emplace_back(d2, eg);
                                    pe_end_links[d2 ^ 1U].emplace_back(d1 ^ 1U, eg);
                                }
                            }
                        };
                        for (size_t pi = 0; pi < pool.n_pairs; ++pi) {
                            try_pe_end(end_hit[2 * pi], end_hit[2 * pi + 1]);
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
                for (const auto& pl : pe_end_links[dp]) {
                    cands.push_back({pl.first, pl.second, 0U});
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
    // Exact 100% canonical 31-mer subset dedup of unplaced repeat shards already bridged into `pieces`
    {
        bool need_unplaced = false;
        for (size_t u = 0; u < U; ++u) if (!unitig_used[u]) { need_unplaced = true; break; }
        if (need_unplaced && !res.contigs.empty() && k >= 31) {
            constexpr size_t kd = 31u;
            constexpr uint64_t km = (1ULL << 62) - 1ULL;
            std::unordered_set<uint64_t> pc_kmers;
            size_t tot_b = 0;
            for (const auto& s : res.contigs) tot_b += s.size();
            pc_kmers.reserve(tot_b);
            auto scan31 = [&](const std::string& s, bool ins_mode) -> bool {
                if (s.size() < kd) return true;
                uint64_t f = 0, r = 0;
                for (size_t i = 0; i < s.size(); ++i) {
                    const uint64_t b = static_cast<uint64_t>(char_to_base(s[i])) & 3ULL;
                    f = ((f << 2) | b) & km;
                    r = (r >> 2) | ((3ULL - b) << 60);
                    if (i + 1u >= kd) {
                        const uint64_t h = carina::splitmix64(std::min(f, r));
                        if (ins_mode) pc_kmers.insert(h);
                        else if (pc_kmers.find(h) == pc_kmers.end()) return false;
                    }
                }
                return true;
            };
            for (const auto& s : res.contigs) scan31(s, true);
            for (size_t u = 0; u < U; ++u) {
                if (!unitig_used[u] && !scan31(G.unitigs[u].seq, false)) {
                    std::string cu = canonical_str(G.unitigs[u].seq);
                    scan31(cu, true);
                    res.contigs.push_back(std::move(cu));
                }
            }
        } else {
            for (size_t u = 0; u < U; ++u) if (!unitig_used[u]) res.contigs.push_back(canonical_str(G.unitigs[u].seq));
        }
    }

    const size_t min_emit_len = static_cast<size_t>(std::max(200, k + 1));
    std::vector<std::string> filtered;
    filtered.reserve(res.contigs.size());
    for (auto& s : res.contigs) if (s.size() >= min_emit_len) filtered.push_back(std::move(s));
    if (!filtered.empty()) res.contigs = std::move(filtered);

    sort_contigs(res.contigs);
    if (allow_linkage_collapse && res.contigs.size() > 1u && k >= 31) {
        // Exact 100% lossless canonical 31-mer subset deduplication (longest-first):
        // drops ONLY redundant repeat/gap-closure shards whose 31-mers are 100% already in longer contigs!
        constexpr size_t kd = 31u;
        constexpr uint64_t km = (1ULL << 62) - 1ULL;
        size_t tot_b = 0;
        for (const auto& s : res.contigs) tot_b += s.size();
        std::unordered_set<uint64_t> cov31;
        cov31.reserve(tot_b);
        auto scan31 = [&](const std::string& s, bool ins_m) -> bool {
            if (s.size() < kd) return true;
            uint64_t f = 0, r = 0;
            for (size_t i = 0; i < s.size(); ++i) {
                const uint64_t b = static_cast<uint64_t>(char_to_base(s[i])) & 3ULL;
                f = ((f << 2) | b) & km;
                r = (r >> 2) | ((3ULL - b) << 60);
                if (i + 1u >= kd) {
                    const uint64_t h = carina::splitmix64(std::min(f, r));
                    if (ins_m) cov31.insert(h);
                    else if (cov31.find(h) == cov31.end()) return false;
                }
            }
            return true;
        };
        std::vector<std::string> dedup;
        dedup.reserve(res.contigs.size());
        for (auto& s : res.contigs) {
            if (!scan31(s, false)) {
                scan31(s, true);
                dedup.push_back(std::move(s));
            }
        }
        res.contigs = std::move(dedup);
    }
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
    const bool is_gz = path.size() >= 3 && path[path.size() - 3] == '.' &&
                       (path[path.size() - 2] == 'g' || path[path.size() - 2] == 'G') &&
                       (path[path.size() - 1] == 'z' || path[path.size() - 1] == 'Z');
    if (is_gz) {
        gzFile gz = ::gzopen(path.c_str(), "wb");
        if (!gz) { std::cerr << "[ERROR] Cannot write output FASTA: " << path << "\n"; return false; }
        ::gzbuffer(gz, 1u << 20);
        auto gz_put = [&](const char* p, size_t len) -> bool {
            while (len > 0) {
                const unsigned ch = (unsigned)std::min<size_t>(len, 1u << 28);
                const int w = ::gzwrite(gz, p, ch);
                if (w <= 0) return false;
                p += w; len -= (size_t)w;
            }
            return true;
        };
        bool ok = true;
        for (size_t i = 0; i < ctgs.size() && ok; ++i) {
            const std::string hdr = ">ctg" + std::to_string(i + 1) + " LN=" + std::to_string(ctgs[i].size()) + "\n";
            ok = gz_put(hdr.data(), hdr.size());
            const auto& s = ctgs[i];
            const char nl = '\n';
            for (size_t p = 0; p < s.size() && ok; p += 80) {
                ok = gz_put(s.data() + p, std::min<size_t>(80, s.size() - p)) && gz_put(&nl, 1);
            }
        }
        return ::gzclose(gz) == Z_OK && ok;
    }
    if (path == "-") {
        for (size_t i = 0; i < ctgs.size(); ++i) {
            std::cout << ">ctg" << (i + 1) << " LN=" << ctgs[i].size() << "\n";
            const auto& s = ctgs[i];
            for (size_t p = 0; p < s.size(); p += 80) {
                std::cout.write(s.data() + p, static_cast<std::streamsize>(std::min<size_t>(80, s.size() - p)));
                std::cout.put('\n');
            }
        }
        std::cout.flush();
        return std::cout.good();
    }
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

// How many reads lie over a base of each contig on average: so often the reads have its 31-mers, and every read lacks as many of them as
// it is short of one for each of its bases. A word that several contigs share counts for each in equal parts. Of more words than a table
// holds a sample is taken. `usual`: for contigs without a word.
inline std::vector<double> contig_depths(const ReadPool& pool, const std::vector<std::string>& contigs, double usual, [[maybe_unused]] int n_threads) {
    constexpr int k = 31;
    constexpr uint64_t all = (1ULL << (2 * k)) - 1ULL, kTable = 1ULL << 26;
    uint64_t total = 0, sample = 0, bases = 0, words = 0;
    for (const auto& s : contigs) total += s.size();
    while (total / (sample + 1) > kTable) sample = 2 * sample + 1;
    auto each_word = [&](const auto& code, size_t n, const auto& visit) {
        uint64_t forward = 0, back = 0;
        int run = 0;
        for (size_t i = 0; i < n; ++i) {
            const uint64_t c = code(i);
            if (c > 3u) { run = 0; continue; }
            forward = ((forward << 2) | c) & all;
            back = (back >> 2) | ((3ULL - c) << (2 * (k - 1)));
            if (++run < k) continue;
            const uint64_t word = std::min(forward, back);
            if ((carina::splitmix64(word) & sample) == 0ULL) visit(word);
        }
    };
    auto of_contig = [&](size_t i) { return [&s = contigs[i]](size_t at) { return char_to_base(s[at]); }; };
    std::vector<uint64_t> table; // every occurrence in a contig
    for (size_t i = 0; i < contigs.size(); ++i) each_word(of_contig(i), contigs[i].size(), [&](uint64_t word) { table.push_back(word); });
    std::sort(table.begin(), table.end());
    std::vector<uint32_t> seen(table.size(), 0u); // at the first occurrence: how often the reads have the word
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1024) reduction(+:bases, words)
    for (size_t r = 0; r < pool.n_reads(); ++r) {
        const uint8_t* const read = pool.read_ptr(r);
        const size_t n = pool.read_len(r);
        if (n < (size_t)k) continue;
        bases += n;
        words += n - k + 1;
        each_word([&](size_t at) { return read[at]; }, n, [&](uint64_t word) {
            const auto it = std::lower_bound(table.begin(), table.end(), word);
            if (it == table.end() || *it != word) return;
            #pragma omp atomic
            ++seen[(size_t)(it - table.begin())];
        });
    }
    std::vector<double> depth(contigs.size(), std::max(1.0, usual));
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (size_t i = 0; i < contigs.size(); ++i) {
        double sum = 0.0, n = 0.0;
        each_word(of_contig(i), contigs[i].size(), [&](uint64_t word) {
            const auto [first, last] = std::equal_range(table.begin(), table.end(), word);
            sum += (double)seen[(size_t)(first - table.begin())] / (double)(last - first);
            n += 1.0;
        });
        if (n > 0.0 && words > 0) depth[i] = sum / n * (double)bases / (double)words;
    }
    return depth;
}

inline bool write_gfa(const std::string& path, const std::vector<std::string>& ctgs, const std::vector<double>& depths = {}, bool noseq = false) {
    if (path.empty()) return true;
    if (carina::has_gz_suffix(path)) {
        gzFile gz = ::gzopen(path.c_str(), "wb");
        if (!gz) { std::cerr << "[ERROR] Cannot write output GFA: " << path << "\n"; return false; }
        ::gzbuffer(gz, 1u << 20);
        auto gz_put = [&](const char* p, size_t len) -> bool {
            while (len > 0) {
                const unsigned ch = (unsigned)std::min<size_t>(len, 1u << 28);
                const int w = ::gzwrite(gz, p, ch);
                if (w <= 0) return false;
                p += w; len -= (size_t)w;
            }
            return true;
        };
        const char* hdr = "H\tVN:Z:1.0\n";
        bool ok = gz_put(hdr, std::strlen(hdr));
        char tag_buf[256];
        for (size_t i = 0; i < ctgs.size() && ok; ++i) {
            const double dp = i < depths.size() ? depths[i] : 1.0;
            const std::string prefix = "S\tctg" + std::to_string(i + 1) + "\t";
            const int n = std::snprintf(
                tag_buf, sizeof(tag_buf),
                "\tLN:i:%llu\trd:i:%lld\tKC:i:%lld\tdp:f:%.2f\tcc:i:1\thp:i:0\n",
                (unsigned long long)ctgs[i].size(),
                (long long)std::llround(dp),
                (long long)std::llround(dp * (double)ctgs[i].size()),
                dp);
            if (n <= 0 || (size_t)n >= sizeof(tag_buf)) { ok = false; break; }
            ok = gz_put(prefix.data(), prefix.size())
              && (noseq ? gz_put("*", 1) : gz_put(ctgs[i].data(), ctgs[i].size()))
              && gz_put(tag_buf, (size_t)n);
        }
        const int crc = ::gzclose(gz);
        if (ok && crc == Z_OK) return true;
        std::cerr << "[ERROR] Cannot write output GFA: " << path << "\n";
        return false;
    }
    std::ofstream out(path);
    out << "H\tVN:Z:1.0\n";
    for (size_t i = 0; i < ctgs.size(); ++i) {
        const double dp = i < depths.size() ? depths[i] : 1.0;
        out << "S\tctg" << (i + 1) << "\t" << (noseq ? std::string("*") : ctgs[i])
            << "\tLN:i:" << ctgs[i].size()
            << "\trd:i:" << std::llround(dp)
            << "\tKC:i:" << std::llround(dp * (double)ctgs[i].size())
            << "\tdp:f:" << std::fixed << std::setprecision(2) << dp
            << "\tcc:i:1\thp:i:0\n";
    }
    if (out.is_open() && out.flush().good()) return true;
    std::cerr << "[ERROR] Cannot write output GFA: " << path << "\n";
    return false;
}
inline bool written(std::ofstream& out, const std::string& path) {
    if (out.is_open() && out.flush().good()) return true;
    std::cerr << "[ERROR] Cannot write stats JSON: " << path << "\n";
    return false;
}

} // namespace detail

// ============================================================================
// Public Entry Point. `depths`: receives how many reads lie over each contig, as the GFA states it.
// ============================================================================
inline int assemble_short_multik(
    detail::ReadPool pool,
    const std::string& out_fa,
    const std::string& out_gfa,
    const std::string& out_stats,
    int n_threads = 16,
    const std::string& out_gfa_noseq = "",
    std::vector<double>* depths = nullptr)
{
#if defined(__GLIBC__)
    mallopt(M_MMAP_THRESHOLD, 128 * 1024);
#endif
    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };

    n_threads = std::max(1, n_threads);
    omp_set_num_threads(n_threads);

    detail::SpectralProfile sp = detail::calibrate_spectrum(pool, n_threads);
    if (sp.is_null_noise || sp.k_ladder.empty()) {
        if (!detail::write_fasta(out_fa, {})) return 2;
        if (!detail::write_gfa(out_gfa, {}) || !detail::write_gfa(out_gfa_noseq, {}, {}, true)) return 2;
        if (!out_stats.empty()) {
            std::ofstream sf(out_stats);
            sf << "{\n  \"mode\": \"short_multik_expander\",\n  \"regimes_M\": 1,\n  \"status\": \"null_noise\",\n  \"n_contigs\": 0,\n  \"n_circular\": 0,\n  \"total_len\": 0,\n  \"n50\": 0,\n  \"wall_s\": "
               << std::fixed << std::setprecision(2) << elapsed() << "\n}\n";
            if (!detail::written(sf, out_stats)) return 2;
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
    std::vector<detail::Unitig> prev_unitigs, rare_arms;
    detail::ReadCleanSpans clean_spans;
    detail::ReadPool dbg_pool;
    bool use_dbg_pool = false;
    int prev_k = 0;

    for (size_t ri = 0; ri < sp.k_ladder.size(); ++ri) {
        const detail::ReadPool& cur_pool = (ri > 0 && use_dbg_pool) ? dbg_pool : pool;
        int k = sp.k_ladder[ri];
        bool is_final = (ri + 1 == sp.k_ladder.size());
        uint32_t min_solid_k = (ri == 0) ? sp.min_solid_k0 : ((k > static_cast<int>(sp.l_p50)) ? 2U : 1U);
        float cov_scale = (ri == 0) ? 1.0f : static_cast<float>(sp.avail_k[ri] / std::max(1.0, sp.avail_k[ri - 1]));

        const double words = detail::mean_words_per_read(cur_pool, k), reads_per_word = (words + k - 1) / words;

        if (ri > 0 && !prev_unitigs.empty()) {
            clean_spans = detail::find_clean_read_spans(cur_pool, prev_unitigs, prev_k, k, n_threads);
        }

        prev_unitigs.insert(prev_unitigs.end(), rare_arms.begin(), rare_arms.end());
        G = detail::build_dbg_round(cur_pool, prev_unitigs, clean_spans, k, min_solid_k, (ri > 0), cov_scale, n_threads);
        size_t pre_u = G.n_unitigs();
        detail::simplify_dbg(G, is_final, sp.est_err_rate, reads_per_word);

        // At k0: run dead-end mercy bridging, then G_0-tandem-safe overlapping-mate 5'-consensus super-read merging!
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
                detail::simplify_dbg(G, false, sp.est_err_rate, reads_per_word);
            }
            if (pool.is_paired && pool.n_pairs > 0) {
                const size_t n_merged = detail::merge_overlapping_pairs_tandem_safe(pool, G, k, dbg_pool, n_threads);
                if (n_merged * 10 >= pool.n_pairs) {
                    const size_t nr_d = dbg_pool.n_reads();
                    const size_t step_d = std::max<size_t>(1, nr_d / 200000);
                    std::vector<uint32_t> dlens;
                    dlens.reserve(nr_d / step_d + 16);
                    for (size_t i = 0; i < nr_d; i += step_d) dlens.push_back(dbg_pool.read_len(i));
                    std::sort(dlens.begin(), dlens.end());
                    const uint32_t l_p98 = dlens.empty() ? sp.l_p50 : dlens[static_cast<size_t>(0.98 * static_cast<double>(dlens.size() - 1))];
                    auto calc_av_dbg = [&](int kc) -> double {
                        double a = 0.0;
                        for (uint32_t l : dlens) if (l >= static_cast<uint32_t>(kc)) a += static_cast<double>(l - kc + 1);
                        return std::max(1.0, a * static_cast<double>(step_d));
                    };
                    const double av_k0 = calc_av_dbg(21);
                    const double eff_eps_m = std::max(0.0007, sp.est_err_rate * 0.35);
                    int k_cap = std::min(235, static_cast<int>(std::floor(0.86 * static_cast<double>(l_p98))));
                    if ((k_cap & 1) == 0) k_cap--;
                    int k_max_m = k;
                    for (int kc = k; kc <= k_cap; kc += 2) {
                        const double ratio = calc_av_dbg(kc) / av_k0;
                        const double d_hap = sp.lambda_hap * ratio * std::pow(1.0 - eff_eps_m, static_cast<double>(kc - 21));
                        if (d_hap >= 11.5) k_max_m = kc;
                    }
                    if (k_max_m > sp.k_ladder.back()) {
                        use_dbg_pool = true;
                        sp.k_ladder.clear();
                        sp.k_ladder.push_back(k);
                        const int span = k_max_m - k;
                        const int n_steps = (span <= 50) ? 3 : ((span <= 120) ? 4 : ((span <= 210) ? 5 : 6));
                        const double r = std::pow(static_cast<double>(k_max_m) / static_cast<double>(k), 1.0 / n_steps);
                        for (int s = 1; s < n_steps; ++s) {
                            int ks = static_cast<int>(std::round(static_cast<double>(k) * std::pow(r, s)));
                            if ((ks & 1) == 0) ks++;
                            if (ks > sp.k_ladder.back() + 6 && ks < k_max_m - 6) sp.k_ladder.push_back(ks);
                        }
                        if (sp.k_ladder.back() != k_max_m) sp.k_ladder.push_back(k_max_m);
                        sp.avail_k.clear();
                        for (int kc : sp.k_ladder) sp.avail_k.push_back(calc_av_dbg(kc));
                    } else {
                        std::vector<uint8_t>().swap(dbg_pool.bases);
                        std::vector<uint64_t>().swap(dbg_pool.offsets);
                        carina::trim_heap();
                    }
                    std::cerr << "[carina_short] tandem-safe pair merger: merged=" << n_merged << "/" << pool.n_pairs
                              << " (" << std::setprecision(1) << (100.0 * static_cast<double>(n_merged) / static_cast<double>(pool.n_pairs))
                              << "%) L_p98=" << l_p98 << " -> super-read k_ladder=[";
                    for (size_t i = 0; i < sp.k_ladder.size(); ++i) { if (i) std::cerr << ","; std::cerr << sp.k_ladder[i]; }
                    std::cerr << "] (" << std::setprecision(2) << elapsed() << "s)\n";
                }
            }
            if (sp.k_ladder.size() == 1) detail::simplify_dbg(G, true, sp.est_err_rate, reads_per_word);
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
        rare_arms.clear();
        if (!is_final) rare_arms = detail::strain_arms_for(G, sp.k_ladder[ri + 1], words, sp.est_err_rate);
    }
    clean_spans = detail::ReadCleanSpans{};
    std::vector<detail::Unitig>().swap(prev_unitigs);
    carina::trim_heap();

    detail::ContigResult res = detail::resolve_repeats_expander(pool, G, n_threads, true, use_dbg_pool ? &dbg_pool : nullptr, sp.est_err_rate);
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
    if (depths || !out_gfa.empty() || !out_gfa_noseq.empty()) {
        std::vector<double> of = detail::contig_depths(pool, res.contigs, sp.lambda_hap, n_threads);
        if (!detail::write_gfa(out_gfa, res.contigs, of) || !detail::write_gfa(out_gfa_noseq, res.contigs, of, true)) return 2;
        if (depths) *depths = std::move(of);
    }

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
        if (!detail::written(sf, out_stats)) return 2;
    }
    return 0;
}

// From files: `fq2` holds the mates of `fq1`, or is empty.
inline int assemble_short_multik_multi(
    const std::vector<std::string>& r1_paths,
    const std::vector<std::string>& r2_paths,
    const std::string& out_fa,
    const std::string& out_gfa,
    const std::string& out_stats,
    int n_threads = 16,
    const std::string& out_gfa_noseq = "",
    std::vector<double>* depths = nullptr)
{
    if (r1_paths.empty()) return 2;
    if (!r2_paths.empty() && r2_paths.size() != r1_paths.size()) {
        std::cerr << "[ERROR] Multi-lane short-read paired-end mismatch: " << r1_paths.size() << " R1 files vs " << r2_paths.size() << " R2 files.\n";
        return 2;
    }
    detail::ReadPool pool;
    pool.offsets.clear();
    pool.offsets.push_back(0);
    pool.is_paired = !r2_paths.empty();
    pool.n_pairs = 0;
    for (size_t li = 0; li < r1_paths.size(); ++li) {
        detail::ReadPool lane;
        const std::string f2 = r2_paths.empty() ? std::string() : r2_paths[li];
        if (const int io_rc = detail::load_read_pool(r1_paths[li], f2, lane); io_rc != 0) return io_rc;
        const uint64_t base_off = pool.bases.size();
        pool.bases.insert(pool.bases.end(), lane.bases.begin(), lane.bases.end());
        for (size_t i = 1; i < lane.offsets.size(); ++i) pool.offsets.push_back(base_off + lane.offsets[i]);
        pool.n_pairs += lane.n_pairs;
    }
    return assemble_short_multik(std::move(pool), out_fa, out_gfa, out_stats, n_threads, out_gfa_noseq, depths);
}

inline int assemble_short_multik(
    const std::string& fq1,
    const std::string& fq2,
    const std::string& out_fa,
    const std::string& out_gfa,
    const std::string& out_stats,
    int n_threads = 16,
    const std::string& out_gfa_noseq = "",
    std::vector<double>* depths = nullptr)
{
    std::vector<std::string> r1{fq1}, r2;
    if (!fq2.empty()) r2.push_back(fq2);
    return assemble_short_multik_multi(r1, r2, out_fa, out_gfa, out_stats, n_threads, out_gfa_noseq, depths);
}

// The reads of several files that are shorter than `long_from`; those of the last files are the mates of those in `mates_of_last`, file
// by file. In place of a longer read its mate has an empty one.
inline int assemble_short_part(
    const std::vector<std::string>& files,
    const std::vector<std::string>& mates_of_last,
    size_t long_from,
    const std::string& out_fa,
    const std::string& out_gfa,
    const std::string& out_stats,
    int n_threads = 16,
    const std::string& out_gfa_noseq = "",
    std::vector<double>* depths = nullptr)
{
    if (mates_of_last.size() > files.size()) return 2;
    const size_t unpaired = files.size() - mates_of_last.size();
    detail::ReadPool pool;
    auto load = [&](const std::string& path, detail::ReadPool& into, bool keep_place) {
        const bool ok = carina_ext::visit_reads(path, [&](std::string&& s, std::string&&) {
            const bool take = s.size() < long_from;
            if (take) for (const char c : s) into.bases.push_back(detail::char_to_base(c));
            if (take || keep_place) into.offsets.push_back(into.bases.size());
            return true;
        });
        if (!ok) std::cerr << "[ERROR] Cannot open or parse input file: " << path << "\n";
        return ok;
    };
    pool.offsets.push_back(0);
    pool.is_paired = !mates_of_last.empty();
    auto append = [&](const detail::ReadPool& from, size_t i) {
        pool.bases.insert(pool.bases.end(), from.read_ptr(i), from.read_ptr(i) + from.read_len(i));
        pool.offsets.push_back(pool.bases.size());
    };
    for (size_t lane = 0; lane < mates_of_last.size(); ++lane) {
        detail::ReadPool mates[2];
        for (auto& m : mates) m.offsets.push_back(0);
        if (!load(files[unpaired + lane], mates[0], true) || !load(mates_of_last[lane], mates[1], true)) return 2;
        if (mates[0].n_reads() != mates[1].n_reads()) {
            std::cerr << "[ERROR] Paired-end input mismatch: " << mates[0].n_reads() << " reads in " << files[unpaired + lane] << ", " << mates[1].n_reads() << " in " << mates_of_last[lane] << "\n";
            return 2;
        }
        pool.n_pairs += mates[0].n_reads();
        for (size_t i = 0; i < mates[0].n_reads(); ++i) for (const auto& m : mates) append(m, i);
    }
    for (size_t f = 0; f < unpaired; ++f) if (!load(files[f], pool, false)) return 2;
    return assemble_short_multik(std::move(pool), out_fa, out_gfa, out_stats, n_threads, out_gfa_noseq, depths);
}

} // namespace carina_short
