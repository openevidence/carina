#pragma once

#include "carina/v10/types.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#endif

namespace carina::v10 {

// =============================================================================
// 1. Long (K <= 51) Base-3 HPC Seed Calibration
//    - Adjacent HPC/RLE bases are distinct, so entropy is log2(3) bits/token
//      and the canonical K-mer alphabet size is 2 * 3^(K-1).
//    - Exact 128-bit keys (Key128) hold up to 63 bases (126 bits) with zero
//      hash collisions; K <= 51 is capped at 102 bits and kept odd to forbid
//      palindromes.
//    - The largest odd K <= 51 that survives errors ((1 - 2*eps)^K >= exp(-0.75)) resolves PSVs inside repeats.
//      But a word that is found elsewhere by chance once or more tells nothing of a place, however well it survives:
//      K is never less than that takes (WordChance), whatever the error rate.
// =============================================================================
struct HpcSeedParams {
    int K = 51;
    int W = 51;
};

// How often is a word of a read found among others by chance? Runs follow each other as they do in these reads, on either strand: where
// two bases are rare, or some of them seldom stand side by side, words tell less than log2(3) bits per run.
class WordChance {
public:
    WordChance() { for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) seen_[(size_t)a][(size_t)b] = a == b ? 0.0 : 1.0; }
    void add(const std::string& bases) {
        for (size_t i = 1; i < bases.size(); ++i) {
            const unsigned a = carina::base2code(bases[i - 1]) & 3u, b = carina::base2code(bases[i]) & 3u;
            seen_[a][b] += 1.0;
            seen_[3u - b][3u - a] += 1.0;
        }
    }
    void add(const WordChance& o) { for (size_t a = 0; a < 4; ++a) for (size_t b = 0; b < 4; ++b) seen_[a][b] += o.seen_[a][b]; }
    // The number of places, among so many, at which a word of K runs stands by chance (or its reverse complement).
    double found(double places, int K) const {
        std::array<double, 4> of{}, same{};
        double all = 0.0;
        for (size_t a = 0; a < 4; ++a) { for (double x : seen_[a]) of[a] += x; all += of[a]; }
        for (size_t a = 0; a < 4; ++a) same[a] = of[a] / all * (of[a] / all); // two words agree so far, and end with this base
        for (int k = 1; k < K; ++k) {
            std::array<double, 4> next{};
            for (size_t a = 0; a < 4; ++a) for (size_t b = 0; b < 4; ++b) if (of[a] > 0.0) next[b] += same[a] * (seen_[a][b] / of[a]) * (seen_[a][b] / of[a]);
            same = next;
        }
        return 2.0 * places * (same[0] + same[1] + same[2] + same[3]);
    }

private:
    std::array<std::array<double, 4>, 4> seen_{}; // how often one base follows another
};

// `places`: how many are searched for a word (0: as many as there are runs).
static inline HpcSeedParams calibrate_hpc_seed(
    uint64_t total_rle_bases,
    double emp_eps_hpc,
    int max_k = 51,
    const WordChance& chance = WordChance(),
    uint64_t places = 0
) {
    constexpr int kMinK = 15;             // minimum odd K for unique short-read anchoring
    constexpr double kSurvLogBudget = 0.75; // -ln(exp(-0.75)) survival budget across a K-mer
    constexpr double kEpsFloor = 1e-6;    // numerical floor preventing division by zero

    const int cap_k = std::max(kMinK, std::min(max_k, 51));
    const double eps_eff = std::max(kEpsFloor, std::min(emp_eps_hpc, 0.5));
    const double neg_log_surv = std::max(kEpsFloor, -std::log(std::max(kEpsFloor, 1.0 - 2.0 * eps_eff)));
    const int k_surv = (int)std::floor(kSurvLogBudget / neg_log_surv);

    int K = std::clamp(k_surv, kMinK, cap_k);
    if ((K & 1) == 0) K = (K > kMinK) ? (K - 1) : kMinK;
    while (K + 2 <= cap_k && chance.found((double)(places ? places : total_rle_bases), K) >= 1.0) K += 2;

    // Smooth logarithmic scaling of minimizer window W with corpus size, tightened
    // continuously when empirical HPC error rises so noisy reads retain dense anchors.
    constexpr uint64_t kRefCorpusBases = 10000000ULL; // 10 Mb RLE corpus scale anchor
    constexpr int kMinW = 17;                         // dense window for small corpora
    constexpr int kMaxW = 71;                         // compact window ceiling for 3.1 Gb WGS
    constexpr double kWSlope = 13.0;                  // window growth per decade of corpus size
    constexpr double kErrWBudget = 0.45;              // inverse-error window scale for noisy reads
    constexpr int kDensest = 3;                       // every other run begins a seed

    const double ratio = (double)std::max(total_rle_bases, kRefCorpusBases) / (double)kRefCorpusBases;
    const double log_scale = std::max(0.0, std::log10(ratio));
    int W = (int)std::llround((double)kMinW + kWSlope * log_scale);
    const int w_err = (int)std::llround(kErrWBudget / eps_eff);
    if (W < kMinW) W = kMinW;
    if (W > w_err) W = std::max(w_err, kDensest); // of a hundred words of noisy reads a few are read right twice: none is left out
    if (W > kMaxW) W = kMaxW;
    W |= 1;
    return {K, W};
}

// As it is in these reads: in a sample of them.
static inline WordChance word_chance(const carina_ext::PackedReadStore& store) {
    WordChance chance;
    carina::RLESeq rle;
    const size_t step = std::max<size_t>(1, store.size() / 4096); // as many as calibrate the index
    for (size_t r = 0; r < store.size(); r += step) { store.decode_rle((uint32_t)r, rle); chance.add(rle.bases); }
    return chance;
}

// =============================================================================
// 2. Deterministic Saturating Blocked Count-Min Sketch (1 cache line / probe)
//    - 32 x uint16_t counters per 64-byte block; 3 probes within one cache line
//      yield 1 DRAM fetch per k-mer and exact counts up to 65,535.
//    - Saturating CAS increment is commutative and associative: 100% bit-exact
//      across arbitrary thread counts and read permutations.
// =============================================================================
struct CmsLayout {
    static constexpr size_t kBlockSlots = 32; // 32 * 2 bytes = 64-byte cache line
    static constexpr size_t kSlotMask = kBlockSlots - 1;
    size_t n_blocks = 0;
    size_t block_mask = 0;

    inline void probe_offsets(uint64_t h, size_t& base, size_t& o0, size_t& o1, size_t& o2) const noexcept {
        base = (size_t)((h >> 12) & block_mask) * kBlockSlots;
        o0 = (size_t)((h >> 40) & kSlotMask);
        o1 = (o0 + 1u + (size_t)((h >> 45) % (kBlockSlots - 1u))) & kSlotMask;
        size_t raw2 = (size_t)((h >> 51) % (kBlockSlots - 2u));
        o2 = (o0 + 1u + raw2) & kSlotMask;
        if (o2 == o1) o2 = (o2 + 1u) & kSlotMask;
        if (o2 == o0) o2 = (o2 + 1u) & kSlotMask;
    }
};

class BlockedCms16 : public CmsLayout {
public:
    static constexpr uint16_t kSatMax = 65535u; // uint16_t saturation sentinel
    std::vector<uint16_t> cells;

    void clear() {
        cells.clear();
        cells.shrink_to_fit();
        n_blocks = 0;
        block_mask = 0;
    }

    void init_for_events(uint64_t sampled_events, size_t max_bytes = (size_t)16ULL << 30) {
        // Target ~8x headroom in uint16_t slots over estimated distinct true k-mers
        // (roughly sampled_events / 20 after coverage), bounded by max_bytes for WGS.
        constexpr size_t kMinBlocks = 4096; // 256 KB minimum sketch size
        const size_t max_blocks = std::max(kMinBlocks, max_bytes / (kBlockSlots * sizeof(uint16_t)));
        uint64_t want_blocks = std::max<uint64_t>(kMinBlocks, sampled_events / 48ULL);
        size_t nb = kMinBlocks;
        while (nb < want_blocks && nb < max_blocks) nb <<= 1;
        if (nb > max_blocks) nb = max_blocks;
        n_blocks = nb;
        block_mask = nb - 1;
        cells.assign(nb * kBlockSlots, 0u);
    }

    static inline void sat_inc_u16(uint16_t* ptr) noexcept {
        uint16_t cur = __atomic_load_n(ptr, __ATOMIC_RELAXED);
        while (cur < kSatMax) {
            uint16_t nxt = (uint16_t)(cur + 1u);
            if (__atomic_compare_exchange_n(ptr, &cur, nxt, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
                return;
            }
        }
    }

    inline void add(uint64_t h) noexcept {
        if (n_blocks == 0) return;
        size_t base = 0, o0 = 0, o1 = 0, o2 = 0;
        probe_offsets(h, base, o0, o1, o2);
        sat_inc_u16(&cells[base + o0]);
        sat_inc_u16(&cells[base + o1]);
        sat_inc_u16(&cells[base + o2]);
    }

    inline uint16_t query(uint64_t h) const noexcept {
        if (n_blocks == 0) return 0u;
        size_t base = 0, o0 = 0, o1 = 0, o2 = 0;
        probe_offsets(h, base, o0, o1, o2);
        uint16_t c0 = cells[base + o0];
        uint16_t c1 = cells[base + o1];
        uint16_t c2 = cells[base + o2];
        return std::min(c0, std::min(c1, c2));
    }
};

// =============================================================================
// 3. Exact 128-Bit Canonical Rolling HPC K-mer Streamer (1 <= K <= 63)
// =============================================================================
struct RollingKmer128 {
    int K = 51;
    uint64_t hi_mask = 0;
    uint64_t lo_mask = ~0ULL;
    int rc_shift = 100;
    uint64_t hf = 0, lf = 0;
    uint64_t hr = 0, lr = 0;

    explicit RollingKmer128(int k) noexcept : K(k), rc_shift((k - 1) * 2) {
        if (k <= 32) {
            hi_mask = 0ULL;
            lo_mask = (k == 32) ? ~0ULL : ((1ULL << (2 * k)) - 1ULL);
        } else {
            hi_mask = (k == 64) ? ~0ULL : ((1ULL << (2 * k - 64)) - 1ULL);
            lo_mask = ~0ULL;
        }
    }

    inline void push(uint64_t b) noexcept {
        const uint64_t cb = 3ULL - b;
        if (K <= 32) {
            lf = ((lf << 2) | b) & lo_mask;
            lr = (lr >> 2) | (cb << rc_shift);
        } else {
            hf = ((hf << 2) | (lf >> 62)) & hi_mask;
            lf = (lf << 2) | b;
            lr = (lr >> 2) | ((hr & 3ULL) << 62);
            hr = (hr >> 2) | (cb << (rc_shift - 64));
        }
    }

    inline void canonical(Key128& ck, uint8_t& ori) const noexcept {
        if (hf != hr) ori = (hf > hr) ? 1u : 0u;
        else ori = (lf > lr) ? 1u : 0u;
        if (ori) { ck.hi = hr; ck.lo = lr; }
        else     { ck.hi = hf; ck.lo = lf; }
    }
};

// Floor of log2 for positive integer (0 for 0).
static inline uint8_t floor_log2_u16(uint16_t x) noexcept {
    uint8_t r = 0;
    while (x >>= 1) ++r;
    return r;
}

// After calibration only the minimizer ordering is needed. Encode each counter
// in a nibble: below range = 0, in range = 1, above range = floor(log2 c).
// Both calibrated upper limits are >= 4, so the last codes are 2..15. The
// code is monotone: the minimum of three codes is the code of their minimum.
struct SeedRanks : CmsLayout {
    std::vector<uint64_t> words;

    void freeze(BlockedCms16& cms, uint16_t low, uint16_t high, [[maybe_unused]] int n_threads) {
        if (high < 3u || high < low) throw std::logic_error("Invalid seed tier interval");
        n_blocks = cms.n_blocks;
        block_mask = cms.block_mask;
        words.resize(cms.cells.size() / 16);
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (size_t i = 0; i < words.size(); ++i) {
            uint64_t pack = 0;
            for (size_t j = 0; j < 16; ++j) {
                const uint16_t c = cms.cells[i * 16 + j];
                const unsigned code = c > high ? std::bit_width(c) - 1u : unsigned(c >= low);
                pack |= uint64_t(code) << (4 * j);
            }
            words[i] = pack;
        }
        cms.clear();
    }

    uint8_t priority(uint64_t h) const noexcept {
        size_t base, a, b, c;
        probe_offsets(h, base, a, b, c);
        const auto code = [&](size_t j) {
            return unsigned(words[(base + j) / 16] >> (4 * (j % 16))) & 15u;
        };
        const unsigned m = std::min({code(a), code(b), code(c)});
        return m < 2u ? (m == 0u ? 200u : 0u) : (uint8_t)(m + 1u);
    }
};

// The logical posting remains (id << 33) | (orientation << 32) | position.
// Only the unused middle and leading zeros depend on the input. Store the
// smallest whole-byte stride that fits all positions and ids. A trailing
// word makes even the last unaligned load safe; sorting is done before packing.
class SeedPostings {
    std::vector<uint8_t> data_;
    size_t n_ = 0, stride_ = 0;
    unsigned shift_ = 0;
    uint64_t low_ = 0, high_ = 0;

    static uint64_t little_endian(uint64_t x) noexcept {
        if constexpr (std::endian::native == std::endian::big) return __builtin_bswap64(x);
        return x;
    }

public:
    void reserve(size_t capacity, size_t records, size_t longest) {
        // The public representation has a 31-bit id and a 32-bit position.
        const unsigned pos_bits = std::min<size_t>(32, std::bit_width(longest ? longest - 1 : 0));
        const unsigned id_bits = std::min<size_t>(31, std::bit_width(records ? records - 1 : 0));
        stride_ = (pos_bits + 1 + id_bits + 7) / 8;
        shift_ = 32 - pos_bits;
        low_ = (uint64_t{1} << pos_bits) - 1;
        high_ = (UINT64_MAX >> (64 - 8 * stride_)) & ~low_;
        if (capacity > (data_.max_size() - sizeof(uint64_t)) / stride_)
            throw std::length_error("Seed posting table is too large");
        n_ = 0;
        data_.reserve(capacity * stride_ + sizeof(uint64_t));
        data_.resize(sizeof(uint64_t));
    }

    size_t size() const noexcept { return n_; }
    void shrink_to_fit() { data_.shrink_to_fit(); }

    void resize_to(size_t new_n) {
        if (new_n > (data_.max_size() - sizeof(uint64_t)) / std::max<size_t>(1, stride_))
            throw std::length_error("Seed posting table is too large");
        n_ = new_n;
        data_.resize(new_n * stride_ + sizeof(uint64_t), 0u);
    }

    // Writes strictly `stride_` bytes at slot `i`, so parallel workers writing disjoint slots never touch adjacent bytes.
    void write_at(size_t i, uint64_t v) noexcept {
        const size_t offset = i * stride_;
        const uint64_t packed = little_endian((v & low_) | ((v >> 32) << (32 - shift_)));
        std::memcpy(data_.data() + offset, &packed, stride_);
    }

    void push_back(uint64_t v) {
        const size_t offset = n_ * stride_;
        const uint64_t packed = little_endian((v & low_) | ((v >> 32) << (32 - shift_)));
        data_.resize(data_.size() + stride_);
        std::memcpy(data_.data() + offset, &packed, sizeof(packed));
        ++n_;
    }

    uint64_t operator[](size_t i) const noexcept {
        uint64_t word;
        std::memcpy(&word, data_.data() + i * stride_, sizeof(word));
        word = little_endian(word);
        return (word & low_) | ((word & high_) << shift_);
    }
};

struct HpcMin {
    Key128 key;
    uint64_t hash = 0;
    uint32_t pos = 0;
    uint8_t ori = 0;
    uint8_t tier = 0; // 0 = unique/low-copy PSV, 1 = heavy repeat, 2 = in no more reads than by chance, 3 = not counted
};

// Choose context-free modimizer subsampling stride S (power of 2) for CMS counting.
// Every single-base PSV spans K consecutive K-mers, so S <= 8 gives >= 6.4 sampled
// PSV K-mers per mutation at K=51 while cutting Pass-1 sketch traffic 8x.
static inline uint64_t choose_sketch_stride(int K, int W, uint64_t total_rle_bases) noexcept {
    constexpr uint64_t kExactCutoff = 50000000ULL; // exact every-k-mer sketch below 50 Mb RLE
    if (total_rle_bases <= kExactCutoff) return 1ULL;
    const int target = std::max(1, std::min(W / 5, K / 6));
    uint64_t s = 1ULL;
    while ((int)(s << 1) <= target && s < 8ULL) s <<= 1;
    return s;
}

// =============================================================================
// 4. 64-Shard Occurrence-Aware PSV-Preserving 128-Bit HPC Minimizer Index
//    - Pass 1: Parallel saturating BlockedCms16 over S-sampled K-mers estimates
//      med_occ and tier-0 threshold (D * med_occ, derived from spectrum + Poisson).
//    - Pass 2: Winnowmap-style monotonic-deque minimizers prioritized by
//      (tier, sub_rank, hash):
//        tier 0: occ in [min_t0, tier0_max] (unique, diploid, and 1x PSV K-mers)
//        tier 1: occ > tier0_max (ordered by floor_log2(occ) so lower-copy
//                segdups still beat 10,000-copy satellites!)
//        tier 2: occ < min_t0 (singletons / errors in read mode)
//        tier 3: unsampled fallback (only if a window has zero S-sampled K-mers)
//    - Per-shard 12-bit radix offset table accelerates find_span to ~1 cache line.
// =============================================================================
class HpcIndex {
public:
    static constexpr int N_SHARDS = 64;          // 64 parallel disk-spilled index shards
    static constexpr int N_SUB_BITS = 12;        // 4096 radix buckets per shard for O(1) lookup
    static constexpr size_t N_SUB = 1ULL << N_SUB_BITS; // radix sub-bucket count (2^N_SUB_BITS)

    struct KeyEntry {
        Key128 key;
        uint64_t beg = 0;
        uint32_t len = 0;
        uint32_t raw_occ = 0;
    };

    // Of a seed that more reads have the longest ones are enough where rarer seeds tell where a read is from.
    uint32_t longest(const KeyEntry& e) const noexcept { return (uint32_t)std::min<uint64_t>(e.len, soft_keep); }

    struct RawRec {
        Key128 key;
        uint64_t val = 0; // (rid << 33) | (ori << 32) | pos
    };

    int K = 51;
    int W = 51;
    uint64_t sketch_mask = 0; // (S - 1)
    uint16_t min_tier0 = 2;
    uint16_t tier0_max = 120;
    uint64_t med_occ = 20;
    uint64_t soft_keep = 128;
    double seen_again = 1.0; // the share of a read's words of K runs that another read has too: that were read without an error
    bool sketch_dropped_ = false;
    uint64_t total_raw_seeds = 0;
    uint64_t total_kept_postings = 0;
    uint64_t total_kept_keys = 0;
    std::vector<uint8_t> read_thinned;

    BlockedCms16 cms;
    SeedRanks ranks;
    std::array<std::vector<KeyEntry>, N_SHARDS> shard_keys;
    std::array<std::vector<uint32_t>, N_SHARDS> shard_sub_off;
    SeedPostings postings;

    static inline int shard_of_hash(uint64_t h) noexcept {
        return (int)((h >> 58) & 63ULL);
    }

    static inline uint32_t sub_of_hash(uint64_t h) noexcept {
        return (uint32_t)((h >> (58 - N_SUB_BITS)) & (N_SUB - 1ULL));
    }

    static inline uint64_t pack_val(uint32_t rid, uint8_t ori, uint32_t pos) noexcept {
        return ((uint64_t)rid << 33) | ((uint64_t)(ori & 1u) << 32) | (uint64_t)pos;
    }

    static inline uint32_t unpack_rid(uint64_t val) noexcept { return (uint32_t)(val >> 33); }
    static inline uint8_t  unpack_ori(uint64_t val) noexcept { return (uint8_t)((val >> 32) & 1ULL); }
    static inline uint32_t unpack_pos(uint64_t val) noexcept { return (uint32_t)(val & 0xFFFFFFFFULL); }

    void clear() {
        sketch_dropped_ = false;
        cms.clear();
        ranks = {};
        for (int s = 0; s < N_SHARDS; ++s) {
            shard_keys[s].clear();
            shard_keys[s].shrink_to_fit();
            shard_sub_off[s].clear();
            shard_sub_off[s].shrink_to_fit();
        }
        postings = {};
    }

    void drop_sketch() {
        cms.clear();
        ranks = {};
        sketch_dropped_ = true;
    }

    // Priority tuple packed into (uint8_t rank, uint64_t hash):
    //   rank = 0: tier 0 (unique / diploid / low-copy PSV)
    //   rank = 1..17: tier 1 (repeat, sub-ordered by floor_log2(occ))
    //   rank = 200: tier 2 (singleton)
    //   rank = 250: tier 3 (unsampled fallback)
    inline uint8_t priority_rank(uint64_t h) const noexcept {
        if ((h & sketch_mask) != 0ULL) return 250u;
        if (ranks.n_blocks) return ranks.priority(h);
        uint16_t c = cms.query(h);
        if (c >= min_tier0 && c <= tier0_max) return 0u;
        if (c > tier0_max) return (uint8_t)(1u + floor_log2_u16(c));
        return 200u;
    }

    struct Word {
        Key128 key;
        uint64_t hash;
        uint32_t pos;
        uint8_t ori;
        uint8_t rank;

        bool better_than(const Word& b) const noexcept {
            if (rank != b.rank) return rank < b.rank;
            if (hash != b.hash) return hash < b.hash;
            return key < b.key;
        }
    };

    // Visit all starts [first,last) matching mask, in order. The two-bit
    // table is the same total map as base2code, including invalid bytes.
    template<class Emit>
    static inline void visit_scalar(const char* s, int k, uint32_t first, uint32_t last,
                                   uint64_t mask, const Emit& emit) {
        static const auto code = [] {
            std::array<uint8_t, 256> lut{};
            for (unsigned i = 0; i < lut.size(); ++i) lut[i] = carina::base2code((char)i);
            return lut;
        }();
        RollingKmer128 rk(k);
        const auto* seq = (const unsigned char*)s + first;
        for (int i = 1; i < k; ++i) rk.push(code[*seq++]);
        for (uint32_t pos = first; pos < last; ++pos) {
            rk.push(code[*seq++]);
            const bool reverse = (rk.hf > rk.hr) | ((rk.hf == rk.hr) & (rk.lf > rk.lr));
            const Key128 key{reverse ? rk.hr : rk.hf, reverse ? rk.lr : rk.lf};
            const uint64_t h = mix_key128(key);
            if (!(h & mask)) emit(Word{key, h, pos, (uint8_t)reverse, 0});
        }
    }

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    using Words4 = uint64_t __attribute__((vector_size(32)));

    __attribute__((target("avx2"), always_inline))
    static inline Words4 mix_words(Words4 q) {
        q += UINT64_C(0x9e3779b97f4a7c15);
        q = (q ^ (q >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
        q = (q ^ (q >> 27)) * UINT64_C(0x94d049bb133111eb);
        return q ^ (q >> 31);
    }

    __attribute__((target("avx2"), always_inline))
    static inline Words4 fill(uint64_t v) { return Words4{v,v,v,v}; }

    // Four adjacent starts, not four independent streams. Carry the
    // forward word aligned at bit 0 and its reverse complement at bit 127.
    // Lane j advances by j + 1 bases; no lane uses lookahead beyond `last`.
    template<class Emit>
    __attribute__((target("avx2,bmi2,ssse3")))
    static inline void scan_four(const char* s, int k, uint32_t first, uint32_t last,
                                  uint64_t mask, const Emit& emit) {
        const Words4 shift{2,4,6,8};
        RollingKmer128 start(k);
        const char* next = s + first;
        for (int i = 1; i < k; ++i) start.push(carina::base2code(*next++));
        using Wide = __uint128_t;
        Wide fw = ((Wide)start.hf << 64) | start.lf;
        Wide rv = (((Wide)start.hr << 64) | start.lr) << (128 - 2 * k);
        const int low = 64 - 2 * std::min(k,32);
        const int high = 128 - 2 * k;
        uint32_t pos = first;
        for (; last - pos >= 4; pos += 4, next += 4) {
            // Exactly base2code: either case, including 0 for non-bases.
            int packed; std::memcpy(&packed, next, sizeof(packed));
            __m128i x = _mm_cvtsi32_si128(packed);
            x = _mm_and_si128(x, _mm_set1_epi8((char)0xdf));
            const __m128i one = _mm_cmpeq_epi8(x, _mm_set1_epi8('C'));
            const __m128i two = _mm_cmpeq_epi8(x, _mm_set1_epi8('G'));
            const __m128i three = _mm_cmpeq_epi8(x, _mm_set1_epi8('T'));
            const __m128i codes = _mm_or_si128(three, _mm_or_si128(_mm_and_si128(one, _mm_set1_epi8(1)),
                                                                  _mm_and_si128(two, _mm_set1_epi8(2))));
            const __m128i rev = _mm_shuffle_epi8(codes, _mm_set_epi64x(0, INT64_C(0x0000000000010203)));
            const uint64_t bits = UINT64_C(0x03030303);
            const uint64_t f = _pext_u64((uint64_t)_mm_cvtsi128_si64(rev), bits);
            const uint64_t r = _pext_u64((uint64_t)_mm_cvtsi128_si64(codes), bits) ^ UINT64_C(0xff);
            const Words4 a = fill((uint64_t)fw), b = fill((uint64_t)(rv >> 64));
            const Words4 lf = ((a << shift) | (fill(f) >> (8 - shift))) & start.lo_mask;
            const Words4 head = (b >> shift) | (fill(r) << (64 - shift));
            Words4 hf{}, hr{}, lr;
            if (k > 32) {
                hf = ((fill((uint64_t)(fw >> 64)) << shift) | (a >> (64 - shift))) & start.hi_mask;
                hr = head >> high;
                lr = (((fill((uint64_t)rv) >> shift) | (b << (64 - shift))) >> high) | (head << (64 - high));
            } else {
                lr = head >> low;
            }
            fw = (fw << 8) | f;
            rv = (rv >> 8) | ((Wide)r << 120);
            const auto reverse = (hf > hr) | ((hf == hr) & (lf > lr));
            const Words4 hi = reverse ? hr : hf, lo = reverse ? lr : lf;
            const Words4 h = mix_words(mix_words(lo ^ UINT64_C(0x9E3779B97F4A7C15)) ^ (hi + UINT64_C(0x517CC1B727220A95)));
            unsigned selected = (unsigned)_mm256_movemask_pd(_mm256_castsi256_pd((__m256i)((h & mask) == 0)));
            while (selected) {
                const unsigned j = (unsigned)__builtin_ctz(selected);
                emit(Word{{hi[j],lo[j]}, h[j], pos + j, (uint8_t)(reverse[j] != 0), 0});
                selected &= selected - 1;
            }
        }
        if (pos != last) visit_scalar(s, k, pos, last, mask, emit);
    }
#endif

    template<class Emit>
    static inline void visit_words(const char* s, int k, uint32_t first, uint32_t last,
                                   uint64_t mask, const Emit& emit) {
        if (first >= last) return;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if (last - first >= 4 && k <= 63 && __builtin_cpu_supports("avx2") && __builtin_cpu_supports("bmi2") && __builtin_cpu_supports("ssse3")) {
            scan_four(s, k, first, last, mask, emit);
            return;
        }
#endif
        visit_scalar(s, k, first, last, mask, emit);
    }

    // Batch selected events only and prefetch their count blocks. Identical
    // events and update order for every batch capacity, including one.
    template<class Emit>
    inline void sampled_words_range(const char* s, uint32_t first, uint32_t last, const Emit& emit) const {
        if (first >= last) return;
        constexpr size_t batch_size = 64;
        Word batch[batch_size];
        size_t used = 0;
        auto flush = [&] {
            for (size_t i = 0; i < used; ++i) emit(batch[i]);
            used = 0;
        };
        visit_words(s, K, first, last, sketch_mask, [&](Word cur) {
#if defined(__GNUC__) || defined(__clang__)
            if (ranks.n_blocks) {
                size_t base, o0, o1, o2;
                ranks.probe_offsets(cur.hash, base, o0, o1, o2);
                __builtin_prefetch(ranks.words.data() + (base + o0) / 16);
            } else if (cms.n_blocks) {
                size_t base, o0, o1, o2;
                cms.probe_offsets(cur.hash, base, o0, o1, o2);
                __builtin_prefetch(cms.cells.data() + base + o0);
            }
#endif
            batch[used++] = cur;
            if (used == batch_size) flush();
        });
        flush();
    }

    template<class Emit>
    inline void sampled_words(const std::string& seq, const Emit& emit) const {
        if ((int)seq.size() < K) return;
        sampled_words_range(seq.data(), 0, (uint32_t)seq.size() - (uint32_t)K + 1, emit);
    }

    // Extract occurrence-aware minimizers for a single HPC sequence.
    // Thread-safe (reads only frozen CMS and parameters); 100% deterministic.
    // Throws std::logic_error if called after drop_sketch().
    void extract_minimizers(const std::string& rle_bases, std::vector<HpcMin>& out) const {
        if (sketch_dropped_) {
            throw std::logic_error("HpcIndex::extract_minimizers called after drop_sketch()");
        }
        out.clear();
        const int n = (int)rle_bases.size();
        if (n < K) return;
        const int n_km = n - K + 1;
        const int eff_W = std::min(W, n_km);
        out.reserve((size_t)(2 * n_km / std::max(2, eff_W + 1) + 32));

        constexpr size_t kStackCap = 132;
        Word dq_stack[kStackCap];
        std::vector<Word> dq_heap;
        const size_t cap = (size_t)eff_W + 2;
        Word* dq = dq_stack;
        if (cap > kStackCap) {
            dq_heap.resize(cap);
            dq = dq_heap.data();
        }
        const uint32_t width = (uint32_t)eff_W;
        size_t head = 0, tail = 0;
        uint32_t last_emitted = UINT32_MAX;
        uint32_t end = width - 1;
        size_t run_beg = 0;
        auto flush_str_run = [&]() {
            // Collapse only pathological identical-key STR runs exceeding the index's own
            // posting cap (soft_keep) to their exact RC-symmetric {first, last} boundaries.
            if (out.size() - run_beg > (size_t)soft_keep) {
                out[run_beg + 1] = out.back();
                out.resize(run_beg + 2);
            }
        };
        auto expire = [&](uint32_t p) {
            while (head != tail && dq[head].pos + width <= p) {
                head = (head + 1 == cap) ? 0 : (head + 1);
            }
        };
        // Between consecutive insertions the minimum can change only when
        // the current head expires. Process all windows ending before p.
        auto advance = [&](uint32_t p) {
            while (end < p) {
                expire(end);
                if (head == tail) throw std::logic_error("Uncovered minimizer window");
                const auto& mn = dq[head];
                if (mn.pos != last_emitted) {
                    const uint8_t tier = mn.rank == 0u ? 0u : mn.rank < 200u ? 1u : mn.rank < 250u ? 2u : 3u;
                    if (out.size() > run_beg && !(out[run_beg].key == mn.key)) {
                        flush_str_run();
                        run_beg = out.size();
                    }
                    out.push_back({mn.key, mn.hash, mn.pos, mn.ori, tier});
                    last_emitted = mn.pos;
                }
                end = std::min(p, mn.pos + width);
            }
        };
        auto insert = [&](Word cur) {
            advance(cur.pos);
            expire(cur.pos);
            cur.rank = priority_rank(cur.hash);
            while (head != tail) {
                const size_t back = tail ? tail - 1 : cap - 1;
                if (!cur.better_than(dq[back])) break;
                tail = back;
            }
            dq[tail] = cur;
            tail = tail + 1 == cap ? 0 : tail + 1;
        };
        // Every sampled start outranks every unsampled one. Only a whole
        // window without a sample needs the words in its gap, including at
        // either end of the sequence. Re-read precisely those complete gaps.
        uint32_t first = 0;
        auto gap = [&](uint32_t until) {
            if (until - first >= width) visit_words(rle_bases.data(), K, first, until, 0, insert);
        };
        sampled_words(rle_bases, [&](const Word& cur) {
            gap(cur.pos);
            insert(cur);
            first = cur.pos + 1;
        });
        gap((uint32_t)n_km);
        advance((uint32_t)n_km);
        flush_str_run();
    }

    // Build occurrence-aware index over a PackedReadStore using 64 disk shards.
    bool build_from_reads(
        const carina_ext::PackedReadStore& store,
        int k_seed,
        int w_seed,
        const std::string& tmp_dir,
        int n_threads,
        const std::vector<uint8_t>* skip_mask = nullptr
    ) {
        (void)n_threads;
        clear();
        K = k_seed;
        W = w_seed;
        min_tier0 = 2u;
        total_raw_seeds = 0;
        total_kept_postings = 0;
        total_kept_keys = 0;
        read_thinned.clear();

        const uint32_t N = (uint32_t)store.size();
        const uint64_t stride = choose_sketch_stride(K, W, store.total_rle_bases);
        sketch_mask = stride - 1ULL;

        // Pass 1: Parallel deterministic saturating BlockedCms16 fill.
        cms.init_for_events(store.total_rle_bases / std::max<uint64_t>(1ULL, stride));
        #pragma omp parallel num_threads(n_threads)
        {
            carina::RLESeq rle;
            #pragma omp for schedule(dynamic, 64)
            for (uint32_t rid = 0; rid < N; ++rid) {
                if (skip_mask && (*skip_mask)[rid]) continue;
                if (store.meta[rid].rle_len < (uint32_t)K) continue;
                store.decode_rle(rid, rle);
                sampled_words(rle.bases, [&](const Word& item) { cms.add(item.hash); });
            }
        }

        // Pass 1b: Deterministic spectrum calibration from a uniform read sample.
        // Because each k-mer of multiplicity c is visited c times, the sample median over the
        // counts that are not met by chance directly estimates the posting-weighted median coverage med_occ.
        // What is met by chance the same reads tell when they are read backwards (not as the other strand): these words have the same bases,
        // repeats and neighbours, but nobody has sequenced them; those that the read has
        // forwards as well (ATATAT, or a satellite that is its own mirror image) are left out. A word counts as seen again from as many reads on
        // as most of the words which so many have are not met by chance: 2 where reads are accurate, more where most words have errors and there
        // are many of them. And what is met by chance does not count for the median.
        {
            const uint32_t step = std::max<uint32_t>(1u, N / 4096u);
            constexpr size_t kHistLen = 65536; // matches full uint16_t CMS counter range
            std::vector<uint64_t> hist(kHistLen, 0ULL);
            std::vector<uint64_t> backwards(kHistLen, 0ULL);
            uint64_t words = 0;
            std::vector<std::vector<uint64_t>> tl_hist((size_t)std::max(1, n_threads)), tl_backwards((size_t)std::max(1, n_threads));
            #pragma omp parallel num_threads(n_threads) reduction(+ : words)
            {
                const int tid = omp_get_thread_num();
                auto& lh = tl_hist[(size_t)tid];
                auto& lb = tl_backwards[(size_t)tid];
                lh.assign(kHistLen, 0ULL);
                lb.assign(kHistLen, 0ULL);
                std::vector<uint64_t> own; // words of the read
                carina::RLESeq rle;
                #pragma omp for schedule(dynamic, 16)
                for (uint32_t rid = 0; rid < N; rid += step) {
                    if (skip_mask && (*skip_mask)[rid]) continue;
                    if (store.meta[rid].rle_len < (uint32_t)K) continue;
                    store.decode_rle(rid, rle);
                    own.clear();
                    sampled_words(rle.bases, [&](const Word& item) {
                        ++words;
                        ++lh[cms.query(item.hash)];
                        own.push_back(item.hash);
                    });
                    std::sort(own.begin(), own.end());
                    std::reverse(rle.bases.begin(), rle.bases.end());
                    sampled_words(rle.bases, [&](const Word& item) { if (!std::binary_search(own.begin(), own.end(), item.hash)) ++lb[cms.query(item.hash)]; });
                }
            }
            uint64_t tot_ge2 = 0;
            for (const auto& [from, to] : {std::pair(&tl_hist, &hist), std::pair(&tl_backwards, &backwards)}) {
                for (const auto& l : *from) for (size_t c = 0; c < l.size(); ++c) (*to)[c] += l[c];
            }
            const double all_backwards = (double)std::max<uint64_t>(1ULL, std::accumulate(backwards.begin(), backwards.end(), uint64_t{0}));
            for (const double in_all = (double)words / all_backwards; (size_t)min_tier0 + 1 < kHistLen && hist[min_tier0] > 0 && (double)hist[min_tier0] <= 2.0 * in_all * (double)backwards[min_tier0]; ) ++min_tier0;
            // Of these, only a word that nobody else has read can be met by chance: if T of the W words are truly read again, and a share F of
            // the backward ones is met, H = T + (W - T) F words are.
            const double met = (double)std::accumulate(hist.begin() + min_tier0, hist.end(), uint64_t{0});
            const double missed_backwards = std::max(1.0, all_backwards - (double)std::accumulate(backwards.begin() + min_tier0, backwards.end(), uint64_t{0})) / all_backwards; // 1 - F
            const double not_again = std::clamp(((double)words - met) / missed_backwards, 0.0, (double)words); // W - T
            for (size_t c = min_tier0; c < kHistLen; ++c) hist[c] -= std::min(hist[c], (uint64_t)std::llround((double)backwards[c] * not_again / all_backwards));
            for (size_t c = min_tier0; c < kHistLen; ++c) tot_ge2 += hist[c];
            seen_again = (double)(tot_ge2 + 1) / (double)(words + 2);
            med_occ = 20;
            if (tot_ge2 > 0) {
                uint64_t acc = 0;
                uint64_t half = tot_ge2 / 2ULL;
                for (size_t c = min_tier0; c < kHistLen; ++c) {
                    acc += hist[c];
                    if (acc >= half) {
                        med_occ = std::max<uint64_t>(4ULL, (uint64_t)c);
                        break;
                    }
                }
            }
            // Tier-0 upper bound: 3x diploid median + 4 Poisson std-devs (captures 1n, 2n,
            // 1x PSVs inside arbitrary-copy repeats, and GC/Poisson coverage fluctuations,
            // while cleanly demoting >=4-copy segdups and satellites to tier 1).
            uint64_t t0_hi = med_occ * 3ULL + (uint64_t)std::ceil(4.0 * std::sqrt((double)med_occ));
            tier0_max = (uint16_t)std::min<uint64_t>(60000ULL, std::max<uint64_t>(24ULL, t0_hi));
            min_tier0 = std::min(min_tier0, tier0_max);
            if (store.is_streaming()) store.release_page_cache();
            carina::trim_heap();
            // Monotone posting-list cap: retain all postings up to soft_keep (2x med_occ, matching max_nbs),
            // then deterministically thin higher-copy keys to exactly soft_keep (no step-down).
            soft_keep = std::max<uint64_t>(64ULL, std::min<uint64_t>(256ULL, med_occ * 2ULL));
        }

        ranks.freeze(cms, min_tier0, tier0_max, n_threads);

        // Pass 2: Parallel extraction of occurrence-aware minimizers into 64 disk shards.
        std::error_code dir_ec;
        std::filesystem::create_directories(tmp_dir, dir_ec);
        std::array<std::string, N_SHARDS> shard_paths;
        std::array<FILE*, N_SHARDS> shard_fps{};
        std::array<std::mutex, N_SHARDS> shard_mtx;
        std::array<uint64_t, N_SHARDS> shard_counts{};

        auto cleanup_shards = [&]() {
            for (int s = 0; s < N_SHARDS; ++s) {
                if (shard_fps[s]) { std::fclose(shard_fps[s]); shard_fps[s] = nullptr; }
                if (!shard_paths[s].empty()) {
                    std::error_code ec;
                    std::filesystem::remove(shard_paths[s], ec);
                }
            }
            std::error_code ec;
            std::filesystem::remove(tmp_dir, ec);
        };

        for (int s = 0; s < N_SHARDS; ++s) {
            char fn[64];
            std::snprintf(fn, sizeof(fn), "rle_shard_%02d.bin", s);
            shard_paths[s] = tmp_dir + "/" + fn;
            shard_fps[s] = std::fopen(shard_paths[s].c_str(), "wb");
            if (!shard_fps[s]) { cleanup_shards(); return false; }
        }

        std::atomic<bool> io_err{false};
        #pragma omp parallel num_threads(n_threads)
        {
            carina::RLESeq rle;
            std::vector<HpcMin> mins;
            std::array<std::vector<RawRec>, N_SHARDS> local_bufs;
            constexpr size_t kFlushBuf = 2048; // per-shard write batch buffer size
            for (int s = 0; s < N_SHARDS; ++s) local_bufs[s].reserve(kFlushBuf);

            auto flush_shard = [&](int s) {
                if (local_bufs[s].empty() || io_err.load(std::memory_order_relaxed)) {
                    local_bufs[s].clear();
                    return;
                }
                std::lock_guard<std::mutex> lk(shard_mtx[s]);
                const size_t n = local_bufs[s].size();
                if (std::fwrite(local_bufs[s].data(), sizeof(RawRec), n, shard_fps[s]) != n) {
                    io_err.store(true, std::memory_order_relaxed);
                } else {
                    shard_counts[s] += n;
                }
                local_bufs[s].clear();
            };

            #pragma omp for schedule(dynamic, 64)
            for (uint32_t rid = 0; rid < N; ++rid) {
                if (io_err.load(std::memory_order_relaxed)) continue;
                if (skip_mask && (*skip_mask)[rid]) continue;
                if (store.meta[rid].rle_len < (uint32_t)K) continue;
                store.decode_rle(rid, rle);
                extract_minimizers(rle.bases, mins);
                for (const auto& m : mins) {
                    if (m.tier == 2u) continue; // no other read has it, or only by chance
                    int s = shard_of_hash(m.hash);
                    local_bufs[s].push_back({m.key, pack_val(rid, m.ori, m.pos)});
                    if (local_bufs[s].size() >= kFlushBuf) flush_shard(s);
                }
            }
            for (int s = 0; s < N_SHARDS; ++s) flush_shard(s);
        }

        for (int s = 0; s < N_SHARDS; ++s) {
            if (std::fflush(shard_fps[s]) != 0 || std::fclose(shard_fps[s]) != 0) io_err.store(true);
            shard_fps[s] = nullptr;
            total_raw_seeds += shard_counts[s];
        }
        if (io_err.load()) { cleanup_shards(); return false; }

        // Pass 3: Ingest each shard into compact CSR sorted by (sub_bucket, key, val).
        // Only metadata is used while the shards are consumed. No raw seed can
        // contribute more than one posting. Reserve its address space once;
        // only the kept postings are written. Never copy the list just to trim it.
        if (store.is_streaming()) store.release_page_cache();
        size_t longest = 0;
        for (const auto& m : store.meta) longest = std::max(longest, (size_t)m.rle_len);
        postings.reserve((size_t)total_raw_seeds, store.size(), longest);
        std::vector<RawRec> buf, sorted_buf;
        constexpr uint64_t kMinLowCopyOcc = 4ULL; // ignore occ=2..3 shared random error k-mers on ultra-deep replicons
        constexpr uint64_t kLowCopyFracDen = 16ULL; // <1/16 (6.25%) solid occ>=4 low-copy seeds (ignores ~3% 1-SNP error cluster while protecting >=800 bp unique flanks)
        std::vector<uint32_t> raw_post_cnt(store.size(), 0u), kept_post_cnt(store.size(), 0u), low_copy_post_cnt(store.size(), 0u);
        const int nt = std::max(1, n_threads);

        for (int s = 0; s < N_SHARDS; ++s) {
            const uint64_t cnt = shard_counts[s];
            shard_sub_off[s].assign(N_SUB + 1, 0u);
            if (cnt == 0) {
                std::error_code ec;
                std::filesystem::remove(shard_paths[s], ec);
                continue;
            }
            buf.resize((size_t)cnt);
            FILE* fp = std::fopen(shard_paths[s].c_str(), "rb");
            if (!fp || std::fread(buf.data(), sizeof(RawRec), (size_t)cnt, fp) != (size_t)cnt) {
                if (fp) std::fclose(fp);
                cleanup_shards();
                return false;
            }
            std::fclose(fp);
            { std::error_code ec; std::filesystem::remove(shard_paths[s], ec); }

            // Fully parallel deterministic 256-way radix partition by top 8 bits of sub_of_hash, then sort & merge.
            constexpr int kRadix = 256;
            std::vector<std::array<size_t, kRadix>> tl_bc((size_t)nt);
            for (auto& a : tl_bc) a.fill(0);
            #pragma omp parallel num_threads(nt)
            {
                const int tid = omp_get_thread_num();
                auto& lbc = tl_bc[(size_t)tid];
                #pragma omp for schedule(static)
                for (size_t i = 0; i < buf.size(); ++i) {
                    lbc[sub_of_hash(mix_key128(buf[i].key)) >> (N_SUB_BITS - 8)]++;
                }
            }
            std::array<size_t, kRadix + 1> bo{};
            for (int b = 0; b < kRadix; ++b) {
                size_t sum_b = 0;
                for (int t = 0; t < nt; ++t) {
                    const size_t c_tb = tl_bc[(size_t)t][(size_t)b];
                    tl_bc[(size_t)t][(size_t)b] = sum_b;
                    sum_b += c_tb;
                }
                bo[(size_t)b + 1] = bo[(size_t)b] + sum_b;
            }
            for (int t = 0; t < nt; ++t) {
                for (int b = 0; b < kRadix; ++b) tl_bc[(size_t)t][(size_t)b] += bo[(size_t)b];
            }
            sorted_buf.resize(buf.size());
            #pragma omp parallel num_threads(nt)
            {
                const int tid = omp_get_thread_num();
                auto& lcur = tl_bc[(size_t)tid];
                #pragma omp for schedule(static)
                for (size_t i = 0; i < buf.size(); ++i) {
                    const size_t b = (size_t)(sub_of_hash(mix_key128(buf[i].key)) >> (N_SUB_BITS - 8));
                    sorted_buf[lcur[b]++] = buf[i];
                }
            }
            std::vector<RawRec>().swap(buf);

            std::array<size_t, kRadix + 1> b_keys{}, b_posts{};
            #pragma omp parallel for num_threads(nt) schedule(dynamic, 1)
            for (int b = 0; b < kRadix; ++b) {
                const size_t beg_b = bo[(size_t)b], end_b = bo[(size_t)b + 1];
                std::sort(sorted_buf.begin() + (ptrdiff_t)beg_b,
                          sorted_buf.begin() + (ptrdiff_t)end_b,
                          [](const RawRec& a, const RawRec& c) {
                              const uint32_t sa = sub_of_hash(mix_key128(a.key));
                              const uint32_t sc = sub_of_hash(mix_key128(c.key));
                              if (sa != sc) return sa < sc;
                              if (a.key != c.key) return a.key < c.key;
                              return a.val < c.val;
                          });
                size_t nk = 0, np = 0;
                for (size_t i = beg_b; i < end_b; ) {
                    size_t j = i + 1;
                    while (j < end_b && sorted_buf[j].key == sorted_buf[i].key) ++j;
                    const size_t occ = j - i;
                    if (occ >= 2u) { ++nk; np += occ; } // postings stores all `occ` entries sorted (top `soft_keep` first)
                    i = j;
                }
                b_keys[(size_t)b + 1] = nk;
                b_posts[(size_t)b + 1] = np;
            }
            for (int b = 0; b < kRadix; ++b) {
                b_keys[(size_t)b + 1] += b_keys[(size_t)b];
                b_posts[(size_t)b + 1] += b_posts[(size_t)b];
            }
            const size_t post_base = postings.size();
            postings.resize_to(post_base + b_posts[kRadix]);
            auto& sk = shard_keys[s];
            sk.resize(b_keys[kRadix]);

            #pragma omp parallel num_threads(nt)
            {
                std::vector<uint64_t> thinned;
                #pragma omp for schedule(dynamic, 1)
                for (int b = 0; b < kRadix; ++b) {
                    const size_t beg_b = bo[(size_t)b], end_b = bo[(size_t)b + 1];
                    size_t k_out = b_keys[(size_t)b];
                    size_t p_out = post_base + b_posts[(size_t)b];
                    for (size_t i = beg_b; i < end_b; ) {
                        size_t j = i + 1;
                        while (j < end_b && sorted_buf[j].key == sorted_buf[i].key) ++j;
                        const uint64_t occ = j - i;
                        if (occ >= 2ULL) {
                            const uint64_t keep_lim = soft_keep;
                            const uint64_t beg = (uint64_t)p_out;
                            if (occ <= keep_lim) {
                                for (size_t k = i; k < j; ++k) {
                                    const uint64_t v = sorted_buf[k].val;
                                    postings.write_at(p_out++, v);
                                    const uint32_t rid = unpack_rid(v);
                                    __atomic_fetch_add(&raw_post_cnt[rid], 1u, __ATOMIC_RELAXED);
                                    __atomic_fetch_add(&kept_post_cnt[rid], 1u, __ATOMIC_RELAXED);
                                    if (occ >= kMinLowCopyOcc) __atomic_fetch_add(&low_copy_post_cnt[rid], 1u, __ATOMIC_RELAXED);
                                }
                            } else {
                                thinned.clear();
                                for (size_t k = i; k < j; ++k) {
                                    const uint64_t v = sorted_buf[k].val;
                                    thinned.push_back(v);
                                    __atomic_fetch_add(&raw_post_cnt[unpack_rid(v)], 1u, __ATOMIC_RELAXED);
                                }
                                auto by_len_desc = [&](uint64_t a, uint64_t c) noexcept {
                                    const uint32_t la = store.meta[unpack_rid(a)].len, lc = store.meta[unpack_rid(c)].len;
                                    return la != lc ? la > lc : a < c;
                                };
                                const auto rest = thinned.begin() + (ptrdiff_t)keep_lim;
                                std::nth_element(thinned.begin(), rest, thinned.end(), by_len_desc);
                                std::sort(thinned.begin(), rest, by_len_desc);
                                std::sort(rest, thinned.end());
                                for (size_t k = 0; k < thinned.size(); ++k) {
                                    postings.write_at(p_out++, thinned[k]);
                                    if (k < keep_lim) __atomic_fetch_add(&kept_post_cnt[unpack_rid(thinned[k])], 1u, __ATOMIC_RELAXED);
                                }
                            }
                            const uint32_t sb = sub_of_hash(mix_key128(sorted_buf[i].key));
                            shard_sub_off[s][sb + 1]++; // disjoint across `b` because `b = sb >> (N_SUB_BITS - 8)`!
                            sk[k_out++] = {sorted_buf[i].key, beg, (uint32_t)occ, (uint32_t)std::min<uint64_t>(occ, 0xFFFFFFFFULL)};
                        }
                        i = j;
                    }
                }
            }
            for (size_t b = 0; b < N_SUB; ++b) {
                shard_sub_off[s][b + 1] += shard_sub_off[s][b];
            }
            total_kept_keys += sk.size();
            sorted_buf.clear();
        }
        std::vector<RawRec>().swap(buf);
        std::vector<RawRec>().swap(sorted_buf);
        postings.shrink_to_fit();
        carina::trim_heap();
        cleanup_shards();
        total_kept_postings = (uint64_t)postings.size();
        read_thinned.assign(store.size(), 0u);
        for (size_t r = 0; r < store.size(); ++r) {
            if (raw_post_cnt[r] > 0u && low_copy_post_cnt[r] * kLowCopyFracDen < raw_post_cnt[r] && kept_post_cnt[r] * 2ULL < raw_post_cnt[r]) read_thinned[r] = 1u;
        }
        return true;
    }

    // Build occurrence-aware index over assembled contig HPC sequences (for polishing).
    // Replaces the legacy hard max_occ_contig = 64 cutoff with PSV-prioritized minimizers
    // and generous spectrum-scaled repeat retention so centromeric contigs stay indexed.
    static const std::string& bases_of(const std::string& s) noexcept { return s; }
    static const std::string& bases_of(const carina::RLESeq& r) noexcept { return r.bases; }

    template<typename Sequence = std::string>
    bool build_from_contigs(
        const std::vector<Sequence>& c_rle_bases,
        int k_seed,
        int w_seed,
        int n_threads
    ) {
        (void)n_threads;
        clear();
        K = k_seed;
        W = w_seed;
        min_tier0 = 1u; // contigs are assembled consensus; unique 1x PSVs have occ == 1
        total_raw_seeds = 0;
        total_kept_postings = 0;
        total_kept_keys = 0;
        read_thinned.clear();

        uint64_t tot_c_rle = 0;
        for (const auto& s : c_rle_bases) tot_c_rle += bases_of(s).size();
        if (tot_c_rle < (uint64_t)K) return true;

        const uint64_t stride = choose_sketch_stride(K, W, tot_c_rle);
        sketch_mask = stride - 1ULL;
        cms.init_for_events(tot_c_rle / std::max<uint64_t>(1ULL, stride), (size_t)2ULL << 30);

        // Long contigs are read in pieces. A piece holds the windows that start in it: every window lies in one piece.
        struct Piece { uint32_t cid; int64_t beg, end; };
        std::vector<Piece> pieces;
        constexpr int64_t kPiece = 1 << 20;
        for (uint32_t cid = 0; cid < (uint32_t)c_rle_bases.size(); ++cid) {
            const int64_t n_km = (int64_t)bases_of(c_rle_bases[cid]).size() - K + 1, n_win = std::max<int64_t>(1, n_km - W + 1);
            for (int64_t beg = 0; n_km > 0 && beg < n_win; beg += kPiece) pieces.push_back({cid, beg, std::min(n_win, beg + kPiece)});
        }
        #pragma omp parallel num_threads(n_threads)
        {
            #pragma omp for schedule(dynamic, 1)
            for (size_t p = 0; p < pieces.size(); ++p) {
                const auto& seq = bases_of(c_rle_bases[pieces[p].cid]);
                const bool last = p + 1 == pieces.size() || pieces[p + 1].cid != pieces[p].cid;
                const int64_t n = last ? (int64_t)seq.size() : pieces[p].end + K - 1; // every k-mer is counted once
                if (n - pieces[p].beg >= (int64_t)K) {
                    sampled_words_range(seq.data(), (uint32_t)pieces[p].beg, (uint32_t)(n - K + 1),
                                        [&](const Word& item) { cms.add(item.hash); });
                }
            }
        }

        // Diploid assembled contigs have med_occ in [1, 2]; keep tier 0 up to 4 copies
        // so 1x PSVs and 2n homozygous seeds beat every multi-copy repeat.
        med_occ = 2;
        tier0_max = 4u;
        soft_keep = 512ULL;
        ranks.freeze(cms, min_tier0, tier0_max, n_threads);
        cms.clear(); // release 256-512 MiB CMS before sh_recs allocation

        std::array<std::vector<RawRec>, N_SHARDS> sh_recs;
        std::array<std::mutex, N_SHARDS> sh_mtx;

        #pragma omp parallel num_threads(n_threads)
        {
            std::vector<HpcMin> mins;
            std::array<std::vector<RawRec>, N_SHARDS> loc;
            #pragma omp for schedule(dynamic, 1)
            for (size_t p = 0; p < pieces.size(); ++p) {
                const auto& [cid, beg, end] = pieces[p];
                extract_minimizers(bases_of(c_rle_bases[cid]).substr((size_t)beg, (size_t)(end - beg + W + K - 2)), mins);
                for (const auto& m : mins) {
                    int s = shard_of_hash(m.hash);
                    loc[s].push_back({m.key, pack_val(cid, m.ori, (uint32_t)beg + m.pos)});
                }
            }
            for (int s = 0; s < N_SHARDS; ++s) {
                if (loc[s].empty()) continue;
                std::lock_guard<std::mutex> lk(sh_mtx[s]);
                sh_recs[s].insert(sh_recs[s].end(), loc[s].begin(), loc[s].end());
            }
        }

        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (int s = 0; s < N_SHARDS; ++s) {
            std::sort(sh_recs[s].begin(), sh_recs[s].end(), [](const RawRec& a, const RawRec& c) {
                uint32_t sa = sub_of_hash(mix_key128(a.key));
                uint32_t sc = sub_of_hash(mix_key128(c.key));
                if (sa != sc) return sa < sc;
                if (a.key != c.key) return a.key < c.key;
                return a.val < c.val;
            });
            // the last window of a piece and the first one of the next may name the same seed
            sh_recs[s].erase(std::unique(sh_recs[s].begin(), sh_recs[s].end(), [](const RawRec& a, const RawRec& c) { return a.val == c.val; }), sh_recs[s].end());
        }
        for (int s = 0; s < N_SHARDS; ++s) total_raw_seeds += sh_recs[s].size();

        size_t longest = 0;
        for (const auto& s : c_rle_bases) longest = std::max(longest, bases_of(s).size());
        std::array<size_t, N_SHARDS + 1> sh_k_cnt{}, sh_p_off{};
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (int s = 0; s < N_SHARDS; ++s) {
            const auto& rv = sh_recs[s];
            size_t nk = 0, np = 0;
            for (size_t i = 0; i < rv.size(); ) {
                size_t j = i + 1;
                while (j < rv.size() && rv[j].key == rv[i].key) ++j;
                ++nk;
                np += (size_t)std::min<uint64_t>(j - i, soft_keep);
                i = j;
            }
            sh_k_cnt[(size_t)s] = nk;
            sh_p_off[(size_t)s + 1] = np;
        }
        for (int s = 0; s < N_SHARDS; ++s) {
            total_kept_keys += sh_k_cnt[(size_t)s];
            sh_p_off[(size_t)s + 1] += sh_p_off[(size_t)s];
        }
        postings.reserve(sh_p_off[N_SHARDS], c_rle_bases.size(), longest);
        postings.resize_to(sh_p_off[N_SHARDS]);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (int s = 0; s < N_SHARDS; ++s) {
            shard_sub_off[s].assign(N_SUB + 1, 0u);
            const auto& rv = sh_recs[s];
            auto& sk = shard_keys[s];
            sk.reserve(sh_k_cnt[(size_t)s]);
            size_t p_out = sh_p_off[(size_t)s];
            for (size_t i = 0; i < rv.size(); ) {
                size_t j = i + 1;
                while (j < rv.size() && rv[j].key == rv[i].key) ++j;
                const uint64_t occ = j - i;
                const uint64_t keep_lim = soft_keep;
                const uint64_t beg = (uint64_t)p_out;
                if (occ <= keep_lim) {
                    for (size_t k = i; k < j; ++k) postings.write_at(p_out++, rv[k].val);
                } else {
                    for (uint64_t t = 0; t < keep_lim; ++t) {
                        size_t idx_k = i + (size_t)((t * occ) / keep_lim);
                        postings.write_at(p_out++, rv[idx_k].val);
                    }
                }
                const uint32_t kept = (uint32_t)((uint64_t)p_out - beg);
                const uint32_t sb = sub_of_hash(mix_key128(rv[i].key));
                shard_sub_off[s][sb + 1]++;
                sk.push_back({rv[i].key, beg, kept, (uint32_t)std::min<uint64_t>(occ, 0xFFFFFFFFULL)});
                i = j;
            }
            for (size_t b = 0; b < N_SUB; ++b) shard_sub_off[s][b + 1] += shard_sub_off[s][b];
            std::vector<RawRec>().swap(sh_recs[s]);
        }
        total_kept_postings = (uint64_t)postings.size();
        return true;
    }

    inline void prefetch_span(uint64_t h) const noexcept {
#if defined(__GNUC__) || defined(__clang__)
        const int s = shard_of_hash(h);
        if (!shard_sub_off[s].empty()) __builtin_prefetch(&shard_sub_off[s][sub_of_hash(h)], 0, 1);
#else
        (void)h;
#endif
    }

    inline const KeyEntry* find_span(const Key128& key, uint64_t h) const noexcept {
        const int s = shard_of_hash(h);
        const auto& sk = shard_keys[s];
        if (sk.empty()) return nullptr;
        const uint32_t sb = sub_of_hash(h);
        size_t lo = shard_sub_off[s][sb];
        size_t hi = shard_sub_off[s][sb + 1];
        while (lo < hi) {
            size_t mid = lo + ((hi - lo) >> 1);
            if (sk[mid].key < key) lo = mid + 1;
            else hi = mid;
        }
        if (lo < shard_sub_off[s][sb + 1] && sk[lo].key == key) return &sk[lo];
        return nullptr;
    }
};

} // namespace carina::v10
