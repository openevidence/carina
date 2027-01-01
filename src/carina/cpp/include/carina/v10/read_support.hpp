#pragma once

#include "carina/common.hpp"
#include "carina/carina_ext_store.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace carina::v10 {

namespace detail {

// SplitMix64 finalizer for 62-bit canonical raw-base 31-mers.
static inline uint64_t mix64_pol(uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Deterministic 2-bit saturating blocked counting Bloom filter (256 counters per
// 64-byte cache line, 3 distinct probes within one cache line). Saturating CAS is
// commutative and associative, guaranteeing bit-exact results across thread counts
// and input read permutations.
class BlockedCbf2 {
public:
    static constexpr size_t kWordsPerBlock = 8; // 8 * 8 bytes = 64-byte cache line (256 2-bit slots)
    static constexpr unsigned kSlotsPerBlock = 256u; // 2-bit counters per cache line
    std::vector<uint64_t> words;
    size_t n_blocks = 0;
    size_t block_mask = 0;

    void clear() {
        std::vector<uint64_t>().swap(words);
        n_blocks = 0;
        block_mask = 0;
    }

    void init(size_t target_bytes) {
        constexpr size_t kMinBlocks = 16384; // 1 MiB minimum filter size
        const size_t want = std::max(kMinBlocks, target_bytes / (kWordsPerBlock * sizeof(uint64_t)));
        size_t nb = kMinBlocks;
        while (nb < want) nb <<= 1;
        n_blocks = nb;
        block_mask = nb - 1;
        words.assign(nb * kWordsPerBlock, 0ULL);
    }

    static inline void sat_inc_2bit(uint64_t* w, unsigned slot) noexcept {
        const unsigned shift = (slot & 31u) * 2u;
        const uint64_t mask = 3ULL << shift;
        uint64_t cur = __atomic_load_n(w, __ATOMIC_RELAXED);
        while (true) {
            const uint64_t v = (cur & mask) >> shift;
            if (v >= 3ULL) return;
            const uint64_t nxt = (cur & ~mask) | ((v + 1ULL) << shift);
            if (__atomic_compare_exchange_n(w, &cur, nxt, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) return;
        }
    }

    static inline void slots(uint64_t h, unsigned& s0, unsigned& s1, unsigned& s2) noexcept {
        s0 = (unsigned)((h >> 28) & 255u);
        s1 = (s0 + 1u + (unsigned)((h >> 36) % (kSlotsPerBlock - 1u))) & 255u;
        s2 = (s0 + 1u + (unsigned)((h >> 45) % (kSlotsPerBlock - 2u))) & 255u;
        if (s2 == s1) s2 = (s2 + 1u) & 255u;
        if (s2 == s0) s2 = (s2 + 1u) & 255u;
    }

    inline void probe_slots(uint64_t h, size_t& base, unsigned& s0, unsigned& s1, unsigned& s2) const noexcept {
        base = (size_t)(h & block_mask) * kWordsPerBlock;
        slots(h, s0, s1, s2);
    }

    inline void add(uint64_t h) noexcept {
        size_t base = 0; unsigned s0 = 0, s1 = 0, s2 = 0;
        probe_slots(h, base, s0, s1, s2);
        sat_inc_2bit(&words[base + (s0 >> 5)], s0);
        sat_inc_2bit(&words[base + (s1 >> 5)], s1);
        sat_inc_2bit(&words[base + (s2 >> 5)], s2);
    }

    inline uint8_t query(uint64_t h) const noexcept {
        size_t base = 0; unsigned s0 = 0, s1 = 0, s2 = 0;
        probe_slots(h, base, s0, s1, s2);
        const uint8_t c0 = (uint8_t)((words[base + (s0 >> 5)] >> ((s0 & 31u) * 2u)) & 3ULL);
        const uint8_t c1 = (uint8_t)((words[base + (s1 >> 5)] >> ((s1 & 31u) * 2u)) & 3ULL);
        const uint8_t c2 = (uint8_t)((words[base + (s2 >> 5)] >> ((s2 & 31u) * 2u)) & 3ULL);
        return std::min(c0, std::min(c1, c2));
    }
};

} // namespace detail

// The only question after counting is min(c0, c1, c2) > unconfirmed.
// Threshold each slot once. Its three bits give the exact same decision,
// including collisions and saturation, in half the space.
struct ReadSupport {
    std::vector<uint64_t> bits;
    size_t block_mask = 0;
    unsigned not_enough = 0; // a word that so many reads have is not confirmed
    double by_chance = 0.0;  // how likely it is that a word is not although it is right

    // `depth`: reads over a place. `right`: how many of their words are.
    void expect(double depth, double right) {
        const double seen = depth * right;
        by_chance = std::exp(-seen) * (not_enough > 0u ? 1.0 + seen : 1.0);
    }

    void freeze(detail::BlockedCbf2& count, unsigned unconfirmed, [[maybe_unused]] int n_threads) {
        block_mask = count.block_mask;
        not_enough = unconfirmed;
        bits.resize(count.words.size() / 2);
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (size_t i = 0; i < bits.size(); ++i) {
            uint64_t mask = 0;
            for (unsigned j = 0; j < 2; ++j) {
                const uint64_t x = count.words[2 * i + j];
                for (unsigned k = 0; k < 32; ++k)
                    mask |= uint64_t(((x >> (2 * k)) & 3u) > unconfirmed) << (32 * j + k);
            }
            bits[i] = mask;
        }
        count.clear();
    }

    bool confirmed(uint64_t h) const noexcept {
        unsigned a, b, c;
        detail::BlockedCbf2::slots(h, a, b, c);
        const size_t base = (h & block_mask) * (detail::BlockedCbf2::kWordsPerBlock / 2);
        const auto bit = [&](unsigned j) { return bits[base + j / 64] >> (j % 64); };
        return (bit(a) & bit(b) & bit(c) & 1u) != 0;
    }
};

// How many of the words of the reads are right, that is stand in the contigs as well? Asked is a sample of either. It is not told by the rate
// at which reads differ in runs, for they err in the lengths of runs too.
template <typename ContigT>
inline double right_words(const std::vector<ContigT>& contigs, const std::vector<const carina_ext::PackedReadStore*>& stores, [[maybe_unused]] int n_threads) {
    constexpr int kK = 31;
    constexpr uint64_t kMask = (1ULL << (2 * kK)) - 1ULL;
    constexpr uint64_t kMostWords = 1ULL << 22; // of the contigs
    constexpr size_t kReads = 4096;             // of every kind
    uint64_t total = 0, sample = 0;
    for (const auto& c : contigs) total += c.seq.size();
    while (total / (sample + 1ULL) > kMostWords) sample = 2ULL * sample + 1ULL;
    auto each_word = [&](const std::string& s, const auto& visit) {
        uint64_t kf = 0, kr = 0;
        for (size_t i = 0; i < s.size(); ++i) {
            const uint64_t b = (uint64_t)carina::base2code(s[i]) & 3ULL;
            kf = ((kf << 2) | b) & kMask;
            kr = (kr >> 2) | ((3ULL - b) << (2 * kK - 2));
            if (i + 1 < (size_t)kK) continue;
            const uint64_t h = detail::mix64_pol(std::min(kf, kr));
            if ((h & sample) == 0ULL) visit(h);
        }
    };
    std::vector<uint64_t> there;
    #pragma omp parallel num_threads(n_threads)
    {
        std::vector<uint64_t> own;
        #pragma omp for schedule(dynamic, 1) nowait
        for (size_t c = 0; c < contigs.size(); ++c) each_word(contigs[c].seq, [&](uint64_t h) { own.push_back(h); });
        #pragma omp critical
        there.insert(there.end(), own.begin(), own.end());
    }
    std::sort(there.begin(), there.end());
    uint64_t asked = 0, right = 0;
    for (const auto* reads : stores) {
        const size_t step = std::max<size_t>(1, reads->size() / kReads);
        #pragma omp parallel num_threads(n_threads) reduction(+:asked, right)
        {
            std::string s;
            #pragma omp for schedule(dynamic, 16)
            for (size_t r = 0; r < reads->size(); r += step) {
                reads->decode_seq((uint32_t)r, s);
                each_word(s, [&](uint64_t h) { ++asked; right += std::binary_search(there.begin(), there.end(), h); });
            }
        }
    }
    return (double)(right + 1) / (double)(asked + 2);
}

inline ReadSupport count_read_kmers(const std::vector<const carina_ext::PackedReadStore*>& stores, uint64_t assembled_bp, double err_rate, [[maybe_unused]] int n_threads) {
    constexpr int kK = 31;
    constexpr uint64_t kMask = (1ULL << 62) - 1ULL;
    constexpr size_t kMaxBytes = (size_t)8ULL << 30; // memory ceiling for multi-gigabase genomes
    detail::BlockedCbf2 count;
    // At coverage h a true 31-mer is seen once with probability h e^-h, an erroneous one h (1 - e^-(31 err)) times per
    // locus. Once is no confirmation when the second is 16 times likelier than the first.
    uint64_t bases = 0;
    for (const auto* reads : stores) bases += reads->total_raw_bases;
    const double h = (double)bases / (double)std::max<uint64_t>(1ULL, assembled_bp);
    const double p_err = 1.0 - std::exp(-(double)kK * std::clamp(err_rate, 1e-5, 0.25));
    const uint8_t unconfirmed = (std::exp(-h) * 16.0 < p_err) ? 1u : 0u;
    count.init(std::min<size_t>(kMaxBytes, (size_t)(bases / 4ULL)));
    for (const auto* store : stores) {
    const carina_ext::PackedReadStore& reads = *store;
    const carina_ext::ReadWindows pages(reads, 128);
    #pragma omp parallel num_threads(n_threads)
    {
        // Overlap independent cache misses. Flush in read order, retaining
        // every hash, including the partial batch at the end of this thread.
        constexpr size_t batch = 64; // 512 bytes of thread-local staging
        uint64_t pending[batch];
        size_t used = 0;
        auto flush = [&] {
            for (size_t i = 0; i < used; ++i) count.add(pending[i]);
            used = 0;
        };
        std::vector<uint8_t> raw_2b;
        auto push_kmer = [&](uint64_t hash) {
#if defined(__GNUC__) || defined(__clang__)
            constexpr size_t width = detail::BlockedCbf2::kWordsPerBlock;
            const auto* first = count.words.data() + (hash & count.block_mask) * width;
            __builtin_prefetch(first, 1);
            __builtin_prefetch(first + width - 1, 1);
#endif
            pending[used++] = hash;
            if (used == batch) flush();
        };
        #pragma omp for schedule(dynamic)
        for (size_t b = 0; b < pages.size(); ++b) for (uint32_t rid : pages[b]) {
            const uint32_t len = reads.meta[rid].len;
            const uint8_t* p = reads.raw_2bit_ptr(rid, raw_2b);
            if (!p || (int)len < kK) continue;
            uint64_t kf = 0, kr = 0;
            uint32_t pos = 0;
            for (; pos < (uint32_t)(kK - 1); ++pos) {
                const uint64_t bc = (uint64_t)((p[pos >> 2] >> ((pos & 3u) << 1)) & 3u);
                kf = ((kf << 2) | bc) & kMask;
                kr = (kr >> 2) | ((3ULL - bc) << 60);
            }
#if defined(__AVX2__) && (defined(__GNUC__) || defined(__clang__))
            using V4 = uint64_t __attribute__((vector_size(32)));
            for (; pos + 8u <= len; pos += 4u) {
                uint16_t w16 = 0;
                std::memcpy(&w16, p + (pos >> 2), 2);
                w16 >>= ((pos & 3u) << 1);
                const uint64_t c0 = w16 & 3u, c1 = (w16 >> 2) & 3u, c2 = (w16 >> 4) & 3u, c3 = (w16 >> 6) & 3u;
                const uint64_t f0 = ((kf << 2) | c0) & kMask;
                const uint64_t r0 = (kr >> 2) | ((3ULL - c0) << 60);
                const uint64_t f1 = ((f0 << 2) | c1) & kMask;
                const uint64_t r1 = (r0 >> 2) | ((3ULL - c1) << 60);
                const uint64_t f2 = ((f1 << 2) | c2) & kMask;
                const uint64_t r2 = (r1 >> 2) | ((3ULL - c2) << 60);
                const uint64_t f3 = ((f2 << 2) | c3) & kMask;
                const uint64_t r3 = (r2 >> 2) | ((3ULL - c3) << 60);
                kf = f3; kr = r3;
                V4 x = {f0 < r0 ? f0 : r0, f1 < r1 ? f1 : r1, f2 < r2 ? f2 : r2, f3 < r3 ? f3 : r3};
                x += 0x9e3779b97f4a7c15ULL;
                x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
                x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
                const V4 hv = x ^ (x >> 31);
                push_kmer(hv[0]); push_kmer(hv[1]); push_kmer(hv[2]); push_kmer(hv[3]);
            }
#endif
            for (; pos < len; ++pos) {
                const uint64_t bc = (uint64_t)((p[pos >> 2] >> ((pos & 3u) << 1)) & 3u);
                kf = ((kf << 2) | bc) & kMask;
                kr = (kr >> 2) | ((3ULL - bc) << 60);
                push_kmer(detail::mix64_pol(std::min(kf, kr)));
            }
        }
        flush();
    }
    reads.release_page_cache();
    }
    ReadSupport s;
    s.freeze(count, unconfirmed, n_threads);
    return s;
}

} // namespace carina::v10
