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

    void freeze(detail::BlockedCbf2& count, unsigned unconfirmed, [[maybe_unused]] int n_threads) {
        block_mask = count.block_mask;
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

inline ReadSupport count_read_kmers(const carina_ext::PackedReadStore& reads, uint64_t assembled_bp, double err_rate, [[maybe_unused]] int n_threads) {
    constexpr int kK = 31;
    constexpr uint64_t kMask = (1ULL << 62) - 1ULL;
    constexpr size_t kMaxBytes = (size_t)8ULL << 30; // memory ceiling for multi-gigabase genomes
    detail::BlockedCbf2 count;
    // At coverage h a true 31-mer is seen once with probability h e^-h, an erroneous one h (1 - e^-(31 err)) times per
    // locus. Once is no confirmation when the second is 16 times likelier than the first.
    const double h = (double)reads.total_raw_bases / (double)std::max<uint64_t>(1ULL, assembled_bp);
    const double p_err = 1.0 - std::exp(-(double)kK * std::clamp(err_rate, 1e-5, 0.25));
    const uint8_t unconfirmed = (std::exp(-h) * 16.0 < p_err) ? 1u : 0u;
    count.init(std::min<size_t>(kMaxBytes, (size_t)(reads.total_raw_bases / 4ULL)));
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
        std::string seq;
        #pragma omp for schedule(dynamic)
        for (size_t b = 0; b < pages.size(); ++b) for (uint32_t rid : pages[b]) {
            reads.decode_seq(rid, seq);
            uint64_t kf = 0, kr = 0;
            int run = 0;
            for (const char c : seq) {
                if (c == 'N' || c == 'n') { run = 0; continue; }
                const uint64_t b = (uint64_t)carina::base2code(c) & 3ULL;
                kf = ((kf << 2) | b) & kMask;
                kr = (kr >> 2) | ((3ULL - b) << 60);
                if (++run >= kK) {
                    const uint64_t hash = detail::mix64_pol(std::min(kf, kr));
#if defined(__GNUC__) || defined(__clang__)
                    constexpr size_t width = detail::BlockedCbf2::kWordsPerBlock;
                    const auto* first = count.words.data() + (hash & count.block_mask) * width;
                    // The block need not start on a cache-line boundary.
                    __builtin_prefetch(first, 1);
                    __builtin_prefetch(first + width - 1, 1);
#endif
                    pending[used++] = hash;
                    if (used == batch) flush();
                }
            }
        }
        flush();
    }
    reads.release_page_cache();
    ReadSupport s;
    s.freeze(count, unconfirmed, n_threads);
    return s;
}

} // namespace carina::v10
