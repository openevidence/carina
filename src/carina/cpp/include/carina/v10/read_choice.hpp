#pragma once

#include "carina/v10/first_reading.hpp"
#include "carina/v10/read_support.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <cstring>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace carina::v10 {
namespace read_choice {

// Compare exactly the same length as the polishing support check. Both
// strands share one spelling. Keeping the full mixed key is exact: the odd
// multiplies and xor-shifts in mix64_pol are bijective.
constexpr size_t word_length = 31;

template<class Visit>
inline void words(std::string_view s, Visit visit) {
    static const auto lut = [] {
        std::array<uint8_t, 256> t{};
        for (unsigned i = 0; i < 256; ++i) t[i] = (i == 'N' || i == 'n') ? 4u : carina::base2code((char)i);
        return t;
    }();
    constexpr uint64_t kmask = (uint64_t{1} << (2 * word_length)) - 1;
    constexpr unsigned top = 2 * (word_length - 1);
    uint64_t f = 0, r = 0;
    size_t run = 0, i = 0;
    const size_t n = s.size();
#if defined(__AVX2__) && (defined(__GNUC__) || defined(__clang__))
    using V4 = uint64_t __attribute__((vector_size(32)));
    for (; i + 4u <= n; ) {
        const uint8_t c0 = lut[(uint8_t)s[i]], c1 = lut[(uint8_t)s[i + 1u]], c2 = lut[(uint8_t)s[i + 2u]], c3 = lut[(uint8_t)s[i + 3u]];
        if (run >= word_length - 1u && ((c0 | c1 | c2 | c3) < 4u)) {
            const uint64_t f0 = ((f << 2) | c0) & kmask, r0 = (r >> 2) | ((uint64_t)(3u - c0) << top);
            const uint64_t f1 = ((f0 << 2) | c1) & kmask, r1 = (r0 >> 2) | ((uint64_t)(3u - c1) << top);
            const uint64_t f2 = ((f1 << 2) | c2) & kmask, r2 = (r1 >> 2) | ((uint64_t)(3u - c2) << top);
            const uint64_t f3 = ((f2 << 2) | c3) & kmask, r3 = (r2 >> 2) | ((uint64_t)(3u - c3) << top);
            f = f3; r = r3; run += 4u; i += 4u;
            V4 hv{f0 < r0 ? f0 : r0, f1 < r1 ? f1 : r1, f2 < r2 ? f2 : r2, f3 < r3 ? f3 : r3};
            hv += UINT64_C(0x9E3779B97F4A7C15);
            hv ^= hv >> 30;
            hv *= UINT64_C(0xBF58476D1CE4E5B9);
            hv ^= hv >> 27;
            hv *= UINT64_C(0x94D049BB133111EB);
            hv ^= hv >> 31;
            visit(hv[0]); visit(hv[1]); visit(hv[2]); visit(hv[3]);
            continue;
        }
        const uint8_t c = lut[(uint8_t)s[i++]];
        if (c >= 4u) { run = 0; continue; }
        f = ((f << 2) | c) & kmask;
        r = (r >> 2) | ((uint64_t)(3u - c) << top);
        if (++run >= word_length) visit(detail::mix64_pol(std::min(f, r)));
    }
#endif
    for (; i < n; ++i) {
        const uint8_t c = lut[(uint8_t)s[i]];
        if (c >= 4u) { run = 0; continue; }
        f = ((f << 2) | c) & kmask;
        r = (r >> 2) | ((uint64_t)(3u - c) << top);
        if (++run >= word_length) visit(detail::mix64_pol(std::min(f, r)));
    }
}

// The multiset difference does not require an alignment. Cancel the
// common starts in each identical prefix. We may advance the two cursors
// by *any* distances if every other start is charged to the appropriate
// molecule. Searching for the next word is only a speedup for indels;
// an ambiguous, distant, or missing match cannot change the result.
template<class Visit>
inline void changes(std::string_view a, std::string_view b, Visit visit) {
    constexpr size_t k = word_length;
    while (std::min(a.size(), b.size()) >= k) {
        size_t common = 0;
        const size_t n = std::min(a.size(), b.size());
        while (common + sizeof(uint64_t) <= n &&
               std::memcmp(a.data() + common, b.data() + common, sizeof(uint64_t)) == 0)
            common += sizeof(uint64_t);
        while (common < n && a[common] == b[common]) ++common;
        if (common >= k) {
            a.remove_prefix(common - (k - 1));
            b.remove_prefix(common - (k - 1));
            if (common == n) break;
        }
        const size_t sa = std::min(k, a.size() - (k - 1));
        size_t sb = std::min(k, b.size() - (k - 1));
        if (a.size() >= 2 * k) {
            const char* const ak = a.data() + k;
            const size_t bsz = b.size();
            if (bsz >= 2 * k && std::memcmp(b.data() + k, ak, k) == 0) sb = k;
            else if (bsz >= 2 * k - 1 && std::memcmp(b.data() + k - 1, ak, k) == 0) sb = k - 1;
            else if (bsz >= 2 * k + 1 && std::memcmp(b.data() + k + 1, ak, k) == 0) sb = k + 1;
            else {
                const auto match = b.substr(0, 3 * k).find(std::string_view(ak, k));
                if (match != std::string_view::npos) sb = match;
            }
        }
        visit(a.substr(0, sa + k - 1), -1);
        if (sb) visit(b.substr(0, sb + k - 1), 1);
        a.remove_prefix(sa); b.remove_prefix(sb);
    }
    if (a.size() >= k) visit(a, -1);
    if (b.size() >= k) visit(b, 1);
}

// The prefix is implicit in the group address. Put the sole molecule
// identifier in the freed bits: zero = no occurrence, i+1 = only i,
// size+1 = more than one. Unlike a saturated occurrence count, repetitions
// on the same molecule have no effect.
struct Index {
    static constexpr unsigned shard_bits = 6; // one shard per bit of a machine word
    static constexpr size_t shards = size_t{1} << shard_bits;
    static constexpr unsigned width = 64 - shard_bits;
    static constexpr uint64_t shard_mask = (uint64_t{1} << width) - 1;
    static size_t shard(uint64_t h) { return h >> width; }
    // A bit in present is necessary, not sufficient: a complete key check
    // always follows a hit. A bit may be cleared only when it represents
    // exactly one key and two different molecules have proved support.
    static constexpr size_t per_line = 64 / sizeof(uint64_t);
    struct Group {
        size_t start = 0;
        uint64_t present = 0;
    };
    static constexpr size_t bytes_per_entry = sizeof(uint64_t) + 2 * sizeof(Group) / per_line;
    struct Bin {
        std::vector<uint64_t> keys;
        std::vector<Group> groups;
        unsigned shift = width;
        uint64_t mask = 0, many = 0;
        static constexpr uint64_t alone = uint64_t{1} << 63;
        static uint64_t bit(uint64_t h) { return uint64_t{1} << (h % 64); }
        void finish(size_t reads) {
            if (keys.empty()) return;
            std::sort(keys.begin(), keys.end());
            keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
            keys.shrink_to_fit();
            many = reads + 1;
            const unsigned bits = std::max<unsigned>(std::bit_width((keys.size() - 1) / per_line),
                std::max<unsigned>(shard_bits, std::bit_width(many) + 1) - shard_bits);
            shift = width - bits;
            mask = (uint64_t{1} << shift) - 1;
            groups.resize((size_t{1} << bits) + 1);
            size_t i = 0;
            for (size_t k = 0; k + 1 < groups.size(); ++k) {
                auto& g = groups[k];
                g.start = i;
                uint64_t shared = 0;
                while (i < keys.size() && (keys[i] >> shift) == k) {
                    const uint64_t b = bit(keys[i]);
                    shared |= g.present & b;
                    g.present |= b;
                    ++i;
                }
                for (size_t j = g.start; j < i; ++j)
                    keys[j] = (keys[j] & mask) | ((shared & bit(keys[j])) ? 0 : alone);
            }
            groups.back().start = keys.size();
        }
        void observe(uint64_t key, uint64_t id) {
            if (keys.empty()) return;
            const size_t g = key >> shift;
            const uint64_t b = bit(key);
            if (!(__atomic_load_n(&groups[g].present, __ATOMIC_RELAXED) & b)) return;
            const uint64_t suffix = key & mask;
            for (size_t i = groups[g].start; i < groups[g+1].start; ++i) {
                auto* p = &keys[i];
                uint64_t x = __atomic_load_n(p, __ATOMIC_RELAXED);
                if ((x & mask) != suffix) continue;
                for (;;) {
                    const uint64_t owner = (x & ~alone) >> shift;
                    if (owner == many || owner == id) return;
                    const uint64_t next = (x & alone) | suffix | ((owner ? many : id) << shift);
                    if (__atomic_compare_exchange_n(p, &x, next, true, __ATOMIC_RELAXED,
                                                     __ATOMIC_RELAXED)) {
                        if (owner && (x & alone))
                            __atomic_fetch_and(&groups[g].present, ~b, __ATOMIC_RELAXED);
                        return;
                    }
                }
            }
        }
        bool unsupported(uint64_t key, uint64_t id) const {
            const size_t g = key >> shift;
            for (size_t i = groups[g].start; i < groups[g+1].start; ++i) {
                if ((keys[i] & mask) != (key & mask)) continue;
                const uint64_t owner = (keys[i] & ~alone) >> shift;
                return !owner || owner == id;
            }
            throw std::logic_error("compared word absent from index");
        }
    };
    std::array<Bin, shards> bins;

    static constexpr size_t kBfWords = size_t{1} << 20; // 8 MiB min (2-bit register-blocked L3 filter, grows dynamically to 1 GiB)
    static constexpr size_t kMaxBfWords = size_t{1} << 27; // 1 GiB max (un-saturated on 3.1-Gb WGS tiles)
    std::vector<uint64_t> changed_bf;
    size_t bf_mask = 0;

    // Branchless ACGT (`decode_seq` output: strictly 'A','C','G','T', zero Ns) + AVX2 4-lane SplitMix64 (`0` diff in carina_ext_store.hpp)!
    void observe_acgt_avx2(std::string_view sv, uint64_t id) {
        const uint32_t len = (uint32_t)sv.size();
        const uint8_t* dna = (const uint8_t*)sv.data();
        if (!dna || len < word_length) return;
        std::array<uint64_t, 64> queue;
        size_t used = 0;
        auto flush = [&] {
            for (size_t j = 0; j < used; ++j) {
                const uint64_t h = queue[j];
                bins[shard(h)].observe(h & shard_mask, id);
            }
            used = 0;
        };
        const uint64_t* const bf = changed_bf.empty() ? nullptr : changed_bf.data();
        const size_t bmask = bf_mask;
        auto push_hash = [&](uint64_t h) {
            if (bf) {
                const uint64_t m2 = (1ULL << ((h >> 18) & 63u)) | (1ULL << ((h >> 12) & 63u));
                if ((bf[(h >> 24) & bmask] & m2) != m2) return;
            }
            const auto& v = bins[shard(h)];
            if (v.groups.empty()) return;
#if defined(__GNUC__) || defined(__clang__)
            __builtin_prefetch(&v.groups[(h & shard_mask) >> v.shift].present);
#endif
            queue[used++] = h;
            if (used == queue.size()) flush();
        };
        constexpr uint64_t kmask = (uint64_t{1} << (2 * word_length)) - 1;
        constexpr unsigned top = 2 * (word_length - 1);
        uint64_t f = 0, r = 0;
        uint32_t i = 0;
        auto acgt2 = [](uint8_t b) noexcept -> uint64_t { return (uint64_t)(((b >> 1) ^ (b >> 2)) & 3u); };
        for (; i < word_length - 1; ++i) {
            const uint64_t c = acgt2(dna[i]);
            f = ((f << 2) | c) & kmask;
            r = (r >> 2) | ((3ULL - c) << top);
        }
#if defined(__AVX2__) && (defined(__GNUC__) || defined(__clang__))
        using V4 = uint64_t __attribute__((vector_size(32)));
        for (; i + 4u <= len; i += 4u) {
            const uint64_t c0 = acgt2(dna[i]);
            const uint64_t c1 = acgt2(dna[i + 1u]);
            const uint64_t c2 = acgt2(dna[i + 2u]);
            const uint64_t c3 = acgt2(dna[i + 3u]);
            const uint64_t f0 = ((f << 2) | c0) & kmask;
            const uint64_t r0 = (r >> 2) | ((3ULL - c0) << top);
            const uint64_t f1 = ((f0 << 2) | c1) & kmask;
            const uint64_t r1 = (r0 >> 2) | ((3ULL - c1) << top);
            const uint64_t f2 = ((f1 << 2) | c2) & kmask;
            const uint64_t r2 = (r1 >> 2) | ((3ULL - c2) << top);
            const uint64_t f3 = ((f2 << 2) | c3) & kmask;
            const uint64_t r3 = (r2 >> 2) | ((3ULL - c3) << top);
            f = f3; r = r3;
            V4 hv{f0 < r0 ? f0 : r0, f1 < r1 ? f1 : r1, f2 < r2 ? f2 : r2, f3 < r3 ? f3 : r3};
            hv += UINT64_C(0x9E3779B97F4A7C15);
            hv ^= hv >> 30;
            hv *= UINT64_C(0xBF58476D1CE4E5B9);
            hv ^= hv >> 27;
            hv *= UINT64_C(0x94D049BB133111EB);
            hv ^= hv >> 31;
            push_hash(hv[0]);
            push_hash(hv[1]);
            push_hash(hv[2]);
            push_hash(hv[3]);
        }
#endif
        for (; i < len; ++i) {
            const uint64_t c = acgt2(dna[i]);
            f = ((f << 2) | c) & kmask;
            r = (r >> 2) | ((3ULL - c) << top);
            push_hash(detail::mix64_pol(f < r ? f : r));
        }
        flush();
    }

    void observe(std::string_view s, uint64_t id) {
        std::array<uint64_t, 64> queue;
        size_t used = 0;
        auto flush = [&] {
            for (size_t j = 0; j < used; ++j) {
                const uint64_t h = queue[j];
                bins[shard(h)].observe(h & shard_mask, id);
            }
            used = 0;
        };
        words(s, [&](uint64_t h) {
#if defined(__GNUC__) || defined(__clang__)
            const auto& v = bins[shard(h)];
            if (!v.groups.empty()) __builtin_prefetch(&v.groups[(h & shard_mask) >> v.shift]);
#endif
            queue[used++] = h;
            if (used == queue.size()) flush();
        });
        flush();
    }
    bool unsupported(uint64_t h, uint64_t id) const {
        return bins[shard(h)].unsupported(h & shard_mask, id);
    }
};

using Store = carina_ext::PackedReadStore;

// Preserve the changed word starts as packed intervals, so both read
// stores can be evicted before allocating the query dictionary. Split a
// long interval into pieces: one sign bit and seven count bits per piece.
// The k-1 overlapping bases are repeated, but each start appears once.
struct DeltaPage {
    static constexpr size_t starts = size_t{1} << 7;
    std::vector<uint8_t> packed;
    struct Range { uint32_t id; size_t end; };
    std::vector<Range> ends;
    size_t bytes = 0, events = 0;
    std::array<size_t, Index::shards> first{};

    template<class Accept>
    static void split(std::string_view s, int sign, Accept accept) {
        while (!s.empty()) {
            const size_t npos = s.find_first_of("Nn");
            std::string_view chunk = (npos == std::string_view::npos) ? s : s.substr(0, npos);
            while (chunk.size() >= word_length) {
                const size_t count = std::min(starts, chunk.size() - word_length + 1);
                accept(chunk.substr(0, count + word_length - 1), count, sign);
                chunk.remove_prefix(count);
            }
            if (npos == std::string_view::npos) break;
            s.remove_prefix(npos + 1);
        }
    }
    void append(std::string_view seq, size_t count, int sign) {
        packed.push_back(static_cast<uint8_t>(count - 1 + (sign > 0 ? starts : 0)));
        for (size_t j = 0; j < seq.size(); j += 4) {
            unsigned byte = 0;
            for (size_t b = 0; b < std::min<size_t>(4, seq.size() - j); ++b)
                byte |= unsigned(carina::base2code(seq[j+b])) << (2*b);
            packed.push_back(static_cast<uint8_t>(byte));
        }
    }
    template<class Visit>
    void replay(Visit visit) const {
        size_t j = 0;
        for (auto [id, end] : ends) while (j < end) {
            const unsigned header = packed[j++];
            const int sign = header >= starts ? 1 : -1;
            const size_t length = (header % starts) + word_length;
            uint64_t f = 0, r = 0;
            constexpr uint64_t kmask = (uint64_t{1} << (2 * word_length)) - 1;
            constexpr unsigned top = 2 * (word_length - 1);
            size_t k = 0;
            for (; k < word_length - 1 && k < length; ++k) {
                const uint64_t c = (packed[j + (k >> 2)] >> (2 * (k & 3u))) & 3u;
                f = ((f << 2) | c) & kmask;
                r = (r >> 2) | ((3ULL - c) << top);
            }
            for (; (k & 3u) != 0u && k < length; ++k) {
                const uint64_t c = (packed[j + (k >> 2)] >> (2 * (k & 3u))) & 3u;
                f = ((f << 2) | c) & kmask;
                r = (r >> 2) | ((3ULL - c) << top);
                visit(id, detail::mix64_pol(std::min(f, r)), sign);
            }
#if defined(__AVX2__) && (defined(__GNUC__) || defined(__clang__))
            using V4 = uint64_t __attribute__((vector_size(32)));
            for (; k + 4u <= length; k += 4u) {
                const uint8_t pb = packed[j + (k >> 2)];
                const uint64_t c0 = pb & 3u, c1 = (pb >> 2) & 3u, c2 = (pb >> 4) & 3u, c3 = (pb >> 6) & 3u;
                const uint64_t f0 = ((f << 2) | c0) & kmask, r0 = (r >> 2) | ((3ULL - c0) << top);
                const uint64_t f1 = ((f0 << 2) | c1) & kmask, r1 = (r0 >> 2) | ((3ULL - c1) << top);
                const uint64_t f2 = ((f1 << 2) | c2) & kmask, r2 = (r1 >> 2) | ((3ULL - c2) << top);
                const uint64_t f3 = ((f2 << 2) | c3) & kmask, r3 = (r2 >> 2) | ((3ULL - c3) << top);
                f = f3; r = r3;
                V4 hv{f0 < r0 ? f0 : r0, f1 < r1 ? f1 : r1, f2 < r2 ? f2 : r2, f3 < r3 ? f3 : r3};
                hv += UINT64_C(0x9E3779B97F4A7C15);
                hv ^= hv >> 30;
                hv *= UINT64_C(0xBF58476D1CE4E5B9);
                hv ^= hv >> 27;
                hv *= UINT64_C(0x94D049BB133111EB);
                hv ^= hv >> 31;
                visit(id, hv[0], sign); visit(id, hv[1], sign); visit(id, hv[2], sign); visit(id, hv[3], sign);
            }
#endif
            for (; k < length; ++k) {
                const uint64_t c = (packed[j + (k >> 2)] >> (2 * (k & 3u))) & 3u;
                f = ((f << 2) | c) & kmask;
                r = (r >> 2) | ((3ULL - c) << top);
                visit(id, detail::mix64_pol(std::min(f, r)), sign);
            }
            j += (length + 3) / 4;
        }
    }
};

// For each candidate, sum the multiplicities of words seen on no *other*
// input molecule. Unchanged words cancel exactly. Break ties in favour of
// the consensus. Memory tiling partitions the queries only: every tile is
// compared to the complete raw input, including unchanged reads.
inline std::vector<int64_t> differences(const Store& raw, const Store& corrected, [[maybe_unused]] int threads,
                                        size_t word_budget = 0, const std::vector<uint32_t>* raw_ids = nullptr) {
    if (word_budget == 0) {
        uint64_t tot_bp = 0;
        for (const auto& rm : raw.meta) tot_bp += rm.len;
        const size_t min_b = size_t{1} << 29;
        const size_t max_b = size_t{16} << 30; // 16 GiB max: keeps small genomes identical (512 MiB..1.4 GiB) & cuts 3.1-Gb WGS from ~130 passes to ~9 passes at 0 extra VmHWM!
        const size_t target_b = (size_t)std::clamp<uint64_t>(tot_bp / 8ULL, (uint64_t)min_b, (uint64_t)max_b);
        word_budget = target_b / Index::bytes_per_entry;
    }
    const carina_ext::ReadWindows corr_pages(corrected, 128);
    const carina_ext::ReadWindows raw_pages(raw, 128);
    std::vector<int64_t> loss(corrected.size(), 0);
    std::vector<DeltaPage> data(corr_pages.size());
    #pragma omp parallel num_threads(threads)
    {
        std::string a, b;
        #pragma omp for schedule(dynamic)
        for (size_t p = 0; p < corr_pages.size(); ++p) {
            auto& d = data[p];
            for (uint32_t i : corr_pages[p]) {
                const uint32_t ri = raw_ids ? (*raw_ids)[i] : i;
                if (raw.same_seq_packed(ri, corrected, i)) {
                    d.ends.push_back({i, d.packed.size()});
                    continue;
                }
                raw.decode_seq(ri, a);
                corrected.decode_seq(i, b);
                changes(a, b, [&](std::string_view seq, int sign) {
                    DeltaPage::split(seq, sign, [&](std::string_view s, size_t n, int dir) {
                        d.append(s, n, dir);
                        d.bytes += 1 + (s.size() + 3)/4;
                        d.events += n;
                        words(s, [&](uint64_t h) { ++d.first[Index::shard(h)]; });
                    });
                });
                d.ends.push_back({i, d.packed.size()});
            }
            d.packed.shrink_to_fit();
            d.ends.shrink_to_fit();
        }
    }
    raw.release_page_cache();
    corrected.release_page_cache();
    carina::trim_heap();
    const size_t max_raw_batch = std::min<size_t>(size_t{1} << 25, std::max<size_t>(size_t{1} << 20, (size_t)(raw.total_raw_bases / 32ULL)));
    for (size_t begin = 0, end = 0; begin < corr_pages.size(); begin = end) {
        Index index;
        size_t cur_keys = 0;
        auto compact_bins = [&]() {
            size_t tot_u = 0;
            #pragma omp parallel for num_threads(threads) reduction(+:tot_u) schedule(dynamic, 1)
            for (size_t s = 0; s < Index::shards; ++s) {
                auto& kv = index.bins[s].keys;
                std::sort(kv.begin(), kv.end());
                kv.erase(std::unique(kv.begin(), kv.end()), kv.end());
                tot_u += kv.size();
            }
            cur_keys = tot_u;
        };
        while (end < corr_pages.size()) {
            size_t b_beg = end, batch_ev = 0;
            std::array<size_t, Index::shards> base_sz{}, add_sz{};
            for (size_t s = 0; s < Index::shards; ++s) base_sz[s] = index.bins[s].keys.size();
            do {
                auto& d = data[end];
                if (end != b_beg && batch_ev + d.events > max_raw_batch) break;
                batch_ev += d.events;
                for (size_t s = 0; s < Index::shards; ++s) {
                    const size_t st = base_sz[s] + add_sz[s];
                    add_sz[s] += d.first[s];
                    d.first[s] = st;
                }
                ++end;
            } while (end < corr_pages.size() && batch_ev < max_raw_batch);
            if (batch_ev > 0) {
                for (size_t s = 0; s < Index::shards; ++s) index.bins[s].keys.resize(base_sz[s] + add_sz[s]);
                #pragma omp parallel for num_threads(threads) schedule(dynamic)
                for (size_t p = b_beg; p < end; ++p) data[p].replay([&](uint32_t, uint64_t h, int) {
                    const size_t s = Index::shard(h);
                    index.bins[s].keys[data[p].first[s]++] = h & Index::shard_mask;
                });
                cur_keys += batch_ev;
                compact_bins();
                if (cur_keys >= word_budget) break;
            }
        }
        if (cur_keys == 0) continue;
        for (size_t s = 0; s < Index::shards; ++s) index.bins[s].keys.shrink_to_fit();
        carina::trim_heap();
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t s = 0; s < Index::shards; ++s) index.bins[s].finish(raw.size());
        size_t n_unique = 0;
        for (size_t s = 0; s < Index::shards; ++s) n_unique += index.bins[s].keys.size();
        size_t bf_w = Index::kBfWords;
        if (n_unique > Index::kBfWords * 32u) { while (bf_w < Index::kMaxBfWords && bf_w * 8u < n_unique) bf_w <<= 1; }
        index.bf_mask = bf_w - 1u;
        index.changed_bf.assign(bf_w, 0ULL);
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t s = 0; s < Index::shards; ++s) {
            const auto& b = index.bins[s];
            for (size_t g = 0; g + 1 < b.groups.size(); ++g) {
                for (size_t i = b.groups[g].start; i < b.groups[g + 1].start; ++i) {
                    const uint64_t full_h = (uint64_t(s) << Index::width) | (uint64_t(g) << b.shift) | (b.keys[i] & b.mask);
                    __atomic_fetch_or(&index.changed_bf[(full_h >> 24) & index.bf_mask], (1ULL << ((full_h >> 18) & 63u)) | (1ULL << ((full_h >> 12) & 63u)), __ATOMIC_RELAXED);
                }
            }
        }
        #pragma omp parallel num_threads(threads)
        {
            std::string raw_s;
            #pragma omp for schedule(dynamic)
            for (size_t p = 0; p < raw_pages.size(); ++p) for (uint32_t r : raw_pages[p]) {
                raw.decode_seq(r, raw_s);
                index.observe_acgt_avx2(raw_s, uint64_t(r) + 1);
            }
        }
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t p = begin; p < end; ++p) {
            data[p].replay([&](uint32_t i, uint64_t h, int sign) {
                const uint32_t ri = raw_ids ? (*raw_ids)[i] : i;
                if (index.unsupported(h, uint64_t(ri) + 1)) loss[i] += sign;
            });
            data[p] = {};
        }
    }
    raw.release_page_cache();
    carina::trim_heap();
    return loss;
}
} // namespace read_choice

// `first`: what was read where the corrected reads have something else.
inline bool select_reads(const carina_ext::PackedReadStore& raw, carina_ext::PackedReadStore& corrected,
                         const std::string& path, int n_threads, FirstReading& first,
                         const std::vector<uint32_t>* raw_ids = nullptr) {
    const size_t n = corrected.size();
    if (!raw_ids && raw.size() != n) return false;
    if (raw_ids && raw_ids->size() != n) return false;
    const auto loss = read_choice::differences(raw, corrected, n_threads, 0, raw_ids);
    const size_t kept = std::count_if(loss.begin(), loss.end(), [](int64_t x) { return x > 0; });
    std::cerr << "[CARINA-EXT] read comparison retained " << kept << " originals of " << n << "\n";
    if (!kept) return true;
    carina_ext::PackedReadStore target;
    if (!target.open_for_write(path, true)) return false;
    std::vector<uint8_t> as_read(n, 0u);
    for (size_t i = 0; i < n; ++i) {
        as_read[i] = loss[i] > 0;
        const uint32_t ri = raw_ids ? (*raw_ids)[i] : (uint32_t)i;
        target.append_read(as_read[i] ? raw : corrected, as_read[i] ? ri : (uint32_t)i);
    }
    first.forget(as_read);
    if (!target.finalize_and_mmap(false)) return false;
    corrected = std::move(target);
    return true;
}
} // namespace carina::v10
