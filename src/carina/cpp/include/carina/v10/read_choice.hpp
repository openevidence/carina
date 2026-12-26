#pragma once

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
    uint64_t f = 0, r = 0;
    size_t run = 0;
    for (char ch : s) {
        if (ch == 'N' || ch == 'n') { run = 0; continue; }
        const uint64_t c = carina::base2code(ch);
        f = ((f << 2) | c) & ((uint64_t{1} << (2 * word_length)) - 1);
        r = (r >> 2) | ((3 - c) << (2 * (word_length - 1)));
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
            const auto match = b.substr(0, 3 * k).find(a.substr(k, k));
            if (match != std::string_view::npos) sb = match;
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
    void observe(std::string_view s, uint64_t id) {
        // Queue one line of keys per line of staging, exactly as in the
        // packed word sweep. A partial block is flushed at each molecule.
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
            for (size_t k = 0; k < length; ++k) {
                const uint64_t c = (packed[j + k/4] >> (2*(k%4))) & 3u;
                f = ((f << 2) | c) & ((uint64_t{1} << (2 * word_length)) - 1);
                r = (r >> 2) | ((3 - c) << (2 * (word_length - 1)));
                if (k + 1 >= word_length) visit(id, detail::mix64_pol(std::min(f, r)), sign);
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
                                        size_t word_budget = (size_t{8} << 30) / Index::bytes_per_entry) {
    const carina_ext::ReadWindows pages(raw, 128);
    std::vector<int64_t> loss(raw.size());
    std::vector<DeltaPage> data(pages.size());
    const auto compare = [&](size_t begin, size_t end, bool pack) {
        #pragma omp parallel num_threads(threads)
        {
            std::string a, b;
            #pragma omp for schedule(dynamic)
            for (size_t p = begin; p < end; ++p) {
                auto& d = data[p];
                if (pack) d.packed.reserve(d.bytes);
                for (uint32_t i : pages[p]) {
                    raw.decode_seq(i, a);
                    corrected.decode_seq(i, b);
                    changes(a, b, [&](std::string_view seq, int sign) {
                        DeltaPage::split(seq, sign, [&](std::string_view s, size_t n, int dir) {
                            if (pack) d.append(s, n, dir);
                            else {
                                d.bytes += 1 + (s.size() + 3)/4;
                                d.events += n;
                                words(s, [&](uint64_t h) { ++d.first[Index::shard(h)]; });
                            }
                        });
                    });
                    if (pack) d.ends.push_back({i, d.packed.size()});
                }
            }
        }
        raw.release_page_cache();
        corrected.release_page_cache();
    };
    compare(0, pages.size(), false);
    for (size_t begin = 0, end = 0; begin < pages.size(); begin = end) {
        size_t used = 0;
        std::array<size_t, Index::shards> needed{};
        do {
            auto& d = data[end];
            const size_t size = d.events + (d.bytes + Index::bytes_per_entry-1)/Index::bytes_per_entry;
            if (end != begin && used + size > word_budget) break;
            used += size;
            for (size_t s = 0; s < Index::shards; ++s) {
                const size_t start = needed[s];
                needed[s] += d.first[s];
                d.first[s] = start;
            }
        } while (++end < pages.size());
        if (!used) continue;
        compare(begin, end, true);
        Index index;
        for (size_t s = 0; s < Index::shards; ++s) index.bins[s].keys.resize(needed[s]);
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t p = begin; p < end; ++p) data[p].replay([&](uint32_t, uint64_t h, int) {
            const size_t s = Index::shard(h);
            index.bins[s].keys[data[p].first[s]++] = h & Index::shard_mask;
        });
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t s = 0; s < Index::shards; ++s) index.bins[s].finish(raw.size());
        #pragma omp parallel num_threads(threads)
        {
            std::string sequence;
            #pragma omp for schedule(dynamic)
            for (size_t p = 0; p < pages.size(); ++p) for (uint32_t i : pages[p]) {
                raw.decode_seq(i, sequence);
                index.observe(sequence, uint64_t(i) + 1);
            }
        }
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (size_t p = begin; p < end; ++p) {
            data[p].replay([&](uint32_t i, uint64_t h, int sign) {
                if (index.unsupported(h, uint64_t(i) + 1)) loss[i] += sign;
            });
            data[p] = {};
        }
    }
    return loss;
}
} // namespace read_choice

inline bool select_reads(const carina_ext::PackedReadStore& raw, carina_ext::PackedReadStore& corrected,
                         const std::string& path, int n_threads) {
    const size_t n = raw.size();
    if (corrected.size() != n) return false;
    const auto loss = read_choice::differences(raw, corrected, n_threads);
    const size_t kept = std::count_if(loss.begin(), loss.end(), [](int64_t x) { return x > 0; });
    std::cerr << "[CARINA-EXT] read comparison retained " << kept << " originals of " << n << "\n";
    if (!kept) return true;
    carina_ext::PackedReadStore target;
    if (!target.open_for_write(path, true)) return false;
    std::string sequence;
    for (size_t i = 0; i < n; ++i) {
        const auto& src = loss[i] > 0 ? raw : corrected;
        src.decode_seq((uint32_t)i, sequence);
        const auto& m = src.meta[i];
        target.append_seq(sequence, m.mean_q, m.regime, src.is_flipped((uint32_t)i), m.h, m.trio_hap);
    }
    if (!target.finalize_and_mmap(false)) return false;
    corrected = std::move(target);
    return true;
}
} // namespace carina::v10
