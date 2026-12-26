// Exact read-index storage: compare against the uncompressed observations.
#include "carina/v10/hap_ec.hpp"
#include "carina/v10/read_support.hpp"

#include <array>
#include <cstdlib>
#include <iostream>
#include <random>
#include <stdexcept>

using namespace carina::v10;

static void check(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}

static void priorities(std::mt19937_64& rng) {
    for (const auto& lh : {std::pair{1u, 4u}, {2u, 24u}, {2u, 60000u}}) {
        const unsigned lo = lh.first, hi = lh.second;
        const auto rank = [&](unsigned c) -> unsigned {
            if (c < lo) return 200;
            if (c <= hi) return 0;
            unsigned q = 0;
            while (c) { ++q; c >>= 1; }
            return q;
        };
        BlockedCms16 full;
        constexpr size_t n = size_t(UINT16_MAX) + 1;
        full.init_for_events(n * 48);
        check(full.n_blocks == n, "count table capacity");
        for (size_t b = 0; b < n; ++b)
            std::fill_n(full.cells.begin() + b * full.kBlockSlots, full.kBlockSlots, uint16_t(b));
        SeedRanks table;
        table.freeze(full, lo, hi, 4);
        check(full.cells.empty() && table.words.size() * 16 == n * full.kBlockSlots, "frozen size");
        for (size_t b = 0; b < n; ++b)
            check(table.priority(uint64_t(b) << 12) == rank(b), "uniform block priority");
        full.init_for_events(1);
        const std::array<unsigned, 12> edge = {0, 1, 2, 3, lo-1, lo, hi, hi+1, 255, 256, 32768, UINT16_MAX};
        for (auto& v : full.cells) v = uint16_t(edge[rng() % edge.size()]);
        auto ref = full;
        table.freeze(full, lo, hi, 1);
        for (size_t i = 0; i < n; ++i) {
            const auto h = rng();
            check(table.priority(h) == rank(ref.query(h)), "mixed block priority");
        }
    }
}

static void confirmation(std::mt19937_64& rng) {
    for (unsigned limit : {0u, 1u}) {
        detail::BlockedCbf2 counts;
        counts.init(0);
        for (auto& word : counts.words) word = rng();
        auto ref = counts;
        ReadSupport table;
        table.freeze(counts, limit, 4);
        check(counts.words.empty() && 2 * table.bits.size() == ref.words.size(), "confirmation size");
        for (size_t i = 0; i < ref.words.size(); ++i) {
            const auto h = rng();
            check(table.confirmed(h) == (ref.query(h) > limit), "confirmation lookup");
        }
    }
}

static void postings(std::mt19937_64& rng) {
    SeedPostings packed;
    for (unsigned a = 0; a <= 31; ++a) for (unsigned b = 0; b <= 32; ++b) {
        const uint64_t records = uint64_t{1} << a, length = uint64_t{1} << b;
        std::array<uint64_t, 37> values;
        packed.reserve(values.size(), records, length);
        check(packed.size() == 0, "reset");
        for (size_t i = 0; i < values.size(); ++i) {
            const auto id = i ? rng() % records : records - 1;
            const auto pos = i ? rng() % length : length - 1;
            values[i] = HpcIndex::pack_val(uint32_t(id), uint8_t(1 - i % 2), uint32_t(pos));
            packed.push_back(values[i]);
        }
        check(packed.size() == values.size(), "posting size");
        for (size_t i = 0; i < values.size(); ++i)
            check(packed[i] == values[i], "posting round trip");
    }
}

static void windows(std::mt19937_64& rng) {
    carina_ext::PackedReadStore store;
    const char* base = std::getenv("CARINA_TEST_TMP");
    check(base && store.open_for_write(std::string(base) + "/pages.2bit"), "open pages");
    std::vector<std::string> expected;
    for (unsigned r = 0; r < 197; ++r) {
        std::string s(r == 0 ? 1 : 1 + rng() % 37001, 'A');
        for (char& c : s) c = "ACGT"[rng() % 4];
        store.append_seq(s, 0, 0, false, carina::Hash128{rng(), r});
        expected.push_back(s);
    }
    check(store.finalize_and_mmap(true), "map pages");
    // Check every counter bit, including the final partial batches, against
    // unordered repeated observations passed directly to the scalar counter.
    detail::BlockedCbf2 counts;
    counts.init(store.total_raw_bases / 4);
    for (const auto& s : expected) {
        uint64_t f = 0, r = 0;
        for (size_t i = 0; i < s.size(); ++i) {
            const uint64_t a = carina::base2code(s[i]);
            f = ((f << 2) | a) & ((uint64_t(1) << 62) - 1);
            r = (r >> 2) | ((3 - a) << 60);
            if (i >= 30) counts.add(detail::mix64_pol(std::min(f, r)));
        }
    }
    ReadSupport scalar;
    scalar.freeze(counts, 0, 1);
    for (int t : {1, 4})
        check(count_read_kmers(store, store.total_raw_bases, 0.001, t).bits == scalar.bits, "all confirmed bits");
    std::vector<uint32_t> subset;
    for (uint32_t k = 0; k < store.size(); k += 3) subset.push_back(k);
    for (size_t chunk : {1, 7, 64, 128, 256}) {
        const carina_ext::ReadWindows order(store, chunk, &subset);
        std::vector<std::string> result(store.size());
        #pragma omp parallel for num_threads(4) schedule(dynamic)
        for (size_t b = 0; b < order.size(); ++b) for (uint32_t id : order[b])
            store.decode_seq(id, result[id]);
        for (uint32_t id = 0; id < store.size(); ++id)
            check(id % 3 ? result[id].empty() : result[id] == expected[store.meta[id].h.h2], "sparse mapped window");
    }
}

// Compare the compressed representation with the original ordered points.
// In particular, within a diagonal the insertion order is immaterial, but
// distinct diagonals, even for the same read, must not be interleaved.
static void hit_groups(std::mt19937_64& rng) {
    using Hit = WeightedHit;
    using Anchors = std::vector<HitAxes::Anchor>;
    HitAxes axes;
    std::vector<Hit> v, buffer;
    for (int trial = 0; trial < 400; ++trial) {
        if (trial) axes.clear(); // The first insertion must work without a reset.
        v.clear();
        const size_t n = trial < 8 ? 1020 + trial : rng() % 9000;
        const unsigned span = trial % 3 == 0 ? 0 : trial % 3 == 1 ? 130 : UINT32_MAX;
        for (size_t i = 0; i < n; ++i) {
            const auto id = (trial % 7 == 0) ? uint32_t(rng() % 1024)
                                             : (uint32_t(rng() % 32) + ((trial % 5 == 0) ? uint32_t(rng() % 4) * 256u : 0u));
            const int32_t a = trial % 4 == 0 ? 0 : int32_t(rng() % 100000);
            const int32_t b = trial % 5 == 0 ? INT32_MAX : a + int32_t(rng() % 5) * 65;
            v.push_back(Hit::make(id, rng() & 1, a, b, rng() % 93));
            axes.push_back(v.back());
        }
        axes.sort();
        group_sort_hits_v10(v, buffer);
        size_t z = 0;
        for (size_t i = 0; i < n; ) {
            size_t j = i + 1;
            while (j < n && v[j].v() == v[i].v() && v[j].rc() == v[i].rc() &&
                   v[j].biased_diag() - v[j-1].biased_diag() <= span) ++j;
            check(z < axes.size() && axes[z].key == v[i].k1, "ordered target");
            const auto group = axes.gather(z, span);
            const size_t step = std::max<size_t>(1, (j - i) / 9);
            std::vector<int32_t> diag;
            Anchors src, dst;
            uint64_t sum = 0;
            for (size_t p = i; p < j; ++p) {
                src.emplace_back(v[p].up(), v[p].vp());
                sum += v[p].inv_w;
                if ((p - i) % step == 0) diag.push_back(v[p].up() - v[p].vp());
            }
            std::sort(diag.begin(), diag.end());
            check(group.count == j - i && group.sum == sum &&
                  axes.sampled_median(z, group.count, step) == diag[diag.size()/2], "group rank and weight");
            const size_t p = z + (group.end - z) / 2;
            axes.expand(z, p, dst);
            axes.append(p, group.end, dst);
            std::sort(src.begin(), src.end());
            std::sort(dst.begin(), dst.end());
            check(dst == src && axes.bounds(z, group.end) == std::pair{src.front(), src.back()}, "ordered points");
            check(group.lo == src.front().first && group.hi == src.back().first, "extrema");
            auto selected = [](int32_t a) { return a % 19 == 1; };
            check(axes.any(z, group.end, selected) == std::any_of(src.begin(), src.end(),
                  [&](auto t) { return selected(t.first); }), "projected predicate");
            z = group.end;
            i = j;
        }
        check(z == axes.size(), "unconsumed hits");
    }
}

static void word_scan(std::mt19937_64& rng) {
    using Word = HpcIndex::Word;
    for (int k = 1; k <= 63; ++k) {
        for (unsigned n = 0; n <= 50; ++n) {
            const uint32_t first = n % 4;
            std::string s(first + n + k - 1, 'A');
            for (char& c : s) c = n % 2 ? "AGCNagctT"[rng() % 9] : char(rng());
            for (auto mask : {0ULL, 7ULL, 0x300000034ULL}) {
                std::vector<Word> a, b;
                HpcIndex::visit_scalar(s.data(), k, first, first+n, mask, [&](Word v) { a.push_back(v); });
                HpcIndex::visit_words(s.data(), k, first, first+n, mask, [&](Word v) { b.push_back(v); });
                check(a.size() == b.size(), "seed count");
                for (size_t p = 0; p < a.size(); ++p) {
                    const auto& u = a[p];
                    const auto& v = b[p];
                    check(u.key == v.key && u.hash == v.hash && u.ori == v.ori &&
                          u.rank == v.rank && u.pos == v.pos, "seed and strand");
                }
            }
        }
    }
}

int main() {
    std::mt19937_64 rng(412);
    priorities(rng);
    confirmation(rng);
    postings(rng);
    windows(rng);
    hit_groups(rng);
    word_scan(rng);
    std::cout << "Index storage tests passed\n";
}
