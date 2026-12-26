// The independent spelling oracle below counts all occurrences, including
// ineligible copies; no production rolling state or bucketing is reused.
#include "carina/v10/ul_hic_hooks.hpp"

#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <string_view>

namespace hd = carina::v10::hook_detail;
using Index = hd::HicKmerIndex;
using Table = std::map<uint64_t, std::vector<uint32_t>>;
using Counts = std::map<uint64_t, uint64_t>;

static void require(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}

static std::string bases(size_t n) {
    static std::mt19937 rng(91311);
    std::string s;
    for (size_t i = 0; i < n; ++i) s += "ACGT"[rng() % 4];
    return s;
}

static Table spell(const std::vector<Index::Source>& sources) {
    Table words;
    for (size_t i = 0; i < sources.size(); ++i) {
        const auto& s = *sources[i].seq;
        for (size_t j = 0; j + 31 <= s.size(); ++j) {
            uint64_t f = 0, r = 0;
            size_t k = 0;
            for (; k < 31; ++k) {
                const size_t b = std::string_view("ACGT").find(s[j + k]);
                if (b == std::string_view::npos) break;
                f = 4 * f + b;
                r |= uint64_t(3 - b) << (2 * k);
            }
            if (k == 31) {
                auto x = carina_ext::TrioYakFilter::yak_hash64(std::min(f, r), (uint64_t{1} << 62) - 1);
                words[x].push_back(static_cast<uint32_t>(i));
            }
        }
    }
    return words;
}

static void check(const Index& idx, const std::vector<Index::Source>& sources,
                  const Index::PairTables& counts, const Table& book) {
    size_t n = 0, retained = 0;
    for (const auto& b : idx.buckets) n += b.codes.size();
    Counts want, got;
    for (const auto& [x, ids] : book) {
        bool eligible = ids.size() == 1 && sources[ids.front()].eligible;
        uint32_t owner = 0;
        require(idx.find(x, owner) == eligible, "wrong singleton support");
        if (eligible) {
            require(ids[0] == owner, "wrong full owner");
            ++retained;
        }
        if (ids.size() == 2 && ids[0] != ids[1]) ++want[(uint64_t(ids[0]) << 32) | ids[1]];
    }
    for (const auto& part : counts) {
        require(std::is_sorted(part.begin(), part.end()), "unordered owner pairs");
        for (const auto& [k, m] : part) got[k] += m;
    }
    require(retained && retained == n, "extra key");
    require(!want.empty() && want == got, "wrong doubleton counts");
}

static void boundary(size_t n) {
    std::string common = bases(160), twice = bases(64), triple = bases(47);
    std::string a = common + "N" + twice + "N" + twice + "N" + triple + "N" + bases(31);
    std::string b = carina::revcomp(common) + "N" + triple + "N" + bases(30);
    std::string c = bases(179) + "N" + triple;
    std::string d = bases(200);
    std::string empty;
    std::vector<Index::Source> src(n, {&empty, false});
    src[0] = {&a, true};
    src[1] = {&b, false};
    src[n - 1] = {&c, true};
    src[n - 2] = {&d, false};
    if (n > Index::OWNER_MASK + 1u) {
        // IDs 0 and 2^18 share the same low bits. They must not be combined.
        require(n - 1 == Index::OWNER_MASK + 1u, "invalid boundary");
        c += "N" + bases(51);
        a += "N" + c.substr(c.size() - 51);
    }
    const auto ref = spell(src);
    Index idx;
    Index::PairTables counts;
    idx.index(src, 4, &counts);
    check(idx, src, counts, ref);
    std::vector<int32_t> hits;
    require(idx.map_read(c, hits) == int32_t(n - 1), "wrong high owner vote");
    auto expected = hits;
    require(idx.map_read(carina::revcomp(c), hits) == int32_t(n - 1) && hits == expected,
            "wrong reverse vote");
    require(idx.map_read(d, hits) == -1 && hits.empty(), "ineligible votes");
    std::vector<Index::Chunk> parts;
    for (uint32_t u : {uint32_t(n - 1), 0u, uint32_t(n - 2), 1u}) {
        const size_t stop = src[u].seq->size() - 30;
        for (size_t i = 0; i < stop; i += 7) {
            parts.push_back({u, i, std::min(i + 7, stop) + 30});
        }
    }
    for (int nt : {1, 4}) {
        Index fresh;
        fresh.buckets.resize(hd::HIC_NUM_BKTS);
        counts.assign(hd::HIC_NUM_SHARDS, {});
        Index::fill_pass<true>(fresh, src, parts, nt, &counts, hd::HIC_SHARDS_PER_PASS);
        check(fresh, src, counts, ref);
    }
}

int main() {
    boundary(4);
    boundary(Index::OWNER_MASK + 1u);
    boundary(Index::OWNER_MASK + 2u);
    carina::v10::UnitigGraphView v;
    Index idx;
    std::vector<int32_t> hits{1};
    require(idx.build(v, 4) && idx.map_read(bases(64), hits) < 0 && hits.empty(), "empty graph");
    v.unitigs.resize(2);
    require(!idx.build(v, 4), "duplicate ID");
    for (int32_t bad : {-1, 2}) {
        v.unitigs[1].id = bad;
        require(!idx.build(v, 4), "invalid ID");
    }
    std::swap(v.unitigs[0], v.unitigs[1]);
    v.unitigs[0].id = 1;
    v.unitigs[0].seq = bases(31);
    v.unitigs[1].seq = std::string(5, 'N') + v.unitigs[0].seq;
    v.unitigs[1].copy_class = carina::v10::CopyClass::TWO_N;
    require(idx.build(v, 4) && idx.map_read(v.unitigs[0].seq, hits) < 0, "hidden copy");
    v.unitigs[1].seq.clear();
    require(idx.build(v, 4) && idx.map_read(v.unitigs[0].seq, hits) == 1, "unique vote");
    require(idx.map_read(v.unitigs[0].seq.substr(0, 30), hits) == -1 && hits.empty(), "short read");
    std::cout << "Verified full owners and doubletons\n";
}
