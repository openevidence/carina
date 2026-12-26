#pragma once

#include "carina/common.hpp"

#include <algorithm>
#include <cassert>
#include <array>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace carina::v10::detail {

// A tile-local token index uses all 16 bits. This is a storage partition,
// not an alignment or polish boundary. Coverage bins divide it exactly.
inline constexpr uint32_t kVoteTile = uint32_t{1} << std::numeric_limits<uint16_t>::digits;
inline constexpr uint32_t kCovShift = 4u;
static_assert(kVoteTile % (1u << kCovShift) == 0);

struct ColVote {
    uint16_t bp[4], bn[4];
    uint16_t del_p, del_n;
    uint16_t rhp[11], rhn[11];
};

struct InsObs {
    uint64_t pos_key;
    uint64_t tok_off;
    uint16_t len;
    uint8_t pneg;
    uint8_t wq;
};

struct LongRunObs {
    uint64_t pos_key;
    uint16_t rl;
    uint8_t pneg;
    uint8_t wq;
};

struct Insertions {
    std::vector<InsObs> obs;
    std::vector<uint8_t> bases;
    std::vector<uint16_t> runs;

    void append(const Insertions& src) {
        const size_t off = bases.size();
        for (auto x : src.obs) { x.tok_off += off; obs.push_back(x); }
        bases.insert(bases.end(), src.bases.begin(), src.bases.end());
        runs.insert(runs.end(), src.runs.begin(), src.runs.end());
    }
};

// A placement contributes matching draft base AND run throughout [begin,end),
// except at the sparse set of differences. Each difference cancels the default
// before saturation, then votes for the actual observation instead.
struct RangeVotes {
    struct Span { uint16_t first, last; uint8_t weight; }; // inclusive, within tile
    struct Exception { uint16_t pos, run; uint8_t code, weight; };
    enum : uint8_t { deletion = 4, excluded = 5 };
    std::vector<Span> spans[2];
    std::vector<Exception> exceptions[2];
    Insertions insertions;
};

using VoteMap = std::unordered_map<size_t, RangeVotes>;

// Traverses one alignment once, never once per memory group. In particular,
// an insertion at the right edge belongs to the following reference token.
template<class Alignment>
inline void route_votes(VoteMap& dst, size_t first_tile,
                        const carina::RLESeq& ref, const carina::RLESeq& read,
                        const Alignment& aln, uint8_t neg, uint8_t weight, uint32_t max_ins) {
    const int n = (int)ref.bases.size(), m = (int)read.bases.size();
    const int begin = std::max(0, aln.u_beg), end = std::min(n, aln.u_end);
    auto tile = [&](int p) -> RangeVotes& { return dst[first_tile + (uint32_t)p / kVoteTile]; };
    for (int i = begin; i < end; ) {
        const int j = i + std::min(end - i, (int)(kVoteTile - (uint16_t)i));
        tile(i).spans[neg].push_back({(uint16_t)i, (uint16_t)(j - 1), weight});
        i = j;
    }
    if (weight == 0) return; // still counted in raw coverage
    auto replace = [&](int p, uint8_t code, uint16_t run = 0) {
        tile(p).exceptions[neg].push_back({(uint16_t)p, run, code, weight});
    };
    int i = aln.u_beg, j = aln.v_beg;
    for (uint32_t cop : aln.cigar) {
        const uint32_t op = cop & 3u, len = cop >> 2;
        if (op == 0u) {
            for (uint32_t k = 0; k < len; ++k, ++i, ++j) {
                if (i < 0 || i >= n) continue;
                if (j < 2 || j + 2 >= m) { replace(i, RangeVotes::excluded); continue; }
                const uint16_t r = read.runs[(size_t)j];
                const char b = read.bases[(size_t)j];
                // Even exact long runs require the unbinned length and individual weight.
                if (r >= 11u || r != ref.runs[(size_t)i] || b != ref.bases[(size_t)i])
                    replace(i, carina::base2code(b), r);
            }
        } else if (op == 1u) {
            if (len >= 1u && len <= max_ins && i > 0 && i < n && j >= 2 && j + (int)len + 2 <= m) {
                auto& x = tile(i).insertions;
                x.obs.push_back({(uint32_t)i, x.bases.size(), (uint16_t)len, neg, weight});
                for (uint32_t k = 0; k < len; ++k) {
                    x.bases.push_back(carina::base2code(read.bases[(size_t)j + k]));
                    x.runs.push_back(read.runs[(size_t)j + k]);
                }
            }
            j += (int)len;
        } else {
            for (uint32_t k = 0; k < len; ++k, ++i)
                if (i >= 0 && i < n) replace(i, RangeVotes::deletion);
        }
    }
#if defined(__SANITIZE_ADDRESS__) || !defined(__OPTIMIZE__)
    assert(i == aln.u_end);
#endif
}

// One worker owns a tile. Difference sums fit in int64 even if every read
// votes at every position; no CAS and no dependence on order of arrival.
struct VoteSweep {
    std::vector<ColVote> votes;
    std::vector<std::array<int64_t, 2>> diff;
    std::vector<uint8_t> raw_cov;
    std::vector<LongRunObs> long_runs;
    Insertions ins;

    static void add(uint16_t& dst, int64_t value) noexcept {
        dst = (uint16_t)std::min<int64_t>(65000, dst + value);
    }

    void reset(size_t n, bool cover) {
        votes.assign(n, {});
        diff.assign(n + 1, {});
        raw_cov.assign(cover ? (n >> kCovShift) + 1 : 0, 0);
        long_runs.clear();
        ins.obs.clear(); ins.bases.clear(); ins.runs.clear();
    }

    void merge(const RangeVotes& part, const carina::RLESeq& ref, size_t offset) {
        ins.append(part.insertions);
        for (uint8_t neg = 0; neg < 2; ++neg) {
            for (const auto& s : part.spans[neg]) {
                diff[s.first][neg] += s.weight;
                diff[(size_t)s.last + 1][neg] -= s.weight;
                if (!raw_cov.empty()) {
                    for (uint32_t b = s.first >> kCovShift; b <= (uint32_t)s.last >> kCovShift; ++b)
                        if (raw_cov[b] < 8u) ++raw_cov[b];
                }
            }
            for (const auto& x : part.exceptions[neg]) {
                diff[x.pos][neg] -= x.weight;
                diff[(size_t)x.pos + 1][neg] += x.weight;
                auto& v = votes[x.pos];
                if (x.code == RangeVotes::excluded) continue;
                if (x.code == RangeVotes::deletion) {
                    add(neg ? v.del_n : v.del_p, x.weight);
                    continue;
                }
                add((neg ? v.bn : v.bp)[x.code], x.weight);
                const size_t p = offset + x.pos;
                if (x.code != carina::base2code(ref.bases[p])) continue;
                const uint16_t bin = x.run < 11u ? x.run - 1u : 10u;
                add((neg ? v.rhn : v.rhp)[bin], x.weight);
                if (x.run >= 11u) long_runs.push_back({p, std::min<uint16_t>(x.run, 65000), neg, x.weight});
            }
        }
    }

    void sweep(const carina::RLESeq& ref, size_t offset) {
        int64_t pos = 0, neg = 0;
        for (size_t k = 0; k < votes.size(); ++k) {
            pos += diff[k][0]; neg += diff[k][1];
#if defined(__SANITIZE_ADDRESS__) || !defined(__OPTIMIZE__)
            assert(pos >= 0 && neg >= 0);
#endif
            if (pos == 0 && neg == 0) continue;
            const size_t i = offset + k;
            const uint8_t code = carina::base2code(ref.bases[i]);
            auto& v = votes[k];
            // Long runs are always explicit; respect the histogram bound even
            // when processing an inconsistent upstream alignment.
            const size_t bin = std::min<size_t>(ref.runs[i] - 1u, std::size(v.rhp) - 1u);
            add(v.bp[code], pos); add(v.bn[code], neg);
            add(v.rhp[bin], pos); add(v.rhn[bin], neg);
        }
    }
};

} // namespace carina::v10::detail
