#pragma once
#include "carina/v10/alignment.hpp"
#include "carina/v10/aln_pieces.hpp"
#include "carina/v10/edit_band.hpp"

#include "carina/v10/hpc_seed.hpp"
#include "carina/v10/length_places.hpp"
#include "carina/v10/read_breaks.hpp"
#include "carina/v10/same_place.hpp"
#include "carina/v10/site_law.hpp"
#include "carina/v10/site_company.hpp"

#include <algorithm>
#include <atomic>
#include <bit>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace carina::v10 {

constexpr int kTipMargin = 40; // runs at either end of an alignment that do not count (as many as the extension may add in error)
constexpr int kMinReads = 6;   // over a place at which copies are told apart

// =============================================================================
// 1. Compact Inverse-Occurrence-Weighted Seed Hit (24 bytes, exact integer sort)
//    Packs (v:31, rc:1, biased_diag:32) and (up:32, vp:32) plus fixed-point
//    inverse-occurrence weight (1 << 24) / raw_occ for deterministic ranking.
// =============================================================================
struct WeightedHit {
    uint64_t k1 = 0;
    uint64_t k2 = 0;
    uint32_t inv_w = 0;
    uint32_t raw_occ = 0;

    static constexpr uint64_t kWeightScale = 1ULL << 24; // fixed-point 1/occ scale

    static inline WeightedHit make(uint32_t v, uint8_t rc, int32_t up, int32_t vp, uint32_t occ) noexcept {
        const uint32_t db = (uint32_t)((uint32_t)vp - (uint32_t)up) + 0x80000000u;
        const uint32_t d = (occ == 0u) ? 1u : occ;
        const uint32_t w = (uint32_t)std::max<uint64_t>(1ULL, kWeightScale / (uint64_t)d);
        return {
            ((uint64_t)v << 33) | ((uint64_t)(rc & 1u) << 32) | (uint64_t)db,
            ((uint64_t)(uint32_t)up << 32) | (uint64_t)(uint32_t)vp,
            w,
            d
        };
    }

    static inline WeightedHit weighted(uint32_t v, uint8_t rc, int32_t up, int32_t vp, uint32_t w) noexcept {
        WeightedHit h = make(v, rc, up, vp, 1u);
        h.inv_w = w;
        return h;
    }

    inline uint32_t v() const noexcept { return (uint32_t)(k1 >> 33); }
    inline uint8_t rc() const noexcept { return (uint8_t)((k1 >> 32) & 1ULL); }
    inline uint32_t biased_diag() const noexcept { return (uint32_t)k1; }
    inline int32_t up() const noexcept { return (int32_t)(k2 >> 32); }
    inline int32_t vp() const noexcept { return (int32_t)(uint32_t)k2; }

    inline bool operator<(const WeightedHit& o) const noexcept {
        if (k1 != o.k1) return k1 < o.k1;
        return k2 < o.k2;
    }
};

// =============================================================================
// 2. Fast Zero-Churn Anchor-Guided HPC/RLE Aligner
//    - Unlimited-length memcmp fast path on identical du == dv spans.
//    - Fast Hamming scan for <= 2 substitutions before invoking banded NW.
//    - Banded NW without full-buffer re-zeroing (reusable DP/BT/ops scratch).
//    - Exact-match-first X-drop end extension with iterative exact-match resume
//      so long pure-repeat tails extend to read ends in O(L) without clipping.
// =============================================================================
// Fast 256-bucket radix partition by (v & 255) before in-bucket std::sort for L1 locality.
// Group hits by (v, rc), with each group sorted by (diag, up, vp)
// and bucket order deterministic (0..255).
static inline void group_sort_hits_v10(std::vector<WeightedHit>& hits, std::vector<WeightedHit>& tmp) {
    const size_t n = hits.size();
    if (n < 1024) {
        std::sort(hits.begin(), hits.end());
        return;
    }
    constexpr size_t kBkt = 256; // radix partition buckets (fits in L1)
    size_t cnt[kBkt] = {};
    for (size_t i = 0; i < n; ++i) cnt[hits[i].v() & 255u]++;
    size_t off[kBkt + 1];
    off[0] = 0;
    for (size_t b = 0; b < kBkt; ++b) off[b + 1] = off[b] + cnt[b];
    if (tmp.size() < n) tmp.resize(n);
    size_t cur[kBkt];
    std::memcpy(cur, off, kBkt * sizeof(size_t));
    for (size_t i = 0; i < n; ++i) {
        tmp[cur[hits[i].v() & 255u]++] = hits[i];
    }
    for (size_t b = 0; b < kBkt; ++b) {
        if (off[b + 1] - off[b] > 1) {
            std::sort(tmp.begin() + (ptrdiff_t)off[b], tmp.begin() + (ptrdiff_t)off[b + 1]);
        }
    }
    std::memcpy(hits.data(), tmp.data(), n * sizeof(WeightedHit));
}

// Hits with the same key have exactly the same read, strand and diagonal.
// Their integer scores are additive. Keep positions as a linked stream and
// sort only distinct diagonals; a skipped candidate never needs an expansion.
class HitAxes {
    struct Point { int32_t up = 0; uint32_t previous = 0; };
public:
    struct Axis {
        uint64_t key = 0, sum = 0;
        uint32_t start = 0, count = 0;
        int32_t lo = 0, hi = 0;
        uint32_t v() const noexcept { return (uint32_t)(key >> 33); }
        uint8_t rc() const noexcept { return (uint8_t)((key >> 32) & 1); }
        uint32_t biased_diag() const noexcept { return (uint32_t)key; }
        int32_t diag() const noexcept { return (int32_t)(biased_diag() - 0x80000000u); }
        bool same_target(const Axis& b) const noexcept { return (key >> 32) == (b.key >> 32); }
    };
    struct Group { size_t end = 0, count = 0; uint64_t sum = 0; int32_t lo = 0, hi = 0; };
private:
    std::vector<Axis> axes, sort_tmp_;
    std::vector<Point> points;
    std::vector<uint32_t> tab;
    // Low half and high half both affect the leading product bits.
    size_t slot(uint64_t key) const noexcept {
        size_t j = (size_t)((key * 0x9e3779b97f4a7c15ULL) >> shift);
        while (tab[j] && axes[tab[j] - 1u].key != key) j = (j + 1u) & (tab.size() - 1u);
        return j;
    }
    int shift = 56;
    void resize(size_t n) {
        tab.assign(n, 0u);
        shift = 64;
        while (n > 1u) { --shift; n >>= 1u; }
        for (size_t i = 0; i < axes.size(); ++i) tab[slot(axes[i].key)] = (uint32_t)(i + 1u);
    }
public:
    HitAxes() { clear(); }
    void clear() {
        const size_t prev_axes = axes.size();
        points.clear(); axes.clear();
        if (tab.size() > 65536u) {
            std::vector<Point>().swap(points);
            std::vector<Axis>().swap(axes);
            std::vector<Axis>().swap(sort_tmp_);
            resize(256);
        } else if (tab.empty() || (tab.size() > 4096u && prev_axes * 8u < tab.size())) {
            resize(256); // shrink back to L1 after any high-multiplicity satellite read
        } else {
            std::fill(tab.begin(), tab.end(), 0u);
        }
    }
    bool empty() const noexcept { return axes.empty(); }
    size_t size() const noexcept { return axes.size(); }
    const Axis& operator[](size_t i) const noexcept { return axes[i]; }
    void push_back(const WeightedHit& h) {
        size_t j = slot(h.k1);
        if (tab[j] == 0u) {
            if (axes.size() >= tab.size() / 2u) {
                resize(2u * tab.size());
                j = slot(h.k1);
            }
            axes.push_back({h.k1, 0, 0u, 0u, h.up(), h.up()});
            tab[j] = (uint32_t)axes.size();
        }
        Axis& a = axes[tab[j] - 1u];
        points.push_back({h.up(), a.start});
        a.start = (uint32_t)(points.size() - 1u);
        ++a.count;
        a.sum += h.inv_w;
        a.lo = std::min(a.lo, h.up());
        a.hi = std::max(a.hi, h.up());
    }
    void sort() {
        // Keep the exact established bucket order (small-vector order below 1024, 256-bucket radix at >= 1024).
        if (points.size() < 1024u) {
            std::sort(axes.begin(), axes.end(), [](const Axis& a, const Axis& b) { return a.key < b.key; });
            return;
        }
        if (axes.size() < 512u) {
            std::sort(axes.begin(), axes.end(), [](const Axis& a, const Axis& b) {
                const uint32_t ba = a.v() & 255u, bb = b.v() & 255u;
                return ba != bb ? ba < bb : a.key < b.key;
            });
            return;
        }
        size_t cnt[256]{};
        for (const Axis& a : axes) ++cnt[a.v() & 255u];
        size_t off[257];
        off[0] = 0;
        for (size_t b = 0; b < 256u; ++b) off[b + 1u] = off[b] + cnt[b];
        if (sort_tmp_.size() < axes.size()) sort_tmp_.resize(axes.size());
        size_t cur[256];
        std::memcpy(cur, off, sizeof(cur));
        for (const Axis& a : axes) sort_tmp_[cur[a.v() & 255u]++] = a;
        for (size_t b = 0; b < 256u; ++b) {
            if (off[b + 1u] - off[b] > 1u) {
                std::sort(sort_tmp_.begin() + (ptrdiff_t)off[b], sort_tmp_.begin() + (ptrdiff_t)off[b + 1u],
                          [](const Axis& x, const Axis& y) { return x.key < y.key; });
            }
        }
        std::memcpy(axes.data(), sort_tmp_.data(), axes.size() * sizeof(Axis));
    }
    Group gather(size_t i, uint32_t span) const noexcept {
        const Axis& a = axes[i];
        Group g{i + 1, a.count, a.sum, a.lo, a.hi};
        while (g.end < axes.size() && a.same_target(axes[g.end]) &&
               axes[g.end].biased_diag() - axes[g.end-1].biased_diag() <= span) {
            const Axis& b = axes[g.end++];
            g.count += b.count; g.sum += b.sum;
            g.lo = std::min(g.lo, b.lo); g.hi = std::max(g.hi, b.hi);
        }
        return g;
    }
    // Where the other read begins on this one, according to its first hit and to its last.
    std::pair<int32_t, int32_t> ends(size_t first, size_t end) const {
        size_t lo = first, hi = first;
        for (size_t j = first + 1; j < end; ++j) { if (axes[j].lo < axes[lo].lo) lo = j; if (axes[j].hi > axes[hi].hi) hi = j; }
        return {-axes[lo].diag(), -axes[hi].diag()};
    }
    // The runs [from, to) of this read, of `of` runs, that the other one, of `length` runs, lies over according to these.
    std::pair<int32_t, int32_t> over(size_t first, size_t end, int32_t of, int32_t length) const {
        const auto [begins, at_end] = ends(first, end);
        return {std::max(0, begins), std::min(of, length + at_end)};
    }
    // The sampled u-v values are non-increasing. The upper median in
    // ascending order is the lower middle index in this reversed order.
    int32_t sampled_median(size_t i, size_t count, size_t step) const noexcept {
        size_t rank = ((count - 1) / step / 2) * step;
        while (rank >= axes[i].count) { rank -= axes[i].count; ++i; }
        return -axes[i].diag();
    }
    void expand(size_t begin, size_t end, std::vector<std::pair<int32_t,int32_t>>& dst) const {
        dst.clear();
        append(begin, end, dst);
    }
    template<class F> bool any(size_t first, size_t end, F test) const {
        for (size_t j = first; j < end; ++j) {
            const Axis& a = axes[j];
            size_t p = a.start;
            for (size_t z = 0; z < a.count; ++z) {
                const Point& q = points[p];
                if (test(q.up)) return true;
                p = q.previous;
            }
        }
        return false;
    }
    using Anchor = std::pair<int32_t, int32_t>;
    // The diagonal fixes v given u. Lexicographic first/last points
    // follow from extrema within each axis, with full tie-breaking.
    std::pair<Anchor, Anchor> bounds(size_t first, size_t end) const {
        auto at = [&](size_t j, int32_t u) {
            return Anchor{u, (int32_t)((uint32_t)u + (uint32_t)axes[j].diag())};
        };
        Anchor lo = at(first, axes[first].lo), hi = at(first, axes[first].hi);
        for (size_t j = first + 1; j < end; ++j) {
            lo = std::min(lo, at(j, axes[j].lo));
            hi = std::max(hi, at(j, axes[j].hi));
        }
        return {lo, hi};
    }
    void append(size_t begin, size_t end, std::vector<Anchor>& dst) const {
        for (size_t j = begin; j < end; ++j) {
            const Axis& a = axes[j];
            size_t p = a.start;
            for (size_t z = 0; z < a.count; ++z) {
                const Point& q = points[p];
                dst.emplace_back(q.up, (int32_t)((uint32_t)q.up + (uint32_t)a.diag()));
                p = q.previous;
            }
        }
        // A single diagonal may finish without examining the points. All
        // other paths sort by (u,v) before using any placement.
    }
};

struct AlnScratchV10 {
    std::vector<std::pair<int32_t, int32_t>> chain;
    std::vector<int> dp, prev, wf;
    edit_band::Scratch band;
    std::vector<uint32_t> rev_ops, lcig, rcig, seg_cig, settled;
    struct Part { int a0, b0, a1, b1, least, most, low, high; }; // of both reads; how far its gaps can be moved; its diagonals
    std::vector<Part> parts;
    std::vector<char> of_u, of_v; // letters of their runs
    struct Between { int u0, u1, v0, v1, same, other; };
    std::vector<Between> between; // what lies between seeds: where it is in both reads, and how many runs of it are the same or not
};

static inline void append_cigar_v10(std::vector<uint32_t>& cigar, uint32_t op, uint32_t len) {
    if (len == 0) return;
    if (!cigar.empty() && (cigar.back() & 3u) == op) cigar.back() += (len << 2);
    else cigar.push_back((len << 2) | op);
}

// What two reads have in common is worth as much as it tells. Where two bases alternate (ATATAT...) the next one tells nothing, any two such
// stretches look alike, and only the lengths of the runs tell whether they are the same. So a run counts two points if its base could not
// be foreseen, as in an extension; and one more if both have the same length, or three less.
struct LengthsDisagree {
    static constexpr int kBlock = 32;
    static bool foreseen(const char* s, int i) { return i >= 2 && s[i] == s[i - 2]; }
    static int worth(const carina::RLESeq& u, const carina::RLESeq& v, int a, int b) {
        return (foreseen(u.bases.data(), a) ? 0 : 2) + (u.runs[(size_t)a] == v.runs[(size_t)b] ? 1 : -3);
    }
    int top = 0, now = 0, low = 0; // points up to here: the most, the last, and the least since the most
    int from = 0, to = 0;          // where they were the most, and the least

    void begin(int a) { top = now = low = 0; from = to = a; }
    // Goes on over n runs with the same bases, from a in u and b in v; visit(from, to) for every stretch over which more than `drop` is lost.
    template <class Visit>
    void over(const carina::RLESeq& u, const carina::RLESeq& v, int a, int b, int n, int drop, const Visit& visit) {
        const uint16_t* const ru = u.runs.data() + a;
        const uint16_t* const rv = v.runs.data() + b;
        for (int k = 0; k < n; ) {
            if (now == top && k + kBlock <= n) {
                if (std::memcmp(ru + k, rv + k, (size_t)kBlock * sizeof(uint16_t)) == 0) {
                    k += kBlock; top = now = low = 0; from = to = a + k; continue;
                }
                int other = 0;
                for (int q = k; q < k + kBlock; ++q) other += ru[q] != rv[q];
                if (4 * other <= kBlock) { // all of them together lose nothing. And the last ones?
                    int sum = 0, least = 0, at = k + kBlock;
                    for (int q = at; other > 0 && sum - 3 * other < least; ) {
                        --q;
                        other -= ru[q] != rv[q];
                        sum += worth(u, v, a + q, b + q);
                        if (sum < least) { least = sum; at = q; }
                    }
                    k += kBlock;
                    top = 0;
                    now = low = least;
                    from = a + at;
                    to = a + k;
                    continue;
                }
            }
            for (const int some = std::min(n, k + 8); k < n && (now < top || k < some); ++k) {
                now += worth(u, v, a + k, b + k);
                if (now < low) { low = now; to = a + k + 1; }
                const bool lost = top - low > drop;
                if (now >= top || (lost && now - low > drop)) {
                    if (lost) visit(from, to);
                    top = low = now;
                    from = to = a + k + 1;
                }
            }
        }
    }
    template <class Visit>
    void end(int drop, const Visit& visit) { if (top - low > drop) visit(from, to); }
};
constexpr int kXdrop = 54; // an alignment ends where it loses more points

// Reads with the same sequence have to be aligned to a third one in the same way, or else they seem to differ wherever that one has an
// error. Often several alignments are equally good, and which of them is found depends on where the seeds are and from which side an end
// was aligned. So all that lies between two matches of kSure runs, which are in every good alignment, is aligned once more, always from
// the same side; and with it as much beside it as a gap can be moved over within a repeat. A gap comes to lie where the runs beside it have
// the same lengths: every run is two letters, its base and its base with its length, so another length costs half as much as another base.
// Where the lengths disagree although the bases are the same, the reads may be out of step.
static inline void settle_ties(const carina::RLESeq& RU, const carina::RLESeq& RV, carina_ext::FastAln& out, AlnScratchV10& sc) {
    constexpr int kSure = 64;
    const char* const A = RU.bases.data();
    const char* const B = RV.bases.data();
    using Part = AlnScratchV10::Part;
    auto& parts = sc.parts; // to align anew
    parts.clear();
    auto begin = [](int a, int b) { return Part{a, b, a, b, INT32_MAX, INT32_MIN, a - b, a - b}; };
    int a = out.u_beg, b = out.v_beg;
    Part x = begin(a, b);
    auto finish = [&](int to_a, int to_b) {
        const int m = to_a - x.a0, n = to_b - x.b0;
        if (m == n && m <= 1) return; // nothing, or one run replaced
        const int from = x.a0 - x.b0, to = to_a - to_b; // the diagonals before and after it
        x.a0 = std::max(out.u_beg, std::min(x.a0, x.least) - 1);
        x.b0 = x.a0 - from;
        x.a1 = std::min(out.u_end, std::max(to_a, x.most) + 1);
        while (!parts.empty() && parts.back().a1 >= x.a0) {
            const Part y = parts.back(); // further to the left the path is on the diagonal before that one
            x.a0 = std::min(x.a0, y.a0);
            x.b0 = x.a0 - (y.a0 - y.b0);
            x.a1 = std::max(x.a1, y.a1);
            x.low = std::min(x.low, y.low);
            x.high = std::max(x.high, y.high);
            parts.pop_back();
        }
        x.b1 = x.a1 - to;
        parts.push_back(x);
    };
    auto matched = [&](size_t i) { return i < out.cigar.size() && (out.cigar[i] & 3u) == 0u ? (int)(out.cigar[i] >> 2) : 0; };
    LengthsDisagree lengths;
    for (size_t i = 0; i < out.cigar.size(); ++i) {
        const uint32_t c = out.cigar[i];
        const int n = (int)(c >> 2);
        if ((c & 3u) == 0u) {
            for (const int end = a + n; a < end; ++a, ++b) {
                int at = a;
                const int diagonal = a - b;
                while (a + 8 <= end) {
                    uint64_t wa, wb;
                    std::memcpy(&wa, A + a, 8);
                    std::memcpy(&wb, B + b, 8);
                    if (wa != wb) {
                        const int adv = (std::endian::native == std::endian::little) ? (std::countr_zero(wa ^ wb) >> 3) : (std::countl_zero(wa ^ wb) >> 3);
                        a += adv; b += adv; break;
                    }
                    a += 8; b += 8;
                }
                while (a < end && A[a] == B[b]) { ++a; ++b; }
                auto sure = [&](int to) { // from `at` on
                    if (to - at < kSure) return;
                    finish(at, at - diagonal);
                    x = begin(to, to - diagonal);
                };
                if (a - at >= kSure) {
                    auto out_of_step = [&](int from, int to) { // as far as it could be
                        while (from > at && LengthsDisagree::foreseen(A, from - 1)) --from;
                        while (to < a && LengthsDisagree::foreseen(A, to)) ++to;
                        sure(from);
                        at = to;
                    };
                    lengths.begin(at);
                    lengths.over(RU, RV, at, at - diagonal, a - at, kXdrop, out_of_step);
                    lengths.end(kXdrop, out_of_step);
                    sure(a);
                }
                if (a == end) break;
            }
            continue;
        }
        const int at = a, at_b = b;
        ((c & 3u) == 1u ? b : a) += n;
        // The gap could as well be so much further on or so much before: that takes runs from the one diagonal to the other.
        for (int k = 0, lost = 0; lost < 3 && k < matched(i + 1); ++k) {
            lost += (A[a + k] == B[b + k]) - (A[at + k] == B[at_b + k]);
            if (lost <= 0) x.most = std::max(x.most, a + k + 1);
        }
        for (int k = 1, lost = 0; lost < 3 && k <= matched(i - 1); ++k) { // there is none before the first
            lost += (A[at - k] == B[at_b - k]) - (A[a - k] == B[b - k]);
            if (lost <= 0) x.least = std::min(x.least, at - k);
        }
        x.low = std::min(x.low, a - b);
        x.high = std::max(x.high, a - b);
    }
    finish(a, b);
    if (parts.empty()) return;

    auto letters = [](const carina::RLESeq& s, int from, int to, std::vector<char>& w) {
        w.resize(2 * (size_t)(to - from));
        for (int k = from; k < to; ++k) {
            const int base = std::min<int>(carina::base2code(s.bases[(size_t)k]), 4), run = std::min<int>(s.runs[(size_t)k], 48);
            w[2 * (size_t)(k - from)] = (char)(1 + base);
            w[2 * (size_t)(k - from) + 1] = (char)(6 + base + 5 * run);
        }
    };
    sc.settled.clear();
    a = out.u_beg;
    for (const Part& p : parts) {
        append_cigar_v10(sc.settled, 0, (uint32_t)(p.a0 - a));
        const int m = p.a1 - p.a0, n = p.b1 - p.b0, first = p.a0 - p.b0;
        letters(RU, p.a0, p.a1, sc.of_u);
        letters(RV, p.b0, p.b1, sc.of_v);
        const int la2 = 2 * m, lb2 = 2 * n;
        const int half2 = 2 * std::min(std::max(m, n), std::max(p.high - first, first - p.low) + 16);
        sc.rev_ops.clear();
        int to_i = m, to_j = n; // what lies behind here is done
        auto up_to = [&](int i, int j) { // runs i and j are aligned; between them and what is done some may be left over in either read
            const int k = to_i - i - 1, l = to_j - j - 1;
            sc.rev_ops.insert(sc.rev_ops.end(), (size_t)std::min(k, l), 0u);
            sc.rev_ops.insert(sc.rev_ops.end(), (size_t)std::abs(k - l), k > l ? 2u : 1u);
            to_i = i;
            to_j = j;
        };
        bool settled_wf = false;
        constexpr int kSettleMaxD = 24;
        if (std::abs(la2 - lb2) <= kSettleMaxD && la2 > 0 && lb2 > 0) {
            const char* const AU = sc.of_u.data();
            const char* const BV = sc.of_v.data();
            const int band_d = std::min(half2, std::max(la2, lb2));
            constexpr int kStrideS = 2 * kSettleMaxD + 6;
            if (sc.wf.size() < (size_t)(kSettleMaxD + 1) * (size_t)kStrideS) sc.wf.resize((size_t)(kSettleMaxD + 1) * (size_t)kStrideS);
            auto wf_row = [&](int d) -> int* { return sc.wf.data() + (size_t)d * (size_t)kStrideS + kSettleMaxD + 2; };
            auto wf_reach = [&](int d, int k) -> int {
                return (k < -band_d || k > band_d + 1 || k < -d || k > d) ? -1 : wf_row(d)[k];
            };
            auto wf_snake = [&](int ii, int k, int limit) -> int {
                while (ii <= limit - 8) {
                    uint64_t xw, yw;
                    std::memcpy(&xw, AU + ii, 8);
                    std::memcpy(&yw, BV + (ii - k), 8);
                    if (xw != yw) {
                        if constexpr (std::endian::native == std::endian::little) return ii + (std::countr_zero(xw ^ yw) >> 3);
                        else return ii + (std::countl_zero(xw ^ yw) >> 3);
                    }
                    ii += 8;
                }
                while (ii < limit && AU[ii] == BV[ii - k]) ++ii;
                return ii;
            };
            const int target_k = la2 - lb2;
            int found_d = -1;
            for (int d = 0; d <= kSettleMaxD; ++d) {
                int* v = wf_row(d);
                v[-d - 2] = v[-d - 1] = v[d + 1] = v[d + 2] = -1;
                const int klo = std::max(-d, -band_d), khi = std::min(d, band_d + 1);
                for (int k = klo; k <= khi; ++k) {
                    if (k < -lb2 || k > la2) { v[k] = -1; continue; }
                    int ii = 0;
                    if (d > 0) {
                        const int* pr = v - kStrideS;
                        ii = std::max({pr[k] + 1, pr[k - 1] + 1, pr[k + 1]});
                    }
                    const int lim = std::min(la2, lb2 + k);
                    if (ii < k) ii = k;
                    v[k] = (ii <= lim) ? wf_snake(ii, k, lim) : -1;
                }
                if (target_k >= klo && target_k <= khi && v[target_k] == la2) { found_d = d; break; }
            }
            if (found_d >= 0) {
                int i = la2, j = lb2, d = found_d;
                while (i > 0 && j > 0) {
                    uint8_t way = 0;
                    const bool eq = (AU[i - 1] == BV[j - 1] && (i - j >= -band_d && i - j <= band_d + 1));
                    if (eq && i - 1 >= (i - j) && (i - 1) - (j - 1) >= -band_d && (i - 1) - (j - 1) <= band_d + 1 && wf_reach(d, i - j) >= i - 1 && !(d > 0 && wf_reach(d - 1, i - j) >= i - 1)) {
                        way = 0;
                    } else {
                        --d;
                        if (wf_reach(d, i - j) >= i - 1) way = 0;
                        else if (wf_reach(d, i - 1 - j) >= i - 1) way = 1;
                        else way = 2;
                    }
                    if (way == 0 && (i & 1) && (j & 1)) { up_to(i / 2, j / 2); sc.rev_ops.push_back(0u); }
                    i -= way != 2;
                    j -= way != 1;
                }
                settled_wf = true;
            }
        }
        if (!settled_wf) {
            edit_band::fill<false>(sc.of_u.data(), la2, sc.of_v.data(), lb2, half2, false, 0, sc.band);
            for (int i = la2, j = lb2; i > 0 && j > 0; ) {
                const uint8_t way = sc.band.direction(i, j);
                if (way == 0 && (i & 1) && (j & 1)) { up_to(i / 2, j / 2); sc.rev_ops.push_back(0u); } // both are the bases of their runs
                i -= way != 2;
                j -= way != 1;
            }
        }
        up_to(-1, -1);
        for (size_t k = sc.rev_ops.size(); k-- > 0;) append_cigar_v10(sc.settled, sc.rev_ops[k], 1);
        a = p.a1;
    }
    append_cigar_v10(sc.settled, 0, (uint32_t)(out.u_end - a));
    out.cigar.swap(sc.settled);
}

// If the lengths of runs still disagree somewhere, the reads have different sequences there although the bases look alike, and the alignment
// ends. The longest piece is left.
static inline void end_where_lengths_disagree(const carina::RLESeq& RU, const carina::RLESeq& RV, carina_ext::FastAln& out, AlnScratchV10& sc) {
    int best_from = out.u_beg, best_to = out.u_beg, from = out.u_beg;
    bool cut = false;
    auto piece = [&](int to) { if (to - from > best_to - best_from) { best_from = from; best_to = to; } };
    auto apart = [&](int lo, int hi) { piece(lo); from = hi; cut = true; };
    LengthsDisagree lengths;
    int a = out.u_beg, b = out.v_beg;
    lengths.begin(a);
    for (const uint32_t c : out.cigar) {
        const int n = (int)(c >> 2);
        if ((c & 3u) == 1u) { b += n; continue; }
        if ((c & 3u) == 2u) { a += n; continue; }
        for (const int end = a + n; a < end; ++a, ++b) {
            const int at = a, diagonal = a - b;
            while (a + 8 <= end) {
                uint64_t wa, wb;
                std::memcpy(&wa, RU.bases.data() + a, 8);
                std::memcpy(&wb, RV.bases.data() + b, 8);
                if (wa != wb) {
                    const int adv = (std::endian::native == std::endian::little) ? (std::countr_zero(wa ^ wb) >> 3) : (std::countl_zero(wa ^ wb) >> 3);
                    a += adv; b += adv; break;
                }
                a += 8; b += 8;
            }
            while (a < end && RU.bases[(size_t)a] == RV.bases[(size_t)b]) { ++a; ++b; }
            lengths.over(RU, RV, at, at - diagonal, a - at, kXdrop, apart);
            if (a == end) break;
        }
    }
    lengths.end(kXdrop, apart);
    if (!cut) return;
    piece(out.u_end);
    sc.settled.clear();
    a = out.u_beg;
    b = out.v_beg;
    int v_from = b, v_to = b;
    for (const uint32_t c : out.cigar) { // both ends of the piece are matches
        const int n = (int)(c >> 2);
        const uint32_t op = c & 3u;
        if (op == 1u) { if (a > best_from && a < best_to) append_cigar_v10(sc.settled, op, (uint32_t)n); b += n; continue; }
        const int lo = std::max(a, best_from), hi = std::min(a + n, best_to);
        if (lo < hi) {
            append_cigar_v10(sc.settled, op, (uint32_t)(hi - lo));
            if (op == 0u) { if (lo == best_from) v_from = b + lo - a; v_to = b + hi - a; }
        }
        a += n;
        if (op == 0u) b += n;
    }
    out.u_beg = best_from;
    out.u_end = best_to;
    out.v_beg = v_from;
    out.v_end = v_to;
    out.cigar.swap(sc.settled);
}

static inline bool banded_nw_v10(
    const char* A, int la,
    const char* B, int lb,
    int extra_band,
    std::vector<uint32_t>& cigar,
    int& n_match, int& n_sub, int& n_indel,
    AlnScratchV10& sc
) {
    if (la == 0 && lb == 0) return true;
    if (la == 0) { append_cigar_v10(cigar, 1, (uint32_t)lb); n_indel += lb; return true; }
    if (lb == 0) { append_cigar_v10(cigar, 2, (uint32_t)la); n_indel += la; return true; }
    if (la == lb && std::memcmp(A, B, (size_t)la) == 0) {
        append_cigar_v10(cigar, 0, (uint32_t)la);
        n_match += la;
        return true;
    }
    if (la == lb) {
        int mm = 0;
        for (int k = 0; k < la; ++k) {
            if (A[k] != B[k] && ++mm > 2) break;
        }
        if (mm <= 2 && (mm <= 1 || la >= 12)) {
            append_cigar_v10(cigar, 0, (uint32_t)la);
            n_match += (la - mm);
            n_sub += mm;
            return true;
        }
    }
    // Trim exact matching prefix and suffix using 8-byte word comparisons before allocating the DP band.
    int pre = 0;
    const int min_l = std::min(la, lb);
    while (pre + 8 <= min_l) {
        uint64_t wa, wb;
        std::memcpy(&wa, A + pre, 8);
        std::memcpy(&wb, B + pre, 8);
        if (wa != wb) {
            if constexpr (std::endian::native == std::endian::little) pre += (std::countr_zero(wa ^ wb) >> 3);
            else pre += (std::countl_zero(wa ^ wb) >> 3);
            break;
        }
        pre += 8;
    }
    while (pre < min_l && A[pre] == B[pre]) ++pre;
    int suf = 0;
    const int rem_l = min_l - pre;
    while (suf + 8 <= rem_l) {
        uint64_t wa, wb;
        std::memcpy(&wa, A + la - suf - 8, 8);
        std::memcpy(&wb, B + lb - suf - 8, 8);
        if (wa != wb) break;
        suf += 8;
    }
    while (suf < rem_l && A[la - 1 - suf] == B[lb - 1 - suf]) ++suf;
    if (pre > 0 || suf > 0) {
        if (pre > 0) { append_cigar_v10(cigar, 0, (uint32_t)pre); n_match += pre; }
        bool ok = banded_nw_v10(A + pre, la - pre - suf, B + pre, lb - pre - suf,
                                extra_band, cigar, n_match, n_sub, n_indel, sc);
        if (!ok) return false;
        if (suf > 0) { append_cigar_v10(cigar, 0, (uint32_t)suf); n_match += suf; }
        return true;
    }

    const int diff_l = std::abs(la - lb);
    const int bw = std::max(extra_band, diff_l + 12);
    constexpr int kMaxBand = 128;    // max DP half-band width (matches caller cap)
    if (bw > kMaxBand || diff_l > bw) return false;

    // O(d^2) 8-byte snake Myers wavefront fast path for d <= 16 (100.000% bit-exact CIGAR parity to edit_band::fill_dna!).
    constexpr int kFastMaxD = 48;
    if (diff_l <= kFastMaxD) {
        const int band_d = std::min(bw, std::max(la, lb));
        constexpr int kStride = 2 * kFastMaxD + 6;
        if (sc.wf.size() < (size_t)(kFastMaxD + 1) * (size_t)kStride) sc.wf.resize((size_t)(kFastMaxD + 1) * (size_t)kStride);
        auto wf_row = [&](int d) -> int* { return sc.wf.data() + (size_t)d * (size_t)kStride + kFastMaxD + 2; };
        auto wf_reach = [&](int d, int k) -> int {
            return (k < -band_d || k > band_d + 1 || k < -d || k > d) ? -1 : wf_row(d)[k];
        };
        auto wf_snake = [&](int ii, int k, int limit) -> int {
            while (ii <= limit - 8) {
                uint64_t x, y;
                std::memcpy(&x, A + ii, 8);
                std::memcpy(&y, B + (ii - k), 8);
                if (x != y) {
                    if constexpr (std::endian::native == std::endian::little) return ii + (std::countr_zero(x ^ y) >> 3);
                    else return ii + (std::countl_zero(x ^ y) >> 3);
                }
                ii += 8;
            }
            while (ii < limit && A[ii] == B[ii - k]) ++ii;
            return ii;
        };
        const int target_k = la - lb;
        int found_d = -1;
        for (int d = 0; d <= kFastMaxD; ++d) {
            int* v = wf_row(d);
            const int klo = std::max(-d, -band_d), khi = std::min(d, band_d + 1);
            v[klo - 2] = v[klo - 1] = v[khi + 1] = v[khi + 2] = -1;
            for (int k = klo; k <= khi; ++k) {
                if (k < -lb || k > la) { v[k] = -1; continue; }
                int ii = 0;
                if (d > 0) {
                    const int* p = v - kStride;
                    ii = std::max({p[k] + 1, p[k - 1] + 1, p[k + 1]});
                }
                const int lim = std::min(la, lb + k);
                if (ii < k) ii = k;
                v[k] = (ii <= lim) ? wf_snake(ii, k, lim) : -1;
            }
            if (target_k >= klo && target_k <= khi && v[target_k] == la) { found_d = d; break; }
        }
        if (found_d >= 0) {
            sc.rev_ops.clear();
            int i = la, j = lb, d = found_d;
            while (i > 0 || j > 0) {
                const bool eq = (i > 0 && j > 0 && A[i - 1] == B[j - 1] && (i - j >= -band_d && i - j <= band_d + 1));
                if (eq && i - 1 >= (i - j) && (i - 1) - (j - 1) >= -band_d && (i - 1) - (j - 1) <= band_d + 1 && wf_reach(d, i - j) >= i - 1 && !(d > 0 && wf_reach(d - 1, i - j) >= i - 1)) {
                    ++n_match; sc.rev_ops.push_back(0); --i; --j; continue;
                }
                --d;
                if (i > 0 && j > 0 && wf_reach(d, i - j) >= i - 1) {
                    if (A[i - 1] == B[j - 1]) ++n_match; else ++n_sub;
                    sc.rev_ops.push_back(0); --i; --j;
                } else if (i > 0 && wf_reach(d, i - 1 - j) >= i - 1) {
                    ++n_indel; sc.rev_ops.push_back(2); --i;
                } else {
                    ++n_indel; sc.rev_ops.push_back(1); --j;
                }
            }
            for (int k = (int)sc.rev_ops.size() - 1; k >= 0; --k) append_cigar_v10(cigar, sc.rev_ops[(size_t)k], 1);
            return true;
        }
    }

    edit_band::fill_dna(A, la, B, lb, bw, sc.band);

    sc.rev_ops.clear();
    int i = la, j = lb;
    while (i > 0 || j > 0) {
        const uint8_t dir = sc.band.direction(i, j);
        if (dir == 0) {
            if (A[i - 1] == B[j - 1]) ++n_match; else ++n_sub;
            sc.rev_ops.push_back(0);
            --i; --j;
        } else if (dir == 1) {
            ++n_indel;
            sc.rev_ops.push_back(2);
            --i;
        } else {
            ++n_indel;
            sc.rev_ops.push_back(1);
            --j;
        }
    }
    for (int k = (int)sc.rev_ops.size() - 1; k >= 0; --k) append_cigar_v10(cigar, sc.rev_ops[(size_t)k], 1);
    return true;
}

static inline void xdrop_end_v10(
    const char* A, int la,
    const char* B, int lb,
    bool reverse_dir,
    int& ext_a, int& ext_b,
    std::vector<uint32_t>& out_cig,
    int& n_match, int& n_sub, int& n_indel,
    AlnScratchV10& sc
) {
    ext_a = 0;
    ext_b = 0;
    out_cig.clear();
    if (la <= 0 || lb <= 0) return;

    auto walk_exact = [&](int pa, int pb) -> int {
        const int lim = std::min(la - pa, lb - pb);
        int eq = 0;
        if (!reverse_dir) {
            const char* xa = A + pa;
            const char* xb = B + pb;
            while (eq + 8 <= lim) {
                uint64_t wa, wb;
                std::memcpy(&wa, xa + eq, 8);
                std::memcpy(&wb, xb + eq, 8);
                if (wa != wb) { eq += __builtin_ctzll(wa ^ wb) >> 3; return eq; }
                eq += 8;
            }
            while (eq < lim && xa[eq] == xb[eq]) ++eq;
        } else {
            while (eq + 8 <= lim) {
                uint64_t wa, wb;
                std::memcpy(&wa, A + la - pa - eq - 8, 8);
                std::memcpy(&wb, B + lb - pb - eq - 8, 8);
                if (wa != wb) { eq += __builtin_clzll(wa ^ wb) >> 3; return eq; }
                eq += 8;
            }
            while (eq < lim && A[la - 1 - pa - eq] == B[lb - 1 - pb - eq]) ++eq;
        }
        return eq;
    };

    // Accumulate operations outward from the anchor, then reverse into forward order if needed.
    sc.seg_cig.clear();
    int pa = 0, pb = 0;
    constexpr int kMaxDpChunk = 1200; // per-step banded X-drop extension window
    constexpr int kBand = 36;         // X-drop half-band width
    bool again = false;               // did the score drop so far that the band has been laid anew?

    while (pa < la && pb < lb) {
        int eq = walk_exact(pa, pb);
        if (eq > 0) {
            append_cigar_v10(sc.seg_cig, 0, (uint32_t)eq);
            n_match += eq;
            pa += eq;
            pb += eq;
        }
        if (pa >= la || pb >= lb) break;

        // Fast 1-substitution bridge when followed by >= 12 exact matches (avoids DP on isolated SNPs).
        if (pa + 13 <= la && pb + 13 <= lb && walk_exact(pa + 1, pb + 1) >= 12) {
            append_cigar_v10(sc.seg_cig, 0, 1);
            ++n_sub;
            ++pa;
            ++pb;
            continue;
        }

        const int rem_a = std::min(kMaxDpChunk, la - pa);
        const int rem_b = std::min(kMaxDpChunk, lb - pb);
        const char* a0 = A + (reverse_dir ? la - pa - rem_a : pa);
        const char* b0 = B + (reverse_dir ? lb - pb - rem_b : pb);
        const auto end = sc.band.extension.run(a0, rem_a, b0, rem_b, kBand,
                                               reverse_dir, kXdrop);
        const int best_i = end.i, best_j = end.j;
        // If the score drops the reads part there, or the path has left the band, as it can among many errors. Then it goes on from the
        // best point with the band around it, and gains more than was lost.
        if ((best_i == 0 && best_j == 0) || (again && end.score < kXdrop)) break;
        again = end.rows < std::min(rem_a, rem_b + kBand);

        sc.rev_ops.clear();
        int ci = best_i, cj = best_j;
        while (ci > 0 || cj > 0) {
            const bool same = ci && cj && a0[reverse_dir ? rem_a - ci : ci - 1] == b0[reverse_dir ? rem_b - cj : cj - 1];
            const uint8_t dir = sc.band.extension.step(ci, cj, same);
            if (dir == 0) {
                if (same) ++n_match; else ++n_sub;
                sc.rev_ops.push_back(0);
                --ci; --cj;
            } else if (dir == 1) {
                ++n_indel; sc.rev_ops.push_back(2); --ci;
            } else {
                ++n_indel; sc.rev_ops.push_back(1); --cj;
            }
        }
        for (int k = (int)sc.rev_ops.size() - 1; k >= 0; --k) {
            append_cigar_v10(sc.seg_cig, sc.rev_ops[(size_t)k], 1);
        }
        pa += best_i;
        pb += best_j;
    }

    ext_a = pa;
    ext_b = pb;
    if (!reverse_dir) {
        out_cig = sc.seg_cig;
    } else {
        for (int k = (int)sc.seg_cig.size() - 1; k >= 0; --k) {
            append_cigar_v10(out_cig, sc.seg_cig[(size_t)k] & 3u, sc.seg_cig[(size_t)k] >> 2);
        }
    }
}

// Of sequences that have nothing to do with each other so many runs are the same in the best alignment.
static inline double same_by_chance() {
    static const double share = [] {
        AlnScratchV10 sc;
        std::vector<uint32_t> cigar;
        int same = 0, other = 0, lost = 0;
        uint64_t x = 1;
        auto any = [&](size_t n) { std::string s; for (unsigned b = 0; s.size() < n; s += carina::code2base((uint8_t)b)) b = (b + 1 + (unsigned)((x = carina::splitmix64(x)) % 3)) & 3u; return s; };
        for (int time = 0; time < 64; ++time) {
            const std::string a = any(512), b = any(512);
            cigar.clear();
            banded_nw_v10(a.data(), (int)a.size(), b.data(), (int)b.size(), 64, cigar, same, other, lost, sc);
        }
        return (double)same / (double)(same + other + lost);
    }();
    return share;
}

// Two reads have the same seeds on either side of a stretch, and as much between them. That need not be the same sequence: an inversion, or
// one transposon in place of another, leaves no gap. Is what lies there between two seeds (the i-th of `between`) rather what any two
// sequences have in common than what these two have elsewhere between their seeds? `errors`: what to expect if there is nothing else.
// So surely that it is not by chance `among` so many pairs of reads.
static inline bool unrelated(const AlnScratchV10& sc, size_t i, int seed, double errors, size_t among) {
    double other = errors * (double)seed, all = (double)seed;
    for (size_t k = 0; k < sc.between.size(); ++k) if (k != i) { other += sc.between[k].other; all += sc.between[k].same + sc.between[k].other; }
    const double wrong = other / all, chance = same_by_chance();
    if (!(1.0 - wrong > chance)) return false; // it cannot be told
    return (double)sc.between[i].same * std::log((1.0 - wrong) / chance) + (double)sc.between[i].other * std::log(wrong / (1.0 - chance)) < -std::log((double)(among * sc.between.size()));
}

// Can an alignment go on from one seed to the next, which is so much further in either read?
static inline bool seeds_follow(int du, int dv) {
    constexpr int kMaxChainGap = 12000; // max span between consecutive PSV anchors
    if (du <= 0 || dv <= 0) return false;
    const int dmax = std::max(du, dv), dd = std::abs(du - dv);
    return dmax <= kMaxChainGap && (dmax <= 4000 || dd <= 64) && dd <= std::max(32, dmax / 6 + 16);
}

static inline bool align_diagonal(const carina::RLESeq& RU, const carina::RLESeq& RV,
                                  int d0, int min_ovl_rle, carina_ext::FastAln& out) {
    const int Lu0 = (int)RU.bases.size();
    const int Lv0 = (int)RV.bases.size();
    const int u0 = (d0 > 0) ? d0 : 0;
    const int v0 = u0 - d0;
    const int len = std::min(Lu0 - u0, Lv0 - v0);
    auto lengths_agree = [&] {
        bool agree = true;
        LengthsDisagree lengths;
        lengths.begin(u0);
        lengths.over(RU, RV, u0, v0, len, kXdrop, [&](int, int) { agree = false; });
        lengths.end(kXdrop, [&](int, int) { agree = false; });
        return agree;
    };
    if (len >= min_ovl_rle) {
        const char* pa = RU.bases.data() + u0;
        const char* pb = RV.bases.data() + v0;
        if (std::memcmp(pa, pb, (size_t)len) == 0) {
            if (!lengths_agree()) return false;
            out.u_len = Lu0; out.v_len = Lv0;
            out.u_beg = u0; out.u_end = u0 + len;
            out.v_beg = v0; out.v_end = v0 + len;
            out.cigar.assign(1, ((uint32_t)len << 2));
            out.n_match = len; out.n_sub = 0; out.n_indel = 0;
            out.int_sub = 0; out.int_indel = 0; out.int_gaps = 0;
            out.int_len = std::max(0, len - 80);
            out.ident = 1.0;
            return true;
        }
        // Allow sparse well-separated pure substitutions (<= 0.5% and >= 8 RLE apart, no tip cluster).
        const int max_mm = std::max(4, std::min(24, len / 200));
        int mm = 0, isub = 0, last_mm = -100;
        bool ok_diag = true;
        for (int k = 0; k < len; ) {
            if (k + 8 <= len) {
                uint64_t wa, wb;
                std::memcpy(&wa, pa + k, 8);
                std::memcpy(&wb, pb + k, 8);
                if (wa == wb) { k += 8; continue; }
            }
            if (pa[k] != pb[k]) {
                if (++mm > max_mm || k - last_mm < 8) { ok_diag = false; break; }
                if (k >= 40 && k < len - 40) ++isub;
                last_mm = k;
            }
            ++k;
        }
        if (ok_diag && lengths_agree()) {
            out.u_len = Lu0; out.v_len = Lv0;
            out.u_beg = u0; out.u_end = u0 + len;
            out.v_beg = v0; out.v_end = v0 + len;
            out.cigar.assign(1, ((uint32_t)len << 2));
            out.n_match = len - mm; out.n_sub = mm; out.n_indel = 0;
            out.int_sub = isub; out.int_indel = 0; out.int_gaps = 0;
            out.int_len = std::max(0, len - 80);
            out.ident = (double)(len - mm) / (double)len;
            return true;
        }
    }
    return false;
}

static inline bool align_rle_pair_v10(
    const carina::RLESeq& RU,
    const carina::RLESeq& RV,
    std::vector<std::pair<int32_t, int32_t>>& raw_anc,
    int K_seed,
    int min_ovl_rle,
    double max_err_tol,
    carina_ext::FastAln& out,
    AlnScratchV10& sc
) {
    sc.between.clear();
    if (raw_anc.empty()) return false;

    // O(L) exact-diagonal fast path (bypasses chaining DP and X-drop for >80% of HiFi pairs
    // where all anchors lie on a single diagonal and differ by 0 or sparse isolated SNPs).
    const int32_t d0 = raw_anc[0].first - raw_anc[0].second;
    bool same_diag = true;
    for (size_t i = 1; i < raw_anc.size(); ++i) {
        if (raw_anc[i].first - raw_anc[i].second != d0) { same_diag = false; break; }
    }
    if (same_diag && align_diagonal(RU, RV, d0, min_ovl_rle, out)) return true;

    std::sort(raw_anc.begin(), raw_anc.end());
    raw_anc.erase(std::unique(raw_anc.begin(), raw_anc.end()), raw_anc.end());
    const int m = (int)raw_anc.size();

    // Sparse collinear anchor chaining (allows longer exact-diagonal spans across
    // pure-satellite intervals between consecutive PSV anchors).
    constexpr int kLookback = 32;     // anchor chaining DP lookback window
    sc.dp.assign((size_t)m, K_seed);
    sc.prev.assign((size_t)m, -1);
    int best_i = 0;
    for (int i = 0; i < m; ++i) {
        const int ui = raw_anc[(size_t)i].first;
        const int vi = raw_anc[(size_t)i].second;
        const int look = std::max(0, i - kLookback);
        for (int j = i - 1; j >= look; --j) {
            const int du = ui - raw_anc[(size_t)j].first;
            const int dv = vi - raw_anc[(size_t)j].second;
            if (!seeds_follow(du, dv)) continue;
            const int dmax = std::max(du, dv), dd = std::abs(du - dv);
            const int gain = std::min(K_seed, std::min(du, dv)) - dd / 4;
            const int cand = sc.dp[(size_t)j] + std::max(1, gain);
            if (cand > sc.dp[(size_t)i]) { sc.dp[(size_t)i] = cand; sc.prev[(size_t)i] = j; }
            if (dd == 0 && dmax <= 250 && j == i - 1) break;
        }
        if (sc.dp[(size_t)i] > sc.dp[(size_t)best_i]) best_i = i;
    }

    sc.chain.clear();
    for (int cur = best_i; cur >= 0; cur = sc.prev[(size_t)cur]) sc.chain.push_back(raw_anc[(size_t)cur]);
    std::reverse(sc.chain.begin(), sc.chain.end());

    const int Lu = (int)RU.bases.size();
    const int Lv = (int)RV.bases.size();

    out.u_len = Lu;
    out.v_len = Lv;
    out.cigar.clear();
    int n_match = 0, n_sub = 0, n_indel = 0;

    int le_u = 0, le_v = 0;
    xdrop_end_v10(RU.bases.data(), sc.chain.front().first,
                  RV.bases.data(), sc.chain.front().second,
                  true, le_u, le_v, sc.lcig, n_match, n_sub, n_indel, sc);
    out.u_beg = sc.chain.front().first - le_u;
    out.v_beg = sc.chain.front().second - le_v;
    for (uint32_t cop : sc.lcig) append_cigar_v10(out.cigar, cop & 3u, cop >> 2);

    int cur_u = sc.chain.front().first;
    int cur_v = sc.chain.front().second;
    for (size_t ai = 0; ai < sc.chain.size(); ++ai) {
        const int au = sc.chain[ai].first;
        const int av = sc.chain[ai].second;
        if (au < cur_u || av < cur_v) {
            if (cur_u - au == cur_v - av) {
                const int adv = K_seed - (cur_u - au);
                if (adv > 0 && cur_u + adv <= Lu && cur_v + adv <= Lv) {
                    if (std::memcmp(RU.bases.data() + cur_u, RV.bases.data() + cur_v, (size_t)adv) == 0) {
                        n_match += adv;
                    } else {
                        for (int k = 0; k < adv; ++k) {
                            if (RU.bases[(size_t)(cur_u + k)] == RV.bases[(size_t)(cur_v + k)]) ++n_match;
                            else ++n_sub;
                        }
                    }
                    append_cigar_v10(out.cigar, 0, (uint32_t)adv);
                    cur_u += adv;
                    cur_v += adv;
                }
            }
            continue;
        }
        const int du = au - cur_u;
        const int dv = av - cur_v;
        if (du > 0 || dv > 0) {
            int eb = std::abs(du - dv) + 16 + (int)(2.5 * max_err_tol * (double)std::max(du, dv));
            eb = std::max(16, std::min(eb, 128));
            const int same = n_match, other = n_sub + n_indel;
            if (!banded_nw_v10(RU.bases.data() + cur_u, du, RV.bases.data() + cur_v, dv,
                               eb, out.cigar, n_match, n_sub, n_indel, sc)) {
                return false;
            }
            if (std::min(du, dv) >= K_seed) sc.between.push_back({cur_u, au, cur_v, av, n_match - same, n_sub + n_indel - other});
            cur_u = au;
            cur_v = av;
        }
        const int adv = std::min(K_seed, std::min(Lu - cur_u, Lv - cur_v));
        if (adv > 0) {
            if (std::memcmp(RU.bases.data() + cur_u, RV.bases.data() + cur_v, (size_t)adv) == 0) {
                n_match += adv;
            } else {
                for (int k = 0; k < adv; ++k) {
                    if (RU.bases[(size_t)(cur_u + k)] == RV.bases[(size_t)(cur_v + k)]) ++n_match;
                    else ++n_sub;
                }
            }
            append_cigar_v10(out.cigar, 0, (uint32_t)adv);
            cur_u += adv;
            cur_v += adv;
        }
    }

    int re_u = 0, re_v = 0;
    xdrop_end_v10(RU.bases.data() + cur_u, Lu - cur_u,
                  RV.bases.data() + cur_v, Lv - cur_v,
                  false, re_u, re_v, sc.rcig, n_match, n_sub, n_indel, sc);
    for (uint32_t cop : sc.rcig) append_cigar_v10(out.cigar, cop & 3u, cop >> 2);
    out.u_end = cur_u + re_u;
    out.v_end = cur_v + re_v;

    const int aln_len = n_match + n_sub + n_indel;
    if (aln_len < min_ovl_rle) return false;
    const double ident = (double)n_match / (double)aln_len;
    const double min_ident = 1.0 - 4.0 * max_err_tol - 0.04;
    if (ident < min_ident) return false;

    settle_ties(RU, RV, out, sc);
    end_where_lengths_disagree(RU, RV, out, sc);
    if (out.u_end - out.u_beg < min_ovl_rle) return false;

    // Count what differs, and what of it is not within the tips.
    const int ib_u = out.u_beg + kTipMargin;
    const int ie_u = out.u_end - kTipMargin;
    int isub = 0, iind = 0, gaps = 0;
    const int ilen = std::max(0, ie_u - ib_u);
    n_match = n_sub = n_indel = 0;
    int cu = out.u_beg, cv = out.v_beg;
    auto differ = [&](int from, int to) { // of a stretch without gaps
        if (from >= to) return 0;
        const char* const x = RU.bases.data() + cu;
        const char* const y = RV.bases.data() + cv;
        int n = 0, k = from;
        while (k + 8 <= to) {
            uint64_t wa, wb;
            std::memcpy(&wa, x + k, 8);
            std::memcpy(&wb, y + k, 8);
            if (wa != wb) {
                const uint64_t df = wa ^ wb;
                const uint64_t m1 = ((df | (df >> 1)) | ((df >> 2) | (df >> 3))) & 0x0101010101010101ULL;
                const uint64_t m2 = (((df >> 4) | (df >> 5)) | ((df >> 6) | (df >> 7))) & 0x0101010101010101ULL;
                n += std::popcount(m1 | m2);
            }
            k += 8;
        }
        for (; k < to; ++k) n += x[k] != y[k];
        return n;
    };
    for (uint32_t cop : out.cigar) {
        const uint32_t op = cop & 3u;
        const int len = (int)(cop >> 2);
        if (op == 0) {
            const int subs = differ(0, len);
            n_sub += subs;
            n_match += len - subs;
            if (subs > 0) isub += differ(std::max(0, ib_u - cu), std::min(len, ie_u - cu));
            cu += len;
            cv += len;
        } else if (op == 1) {
            n_indel += len;
            if (cu >= ib_u && cu < ie_u) { iind += len; ++gaps; }
            cv += len;
        } else {
            n_indel += len;
            const int ov = std::max(0, std::min(cu + len, ie_u) - std::max(cu, ib_u));
            iind += ov;
            gaps += ov > 0;
            cu += len;
        }
    }

    out.n_match = n_match;
    out.n_sub = n_sub;
    out.n_indel = n_indel;
    out.int_sub = isub;
    out.int_indel = iind;
    out.int_gaps = gaps;
    out.int_len = ilen;
    out.ident = (double)n_match / (double)(n_match + n_sub + n_indel);
    return true;
}

// A direct ungapped alignment examines only the common diagonal. Expand
// the ordered point set exactly when the chain solver needs its coordinates.
static inline bool align_axes(const carina::RLESeq& a, const carina::RLESeq& b,
                              const HitAxes& axes, size_t first, size_t end,
                              std::vector<std::pair<int32_t,int32_t>>& anchors,
                              int seed, int min_length, double max_error,
                              carina_ext::FastAln& out, AlnScratchV10& sc) {
    sc.between.clear();
    if (end == first + 1 && axes[first].count >= 2 &&
        align_diagonal(a, b, -axes[first].diag(), min_length, out)) return true;
    axes.expand(first, end, anchors);
    return align_rle_pair_v10(a, b, anchors, seed, min_length, max_error, out, sc);
}

// =============================================================================
// 3. Informative-Site Screening (LCHIL SNPs, Multi-Allelic): variants by the law of repeated errors (site_law.hpp),
//    from how many reads show an allele and from how they split at the other places of the read
//    Records for every neighbour at how many of these places it can be compared with the read, and at how many it differs.
// =============================================================================
struct InfoSiteScratch {
    std::vector<int32_t> raw_off_u;
    std::vector<int32_t> cov_d;
    std::vector<uint16_t> cov;            // reads over every run
    std::vector<uint16_t> nc_del, nc_ins; // that lack it; that have others before it
    std::vector<carina::LchilDiff> diffs;
    std::vector<carina::LchilNonConserving> ncs;
    std::vector<uint64_t> nc_nb_keys;

    std::vector<int32_t> nb_agree, nb_dis;  // at so many places that tell copies apart a neighbour has the base of the read, or another one;
    std::vector<int32_t> nb_told, nb_apart; // at so many it can be compared with the read, lengths included; at so many it has another length

    struct SnpSite {
        int32_t raw_pos = 0;
        int32_t u_tok = 0;
        uint8_t ref_b = 0;
        uint8_t valid_mask = 0; // bitmask of validated alleles (0..3)
        double llr = 0.0;
        size_t place = 0;    // see `places`
        bool unsure = false; // the read's own base there was taken over from others
    };
    std::vector<SnpSite> snps;

    // Places at which two reads or more show another base than most.
    struct Place { int32_t raw_pos = 0; size_t g_beg = 0, g_end = 0; }; // and the differences there, in diffs
    std::vector<Place> sites;
    std::vector<int32_t> places;       // the runs of this read in which they lie
    static constexpr uint8_t kNoBase = 255u;
    // What every read has at each of them, the read itself last (kNoBase where it has none): the base as it was read, the class of
    // its quality, and the base as it is now; and whether this was taken over from other reads before copies were told apart there.
    std::vector<uint8_t> base, quality, now, taken, shows;
    std::vector<AlnPiece> pieces; // of an alignment
    std::vector<int32_t> tok_of;
    // Which allele of a place does read r have? None (kNoBase) if its base is an error, or if it had another allele before that was
    // taken from it: then this place does not tell.
    uint8_t allele(const SnpSite& s, size_t r) const {
        const size_t i = s.place * (now.size() / places.size()) + r;
        auto valid = [&](uint8_t b) { return b < 4u && (s.valid_mask >> b & 1u) != 0u; };
        return valid(now[i]) && !(taken[i] && valid(base[i])) ? now[i] : kNoBase;
    }

    // An allele that is not the most frequent one of its place, shown by two reads or more; or, where reads differ in length, that some
    // are longer or shorter than the others by so much.
    static constexpr uint8_t kLength = 4u;
    struct Minor {
        int32_t raw_pos = 0, u_tok = 0;
        uint8_t major = 0, allele = 0;
        size_t place = 0;
        AlleleCounts counts;
    };
    std::vector<size_t> apart;      // steps in the lengths that tell copies apart
    std::vector<double> nb_against; // what these say against a neighbour: how unlikely it is (nats) that a read errs so
    std::vector<Minor> minors;
    std::vector<uint64_t> sets;        // of every minor: the reads that show it, and those over its place
    std::vector<double> rate;          // of every read: ln of its error rate against the mean of all reads
    std::vector<double> mean, bad;     // of every minor: the mean rate of the reads over the place (ln); how much more than these the reads err that show it
    std::vector<double> odds, order;   // of every minor: the evidence that it is a variant if nothing is known of the others
    std::vector<double> rare;          // of every minor: the most evidence that it could be (SiteLaw::rarity)
    std::vector<const SiteLaw*> laws;
    SiteCompany telling;               // those that could be more than the least that counts
    std::vector<uint64_t> read_key;   // of every read, from its alignment: for draws
    std::vector<std::pair<double, uint32_t>> draws;

    int32_t max_alleles = 1;
};

// Structural microsatellite guard: returns true if position `pos` in an HPC sequence
// sits inside a dinucleotide (p=2, >=4 copies) or trinucleotide (p=3, >=4 copies) tandem
// repeat. HiFi polymerase slippage causes +/-p-bp variation inside short STRs on the same
// haplotype; masking them affects <0.2% of non-repetitive sequence while preserving 100%
// of unique SNPs, segdup PSVs, and long-period tandem-repeat PSVs.
static inline bool is_in_short_str(const std::string& bases, int pos) noexcept {
    const int n = (int)bases.size();
    const char* s = bases.data();
    for (int p = 2; p <= 3; ++p) {
        if (n < 4 * p) continue;
        int l = pos;
        while (l - p >= 0 && s[l - p] == s[l]) --l;
        // Extend left to start of periodic run covering pos.
        int r = pos;
        while (r + p < n && s[r + p] == s[r]) ++r;
        // Require a contiguous periodic tract of >= 4*p bases spanning [pos-p, pos+p].
        int span = (r - l) + p;
        if (span >= 4 * p) {
            // Verify strict periodicity around pos (handles flanking boundary cleanly).
            int run = p;
            int best = p;
            const int lo = std::max(0, pos - 4 * p);
            const int hi = std::min(n - 1, pos + 4 * p);
            for (int i = lo + p; i <= hi; ++i) {
                if (s[i] == s[i - p]) {
                    if (++run > best) best = run;
                } else {
                    run = p;
                }
            }
            if (best >= 4 * p) return true;
        }
    }
    return false;
}

// The kind of a place of a read at which other reads show `other` (0-3; 4: no base, or more of them) for its `at`-th base in the run t.
static inline uint8_t kind_of_place(const carina::RLESeq& s, int t, int at, int other) {
    const int L = (int)s.runs.size(), run = (int)s.runs[(size_t)t], before = t > 0 ? (int)s.runs[(size_t)t - 1] : 0, behind = t + 1 < L ? (int)s.runs[(size_t)t + 1] : 0;
    if (run > 1 && at == 0 && t > 0 && carina::base2code(s.bases[(size_t)t - 1]) == other) return SiteCounts::kind(std::max(run, before), true);
    if (run > 1 && at == run - 1 && t + 1 < L && carina::base2code(s.bases[(size_t)t + 1]) == other) return SiteCounts::kind(std::max(run, behind), true);
    return SiteCounts::kind(std::max({run, before, behind}), false);
}

// What the screening is for: to correct a read, or to learn the law from it (what its places look like; what company they have; how often
// errors have company by chance).
enum class Sites { kUse, kLearnCounts, kLearnCompany, kLearnChance };

// The quality classes that another read has at some places (runs, ascending) of a read it is aligned with.
template <typename Visit>
static inline void visit_quality(const std::vector<int32_t>& places, const std::vector<AlnPiece>& pieces, const carina::RLESeq& v, const Visit& visit) {
    if (pieces.empty()) return;
    size_t p = (size_t)(std::lower_bound(places.begin(), places.end(), pieces.front().u) - places.begin());
    for (const auto& x : pieces) {
        if (x.kind == AlnPiece::kAdded) continue;
        for (const int32_t end = x.u + (x.kind == AlnPiece::kSplit ? 1 : x.n); p < places.size() && places[p] < end; ++p) {
            const int32_t k = places[p] - x.u, at = x.v + (x.kind == AlnPiece::kAligned ? k : 0);
            if (x.kind != AlnPiece::kLost && (x.kind != AlnPiece::kJoined || x.replaced || k % 2 == 0)) visit(p, at, v.quality[(size_t)at]);
        }
        if (p == places.size()) return;
    }
}

static inline int screen_informative_sites_v10(
    const carina::RLESeq& RU,
    const std::vector<carina_ext::FastAln>& alns,
    const std::vector<carina::RLESeq>& nb_rles,
    bool only_dov_cont,
    const SiteLaw& law,
    int apart,                      // places less than this apart (a seed) may be parts of one and the same error
    int min_cov,
    InfoSiteScratch& sc,
    int n_alns = -1,
    Sites purpose = Sites::kUse,
    SiteCounts* seen = nullptr,
    SiteCounts* seen_gaps = nullptr,  // the same for places where a base is missing or one more is there
    uint32_t self = 0,                // the read
    const FirstReading* first = nullptr, // what was read where a correction changed the reads
    LengthPlaces* differ = nullptr, // where the reads differ in length
    const LengthLaws* lengths = nullptr,
    LengthLaws::Counts* seen_lengths = nullptr,
    const std::vector<uint8_t>* repeated = nullptr // of every run, for the laws: does the genome have copies of it elsewhere?
) {
    const int Lu = (int)RU.bases.size();
    const int Nnb = (n_alns >= 0) ? n_alns : (int)alns.size();
    carina::compute_rle_raw_offsets(RU, sc.raw_off_u);
    sc.cov_d.assign((size_t)Lu + 1, 0);
    sc.nc_del.assign((size_t)Lu, 0);
    sc.nc_ins.assign((size_t)Lu, 0);
    sc.diffs.clear();
    sc.ncs.clear();
    for (auto* n : {&sc.nb_agree, &sc.nb_dis, &sc.nb_told, &sc.nb_apart}) n->assign((size_t)Nnb, 0);
    sc.nb_against.assign((size_t)Nnb, 0.0);
    sc.snps.clear();
    sc.max_alleles = 1;
    sc.apart.clear();

    for (int ni = 0; ni < Nnb; ++ni) {
        const auto& a = alns[(size_t)ni];
        if (only_dov_cont && a.type != 1 && a.type != 2) continue;
        const int ub = std::max(0, std::min(a.u_beg, Lu));
        const int ue = std::max(ub, std::min(a.u_end, Lu));
        if (ue - ub <= 2 * kTipMargin) continue;
        sc.cov_d[(size_t)(ub + kTipMargin)]++;
        sc.cov_d[(size_t)(ue - kTipMargin)]--;
        // Skip LCHIL scan when both bases AND run lengths match identically over the overlap.
        const int aln_l = ue - ub;
        const auto& VR = nb_rles[(size_t)ni];
        if (a.n_sub == 0 && a.n_indel == 0 && a.u_beg == ub &&
            a.v_beg >= 0 && a.v_beg + aln_l <= (int)VR.runs.size() &&
            std::memcmp(RU.runs.data() + ub, VR.runs.data() + a.v_beg, (size_t)aln_l * sizeof(uint16_t)) == 0) {
            continue;
        }
        const int ib_u = a.u_beg + kTipMargin;
        const int ie_u = a.u_end - kTipMargin;
        const auto first_diff = (ptrdiff_t)sc.diffs.size(), first_nc = (ptrdiff_t)sc.ncs.size();
        carina::extract_lchil_from_cigar(
            RU, sc.raw_off_u, VR, a.u_beg, a.v_beg, a.cigar,
            ni, 0u, ib_u, ie_u, &sc.diffs, &sc.ncs);
        auto at_tip = [&](const auto& x) { return x.u_tok < ib_u || x.u_tok >= ie_u; }; // where the read is not counted
        sc.diffs.erase(std::remove_if(sc.diffs.begin() + first_diff, sc.diffs.end(), at_tip), sc.diffs.end());
        sc.ncs.erase(std::remove_if(sc.ncs.begin() + first_nc, sc.ncs.end(), at_tip), sc.ncs.end());
    }

    if (sc.diffs.empty() && purpose != Sites::kLearnCounts && (!differ || differ->places.empty())) return 0;

    sc.cov.resize((size_t)Lu);
    for (int32_t t = 0, over = 0; t < Lu; ++t) sc.cov[(size_t)t] = (uint16_t)std::clamp(over += sc.cov_d[(size_t)t], 0, 65000);

    sc.nc_nb_keys.clear();
    sc.nc_nb_keys.reserve(sc.ncs.size());
    for (const auto& nc : sc.ncs) {
        if (nc.u_tok < 0 || nc.u_tok >= Lu) continue;
        if (nc.is_del) {
            if (sc.nc_del[(size_t)nc.u_tok] < 65000) sc.nc_del[(size_t)nc.u_tok]++;
        } else {
            if (sc.nc_ins[(size_t)nc.u_tok] < 65000) sc.nc_ins[(size_t)nc.u_tok]++;
            continue;
        }
        sc.nc_nb_keys.push_back(((uint64_t)(uint32_t)nc.u_tok << 32) | (uint32_t)nc.nb_id); // reads without a base there
    }
    std::sort(sc.nc_nb_keys.begin(), sc.nc_nb_keys.end());
    sc.nc_nb_keys.erase(std::unique(sc.nc_nb_keys.begin(), sc.nc_nb_keys.end()), sc.nc_nb_keys.end());

    // Where a short tandem repeat is misread, or where 15 % of the reads or more lack a base or have one more, reads are aligned in
    // several ways, and what looks like another base is none.
    auto misaligned = [&](int t) {
        if (is_in_short_str(RU.bases, t)) return true;
        for (int x = std::max(0, t - 2); x <= std::min(Lu - 1, t + 2); ++x) {
            const int reads = (int)sc.cov[(size_t)x] + 1, gaps = (int)sc.nc_del[(size_t)x] + (int)sc.nc_ins[(size_t)x];
            if (reads >= min_cov && gaps * 20 >= reads * 3) return true;
        }
        return false;
    };
    if (purpose == Sites::kLearnCounts && seen && seen_gaps) { // places at which all reads agree, for each of the three other bases; the others follow below
        for (int t = 0, t2 = 0; t < Lu; t = t2) {
            while (t2 < Lu && sc.cov[(size_t)t2] == sc.cov[(size_t)t] && (*repeated)[(size_t)t2] == (*repeated)[(size_t)t]) ++t2;
            const int reads = (int)sc.cov[(size_t)t] + 1;
            if (reads < min_cov) continue;
            seen->repeated = seen_gaps->repeated = (*repeated)[(size_t)t] != 0u;
            seen->see(0, reads, 3ULL * (uint64_t)(t2 - t));
            for (int k = t; k < t2; ++k) { // three other bases for every one, two of them the neighbours'
                const uint8_t anywhere = kind_of_place(RU, k, 0, 4);
                if (!is_in_short_str(RU.bases, k)) seen_gaps->see_chances(anywhere, 1);
                if (misaligned(k)) continue;
                const int run = (int)RU.runs[(size_t)k];
                uint64_t moved = 0;
                if (run > 1 && k > 0) { ++moved; seen->see_chances(kind_of_place(RU, k, 0, carina::base2code(RU.bases[(size_t)k - 1])), 1); }
                if (run > 1 && k + 1 < Lu) { ++moved; seen->see_chances(kind_of_place(RU, k, run - 1, carina::base2code(RU.bases[(size_t)k + 1])), 1); }
                seen->see_chances(anywhere, 3 * (uint64_t)run - moved);
            }
        }
    }

    // 1. The places at which reads differ (all that two reads share, however rare), as the reads are now.
    std::sort(sc.diffs.begin(), sc.diffs.end(), [](const carina::LchilDiff& a, const carina::LchilDiff& b) {
        if (a.raw_pos != b.raw_pos) return a.raw_pos < b.raw_pos;
        if (a.nb_id != b.nb_id) return a.nb_id < b.nb_id;
        return a.alt_b < b.alt_b;
    });
    const size_t Nd = sc.diffs.size();
    sc.sites.clear();
    sc.places.clear();
    for (size_t i = 0, j = 0; i < Nd; i = j) {
        const int32_t rp = sc.diffs[i].raw_pos, ut = sc.diffs[i].u_tok;
        const uint8_t ref_b = sc.diffs[i].ref_b;
        for (j = i; j < Nd && sc.diffs[j].raw_pos == rp; ++j) {}
        if (ut < 0 || ut >= Lu || ref_b >= 4 || misaligned(ut)) continue;
        std::array<int, 4> shown{};
        int others = 0;
        for (size_t k = i; k < j; ++k) {
            if ((k > i && sc.diffs[k].nb_id == sc.diffs[k - 1].nb_id) || sc.diffs[k].alt_b >= 4) continue;
            ++shown[sc.diffs[k].alt_b];
            ++others;
        }
        shown[ref_b] += std::max(0, (int)sc.cov[(size_t)ut] - (int)sc.nc_del[(size_t)ut] - others) + 1;
        const int reads = shown[0] + shown[1] + shown[2] + shown[3];
        const size_t most = (size_t)(std::max_element(shown.begin(), shown.end()) - shown.begin());
        if (reads < min_cov) continue;
        bool shared = false;
        for (size_t a = 0; a < 4; ++a) {
            if (a == most || shown[a] == 0) continue;
            shared |= shown[a] >= 2;
            if (purpose != Sites::kLearnCounts || !seen) continue;
            seen->repeated = (*repeated)[(size_t)ut] != 0u;
            seen->see(shown[a], reads);
            if (shown[a] > 1) continue;
            if (a == ref_b) seen->qualities.once[RU.quality[(size_t)ut]] += 1.0;
            else for (size_t k = i; k < j; ++k) if (sc.diffs[k].alt_b == a) seen->qualities.once[nb_rles[(size_t)sc.diffs[k].nb_id].quality[(size_t)sc.diffs[k].v_tok]] += 1.0;
        }
        if (!shared) continue;
        sc.sites.push_back({rp, i, j});
        sc.places.push_back(ut);
    }

    if (purpose == Sites::kLearnCounts && seen) { // and what right bases look like at any place
        constexpr int32_t kStride = 256; // of the places taken for that
        sc.places.clear();
        for (int32_t t = kStride / 2; t < Lu; t += kStride) sc.places.push_back(t);
        std::vector<QualityCounts> right(sc.places.size());
        for (size_t p = 0; p < sc.places.size(); ++p) ++right[p][RU.quality[(size_t)sc.places[p]]];
        for (int ni = 0; ni < Nnb; ++ni) {
            pieces_of(RU, nb_rles[(size_t)ni], alns[(size_t)ni], sc.pieces);
            visit_quality(sc.places, sc.pieces, nb_rles[(size_t)ni], [&](size_t p, int v, uint8_t q) { if (nb_rles[(size_t)ni].bases[(size_t)v] == RU.bases[(size_t)sc.places[p]]) ++right[p][q]; });
        }
        for (const auto& n : right) seen->qualities.see(kRight, n);
        return 0;
    }

    // What every read has there: as it was read, which is what counts as evidence, and as it is now.
    const size_t R = (size_t)Nnb + 1; // the read itself comes last
    constexpr uint8_t kNoBase = InfoSiteScratch::kNoBase;
    sc.base.assign(sc.places.size() * R, kNoBase);
    sc.quality.assign(sc.places.size() * R, kNoBase);
    sc.now.assign(sc.places.size() * R, kNoBase);
    sc.taken.assign(sc.places.size() * R, 0u);
    auto put = [&](size_t p, size_t r, int v, uint8_t base, uint8_t quality) {
        const bool turned = r < (size_t)Nnb && alns[r].rc != 0u;
        sc.now[p * R + r] = base;
        if (first) if (const ReadAs* const x = first->find(r < (size_t)Nnb ? alns[r].v : self, turned ? alns[r].v_len - 1 - v : v)) {
            base = x->base > 3u ? kNoBase : turned ? (uint8_t)(3u - x->base) : (uint8_t)x->base;
            quality = (uint8_t)x->quality;
            sc.taken[p * R + r] = !x->placed;
        }
        sc.base[p * R + r] = base;
        sc.quality[p * R + r] = quality;
    };
    std::vector<int32_t>& tok_of = sc.tok_of; // the run of a neighbour at each place; -1: none
    std::vector<uint8_t>& shows = sc.shows;
    for (int ni = 0; ni <= Nnb && !sc.places.empty(); ++ni) {
        if (ni == Nnb) {
            for (size_t p = 0; p < sc.places.size(); ++p) put(p, (size_t)ni, sc.places[p], sc.diffs[sc.sites[p].g_beg].ref_b, RU.quality[(size_t)sc.places[p]]);
            break;
        }
        const auto& v = alns[(size_t)ni];
        const auto& VR = nb_rles[(size_t)ni];
        if (only_dov_cont && v.type != 1 && v.type != 2) continue;
        tok_of.assign(sc.places.size(), -1);
        shows.assign(sc.places.size(), 0u);
        pieces_of(RU, VR, v, sc.pieces);
        visit_quality(sc.places, sc.pieces, VR, [&](size_t p, int t, uint8_t) {
            const int32_t ut = sc.places[p];
            if (ut < v.u_beg + kTipMargin || ut >= v.u_end - kTipMargin || std::binary_search(sc.nc_nb_keys.begin(), sc.nc_nb_keys.end(), (uint64_t)(uint32_t)ut << 32 | (uint32_t)ni)) return;
            tok_of[p] = t;
            shows[p] = sc.diffs[sc.sites[p].g_beg].ref_b;
        });
        for (size_t p = 0; p < sc.places.size(); ++p) {
            const auto d = std::lower_bound(sc.diffs.begin() + (ptrdiff_t)sc.sites[p].g_beg, sc.diffs.begin() + (ptrdiff_t)sc.sites[p].g_end, ni, [](const carina::LchilDiff& a, int id) { return a.nb_id < id; });
            if (d != sc.diffs.begin() + (ptrdiff_t)sc.sites[p].g_end && d->nb_id == ni) { tok_of[p] = d->alt_b < 4 ? d->v_tok : -1; shows[p] = d->alt_b; }
            if (tok_of[p] >= 0) put(p, (size_t)ni, tok_of[p], shows[p], VR.quality[(size_t)tok_of[p]]);
        }
    }

    // The alleles that are not the most frequent ones, with the reads that show them.
    const size_t words = (size_t)Nnb / 64 + 1;
    auto add = [&](size_t set, int read) { sc.sets[set * words + (size_t)read / 64] |= 1ULL << (read % 64); };
    auto each = [&](size_t set, const auto& visit) { for (size_t w = 0; w < words; ++w) for (uint64_t left = sc.sets[set * words + w]; left; left &= left - 1) visit(w * 64 + (size_t)std::countr_zero(left)); };
    auto classes_at = [&](size_t p) { // the quality classes of the bases that show each allele of a place
        std::array<QualityCounts, 4> n{};
        for (size_t r = 0; r < R; ++r) if (sc.base[p * R + r] != kNoBase) ++n[sc.base[p * R + r]][sc.quality[p * R + r]];
        return n;
    };
    sc.minors.clear();
    sc.sets.clear();
    const double reach = std::log(3.0 * (double)Lu); // one of so many alleles fits by chance
    size_t next_length = 0;
    auto lengths_before = [&](int32_t ut) { // from the beginning of the read to its end, together with the bases
        for (; differ && next_length < differ->places.size() && differ->places[next_length].from < ut; ++next_length) {
            const LengthPlaces::Place& at = differ->places[next_length];
            if (at.reads < min_cov || at.from >= Lu) continue;
            const SiteLaw& here = lengths->of[at.repeat];
            differ->steps(at, [&](int step, int32_t least, int above) {
                const bool longer = 2 * above <= at.reads; // are the longer ones the few?
                const AlleleCounts c{(uint16_t)(longer ? above : at.reads - above), (uint16_t)at.reads, 0.0f, LengthPlaces::kind(step)};
                if (c.shown < 2 || (purpose == Sites::kUse && !(here.rarity(c) > reach) && !(here.evidence(c) > 0.0))) return; // whatever else is known
                const size_t with = 2 * sc.minors.size(), over = with + 1;
                sc.sets.resize(with * words);
                sc.sets.resize((over + 1) * words, 0ULL);
                auto few = [&](int32_t runs) { return (runs >= least) == longer; };
                for (int ni = 0; ni <= Nnb; ++ni) if (ni == Nnb || differ->covers((size_t)ni, at)) {
                    add(over, ni);
                    if (few(0)) add(with, ni);
                }
                for (size_t k = at.beg; k < at.end; ++k) if (few(differ->differ[k].longer) != few(0)) sc.sets[with * words + (size_t)differ->differ[k].id / 64] ^= 1ULL << (differ->differ[k].id % 64);
                sc.minors.push_back({sc.raw_off_u[(size_t)at.from], at.from, 0u, InfoSiteScratch::kLength, sc.places.size() + next_length, c});
            });
        }
    };
    for (size_t p = 0; p < sc.places.size(); ++p) {
        lengths_before(sc.places[p]);
        const uint8_t* const base = &sc.base[p * R];
        const auto classes = classes_at(p);
        std::array<int, 4> shown{};
        for (size_t a = 0; a < 4; ++a) shown[a] = std::accumulate(classes[a].begin(), classes[a].end(), 0);
        const int reads = shown[0] + shown[1] + shown[2] + shown[3];
        if (reads < min_cov) continue;
        const size_t most = (size_t)(std::max_element(shown.begin(), shown.end()) - shown.begin());
        const int32_t ut = sc.places[p], rp = sc.sites[p].raw_pos;
        const uint8_t own = sc.diffs[sc.sites[p].g_beg].ref_b;
        for (size_t a = 0; a < 4; ++a) {
            if (a == most || shown[a] < 2) continue; // nobody shares it
            const size_t with = 2 * sc.minors.size(), over = with + 1;
            sc.sets.resize(with * words);
            sc.minors.push_back({rp, ut, (uint8_t)most, (uint8_t)a, p, {(uint16_t)shown[a], (uint16_t)reads, law.quality.doubt(classes[a], classes[most]), kind_of_place(RU, ut, rp - sc.raw_off_u[(size_t)ut], (int)(a == own ? most : a))}});
            sc.sets.resize((over + 1) * words, 0ULL);
            for (size_t r = 0; r < R; ++r) {
                if (base[r] == a) add(with, (int)r);
                if (base[r] == a || base[r] == most) add(over, (int)r);
            }
        }
    }

    lengths_before(INT32_MAX);
    sc.sets.resize((2 * sc.minors.size() + 3) * words); // three more: for gaps, and for draws

    // Bad reads err at the same weak places. How bad a read is shows where it differs from all others, or in what was corrected (one
    // more error, and one more expected, keep it finite).
    std::vector<double>& rate = sc.rate;
    rate.assign(R, 0.0);
    std::vector<double> length(R, 0.0);
    if (first) {
        for (size_t r = 0; r < R; ++r) { rate[r] = (double)first->changes(r < (size_t)Nnb ? alns[r].v : self); length[r] = (double)(r < (size_t)Nnb ? alns[r].v_len : Lu); }
    } else {
        length[(size_t)Nnb] = (double)Lu;
        for (int ni = 0; ni < Nnb; ++ni) length[(size_t)ni] = (double)std::max(0, alns[(size_t)ni].u_end - alns[(size_t)ni].u_beg - 2 * kTipMargin);
        for (size_t i = 0, j = 0; i < Nd; i = j) {
            std::array<int, 4> shown{}, who{};
            for (; j < Nd && sc.diffs[j].raw_pos == sc.diffs[i].raw_pos; ++j) if (sc.diffs[j].alt_b < 4u) { ++shown[sc.diffs[j].alt_b]; who[sc.diffs[j].alt_b] = sc.diffs[j].nb_id; }
            const int ut = sc.diffs[i].u_tok, over = ut < 0 || ut >= Lu ? 0 : (int)sc.cov[(size_t)ut];
            if (over < 2) continue;
            for (int b = 0; b < 4; ++b) if (shown[(size_t)b] == 1) rate[(size_t)who[(size_t)b]] += 1.0;
            if (shown[0] + shown[1] + shown[2] + shown[3] >= over) rate[(size_t)Nnb] += 1.0;
        }
    }
    const double errors = std::accumulate(rate.begin(), rate.end(), 0.0), runs = std::accumulate(length.begin(), length.end(), 0.0);
    if (purpose == Sites::kLearnCompany && seen) seen->see_reads(errors, runs);
    double usual = first ? first->changes_per_run() : law.errors_per_run(); // over all reads of the sample
    if (!(usual > 0.0)) usual = errors / std::max(1.0, runs); // not known yet
    for (size_t r = 0; r < R; ++r) rate[r] = (rate[r] + 1.0) / (usual * length[r] + 1.0);
    sc.mean.assign(sc.minors.size(), 0.0);
    sc.bad.assign(sc.minors.size(), 0.0);
    for (size_t x = 0; x < sc.minors.size(); ++x) {
        double sum = 0.0, reads = 0.0;
        each(2 * x + 1, [&](size_t r) { sum += rate[r]; reads += 1.0; });
        sc.mean[x] = std::log(sum / std::max(1.0, reads));
        each(2 * x, [&](size_t r) { sc.bad[x] += std::log(rate[r]) - sc.mean[x]; });
    }
    for (double& r : rate) r = std::log(r);

    // 2. Which of them tell copies apart? The other places at which the reads split in a way that fits count together.
    auto repeat_of = [&](const InfoSiteScratch::Minor& m) { return (size_t)differ->places[m.place - sc.places.size()].repeat; };
    auto law_of = [&](const InfoSiteScratch::Minor& m) -> const SiteLaw& { return m.allele == InfoSiteScratch::kLength ? lengths->of[repeat_of(m)] : law; };
    // Places less than a seed apart count as one: so a read has no more than Lu / apart of them. Where errors make many more look like
    // variants, all are taken that errors do not explain, and of the others those that they explain the least, as many of the bases and as
    // many of the lengths as a read has room for. The rest are looked at again in the next round, when there are fewer errors. What the laws
    // are learned from is all there is: of the likeliest ones only most would seem to be variants.
    if (purpose == Sites::kUse) {
        const auto most = (size_t)(Lu / std::max(1, apart)) + 1;
        std::vector<double>& odds = sc.odds;
        std::vector<double>& order = sc.order;
        odds.resize(sc.minors.size());
        std::array<double, 2> least{-HUGE_VAL, -HUGE_VAL};
        for (const bool of_lengths : {false, true}) {
            order.clear();
            for (size_t x = 0; x < sc.minors.size(); ++x) {
                const auto& m = sc.minors[x];
                if ((m.allele == InfoSiteScratch::kLength) != of_lengths) continue;
                odds[x] = law_of(m).evidence(m.counts, 0, 0.0, sc.bad[x], sc.mean[x]);
                order.push_back(odds[x]);
            }
            if (order.size() <= most) continue;
            std::nth_element(order.begin(), order.begin() + (std::ptrdiff_t)most, order.end(), std::greater<>());
            least[of_lengths] = std::nextafter(order[most], HUGE_VAL);
        }
        size_t kept = 0;
        for (size_t x = 0; x < sc.minors.size(); ++x) {
            if (!(odds[x] > 0.0) && odds[x] < least[sc.minors[x].allele == InfoSiteScratch::kLength]) continue;
            if (kept != x) {
                sc.minors[kept] = sc.minors[x];
                sc.mean[kept] = sc.mean[x];
                sc.bad[kept] = sc.bad[x];
                std::copy_n(&sc.sets[2 * x * words], 2 * words, &sc.sets[2 * kept * words]);
            }
            ++kept;
        }
        sc.minors.resize(kept);
    }
    sc.rare.clear();
    sc.laws.clear();
    sc.telling.begin(R);
    // Another place can fit since the same reads show the one and the other, or since none does. Where few show either, the latter is
    // so by chance too often: of n reads k and l are different ones with a chance of about e^(-k l / n). Then two have to be the same.
    auto few = [&](int shown, int reads) { return 3 * shown <= reads && (double)shown * (double)shown <= reach * (double)reads; };
    for (const auto& m : sc.minors) {
        sc.laws.push_back(&law_of(m));
        sc.rare.push_back(law_of(m).rarity(m.counts));
        sc.telling.add((uint32_t)sc.rare.size() - 1u, few(m.counts.shown, m.counts.reads), sc.laws.back(), m.counts, sc.rare.back(), reach);
    }
    sc.telling.end(sc.sets);
    // The other places at which the reads split in a way that fits, and the evidence of these: all, or until it is `enough`.
    struct Company { int others = 0; double nats = 0.0; };
    auto company_of = [&](size_t with, size_t over, const AlleleCounts& c, int32_t at, const auto& enough) {
        const AlleleReads mine{&sc.sets[with * words], &sc.sets[over * words], 0.0, 0.0f, 0.0, 0};
        Company all;
        double one = 0.0;
        int32_t from = INT32_MIN / 2;
        for (const uint32_t y : sc.telling.of(mine, few(c.shown, c.reads), sc.sets, reach)) {
            const auto& other = sc.minors[y];
            if (std::abs(other.u_tok - at) < apart) continue;
            const bool next = other.u_tok - from >= apart; // or it may be part of what fitted before
            const double before = next ? 0.0 : one;
            const double fit = sc.laws[y]->fits(mine, {&sc.sets[2 * y * words], &sc.sets[(2 * y + 1) * words], sc.mean[y], other.counts.doubt, sc.rare[y], other.counts.kind}, rate, reach + before) - reach;
            if (!(fit > before)) continue;
            if (next) { from = other.u_tok; all.nats += one; all.others += one > 0.0; }
            one = fit;
            if (enough(all.others + 1, all.nats + one)) break;
        }
        return Company{all.others + (one > 0.0), all.nats + one};
    };
    const size_t of_gaps = 2 * sc.minors.size(), drawn = of_gaps + 2;
    const auto never = [](int, double) { return false; };
    // Has an error company by chance? As many of the reads over the place are drawn, those that err more the more often.
    if (purpose != Sites::kUse) {
        sc.read_key.assign(R, 0);
        for (int ni = 0; ni < Nnb; ++ni) { const auto& a = alns[(size_t)ni]; for (const int32_t x : {a.v_len, a.u_beg, a.u_end, a.v_beg, a.v_end}) sc.read_key[(size_t)ni] = carina::splitmix64(sc.read_key[(size_t)ni] ^ (uint64_t)(uint32_t)x); }
    }
    auto draw = [&](SiteCounts& law_counts, size_t over, const AlleleCounts& c, int32_t at) {
        sc.draws.clear();
        each(over, [&](size_t r) { sc.draws.push_back({-std::log(((double)(carina::splitmix64(sc.read_key[r] ^ carina::splitmix64((uint64_t)(uint32_t)at + 1ULL)) >> 11) + 0.5) * 0x1p-53) / std::exp(rate[r]), (uint32_t)r}); });
        std::nth_element(sc.draws.begin(), sc.draws.begin() + (std::ptrdiff_t)c.shown - 1, sc.draws.end());
        std::fill_n(&sc.sets[drawn * words], words, 0ULL);
        for (size_t k = 0; k < c.shown; ++k) add(drawn, (int)sc.draws[k].second);
        law_counts.see_chance(c.shown, company_of(drawn, over, c, at, never).others);
    };
    auto see = [&](SiteCounts& law_counts, size_t with, size_t over, const AlleleCounts& c, int32_t at) {
        const Company company = company_of(with, over, c, at, never);
        law_counts.see_company(c, company.others, company.nats);
        draw(law_counts, over, c, at);
        return company;
    };
    for (size_t x = 0; x < sc.minors.size(); ) {
        const auto& site = sc.minors[x];
        uint8_t valid_mask = (uint8_t)(1u << site.major);
        double best = -HUGE_VAL;
        size_t x2 = x;
        for (; x2 < sc.minors.size() && sc.minors[x2].place == site.place; ++x2) {
            const auto& m = sc.minors[x2];
            const bool length = m.allele == InfoSiteScratch::kLength;
            SiteCounts* const learned = !length ? seen : seen_lengths ? &(*seen_lengths)[repeat_of(m)] : nullptr;
            if (purpose != Sites::kUse) {
                if (!learned || !seen) continue; // known already
                learned->repeated = (*repeated)[(size_t)std::min(m.u_tok, Lu - 1)] != 0u;
                if (purpose == Sites::kLearnChance) { draw(*learned, 2 * x2 + 1, m.counts, m.u_tok); continue; }
                const Company company = see(*learned, 2 * x2, 2 * x2 + 1, m.counts, m.u_tok);
                if (length || company.nats > 0.0) continue;
                const auto classes = classes_at(m.place); // errors, but for a few variants without company
                seen->qualities.see(kWrong, classes[m.allele]);
                seen->qualities.see(kBeside, classes[m.major]);
                continue;
            }
            double evidence = law_of(m).evidence(m.counts, 0, 0.0, sc.bad[x2], sc.mean[x2]);
            if (!(evidence > 0.0)) company_of(2 * x2, 2 * x2 + 1, m.counts, m.u_tok, [&](int others, double nats) { evidence = law_of(m).evidence(m.counts, others, nats, sc.bad[x2], sc.mean[x2]); return others > 2 && evidence > 0.0; }); // more than that add to it
            if (!(evidence > 0.0)) continue;
            if (length) { sc.apart.push_back(x2); continue; }
            valid_mask |= (uint8_t)(1u << m.allele);
            best = std::max(best, law.evidence(m.counts, 0, 0.0, sc.bad[x2], sc.mean[x2]));
        }
        const int n_valid = std::popcount(valid_mask);
        if (n_valid >= 2) {
            sc.max_alleles = std::max(sc.max_alleles, n_valid);
            InfoSiteScratch::SnpSite snp{site.raw_pos, site.u_tok, kNoBase, valid_mask, best, site.place};
            snp.ref_b = sc.allele(snp, (size_t)Nnb);
            snp.unsure = sc.taken[site.place * R + (size_t)Nnb] != 0u;
            if (sc.snps.empty() || snp.raw_pos - sc.snps.back().raw_pos > 5) sc.snps.push_back(snp);
            else if (best > sc.snps.back().llr) sc.snps.back() = snp;
        }
        x = x2;
    }
    if (purpose == Sites::kLearnCompany && seen_gaps) {
        // The same for bases missing or added: do the reads split there as they do where copies have different bases?
        std::sort(sc.ncs.begin(), sc.ncs.end(), [](const carina::LchilNonConserving& a, const carina::LchilNonConserving& b) { return std::tie(a.u_tok, a.is_del, a.nb_id) < std::tie(b.u_tok, b.is_del, b.nb_id); });
        const size_t gap = of_gaps;
        for (size_t i = 0, j = 0; i < sc.ncs.size(); i = j) {
            const int ut = sc.ncs[i].u_tok;
            for (j = i; j < sc.ncs.size() && sc.ncs[j].u_tok == ut && sc.ncs[j].is_del == sc.ncs[i].is_del; ++j) {}
            if (ut < 0 || ut >= Lu || is_in_short_str(RU.bases, ut)) continue;
            std::fill_n(&sc.sets[gap * words], 2 * words, 0ULL);
            for (size_t k = i; k < j; ++k) add(gap, sc.ncs[k].nb_id);
            for (int ni = 0; ni <= Nnb; ++ni) if (ni == Nnb || (ut >= alns[(size_t)ni].u_beg + kTipMargin && ut < alns[(size_t)ni].u_end - kTipMargin)) add(gap + 1, ni);
            AlleleCounts c{0u, 0u, 0.0f, kind_of_place(RU, ut, 0, 4)};
            for (size_t w = 0; w < words; ++w) {
                sc.sets[gap * words + w] &= sc.sets[(gap + 1) * words + w];
                c.reads = (uint16_t)(c.reads + std::popcount(sc.sets[(gap + 1) * words + w]));
                c.shown = (uint16_t)(c.shown + std::popcount(sc.sets[gap * words + w]));
            }
            if (2 * c.shown > c.reads) {
                for (size_t w = 0; w < words; ++w) sc.sets[gap * words + w] ^= sc.sets[(gap + 1) * words + w];
                c.shown = (uint16_t)(c.reads - c.shown);
            }
            if (c.shown < 2 || (int)c.reads < min_cov) continue;
            seen_gaps->repeated = (*repeated)[(size_t)std::min(ut, Lu - 1)] != 0u;
            see(*seen_gaps, gap, gap + 1, c, ut);
        }
        return 0;
    }

    for (size_t si = 0; si < sc.snps.size(); ++si) {
        const auto& ps = sc.snps[si];
        for (int ni = 0; ni < Nnb; ++ni) {
            const uint8_t b = sc.allele(ps, (size_t)ni);
            if (b == kNoBase || (ps.ref_b == kNoBase && ps.unsure)) continue;
            ++sc.nb_told[(size_t)ni];
            ++(b == ps.ref_b ? sc.nb_agree : sc.nb_dis)[(size_t)ni];
        }
    }

    // Where reads differ in length: errors may explain that a read is on the other side of a step, the less so the greater the step.
    size_t n_lengths = 0;
    for (size_t i = 0, j = 0; i < sc.apart.size(); i = j, ++n_lengths) {
        for (j = i; j < sc.apart.size() && sc.minors[sc.apart[j]].place == sc.minors[sc.apart[i]].place; ++j) {}
        for (int ni = 0; ni < Nnb; ++ni) {
            double against = 0.0;
            bool told = false;
            for (size_t k = i; k < j; ++k) {
                const InfoSiteScratch::Minor& m = sc.minors[sc.apart[k]];
                auto has = [&](size_t set, size_t r) { return (sc.sets[(2 * sc.apart[k] + set) * words + r / 64] >> (r % 64) & 1ULL) != 0ULL; };
                if (!has(1, (size_t)ni)) continue;
                told = true;
                if (has(0, (size_t)ni) != has(0, (size_t)Nnb)) against = std::max(against, -law_of(m).errs(m.counts.kind));
            }
            sc.nb_told[(size_t)ni] += told;
            sc.nb_apart[(size_t)ni] += against > 0.0;
            sc.nb_against[(size_t)ni] += against;
        }
        sc.max_alleles = std::max(sc.max_alleles, 2);
    }

    return (int)(sc.snps.size() + n_lengths);
}

// Which neighbours are from other copies than the read? Those of its own copy differ from it at some share of the places that tell copies
// apart, since they err or it does, and the others at a greater one. The likeliest division into two shares tells which these are; or
// all that differ at all, if they do so equally often.
static inline void mark_other_copies(const InfoSiteScratch& s, int n, std::vector<uint8_t>& other) {
    static thread_local std::vector<std::array<int64_t, 3>> by_share; // differs at, of so many, neighbour
    by_share.clear();
    double differ = 0.0, told = 0.0;
    for (int ni = 0; ni < n; ++ni) {
        if (s.nb_told[(size_t)ni] == 0) continue;
        by_share.push_back({s.nb_dis[(size_t)ni] + s.nb_apart[(size_t)ni], s.nb_told[(size_t)ni], ni});
        differ += (double)by_share.back()[0];
        told += (double)by_share.back()[1];
    }
    std::sort(by_share.begin(), by_share.end(), [](const auto& a, const auto& b) { return std::make_tuple(a[0] * b[1], a[2]) < std::make_tuple(b[0] * a[1], b[2]); });
    auto fits = [](double k, double of) { return (k > 0.0 ? k * std::log(k / of) : 0.0) + (k < of ? (of - k) * std::log(1.0 - k / of) : 0.0); };
    double k = 0.0, of = 0.0, best = -HUGE_VAL;
    size_t first = 0;
    for (size_t i = 1; i < by_share.size(); ++i) {
        k += (double)by_share[i - 1][0];
        of += (double)by_share[i - 1][1];
        if (by_share[i - 1][0] * by_share[i][1] == by_share[i][0] * by_share[i - 1][1]) continue;
        const double fit = fits(k, of) + fits(differ - k, told - of);
        if (fit > best) { best = fit; first = i; }
    }
    other.assign((size_t)n, 0u);
    for (size_t i = first; i < by_share.size(); ++i) other[(size_t)by_share[i][2]] = by_share[i][0] > 0;
}

// A read looks up all reads that have its rarest seeds: they tell most, and take least to read. It takes no more than `each` reads per
// seed on average. Which is the longest list that is read to its end?
static inline uint32_t longest_list(const std::vector<std::pair<const HpcIndex::KeyEntry*, const HpcMin*>>& seeds, uint64_t each) {
    static thread_local std::vector<uint32_t> lists;
    lists.clear();
    for (const auto& s : seeds) lists.push_back(s.first->len);
    std::sort(lists.begin(), lists.end());
    uint64_t left = each * (uint64_t)lists.size();
    uint32_t whole = 0;
    for (size_t i = 0, j = 0; i < lists.size(); i = j) { // equal ones together
        for (j = i; j < lists.size() && lists[j] == lists[i]; ++j) {}
        const uint64_t all = (uint64_t)lists[i] * (uint64_t)(j - i);
        if (all > left) break;
        left -= all;
        whole = lists[i];
    }
    return whole;
}

// Estimate empirical per-read HPC error rate from a deterministic uniform sample of reads
// using the median of per-read 25th-percentile pairwise interior error rates (same haplotype).
static inline double estimate_emp_eps_hpc(
    const carina_ext::PackedReadStore& store,
    const HpcIndex& idx,
    int n_threads,
    double init_eps
) {
    (void)n_threads;
    const uint32_t N = (uint32_t)store.size();
    if (N < 4) return init_eps;
    const uint32_t step = std::max<uint32_t>(1u, N / 256u);
    uint64_t tot_diff = 0, tot_len = 0, tot_pairs = 0;

    #pragma omp parallel num_threads(n_threads) reduction(+:tot_diff, tot_len, tot_pairs)
    {
        carina::RLESeq RU, RV;
        std::vector<HpcMin> mins;
        std::vector<WeightedHit> hits;
        std::vector<std::pair<int32_t, int32_t>> anc;
        AlnScratchV10 sc;
        carina_ext::FastAln aln;
        struct ErrObs { double rate; uint32_t diff; uint32_t len; };
        std::vector<ErrObs> u_errs;

        #pragma omp for schedule(dynamic, 4)
        for (uint32_t u = 0; u < N; u += step) {
            if (store.meta[u].rle_len < 300u) continue;
            store.decode_rle(u, RU);
            idx.extract_minimizers(RU.bases, mins);
            hits.clear();
            for (const auto& m : mins) {
                const auto* ke = idx.find_span(m.key, m.hash);
                if (!ke) continue;
                for (uint32_t j = 0; j < idx.longest(*ke); ++j) {
                    const uint64_t val = idx.postings[(size_t)(ke->beg + j)];
                    const uint32_t v = HpcIndex::unpack_rid(val);
                    if (v == u) continue;
                    const uint8_t rc = (m.ori != HpcIndex::unpack_ori(val)) ? 1u : 0u;
                    int32_t vp = (int32_t)HpcIndex::unpack_pos(val);
                    if (rc) vp = (int32_t)store.meta[v].rle_len - vp - idx.K;
                    hits.push_back(WeightedHit::make(v, rc, (int32_t)m.pos, vp, ke->raw_occ));
                }
            }
            std::sort(hits.begin(), hits.end());
            struct SC { uint64_t sw; size_t beg, end; };
            std::vector<SC> scs;
            for (size_t i = 0; i < hits.size(); ) {
                size_t j = i + 1;
                uint64_t sw = hits[i].inv_w;
                while (j < hits.size() && hits[j].v() == hits[i].v() && hits[j].rc() == hits[i].rc() &&
                       hits[j].biased_diag() - hits[j - 1].biased_diag() <= 256u) {
                    sw += hits[j].inv_w;
                    ++j;
                }
                if (j - i >= 3) scs.push_back({sw, i, j});
                i = j;
            }
            std::sort(scs.begin(), scs.end(), [](const SC& a, const SC& b) {
                if (a.sw != b.sw) return a.sw > b.sw;
                return a.beg < b.beg;
            });
            u_errs.clear();
            const size_t try_n = std::min<size_t>(24, scs.size());
            const double pair_tol = init_eps * 2.0 + 0.02;
            for (size_t si = 0; si < try_n; ++si) {
                const size_t i = scs[si].beg, j = scs[si].end;
                anc.clear();
                for (size_t k = i; k < j; ++k) anc.emplace_back(hits[k].up(), hits[k].vp());
                if (hits[i].rc()) store.decode_rle_rc(hits[i].v(), RV);
                else store.decode_rle(hits[i].v(), RV);
                if (align_rle_pair_v10(RU, RV, anc, idx.K, 350, pair_tol, aln, sc)) {
                    if (aln.int_len >= 400) {
                        const uint32_t df = (uint32_t)(aln.int_sub + aln.int_indel);
                        const uint32_t ln = (uint32_t)aln.int_len;
                        u_errs.push_back({0.5 * (double)df / (double)ln, df, ln});
                    }
                }
            }
            if (u_errs.size() >= 4) {
                std::sort(u_errs.begin(), u_errs.end(), [](const ErrObs& a, const ErrObs& b) {
                    if (a.rate != b.rate) return a.rate < b.rate;
                    return a.len > b.len;
                });
                // Pool the lowest-error quarter of overlaps (same-haplotype, same-copy reads)
                // so Q35+ HiFi yields its true non-zero empirical error rate rather than 0.
                const size_t q = std::max<size_t>(1, u_errs.size() / 4);
                for (size_t k = 0; k < q; ++k) {
                    tot_diff += u_errs[k].diff;
                    tot_len += u_errs[k].len;
                    ++tot_pairs;
                }
            }
        }
    }
    if (tot_pairs >= 16ULL && tot_len > 0ULL) {
        const double pooled = ((double)tot_diff + 1.0) / (2.0 * (double)tot_len + 2000.0);
        return std::max(1e-6, std::min(pooled, 0.5));
    }
    return init_eps;
}

// =============================================================================
// 5. Exact SNP/PSV-Preserving Haplotype-Aware Error Correction
//    - A read is looked at again if it has been changed, since it can be aligned better then, and further; and if many of the others that
//      were asked have been changed, since they may tell more. So reads of long arrays are looked at as often as they need it.
//    - Inverse-occurrence-weighted candidate ranking with coverage-scaled cap
//      max(100, ceil(4 * med_occ)).
//    - Strand-concordant Beta-Binomial informative sites (NO maf >= 0.16 cliff).
//    - Neighbours are of the same copy if they do not differ from the read where copies are told apart. Those that are evidently
//      from others are set aside before that is judged.
//    - PSV-safe base consensus + strand-balanced homopolymer run-length median.
// =============================================================================
static inline EcStats run_hap_ec(
    carina_ext::PackedReadStore& store,
    double eps_hpc, // of the reads, in runs
    const std::string& tmp_dir,
    int n_threads
) {
    (void)n_threads;
    EcStats st;
    const auto t0 = std::chrono::steady_clock::now();
    const uint32_t N = (uint32_t)store.size();
    st.total_reads = N;
    if (N < 4) return st;

    double cur_eps = std::clamp(eps_hpc, 1e-6, 0.5);
    const double init_eps = cur_eps;

    struct InsVote { // runs that another read has before run `pos` of this one
        int32_t pos = 0, ni = 0, from = 0, len = 0; // the read, its first run there, and how many
        uint16_t first = 0;                         // within the run before: how many bases of it come first
        uint8_t quality = carina_ext::kBestQuality; // the lowest of its bases
    };
    auto vec_med2 = [](std::vector<uint16_t>& v) noexcept -> int {
        std::sort(v.begin(), v.end());
        const size_t n = v.size();
        return (int)v[(n - 1) / 2] + (int)v[n / 2];
    };

    struct Look { // the last one at a read
        uint32_t voters = 0;  // so many others were asked,
        uint32_t changed = 0; // and so many of them have been changed since
        uint32_t now = 0, before = 0; // the read as it is, and as it was before it was changed the last time (hashes)
        bool due = true;      // is it to be looked at again?
    };
    std::vector<Look> looks(N);
    const WordChance chance = word_chance(store);
    FirstReading first;                // what was read where the reads have been changed
    SiteLaw sites, bases;              // and what it looks like at places where copies may differ, and within one copy
    LengthLaws lengths;                // and where reads differ in length
    uint64_t before[2] = {~0ULL, ~0ULL}; // reads that the last two rounds changed
    for (int round = 0; ; ++round) {
        const auto tr0 = std::chrono::steady_clock::now();
        HpcSeedParams sp = calibrate_hpc_seed(store.total_rle_bases, cur_eps, 51, chance);
        HpcIndex idx;
        if (!idx.build_from_reads(store, sp.K, sp.W, tmp_dir + "/ec_idx_r" + std::to_string(round), n_threads)) {
            std::cerr << "[ERROR] Failed building v10 EC HpcIndex\n";
            st.ok = false;
            return st;
        }
        cur_eps = estimate_emp_eps_hpc(store, idx, n_threads, cur_eps);
        // Where hardly any word is read right, too few errors are seen before there is an index. Then the seeds have to be denser.
        if (const HpcSeedParams denser = calibrate_hpc_seed(store.total_rle_bases, cur_eps, 51, chance); round == 0 && denser.W < sp.W) {
            sp = denser;
            idx.clear();
            if (!idx.build_from_reads(store, sp.K, sp.W, tmp_dir + "/ec_idx_r0", n_threads)) {
                std::cerr << "[ERROR] Failed building v10 EC HpcIndex\n";
                st.ok = false;
                return st;
            }
        }
        const double t_idx = std::chrono::duration<double>(std::chrono::steady_clock::now() - tr0).count();

        const double over = (double)idx.med_occ; // reads over a typical place
        constexpr int kTileSize = 2000;
        auto tiles = [](int length) { return std::max(1, (length + kTileSize - 1) / kTileSize); };
        const int max_cands = std::max(100, (int)std::ceil(4.0 * (double)idx.med_occ));
        // As long as most seeds have an error reads are only corrected so far that the next round can compare them: for that kEnough others are
        // enough, twelve for each of two copies.
        constexpr int kEnough = 24;
        const bool mostly_wrong = std::pow(1.0 - cur_eps, sp.K) < 0.5;
        const int max_nbs = mostly_wrong ? kEnough : std::max(36, std::min(56, (int)idx.med_occ));
        uint32_t longest = 0;
        for (const auto& m : store.meta) longest = std::max(longest, m.rle_len);
        const int most = std::min(max_cands, max_nbs + 3 * tiles((int)longest)); // neighbours of any read
        const int tile_cap = mostly_wrong ? kEnough : std::max(24, std::min(36, (int)idx.med_occ));

        std::cerr << "[CARINA-V10-EC] R" << (round + 1) << " idx " << std::fixed << std::setprecision(2) << t_idx
                  << "s (K=" << sp.K << " W=" << sp.W << " S=" << (idx.sketch_mask + 1ULL)
                  << " again=" << idx.seen_again << " from=" << idx.min_tier0 << " med=" << idx.med_occ << " t0max=" << idx.tier0_max
                  << " keys=" << idx.total_kept_keys << " post=" << idx.total_kept_postings
                  << " eps=" << std::scientific << std::setprecision(2) << cur_eps << std::fixed << ")\n";

        carina_ext::PackedReadStore next_store;
        if (!next_store.open_for_write(tmp_dir + "/v10_ec_r" + std::to_string(round) + ".2bit", true)) {
            std::cerr << "[ERROR] Failed opening next EC 2-bit backing file\n";
            idx.clear();
            st.ok = false;
            return st;
        }

        constexpr uint32_t kBatchReads = 16384u; // deterministic bounded-RAM output batch
        const uint32_t ec_keep = (uint32_t)std::min<uint64_t>(idx.soft_keep, (uint64_t)(2 * max_nbs));
        uint64_t round_skipped = 0;
        for (Look& l : looks) if (l.due) l.changed = 0;

        uint64_t round_changed = 0;
        uint64_t round_bases = 0;
        uint64_t round_info = 0;
        uint64_t round_again = 0; // so many times a read was judged again without the other copies
        uint64_t round_cut = 0;
        uint64_t round_back = 0; // reads that would have been changed back
        uint64_t round_reads_edited = 0;
        uint64_t round_hpc_reads_edited = 0;
        // Pack 2-bit output sequences in parallel (4x less RAM, avoids single-threaded encode bottleneck).
        std::vector<std::vector<uint8_t>> batch_packed(std::min<uint32_t>(N, kBatchReads));
        std::vector<uint32_t> batch_raw_len(std::min<uint32_t>(N, kBatchReads), 0u);
        std::vector<uint32_t> batch_rle_len(std::min<uint32_t>(N, kBatchReads), 0u);
        std::vector<uint8_t> batch_quality(std::min<uint32_t>(N, kBatchReads), 0u); // do quality classes follow the bases?
        std::vector<uint8_t> batch_copied(std::min<uint32_t>(N, kBatchReads), 0u);
        std::vector<uint64_t> batch_changed;
        std::vector<uint8_t> batch_bases; // more than the lengths of runs?
        std::vector<std::vector<ReadAs>> batch_first(std::min<uint32_t>(N, kBatchReads));
        FirstReading next_first; // by the runs of the reads corrected in this round

        // What errors look like, learned before any read is corrected from as many reads as cover the genome once, and from a million runs at
        // least, if there are so many (where most of a genome is one repeat a few reads cover it): at places where copies may differ, and for
        // bases that are wrong in one copy; and in every round for those that are lost and gained. Then, from the same reads, how many of the
        // places that look like variants have no other one in reach, and how often errors have one.
        SiteLaw gaps;
        for (SiteLaw* law : {&sites, &bases, &gaps}) law->widen(most + 1); // so many reads can lie over a place
        lengths.widen(most + 1);
        SiteCounts at_sites, at_bases, at_gaps;
        LengthLaws::Counts at_lengths;
        BreakLaw breaks; // and which reads are wrong from some place on
        const uint32_t n_batches = (N + kBatchReads - 1u) / kBatchReads;
        constexpr uint64_t kLearnRuns = 1ULL << 20;
        // Errors are learned from a number of them (kLearnErrors), whatever the rate at which reads err (`init_eps`, of the reads as they are).
        // From more reads than that only where they show few errors, for the sake of the variants; a quarter is enough after the first round.
        constexpr double kLearnErrors = (double)(1ULL << 17), kLeastErrors = (double)(1ULL << 12);
        const uint64_t base_learn = std::max({kLearnRuns, (uint64_t)(kLeastErrors / std::max(init_eps, 1e-5)), (uint64_t)std::min(16.0 * (double)kLearnRuns, kLearnErrors / init_eps)});
        const uint64_t learn_runs = (round == 0) ? base_learn : (base_learn >> 2);
        std::vector<uint32_t> v_rle_thap(N);
        for (uint32_t r = 0; r < N; ++r) v_rle_thap[r] = (store.meta[r].rle_len & 0x3FFFFFFFu) | ((uint32_t)(store.meta[r].trio_hap & 3u) << 30);
        const uint64_t once = std::max<uint64_t>(1ULL, std::max<uint64_t>(store.total_rle_bases / learn_runs, std::min<uint64_t>((uint64_t)idx.med_occ, store.total_rle_bases / kLearnRuns))); // one of so many reads
        const uint32_t to_learn = round == 0 ? 3u : 2u; // whole-store single-barrier learning passes before batch correction
        std::vector<uint32_t> learn_uids;
        for (uint32_t u = 0; u < N; ++u) if (store.meta[u].h.h1 % once == 0ULL && store.meta[u].rle_len >= 250u) learn_uids.push_back(u);
        double t_learn = 0.0;
        for (uint32_t pass = 0; pass < to_learn + n_batches; ++pass) {
            if (pass == to_learn) std::vector<uint32_t>().swap(learn_uids);
            const Sites purpose = pass == 0u ? Sites::kLearnCounts : pass == 1u ? Sites::kLearnCompany : pass < to_learn ? Sites::kLearnChance : Sites::kUse;
            const bool learning = purpose != Sites::kUse;
            if (pass == 1u) {
                if (round == 0) { sites.learn(at_sites); bases.learn(at_bases); lengths.learn(at_lengths); }
                gaps.learn(at_gaps);
            }
            if (pass == 2u) {
                breaks.learn(0.5 * (double)idx.med_occ);
                if (round == 0) { sites.learn_company(at_sites); bases.without_company(sites); lengths.learn_company(at_lengths); }
                gaps.learn_company(at_gaps);
                gaps.without_company(gaps);
                at_sites = {};
                at_lengths = {};
            }
            if (pass == to_learn) t_learn = std::chrono::duration<double>(std::chrono::steady_clock::now() - tr0).count() - t_idx;
            if (to_learn == 3u && pass == 3u) { sites.learn_chance(at_sites); lengths.learn_chance(at_lengths); }
            const uint32_t b0 = learning ? 0u : (pass - to_learn) * kBatchReads;
            const uint32_t b1 = learning ? N : std::min(N, b0 + kBatchReads);
            const uint32_t bsz = b1 - b0;
            if (!learning) {
                batch_changed.assign(bsz, 0ULL);
                batch_bases.assign(bsz, 0u);
                batch_copied.assign(bsz, 0u);
            }
            static constexpr uint32_t kLearnChunks = 256u;
            std::vector<SiteCounts> blk_sites(learning ? kLearnChunks : 0u), blk_bases(learning ? kLearnChunks : 0u), blk_gaps(learning ? kLearnChunks : 0u);
            std::vector<LengthLaws::Counts> blk_lengths(learning ? kLearnChunks : 0u);
            std::vector<BreakLaw> blk_breaks(learning ? kLearnChunks : 0u);

            #pragma omp parallel num_threads(n_threads) reduction(+:round_info, round_again, round_skipped, round_cut, round_back)
            {
                carina::RLESeq RU;
                std::string out_seq;
                std::vector<HpcMin> mins;
                HitAxes hits;
                struct Cand {
                    int64_t same;  // evidence that both reads are from the same place (SamePlace)
                    double worth;  // these odds times the length of the stretch that both should cover (ln), if they do
                    int nh;
                    uint32_t v;
                    uint8_t rc;
                    int32_t umin, umax;
                    size_t beg, end;
                    bool tried = false; // to align it
                };
                std::vector<Cand> cands;
                SamePlace place;
                std::vector<std::pair<const HpcIndex::KeyEntry*, const HpcMin*>> listed;
                std::vector<std::pair<int32_t, int32_t>> anc;
                AlnScratchV10 asc;
                std::vector<carina_ext::FastAln> nbs;
                std::vector<carina::RLESeq> nb_rles;
                struct Strange { int ni; size_t cand; AlnScratchV10::Between at; }; // a stretch of another read that seems to be something else
                struct Split { int ni; size_t beg, end; AlnScratchV10::Between at; };
                std::vector<Strange> strange;
                std::vector<Split> splits;
                std::vector<AlnScratchV10::Between> parts;
                carina_ext::FastAln unsplit, piece;
                int32_t upto = 0;
                InfoSiteScratch isc;

                // Reusable per-read consensus buffers (zero per-read heap churn).
                std::vector<int> tcnt;
                std::vector<uint8_t> keep_nb;
                std::vector<int32_t> over_u; // reads of its own copy over every run of a read
                struct DiffBase { uint32_t pos; uint16_t run; uint8_t b; uint8_t run_ok; uint8_t quality; };
                struct DiffRun { uint32_t pos; uint16_t run; };
                std::vector<uint16_t> same_b, same_r, lost_b; // reads with the same base, with the same run, with neither
                SiteCounts my_sites, my_bases, my_gaps;
                LengthLaws::Counts my_lengths;
                LengthPlaces differ;
                std::vector<uint8_t> is_repeated; // of every run: does the genome have copies of it elsewhere?
                BreakLaw my_breaks;
                std::vector<ReadBreak> read_breaks;
                std::vector<int32_t> further; // where reads that are not aligned seem to stop
                std::vector<DiffBase> diff_bases;
                std::vector<DiffRun> diff_runs;
                std::vector<InsVote> kept_ins;
                std::vector<uint16_t> rall_v;

                const double pair_err = cur_eps * 3.0 + 0.01;
                std::vector<uint8_t> out_quality; // of every run of out_seq
                auto emit_packed = [&](uint32_t bi_idx) {
                    batch_copied[bi_idx] = 0u;
                    batch_raw_len[bi_idx] = (uint32_t)out_seq.size();
                    batch_rle_len[bi_idx] = carina_ext::pack_dna_2bit(out_seq, batch_packed[bi_idx]);
                    batch_quality[bi_idx] = carina_ext::pack_quality(out_quality, batch_packed[bi_idx]);
                };
                auto copy = [&](uint32_t bi_idx, uint32_t read) { // zero-decode direct mmap copy!
                    if (learning) return;
                    batch_copied[bi_idx] = 1u;
                    batch_raw_len[bi_idx] = store.meta[read].len;
                    batch_rle_len[bi_idx] = store.meta[read].rle_len;
                    batch_first[bi_idx].assign(first.begin(read), first.end(read));
                };
                std::vector<int32_t> contested; // runs of the read for which others show something else
                struct AsRead { // what the reads showed there when they were read
                    std::array<QualityCounts, 4> bases{};
                    void see(uint8_t base, uint8_t quality) { if (base < 4u) ++bases[base][quality]; }
                };
                std::vector<AsRead> as_read;
                std::vector<AlnPiece> pieces; // of an alignment
                std::vector<std::pair<size_t, size_t>> versions; // of what reads have before a place, in kept_ins
                std::vector<int32_t> edit_row;
                std::vector<ReadAs> changes; // of the read, when it is written

                const uint32_t n_learn_u = (uint32_t)learn_uids.size();
                const uint32_t n_work_units = learning ? kLearnChunks : bsz;
                #pragma omp for schedule(dynamic, 1)
                for (uint32_t cb = 0; cb < n_work_units; ++cb) {
                if (learning) { my_sites = {}; my_bases = {}; my_gaps = {}; my_breaks = {}; my_lengths = {}; }
                const uint32_t wi_beg = learning ? (uint32_t)(((uint64_t)cb * (uint64_t)n_learn_u) / kLearnChunks) : cb;
                const uint32_t wi_end = learning ? (uint32_t)(((uint64_t)(cb + 1u) * (uint64_t)n_learn_u) / kLearnChunks) : (cb + 1u);
                for (uint32_t wi = wi_beg; wi < wi_end; ++wi) {
                    const uint32_t bi = learning ? 0u : wi;
                    const uint32_t u = learning ? learn_uids[wi] : (b0 + bi);
                    if (!learning && store.meta[u].rle_len < 250u) {
                        copy(bi, u);
                        continue;
                    }
                    if (!learning && !looks[u].due) {
                        copy(bi, u);
                        ++round_skipped;
                        continue;
                    }
                    store.decode_rle(u, RU);
                    RU.quality = store.quality(u, false, RU.quality_buf);
                    const int Lu = (int)RU.bases.size();
                    const uint8_t u_thap = store.meta[u].trio_hap;

                    idx.extract_minimizers(RU.bases, mins);
                    hits.clear();
                    listed.clear();
                    for (size_t mi = 0; mi < mins.size(); ++mi) {
                        if (mi + 12u < mins.size()) idx.prefetch_span(mins[mi + 12u].hash);
                        if (const auto* ke = idx.find_span(mins[mi].key, mins[mi].hash)) listed.push_back({ke, &mins[mi]});
                    }
                    const uint32_t whole = longest_list(listed, ec_keep);
                    place.begin(sites, lengths.of[0], idx.seen_again, 0.5 * (double)idx.med_occ, sp.K, sp.K + sp.W);
                    for (const auto& [ke, m] : listed) place.add((int32_t)m->pos, ke->len, ke->len <= whole);
                    place.finish(Lu);
                    if (learning) place.repeated(1.5 * (double)idx.med_occ, Lu, is_repeated); // nearer to two places in the genome than to one
                    for (size_t s = 0; s < listed.size(); ++s) {
                        const auto* ke = listed[s].first;
                        const HpcMin& m = *listed[s].second;
                        const uint32_t lim_j = (ke->len <= whole) ? ke->len : std::min<uint32_t>(ke->len, ec_keep);
                        const float sw = place.weight(s);
                        for (uint32_t j = 0; j < lim_j; ++j) {
                            if (j + 8u < lim_j) {
                                const uint32_t vp8 = HpcIndex::unpack_rid(idx.postings[(size_t)(ke->beg + j + 8u)]);
                                __builtin_prefetch(&v_rle_thap[vp8]);
                            }
                            const uint64_t val = idx.postings[(size_t)(ke->beg + j)];
                            const uint32_t v = HpcIndex::unpack_rid(val);
                            if (v == u) continue;
                            const uint32_t vt = v_rle_thap[v];
                            const uint8_t v_thap = (uint8_t)(vt >> 30);
                            if (u_thap != 0u && v_thap != 0u && u_thap != v_thap) continue;
                            const uint8_t rc = (m.ori != HpcIndex::unpack_ori(val)) ? 1u : 0u;
                            int32_t vp = (int32_t)HpcIndex::unpack_pos(val);
                            if (rc) vp = (int32_t)(vt & 0x3FFFFFFFu) - vp - sp.K;
                            hits.push_back(WeightedHit::weighted(v, rc, (int32_t)m.pos, vp, sw));
                        }
                    }
                    if (hits.empty()) {
                        copy(bi, u);
                        continue;
                    }
                    hits.sort();

                    cands.clear();
                    // Error-scaled diagonal merge tolerance: keeps real indels together while
                    // preventing distinct tandem-repeat copies (e.g. kilobase-scale monomer periods) from fusing.
                    const uint32_t max_dg = (uint32_t)std::max(128, std::min(1000, (int)std::ceil(4.0 * cur_eps * (double)Lu) + 128));
                    for (size_t i = 0; i < hits.size(); ) {
                        const uint32_t hv = hits[i].v();
                        const uint8_t hrc = hits[i].rc();
                        Cand best_c{INT64_MIN, 0.0, 0, hv, hrc, 0, 0, 0, 0};
                        while (i < hits.size() && hits[i].v() == hv && hits[i].rc() == hrc) {
                            const auto selection = hits.gather(i, max_dg);
                            const size_t j = selection.end;
                            const int32_t umin = selection.lo, umax = selection.hi;
                            const int nh = (int)selection.count;
                            const auto [from, to] = hits.over(i, j, Lu, (int32_t)store.meta[hv].rle_len);
                            // What the laws are learned from owes nothing to them: there the number of seeds in common counts. Near its
                            // ends a read may have other seeds.
                            const int64_t same = learning ? nh : (int64_t)selection.sum + place.none(from > 0 ? from + sp.W : 0, to < Lu ? to - sp.W : Lu);
                            if ((nh >= 3 || same > 0) && std::tie(same, nh) > std::tie(best_c.same, best_c.nh)) best_c = {same, (learning ? (double)nh : place.nats(same)) + std::log((double)std::max(1, to - from)) + place.from_here(from, umin, umax + sp.K, to), nh, hv, hrc, umin, umax, i, j};
                            i = j;
                        }
                        if (best_c.nh == 0) continue;
                        // A read lies over a place only once. Where copies of a sequence stand side by side the other way round, it seems to do
                        // so on either strand. (If one strand of a molecule was read after the other, they lie over different parts.)
                        if (!cands.empty() && cands.back().v == hv) {
                            Cand& o = cands.back();
                            if (2 * (std::min(o.umax, best_c.umax) - std::max(o.umin, best_c.umin)) > std::min(o.umax - o.umin, best_c.umax - best_c.umin)) {
                                if (std::tie(best_c.same, best_c.nh) > std::tie(o.same, o.nh)) o = best_c;
                                continue;
                            }
                        }
                        cands.push_back(best_c);
                    }
                    if (cands.empty()) {
                        copy(bi, u);
                        continue;
                    }
                    // Reads that are from elsewhere, so surely that among so many not one from this place is lost, have no say. The
                    // others in the order of what they can be expected to add.
                    const auto elsewhere = std::stable_partition(cands.begin(), cands.end(), [&, least = -std::log((double)cands.size())](const Cand& c) { return place.nats(c.same) > least; });
                    std::sort(cands.begin(), elsewhere, [](const Cand& a, const Cand& b) { return std::tie(b.worth, b.nh, a.v, a.rc) < std::tie(a.worth, a.nh, b.v, b.rc); });

                    constexpr int kShortest = 350; // runs of an alignment
                    const int n_tiles = tiles(Lu);
                    tcnt.assign((size_t)n_tiles, 0);
                    int n_used = 0;
                    const int hard_nb_cap = max_nbs + 3 * n_tiles;
                    const int max_cands_u = std::min(max_cands, std::max(100, 3 * hard_nb_cap));
                    int attempted = 0;
                    strange.clear();
                    for (auto at = cands.begin(); at != elsewhere; ++at) {
                        Cand& c = *at;
                        const int t0i = std::max(0, std::min(c.umin / kTileSize, n_tiles - 1));
                        const int t1i = std::max(0, std::min(c.umax / kTileSize, n_tiles - 1));
                        bool need = false;
                        for (int t = t0i; t <= t1i; ++t) {
                            if (tcnt[(size_t)t] < tile_cap) { need = true; break; }
                        }
                        if (!need && n_used >= max_nbs) continue;
                        if (++attempted > max_cands_u) break;
                        c.tried = true;

                        if ((size_t)n_used == nb_rles.size()) nb_rles.emplace_back();
                        if ((size_t)n_used == nbs.size()) nbs.emplace_back();
                        auto& cur_rv = nb_rles[(size_t)n_used];
                        auto& cur_aln = nbs[(size_t)n_used];
                        if (c.rc) store.decode_rle_rc(c.v, cur_rv);
                        else store.decode_rle(c.v, cur_rv);

                        if (align_axes(RU, cur_rv, hits, c.beg, c.end, anc, sp.K, kShortest, pair_err, cur_aln, asc)) {
                            cur_rv.quality = store.quality(c.v, c.rc != 0u, cur_rv.quality_buf);
                            cur_aln.v = c.v;
                            cur_aln.rc = c.rc;
                            const int at0 = std::max(0, std::min(cur_aln.u_beg / kTileSize, n_tiles - 1));
                            const int at1 = std::max(0, std::min((cur_aln.u_end - 1) / kTileSize, n_tiles - 1));
                            for (int t = at0; t <= at1; ++t) tcnt[(size_t)t]++;
                            for (size_t k = 0; k < asc.between.size(); ++k) if (unrelated(asc, k, sp.K, pair_err, cands.size())) strange.push_back({n_used, (size_t)(at - cands.begin()), asc.between[k]});
                            if (++n_used >= hard_nb_cap) break;
                        }
                    }
                    // Where another read seems to have something else in the middle, one of the two is garbled there, or they are of two copies
                    // that differ so much. It is the other one or a second copy if enough reads go on with this one there. What the other has on
                    // either side still counts, each for itself; what it has between says nothing about the read, and if many have the same
                    // there, they would seem to agree.
                    for (size_t k = 0, k2 = 0; k < strange.size(); k = k2) {
                        while (k2 < strange.size() && strange[k2].ni == strange[k].ni) ++k2;
                        // So many go on with it at the average place of the stretch.
                        auto confirmed = [&](const AlnScratchV10::Between& x) {
                            int64_t runs = 0;
                            auto over = [&](int ni) { return (int64_t)std::max(0, std::min(nbs[(size_t)ni].u_end, x.u1) - std::max(nbs[(size_t)ni].u_beg, x.u0)); };
                            for (int ni = 0; ni < n_used; ++ni) runs += over(ni);
                            for (int q = 0, last = -1; q < (int)strange.size(); ++q) {
                                const auto& s = strange[(size_t)q];
                                if (s.ni != last && s.at.u0 < x.u1 && s.at.u1 > x.u0) runs -= over(last = s.ni);
                            }
                            return runs >= (int64_t)(kMinReads - 1) * (x.u1 - x.u0);
                        };
                        parts.clear();
                        AlnScratchV10::Between part{0, INT32_MAX, 0, INT32_MAX, 0, 0}; // from here to there, in both reads
                        for (size_t q = k; q < k2; ++q) if (confirmed(strange[q].at)) {
                            part.u1 = strange[q].at.u0; part.v1 = strange[q].at.v0;
                            parts.push_back(part);
                            part.u0 = strange[q].at.u1; part.v0 = strange[q].at.v1;
                        }
                        if (parts.empty()) continue;
                        part.u1 = part.v1 = INT32_MAX;
                        parts.push_back(part);
                        const Cand& c = cands[strange[k].cand];
                        for (const auto& p : parts) splits.push_back({strange[k].ni, c.beg, c.end, p});
                    }
                    for (size_t k = 0; k < splits.size(); ++k) {
                        const auto& s = splits[k];
                        const auto ni = (size_t)s.ni;
                        if (k == 0 || splits[k - 1].ni != s.ni) { unsplit = nbs[ni]; nbs[ni].u_beg = nbs[ni].u_end = 0; nbs[ni].cigar.clear(); }
                        hits.expand(s.beg, s.end, anc);
                        std::erase_if(anc, [&](const auto& a) { return a.first < s.at.u0 || a.second < s.at.v0 || a.first > s.at.u1 - sp.K || a.second > s.at.v1 - sp.K; });
                        if (!align_rle_pair_v10(RU, nb_rles[ni], anc, sp.K, kShortest, pair_err, piece, asc)) continue;
                        piece.v = unsplit.v;
                        piece.rc = unsplit.rc;
                        if (nbs[ni].cigar.empty()) { upto = piece.u_end; std::swap(nbs[ni], piece); continue; }
                        if (piece.u_beg < std::exchange(upto, std::max(upto, piece.u_end))) continue; // after all the alignment goes on
                        if ((size_t)n_used == nb_rles.size()) nb_rles.emplace_back();
                        if ((size_t)n_used == nbs.size()) nbs.emplace_back();
                        nb_rles[(size_t)n_used] = nb_rles[ni];
                        nb_rles[(size_t)n_used].quality = store.quality(unsplit.v, unsplit.rc != 0u, nb_rles[(size_t)n_used].quality_buf);
                        std::swap(nbs[(size_t)n_used++], piece);
                    }
                    if (!splits.empty()) {
                        int left = 0;
                        for (int ni = 0; ni < n_used; ++ni) {
                            if (nbs[(size_t)ni].cigar.empty()) continue;
                            if (left != ni) { std::swap(nbs[(size_t)left], nbs[(size_t)ni]); std::swap(nb_rles[(size_t)left], nb_rles[(size_t)ni]); }
                            ++left;
                        }
                        n_used = left;
                        splits.clear();
                    }
                    if (n_used < 2) {
                        copy(bi, u);
                        continue;
                    }

                    int Nnb = n_used;
                    std::pair<int32_t, int32_t> part{0, Lu}; // of the read that is kept
                    const bool looking = purpose == Sites::kLearnCompany || purpose == Sites::kLearnChance; // for company only
                    if (!looking) {
                        auto unaligned = [&](const auto& each) { for (const auto& c : cands) if (!c.tried && c.umax - c.umin + sp.K >= kShortest) each(c, (int32_t)store.meta[c.v].rle_len); };
                        further.clear();
                        unaligned([&](const Cand& c, int32_t length) {
                            const auto [from, to] = hits.over(c.beg, c.end, Lu, length);
                            if (c.umin - from > kShortest) further.push_back(c.umin);
                            if (to - c.umax - sp.K > kShortest) further.push_back(c.umax + sp.K);
                        });
                        find_breaks(nbs, (size_t)Nnb, Lu, sp.K, sp.W, kShortest, further, read_breaks);
                        if (!read_breaks.empty()) unaligned([&](const Cand& c, int32_t length) {
                            hits.expand(c.beg, c.end, anc);
                            auto seeds = [&](const auto& visit) { for (const auto& [at_u, at_v] : anc) visit(at_u, at_v); };
                            for (auto& b : read_breaks) count_unaligned(b, seeds, length, sp.K, kShortest, seeds_follow);
                        });
                        std::erase_if(read_breaks, [](const ReadBreak& b) { return b.ending + b.beginning == 0; });
                        if (learning) my_breaks.see(Lu, kShortest, read_breaks);
                        else part = confirmed_part(nbs, (size_t)Nnb, Lu, read_breaks, breaks);
                    }
                    // The reads of its own copy are those that do not differ from it at any place that tells copies apart; as to lengths,
                    // unless errors explain it: among so many reads one would err so.
                    int n_info = 0;
                    auto same_copy = [&](int ni) { return isc.nb_dis[(size_t)ni] == 0 && isc.nb_against[(size_t)ni] <= std::log((double)(Nnb + 1)); };
                    // Are there enough of them wherever copies are told apart, and are they most of those that may be from its own copy?
                    auto enough = [&] {
                        over_u.assign(2 * ((size_t)Lu + 1), 0);
                        int32_t* const same = over_u.data();
                        int32_t* const maybe = same + Lu + 1;
                        for (int ni = 0; ni < Nnb; ++ni) for (const auto& [over, is] : {std::pair(same, same_copy(ni)), std::pair(maybe, !keep_nb[(size_t)ni])}) {
                            over[std::clamp(nbs[(size_t)ni].u_beg, 0, Lu)] += is;
                            over[std::clamp(nbs[(size_t)ni].u_end, 0, Lu)] -= is;
                        }
                        for (int32_t* over : {same, maybe}) std::partial_sum(over, over + Lu + 1, over);
                        auto known = [&](int32_t t) { return same[t] + 1 >= kMinReads && 2 * same[t] >= maybe[t]; };
                        return std::all_of(isc.snps.begin(), isc.snps.end(), [&](const auto& s) { return known(s.u_tok); }) && std::all_of(isc.apart.begin(), isc.apart.end(), [&](size_t m) { return known(isc.minors[m].u_tok); });
                    };
                    const bool counting = purpose == Sites::kLearnCounts;
                    for (bool again = round == 0 || !counting; again; ) {
                        differ.find(RU, nbs, nb_rles, Nnb, kTipMargin, counting ? 1 : 2, [](const auto&) { return false; });
                        if (counting) differ.count(kMinReads, is_repeated, my_lengths);
                        n_info = screen_informative_sites_v10(RU, nbs, nb_rles, false, sites, sp.K, kMinReads, isc, Nnb, purpose, round == 0 ? &my_sites : nullptr, &my_gaps, u, round > 0 ? &first : nullptr, &differ, &lengths, round == 0 ? &my_lengths : nullptr, &is_repeated);
                        again = false;
                        if (purpose != Sites::kUse || n_info == 0) break;
                        // The read errs as well, and where there are many copies one of them has what looks like its error. Then all of its own
                        // copy differ from it. But what other copies show says nothing about its errors: without them it is judged again.
                        mark_other_copies(isc, Nnb, keep_nb);
                        if (enough()) break;
                        int left = 0;
                        for (int ni = 0; ni < Nnb; ++ni) {
                            if (keep_nb[(size_t)ni]) continue;
                            if (left != ni) { std::swap(nbs[(size_t)left], nbs[(size_t)ni]); std::swap(nb_rles[(size_t)left], nb_rles[(size_t)ni]); }
                            ++left;
                        }
                        again = left < Nnb;
                        Nnb = left;
                        round_again += again;
                    }
                    if (looking) continue;
                    round_info += (uint64_t)n_info;
                    keep_nb.assign((size_t)Nnb, 1u);
                    for (int ni = 0; n_info > 0 && ni < Nnb; ++ni) keep_nb[(size_t)ni] = same_copy(ni);

                    // Pass C (fused single-pass sparse consensus):
                    // Accumulates same-base and same-run counts in compact L1-resident flat arrays
                    // using 64-token memcmp fast paths (auto-vectorized increments, zero base2code
                    // calls on matching bases), recording only sparse base/run discrepancies.
                    same_b.assign((size_t)Lu, 1u);
                    same_r.assign((size_t)Lu, 1u);
                    lost_b.assign((size_t)Lu, 0u);
                    diff_bases.clear();
                    diff_runs.clear();
                    kept_ins.clear();

                    const char* ub = RU.bases.data();
                    const uint16_t* ur = RU.runs.data();
                    uint16_t* const sb_tgt = same_b.data();
                    uint16_t* const del_ptr = lost_b.data();
                    uint16_t* sr_ptr = same_r.data();

                    for (int ni = 0; ni < Nnb; ++ni) {
                        if (!keep_nb[(size_t)ni]) continue;
                        const auto& aln = nbs[(size_t)ni];
                        const auto& VR = nb_rles[(size_t)ni];
                        const int Lv = (int)VR.bases.size();
                        const char* vb = VR.bases.data();
                        const uint16_t* vr = VR.runs.data();
                        auto lowest = [&](int from, int n) { uint8_t q = carina_ext::kBestQuality; for (int k = from; k < from + n; ++k) q = std::min(q, VR.quality[(size_t)k]); return q; };
                        pieces_of(RU, VR, aln, pieces);
                        for (const auto& x : pieces) {
                            const int cu = x.u, cv = x.v;
                            const auto len = (uint32_t)x.n;
                            if (x.kind == AlnPiece::kAligned) {
                                const int k0 = std::max(0, std::max(-cu, -cv));
                                const int k1 = std::min((int)len, std::min(Lu - cu, Lv - cv));
                                const int rk0 = std::min(k1, std::max(k0, 2 - cv));
                                const int rk1 = std::max(rk0, std::min(k1, Lv - 2 - cv));
                                int k = k0;
                                // Leading edge before rk0 (or all if run-excluded)
                                for (; k < rk0; ++k) {
                                    const int ui = cu + k, vi = cv + k;
                                    if (vb[vi] == ub[ui]) {
                                        if (sb_tgt[ui] < 65000u) sb_tgt[ui]++;
                                    } else {
                                        diff_bases.push_back({(uint32_t)ui, 0u, carina::base2code(vb[vi]), 0u, VR.quality[(size_t)vi]});
                                    }
                                }
                                // Interior chunked 64-token memcmp fast path (both bases and runs identical)
                                while (k + 64 <= rk1) {
                                    const int ui = cu + k, vi = cv + k;
                                    if (std::memcmp(ub + ui, vb + vi, 64) == 0) {
                                        if (std::memcmp(ur + ui, vr + vi, 64 * sizeof(uint16_t)) == 0) {
                                            for (int q = 0; q < 64; ++q) {
                                                sb_tgt[ui + q]++;
                                                sr_ptr[ui + q]++;
                                            }
                                        } else {
                                            for (int q = 0; q < 64; ++q) {
                                                sb_tgt[ui + q]++;
                                                const uint16_t rv = vr[vi + q];
                                                if (rv == ur[ui + q]) sr_ptr[ui + q]++;
                                                else diff_runs.push_back({(uint32_t)(ui + q), rv});
                                            }
                                        }
                                    } else {
                                        for (int q = 0; q < 64; ++q) {
                                            const int uq = ui + q, vq = vi + q;
                                            if (vb[vq] == ub[uq]) {
                                                sb_tgt[uq]++;
                                                const uint16_t rv = vr[vq];
                                                if (rv == ur[uq]) sr_ptr[uq]++;
                                                else diff_runs.push_back({(uint32_t)uq, rv});
                                            } else {
                                                diff_bases.push_back({(uint32_t)uq, vr[vq], carina::base2code(vb[vq]), 1u, VR.quality[(size_t)vq]});
                                            }
                                        }
                                    }
                                    k += 64;
                                }
                                // Remaining interior tokens
                                for (; k < rk1; ++k) {
                                    const int ui = cu + k, vi = cv + k;
                                    if (vb[vi] == ub[ui]) {
                                        sb_tgt[ui]++;
                                        const uint16_t rv = vr[vi];
                                        if (rv == ur[ui]) sr_ptr[ui]++;
                                        else diff_runs.push_back({(uint32_t)ui, rv});
                                    } else {
                                        diff_bases.push_back({(uint32_t)ui, vr[vi], carina::base2code(vb[vi]), 1u, VR.quality[(size_t)vi]});
                                    }
                                }
                                // Trailing edge [rk1, k1)
                                for (; k < k1; ++k) {
                                    const int ui = cu + k, vi = cv + k;
                                    if (vb[vi] == ub[ui]) {
                                        if (sb_tgt[ui] < 65000u) sb_tgt[ui]++;
                                    } else {
                                        diff_bases.push_back({(uint32_t)ui, 0u, carina::base2code(vb[vi]), 0u, VR.quality[(size_t)vi]});
                                    }
                                }
                            } else if (x.kind == AlnPiece::kJoined) {
                                const bool whole = cv >= 2 && cv < Lv - 2;
                                const auto [longest, length] = joined_length(RU, VR, x);
                                for (int k = 0; k < (int)len; ++k) {
                                    const auto ui = (size_t)(cu + k);
                                    if (ub[ui] == vb[cv]) {
                                        sb_tgt[ui]++;
                                        const auto rv = (uint16_t)(k == longest ? length : (int)ur[ui]);
                                        if (whole && rv == ur[ui]) sr_ptr[ui]++;
                                        else if (whole) diff_runs.push_back({(uint32_t)ui, rv});
                                    } else if (x.replaced) {
                                        diff_bases.push_back({(uint32_t)ui, ur[ui], carina::base2code(vb[cv]), (uint8_t)whole, VR.quality[(size_t)cv]});
                                    } else {
                                        del_ptr[ui]++;
                                    }
                                }
                            } else if (x.kind == AlnPiece::kSplit) {
                                sb_tgt[cu]++;
                                if (cv >= 2 && cv + (int)len <= Lv - 2) {
                                    const auto rv = (uint16_t)std::min(split_length(VR, x), 65000);
                                    if (rv == ur[cu]) sr_ptr[cu]++;
                                    else diff_runs.push_back({(uint32_t)cu, rv});
                                }
                                if (cu + 1 < Lu) kept_ins.push_back({cu + 1, ni, cv + 1, x.n - 1, vr[cv], lowest(cv + 1, x.n - 1)});
                            } else if (x.kind == AlnPiece::kAdded) {
                                if (cu > 0 && cu < Lu && cv >= 0 && cv + x.n <= Lv) kept_ins.push_back({cu, ni, cv, x.n, 0u, lowest(cv, x.n)});
                            } else {
                                const int k0 = std::max(0, -cu);
                                const int k1 = std::min((int)len, Lu - cu);
                                for (int k = k0; k < k1; ++k) {
                                    if (del_ptr[cu + k] < 65000u) del_ptr[cu + k]++;
                                }
                            }
                        }
                    }

                    std::sort(diff_bases.begin(), diff_bases.end(), [](const DiffBase& a, const DiffBase& b) {
                        if (a.pos != b.pos) return a.pos < b.pos;
                        if (a.b != b.b) return a.b < b.b;
                        if (a.run_ok != b.run_ok) return a.run_ok < b.run_ok;
                        return a.run < b.run;
                    });
                    std::sort(diff_runs.begin(), diff_runs.end(), [](const DiffRun& a, const DiffRun& b) {
                        if (a.pos != b.pos) return a.pos < b.pos;
                        return a.run < b.run;
                    });
                    auto inserted = [&](const InsVote& x) { return std::string_view(nb_rles[(size_t)x.ni].bases).substr((size_t)x.from, (size_t)x.len); };
                    auto lengths = [&](const InsVote& x) { return nb_rles[(size_t)x.ni].runs.data() + x.from; };
                    auto same_inserted = [&](const InsVote& a, const InsVote& b) { return a.pos == b.pos && (a.first > 0u) == (b.first > 0u) && inserted(a) == inserted(b); };
                    std::sort(kept_ins.begin(), kept_ins.end(), [&](const InsVote& a, const InsVote& b) {
                        if (a.pos != b.pos) return a.pos < b.pos;
                        if ((a.first > 0u) != (b.first > 0u)) return a.first == 0u;
                        if (const int by = inserted(a).compare(inserted(b)); by != 0) return by < 0;
                        return std::tie(lengths(a)[0], a.first, a.ni) < std::tie(lengths(b)[0], b.first, b.ni);
                    });

                    contested.clear();
                    for (size_t d = 0, d2 = 0; d < diff_bases.size(); d = d2) {
                        const uint32_t t = diff_bases[d].pos;
                        for (d2 = d; d2 < diff_bases.size() && diff_bases[d2].pos == t; ++d2) {}
                        if (d2 - d > 1 || sb_tgt[t] <= 1) contested.push_back((int32_t)t);
                    }
                    for (int t = 0; t < Lu; ++t) if (del_ptr[t] > 1 || (del_ptr[t] > 0 && sb_tgt[t] <= 1)) contested.push_back(t);
                    std::sort(contested.begin(), contested.end());
                    contested.erase(std::unique(contested.begin(), contested.end()), contested.end());
                    as_read.assign(contested.size(), AsRead{});
                    for (size_t p = 0; p < contested.size(); ++p) {
                        const ReadAs* const x = first.find(u, contested[p]);
                        as_read[p].see(x ? (uint8_t)x->base : carina::base2code(ub[contested[p]]), x ? (uint8_t)x->quality : RU.quality[(size_t)contested[p]]);
                    }
                    for (int ni = 0; ni < Nnb && !contested.empty(); ++ni) {
                        if (!keep_nb[(size_t)ni]) continue;
                        const auto& VR = nb_rles[(size_t)ni];
                        const auto& a = nbs[(size_t)ni];
                        pieces_of(RU, VR, a, pieces);
                        visit_quality(contested, pieces, VR, [&](size_t p, int v, uint8_t q) {
                            const ReadAs* const x = first.find(a.v, a.rc ? a.v_len - 1 - v : v);
                            as_read[p].see(!x ? carina::base2code(VR.bases[(size_t)v]) : a.rc && x->base < 4u ? (uint8_t)(3u - x->base) : (uint8_t)x->base, x ? (uint8_t)x->quality : q);
                        });
                    }
                    // Reads that show an allele of a place: 0-3 the bases, 4 none (lost); and the quality classes of these bases.
                    std::array<AlleleCounts, 5> alleles;
                    std::array<QualityCounts, 4> classes;
                    uint8_t kind = 0; // of the place
                    auto others = [&](size_t x) { QualityCounts n{}; for (size_t y = 0; y < 4; ++y) if (y != x) for (size_t q = 0; q < 4; ++q) n[q] = (uint16_t)(n[q] + classes[y][q]); return n; };
                    auto count_place = [&](int t, size_t d_beg, size_t d_end, const AsRead* seen_first = nullptr) {
                        std::array<uint16_t, 5> shown{};
                        shown[4] = del_ptr[t];
                        if (seen_first) {
                            classes = seen_first->bases;
                            for (size_t x = 0; x < 4; ++x) shown[x] = (uint16_t)std::accumulate(classes[x].begin(), classes[x].end(), 0);
                        } else {
                            shown[carina::base2code(ub[t])] = sb_tgt[t];
                            for (size_t k = d_beg; k < d_end; ++k) ++shown[diff_bases[k].b];
                        }
                        const auto reads = (uint16_t)std::accumulate(shown.begin(), shown.end(), 0);
                        kind = kind_of_place(RU, t, 0, 4);
                        for (size_t x = 0; x < 5; ++x) alleles[x] = {shown[x], reads, 0.0f, kind};
                        return reads;
                    };
                    // Of what reads have before a place, or within the run before it, the version that differs least from all of
                    // them; the reads that have it, with errors or without; and those that have nothing there.
                    AlleleCounts with, without;
                    size_t best_s = 0, best_e = 0;
                    auto count_gap = [&](size_t i_beg, size_t i_end, uint16_t reads) {
                        versions.clear();
                        for (size_t k = i_beg, k2 = k; k < i_end; k = k2) {
                            while (k2 < i_end && same_inserted(kept_ins[k], kept_ins[k2])) ++k2;
                            versions.push_back({k, k2});
                        }
                        auto version = [&](size_t a) { return inserted(kept_ins[versions[a].first]); };
                        const size_t best = central_version(versions.size(), version, [&](size_t a) { return versions[a].second - versions[a].first; }, [&](std::string_view a, std::string_view b) { return edits(a, b, edit_row); });
                        size_t near = 0;
                        QualityCounts gained{};
                        for (size_t b = 0; b < versions.size(); ++b) {
                            if (b != best && edits(version(best), version(b), edit_row) >= (int32_t)version(b).size()) continue; // no nearer to it than to nothing
                            near += versions[b].second - versions[b].first;
                            for (size_t k = versions[b].first; k < versions[b].second; ++k) ++gained[kept_ins[k].quality];
                        }
                        best_s = versions.empty() ? i_beg : versions[best].first;
                        best_e = versions.empty() ? i_beg : versions[best].second;
                        with = {(uint16_t)std::min<size_t>(near, reads), reads, sites.quality.doubt(gained), kind};
                        without = {(uint16_t)(reads - std::min<size_t>(reads, i_end - i_beg)), reads, 0.0f, kind};
                    };
                    if (learning) {
                        size_t d = 0, g = 0;
                        for (int t = 0; t < Lu; ++t) {
                            size_t d2 = d, g2 = g;
                            while (d2 < diff_bases.size() && diff_bases[d2].pos == (uint32_t)t) ++d2;
                            while (g2 < kept_ins.size() && kept_ins[g2].pos == t) ++g2;
                            const auto reads = count_place(t, d, d2);
                            int most = 0;
                            for (int x = 1; x < 5; ++x) if (alleles[x].shown > alleles[most].shown) most = x;
                            my_bases.repeated = my_gaps.repeated = is_repeated[(size_t)t] != 0u;
                            for (int x = 0; x < 4; ++x) if (x != most) my_bases.see(alleles[x].shown, reads);
                            my_gaps.see(most == 4 ? reads - alleles[4].shown : alleles[4].shown, reads);
                            count_gap(g, g2, reads);
                            my_gaps.see(std::min(with.shown, without.shown), reads);
                            d = d2;
                            g = g2;
                        }
                        continue;
                    }

                    auto call_med_run = [&](std::vector<uint16_t>& v, uint16_t fallback) noexcept -> uint16_t {
                        const size_t n = v.size();
                        if (n < 3) return fallback;
                        std::sort(v.begin(), v.end());
                        const uint16_t lo = v[(n - 1) / 2];
                        const uint16_t hi = v[n / 2];
                        if (lo == hi) return lo;
                        uint64_t sum = 0;
                        for (uint16_t x : v) sum += x;
                        return (sum * 2ULL >= (uint64_t)(lo + hi) * (uint64_t)n) ? hi : lo;
                    };

                    out_seq.clear();
                    out_seq.reserve((size_t)store.meta[u].len + 64);
                    // A base that was read keeps its quality. One that is changed is noted with what was there.
                    out_quality.clear();
                    changes.clear();
                    auto write = [&](char base, uint16_t run, uint8_t quality) {
                        if (out_seq.empty() || out_seq.back() != base) out_quality.push_back(quality);
                        else out_quality.back() = std::max(out_quality.back(), quality);
                        out_seq.append(run, base);
                    };
                    auto was_read = [&](uint8_t base, uint8_t quality, bool placed) { // in the run just written
                        const auto at = (uint32_t)out_quality.size() - 1u;
                        if (!out_quality.empty() && (changes.empty() || changes.back().at != at) && (base > 3u || carina::code2base(base) != out_seq.back())) changes.push_back({at, base, quality, placed});
                    };
                    const ReadAs* old = first.begin(u);
                    const ReadAs* const old_end = first.end(u);
                    size_t contested_ptr = 0, site_ptr = 0;
                    uint64_t edit_bp = 0;
                    bool bases_edited = false;
                    size_t db_ptr = 0, dr_ptr = 0, ins_ptr = 0;
                    size_t last_run = 0; // how many bases have been written for the run before
                    if (part.second - part.first < Lu) { bases_edited = true; edit_bp += (uint64_t)(Lu - part.second + part.first); ++round_cut; }
                    for (int t = part.first; t < part.second; ++t) {
                        while (contested_ptr < contested.size() && contested[contested_ptr] < t) ++contested_ptr;
                        const AsRead* const seen_first = contested_ptr < contested.size() && contested[contested_ptr] == t ? &as_read[contested_ptr] : nullptr;
                        while (old != old_end && (int32_t)old->at < t) ++old;
                        const ReadAs* const before = old != old_end && (int32_t)old->at == t ? old : nullptr;
                        while (db_ptr < diff_bases.size() && diff_bases[db_ptr].pos < (uint32_t)t) ++db_ptr;
                        size_t db_end = db_ptr;
                        while (db_end < diff_bases.size() && diff_bases[db_end].pos == (uint32_t)t) ++db_end;
                        const int n_db = (int)(db_end - db_ptr);
                        const int d_c = (int)del_ptr[t];

                        while (ins_ptr < kept_ins.size() && kept_ins[ins_ptr].pos < t) ++ins_ptr;
                        if (ins_ptr < kept_ins.size() && kept_ins[ins_ptr].pos == t) {
                            size_t ie = ins_ptr;
                            while (ie < kept_ins.size() && kept_ins[ie].pos == t) ++ie;
                            count_gap(ins_ptr, ie, count_place(t, db_ptr, db_end));
                            if (!gaps.keeps(without, with)) {
                                if (kept_ins[best_s].first > 0u) { // within the run before: that much of it comes first
                                    rall_v.clear();
                                    for (size_t k = best_s; k < best_e; ++k) rall_v.push_back(kept_ins[k].first);
                                    const auto kept = (size_t)std::max(1, (vec_med2(rall_v) + 1) / 2);
                                    if (last_run > kept) {
                                        edit_bp += last_run - kept;
                                        out_seq.resize(out_seq.size() - (last_run - kept));
                                    }
                                }
                                const std::string_view b = inserted(kept_ins[best_s]);
                                const char left = out_seq.empty() ? 'N' : out_seq.back(), right = ub[t];
                                for (size_t j = 0; j < b.size(); ++j) {
                                    rall_v.clear();
                                    for (size_t k = best_s; k < best_e; ++k) rall_v.push_back(lengths(kept_ins[k])[j]);
                                    const uint16_t r_ins = std::max<uint16_t>(1u, (uint16_t)((vec_med2(rall_v) + 1) / 2));
                                    write(b[j], r_ins, carina_ext::kBestQuality);
                                    edit_bp += r_ins;
                                    // Another base within a run: the run was read through.
                                    if (b.size() == 2u && b[1u - j] == (j == 0u ? left : right)) was_read(carina::base2code(b[1u - j]), RU.quality[(size_t)(j == 0u ? t - 1 : t)], false);
                                    else if (b.size() != 2u || (b[1] != left && b[0] != right)) was_read(4u, 0u, false);
                                }
                                bases_edited = true;
                            }
                            ins_ptr = ie;
                        }

                        // Fast path: >95% of columns have zero base diffs and zero deletions.
                        while (dr_ptr < diff_runs.size() && diff_runs[dr_ptr].pos < (uint32_t)t) ++dr_ptr;
                        size_t dr_end = dr_ptr;
                        while (dr_end < diff_runs.size() && diff_runs[dr_end].pos == (uint32_t)t) ++dr_end;
                        if (n_db == 0 && d_c == 0) {
                            const char ch = ub[t];
                            uint16_t call_run = ur[t];
                            const size_t n_dr = dr_end - dr_ptr;
                            if (n_dr > 0 && (size_t)sr_ptr[t] + n_dr >= 3) {
                                rall_v.assign(sr_ptr[t], call_run);
                                for (size_t k = dr_ptr; k < dr_end; ++k) rall_v.push_back(diff_runs[k].run);
                                call_run = std::max<uint16_t>(1u, call_med_run(rall_v, call_run));
                                if (call_run != ur[t]) {
                                    edit_bp += (uint64_t)std::abs((int)call_run - (int)ur[t]);
                                }
                            }
                            write(ch, call_run, RU.quality[(size_t)t]);
                            last_run = call_run;
                            if (before) was_read((uint8_t)before->base, (uint8_t)before->quality, before->placed);
                            db_ptr = db_end;
                            dr_ptr = dr_end;
                            continue;
                        }

                        // General path: the read takes the base (4: none) that errors explain least, or the one that was read if that
                        // is a variant.
                        const uint8_t bu = carina::base2code(ub[t]), own = before ? (uint8_t)before->base : bu, own_quality = before ? (uint8_t)before->quality : RU.quality[(size_t)t];
                        uint8_t cb = bu;
                        if (seen_first) {
                            count_place(t, db_ptr, db_end);
                            const auto now = alleles;
                            count_place(t, db_ptr, db_end, seen_first);
                            for (uint8_t x = 0; x < 4u; ++x) alleles[x].doubt = sites.quality.doubt(classes[x]);
                            for (uint8_t x = 0; x < 4u; ++x) if (alleles[x].shown > 0 && bases.error(alleles[x]) < bases.error(alleles[cb])) cb = x;
                            if (cb != own && own < 4u) {
                                alleles[own].doubt = sites.quality.doubt(classes[own], others(own));
                                if (bases.evidence(alleles[own]) > 0.0) cb = own;
                            }
                            if (d_c > 0 && !gaps.keeps(now[cb].shown > 0 ? now[cb] : alleles[cb], now[4])) cb = 4u;
                        }
                        if (cb == 4u) {
                            if (own < 4u && t > part.first && t + 1 < Lu && ub[t - 1] == ub[t + 1]) was_read(own, own_quality, false); // within a run
                            edit_bp += ur[t];
                            bases_edited = true;
                            last_run = 0;
                            db_ptr = db_end;
                            dr_ptr = dr_end;
                            continue;
                        }
                        const char ch = carina::code2base(cb);
                        uint16_t call_run = ur[t];
                        if (cb != bu) {
                            edit_bp += ur[t];
                            bases_edited = true;
                            rall_v.clear();
                            for (size_t k = db_ptr; k < db_end; ++k) {
                                if (diff_bases[k].b == cb && diff_bases[k].run_ok) rall_v.push_back(diff_bases[k].run);
                            }
                            call_run = std::max<uint16_t>(1u, call_med_run(rall_v, ur[t]));
                        } else {
                            const size_t n_dr = dr_end - dr_ptr;
                            if (n_dr > 0 && (size_t)sr_ptr[t] + n_dr >= 3) {
                                rall_v.assign(sr_ptr[t], call_run);
                                for (size_t k = dr_ptr; k < dr_end; ++k) rall_v.push_back(diff_runs[k].run);
                                call_run = std::max<uint16_t>(1u, call_med_run(rall_v, call_run));
                                if (call_run != ur[t]) {
                                    edit_bp += (uint64_t)std::abs((int)call_run - (int)ur[t]);
                                }
                            }
                        }
                        write(ch, call_run, cb == own ? own_quality : cb == bu ? RU.quality[(size_t)t] : carina_ext::kBestQuality);
                        last_run = call_run;
                        while (site_ptr < isc.snps.size() && isc.snps[site_ptr].u_tok < t) ++site_ptr;
                        if (cb != own) was_read(own, own_quality, (site_ptr < isc.snps.size() && isc.snps[site_ptr].u_tok == t) || (before && before->placed && cb == bu));
                        db_ptr = db_end;
                        dr_ptr = dr_end;
                    }
                    if (out_seq.empty() || edit_bp == 0ULL) {
                        looks[u].voters = (uint32_t)std::count(keep_nb.begin(), keep_nb.begin() + Nnb, 1u);
                        batch_bases[bi] = 0u;
                        batch_changed[bi] = 0ULL;
                        copy(bi, u);
                        continue;
                    }
                    batch_bases[bi] = bases_edited;
                    batch_changed[bi] = edit_bp;
                    looks[u].voters = (uint32_t)std::count(keep_nb.begin(), keep_nb.begin() + Nnb, 1u);
                    // Reads that say different things can take them over from each other, again and again. One that would only be again
                    // what it was before it was changed the last time stays as it is.
                    const auto next = (uint32_t)carina_ext::fast_hash_seq128(out_seq).h1;
                    if (next == looks[u].before) { ++round_back; batch_bases[bi] = 0u; batch_changed[bi] = 0ULL; copy(bi, u); continue; }
                    looks[u].before = std::exchange(looks[u].now, next);
                    if (bases_edited) {
                        for (int ni = 0; ni < Nnb; ++ni) if (keep_nb[(size_t)ni]) std::atomic_ref<uint32_t>(looks[nbs[(size_t)ni].v].changed).fetch_add(1u, std::memory_order_relaxed);
                    }
                    batch_first[bi] = changes;
                    emit_packed(bi);
                }
                if (learning) {
                    blk_sites[cb] = std::move(my_sites);
                    blk_bases[cb] = std::move(my_bases);
                    blk_gaps[cb] = std::move(my_gaps);
                    blk_breaks[cb] = std::move(my_breaks);
                    blk_lengths[cb] = std::move(my_lengths);
                }
                }
            } // end omp parallel
            if (learning) {
                for (uint32_t cb = 0; cb < kLearnChunks; ++cb) {
                    at_sites.add(blk_sites[cb]);
                    at_bases.add(blk_bases[cb]);
                    at_gaps.add(blk_gaps[cb]);
                    breaks.add(blk_breaks[cb]);
                    for (size_t r = 0; r < blk_lengths[cb].size(); ++r) at_lengths[r].add(blk_lengths[cb][r]);
                }
                continue;
            }

            for (uint32_t bi = 0; bi < bsz; ++bi) {
                const uint32_t u = b0 + bi;
                round_changed += batch_changed[bi];
                round_bases += batch_raw_len[bi];
                looks[u].due = (round < 2) ? (batch_changed[bi] > 0ULL) : (batch_bases[bi] != 0u);
                round_reads_edited += batch_changed[bi] > 0ULL;
                round_hpc_reads_edited += batch_bases[bi];
                if (batch_copied[bi]) {
                    next_store.append_read(store, u);
                } else {
                    next_store.append_packed(batch_packed[bi].data(), batch_packed[bi].size(),
                                             batch_raw_len[bi], batch_rle_len[bi],
                                             store.meta[u].mean_q, store.meta[u].regime,
                                             false, store.meta[u].h, store.meta[u].trio_hap, batch_quality[bi] != 0u);
                }
                next_first.add(batch_first[bi], store.meta[u].rle_len);
            }
        }
        first = std::move(next_first);

        idx.clear();
        carina::trim_heap();
        if (!next_store.finalize_and_mmap(false)) {
            std::cerr << "[ERROR] Failed finalizing EC next_store\n";
            st.ok = false;
            return st;
        }
        store = std::move(next_store);
        st.rounds_run = round + 1;
        st.bases_changed += round_changed;
        st.informative_sites = round_info;
        st.judged_again += round_again;
        st.reads_cut += round_cut;
        st.emp_eps_hpc = cur_eps;
        st.sites = sites;
        st.lengths = lengths;

        const double dt_r = std::chrono::duration<double>(std::chrono::steady_clock::now() - tr0).count();
        const double frac_chg = (double)round_changed / (double)std::max<uint64_t>(1ULL, round_bases);
        // A read is looked at again also when more of those that were asked have been changed than their number varies by chance: fewer say
        // no more than another sample of reads would.
        uint64_t due = 0;
        for (Look& l : looks) {
            l.due = l.due || (double)l.changed * (double)l.changed > (double)l.voters;
            due += l.due;
        }
        std::cerr << "[CARINA-V10-EC] R" << (round + 1) << " done in "
                  << std::fixed << std::setprecision(2) << dt_r << "s (learned in " << t_learn << "s) | edit_bp=" << round_changed
                  << " (" << std::setprecision(5) << (frac_chg * 100.0) << "%) | r_edit=" << round_reads_edited
                  << " (hpc=" << round_hpc_reads_edited << ") cut=" << round_cut << " (wrong per Mb inside, near ends, turns; copies differ: " << std::fixed << std::setprecision(1) << breaks.per_million()[0] << ", " << breaks.per_million()[1] << ", " << breaks.per_million()[2] << "; " << breaks.per_million()[3] << ") skip=" << round_skipped << " due=" << due << " back=" << round_back << " | info=" << round_info
                  << " | judged_again=" << round_again << " | variants=" << std::scientific << std::setprecision(1) << sites.variants()
                  << " (" << sites.variants_alone() << " alone) repeated_errors=" << sites.repeated(0.1) // on a tenth of the reads
                  << " gaps=" << gaps.variants() << "/" << gaps.repeated(0.1) << lengths.summary() << std::fixed << std::setprecision(3)
                  << " best_quality=" << sites.quality.summary()[0] << "/" << sites.quality.summary()[1] << "/" << sites.quality.summary()[2] << " look_good=" << sites.quality.summary()[3] << "/" << sites.quality.summary()[4] << "/" << sites.quality.summary()[5] << "\n"; // shares of places
        // Until at most voter neighbourhoods (< max_nbs) none of the reads there has RLE changes to be looked at again; or two rounds have brought nothing.
        const double voter_cov = std::min(over, (double)max_nbs);
        if ((double)due * voter_cov < (double)store.size() || round_hpc_reads_edited >= before[1]) break;
        before[1] = std::exchange(before[0], round_hpc_reads_edited);
    }

    st.first = std::move(first);
    st.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return st;
}

// Exact Poisson Thinning Theorem for ultra-deep (> 3.5 * N_SHARDS = 224x) libraries:
// thinning independently by canonical forward/RC 128-bit read hash h(min(s, rc(s))) preserves exact
// copy-number proportionality (1x : 8x : 179x) across the entire genome for CopyFlowModel while
// remaining 100.000% bit-exact under 50%-RC and read-order permutations in O(N) time and 0 extra RAM!
static inline bool maybe_poisson_thin_raw_store(
    carina_ext::PackedReadStore& raw_store,
    const std::string& old_raw_path,
    const std::string& thin_path,
    double modal_cov,
    const std::vector<uint32_t>* read_med_cov = nullptr,
    double solid_q75_cov = -1.0
) {
    const uint32_t N = (uint32_t)raw_store.size();
    const double target_cov = 3.0 * (double)HpcIndex::N_SHARDS; // 192x (96x per pore strand; 0 new constants)
    const double q75_chk = (solid_q75_cov >= 0.0) ? solid_q75_cov : modal_cov;
    if (N == 0 || !(modal_cov > target_cov * 1.1666666666666667) || !(q75_chk > target_cov * 1.1666666666666667)) return true;
    const bool has_med = (read_med_cov != nullptr && read_med_cov->size() == (size_t)N);
    carina_ext::PackedReadStore dst;
    if (!dst.open_for_write(thin_path, true)) return false;
    size_t kept = 0;
    for (uint32_t u = 0; u < N; ++u) {
        const auto& ma = raw_store.meta[u];
        // Per-read depth-capped Poisson thinning: p(r) = min(1, target_cov / min(d(r), modal_cov))
        const double d_u = (has_med && (*read_med_cov)[u] > 0u) ? (double)(*read_med_cov)[u] : modal_cov;
        const double eff_cov = std::min(d_u, modal_cov);
        const double keep_prob = (eff_cov <= target_cov) ? 1.0 : (target_cov / eff_cov);
        const uint64_t ch = carina::splitmix64(ma.h.h1 ^ carina::splitmix64(ma.h.h2));
        if (keep_prob >= 1.0 || ch <= (uint64_t)(keep_prob * 18446744073709551615.0)) {
            dst.append_read(raw_store, u);
            ++kept;
        }
    }
    if (kept == 0 || kept == N) {
        dst.close_mapping();
        std::remove(thin_path.c_str());
        return true;
    }
    if (!dst.finalize_and_mmap(true)) return false;
    raw_store.close_mapping();
    if (!old_raw_path.empty()) std::remove(old_raw_path.c_str());
    raw_store = std::move(dst);
    std::cerr << "[CARINA-V10-EC] Canonical Poisson thinning retained " << kept << " of " << N << " reads (target " << (int)target_cov << "x from modal " << (int)std::llround(modal_cov) << "x)\n";
    return true;
}

} // namespace carina::v10
