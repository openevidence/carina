#pragma once
#include "carina/v10/edit_band.hpp"

#include "carina/v10/hpc_seed.hpp"
#include "carina/carina_ec_poa.hpp"
#include "carina/bethe_potts_phase.hpp"
#include "carina/carina_ext_ec_ovl.hpp"
#include "carina/em_regime.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace carina::v10 {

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
    struct Point { int32_t up; size_t previous; };
public:
    struct Axis {
        uint64_t key, sum;
        size_t start, count;
        int32_t lo, hi;
        uint32_t v() const noexcept { return (uint32_t)(key >> 33); }
        uint8_t rc() const noexcept { return (uint8_t)((key >> 32) & 1); }
        uint32_t biased_diag() const noexcept { return (uint32_t)key; }
        int32_t diag() const noexcept { return (int32_t)(biased_diag() - 0x80000000u); }
        bool same_target(const Axis& b) const noexcept { return (key >> 32) == (b.key >> 32); }
    };
    struct Group { size_t end, count; uint64_t sum; int32_t lo, hi; };
private:
    std::vector<Axis> axes;
    std::vector<Point> points;
    std::vector<size_t> tab;
    // Low half and high half both affect the leading product bits.
    size_t slot(uint64_t key) const noexcept {
        size_t j = (key * 0x9e3779b97f4a7c15ULL >> shift);
        while (tab[j] && axes[tab[j] - 1].key != key) j = (j + 1) & (tab.size() - 1);
        return j;
    }
    int shift;
    void resize(size_t n) {
        tab.assign(n, 0);
        shift = 64;
        while (n > 1) { --shift; n >>= 1; }
        for (size_t i = 0; i < axes.size(); ++i) tab[slot(axes[i].key)] = i + 1;
    }
public:
    HitAxes() { clear(); }
    void clear() {
        points.clear(); axes.clear();
        if (tab.empty()) resize(256); // working buffer only, doubles with occupancy
        else std::fill(tab.begin(), tab.end(), 0);
    }
    bool empty() const noexcept { return axes.empty(); }
    size_t size() const noexcept { return axes.size(); }
    const Axis& operator[](size_t i) const noexcept { return axes[i]; }
    void push_back(const WeightedHit& h) {
        size_t j = slot(h.k1);
        if (tab[j] == 0) {
            if (axes.size() >= tab.size() / 2) {
                resize(2 * tab.size());
                j = slot(h.k1);
            }
            axes.push_back({h.k1, 0, 0, 0, h.up(), h.up()});
            tab[j] = axes.size();
        }
        Axis& a = axes[tab[j] - 1];
        points.push_back({h.up(), a.start});
        a.start = points.size() - 1;
        ++a.count;
        a.sum += h.inv_w;
        a.lo = std::min(a.lo, h.up());
        a.hi = std::max(a.hi, h.up());
    }
    void sort() {
        // Keep the established bucket order, including the small-vector order.
        const unsigned mask = points.size() < 1024 ? 0u : 255u;
        std::sort(axes.begin(), axes.end(), [mask](const Axis& a, const Axis& b) {
            if ((a.v() & mask) != (b.v() & mask)) return (a.v() & mask) < (b.v() & mask);
            return a.key < b.key;
        });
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
    std::vector<int> dp, prev;
    edit_band::Scratch band;
    std::vector<uint32_t> rev_ops, lcig, rcig, seg_cig;
};

static inline void append_cigar_v10(std::vector<uint32_t>& cigar, uint32_t op, uint32_t len) {
    if (len == 0) return;
    if (!cigar.empty() && (cigar.back() & 3u) == op) cigar.back() += (len << 2);
    else cigar.push_back((len << 2) | op);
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
    // Trim exact matching prefix and suffix before allocating the DP band.
    int pre = 0;
    const int min_l = std::min(la, lb);
    while (pre < min_l && A[pre] == B[pre]) ++pre;
    int suf = 0;
    while (suf < min_l - pre && A[la - 1 - suf] == B[lb - 1 - suf]) ++suf;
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
    constexpr int kMaxDpSpan = 2000; // max trimmed unanchored DP gap length (du==dv exits via memcmp above)
    constexpr int kMaxBand = 128;    // max DP half-band width (matches caller cap)
    if (la > kMaxDpSpan || lb > kMaxDpSpan || bw > kMaxBand || diff_l > bw) return false;
    if (diff_l > 32 && (la > 1000 || lb > 1000)) return false;

    edit_band::fill<false>(A, la, B, lb, bw, false, 0, sc.band);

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
            while (eq < lim && A[pa + eq] == B[pb + eq]) ++eq;
        } else {
            while (eq < lim && A[la - 1 - pa - eq] == B[lb - 1 - pb - eq]) ++eq;
        }
        return eq;
    };

    // Accumulate operations outward from the anchor, then reverse into forward order if needed.
    sc.seg_cig.clear();
    int pa = 0, pb = 0;
    constexpr int kMaxDpChunk = 1200; // per-step banded X-drop extension window
    constexpr int kBand = 36;         // X-drop half-band width
    constexpr int kXdrop = 54;        // X-drop termination threshold
    constexpr int kMaxTotalDp = 4800; // cumulative DP budget to cap divergent tails
    int used_dp = 0;

    while (pa < la && pb < lb) {
        int eq = walk_exact(pa, pb);
        if (eq > 0) {
            append_cigar_v10(sc.seg_cig, 0, (uint32_t)eq);
            n_match += eq;
            pa += eq;
            pb += eq;
        }
        if (pa >= la || pb >= lb || used_dp >= kMaxTotalDp) break;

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
        const int best_i = end.i, best_j = end.j, rows_done = end.rows;
        used_dp += rows_done;
        if (best_i == 0 && best_j == 0) break;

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
        // Stop if X-drop triggered before reaching the edge of the DP chunk.
        if (best_i < rem_a && best_j < rem_b) break;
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

static inline bool align_diagonal(const carina::RLESeq& RU, const carina::RLESeq& RV,
                                  int d0, int min_ovl_rle, carina_ext::FastAln& out) {
    const int Lu0 = (int)RU.bases.size();
    const int Lv0 = (int)RV.bases.size();
    const int u0 = (d0 > 0) ? d0 : 0;
    const int v0 = u0 - d0;
    const int len = std::min(Lu0 - u0, Lv0 - v0);
    if (len >= min_ovl_rle) {
        const char* pa = RU.bases.data() + u0;
        const char* pb = RV.bases.data() + v0;
        if (std::memcmp(pa, pb, (size_t)len) == 0) {
            out.u_len = Lu0; out.v_len = Lv0;
            out.u_beg = u0; out.u_end = u0 + len;
            out.v_beg = v0; out.v_end = v0 + len;
            out.cigar.assign(1, ((uint32_t)len << 2));
            out.n_match = len; out.n_sub = 0; out.n_indel = 0;
            out.int_sub = 0; out.int_indel = 0; out.int_hp2 = 0;
            out.int_len = std::max(0, len - 80);
            out.ident = 1.0;
            return true;
        }
        // Allow sparse well-separated pure substitutions (<= 0.5% and >= 8 RLE apart, no tip cluster).
        const int max_mm = std::max(4, std::min(24, len / 200));
        int mm = 0, isub = 0, last_mm = -100;
        bool ok_diag = true;
        for (int k = 0; k < len; ++k) {
            if (pa[k] != pb[k]) {
                if (++mm > max_mm || k - last_mm < 8) { ok_diag = false; break; }
                if (k >= 40 && k < len - 40) ++isub;
                last_mm = k;
            }
        }
        if (ok_diag) {
            out.u_len = Lu0; out.v_len = Lv0;
            out.u_beg = u0; out.u_end = u0 + len;
            out.v_beg = v0; out.v_end = v0 + len;
            out.cigar.assign(1, ((uint32_t)len << 2));
            out.n_match = len - mm; out.n_sub = mm; out.n_indel = 0;
            out.int_sub = isub; out.int_indel = 0; out.int_hp2 = 0;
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
    if (raw_anc.size() < 2) return false;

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
    if (m < 2) return false;

    // Sparse collinear anchor chaining (allows longer exact-diagonal spans across
    // pure-satellite intervals between consecutive PSV anchors).
    constexpr int kLookback = 32;     // anchor chaining DP lookback window
    constexpr int kMaxChainGap = 12000; // max span between consecutive PSV anchors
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
            if (du <= 0 || dv <= 0) continue;
            const int dmax = std::max(du, dv);
            if (dmax > kMaxChainGap) continue;
            const int dd = std::abs(du - dv);
            if (dmax > 4000 && dd > 64) continue;
            if (dd > std::max(32, dmax / 6 + 16)) continue;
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
    if (sc.chain.size() < 2) return false;

    const int Lu = (int)RU.bases.size();
    const int Lv = (int)RV.bases.size();
    const int span_u = sc.chain.back().first - sc.chain.front().first + K_seed;
    const int span_v = sc.chain.back().second - sc.chain.front().second + K_seed;
    if (std::min(span_u, span_v) < min_ovl_rle / 2) return false;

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
            if (!banded_nw_v10(RU.bases.data() + cur_u, du, RV.bases.data() + cur_v, dv,
                               eb, out.cigar, n_match, n_sub, n_indel, sc)) {
                return false;
            }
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

    // Measure interior exact diffs (excluding 40-RLE terminal tips); O(1) when n_sub == 0 && n_indel == 0.
    constexpr int kTipMargin = 40; // excluded alignment terminal RLE tokens (matches X-drop margin)
    const int ib_u = out.u_beg + kTipMargin;
    const int ie_u = out.u_end - kTipMargin;
    int isub = 0, iind = 0;
    const int ilen = std::max(0, ie_u - ib_u);
    if (ilen > 0 && (n_sub > 0 || n_indel > 0)) {
        int cu = out.u_beg, cv = out.v_beg;
        for (uint32_t cop : out.cigar) {
            const uint32_t op = cop & 3u;
            const int len = (int)(cop >> 2);
            if (op == 0) {
                if (n_sub > 0) {
                    const int s0 = std::max(0, ib_u - cu);
                    const int s1 = std::min(len, ie_u - cu);
                    if (s1 > s0 && std::memcmp(RU.bases.data() + cu + s0, RV.bases.data() + cv + s0, (size_t)(s1 - s0)) != 0) {
                        for (int k = s0; k < s1; ++k) {
                            if (RU.bases[(size_t)(cu + k)] != RV.bases[(size_t)(cv + k)]) ++isub;
                        }
                    }
                }
                cu += len;
                cv += len;
            } else if (op == 1) {
                if (cu >= ib_u && cu < ie_u) iind += len;
                cv += len;
            } else {
                const int ov = std::max(0, std::min(cu + len, ie_u) - std::max(cu, ib_u));
                iind += ov;
                cu += len;
            }
        }
    }

    out.n_match = n_match;
    out.n_sub = n_sub;
    out.n_indel = n_indel;
    out.int_sub = isub;
    out.int_indel = iind;
    out.int_hp2 = 0;
    out.int_len = ilen;
    out.ident = ident;
    return true;
}

// A direct ungapped alignment examines only the common diagonal. Expand
// the ordered point set exactly when the chain solver needs its coordinates.
static inline bool align_axes(const carina::RLESeq& a, const carina::RLESeq& b,
                              const HitAxes& axes, size_t first, size_t end,
                              std::vector<std::pair<int32_t,int32_t>>& anchors,
                              int seed, int min_length, double max_error,
                              carina_ext::FastAln& out, AlnScratchV10& sc) {
    if (end == first + 1 && axes[first].count >= 2 &&
        align_diagonal(a, b, -axes[first].diag(), min_length, out)) return true;
    axes.expand(first, end, anchors);
    return align_rle_pair_v10(a, b, anchors, seed, min_length, max_error, out, sc);
}

// =============================================================================
// 3. Strand-Concordant Beta-Binomial Informative-Site Test (NO maf >= 0.16 cliff!)
//    Tests allele count (kp, kn) in (np, nn) against per-allele sequencing error
//    p0 = max(1e-6, eps_hpc / 3) with profile MLE f = (kp + kn) / (np + nn).
//    A 1x PSV inside a 15-copy segdup (15/225 = 6.7%) passes cleanly!
// =============================================================================
static inline std::pair<double, double> strand_bb_psv_test(
    int kp, int np,
    int kn, int nn,
    double p0, double phi_bb
) noexcept {
    const int n = np + nn;
    const int k = kp + kn;
    constexpr double kEpsFloor = 1e-6; // numerical probability guard floor
    constexpr double kOneMinusEps = 1.0 - 1e-9; // numerical probability ceiling below 1
    if (n < 4 || k < 2) return {-10.0, -10.0};
    const double p_null = std::max(kEpsFloor, std::min(p0, 0.5));
    const double f = (double)k / (double)n;
    if (f <= p_null) return {-10.0, -10.0};
    const double p_alt = std::min(f, kOneMinusEps);

    const double ll0 = carina::log_bb_pmf(kp, np, p_null, phi_bb)
                     + carina::log_bb_pmf(kn, nn, p_null, phi_bb);
    const double ll1 = carina::log_bb_pmf(kp, np, p_alt, phi_bb)
                     + carina::log_bb_pmf(kn, nn, p_alt, phi_bb);
    const double llr_h0 = ll1 - ll0;
    double llr_sb = llr_h0;
    if (np >= 3 && nn >= 3) {
        const double fp = std::max(p_null, std::min((double)kp / (double)np, kOneMinusEps));
        const double fn = std::max(p_null, std::min((double)kn / (double)nn, kOneMinusEps));
        const double ll_sbp = carina::log_bb_pmf(kp, np, fp, phi_bb)
                            + carina::log_bb_pmf(kn, nn, p_null, phi_bb);
        const double ll_sbn = carina::log_bb_pmf(kp, np, p_null, phi_bb)
                            + carina::log_bb_pmf(kn, nn, fn, phi_bb);
        llr_sb = ll1 - std::max(ll_sbp, ll_sbn);
    }
    return {llr_h0, llr_sb};
}

// =============================================================================
// 4. Informative-Site Screening (LCHIL SNPs, Multi-Allelic)
//    Records per-neighbor agree/dis counts plus the sole disagreeing SNP site
//    and alternate allele (when dis == 1) for exact Hamming-1 flipped-site rescue.
// =============================================================================
struct InfoSiteScratch {
    std::vector<int32_t> raw_off_u;
    std::vector<int32_t> cov_dp, cov_dn;
    std::vector<uint16_t> cov_p, cov_n;
    std::vector<uint16_t> nc_del_p, nc_del_n, nc_ins;
    std::vector<carina::LchilDiff> diffs;
    std::vector<carina::LchilNonConserving> ncs;
    std::vector<uint64_t> nc_nb_keys;
    std::vector<uint32_t> seen_gen;
    std::vector<uint8_t> nb_alt;
    uint32_t cur_gen = 0;

    std::vector<int32_t> nb_agree, nb_dis;
    std::vector<int32_t> first_dis_site; // >=0: SNP site index; -1: none; -2: >=2 sites
    std::vector<uint8_t> first_dis_alt;

    struct SnpSite {
        int32_t raw_pos = 0;
        int32_t u_tok = 0;
        uint8_t ref_b = 0;
        uint8_t valid_mask = 0; // bitmask of validated alleles (0..3)
        double llr = 0.0;
        size_t g_beg = 0;
        size_t g_end = 0;
    };
    std::vector<SnpSite> snps;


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

static inline int screen_informative_sites_v10(
    const carina::RLESeq& RU,
    bool u_pneg,
    const std::vector<carina_ext::FastAln>& alns,
    const std::vector<carina::RLESeq>& nb_rles,
    bool only_dov_cont,
    double eps_hpc,
    double phi_bb,
    double tau_offset,
    int min_cov,
    InfoSiteScratch& sc,
    int n_alns = -1
) {
    const int Lu = (int)RU.bases.size();
    const int Nnb = (n_alns >= 0) ? n_alns : (int)alns.size();
    carina::compute_rle_raw_offsets(RU, sc.raw_off_u);
    sc.cov_dp.assign((size_t)Lu + 1, 0);
    sc.cov_dn.assign((size_t)Lu + 1, 0);
    sc.nc_del_p.assign((size_t)Lu, 0);
    sc.nc_del_n.assign((size_t)Lu, 0);
    sc.nc_ins.assign((size_t)Lu, 0);
    sc.diffs.clear();
    sc.ncs.clear();
    sc.nb_agree.assign((size_t)Nnb, 0);
    sc.nb_dis.assign((size_t)Nnb, 0);
    sc.first_dis_site.assign((size_t)Nnb, -1);
    sc.first_dis_alt.assign((size_t)Nnb, 4u);
    sc.snps.clear();
    sc.max_alleles = 1;

    constexpr int kTipMargin = 40; // excluded alignment terminal RLE tokens (matches X-drop margin)
    for (int ni = 0; ni < Nnb; ++ni) {
        const auto& a = alns[(size_t)ni];
        if (only_dov_cont && a.type != 1 && a.type != 2) continue;
        const int ub = std::max(0, std::min(a.u_beg, Lu));
        const int ue = std::max(ub, std::min(a.u_end, Lu));
        if (ue <= ub) continue;
        if (a.v_phys_neg) { sc.cov_dn[(size_t)ub]++; sc.cov_dn[(size_t)ue]--; }
        else              { sc.cov_dp[(size_t)ub]++; sc.cov_dp[(size_t)ue]--; }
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
        carina::extract_lchil_from_cigar(
            RU, sc.raw_off_u, VR, a.u_beg, a.v_beg, a.cigar,
            ni, a.v_phys_neg, ib_u, ie_u, &sc.diffs, &sc.ncs);

    }

    if (sc.diffs.empty()) return 0;

    sc.cov_p.resize((size_t)Lu);
    sc.cov_n.resize((size_t)Lu);
    int32_t ap = 0, an = 0;
    for (int t = 0; t < Lu; ++t) {
        ap += sc.cov_dp[(size_t)t];
        an += sc.cov_dn[(size_t)t];
        sc.cov_p[(size_t)t] = (uint16_t)std::max(0, std::min(ap, 65000));
        sc.cov_n[(size_t)t] = (uint16_t)std::max(0, std::min(an, 65000));
    }

    sc.nc_nb_keys.clear();
    sc.nc_nb_keys.reserve(sc.ncs.size());
    for (const auto& nc : sc.ncs) {
        if (nc.u_tok < 0 || nc.u_tok >= Lu) continue;
        if (nc.is_del) {
            if (nc.is_neg) { if (sc.nc_del_n[(size_t)nc.u_tok] < 65000) sc.nc_del_n[(size_t)nc.u_tok]++; }
            else           { if (sc.nc_del_p[(size_t)nc.u_tok] < 65000) sc.nc_del_p[(size_t)nc.u_tok]++; }
        } else {
            if (sc.nc_ins[(size_t)nc.u_tok] < 65000) sc.nc_ins[(size_t)nc.u_tok]++;
        }
        sc.nc_nb_keys.push_back(((uint64_t)(uint32_t)nc.u_tok << 32) | (uint32_t)nc.nb_id);
    }
    std::sort(sc.nc_nb_keys.begin(), sc.nc_nb_keys.end());
    sc.nc_nb_keys.erase(std::unique(sc.nc_nb_keys.begin(), sc.nc_nb_keys.end()), sc.nc_nb_keys.end());

    const double p0_snp = std::max(1e-6, eps_hpc / 3.0);

    // 1. Validate LCHIL SNP sites (multi-allelic, zero MAF cutoff!).
    std::sort(sc.diffs.begin(), sc.diffs.end(), [](const carina::LchilDiff& a, const carina::LchilDiff& b) {
        if (a.raw_pos != b.raw_pos) return a.raw_pos < b.raw_pos;
        if (a.nb_id != b.nb_id) return a.nb_id < b.nb_id;
        return a.alt_b < b.alt_b;
    });

    const size_t Nd = sc.diffs.size();
    for (size_t i = 0; i < Nd; ) {
        size_t j = i + 1;
        const int32_t rp = sc.diffs[i].raw_pos;
        while (j < Nd && sc.diffs[j].raw_pos == rp) ++j;
        const int32_t ut = sc.diffs[i].u_tok;
        const uint8_t ref_b = sc.diffs[i].ref_b;
        if (ut < 0 || ut >= Lu || ref_b >= 4 || is_in_short_str(RU.bases, ut)) { i = j; continue; }

        int alt_p[4] = {0, 0, 0, 0};
        int alt_n[4] = {0, 0, 0, 0};
        int tot_ap = 0, tot_an = 0;
        for (size_t k = i; k < j; ++k) {
            if (k > i && sc.diffs[k].nb_id == sc.diffs[k - 1].nb_id) continue;
            const uint8_t ab = sc.diffs[k].alt_b;
            if (ab >= 4) continue;
            if (sc.diffs[k].is_neg) { alt_n[ab]++; tot_an++; }
            else                    { alt_p[ab]++; tot_ap++; }
        }
        const int cp_tot = std::max(0, (int)sc.cov_p[(size_t)ut] - (int)sc.nc_del_p[(size_t)ut]);
        const int cn_tot = std::max(0, (int)sc.cov_n[(size_t)ut] - (int)sc.nc_del_n[(size_t)ut]);
        alt_p[ref_b] += std::max(0, cp_tot - tot_ap) + (u_pneg ? 0 : 1);
        alt_n[ref_b] += std::max(0, cn_tot - tot_an) + (u_pneg ? 1 : 0);

        const int np = alt_p[0] + alt_p[1] + alt_p[2] + alt_p[3];
        const int nn = alt_n[0] + alt_n[1] + alt_n[2] + alt_n[3];
        const int tot = np + nn;
        if (tot < min_cov) { i = j; continue; }

        // Mask +/-2 neighborhood ONLY for genuine non-length-conserving indel pileups (>=15%).
        bool near_ind = false;
        for (int tw = std::max(0, ut - 2); tw <= std::min(Lu - 1, ut + 2); ++tw) {
            const int tw_tot = (int)sc.cov_p[(size_t)tw] + (int)sc.cov_n[(size_t)tw] + 1;
            const int tw_ind = (int)sc.nc_del_p[(size_t)tw] + (int)sc.nc_del_n[(size_t)tw] + (int)sc.nc_ins[(size_t)tw];
            if (tw_tot >= min_cov && tw_ind * 20 >= tw_tot * 3) { near_ind = true; break; }
        }
        if (near_ind) { i = j; continue; }

        constexpr double kMinAltFrac = 0.05; // 1/20 copy-fraction floor (preserves 15-copy segdup PSVs at 6.7%, suppresses 2-4% coincident errors at >=100x)
        const int min_alt = std::max(3, (int)std::ceil(std::max(3.0 * p0_snp, kMinAltFrac) * (double)tot));
        const double bic_thr = 0.5 * std::log((double)tot) + tau_offset;
        uint8_t valid_mask = 0u;
        int n_valid = 0;
        double best_minor_llr = -1e9;
        int major_a = 0;
        for (int a = 1; a < 4; ++a) {
            if (alt_p[a] + alt_n[a] > alt_p[major_a] + alt_n[major_a]) major_a = a;
        }
        if (alt_p[major_a] + alt_n[major_a] >= min_alt) {
            valid_mask |= (uint8_t)(1u << major_a);
            ++n_valid;
        }
        for (int a = 0; a < 4; ++a) {
            if (a == major_a) continue;
            const int kp = alt_p[a];
            const int kn = alt_n[a];
            const int ka = kp + kn;
            if (ka < min_alt) continue;
            if (np >= 4 && nn >= 4 && (kp == 0 || kn == 0)) continue;
            auto [llr_h0, llr_sb] = strand_bb_psv_test(kp, np, kn, nn, p0_snp, phi_bb);
            if (llr_h0 > bic_thr && llr_sb > 0.0) {
                valid_mask |= (uint8_t)(1u << a);
                ++n_valid;
                if (llr_h0 > best_minor_llr) best_minor_llr = llr_h0;
            }
        }
        if (n_valid >= 2) {
            if (n_valid > sc.max_alleles) sc.max_alleles = n_valid;
            if (!sc.snps.empty() && rp - sc.snps.back().raw_pos <= 5) {
                if (best_minor_llr > sc.snps.back().llr) {
                    sc.snps.back() = {rp, ut, ref_b, valid_mask, best_minor_llr, i, j};
                }
            } else {
                sc.snps.push_back({rp, ut, ref_b, valid_mask, best_minor_llr, i, j});
            }
        }
        i = j;
    }

    if ((int)sc.seen_gen.size() < Nnb) {
        sc.seen_gen.assign((size_t)Nnb, 0u);
        sc.nb_alt.assign((size_t)Nnb, 0u);
    }

    for (size_t si = 0; si < sc.snps.size(); ++si) {
        const auto& ps = sc.snps[si];
        // Note: if u's own base is NOT in valid_mask (e.g., u had a sequencing error at a
        // validated site), we still score it when valid_mask has >=2 alleles? Only if u has
        // a third error allele; if u is singleton of a non-validated allele, skip until rescue
        // (or allow scoring neighbors against ref_b so flipped-site rescue can catch it!).
        const bool u_is_valid = ((ps.valid_mask & (1u << ps.ref_b)) != 0u);
        uint32_t gen = ++sc.cur_gen;
        if (gen == 0u) {
            std::fill(sc.seen_gen.begin(), sc.seen_gen.end(), 0u);
            gen = ++sc.cur_gen;
        }
        for (size_t k = ps.g_beg; k < ps.g_end; ++k) {
            if (k > ps.g_beg && sc.diffs[k].nb_id == sc.diffs[k - 1].nb_id) continue;
            const int ni = sc.diffs[k].nb_id;
            sc.seen_gen[(size_t)ni] = gen;
            sc.nb_alt[(size_t)ni] = sc.diffs[k].alt_b;
        }
        const uint64_t tok_hi = (uint64_t)(uint32_t)ps.u_tok << 32;
        for (int ni = 0; ni < Nnb; ++ni) {
            const auto& a = alns[(size_t)ni];
            if (only_dov_cont && a.type != 1 && a.type != 2) continue;
            if (ps.u_tok < a.u_beg || ps.u_tok >= a.u_end) continue;
            if (sc.seen_gen[(size_t)ni] == gen) {
                const uint8_t ab = sc.nb_alt[(size_t)ni];
                if (ab < 4u && (ps.valid_mask & (1u << ab)) != 0u) {
                    if (sc.nb_dis[(size_t)ni] == 0) {
                        sc.first_dis_site[(size_t)ni] = (int32_t)si;
                        sc.first_dis_alt[(size_t)ni] = ab;
                    } else {
                        sc.first_dis_site[(size_t)ni] = -2;
                    }
                    sc.nb_dis[(size_t)ni]++;
                }
            } else if (u_is_valid) {
                if (!std::binary_search(sc.nc_nb_keys.begin(), sc.nc_nb_keys.end(), tok_hi | (uint32_t)ni)) {
                    sc.nb_agree[(size_t)ni]++;
                }
            }
        }
    }

    return (int)sc.snps.size();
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
                for (uint32_t j = 0; j < ke->len; ++j) {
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
// 5. 3-Round Exact SNP/PSV-Preserving Haplotype-Aware Error Correction
//    - Self-stops when round >= 2 and edit_frac < 1e-5.
//    - Inverse-occurrence-weighted candidate ranking with coverage-scaled cap
//      max(100, ceil(4 * med_occ)).
//    - Strand-concordant Beta-Binomial informative sites (NO maf >= 0.16 cliff).
//    - Exact 0-mismatch haplotype filtering + per-site Hamming-1 flipped-site
//      rescue when a read suffered a raw error at 1 informative site.
//    - PSV-safe base consensus + strand-balanced homopolymer run-length median.
// =============================================================================
static inline EcStats run_hap_ec(
    carina_ext::PackedReadStore& store,
    const carina::RegimeMixture& mix,
    const std::string& tmp_dir,
    int n_threads,
    int max_rounds = 3
) {
    (void)n_threads;
    EcStats st;
    const auto t0 = std::chrono::steady_clock::now();
    const uint32_t N = (uint32_t)store.size();
    st.total_reads = N;
    if (N < 4) return st;

    double cur_eps = 0.004;
    if (!mix.regimes.empty()) {
        double wsum = 0.0, esum = 0.0;
        for (const auto& rp : mix.regimes) {
            if (!rp.is_short && rp.count > 0) {
                esum += rp.eps_rle * (double)rp.count;
                wsum += (double)rp.count;
            }
        }
        if (wsum > 0.0) cur_eps = std::max(1e-6, std::min(esum / wsum, 0.5));
    }

    constexpr double kPhiBaseDisp = 0.002; // baseline Beta-Binomial overdispersion for motif noise
    constexpr double kPhiErrSlope = 0.35;  // overdispersion growth with empirical HPC error rate
    constexpr double kTauOffsetEc = 4.5;   // BIC offset for conservative informative-site calling
    constexpr double kStopEditFrac = 1e-5; // self-stopping edit fraction after round >= 2

    struct InsVote {
        int32_t pos;
        uint8_t len;
        uint8_t b[3];
        uint16_t r[3];
        int32_t ni;
    };
    auto ins_sig = [](const InsVote& iv) noexcept -> uint32_t {
        uint32_t s = iv.len;
        for (uint8_t k = 0; k < iv.len; ++k) s = (s << 2) | (iv.b[k] & 3u);
        return s;
    };
    auto vec_med2 = [](std::vector<uint16_t>& v) noexcept -> int {
        std::sort(v.begin(), v.end());
        const size_t n = v.size();
        return (int)v[(n - 1) / 2] + (int)v[n / 2];
    };

    std::vector<uint8_t> prev_edited(N, 1u);
    std::vector<uint8_t> prev_hpc_edited(N, 1u);
    std::vector<uint64_t> prev_hpc_mask(N, ~0ULL);
    auto pos_to_bit = [](int pos, int len) noexcept -> uint64_t {
        if (pos <= 0 || len <= 1) return 1ULL;
        const uint64_t b = ((uint64_t)pos * 64ULL) / (uint64_t)len;
        return 1ULL << ((b >= 64ULL) ? 63ULL : b);
    };

    for (int round = 0; round < max_rounds; ++round) {
        const auto tr0 = std::chrono::steady_clock::now();
        const HpcSeedParams sp = calibrate_hpc_seed(store.total_rle_bases, cur_eps, 51);
        HpcIndex idx;
        if (!idx.build_from_reads(store, sp.K, sp.W, tmp_dir + "/ec_idx_r" + std::to_string(round), n_threads)) {
            std::cerr << "[ERROR] Failed building v10 EC HpcIndex\n";
            st.ok = false;
            return st;
        }
        const double t_idx = std::chrono::duration<double>(std::chrono::steady_clock::now() - tr0).count();
        cur_eps = estimate_emp_eps_hpc(store, idx, n_threads, cur_eps);
        const double cur_phi = std::min(0.5, kPhiBaseDisp + kPhiErrSlope * cur_eps);
        // Add a modest Laplace floor to null error rate in site screening so post-EC
        // residual 3-read artifacts in 200x repeats do not inflate false informative sites.
        const double eps_screen = cur_eps + 0.0005;
        const double p0_err = std::max(1e-6, eps_screen / 3.0);

        const int est_1n = std::max(6, (int)(idx.med_occ / 2ULL));
        const int min_sup = std::max(3, (est_1n + 2) / 5);
        const int max_cands = std::max(100, (int)std::ceil(4.0 * (double)idx.med_occ));
        const int max_nbs = std::max(36, std::min(56, (int)idx.med_occ));
        const int tile_cap = std::max(24, std::min(36, (int)idx.med_occ));

        std::cerr << "[CARINA-V10-EC] R" << (round + 1) << " idx " << std::fixed << std::setprecision(2) << t_idx
                  << "s (K=" << sp.K << " W=" << sp.W << " S=" << (idx.sketch_mask + 1ULL)
                  << " med=" << idx.med_occ << " t0max=" << idx.tier0_max
                  << " keys=" << idx.total_kept_keys << " post=" << idx.total_kept_postings
                  << " eps=" << std::scientific << std::setprecision(2) << cur_eps << std::fixed << ")\n";

        carina_ext::PackedReadStore next_store;
        if (!next_store.open_for_write(tmp_dir + "/v10_ec_r" + std::to_string(round) + ".2bit", true)) {
            std::cerr << "[ERROR] Failed opening next EC 2-bit backing file\n";
            idx.clear();
            st.ok = false;
            return st;
        }

        constexpr uint32_t kBatchReads = 32768u; // deterministic bounded-RAM output batch
        // In Round >= 2 (R3+), skip reads that were neither edited in the prior round nor
        // share a minimizer near an HPC-base edit (+/-1 bin of 64) of any edited read.
        // This is a deterministic fast-path approximation (atomic 0->1 stores are order-
        // independent, though not strictly identical to a full rescan if K/W/eps shift).
        const bool gate_dirty = (round >= 2);
        std::vector<uint8_t> dirty_read;
        uint64_t round_skipped = 0;
        if (gate_dirty) {
            // Re-run any read edited in the prior round OR sharing a minimizer near an
            // HPC-base edit (SNP/indel, +/-1 bin) of another read; HP-only run-length edits
            // are always re-called from raw reads during polishing and do not alter HPC seeds.
            dirty_read = prev_edited;
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
            for (int s = 0; s < HpcIndex::N_SHARDS; ++s) {
                const auto& sk = idx.shard_keys[(size_t)s];
                for (const auto& ke : sk) {
                    bool hit_ed = false;
                    for (uint32_t j = 0; j < ke.len; ++j) {
                        const uint64_t val = idx.postings[(size_t)(ke.beg + j)];
                        const uint32_t rid = HpcIndex::unpack_rid(val);
                        if (prev_hpc_edited[rid]) {
                            const int32_t p = (int32_t)HpcIndex::unpack_pos(val);
                            const int32_t lr = (int32_t)store.meta[rid].rle_len;
                            if ((prev_hpc_mask[rid] & pos_to_bit(p, lr)) != 0ULL) {
                                hit_ed = true;
                                break;
                            }
                        }
                    }
                    if (hit_ed) {
                        for (uint32_t j = 0; j < ke.len; ++j) {
                            const uint32_t rid = HpcIndex::unpack_rid(idx.postings[(size_t)(ke.beg + j)]);
                            __atomic_store_n(&dirty_read[rid], 1u, __ATOMIC_RELAXED);
                        }
                    }
                }
            }
        }
        std::vector<uint8_t> next_edited(N, 0u);
        std::vector<uint8_t> next_hpc_edited(N, 0u);
        std::vector<uint64_t> next_hpc_mask(N, 0ULL);

        uint64_t round_changed = 0;
        uint64_t round_bases = 0;
        uint64_t round_info = 0;
        uint64_t round_resc = 0;
        uint64_t round_reads_edited = 0;
        uint64_t round_hpc_reads_edited = 0;
        // Pack 2-bit output sequences in parallel (4x less RAM, avoids single-threaded encode bottleneck).
        std::vector<std::vector<uint8_t>> batch_packed(std::min<uint32_t>(N, kBatchReads));
        std::vector<uint32_t> batch_raw_len(std::min<uint32_t>(N, kBatchReads), 0u);
        std::vector<uint32_t> batch_rle_len(std::min<uint32_t>(N, kBatchReads), 0u);
        std::vector<uint64_t> batch_changed;
        std::vector<uint64_t> batch_hmask;

        for (uint32_t b0 = 0; b0 < N; b0 += kBatchReads) {
            const uint32_t b1 = std::min(N, b0 + kBatchReads);
            const uint32_t bsz = b1 - b0;
            batch_changed.assign(bsz, 0ULL);
            batch_hmask.assign(bsz, 0ULL);

            #pragma omp parallel num_threads(n_threads) reduction(+:round_info, round_resc, round_skipped)
            {
                carina::RLESeq RU;
                std::string out_seq;
                std::vector<HpcMin> mins;
                HitAxes hits;
                struct Cand {
                    uint64_t score_w;
                    int nh;
                    uint32_t v;
                    uint8_t rc;
                    int32_t umin, umax;
                    size_t beg, end;
                };
                std::vector<Cand> cands;
                std::vector<std::pair<int32_t, int32_t>> anc;
                AlnScratchV10 asc;
                std::vector<carina_ext::FastAln> nbs;
                std::vector<carina::RLESeq> nb_rles;
                InfoSiteScratch isc;

                // Reusable per-read consensus buffers (zero per-read heap churn).
                std::vector<int> tcnt;
                std::vector<uint8_t> keep_nb;
                std::vector<int> span_zero;
                std::vector<std::array<int, 4>> flip_cnt;
                struct DiffBase { uint32_t pos; uint16_t run; uint8_t b; uint8_t pneg; uint8_t run_ok; };
                struct DiffRun { uint32_t pos; uint16_t run; };
                std::vector<uint16_t> same_bp, same_bn, h_del, same_r;
                std::vector<DiffBase> diff_bases;
                std::vector<DiffRun> diff_runs;
                std::vector<InsVote> kept_ins;
                std::vector<uint16_t> rall_v;
                std::vector<uint32_t> flip_seen_gen;
                std::vector<uint8_t> flip_nb_alt;
                uint32_t flip_gen = 0;

                const double pair_err = cur_eps * 3.0 + 0.01;
                auto emit_packed = [&](uint32_t bi_idx, const std::string& seq_s) {
                    batch_raw_len[bi_idx] = (uint32_t)seq_s.size();
                    batch_rle_len[bi_idx] = carina_ext::pack_dna_2bit(seq_s, batch_packed[bi_idx]);
                };

                #pragma omp for schedule(dynamic, 16)
                for (uint32_t bi = 0; bi < bsz; ++bi) {
                    const uint32_t u = b0 + bi;
                    if (store.meta[u].rle_len < 250u) {
                        store.decode_seq(u, out_seq); emit_packed(bi, out_seq);
                        continue;
                    }
                    if (gate_dirty && !dirty_read[u]) {
                        store.decode_seq(u, out_seq); emit_packed(bi, out_seq);
                        ++round_skipped;
                        continue;
                    }
                    store.decode_rle(u, RU);
                    const int Lu = (int)RU.bases.size();
                    const bool u_pneg = store.is_flipped(u);
                    const uint8_t u_thap = store.meta[u].trio_hap;

                    idx.extract_minimizers(RU.bases, mins);
                    hits.clear();
                    for (const auto& m : mins) {
                        const auto* ke = idx.find_span(m.key, m.hash);
                        if (!ke) continue;
                        for (uint32_t j = 0; j < ke->len; ++j) {
                            const uint64_t val = idx.postings[(size_t)(ke->beg + j)];
                            const uint32_t v = HpcIndex::unpack_rid(val);
                            if (v == u) continue;
                            const uint8_t v_thap = store.meta[v].trio_hap;
                            if (u_thap != 0u && v_thap != 0u && u_thap != v_thap) continue;
                            const uint8_t rc = (m.ori != HpcIndex::unpack_ori(val)) ? 1u : 0u;
                            int32_t vp = (int32_t)HpcIndex::unpack_pos(val);
                            if (rc) vp = (int32_t)store.meta[v].rle_len - vp - sp.K;
                            hits.push_back(WeightedHit::make(v, rc, (int32_t)m.pos, vp, ke->raw_occ));
                        }
                    }
                    if (hits.empty()) {
                        store.decode_seq(u, out_seq); emit_packed(bi, out_seq);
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
                        Cand best_c{0ULL, 0, hv, hrc, 0, 0, 0, 0};
                        while (i < hits.size() && hits[i].v() == hv && hits[i].rc() == hrc) {
                            const auto selection = hits.gather(i, max_dg);
                            const size_t j = selection.end;
                            const uint64_t sw = selection.sum;
                            const int32_t umin = selection.lo, umax = selection.hi;
                            const int nh = (int)selection.count;
                            if (nh >= 3 && (sw > best_c.score_w || (sw == best_c.score_w && nh > best_c.nh))) {
                                best_c = {sw, nh, hv, hrc, umin, umax, i, j};
                            }
                            i = j;
                        }
                        if (best_c.nh >= 3) cands.push_back(best_c);
                    }
                    if (cands.empty()) {
                        store.decode_seq(u, out_seq); emit_packed(bi, out_seq);
                        continue;
                    }
                    std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
                        if (a.score_w != b.score_w) return a.score_w > b.score_w;
                        if (a.nh != b.nh) return a.nh > b.nh;
                        if (a.v != b.v) return a.v < b.v;
                        return a.rc < b.rc;
                    });

                    constexpr int kTileSize = 2000;
                    const int n_tiles = std::max(1, (Lu + kTileSize - 1) / kTileSize);
                    tcnt.assign((size_t)n_tiles, 0);
                    int n_used = 0;
                    const int hard_nb_cap = max_nbs + std::min(32, n_tiles * 3);
                    int attempted = 0;
                    for (const auto& c : cands) {
                        const int32_t est_span = c.umax - c.umin + sp.K;
                        if (est_span < 350 && c.umin > 1200 && Lu - c.umax > 1200) continue;
                        const int t0i = std::max(0, std::min(c.umin / kTileSize, n_tiles - 1));
                        const int t1i = std::max(0, std::min(c.umax / kTileSize, n_tiles - 1));
                        bool need = false;
                        for (int t = t0i; t <= t1i; ++t) {
                            if (tcnt[(size_t)t] < tile_cap) { need = true; break; }
                        }
                        if (!need && n_used >= max_nbs) continue;
                        if (++attempted > max_cands) break;

                        if ((size_t)n_used == nb_rles.size()) nb_rles.emplace_back();
                        if ((size_t)n_used == nbs.size()) nbs.emplace_back();
                        auto& cur_rv = nb_rles[(size_t)n_used];
                        auto& cur_aln = nbs[(size_t)n_used];
                        if (c.rc) store.decode_rle_rc(c.v, cur_rv);
                        else store.decode_rle(c.v, cur_rv);

                        if (align_axes(RU, cur_rv, hits, c.beg, c.end, anc, sp.K, 350, pair_err, cur_aln, asc)) {
                            cur_aln.v = c.v;
                            cur_aln.rc = c.rc;
                            cur_aln.v_phys_neg = (uint8_t)((c.rc != 0u) ^ store.is_flipped(c.v));
                            const int at0 = std::max(0, std::min(cur_aln.u_beg / kTileSize, n_tiles - 1));
                            const int at1 = std::max(0, std::min((cur_aln.u_end - 1) / kTileSize, n_tiles - 1));
                            for (int t = at0; t <= at1; ++t) tcnt[(size_t)t]++;
                            if (++n_used >= hard_nb_cap) break;
                        }
                    }
                    if (n_used < 2) {
                        store.decode_seq(u, out_seq); emit_packed(bi, out_seq);
                        continue;
                    }

                    const int Nnb = n_used;
                    const int n_info = screen_informative_sites_v10(
                        RU, u_pneg, nbs, nb_rles, false, eps_screen, cur_phi, kTauOffsetEc, 6, isc, Nnb);
                    round_info += (uint64_t)n_info;

                    // Exact 0-mismatch haplotype filtering + per-site Hamming-1 flipped-site rescue.
                    keep_nb.assign((size_t)Nnb, 1u);
                    if (n_info > 0) {
                        for (int ni = 0; ni < Nnb; ++ni) {
                            if (isc.nb_dis[(size_t)ni] > 0) keep_nb[(size_t)ni] = 0u;
                        }
                        const size_t n_snps = isc.snps.size();
                        if (n_snps >= 3) {
                            span_zero.assign(n_snps, 0);
                            flip_cnt.assign(n_snps, {0, 0, 0, 0});
                            for (int ni = 0; ni < Nnb; ++ni) {
                                if (keep_nb[(size_t)ni]) {
                                    const int ub = nbs[(size_t)ni].u_beg;
                                    const int ue = nbs[(size_t)ni].u_end;
                                    for (size_t si = 0; si < n_snps; ++si) {
                                        if (isc.snps[si].u_tok >= ub && isc.snps[si].u_tok < ue) span_zero[si]++;
                                    }
                                } else if (isc.nb_dis[(size_t)ni] == 1 && isc.nb_agree[(size_t)ni] >= 2) {
                                    const int32_t si = isc.first_dis_site[(size_t)ni];
                                    const uint8_t ab = isc.first_dis_alt[(size_t)ni];
                                    if (si >= 0 && (size_t)si < n_snps && ab < 4u) {
                                        flip_cnt[(size_t)si][ab]++;
                                    }
                                }
                            }
                            int best_si = -1;
                            uint8_t best_ab = 4u;
                            int best_fc = 0;
                            for (size_t si = 0; si < n_snps; ++si) {
                                // Include u itself (+1) in span_zero when checking raw error support.
                                const int sz_tot = span_zero[si] + 1;
                                if (sz_tot >= min_sup) continue;
                                int top1 = 0, top2 = 0;
                                uint8_t a1 = 4u;
                                for (uint8_t a = 0; a < 4u; ++a) {
                                    int c = flip_cnt[si][a];
                                    if (c > top1) { top2 = top1; top1 = c; a1 = a; }
                                    else if (c > top2) { top2 = c; }
                                }
                                if (top1 >= min_sup && top1 > top2 && top1 >= 2 * sz_tot && top1 > best_fc) {
                                    best_fc = top1;
                                    best_si = (int)si;
                                    best_ab = a1;
                                }
                            }
                            if (best_si >= 0) {
                                // Re-filter keep_nb with u's virtual allele at best_si flipped to best_ab.
                                const auto& ps = isc.snps[(size_t)best_si];
                                if ((int)flip_seen_gen.size() < Nnb) {
                                    flip_seen_gen.assign((size_t)Nnb, 0u);
                                    flip_nb_alt.assign((size_t)Nnb, 4u);
                                }
                                uint32_t fg = ++flip_gen;
                                if (fg == 0u) {
                                    std::fill(flip_seen_gen.begin(), flip_seen_gen.end(), 0u);
                                    fg = ++flip_gen;
                                }
                                for (size_t k = ps.g_beg; k < ps.g_end; ++k) {
                                    if (k > ps.g_beg && isc.diffs[k].nb_id == isc.diffs[k - 1].nb_id) continue;
                                    flip_seen_gen[(size_t)isc.diffs[k].nb_id] = fg;
                                    flip_nb_alt[(size_t)isc.diffs[k].nb_id] = isc.diffs[k].alt_b;
                                }
                                for (int ni = 0; ni < Nnb; ++ni) {
                                    const auto& a = nbs[(size_t)ni];
                                    if (ps.u_tok < a.u_beg || ps.u_tok >= a.u_end) continue;
                                    int nd = isc.nb_dis[(size_t)ni];
                                    if (flip_seen_gen[(size_t)ni] == fg) {
                                        const uint8_t ab = flip_nb_alt[(size_t)ni];
                                        if (ab == best_ab) nd -= 1;
                                    } else if ((ps.valid_mask & (1u << ps.ref_b)) != 0u) {
                                        nd += 1;
                                    }
                                    keep_nb[(size_t)ni] = (nd <= 0) ? 1u : 0u;
                                }
                                ++round_resc;
                            }
                        }
                    }

                    // Pass C (fused single-pass sparse consensus):
                    // Accumulates same-base and same-run counts in compact L1-resident flat arrays
                    // using 64-token memcmp fast paths (auto-vectorized increments, zero base2code
                    // calls on matching bases), recording only sparse base/run discrepancies.
                    const uint16_t u_init_p = u_pneg ? 0u : 1u;
                    const uint16_t u_init_n = u_pneg ? 1u : 0u;
                    same_bp.assign((size_t)Lu, u_init_p);
                    same_bn.assign((size_t)Lu, u_init_n);
                    h_del.assign((size_t)Lu, 0u);
                    same_r.assign((size_t)Lu, 1u);
                    diff_bases.clear();
                    diff_runs.clear();
                    kept_ins.clear();

                    const char* ub = RU.bases.data();
                    const uint16_t* ur = RU.runs.data();
                    uint16_t* sbp_ptr = same_bp.data();
                    uint16_t* sbn_ptr = same_bn.data();
                    uint16_t* sr_ptr = same_r.data();
                    uint16_t* del_ptr = h_del.data();

                    for (int ni = 0; ni < Nnb; ++ni) {
                        if (!keep_nb[(size_t)ni]) continue;
                        const auto& aln = nbs[(size_t)ni];
                        const auto& VR = nb_rles[(size_t)ni];
                        const int Lv = (int)VR.bases.size();
                        const uint8_t pneg = aln.v_phys_neg;
                        uint16_t* sb_tgt = pneg ? sbn_ptr : sbp_ptr;
                        const char* vb = VR.bases.data();
                        const uint16_t* vr = VR.runs.data();
                        int cu = aln.u_beg, cv = aln.v_beg;
                        for (uint32_t cop : aln.cigar) {
                            const uint32_t op = cop & 3u;
                            const uint32_t len = cop >> 2;
                            if (op == 0u) {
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
                                        diff_bases.push_back({(uint32_t)ui, 0u, carina::base2code(vb[vi]), pneg, 0u});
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
                                                diff_bases.push_back({(uint32_t)uq, vr[vq], carina::base2code(vb[vq]), pneg, 1u});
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
                                        diff_bases.push_back({(uint32_t)ui, vr[vi], carina::base2code(vb[vi]), pneg, 1u});
                                    }
                                }
                                // Trailing edge [rk1, k1)
                                for (; k < k1; ++k) {
                                    const int ui = cu + k, vi = cv + k;
                                    if (vb[vi] == ub[ui]) {
                                        if (sb_tgt[ui] < 65000u) sb_tgt[ui]++;
                                    } else {
                                        diff_bases.push_back({(uint32_t)ui, 0u, carina::base2code(vb[vi]), pneg, 0u});
                                    }
                                }
                                cu += (int)len;
                                cv += (int)len;
                            } else if (op == 1u) {
                                if (cu > 0 && cu < Lu && len >= 1u && len <= 3u && cv >= 0 && cv + (int)len <= Lv) {
                                    InsVote iv{};
                                    iv.pos = cu;
                                    iv.len = (uint8_t)len;
                                    iv.ni = ni;
                                    for (uint32_t k = 0; k < len; ++k) {
                                        iv.b[k] = carina::base2code(vb[cv + (int)k]);
                                        iv.r[k] = vr[cv + (int)k];
                                    }
                                    kept_ins.push_back(iv);
                                }
                                cv += (int)len;
                            } else {
                                const int k0 = std::max(0, -cu);
                                const int k1 = std::min((int)len, Lu - cu);
                                for (int k = k0; k < k1; ++k) {
                                    if (del_ptr[cu + k] < 65000u) del_ptr[cu + k]++;
                                }
                                cu += (int)len;
                            }
                        }
                    }

                    std::sort(diff_bases.begin(), diff_bases.end(), [](const DiffBase& a, const DiffBase& b) {
                        if (a.pos != b.pos) return a.pos < b.pos;
                        if (a.b != b.b) return a.b < b.b;
                        if (a.pneg != b.pneg) return a.pneg < b.pneg;
                        if (a.run_ok != b.run_ok) return a.run_ok < b.run_ok;
                        return a.run < b.run;
                    });
                    std::sort(diff_runs.begin(), diff_runs.end(), [](const DiffRun& a, const DiffRun& b) {
                        if (a.pos != b.pos) return a.pos < b.pos;
                        return a.run < b.run;
                    });
                    std::sort(kept_ins.begin(), kept_ins.end(), [&](const InsVote& a, const InsVote& b) {
                        if (a.pos != b.pos) return a.pos < b.pos;
                        const uint32_t sa = ins_sig(a), sb = ins_sig(b);
                        if (sa != sb) return sa < sb;
                        return a.r[0] < b.r[0];
                    });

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
                    uint64_t edit_bp = 0;
                    uint64_t emask = 0ULL;
                    size_t db_ptr = 0, dr_ptr = 0, ins_ptr = 0;
                    for (int t = 0; t < Lu; ++t) {
                        while (db_ptr < diff_bases.size() && diff_bases[db_ptr].pos < (uint32_t)t) ++db_ptr;
                        size_t db_end = db_ptr;
                        while (db_end < diff_bases.size() && diff_bases[db_end].pos == (uint32_t)t) ++db_end;
                        const int n_db = (int)(db_end - db_ptr);
                        const int up_c = (int)sbp_ptr[t];
                        const int un_c = (int)sbn_ptr[t];
                        const int d_c = (int)del_ptr[t];
                        const int cov = up_c + un_c + n_db + d_c;

                        while (ins_ptr < kept_ins.size() && kept_ins[ins_ptr].pos < t) ++ins_ptr;
                        if (ins_ptr < kept_ins.size() && kept_ins[ins_ptr].pos == t && cov >= 4) {
                            size_t ie = ins_ptr;
                            while (ie < kept_ins.size() && kept_ins[ie].pos == t) ++ie;
                            size_t best_s = ins_ptr, best_e = ins_ptr, best_cnt = 0;
                            for (size_t k = ins_ptr; k < ie; ) {
                                size_t k2 = k + 1;
                                const uint32_t sk = ins_sig(kept_ins[k]);
                                while (k2 < ie && ins_sig(kept_ins[k2]) == sk) ++k2;
                                if (k2 - k > best_cnt) { best_cnt = k2 - k; best_s = k; best_e = k2; }
                                k = k2;
                            }
                            if ((int)best_cnt >= 3 && (int)best_cnt * 20 >= cov * 11) {
                                const uint8_t ilen = kept_ins[best_s].len;
                                for (uint8_t j = 0; j < ilen; ++j) {
                                    rall_v.clear();
                                    for (size_t k = best_s; k < best_e; ++k) rall_v.push_back(kept_ins[k].r[j]);
                                    const uint16_t r_ins = std::max<uint16_t>(1u, (uint16_t)((vec_med2(rall_v) + 1) / 2));
                                    out_seq.append(r_ins, carina::code2base(kept_ins[best_s].b[j]));
                                    edit_bp += r_ins;
                                }
                                emask |= pos_to_bit(t, Lu);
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
                            if (call_run == 1u) out_seq.push_back(ch);
                            else out_seq.append(call_run, ch);
                            db_ptr = db_end;
                            dr_ptr = dr_end;
                            continue;
                        }

                        // General path: resolve deletion / substitution with PSV-safe guard.
                        const uint8_t bu = carina::base2code(ub[t]);
                        uint8_t cb = bu;
                        if (cov >= 4) {
                            int cp[4] = {0, 0, 0, 0}, cn[4] = {0, 0, 0, 0};
                            cp[bu] = up_c;
                            cn[bu] = un_c;
                            for (size_t k = db_ptr; k < db_end; ++k) {
                                const uint8_t ab = diff_bases[k].b;
                                if (diff_bases[k].pneg) cn[ab]++; else cp[ab]++;
                            }
                            const int u_sup = up_c + un_c;
                            const int np_t = cp[0] + cp[1] + cp[2] + cp[3];
                            const int nn_t = cn[0] + cn[1] + cn[2] + cn[3];
                            const bool u_strand_ok = (np_t < 4 || up_c >= 1) && (nn_t < 4 || un_c >= 1);
                            const int psv_sup_thr = std::max(4, (int)std::ceil(3.0 * (double)cov * p0_err));
                            const bool u_supported = (u_sup >= 3 && u_sup * 4 >= cov)
                                                  || (u_sup >= psv_sup_thr && u_strand_ok);
                            if (!u_supported && d_c >= 4 && d_c * 10 >= cov * 7) {
                                cb = 4u;
                            } else {
                                const int btot = np_t + nn_t;
                                uint8_t best_a = bu;
                                int best_c = u_sup;
                                for (uint8_t a = 0; a < 4u; ++a) {
                                    const int ca = cp[a] + cn[a];
                                    if (ca > best_c) { best_c = ca; best_a = a; }
                                }
                                if (best_a != bu && !u_supported && best_c >= 3 && best_c * 10 >= 7 * btot) {
                                    cb = best_a;
                                }
                            }
                        }
                        if (cb == 4u) {
                            edit_bp += ur[t];
                            emask |= pos_to_bit(t, Lu);
                            db_ptr = db_end;
                            dr_ptr = dr_end;
                            continue;
                        }
                        const char ch = carina::code2base(cb);
                        uint16_t call_run = ur[t];
                        if (cb != bu) {
                            edit_bp += ur[t];
                            emask |= pos_to_bit(t, Lu);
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
                        if (call_run == 1u) out_seq.push_back(ch);
                        else out_seq.append(call_run, ch);
                        db_ptr = db_end;
                        dr_ptr = dr_end;
                    }
                    if (out_seq.empty()) store.decode_seq(u, out_seq);
                    // Smear HPC-base edit mask by +/-1 bin (~+/-300 RLE tokens) so shared minimizers
                    // flanking an HPC SNP/indel flag affected neighbors in the next round.
                    if (emask != 0ULL) {
                        emask |= (emask << 1) | (emask >> 1);
                    }
                    batch_hmask[bi] = emask;
                    batch_changed[bi] = edit_bp;
                    emit_packed(bi, out_seq);
                }
            } // end omp parallel

            for (uint32_t bi = 0; bi < bsz; ++bi) {
                const uint32_t u = b0 + bi;
                round_changed += batch_changed[bi];
                round_bases += batch_raw_len[bi];
                if (batch_changed[bi] > 0ULL) {
                    next_edited[u] = 1u;
                    ++round_reads_edited;
                }
                if (batch_hmask[bi] != 0ULL) {
                    next_hpc_edited[u] = 1u;
                    next_hpc_mask[u] = batch_hmask[bi];
                    ++round_hpc_reads_edited;
                }
                next_store.append_packed(batch_packed[bi].data(), batch_packed[bi].size(),
                                         batch_raw_len[bi], batch_rle_len[bi],
                                         store.meta[u].mean_q, store.meta[u].regime,
                                         store.is_flipped(u), store.meta[u].h, store.meta[u].trio_hap);
            }
        }

        idx.clear();
        if (!next_store.finalize_and_mmap(false)) {
            std::cerr << "[ERROR] Failed finalizing EC next_store\n";
            st.ok = false;
            return st;
        }
        store = std::move(next_store);
        st.rounds_run = round + 1;
        st.bases_changed += round_changed;
        st.informative_sites = round_info;
        st.flipped_het_rescued += round_resc;
        st.emp_eps_hpc = cur_eps;

        const double dt_r = std::chrono::duration<double>(std::chrono::steady_clock::now() - tr0).count();
        const double frac_chg = (double)round_changed / (double)std::max<uint64_t>(1ULL, round_bases);
        prev_edited.swap(next_edited);
        prev_hpc_edited.swap(next_hpc_edited);
        prev_hpc_mask.swap(next_hpc_mask);
        std::cerr << "[CARINA-V10-EC] R" << (round + 1) << "/" << max_rounds << " done in "
                  << std::fixed << std::setprecision(2) << dt_r << "s | edit_bp=" << round_changed
                  << " (" << std::setprecision(5) << (frac_chg * 100.0) << "%) | r_edit=" << round_reads_edited
                  << " (hpc=" << round_hpc_reads_edited << ") skip=" << round_skipped << " | info=" << round_info
                  << " | flipped_resc=" << round_resc << "\n";
        if (round_changed == 0ULL || (round + 1 >= 2 && frac_chg < kStopEditFrac)) break;
    }

    st.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return st;
}

} // namespace carina::v10
