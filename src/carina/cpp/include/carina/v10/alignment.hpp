#pragma once

#include "carina/common.hpp"
#include "carina/v10/edit_band.hpp"

#if defined(__AVX2__)
#include <immintrin.h>
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <utility>
#include <vector>

// Alignment of two sequences written in runs of equal bases, between anchors that they share.
namespace carina_ext {

struct FastAln {
    uint32_t v = 0;
    uint8_t rc = 0;
    uint8_t type = 0; // 0=none, 1=CONTAINMENT, 2=DOVETAIL, 3=INTERNAL_BREAK
    uint8_t u_suffix = 0; // for DOVETAIL: 1 if u suffix overlaps v prefix
    int32_t u_beg = 0, u_end = 0; // RLE coords on u
    int32_t v_beg = 0, v_end = 0; // RLE coords on v (oriented if rc)
    int32_t u_len = 0, v_len = 0; // RLE lengths
    int32_t n_match = 0, n_sub = 0, n_indel = 0;
    int32_t int_sub = 0;          // interior non-HP RLE substitutions (away from 40-RLE ends)
    int32_t int_indel = 0;        // interior non-HP RLE indels
    int32_t int_gaps = 0;         // the same, each counted once whatever its length
    int32_t int_len = 0;
    double ident = 0.0;
    std::vector<uint32_t> cigar;  // (len << 2) | op (0=M/X, 1=I in v, 2=D in v)
};

static inline void ext_append_cigar(std::vector<uint32_t>& cigar, uint32_t op, uint32_t len) {
    if (len == 0) return;
    if (!cigar.empty() && (cigar.back() & 3u) == op) cigar.back() += (len << 2);
    else cigar.push_back((len << 2) | op);
}

static inline void ext_xdrop_end(
    const char* A, int la,
    const char* B, int lb,
    bool reverse_dir,
    int& ext_a, int& ext_b,
    std::vector<uint32_t>& out_cig,
    int& n_match, int& n_sub, int& n_indel,
    carina::v10::edit_band::Scratch& band
) {
    ext_a = 0; ext_b = 0; out_cig.clear();
    int max_e = std::min(la, lb);
    if (max_e <= 0) return;

    // 1. Fast 8-byte exact-match walk first (handles 95% of HiFi read tips in O(tip/8) with 0 DP!)
    int eq = 0;
    if (!reverse_dir) {
        while (eq + 8 <= max_e) {
            uint64_t wa, wb;
            std::memcpy(&wa, A + eq, 8);
            std::memcpy(&wb, B + eq, 8);
            if (wa != wb) {
                if constexpr (std::endian::native == std::endian::little) eq += (std::countr_zero(wa ^ wb) >> 3);
                else eq += (std::countl_zero(wa ^ wb) >> 3);
                break;
            }
            eq += 8;
        }
        while (eq < max_e && A[eq] == B[eq]) ++eq;
    } else {
        while (eq < max_e && A[la - 1 - eq] == B[lb - 1 - eq]) ++eq;
    }
    if (eq == max_e) {
        ext_a = eq; ext_b = eq; n_match += eq;
        if (eq > 0) ext_append_cigar(out_cig, 0, (uint32_t)eq);
        return;
    }

    // 2. Banded X-drop extension from where exact walk stopped (up to 1000 RLE bases)
    const int rem_a = std::min(1000, la - eq);
    const int rem_b = std::min(1000, lb - eq);
    const int bw = 36;
    const int XDROP = 54;
    // Exact same band, scores and traceback precedence as the extension
    // used during read correction. Process this single window only.
    const char* a = A + (reverse_dir ? la - eq - rem_a : eq);
    const char* b = B + (reverse_dir ? lb - eq - rem_b : eq);
    const auto end = band.extension.run(a, rem_a, b, rem_b, bw, reverse_dir, XDROP);
    const int best_i = end.i, best_j = end.j;

    // Backtrack X-drop portion
    std::vector<uint32_t> xops;
    xops.reserve((size_t)(best_i + best_j));
    int ci = best_i, cj = best_j;
    while (ci > 0 || cj > 0) {
        const bool same = ci && cj && a[reverse_dir ? rem_a - ci : ci - 1] == b[reverse_dir ? rem_b - cj : cj - 1];
        const uint8_t d = band.extension.step(ci, cj, same);
        if (d == 0) {
            if (same) ++n_match; else ++n_sub;
            xops.push_back(0);
            --ci; --cj;
        } else if (d == 1) {
            ++n_indel; xops.push_back(2); --ci;
        } else {
            ++n_indel; xops.push_back(1); --cj;
        }
    }

    n_match += eq;
    ext_a = eq + best_i;
    ext_b = eq + best_j;
    if (!reverse_dir) {
        if (eq > 0) ext_append_cigar(out_cig, 0, (uint32_t)eq);
        for (int k = (int)xops.size() - 1; k >= 0; --k) ext_append_cigar(out_cig, xops[k], 1);
    } else {
        // Reverse direction: CIGAR must be in forward reading order (tip -> anchor)
        for (size_t k = 0; k < xops.size(); ++k) ext_append_cigar(out_cig, xops[k], 1);
        if (eq > 0) ext_append_cigar(out_cig, 0, (uint32_t)eq);
    }
}

struct AlnScratch {
    carina::v10::edit_band::Scratch extension;
    std::vector<std::pair<int32_t, int32_t>> chain;
    std::vector<int> dp, prev, nw_dp;
    std::vector<uint32_t> lcig, rcig;
};

// Run-length-aware 3-state Gotoh affine-gap banded alignment for polishing gaps.
// Incorporates |run_a - run_b| inside base matches so low-complexity tandem repeats
// (e.g. (AT)_n with embedded TTT motifs) stay phase-locked rather than drifting in RLE space,
// and affine gaps keep multi-token insertions contiguous for sparse InsObs consensus.
struct PolGotohScratch {
    static constexpr int32_t MIS = -8;
    static constexpr int32_t GO = -10; // first gap base cost
    static constexpr int32_t GE = -2;  // each additional gap base cost
    std::vector<int32_t> rows, base, run;
    std::vector<uint8_t> bt; // bits [1:0]=M prev, [3:2]=D prev, [5:4]=I prev (0=M,1=D,2=I)
    std::vector<uint32_t> rev_ops;
};

// Matches and deletions of `n` neighbouring cells of one row; both depend on the row before only. Of equal
// predecessors the order is M, D, I.
static inline void pol_gotoh_row(
    const int32_t* __restrict m0, const int32_t* __restrict d0, const int32_t* __restrict i0,
    const int32_t* __restrict base, const int32_t* __restrict run, int32_t ca, int32_t ra, int n,
    int32_t* __restrict m1, int32_t* __restrict d1, uint8_t* __restrict bt
) {
    int k = 0;
#if defined(__AVX2__)
    const __m256i v_ca = _mm256_set1_epi32(ca);
    const __m256i v_ra = _mm256_set1_epi32(ra);
    const __m256i v_go = _mm256_set1_epi32(PolGotohScratch::GO);
    const __m256i v_ge = _mm256_set1_epi32(PolGotohScratch::GE);
    const __m256i v_mis = _mm256_set1_epi32(PolGotohScratch::MIS);
    const __m256i v_two = _mm256_set1_epi32(2);
    const __m256i v_four = _mm256_set1_epi32(4);
    const __m256i v_one = _mm256_set1_epi32(1);
    for (; k + 8 <= n; k += 8) {
        const __m256i vm0 = _mm256_loadu_si256((const __m256i*)(m0 + k));
        const __m256i vd0 = _mm256_loadu_si256((const __m256i*)(d0 + k));
        const __m256i vi0 = _mm256_loadu_si256((const __m256i*)(i0 + k));
        const __m256i vmd = _mm256_max_epi32(vm0, vd0);
        const __m256i vmx = _mm256_max_epi32(vmd, vi0);
        const __m256i vb = _mm256_loadu_si256((const __m256i*)(base + k));
        const __m256i vr = _mm256_loadu_si256((const __m256i*)(run + k));
        const __m256i vdiff = _mm256_min_epi32(_mm256_abs_epi32(_mm256_sub_epi32(v_ra, vr)), v_two);
        const __m256i vmat = _mm256_sub_epi32(v_four, vdiff);
        const __m256i vsc = _mm256_blendv_epi8(v_mis, vmat, _mm256_cmpeq_epi32(vb, v_ca));
        _mm256_storeu_si256((__m256i*)(m1 + k), _mm256_add_epi32(vmx, vsc));

        const __m256i pm_d = _mm256_and_si256(_mm256_cmpgt_epi32(vd0, vm0), v_one);
        const __m256i pm = _mm256_blendv_epi8(pm_d, v_two, _mm256_cmpgt_epi32(vi0, vmd));

        const __m256i vm0p = _mm256_add_epi32(_mm256_loadu_si256((const __m256i*)(m0 + k + 1)), v_go);
        const __m256i vd0p = _mm256_add_epi32(_mm256_loadu_si256((const __m256i*)(d0 + k + 1)), v_ge);
        const __m256i vi0p = _mm256_add_epi32(_mm256_loadu_si256((const __m256i*)(i0 + k + 1)), v_go);
        const __m256i vv = _mm256_max_epi32(vm0p, vd0p);
        _mm256_storeu_si256((__m256i*)(d1 + k), _mm256_max_epi32(vv, vi0p));

        const __m256i pd_d = _mm256_and_si256(_mm256_cmpgt_epi32(vd0p, vm0p), v_one);
        const __m256i pd = _mm256_blendv_epi8(pd_d, v_two, _mm256_cmpgt_epi32(vi0p, vv));
        const __m256i vbt32 = _mm256_or_si256(pm, _mm256_slli_epi32(pd, 2));
        alignas(32) int32_t tmp[8];
        _mm256_store_si256((__m256i*)tmp, vbt32);
        for (int z = 0; z < 8; ++z) bt[k + z] = (uint8_t)tmp[z];
    }
#endif
    for (; k < n; ++k) {
        const int32_t md = std::max(m0[k], d0[k]), diff = std::abs(ra - run[k]);
        const int32_t pm = i0[k] > md ? 2 : (d0[k] > m0[k] ? 1 : 0);
        m1[k] = std::max(md, i0[k]) + (base[k] == ca ? 4 - std::min(diff, 2) : PolGotohScratch::MIS);
        const int32_t vm = m0[k + 1] + PolGotohScratch::GO, vd = d0[k + 1] + PolGotohScratch::GE, vi = i0[k + 1] + PolGotohScratch::GO, v = std::max(vm, vd);
        const int32_t pd = vi > v ? 2 : (vd > vm ? 1 : 0);
        d1[k] = std::max(v, vi);
        bt[k] = (uint8_t)(pm | (pd << 2));
    }
}

static inline bool pol_banded_gotoh_rl(
    const char* Ab, const uint16_t* Ar, int la,
    const char* Bb, const uint16_t* Br, int lb,
    int extra_band,
    std::vector<uint32_t>& cigar,
    int& n_match, int& n_sub, int& n_indel,
    PolGotohScratch& gs
) {
    if (la == 0 && lb == 0) return true;
    if (la == 0) { ext_append_cigar(cigar, 1, (uint32_t)lb); n_indel += lb; return true; }
    if (lb == 0) { ext_append_cigar(cigar, 2, (uint32_t)la); n_indel += la; return true; }
    if (la == lb && std::memcmp(Ab, Bb, (size_t)la) == 0) {
        bool fast_ok = (la <= 160) || (std::memcmp(Ar, Br, (size_t)la * sizeof(uint16_t)) == 0);
        if (!fast_ok) {
            int rd = 0;
            for (int k = 0; k < la; ++k) if (Ar[k] != Br[k] && ++rd > 1) break;
            fast_ok = (rd <= 1);
        }
        if (fast_ok) {
            ext_append_cigar(cigar, 0, (uint32_t)la);
            n_match += la;
            return true;
        }
    }
    if (la == lb && la <= 120) {
        int mm = 0;
        for (int k = 0; k < la; ++k) if (Ab[k] != Bb[k] && ++mm > 3) break;
        if (mm <= 3) {
            ext_append_cigar(cigar, 0, (uint32_t)la);
            n_match += (la - mm);
            n_sub += mm;
            return true;
        }
    }
    const int limit = std::max(extra_band, std::abs(la - lb) + ((std::max(la, lb) <= 24) ? 4 : 16));
    if (la > 3500 || lb > 3500 || limit > 240) return false;

    // Subtract the score from two points per consumed letter. Every
    // aligned pair now has nonnegative cost, and a run of t gaps costs
    // (2-GE)*t + (GE-GO). Slide the single gap of length |la-lb|
    // through all positions to get the cost of a feasible alignment.
    constexpr int step = 2 - PolGotohScratch::GE;
    constexpr int open = PolGotohScratch::GE - PolGotohScratch::GO;
    const int da = std::max(0, la - lb), db = std::max(0, lb - la);
    const int gap = da + db, pairs = std::min(la, lb);
    auto loss = [&](int i, int j) {
        return Ab[i] == Bb[j] ? std::min(2, std::abs(int(Ar[i]) - int(Br[j])))
                              : 4 - PolGotohScratch::MIS;
    };
    int tail = 0;
    for (int i = 0; i < pairs; ++i) tail += loss(da + i, db + i);
    int best_loss = tail, split = 0;
    if (gap) {
        for (int i = 0; i < pairs; ++i) {
            tail += loss(i, i) - loss(da + i, db + i);
            if (tail < best_loss) { best_loss = tail; split = i + 1; }
        }
    }
    // Here every optimum has at most one gap. Earliest tied split is
    // selected: tracing from the end, M precedes either gap state.
    if (best_loss < (gap ? open : 2 * (open + step))) {
        if (split) ext_append_cigar(cigar, 0, (uint32_t)split);
        if (gap) ext_append_cigar(cigar, da ? 2 : 1, (uint32_t)gap);
        if (pairs > split) ext_append_cigar(cigar, 0, (uint32_t)(pairs - split));
        int mm = 0;
        for (int i = 0; i < split; ++i) mm += Ab[i] != Bb[i];
        for (int i = split; i < pairs; ++i) mm += Ab[da + i] != Bb[db + i];
        n_indel += gap; n_sub += mm; n_match += pairs - mm;
        return true;
    }
    // A detour p diagonals beyond the endpoints needs at least
    // gap + 2*p gap letters in at least two runs. Include equality.
    const int spare = best_loss - (gap ? open : 2 * open);
    const int bw = std::min(limit, gap + spare / (2 * step));

    const int W = 2 * bw + 1;
    constexpr int32_t NEG = -100000000;
    const size_t sz = (size_t)(la + 1) * (size_t)W;
    if (gs.bt.size() < sz) gs.bt.resize(sz);
    gs.rows.assign((size_t)(W + 2) * 6, NEG); // a sentinel before and behind each row
    gs.base.resize((size_t)lb);
    gs.run.resize((size_t)lb);
    for (int j = 0; j < lb; ++j) { gs.base[(size_t)j] = Bb[j]; gs.run[(size_t)j] = Br[j]; }

    // Cell (i, j) lies at d = j - i + bw. A row depends on the one before and on itself only, so two are kept.
    int32_t *m0 = gs.rows.data() + 1, *d0 = m0 + (W + 2), *i0 = d0 + (W + 2), *m1 = i0 + (W + 2), *d1 = m1 + (W + 2), *i1 = d1 + (W + 2);
    m0[bw] = 0;
    gs.bt[(size_t)bw] = 0;
    for (int j = 1; j <= std::min(lb, bw); ++j) {
        i0[j + bw] = PolGotohScratch::GO + PolGotohScratch::GE * (j - 1);
        gs.bt[(size_t)(j + bw)] = (uint8_t)(((j == 1) ? 0u : 2u) << 4);
    }
    for (int i = 1; i <= la; ++i) {
        uint8_t* const bt = gs.bt.data() + (size_t)i * (size_t)W;
        const int beg = std::max(1, i - bw) - i + bw, end = std::min(lb, i + bw) - i + bw + 1;
        const int32_t* const bb = gs.base.data() + (i - bw - 1 + beg);
        const int32_t* const br = gs.run.data() + (i - bw - 1 + beg);
        const int32_t ca = Ab[i - 1], ra = Ar[i - 1];
        if (i <= bw) { // column 0
            m1[bw - i] = NEG;
            d1[bw - i] = PolGotohScratch::GO + PolGotohScratch::GE * (i - 1);
            i1[bw - i] = NEG;
            bt[bw - i] = (uint8_t)(((i == 1) ? 0u : 1u) << 2);
        }
        pol_gotoh_row(m0 + beg, d0 + beg, i0 + beg, bb, br, ca, ra, end - beg, m1 + beg, d1 + beg, bt + beg);
        // Insertions run along the row. Of equal predecessors the order is M, I, D. No branches: they would be random.
        int32_t ins = i1[beg - 1];
        for (int d = beg; d < end; ++d) {
            const int32_t vm = m1[d - 1], vd = d1[d - 1], opened = std::max(vm, vd) + PolGotohScratch::GO;
            const uint32_t del = vd > vm;
            ins += PolGotohScratch::GE;
            const uint32_t more = ins + (int32_t)del > opened;
            ins = std::max(ins, opened);
            i1[d] = ins;
            bt[d] = (uint8_t)(bt[d] | (more << 5) | ((del & ~more) << 4));
        }
        std::swap(m0, m1);
        std::swap(d0, d1);
        std::swap(i0, i1);
    }

    const int fin = lb - la + bw;
    if (fin < 0 || fin >= W) return false;
    int32_t best = m0[fin];
    uint8_t st = 0;
    if (d0[fin] > best) { best = d0[fin]; st = 1; }
    if (i0[fin] > best) { best = i0[fin]; st = 2; }
    if (best < NEG / 2) return false;

    gs.rev_ops.clear();
    int i = la, j = lb;
    while (i > 0 || j > 0) {
        const uint8_t b = gs.bt[(size_t)i * (size_t)W + (size_t)(j - i + bw)];
        if (st == 0) {
            if (Ab[i - 1] == Bb[j - 1]) ++n_match; else ++n_sub;
            gs.rev_ops.push_back(0);
            st = b & 3u;
            --i; --j;
        } else if (st == 1) {
            ++n_indel;
            gs.rev_ops.push_back(2);
            st = (b >> 2) & 3u;
            --i;
        } else {
            ++n_indel;
            gs.rev_ops.push_back(1);
            st = (b >> 4) & 3u;
            --j;
        }
    }
    for (int k = (int)gs.rev_ops.size() - 1; k >= 0; --k) ext_append_cigar(cigar, gs.rev_ops[k], 1);
    return true;
}

static inline bool pol_align_rle_pair(
    const carina::RLESeq& RU,
    const carina::RLESeq& RV,
    std::vector<std::pair<int32_t, int32_t>>& raw_anc,
    int K_seed,
    int min_ovl_rle,
    double max_err_tol,
    FastAln& out,
    AlnScratch& sc,
    PolGotohScratch& gs
) {
    if (raw_anc.size() < 2) return false;
    if (!std::is_sorted(raw_anc.begin(), raw_anc.end())) std::sort(raw_anc.begin(), raw_anc.end());
    raw_anc.erase(std::unique(raw_anc.begin(), raw_anc.end()), raw_anc.end());
    const int m = (int)raw_anc.size();
    if (m < 2) return false;

    // Exact zero-gap modal-diagonal fast path: even when tandem repeats generate off-diagonal seed pairs,
    // if the modal diagonal d0 has 100% RLE base identity across the entire overlap with run-length loss < 2*(open+step),
    // the zero-gap diagonal is provably the global Gotoh optimum!
    {
        const int Lu0 = (int)RU.bases.size(), Lv0 = (int)RV.bases.size();
        int32_t d0 = raw_anc[0].first - raw_anc[0].second;
        int32_t d0_u_min = raw_anc[0].first, d0_u_max = raw_anc[0].first;
        bool same_d = true;
        for (int i = 1; i < m; ++i) {
            if (raw_anc[i].first - raw_anc[i].second != d0) { same_d = false; break; }
            d0_u_max = raw_anc[i].first;
        }
        if (!same_d) {
            auto& diag_s = sc.nw_dp;
            diag_s.resize((size_t)m);
            for (int i = 0; i < m; ++i) diag_s[(size_t)i] = raw_anc[(size_t)i].first - raw_anc[(size_t)i].second;
            std::sort(diag_s.begin(), diag_s.end());
            int best_cnt = 0;
            for (int i = 0; i < m; ) {
                int j = i + 1;
                while (j < m && diag_s[(size_t)j] == diag_s[(size_t)i]) ++j;
                if (j - i > best_cnt) { best_cnt = j - i; d0 = diag_s[(size_t)i]; }
                i = j;
            }
            d0_u_min = INT32_MAX; d0_u_max = INT32_MIN;
            for (int i = 0; i < m; ++i) {
                if (raw_anc[(size_t)i].first - raw_anc[(size_t)i].second == d0) {
                    d0_u_min = std::min(d0_u_min, raw_anc[(size_t)i].first);
                    d0_u_max = std::max(d0_u_max, raw_anc[(size_t)i].first);
                }
            }
        }
        if (d0_u_min <= d0_u_max) {
            const int u0 = std::max(0, (int)d0), v0 = u0 - (int)d0;
            const int ovl = std::min(Lu0 - u0, Lv0 - v0);
            if (ovl >= min_ovl_rle && (d0_u_max - d0_u_min + K_seed) >= min_ovl_rle / 2 &&
                std::memcmp(RU.bases.data() + u0, RV.bases.data() + v0, (size_t)ovl) == 0) {
                constexpr int kTwoGapThresh = 2 * ((PolGotohScratch::GE - PolGotohScratch::GO) + (2 - PolGotohScratch::GE));
                int rloss = 0;
                const uint16_t* const ur = RU.runs.data() + u0;
                const uint16_t* const vr = RV.runs.data() + v0;
                for (int k = 0; k < ovl && rloss < kTwoGapThresh; ++k) {
                    const int d = std::abs((int)ur[k] - (int)vr[k]);
                    rloss += (d < 2) ? d : 2;
                }
                if (rloss < kTwoGapThresh) {
                    out.u_len = Lu0; out.v_len = Lv0;
                    out.u_beg = u0; out.v_beg = v0;
                    out.u_end = u0 + ovl; out.v_end = v0 + ovl;
                    out.cigar.assign(1u, ((uint32_t)ovl << 2) | 0u);
                    out.n_match = ovl; out.n_sub = 0; out.n_indel = 0;
                    out.ident = 1.0;
                    return true;
                }
            }
        }
    }

    sc.dp.assign((size_t)m, K_seed);
    sc.prev.assign((size_t)m, -1);
    auto& prefix = sc.nw_dp;
    prefix.resize((size_t)m);
    int best_i = 0;
    for (int i = 0; i < m; ++i) {
        const int ui = raw_anc[i].first, vi = raw_anc[i].second;
        const int cap = std::max(0, i - 256);
        int distinct_u = 0, prev_u = ui;
        for (int j = i - 1; j >= cap; --j) {
            if (raw_anc[j].first != prev_u) {
                if (++distinct_u > 32) break;
                prev_u = raw_anc[j].first;
            }
            // A predecessor can add at most one seed. Ties keep the
            // more recent anchor, so no earlier index can improve this.
            if (sc.dp[i] - std::max(1, K_seed) >= prefix[j]) break;
            const int du = ui - raw_anc[j].first;
            const int dv = vi - raw_anc[j].second;
            if (du <= 0 || dv <= 0 || du > 3500 || dv > 3500) continue;
            const int dd = std::abs(du - dv);
            if (dd > std::max(32, (int)(0.16 * std::max(du, dv)) + 16)) continue;
            constexpr int kMatchSc = 4;
            constexpr int kGapOpen = PolGotohScratch::GE - PolGotohScratch::GO;
            constexpr int kGapStep = -PolGotohScratch::GE;
            const int gap_pen = (dd == 0) ? 0 : (kGapOpen + kGapStep * dd + kMatchSc - 1) / kMatchSc;
            const int cand = sc.dp[j] + std::min({K_seed, du, dv}) - gap_pen;
            if (cand > sc.dp[i]) { sc.dp[i] = cand; sc.prev[i] = j; }
        }
        if (sc.dp[i] > sc.dp[best_i]) best_i = i;
        prefix[i] = sc.dp[best_i];
    }

    sc.chain.clear();
    for (int cur = best_i; cur >= 0; cur = sc.prev[cur]) sc.chain.push_back(raw_anc[cur]);
    std::reverse(sc.chain.begin(), sc.chain.end());
    if (sc.chain.size() < 2) return false;

    // Exact non-monotone diagonal zig-zag unpinning: if a local interior subpath chain[a..b] steps strictly off
    // the [da, db] chord (sum |dd_t| > |d_b - d_a|, e.g. off-diagonal tandem-repeat seeds) within pol_banded_gotoh_rl's
    // exact window, unpinning the interior anchors guarantees Gotoh score >= the pinned zig-zag!
    // Only where a seed of the one has several places on the other between a and b: elsewhere these anchors are what any good alignment has.
    auto& twice = sc.nw_dp;
    twice.clear();
    for (int i = 1; i < m; ++i) if (raw_anc[(size_t)i].first == raw_anc[(size_t)i - 1].first && (twice.empty() || twice.back() != raw_anc[(size_t)i].first)) twice.push_back(raw_anc[(size_t)i].first);
    if (sc.chain.size() >= 3u && !twice.empty()) {
        size_t w = 0, next = 0;
        for (size_t a = 0; a < sc.chain.size(); ) {
            sc.chain[w++] = sc.chain[a];
            const int32_t ua = sc.chain[a].first, va = sc.chain[a].second, da = ua - va;
            size_t jump_b = a + 1u;
            while (next < twice.size() && twice[next] <= ua) ++next;
            if (next == twice.size() || twice[next] - ua > 640) { a = jump_b; continue; }
            int64_t path_tv = 0;
            int32_t prev_d = da;
            for (size_t b = a + 1u; b < sc.chain.size(); ++b) {
                const int32_t ub = sc.chain[b].first, vb = sc.chain[b].second, db = ub - vb;
                if (ub - ua > 640 || vb - va > 640) break;
                path_tv += std::abs((int64_t)db - (int64_t)prev_d);
                prev_d = db;
                if (b >= a + 2u && twice[next] < ub && std::abs(db - da) <= 180 && path_tv > std::abs((int64_t)db - (int64_t)da)) {
                    bool all_off_chord = true;
                    const int32_t d_lo = std::min(da, db), d_hi = std::max(da, db);
                    for (size_t c = a + 1u; c < b; ++c) {
                        const int32_t dc = sc.chain[c].first - sc.chain[c].second;
                        if (dc >= d_lo && dc <= d_hi) { all_off_chord = false; break; }
                    }
                    if (all_off_chord) jump_b = b;
                }
            }
            a = jump_b;
        }
        sc.chain.resize(w);
    }
    if (sc.chain.size() < 2) return false;

    const int Lu = (int)RU.bases.size(), Lv = (int)RV.bases.size();
    const int span_u = sc.chain.back().first - sc.chain.front().first + K_seed;
    const int span_v = sc.chain.back().second - sc.chain.front().second + K_seed;
    if (std::min(span_u, span_v) < min_ovl_rle / 2) return false;

    out.u_len = Lu;
    out.v_len = Lv;
    out.cigar.clear();
    int n_match = 0, n_sub = 0, n_indel = 0;

    int le_u = 0, le_v = 0;
    ext_xdrop_end(RU.bases.data(), sc.chain.front().first,
                  RV.bases.data(), sc.chain.front().second,
                  true, le_u, le_v, sc.lcig, n_match, n_sub, n_indel, sc.extension);
    out.u_beg = sc.chain.front().first - le_u;
    out.v_beg = sc.chain.front().second - le_v;
    for (uint32_t cop : sc.lcig) ext_append_cigar(out.cigar, cop & 3u, cop >> 2);

    int cur_u = sc.chain.front().first, cur_v = sc.chain.front().second;
    for (size_t ai = 0; ai < sc.chain.size(); ++ai) {
        const int au = sc.chain[ai].first, av = sc.chain[ai].second;
        if (au < cur_u || av < cur_v) {
            if (cur_u - au == cur_v - av) {
                const int adv = K_seed - (cur_u - au);
                if (adv > 0 && cur_u + adv <= Lu && cur_v + adv <= Lv) {
                    if (std::memcmp(RU.bases.data() + cur_u, RV.bases.data() + cur_v, (size_t)adv) == 0) {
                        n_match += adv;
                    } else {
                        for (int k = 0; k < adv; ++k)
                            if (RU.bases[cur_u + k] == RV.bases[cur_v + k]) ++n_match; else ++n_sub;
                    }
                    ext_append_cigar(out.cigar, 0, (uint32_t)adv);
                    cur_u += adv; cur_v += adv;
                }
            }
            continue;
        }
        const int du = au - cur_u, dv = av - cur_v;
        if (du > 0 || dv > 0) {
            const int gmax = std::max(du, dv);
            const int base_pad = (gmax <= 24) ? 4 : 16;
            const int eb = std::clamp(std::abs(du - dv) + base_pad + (int)(2.5 * max_err_tol * gmax), base_pad, 200);
            if (!pol_banded_gotoh_rl(RU.bases.data() + cur_u, RU.runs.data() + cur_u, du,
                                     RV.bases.data() + cur_v, RV.runs.data() + cur_v, dv,
                                     eb, out.cigar, n_match, n_sub, n_indel, gs)) {
                return false;
            }
            cur_u = au; cur_v = av;
        }
        const int adv = std::min({K_seed, Lu - cur_u, Lv - cur_v});
        if (adv > 0) {
            if (std::memcmp(RU.bases.data() + cur_u, RV.bases.data() + cur_v, (size_t)adv) == 0) {
                n_match += adv;
            } else {
                for (int k = 0; k < adv; ++k)
                    if (RU.bases[cur_u + k] == RV.bases[cur_v + k]) ++n_match; else ++n_sub;
            }
            ext_append_cigar(out.cigar, 0, (uint32_t)adv);
            cur_u += adv; cur_v += adv;
        }
    }

    int re_u = 0, re_v = 0;
    ext_xdrop_end(RU.bases.data() + cur_u, Lu - cur_u,
                  RV.bases.data() + cur_v, Lv - cur_v,
                  false, re_u, re_v, sc.rcig, n_match, n_sub, n_indel, sc.extension);
    for (uint32_t cop : sc.rcig) ext_append_cigar(out.cigar, cop & 3u, cop >> 2);
    out.u_end = cur_u + re_u;
    out.v_end = cur_v + re_v;

    const int aln_len = n_match + n_sub + n_indel;
    if (aln_len < min_ovl_rle) return false;
    const double ident = (double)n_match / (double)aln_len;
    if (ident < std::max(0.78, 1.0 - 4.0 * max_err_tol - 0.04)) return false;

    out.n_match = n_match;
    out.n_sub = n_sub;
    out.n_indel = n_indel;
    out.ident = ident;
    return true;
}

} // namespace carina_ext
