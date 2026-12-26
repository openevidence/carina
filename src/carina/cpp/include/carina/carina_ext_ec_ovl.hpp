#pragma once

#include "carina/common.hpp"
#include "carina/v10/edit_band.hpp"
#include "carina/bethe_potts_phase.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/carina_ext_index.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#else
#ifndef CARINA_OMP_STUBS_DEFINED
#define CARINA_OMP_STUBS_DEFINED
static inline int omp_get_thread_num() { return 0; }
static inline int omp_get_max_threads() { return 1; }
static inline void omp_set_num_threads(int) {}
#endif
#endif

namespace carina_ext {

// =============================================================================
// 1. Ultra-Fast Exact-Match-First Anchor-Guided RLE Aligner
//    - O(1) memcmp fast-path on identical inter-anchor intervals (>95% of HiFi!)
//    - Zero-DP path on pure-SNP intervals (du == dv, <= 4 mismatches)
//    - Banded NW only on genuine indel gaps; generous exact+X-drop end extension
// =============================================================================

struct FastAln {
    uint32_t v = 0;
    uint8_t rc = 0;
    uint8_t type = 0; // 0=none, 1=CONTAINMENT, 2=DOVETAIL, 3=INTERNAL_BREAK
    uint8_t u_suffix = 0; // for DOVETAIL: 1 if u suffix overlaps v prefix
    uint8_t v_phys_neg = 0;
    int32_t u_beg = 0, u_end = 0; // RLE coords on u
    int32_t v_beg = 0, v_end = 0; // RLE coords on v (oriented if rc)
    int32_t u_len = 0, v_len = 0; // RLE lengths
    int32_t n_match = 0, n_sub = 0, n_indel = 0;
    int32_t int_sub = 0;          // interior non-HP RLE substitutions (away from 40-RLE ends)
    int32_t int_indel = 0;        // interior non-HP RLE indels
    int32_t int_hp2 = 0;          // interior >=2bp homopolymer diffs
    int32_t int_len = 0;
    double ident = 0.0;
    std::vector<uint32_t> cigar;  // (len << 2) | op (0=M/X, 1=I in v, 2=D in v)
};

static inline void ext_append_cigar(std::vector<uint32_t>& cigar, uint32_t op, uint32_t len) {
    if (len == 0) return;
    if (!cigar.empty() && (cigar.back() & 3u) == op) cigar.back() += (len << 2);
    else cigar.push_back((len << 2) | op);
}

static inline bool ext_banded_nw(
    const char* A, int la,
    const char* B, int lb,
    int extra_band,
    std::vector<uint32_t>& cigar,
    int& n_match, int& n_sub, int& n_indel,
    std::vector<int>& dp_buf,
    std::vector<uint8_t>& bt_buf
) {
    if (la == 0 && lb == 0) return true;
    if (la == 0) { ext_append_cigar(cigar, 1, (uint32_t)lb); n_indel += lb; return true; }
    if (lb == 0) { ext_append_cigar(cigar, 2, (uint32_t)la); n_indel += la; return true; }
    if (la == lb && std::memcmp(A, B, (size_t)la) == 0) {
        ext_append_cigar(cigar, 0, (uint32_t)la);
        n_match += la;
        return true;
    }
    if (la == lb) {
        int mm = 0;
        for (int k = 0; k < la; ++k) {
            if (A[k] != B[k] && ++mm > 4) break;
        }
        if (mm <= 4) {
            ext_append_cigar(cigar, 0, (uint32_t)la);
            n_match += (la - mm);
            n_sub += mm;
            return true;
        }
    }
    int bw = std::max(extra_band, std::abs(la - lb) + 12);
    if (la > 3500 || lb > 3500 || bw > 220) return false;

    const int W = 2 * bw + 1;
    const int NEG = -100000000;
    const size_t sz = (size_t)(la + 1) * (size_t)W;
    dp_buf.assign(sz, NEG);
    bt_buf.assign(sz, 0);

    auto idx = [&](int i, int j) -> int {
        int d = j - i + bw;
        if (d < 0 || d >= W) return -1;
        return i * W + d;
    };

    dp_buf[bw] = 0;
    for (int j = 1; j <= std::min(lb, bw); ++j) {
        int id = j + bw; dp_buf[id] = -5 * j; bt_buf[id] = 2;
    }
    for (int i = 1; i <= std::min(la, bw); ++i) {
        int id = i * W + (bw - i); dp_buf[id] = -5 * i; bt_buf[id] = 1;
    }
    for (int i = 1; i <= la; ++i) {
        int jlo = std::max(1, i - bw);
        int jhi = std::min(lb, i + bw);
        char ca = A[i - 1];
        for (int j = jlo; j <= jhi; ++j) {
            int id = idx(i, j);
            int sub = (ca == B[j - 1]) ? 2 : -4;
            int best = NEG;
            uint8_t d = 0;
            int idm = idx(i - 1, j - 1);
            if (idm >= 0 && dp_buf[idm] > NEG / 2) { best = dp_buf[idm] + sub; d = 0; }
            int idd = idx(i - 1, j);
            if (idd >= 0 && dp_buf[idd] > NEG / 2) {
                int v = dp_buf[idd] - 5;
                if (v > best) { best = v; d = 1; }
            }
            int idi = idx(i, j - 1);
            if (idi >= 0 && dp_buf[idi] > NEG / 2) {
                int v = dp_buf[idi] - 5;
                if (v > best) { best = v; d = 2; }
            }
            dp_buf[id] = best;
            bt_buf[id] = d;
        }
    }
    int fin = idx(la, lb);
    if (fin < 0 || dp_buf[fin] < NEG / 2) return false;

    std::vector<uint32_t> rev_ops;
    rev_ops.reserve((size_t)(la + lb));
    int i = la, j = lb;
    while (i > 0 || j > 0) {
        uint8_t d = bt_buf[idx(i, j)];
        if (d == 0) {
            if (A[i - 1] == B[j - 1]) ++n_match; else ++n_sub;
            rev_ops.push_back(0);
            --i; --j;
        } else if (d == 1) {
            ++n_indel;
            rev_ops.push_back(2); // deletion in B (consumes A)
            --i;
        } else {
            ++n_indel;
            rev_ops.push_back(1); // insertion in B (consumes B)
            --j;
        }
    }
    for (int k = (int)rev_ops.size() - 1; k >= 0; --k) ext_append_cigar(cigar, rev_ops[k], 1);
    return true;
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

    // 1. Fast exact-match walk first (handles 95% of HiFi read tips in O(tip) with 0 DP!)
    int eq = 0;
    if (!reverse_dir) {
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
    std::vector<std::pair<int32_t, int32_t>> anc, chain;
    std::vector<int> dp, prev, nw_dp;
    std::vector<uint8_t> nw_bt;
    std::vector<uint32_t> lcig, rcig;
};

static inline bool fast_align_rle_pair(
    const carina::RLESeq& RU,
    const carina::RLESeq& RV,
    std::vector<std::pair<int32_t, int32_t>>& raw_anc,
    int K_seed,
    int min_ovl_rle,
    double max_err_tol,
    FastAln& out,
    AlnScratch& sc
) {
    if (raw_anc.size() < 2) return false;
    std::sort(raw_anc.begin(), raw_anc.end());
    raw_anc.erase(std::unique(raw_anc.begin(), raw_anc.end()), raw_anc.end());
    const int m = (int)raw_anc.size();
    if (m < 2) return false;

    // Sparse O(m) collinear anchor chaining
    sc.dp.assign((size_t)m, K_seed);
    sc.prev.assign((size_t)m, -1);
    int best_i = 0;
    for (int i = 0; i < m; ++i) {
        int ui = raw_anc[i].first, vi = raw_anc[i].second;
        int look = std::max(0, i - 32);
        for (int j = i - 1; j >= look; --j) {
            int du = ui - raw_anc[j].first;
            int dv = vi - raw_anc[j].second;
            if (du <= 0 || dv <= 0) continue;
            if (du > 3500 || dv > 3500) continue;
            int dd = std::abs(du - dv);
            if (dd > std::max(32, (int)(0.16 * std::max(du, dv)) + 16)) continue;
            int gain = std::min({K_seed, du, dv}) - dd / 4;
            int cand = sc.dp[j] + std::max(1, gain);
            if (cand > sc.dp[i]) { sc.dp[i] = cand; sc.prev[i] = j; }
        }
        if (sc.dp[i] > sc.dp[best_i]) best_i = i;
    }

    sc.chain.clear();
    for (int cur = best_i; cur >= 0; cur = sc.prev[cur]) sc.chain.push_back(raw_anc[cur]);
    std::reverse(sc.chain.begin(), sc.chain.end());
    if (sc.chain.size() < 2) return false;

    const int Lu = (int)RU.bases.size();
    const int Lv = (int)RV.bases.size();
    int span_u = sc.chain.back().first - sc.chain.front().first + K_seed;
    int span_v = sc.chain.back().second - sc.chain.front().second + K_seed;
    if (std::min(span_u, span_v) < min_ovl_rle / 2) return false;

    out.u_len = Lu;
    out.v_len = Lv;
    out.cigar.clear();
    int n_match = 0, n_sub = 0, n_indel = 0;

    // Left end extension
    int le_u = 0, le_v = 0;
    ext_xdrop_end(RU.bases.data(), sc.chain.front().first,
                  RV.bases.data(), sc.chain.front().second,
                  true, le_u, le_v, sc.lcig, n_match, n_sub, n_indel, sc.extension);
    out.u_beg = sc.chain.front().first - le_u;
    out.v_beg = sc.chain.front().second - le_v;
    for (uint32_t cop : sc.lcig) ext_append_cigar(out.cigar, cop & 3u, cop >> 2);

    // Chain interior
    int cur_u = sc.chain.front().first;
    int cur_v = sc.chain.front().second;
    for (size_t ai = 0; ai < sc.chain.size(); ++ai) {
        int au = sc.chain[ai].first;
        int av = sc.chain[ai].second;
        if (au < cur_u || av < cur_v) {
            if (cur_u - au == cur_v - av) {
                int adv = K_seed - (cur_u - au);
                if (adv > 0 && cur_u + adv <= Lu && cur_v + adv <= Lv) {
                    if (std::memcmp(RU.bases.data() + cur_u, RV.bases.data() + cur_v, (size_t)adv) == 0) {
                        n_match += adv;
                    } else {
                        for (int k = 0; k < adv; ++k) {
                            if (RU.bases[cur_u + k] == RV.bases[cur_v + k]) ++n_match; else ++n_sub;
                        }
                    }
                    ext_append_cigar(out.cigar, 0, (uint32_t)adv);
                    cur_u += adv; cur_v += adv;
                }
            }
            continue;
        }
        int du = au - cur_u, dv = av - cur_v;
        if (du > 0 || dv > 0) {
            int eb = std::clamp(std::abs(du - dv) + 16 + (int)(2.5 * max_err_tol * std::max(du, dv)), 16, 180);
            if (!ext_banded_nw(RU.bases.data() + cur_u, du, RV.bases.data() + cur_v, dv,
                               eb, out.cigar, n_match, n_sub, n_indel, sc.nw_dp, sc.nw_bt)) {
                return false;
            }
            cur_u = au; cur_v = av;
        }
        int adv = std::min({K_seed, Lu - cur_u, Lv - cur_v});
        if (adv > 0) {
            if (std::memcmp(RU.bases.data() + cur_u, RV.bases.data() + cur_v, (size_t)adv) == 0) {
                n_match += adv;
            } else {
                for (int k = 0; k < adv; ++k) {
                    if (RU.bases[cur_u + k] == RV.bases[cur_v + k]) ++n_match; else ++n_sub;
                }
            }
            ext_append_cigar(out.cigar, 0, (uint32_t)adv);
            cur_u += adv; cur_v += adv;
        }
    }

    // Right end extension
    int re_u = 0, re_v = 0;
    ext_xdrop_end(RU.bases.data() + cur_u, Lu - cur_u,
                  RV.bases.data() + cur_v, Lv - cur_v,
                  false, re_u, re_v, sc.rcig, n_match, n_sub, n_indel, sc.extension);
    for (uint32_t cop : sc.rcig) ext_append_cigar(out.cigar, cop & 3u, cop >> 2);
    out.u_end = cur_u + re_u;
    out.v_end = cur_v + re_v;

    int aln_len = n_match + n_sub + n_indel;
    if (aln_len < min_ovl_rle) return false;
    double ident = (double)n_match / (double)aln_len;
    if (ident < std::max(0.78, 1.0 - 4.0 * max_err_tol - 0.04)) return false;

    // Measure interior exact diffs (ignoring 40-RLE terminal tips)
    int isub = 0, iind = 0, ihp2 = 0, ilen = 0;
    int margin = 40;
    int cu = out.u_beg, cv = out.v_beg;
    int ib_u = out.u_beg + margin, ie_u = out.u_end - margin;
    for (uint32_t cop : out.cigar) {
        uint32_t op = cop & 3u, len = cop >> 2;
        if (op == 0) {
            for (uint32_t k = 0; k < len; ++k) {
                if (cu >= ib_u && cu < ie_u) {
                    ++ilen;
                    if (RU.bases[cu] != RV.bases[cv]) ++isub;
                    else {
                        int dhp = std::abs((int)RU.runs[cu] - (int)RV.runs[cv]);
                        if (dhp >= 2) ++ihp2;
                    }
                }
                ++cu; ++cv;
            }
        } else if (op == 1) {
            if (cu >= ib_u && cu < ie_u) iind += (int)len;
            cv += (int)len;
        } else {
            if (cu >= ib_u && cu < ie_u) iind += (int)len;
            cu += (int)len;
        }
    }

    out.n_match = n_match;
    out.n_sub = n_sub;
    out.n_indel = n_indel;
    out.int_sub = isub;
    out.int_indel = iind;
    out.int_hp2 = ihp2;
    out.int_len = ilen;
    out.ident = ident;
    return true;
}

// Shared LCHIL variant-screening scratch & scorer (zero per-read heap churn)
struct LchilScratch {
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
    std::vector<int32_t> int_lchil_cnt;
    struct Poly {
        int32_t raw_pos;
        int32_t u_tok;
        uint8_t ref_b, a1, a2;
        uint8_t strong;
        double llr;
        size_t g_beg, g_end;
    };
    std::vector<Poly> polys;
};

static inline int screen_lchil_and_score(
    const carina::RLESeq& RU,
    bool u_pneg,
    const std::vector<FastAln>& alns,
    const std::vector<carina::RLESeq>& nb_rles,
    bool only_dov_cont,
    double eps_screen,
    double phi_bb,
    double tau_offset,
    int min_cov,
    LchilScratch& sc
) {
    const int Lu = (int)RU.bases.size();
    const int Nnb = (int)alns.size();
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
    sc.int_lchil_cnt.assign((size_t)Nnb, 0);
    sc.polys.clear();

    for (int ni = 0; ni < Nnb; ++ni) {
        const auto& a = alns[ni];
        if (only_dov_cont && a.type != 1 && a.type != 2) continue;
        int ub = std::clamp(a.u_beg, 0, Lu);
        int ue = std::clamp(a.u_end, ub, Lu);
        if (ue <= ub) continue;
        if (a.v_phys_neg) { sc.cov_dn[ub]++; sc.cov_dn[ue]--; }
        else              { sc.cov_dp[ub]++; sc.cov_dp[ue]--; }
        int ib_u = a.u_beg + 40, ie_u = a.u_end - 40;
        sc.int_lchil_cnt[ni] = carina::extract_lchil_from_cigar(
            RU, sc.raw_off_u, nb_rles[ni], a.u_beg, a.v_beg, a.cigar,
            ni, a.v_phys_neg, ib_u, ie_u, &sc.diffs, &sc.ncs);
    }
    if (sc.diffs.empty()) return 0;

    sc.cov_p.resize((size_t)Lu);
    sc.cov_n.resize((size_t)Lu);
    int32_t ap = 0, an = 0;
    for (int t = 0; t < Lu; ++t) {
        ap += sc.cov_dp[t];
        an += sc.cov_dn[t];
        sc.cov_p[t] = (uint16_t)std::clamp<int32_t>(ap, 0, 65000);
        sc.cov_n[t] = (uint16_t)std::clamp<int32_t>(an, 0, 65000);
    }

    sc.nc_nb_keys.clear();
    sc.nc_nb_keys.reserve(sc.ncs.size());
    for (const auto& nc : sc.ncs) {
        if (nc.u_tok < 0 || nc.u_tok >= Lu) continue;
        if (nc.is_del) {
            if (nc.is_neg) { if (sc.nc_del_n[nc.u_tok] < 65000) sc.nc_del_n[nc.u_tok]++; }
            else           { if (sc.nc_del_p[nc.u_tok] < 65000) sc.nc_del_p[nc.u_tok]++; }
        } else {
            if (sc.nc_ins[nc.u_tok] < 65000) sc.nc_ins[nc.u_tok]++;
        }
        sc.nc_nb_keys.push_back(((uint64_t)(uint32_t)nc.u_tok << 32) | (uint32_t)nc.nb_id);
    }
    std::sort(sc.nc_nb_keys.begin(), sc.nc_nb_keys.end());
    sc.nc_nb_keys.erase(std::unique(sc.nc_nb_keys.begin(), sc.nc_nb_keys.end()), sc.nc_nb_keys.end());

    std::sort(sc.diffs.begin(), sc.diffs.end(), [](const carina::LchilDiff& a, const carina::LchilDiff& b) {
        if (a.raw_pos != b.raw_pos) return a.raw_pos < b.raw_pos;
        if (a.nb_id != b.nb_id) return a.nb_id < b.nb_id;
        return a.alt_b < b.alt_b;
    });

    const size_t Nd = sc.diffs.size();
    for (size_t i = 0; i < Nd; ) {
        size_t j = i + 1;
        int32_t rp = sc.diffs[i].raw_pos;
        while (j < Nd && sc.diffs[j].raw_pos == rp) ++j;
        int32_t ut = sc.diffs[i].u_tok;
        uint8_t ref_b = sc.diffs[i].ref_b;
        if (ut < 0 || ut >= Lu || ref_b >= 4) { i = j; continue; }

        int alt_p[4] = {0, 0, 0, 0};
        int alt_n[4] = {0, 0, 0, 0};
        int tot_ap = 0, tot_an = 0;
        for (size_t k = i; k < j; ++k) {
            if (k > i && sc.diffs[k].nb_id == sc.diffs[k - 1].nb_id) continue;
            uint8_t ab = sc.diffs[k].alt_b;
            if (ab >= 4) continue;
            if (sc.diffs[k].is_neg) { alt_n[ab]++; tot_an++; }
            else                    { alt_p[ab]++; tot_ap++; }
        }
        int cp_tot = std::max(0, (int)sc.cov_p[ut] - (int)sc.nc_del_p[ut]);
        int cn_tot = std::max(0, (int)sc.cov_n[ut] - (int)sc.nc_del_n[ut]);
        int ref_p = std::max(0, cp_tot - tot_ap) + (u_pneg ? 0 : 1);
        int ref_n = std::max(0, cn_tot - tot_an) + (u_pneg ? 1 : 0);
        alt_p[ref_b] += ref_p;
        alt_n[ref_b] += ref_n;

        int ta[4], tot = 0;
        for (int a = 0; a < 4; ++a) { ta[a] = alt_p[a] + alt_n[a]; tot += ta[a]; }
        if (tot < min_cov) { i = j; continue; }

        // Mask +/-2 neighborhood ONLY for true non-length-conserving indels
        bool near_ind = false;
        for (int tw = std::max(0, ut - 2); tw <= std::min(Lu - 1, ut + 2); ++tw) {
            int tw_tot = (int)sc.cov_p[tw] + (int)sc.cov_n[tw] + 1;
            int tw_ind = (int)sc.nc_del_p[tw] + (int)sc.nc_del_n[tw] + (int)sc.nc_ins[tw];
            if (tw_tot >= min_cov && tw_ind * 20 >= tw_tot * 3) { near_ind = true; break; }
        }
        if (near_ind) { i = j; continue; }

        int b1 = 0, b2 = 1;
        if (ta[b2] > ta[b1]) std::swap(b1, b2);
        for (int a = 2; a < 4; ++a) {
            if (ta[a] > ta[b1]) { b2 = b1; b1 = a; }
            else if (ta[a] > ta[b2]) { b2 = a; }
        }
        int c1 = ta[b1], c2 = ta[b2];
        if (c2 < 3) { i = j; continue; }
        double maf = (double)c2 / (double)(c1 + c2);
        if (maf < 0.16) { i = j; continue; }
        int kp = alt_p[b2], np = alt_p[b1] + alt_p[b2];
        int kn = alt_n[b2], nn = alt_n[b1] + alt_n[b2];
        if (np >= 4 && nn >= 4 && (kp == 0 || kn == 0)) { i = j; continue; }

        auto [llr_h0, llr_sb] = carina::strand_stratified_bb_test(kp, np, kn, nn, eps_screen, phi_bb);
        double tau = 0.5 * std::log((double)(np + nn)) + tau_offset;
        if (llr_h0 > tau && llr_sb > 1.5) {
            uint8_t strong = (c2 >= 4 && (np < 3 || kp >= 1) && (nn < 3 || kn >= 1)) ? 1u : 0u;
            if (!sc.polys.empty() && rp - sc.polys.back().raw_pos <= 5) {
                if (llr_h0 > sc.polys.back().llr) {
                    sc.polys.back() = {rp, ut, ref_b, (uint8_t)b1, (uint8_t)b2, strong, llr_h0, i, j};
                }
            } else {
                sc.polys.push_back({rp, ut, ref_b, (uint8_t)b1, (uint8_t)b2, strong, llr_h0, i, j});
            }
        }
        i = j;
    }

    if (sc.polys.empty()) return 0;

    if ((int)sc.seen_gen.size() < Nnb) {
        sc.seen_gen.assign((size_t)Nnb, 0);
        sc.nb_alt.assign((size_t)Nnb, 0);
    }
    for (const auto& ps : sc.polys) {
        if (ps.ref_b != ps.a1 && ps.ref_b != ps.a2) continue;
        uint32_t gen = ++sc.cur_gen;
        if (gen == 0) {
            std::fill(sc.seen_gen.begin(), sc.seen_gen.end(), 0);
            gen = ++sc.cur_gen;
        }
        for (size_t k = ps.g_beg; k < ps.g_end; ++k) {
            if (k > ps.g_beg && sc.diffs[k].nb_id == sc.diffs[k - 1].nb_id) continue;
            int ni = sc.diffs[k].nb_id;
            sc.seen_gen[ni] = gen;
            sc.nb_alt[ni] = sc.diffs[k].alt_b;
        }
        const uint64_t tok_hi = (uint64_t)(uint32_t)ps.u_tok << 32;
        for (int ni = 0; ni < Nnb; ++ni) {
            const auto& a = alns[ni];
            if (only_dov_cont && a.type != 1 && a.type != 2) continue;
            if (ps.u_tok < a.u_beg || ps.u_tok >= a.u_end) continue;
            if (sc.seen_gen[ni] == gen) {
                uint8_t ab = sc.nb_alt[ni];
                if (ab == ps.a1 || ab == ps.a2) sc.nb_dis[ni]++;
            } else {
                if (!std::binary_search(sc.nc_nb_keys.begin(), sc.nc_nb_keys.end(), tok_hi | (uint32_t)ni)) {
                    sc.nb_agree[ni]++;
                }
            }
        }
    }
    return (int)sc.polys.size();
}

// =============================================================================
// 2. External-Memory Haplotype-Aware Read Error Correction
//    - ShardedRleIndex (base-3 K_RLE, 64-bit offsets)
//    - Strand-stratified Beta-Binomial heterozygous site screening
//    - Bayesian log-odds same-haplotype neighbor filtering
//    - Base, indel, and strand-balanced homopolymer run-length consensus
// =============================================================================
struct ExtEcStats {
    bool ok = true;
    int rounds_run = 0;
    uint64_t total_reads = 0;
    uint64_t bases_changed = 0;
    double emp_eps_rle = 0.002;
    double emp_phi_bb = 0.01;
    double wall_s = 0.0;
};

static inline ExtEcStats ext_haplotype_ec(
    PackedReadStore& store,
    carina::RegimeMixture& mix,
    const std::string& tmp_dir,
    int n_threads,
    int max_rounds = 2
) {
    ExtEcStats st;
    auto t0 = std::chrono::steady_clock::now();
    const uint32_t N = (uint32_t)store.size();
    st.total_reads = N;
    if (N < 4) return st;

    double cur_eps = 0.005;
    if (!mix.regimes.empty()) {
        double wsum = 0.0, esum = 0.0;
        for (const auto& rp : mix.regimes) {
            if (!rp.is_short && rp.count > 0) {
                esum += rp.eps_rle * (double)rp.count;
                wsum += (double)rp.count;
            }
        }
        if (wsum > 0.0) cur_eps = std::clamp(esum / wsum, 0.001, 0.08);
    }
    double cur_phi = std::clamp(0.004 + 0.4 * cur_eps, 0.004, 0.04);

    double prev_frac_chg = 1.0;
    for (int round = 0; round < max_rounds; ++round) {
        auto tr0 = std::chrono::steady_clock::now();
        RleSeedParams sp = calibrate_rle_seed(store.total_rle_bases, cur_eps);

        ShardedRleIndex idx;
        if (!idx.build_from_reads(store, sp.K, sp.W, tmp_dir + "/ec_idx_r" + std::to_string(round), n_threads)) {
            std::cerr << "[ERROR] Failed building EC ShardedRleIndex\n";
            st.ok = false;
            return st;
        }
        double t_idx = std::chrono::duration<double>(std::chrono::steady_clock::now() - tr0).count();
        std::cerr << "[CARINA-EXT-EC] Round " << (round + 1) << " index built in " << t_idx
                  << "s (K=" << sp.K << " W=" << sp.W << " med_occ=" << idx.med_occ
                  << " keys=" << idx.total_kept_keys << " post=" << idx.total_kept_postings << ")\n";

        // Calibrate empirical eps_rle from a deterministic uniform sample of reads
        {
            uint32_t step = std::max<uint32_t>(1, N / 256);
            std::vector<std::vector<double>> tl_errs(n_threads);
            #pragma omp parallel num_threads(n_threads)
            {
                int tid = omp_get_thread_num();
                carina::RLESeq RU, RV;
                std::vector<RleMin> mins;
                struct Hit { uint32_t v; uint8_t rc; int32_t diag; int32_t up; int32_t vp; };
                std::vector<Hit> hits;
                std::vector<std::pair<int32_t, int32_t>> anc;
                AlnScratch sc;
                FastAln aln;
                #pragma omp for schedule(dynamic, 4)
                for (uint32_t u = 0; u < N; u += step) {
                    if (store.meta[u].rle_len < 300) continue;
                    store.decode_rle(u, RU);
                    extract_rle_minimizers(RU.bases, sp.K, sp.W, mins);
                    hits.clear();
                    for (const auto& m : mins) {
                        const auto* ke = idx.find_span(m.key);
                        if (!ke) continue;
                        for (uint32_t j = 0; j < ke->len; ++j) {
                            uint64_t val = idx.postings[ke->beg + j];
                            uint32_t v = ShardedRleIndex::unpack_rid(val);
                            if (v == u) continue;
                            uint8_t vori = ShardedRleIndex::unpack_ori(val);
                            uint8_t rc = (m.ori != vori) ? 1u : 0u;
                            int32_t vp = (int32_t)ShardedRleIndex::unpack_pos(val);
                            if (rc) vp = (int32_t)store.meta[v].rle_len - vp - sp.K;
                            hits.push_back({v, rc, vp - (int32_t)m.pos, (int32_t)m.pos, vp});
                        }
                    }
                    std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
                        if (a.v != b.v) return a.v < b.v;
                        if (a.rc != b.rc) return a.rc < b.rc;
                        if (a.diag != b.diag) return a.diag < b.diag;
                        return a.up < b.up;
                    });
                    std::vector<double> u_errs;
                    int tried = 0;
                    for (size_t i = 0; i < hits.size() && tried < 24; ) {
                        size_t j = i + 1;
                        while (j < hits.size() && hits[j].v == hits[i].v && hits[j].rc == hits[i].rc &&
                               hits[j].diag - hits[j - 1].diag <= 1200) ++j;
                        if (j - i >= 4) {
                            ++tried;
                            anc.clear();
                            for (size_t k = i; k < j; ++k) anc.emplace_back(hits[k].up, hits[k].vp);
                            if (hits[i].rc) store.decode_rle_rc(hits[i].v, RV);
                            else store.decode_rle(hits[i].v, RV);
                            if (fast_align_rle_pair(RU, RV, anc, sp.K, 350, std::max(0.03, cur_eps * 2.0), aln, sc)) {
                                int tot = aln.n_match + aln.n_sub + aln.n_indel;
                                if (tot >= 400) u_errs.push_back(0.5 * (double)(aln.n_sub + aln.n_indel) / (double)tot);
                            }
                        }
                        i = j;
                    }
                    if (u_errs.size() >= 4) {
                        std::sort(u_errs.begin(), u_errs.end());
                        tl_errs[tid].push_back(u_errs[u_errs.size() / 4]);
                    }
                }
            }
            std::vector<double> all_e;
            for (int t = 0; t < n_threads; ++t) all_e.insert(all_e.end(), tl_errs[t].begin(), tl_errs[t].end());
            if (all_e.size() >= 8) {
                std::sort(all_e.begin(), all_e.end());
                cur_eps = std::clamp(all_e[all_e.size() / 2], 0.0002, 0.08);
                cur_phi = std::clamp(0.003 + 0.35 * cur_eps, 0.003, 0.04);
            }
        }

        // Process reads in deterministic batches of 32,768 reads (bounded RAM, 100% deterministic write order!)
        PackedReadStore next_store;
        std::string next_path = tmp_dir + "/ec_r" + std::to_string(round) + ".2bit";
        if (!next_store.open_for_write(next_path, true)) {
            std::cerr << "[ERROR] Failed to open next EC 2-bit file\n";
            idx.clear();
            st.ok = false;
            return st;
        }

        const uint32_t BATCH = 32768;
        uint64_t round_changed = 0;
        uint64_t round_bases = 0;
        std::vector<std::string> batch_out;
        std::vector<uint64_t> batch_changed;

        for (uint32_t b0 = 0; b0 < N; b0 += BATCH) {
            uint32_t b1 = std::min(N, b0 + BATCH);
            uint32_t bsz = b1 - b0;
            batch_out.assign(bsz, {});
            batch_changed.assign(bsz, 0);

            #pragma omp parallel num_threads(n_threads)
            {
                carina::RLESeq RU, RV;
                std::string raw_u;
                std::vector<RleMin> mins;
                struct Hit { uint32_t v; uint8_t rc; int32_t diag; int32_t up; int32_t vp; };
                std::vector<Hit> hits;
                hits.reserve(8192);
                struct Cand { int nh; uint32_t v; uint8_t rc; int32_t umin, umax; size_t beg, end; };
                std::vector<Cand> cands;
                std::vector<std::pair<int32_t, int32_t>> anc;
                AlnScratch sc;
                std::vector<FastAln> nbs;
                std::vector<carina::RLESeq> nb_rles;

                // Per-read reusable pileup buffers
                std::vector<std::array<uint16_t, 4>> cp, cn;
                std::vector<uint16_t> dp_c, dn_c, ic_c;
                struct InsVote {
                    int32_t pos;
                    uint8_t len;       // 1..3 RLE bases
                    uint8_t b[3];
                    uint16_t r[3];
                    int16_t ni;
                };
                std::vector<InsVote> ins_all;
                LchilScratch lsc;

                #pragma omp for schedule(dynamic, 16)
                for (uint32_t bi = 0; bi < bsz; ++bi) {
                    uint32_t u = b0 + bi;
                    store.decode_seq(u, raw_u);
                    if (store.meta[u].rle_len < 250) {
                        batch_out[bi] = std::move(raw_u);
                        continue;
                    }
                    store.decode_rle(u, RU);
                    const int Lu = (int)RU.bases.size();
                    const bool u_pneg = store.is_flipped(u);
                    const uint8_t u_thap = store.meta[u].trio_hap;

                    extract_rle_minimizers(RU.bases, sp.K, sp.W, mins);
                    hits.clear();
                    for (const auto& m : mins) {
                        const auto* ke = idx.find_span(m.key);
                        if (!ke) continue;
                        for (uint32_t j = 0; j < ke->len; ++j) {
                            uint64_t val = idx.postings[ke->beg + j];
                            uint32_t v = ShardedRleIndex::unpack_rid(val);
                            if (v == u) continue;
                            uint8_t v_thap = store.meta[v].trio_hap;
                            if (u_thap != 0 && v_thap != 0 && u_thap != v_thap) continue;
                            uint8_t vori = ShardedRleIndex::unpack_ori(val);
                            uint8_t rc = (m.ori != vori) ? 1u : 0u;
                            int32_t vp = (int32_t)ShardedRleIndex::unpack_pos(val);
                            if (rc) vp = (int32_t)store.meta[v].rle_len - vp - sp.K;
                            hits.push_back({v, rc, vp - (int32_t)m.pos, (int32_t)m.pos, vp});
                        }
                    }
                    if (hits.empty()) {
                        batch_out[bi] = std::move(raw_u);
                        continue;
                    }
                    std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
                        if (a.v != b.v) return a.v < b.v;
                        if (a.rc != b.rc) return a.rc < b.rc;
                        if (a.diag != b.diag) return a.diag < b.diag;
                        if (a.up != b.up) return a.up < b.up;
                        return a.vp < b.vp;
                    });

                    cands.clear();
                    const int32_t max_dg = std::max<int32_t>(1500, (int32_t)(0.12 * Lu));
                    for (size_t i = 0; i < hits.size(); ) {
                        size_t j = i + 1;
                        int32_t umin = hits[i].up, umax = hits[i].up;
                        while (j < hits.size() && hits[j].v == hits[i].v && hits[j].rc == hits[i].rc &&
                               hits[j].diag - hits[j - 1].diag <= max_dg) {
                            if (hits[j].up < umin) umin = hits[j].up;
                            if (hits[j].up > umax) umax = hits[j].up;
                            ++j;
                        }
                        int nh = (int)(j - i);
                        if (nh >= 4) cands.push_back({nh, hits[i].v, hits[i].rc, umin, umax, i, j});
                        i = j;
                    }
                    if (cands.empty()) {
                        batch_out[bi] = std::move(raw_u);
                        continue;
                    }
                    std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
                        if (a.nh != b.nh) return a.nh > b.nh;
                        if (a.v != b.v) return a.v < b.v;
                        return a.rc < b.rc;
                    });

                    // Tile-balanced neighbor selection (up to 64 neighbors covering all 2-kb tiles of u!)
                    int n_tiles = std::max(1, (Lu + 1999) / 2000);
                    std::vector<int> tcnt(n_tiles, 0);
                    const int MAX_NBS = 32;
                    const int TILE_CAP = 20;
                    nbs.clear();
                    nb_rles.clear();
                    double pair_err = std::max(0.012, cur_eps * 3.0);
                    int attempted = 0;
                    for (const auto& c : cands) {
                        // Fast O(1) geometric pre-filter: skip tiny internal repeat scatter
                        int32_t est_span = c.umax - c.umin + sp.K;
                        if (est_span < 350 && c.umin > 1200 && Lu - c.umax > 1200) continue;
                        int t0 = std::clamp(c.umin / 2000, 0, n_tiles - 1);
                        int t1 = std::clamp(c.umax / 2000, 0, n_tiles - 1);
                        bool need = false;
                        for (int t = t0; t <= t1; ++t) if (tcnt[t] < TILE_CAP) { need = true; break; }
                        if (!need && (int)nbs.size() >= MAX_NBS) continue;
                        if (++attempted > 48) break;

                        anc.clear();
                        anc.reserve(c.end - c.beg);
                        for (size_t k = c.beg; k < c.end; ++k) anc.emplace_back(hits[k].up, hits[k].vp);
                        if (c.rc) store.decode_rle_rc(c.v, RV);
                        else store.decode_rle(c.v, RV);

                        FastAln aln;
                        if (fast_align_rle_pair(RU, RV, anc, sp.K, 350, pair_err, aln, sc)) {
                            aln.v = c.v;
                            aln.rc = c.rc;
                            aln.v_phys_neg = (uint8_t)((c.rc != 0) ^ store.is_flipped(c.v));
                            int at0 = std::clamp(aln.u_beg / 2000, 0, n_tiles - 1);
                            int at1 = std::clamp((aln.u_end - 1) / 2000, 0, n_tiles - 1);
                            for (int t = at0; t <= at1; ++t) tcnt[t]++;
                            nbs.push_back(std::move(aln));
                            nb_rles.push_back(std::move(RV));
                            if ((int)nbs.size() >= MAX_NBS + std::min(32, n_tiles * 4)) break;
                        }
                    }

                    if (nbs.size() < 2) {
                        batch_out[bi] = std::move(raw_u);
                        continue;
                    }

                    // Collect short (<=3 RLE token) neighbor insertions for Pass C restoration
                    (void)cp; (void)cn; (void)dp_c; (void)dn_c; (void)ic_c;
                    ins_all.clear();
                    for (int ni = 0; ni < (int)nbs.size(); ++ni) {
                        const auto& aln = nbs[ni];
                        const auto& VR = nb_rles[ni];
                        int Lv = (int)VR.bases.size();
                        int cu = aln.u_beg, cv = aln.v_beg;
                        for (uint32_t cop : aln.cigar) {
                            uint32_t op = cop & 3u, len = cop >> 2;
                            if (op == 0) { cu += (int)len; cv += (int)len; }
                            else if (op == 1) {
                                if (cu > 0 && cu < Lu && len >= 1 && len <= 3 && cv >= 0 && cv + (int)len <= Lv) {
                                    InsVote iv{};
                                    iv.pos = cu;
                                    iv.len = (uint8_t)len;
                                    iv.ni = (int16_t)ni;
                                    for (uint32_t k = 0; k < len; ++k) {
                                        iv.b[k] = carina::base2code(VR.bases[cv + k]);
                                        iv.r[k] = VR.runs[cv + k];
                                    }
                                    ins_all.push_back(iv);
                                }
                                cv += (int)len;
                            } else {
                                cu += (int)len;
                            }
                        }
                    }

                    // Pass A+B: LCHIL (dL_raw == 0) Het SNP Screening + Exact Diploid Coalescent LLR
                    const double eps_screen = std::clamp(cur_eps, 0.002, 0.08);
                    const int n_poly = screen_lchil_and_score(
                        RU, u_pneg, nbs, nb_rles, false, eps_screen, cur_phi, 3.0, 6, lsc);

                    std::vector<uint8_t> keep_nb(nbs.size(), 1);
                    if (n_poly > 0) {
                        const double eps_p = std::clamp(cur_eps * 2.0, 0.002, 0.08);
                        const double w_agree = std::log((1.0 - eps_p) / eps_p);
                        for (int ni = 0; ni < (int)nbs.size(); ++ni) {
                            int agree = lsc.nb_agree[ni];
                            int dis = lsc.nb_dis[ni];
                            double llr = (double)(agree - dis) * w_agree;
                            if (dis > 0 && llr < 0.0) {
                                keep_nb[ni] = 0;
                            }
                        }
                    }

                    // Pass C: Same-Haplotype Exact Base + Indel + Strand-Balanced Run-Length Consensus!
                    std::vector<std::array<uint16_t, 4>> h_cnt(Lu, {0, 0, 0, 0});
                    std::vector<uint16_t> h_del(Lu, 0), h_span(Lu, 0);
                    // Compact per-position run-length collection using flat arrays (fast, cache-friendly!)
                    std::vector<uint32_t> rl_off(Lu + 1, 0);
                    for (int t = 0; t < Lu; ++t) {
                        uint8_t bu = carina::base2code(RU.bases[t]);
                        h_cnt[t][bu]++;
                        h_span[t]++;
                    }
                    for (int ni = 0; ni < (int)nbs.size(); ++ni) {
                        if (!keep_nb[ni]) continue;
                        const auto& aln = nbs[ni];
                        const auto& VR = nb_rles[ni];
                        int Lv = (int)VR.bases.size();
                        int cu = aln.u_beg, cv = aln.v_beg;
                        for (uint32_t cop : aln.cigar) {
                            uint32_t op = cop & 3u, len = cop >> 2;
                            if (op == 0) {
                                for (uint32_t k = 0; k < len; ++k) {
                                    if (cu >= 0 && cu < Lu && cv >= 0 && cv < Lv) {
                                        uint8_t bv = carina::base2code(VR.bases[cv]);
                                        h_cnt[cu][bv]++;
                                        h_span[cu]++;
                                    }
                                    ++cu; ++cv;
                                }
                            } else if (op == 1) {
                                cv += (int)len;
                            } else {
                                for (uint32_t k = 0; k < len; ++k) {
                                    if (cu >= 0 && cu < Lu) {
                                        h_del[cu]++;
                                        h_span[cu]++;
                                    }
                                    ++cu;
                                }
                            }
                        }
                    }

                    // Haplotype-preserving EC consensus: only edit read u when u's own allele is
                    // weakly supported (<= 2 reads or < 25% of same-haplotype reads).
                    std::vector<uint8_t> call_base(Lu, 4); // 4 = deleted
                    for (int t = 0; t < Lu; ++t) {
                        uint8_t bu = carina::base2code(RU.bases[t]);
                        int cov = (int)h_span[t];
                        if (cov < 4) { call_base[t] = bu; continue; }
                        int u_sup = (int)h_cnt[t][bu];
                        bool u_supported = (u_sup >= 3 && u_sup * 4 >= cov);
                        if (!u_supported && (int)h_del[t] >= 4 && (int)h_del[t] * 10 >= cov * 7) {
                            call_base[t] = 4; // consensus deletion of singleton/error insertion in u
                            continue;
                        }
                        int btot = h_cnt[t][0] + h_cnt[t][1] + h_cnt[t][2] + h_cnt[t][3];
                        int best_a = bu;
                        for (int a = 0; a < 4; ++a) if (h_cnt[t][a] > h_cnt[t][best_a]) best_a = a;
                        if (best_a != bu && !u_supported && h_cnt[t][best_a] >= 3 &&
                            (int)h_cnt[t][best_a] * 100 >= 70 * btot) {
                            call_base[t] = (uint8_t)best_a;
                        } else {
                            call_base[t] = bu;
                        }
                    }

                    // Collect homopolymer runs for called bases in CSR layout (avoid Lu heap allocations!)
                    for (int t = 0; t < Lu; ++t) rl_off[t + 1] = rl_off[t] + h_span[t];
                    std::vector<uint32_t> rl_packed(rl_off[Lu], 0); // (pneg << 16) | run
                    std::vector<uint32_t> rl_cur(rl_off.begin(), rl_off.begin() + Lu);
                    for (int t = 0; t < Lu; ++t) {
                        uint8_t bu = carina::base2code(RU.bases[t]);
                        if (call_base[t] == bu) {
                            rl_packed[rl_cur[t]++] = ((uint32_t)(u_pneg ? 1u : 0u) << 16) | (uint32_t)RU.runs[t];
                        }
                    }
                    for (int ni = 0; ni < (int)nbs.size(); ++ni) {
                        if (!keep_nb[ni]) continue;
                        const auto& aln = nbs[ni];
                        const auto& VR = nb_rles[ni];
                        int Lv = (int)VR.bases.size();
                        int cu = aln.u_beg, cv = aln.v_beg;
                        for (uint32_t cop : aln.cigar) {
                            uint32_t op = cop & 3u, len = cop >> 2;
                            if (op == 0) {
                                for (uint32_t k = 0; k < len; ++k) {
                                    if (cu >= 0 && cu < Lu && cv >= 2 && cv + 2 < Lv) {
                                        uint8_t bv = carina::base2code(VR.bases[cv]);
                                        if (bv == call_base[cu]) {
                                            rl_packed[rl_cur[cu]++] = ((uint32_t)aln.v_phys_neg << 16) | (uint32_t)VR.runs[cv];
                                        }
                                    }
                                    ++cu; ++cv;
                                }
                            } else if (op == 1) {
                                cv += (int)len;
                            } else {
                                cu += (int)len;
                            }
                        }
                    }

                    // Sort kept 1..3-RLE-base insertions by (pos, base-pattern)
                    auto ins_sig = [](const InsVote& iv) -> uint32_t {
                        uint32_t s = iv.len;
                        for (uint8_t k = 0; k < iv.len; ++k) s = (s << 2) | (iv.b[k] & 3u);
                        return s;
                    };
                    std::vector<InsVote> kept_ins;
                    for (const auto& iv : ins_all) if (keep_nb[iv.ni]) kept_ins.push_back(iv);
                    std::sort(kept_ins.begin(), kept_ins.end(), [&](const InsVote& a, const InsVote& b) {
                        if (a.pos != b.pos) return a.pos < b.pos;
                        uint32_t sa = ins_sig(a), sb = ins_sig(b);
                        if (sa != sb) return sa < sb;
                        return a.r[0] < b.r[0];
                    });

                    // Reconstruct corrected raw sequence and count actual edits (B2-9)
                    std::string out_seq;
                    out_seq.reserve(raw_u.size() + 64);
                    std::vector<uint16_t> rp_v, rn_v, rall_v;
                    auto vec_med2 = [](std::vector<uint16_t>& v) -> int {
                        std::sort(v.begin(), v.end());
                        size_t n = v.size();
                        return (int)v[(n - 1) / 2] + (int)v[n / 2]; // 2x true median (unbiased on even n)
                    };
                    uint64_t edit_bp = 0;
                    size_t ins_ptr = 0;
                    for (int t = 0; t < Lu; ++t) {
                        while (ins_ptr < kept_ins.size() && kept_ins[ins_ptr].pos < t) ++ins_ptr;
                        if (ins_ptr < kept_ins.size() && kept_ins[ins_ptr].pos == t && h_span[t] >= 4) {
                            size_t ie = ins_ptr;
                            while (ie < kept_ins.size() && kept_ins[ie].pos == t) ++ie;
                            size_t best_s = ins_ptr, best_e = ins_ptr, best_cnt = 0;
                            for (size_t k = ins_ptr; k < ie; ) {
                                size_t k2 = k + 1;
                                uint32_t sk = ins_sig(kept_ins[k]);
                                while (k2 < ie && ins_sig(kept_ins[k2]) == sk) ++k2;
                                if (k2 - k > best_cnt) { best_cnt = k2 - k; best_s = k; best_e = k2; }
                                k = k2;
                            }
                            if ((int)best_cnt >= 3 && (int)best_cnt * 20 >= (int)h_span[t] * 11) {
                                uint8_t ilen = kept_ins[best_s].len;
                                for (uint8_t j = 0; j < ilen; ++j) {
                                    rall_v.clear();
                                    for (size_t k = best_s; k < best_e; ++k) rall_v.push_back(kept_ins[k].r[j]);
                                    uint16_t r_ins = (uint16_t)(vec_med2(rall_v) / 2);
                                    out_seq.append(r_ins, carina::code2base(kept_ins[best_s].b[j]));
                                    edit_bp += r_ins;
                                }
                            }
                            ins_ptr = ie;
                        }

                        if (call_base[t] == 4) {
                            edit_bp += RU.runs[t];
                            continue;
                        }
                        char ch = carina::code2base(call_base[t]);
                        if (ch != RU.bases[t]) edit_bp += RU.runs[t];
                        uint32_t rb = rl_off[t], re = rl_cur[t];
                        uint16_t call_run = RU.runs[t];
                        if (re - rb >= 3) {
                            rp_v.clear(); rn_v.clear(); rall_v.clear();
                            for (uint32_t k = rb; k < re; ++k) {
                                uint16_t rv = (uint16_t)(rl_packed[k] & 0xFFFFu);
                                rall_v.push_back(rv);
                                if (rl_packed[k] >> 16) rn_v.push_back(rv); else rp_v.push_back(rv);
                            }
                            if (rp_v.size() >= 2 && rn_v.size() >= 2) {
                                int sum4 = vec_med2(rp_v) + vec_med2(rn_v); // 4x midpoint of + and - medians
                                int lo = sum4 / 4;
                                int rem = sum4 & 3;
                                if (rem == 0) call_run = (uint16_t)lo;
                                else if (rem == 1) call_run = (uint16_t)lo;
                                else if (rem == 3) call_run = (uint16_t)(lo + 1);
                                else {
                                    int hi = lo + 1;
                                    call_run = (std::abs((int)RU.runs[t] - hi) < std::abs((int)RU.runs[t] - lo)) ? (uint16_t)hi : (uint16_t)lo;
                                }
                            } else {
                                int sum2 = vec_med2(rall_v);
                                int lo = sum2 / 2;
                                if ((sum2 & 1) == 0) call_run = (uint16_t)lo;
                                else {
                                    int hi = lo + 1;
                                    call_run = (std::abs((int)RU.runs[t] - hi) < std::abs((int)RU.runs[t] - lo)) ? (uint16_t)hi : (uint16_t)lo;
                                }
                            }
                        }
                        if (call_run != RU.runs[t]) edit_bp += (uint64_t)std::abs((int)call_run - (int)RU.runs[t]);
                        out_seq.append(call_run, ch);
                    }

                    if (out_seq.empty()) out_seq = raw_u;
                    batch_changed[bi] = edit_bp;
                    batch_out[bi] = std::move(out_seq);
                }
            } // end omp parallel

            // Deterministic sequential append to next_store
            for (uint32_t bi = 0; bi < bsz; ++bi) {
                uint32_t u = b0 + bi;
                const auto& seq = batch_out[bi];
                round_changed += batch_changed[bi];
                round_bases += seq.size();
                next_store.append_seq(seq, store.meta[u].mean_q, store.meta[u].regime,
                                      store.is_flipped(u), store.meta[u].h, store.meta[u].trio_hap);
            }
        }

        idx.clear();
        if (!next_store.finalize_and_mmap(false)) {
            std::cerr << "[ERROR] Failed to finalize EC next_store\n";
            st.ok = false;
            return st;
        }
        store = std::move(next_store);
        st.rounds_run = round + 1;
        st.bases_changed += round_changed;
        st.emp_eps_rle = cur_eps;
        st.emp_phi_bb = cur_phi;

        double dt_r = std::chrono::duration<double>(std::chrono::steady_clock::now() - tr0).count();
        double frac_chg = (double)round_changed / (double)std::max<uint64_t>(1, round_bases);
        std::cerr << "[CARINA-EXT-EC] Round " << (round + 1) << "/" << max_rounds
                  << " done in " << dt_r << "s | emp_eps=" << std::setprecision(5) << cur_eps
                  << " edit_bp=" << round_changed << " (" << std::setprecision(4) << (frac_chg * 100.0) << "%)\n";
        // Self-stopping convergence check (avoids halting Round 1 early on Q30+ HiFi)
        if (frac_chg < 1e-4 || (round >= 1 && frac_chg < 0.1 * prev_frac_chg)) break;
        prev_frac_chg = frac_chg;
    }

    st.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return st;
}

// =============================================================================
// 3. Streaming Per-Read Overlap Discovery, Chimera Screen, Containment Marking
//    & Reciprocal Haplotype Phasing -> Compact 32-Byte Dovetail Edge List!
// =============================================================================
struct CompactOvl {
    uint32_t u;
    uint32_t v;
    int32_t u_beg, u_end; // RLE coords on u
    int32_t v_beg, v_end; // RLE coords on v (oriented if rc)
    uint32_t flags;       // bit0=rc, bit1=u_suffix
    float score;
    float j_llr = 0.0f;   // exact signed coalescent LLR (0 when 0 shared SNPs)
    inline bool rc() const { return (flags & 1u) != 0; }
    inline bool u_suffix() const { return (flags & 2u) != 0; }
};

struct ExtOvlResult {
    bool ok = true;
    std::vector<CompactOvl> dovetails;
    std::vector<carina::IsingEdge> repulsive_pairs;
    std::vector<uint8_t> is_contained;
    std::vector<uint8_t> is_chimeric;
    std::vector<uint8_t> k_loc;       // 1 = haploid/hom, 2 = phased diploid
    std::vector<float> hap_depth;
    std::vector<float> tot_depth;
    std::vector<float> compat_depth;
    std::vector<float> med_kmer_occ;
    double idx_med_occ = 0.0;
    uint64_t n_cross_cut = 0;
    uint64_t n_chim_cut = 0;
    double emp_eps_post = 0.0005;
};

static inline ExtOvlResult ext_discover_overlaps(
    PackedReadStore& store,
    const std::string& tmp_dir,
    int n_threads,
    double init_eps_rle = 0.001
) {
    ExtOvlResult res;
    const uint32_t N = (uint32_t)store.size();
    res.is_contained.assign(N, 0);
    res.is_chimeric.assign(N, 0);
    res.k_loc.assign(N, 1);
    res.hap_depth.assign(N, 1.0f);
    res.tot_depth.assign(N, 1.0f);
    res.compat_depth.assign(N, 1.0f);
    res.med_kmer_occ.assign(N, 1.0f);
    if (N < 2) return res;

    auto t0 = std::chrono::steady_clock::now();
    // Canonical longest-first rank (strictly total order, zero UB!)
    std::vector<uint32_t> order(N), rank(N);
    std::iota(order.begin(), order.end(), 0u);
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        if (store.meta[a].rle_len != store.meta[b].rle_len) return store.meta[a].rle_len > store.meta[b].rle_len;
        if (!(store.meta[a].h == store.meta[b].h)) return store.meta[a].h < store.meta[b].h;
        return a < b;
    });
    for (uint32_t r = 0; r < N; ++r) rank[order[r]] = r;

    RleSeedParams sp = calibrate_rle_seed(store.total_rle_bases, std::min(init_eps_rle, 0.004));
    ShardedRleIndex idx;
    if (!idx.build_from_reads(store, sp.K, sp.W, tmp_dir + "/ovl_idx", n_threads)) {
        std::cerr << "[ERROR] Failed building Overlap ShardedRleIndex\n";
        res.ok = false;
        return res;
    }
    double t_idx = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[CARINA-EXT-OVL] Index built in " << t_idx << "s (K=" << sp.K << " W=" << sp.W
              << " med_occ=" << idx.med_occ << " keys=" << idx.total_kept_keys
              << " post=" << idx.total_kept_postings << ")\n";

    // Measure post-EC empirical error rate from uniform sample of 256 reads (25th percentile)
    double emp_eps_post = std::clamp(init_eps_rle * 0.5, 0.0001, 0.04);
    {
        uint32_t step = std::max<uint32_t>(1, N / 256);
        std::vector<std::vector<double>> tl_e(n_threads);
        #pragma omp parallel num_threads(n_threads)
        {
            int tid = omp_get_thread_num();
            carina::RLESeq RU, RV;
            std::vector<RleMin> mins;
            struct Hit { uint32_t v; uint8_t rc; int32_t diag; int32_t up; int32_t vp; };
            std::vector<Hit> hits;
            std::vector<std::pair<int32_t, int32_t>> anc;
            AlnScratch sc;
            FastAln aln;
            #pragma omp for schedule(dynamic, 4)
            for (uint32_t u = 0; u < N; u += step) {
                if (store.meta[u].rle_len < 400) continue;
                store.decode_rle(u, RU);
                extract_rle_minimizers(RU.bases, sp.K, sp.W, mins);
                hits.clear();
                for (const auto& m : mins) {
                    const auto* ke = idx.find_span(m.key);
                    if (!ke) continue;
                    for (uint32_t j = 0; j < ke->len; ++j) {
                        uint64_t val = idx.postings[ke->beg + j];
                        uint32_t v = ShardedRleIndex::unpack_rid(val);
                        if (v == u) continue;
                        uint8_t rc = (m.ori != ShardedRleIndex::unpack_ori(val)) ? 1u : 0u;
                        int32_t vp = (int32_t)ShardedRleIndex::unpack_pos(val);
                        if (rc) vp = (int32_t)store.meta[v].rle_len - vp - sp.K;
                        hits.push_back({v, rc, vp - (int32_t)m.pos, (int32_t)m.pos, vp});
                    }
                }
                std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
                    if (a.v != b.v) return a.v < b.v;
                    if (a.rc != b.rc) return a.rc < b.rc;
                    if (a.diag != b.diag) return a.diag < b.diag;
                    return a.up < b.up;
                });
                std::vector<double> ue;
                int tried = 0;
                for (size_t i = 0; i < hits.size() && tried < 24; ) {
                    size_t j = i + 1;
                    while (j < hits.size() && hits[j].v == hits[i].v && hits[j].rc == hits[i].rc &&
                           hits[j].diag - hits[j - 1].diag <= 1200) ++j;
                    if (j - i >= 4) {
                        ++tried;
                        anc.clear();
                        for (size_t k = i; k < j; ++k) anc.emplace_back(hits[k].up, hits[k].vp);
                        if (hits[i].rc) store.decode_rle_rc(hits[i].v, RV);
                        else store.decode_rle(hits[i].v, RV);
                        if (fast_align_rle_pair(RU, RV, anc, sp.K, 400, std::max(0.02, init_eps_rle * 2.0), aln, sc)) {
                            if (aln.int_len >= 400) {
                                ue.push_back(0.5 * (double)(aln.int_sub + aln.int_indel) / (double)aln.int_len);
                            }
                        }
                    }
                    i = j;
                }
                if (ue.size() >= 4) {
                    std::sort(ue.begin(), ue.end());
                    tl_e[tid].push_back(ue[ue.size() / 4]);
                }
            }
        }
        std::vector<double> all_e;
        for (int t = 0; t < n_threads; ++t) all_e.insert(all_e.end(), tl_e[t].begin(), tl_e[t].end());
        if (all_e.size() >= 8) {
            std::sort(all_e.begin(), all_e.end());
            emp_eps_post = std::clamp(all_e[all_e.size() / 2], 0.00005, 0.04);
        }
    }
    res.emp_eps_post = emp_eps_post;
    res.idx_med_occ = (double)idx.med_occ;
    const double phi_post = std::clamp(0.003 + 0.35 * emp_eps_post, 0.003, 0.03);
    const double min_ovl_llr = std::log(std::max(1e4, (double)store.total_rle_bases * 10.0));

    // Per-thread emitted dovetails, containment candidates, and symmetric pairwise coalescent LLR votes
    struct PairVote { uint32_t lo, hi; float llr; uint8_t n_obs; uint8_t hard_rej; };
    std::vector<std::vector<CompactOvl>> tl_dov(n_threads);
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> tl_cont(n_threads);
    std::vector<std::vector<PairVote>> tl_vote(n_threads);
    std::vector<uint64_t> tl_xcut(n_threads, 0), tl_chim(n_threads, 0);

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        carina::RLESeq RU, RV;
        std::vector<RleMin> mins;
        struct Hit { uint32_t v; uint8_t rc; int32_t diag; int32_t up; int32_t vp; };
        std::vector<Hit> hits;
        hits.reserve(12000);
        struct CandG { int cnt; int32_t est_ovl; size_t beg, end; uint32_t v; uint8_t rc; uint8_t bkt; uint8_t full_col; };
        std::vector<CandG> bkts[3], cgroups;
        std::vector<uint32_t> occs;
        std::vector<uint8_t> aln_bkt;
        std::vector<int32_t> dsamp;
        std::vector<std::pair<int32_t, int32_t>> anc;
        AlnScratch sc;
        std::vector<FastAln> alns;
        std::vector<carina::RLESeq> nb_rles;

        LchilScratch lsc;

        #pragma omp for schedule(dynamic, 16)
        for (uint32_t u = 0; u < N; ++u) {
            if (store.meta[u].rle_len < 250) continue;
            store.decode_rle(u, RU);
            const int Lu = (int)RU.bases.size();
            const bool u_pneg = store.is_flipped(u);
            const uint8_t u_thap = store.meta[u].trio_hap;
            const uint32_t ru = rank[u];

            extract_rle_minimizers(RU.bases, sp.K, sp.W, mins);
            hits.clear();
            occs.clear();
            occs.reserve(mins.size());
            for (const auto& m : mins) {
                const auto* ke = idx.find_span(m.key);
                if (!ke) continue;
                occs.push_back(ke->raw_occ);
                for (uint32_t j = 0; j < ke->len; ++j) {
                    uint64_t val = idx.postings[ke->beg + j];
                    uint32_t v = ShardedRleIndex::unpack_rid(val);
                    if (v == u) continue;
                    uint8_t v_thap = store.meta[v].trio_hap;
                    if (u_thap != 0 && v_thap != 0 && u_thap != v_thap) {
                        continue;
                    }
                    uint8_t vori = ShardedRleIndex::unpack_ori(val);
                    uint8_t rc = (m.ori != vori) ? 1u : 0u;
                    int32_t vp = (int32_t)ShardedRleIndex::unpack_pos(val);
                    if (rc) vp = (int32_t)store.meta[v].rle_len - vp - sp.K;
                    hits.push_back({v, rc, vp - (int32_t)m.pos, (int32_t)m.pos, vp});
                }
            }
            if (!occs.empty()) {
                std::nth_element(occs.begin(), occs.begin() + occs.size() / 2, occs.end());
                res.med_kmer_occ[u] = (float)occs[occs.size() / 2];
            }
            if (hits.empty()) continue;
            std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
                if (a.v != b.v) return a.v < b.v;
                if (a.rc != b.rc) return a.rc < b.rc;
                if (a.diag != b.diag) return a.diag < b.diag;
                if (a.up != b.up) return a.up < b.up;
                return a.vp < b.vp;
            });

            // 3-bucket geometric candidate selection (0=containment/pileup, 1=right-dovetail, 2=left-dovetail)
            bkts[0].clear(); bkts[1].clear(); bkts[2].clear();
            const int32_t max_dg = std::max<int32_t>(1500, (int32_t)(0.12 * Lu));
            for (size_t hi = 0; hi < hits.size(); ) {
                size_t hj = hi + 1;
                uint32_t v = hits[hi].v;
                uint8_t rc = hits[hi].rc;
                while (hj < hits.size() && hits[hj].v == v && hits[hj].rc == rc &&
                       hits[hj].diag - hits[hj - 1].diag <= max_dg) ++hj;
                int cnt = (int)(hj - hi);
                if (cnt >= 4) {
                    int Lv = (int)store.meta[v].rle_len;
                    dsamp.clear();
                    size_t stp = std::max<size_t>(1, (hj - hi) / 9);
                    for (size_t k = hi; k < hj; k += stp) dsamp.push_back(hits[k].up - hits[k].vp);
                    std::nth_element(dsamp.begin(), dsamp.begin() + dsamp.size() / 2, dsamp.end());
                    int v_on_u_beg = dsamp[dsamp.size() / 2];
                    int v_on_u_end = v_on_u_beg + Lv;
                    int b = 0;
                    if ((v_on_u_beg <= 120 && v_on_u_end >= Lu - 120) ||
                        (v_on_u_beg >= -120 && v_on_u_end <= Lu + 120)) b = 0;
                    else if (v_on_u_beg > 120 && v_on_u_end > Lu + 120) b = 1;
                    else if (v_on_u_beg < -120 && v_on_u_end < Lu - 120) b = 2;
                    else b = (v_on_u_end - Lu > -v_on_u_beg) ? 1 : 2;
                    int32_t min_up = hits[hi].up, max_up = hits[hi].up;
                    for (size_t k = hi + 1; k < hj; ++k) {
                        if (hits[k].up < min_up) min_up = hits[k].up;
                        if (hits[k].up > max_up) max_up = hits[k].up;
                    }
                    int32_t est_ovl = std::max(0, std::min(Lu, v_on_u_end) - std::max(0, v_on_u_beg));
                    int32_t anc_span = (max_up - min_up) + sp.K;
                    int32_t min_col_cnt = std::max(4, est_ovl / std::max(1, sp.W * 4));
                    uint8_t full_col = (est_ovl >= 300 && cnt >= min_col_cnt && (int64_t)anc_span * 10 >= (int64_t)est_ovl * 8) ? 1u : 0u;
                    bkts[b].push_back({cnt, est_ovl, hi, hj, v, rc, (uint8_t)b, full_col});
                }
                hi = hj;
            }

            const size_t cap_b[3] = {36, 24, 24};
            double bkt_scale[3] = {1.0, 1.0, 1.0};
            cgroups.clear();
            for (int b = 0; b < 3; ++b) {
                auto& bv = bkts[b];
                if (bv.empty()) continue;
                int max_c = 0;
                if (b == 0) {
                    for (const auto& cg : bv) if (cg.cnt > max_c) max_c = cg.cnt;
                }
                const int strong_thr = std::max(4, max_c / 5);
                std::sort(bv.begin(), bv.end(), [&](const CandG& a, const CandG& c) {
                    if (b == 0) {
                        // Partition strong homologous hits (cnt >= max_c/5) ahead of sparse repeat scatter,
                        // then prioritize longer reads (rank ascending) for longest-first containment ranking among dense candidates.
                        bool sa = (a.cnt >= strong_thr);
                        bool sc_ok = (c.cnt >= strong_thr);
                        if (sa != sc_ok) return sa;
                        if (sa) {
                            if (rank[a.v] != rank[c.v]) return rank[a.v] < rank[c.v];
                            return a.rc < c.rc;
                        }
                        if (a.cnt != c.cnt) return a.cnt > c.cnt;
                        if (rank[a.v] != rank[c.v]) return rank[a.v] < rank[c.v];
                        return a.rc < c.rc;
                    } else {
                        if (a.cnt != c.cnt) return a.cnt > c.cnt;
                        if (rank[a.v] != rank[c.v]) return rank[a.v] < rank[c.v];
                        return a.rc < c.rc;
                    }
                });
                size_t keep = std::min(bv.size(), cap_b[b]);
                uint64_t raw_bp = 0, cap_bp = 0;
                for (size_t i = 0; i < bv.size(); ++i) {
                    if (bv[i].full_col) {
                        raw_bp += (uint64_t)bv[i].est_ovl;
                        if (i < keep) cap_bp += (uint64_t)bv[i].est_ovl;
                    }
                }
                if (cap_bp > 0 && raw_bp > cap_bp) {
                    bkt_scale[b] = std::min(4.0, (double)raw_bp / (double)cap_bp);
                }
                for (size_t i = 0; i < keep; ++i) cgroups.push_back(bv[i]);
            }

            alns.clear();
            nb_rles.clear();
            aln_bkt.clear();
            double pair_err = std::max(0.015, emp_eps_post * 6.0 + 0.01);
            for (const auto& cg : cgroups) {
                anc.clear();
                anc.reserve(cg.end - cg.beg);
                for (size_t k = cg.beg; k < cg.end; ++k) anc.emplace_back(hits[k].up, hits[k].vp);
                if (cg.rc) store.decode_rle_rc(cg.v, RV);
                else store.decode_rle(cg.v, RV);
                FastAln aln;
                if (!fast_align_rle_pair(RU, RV, anc, sp.K, 300, pair_err, aln, sc)) continue;
                int aln_len = aln.n_match + aln.n_sub + aln.n_indel;
                double llr_ovl = 0.788 * (double)aln.n_match - 1.609 * (double)(aln.n_sub + aln.n_indel);
                if (llr_ovl < min_ovl_llr) continue;

                int Lv = (int)RV.bases.size();
                int oh_uL = aln.u_beg, oh_uR = Lu - aln.u_end;
                int oh_vL = aln.v_beg, oh_vR = Lv - aln.v_end;
                int max_oh = std::max(80, std::min(250, aln_len / 10));
                const int prot_tol = 60;

                if (std::min(oh_uL, oh_vL) <= max_oh && std::min(oh_uR, oh_vR) <= max_oh) {
                    bool v_in_u = (oh_vL <= max_oh && oh_vR <= max_oh && oh_vL <= oh_uL + prot_tol && oh_vR <= oh_uR + prot_tol);
                    bool u_in_v = (oh_uL <= max_oh && oh_uR <= max_oh && oh_uL <= oh_vL + prot_tol && oh_uR <= oh_vR + prot_tol);
                    if (v_in_u || u_in_v) {
                        aln.type = 1; // CONTAINMENT
                    } else if (oh_uR <= max_oh && oh_vL <= max_oh && oh_uL >= oh_vL && oh_vR >= oh_uR) {
                        aln.type = 2; aln.u_suffix = 1;
                    } else if (oh_vR <= max_oh && oh_uL <= max_oh && oh_vL >= oh_uL && oh_uR >= oh_vR) {
                        aln.type = 2; aln.u_suffix = 0;
                    } else if (oh_uR <= max_oh && oh_vL <= max_oh) {
                        aln.type = 2; aln.u_suffix = 1;
                    } else if (oh_vR <= max_oh && oh_uL <= max_oh) {
                        aln.type = 2; aln.u_suffix = 0;
                    } else {
                        aln.type = 1;
                    }
                } else if (aln_len >= 400 && aln.ident >= 0.85) {
                    aln.type = 3; // INTERNAL_BREAK
                } else {
                    continue;
                }

                aln.v = cg.v;
                aln.rc = cg.rc;
                aln.v_phys_neg = (uint8_t)((cg.rc != 0) ^ store.is_flipped(cg.v));
                alns.push_back(std::move(aln));
                nb_rles.push_back(std::move(RV));
                aln_bkt.push_back(cg.bkt);
            }
            if (alns.empty()) continue;

            // O(nb) Linear-Time Chimera Breakpoint Screen (prefix/suffix max -> zero O(nb^2)!)
            bool is_chim = false;
            if (Lu >= 800) {
                const int BIN = 200;
                int nb = (Lu + BIN - 1) / BIN;
                std::vector<int> span_c(nb, 0), aln_c(nb, 0), clip_c(nb, 0);
                for (const auto& a : alns) {
                    int ab = std::max(0, (a.u_beg + 100) / BIN);
                    int ae = std::min(nb - 1, (a.u_end - 100) / BIN);
                    for (int b = ab; b <= ae; ++b) aln_c[b]++;
                    if (a.type == 1 || a.type == 2) {
                        int sb = (a.u_beg + 250) / BIN;
                        int se = (a.u_end - 250) / BIN;
                        for (int b = std::max(0, sb); b <= std::min(nb - 1, se); ++b) span_c[b]++;
                    } else if (a.type == 3) {
                        if (a.u_beg > 250 && a.v_beg > 250) clip_c[std::clamp(a.u_beg / BIN, 0, nb - 1)]++;
                        if (Lu - a.u_end > 250 && a.v_len - a.v_end > 250) clip_c[std::clamp(a.u_end / BIN, 0, nb - 1)]++;
                    }
                }
                std::vector<int> pref_max(nb, 0), suff_max(nb, 0);
                for (int b = 1; b < nb; ++b) pref_max[b] = std::max(pref_max[b - 1], aln_c[b - 1]);
                for (int b = nb - 2; b >= 0; --b) suff_max[b] = std::max(suff_max[b + 1], aln_c[b + 1]);
                for (int b = 1; b < nb - 1; ++b) {
                    int fl = std::min(pref_max[b], suff_max[b]);
                    int cl = clip_c[b] + clip_c[b - 1] + clip_c[b + 1];
                    int spc = span_c[b];
                    if (fl >= 5 && cl >= 5 && spc <= 1 && (double)(spc + 1) / (double)std::max(fl, cl) < 0.15) {
                        is_chim = true;
                        break;
                    }
                }
            }
            if (is_chim) {
                res.is_chimeric[u] = 1;
                tl_chim[tid]++;
                continue;
            }

            // LCHIL (dL_raw == 0) + Strand-Stratified Beta-Binomial Het SNP Screening on u
            double tot_cov_bp = (double)Lu;
            for (size_t ni = 0; ni < alns.size(); ++ni) {
                const auto& a = alns[ni];
                if (a.type == 1 || a.type == 2) tot_cov_bp += (double)(a.u_end - a.u_beg);
            }
            res.tot_depth[u] = (float)(tot_cov_bp / (double)Lu);

            const double eps_scr = std::clamp(emp_eps_post * 2.0, 0.001, 0.05);
            const int n_poly = screen_lchil_and_score(
                RU, u_pneg, alns, nb_rles, true, eps_scr, phi_post, 2.8, 5, lsc);
            if (n_poly > 0) res.k_loc[u] = 2;

            // Phase every overlap of read u via exact diploid without-replacement coalescent LLR
            const double eps_p = std::clamp(emp_eps_post * 2.0, 0.001, 0.06);
            const double w_agree = std::log((1.0 - eps_p) / eps_p);
            double hap_cov_bp = (double)Lu;
            double compat_cov_bp = (double)Lu;

            for (size_t ni = 0; ni < alns.size(); ++ni) {
                const auto& a = alns[ni];
                if (a.type != 1 && a.type != 2) continue;
                uint32_t v = a.v;
                uint8_t v_thap = store.meta[v].trio_hap;
                uint32_t lo = std::min(u, v), hi = std::max(u, v);

                bool hard_rej = false;
                const bool same_trio_hap = (u_thap != 0 && v_thap == u_thap);
                if (u_thap != 0 && v_thap != 0 && u_thap != v_thap) {
                    hard_rej = true;
                }
                double llr = 0.0;
                int agree = 0, dis = 0;
                if (!hard_rej && !same_trio_hap && n_poly > 0) {
                    agree = lsc.nb_agree[ni];
                    dis = lsc.nb_dis[ni];
                    if (agree + dis > 0) {
                        llr = (double)(agree - dis) * w_agree;
                    }
                }
                // Monotone binomial tail test on interior substitutions (p0 = 2*emp_eps_post vs diverged p1)
                if (!hard_rej && a.int_len >= 500 && a.int_sub >= 2) {
                    const double p0 = std::clamp(2.0 * emp_eps_post, 5e-4, 0.08);
                    const double p1 = std::min(0.25, std::max(4.0 * p0, p0 + 0.002));
                    const double k_sub = (double)a.int_sub;
                    const double n_int = (double)a.int_len;
                    const double llr_div = k_sub * std::log(p1 / p0) +
                                           (n_int - k_sub) * std::log((1.0 - p1) / (1.0 - p0));
                    if (llr_div > 12.0) {
                        hard_rej = true;
                    }
                }

                if (hard_rej) {
                    tl_xcut[tid]++;
                    tl_vote[tid].push_back({lo, hi, -20.0f, 1, 1});
                    continue;
                }
                if (agree + dis > 0) {
                    tl_vote[tid].push_back({lo, hi, (float)std::clamp(llr, -50.0, 50.0), 1, 0});
                }
                // Local depth weight: kept phased overlaps contribute 1.0, unphased 0-SNP overlaps contribute 1/K_loc
                if (dis > 0 && llr < -3.0) {
                    tl_xcut[tid]++;
                } else {
                    double dw = (same_trio_hap || agree + dis > 0) ? 1.0 : (res.k_loc[u] >= 2 ? 0.5 : 1.0);
                    hap_cov_bp += dw * (double)(a.u_end - a.u_beg);
                    compat_cov_bp += bkt_scale[aln_bkt[ni]] * (double)(a.u_end - a.u_beg);
                }

                // Containment check: is u strictly contained inside a longer (lower rank) same-haplotype read v?
                if (a.type == 1) {
                    int Lv = a.v_len;
                    int oh_uL = a.u_beg, oh_uR = Lu - a.u_end;
                    int oh_vL = a.v_beg, oh_vR = Lv - a.v_end;
                    int aln_len = a.n_match + a.n_sub + a.n_indel;
                    int max_oh = std::max(80, std::min(250, aln_len / 10));
                    bool u_in_v = (oh_uL <= max_oh && oh_uR <= max_oh &&
                                   oh_uL <= oh_vL + 60 && oh_uR <= oh_vR + 60);
                    if (u_in_v && rank[v] < ru) {
                        tl_cont[tid].emplace_back(u, v);
                    }
                } else if (a.type == 2) {
                    // Canonicalize (u_c < v_c) and emit CompactOvl!
                    CompactOvl co;
                    co.u = u; co.v = v;
                    co.u_beg = a.u_beg; co.u_end = a.u_end;
                    co.v_beg = a.v_beg; co.v_end = a.v_end;
                    co.flags = (uint32_t)(a.rc ? 1u : 0u) | (uint32_t)(a.u_suffix ? 2u : 0u);
                    co.score = (float)(0.788 * a.n_match - 1.609 * (a.n_sub + a.n_indel));
                    if (co.u > co.v) {
                        uint32_t ou = co.u, ov = co.v;
                        int32_t oub = co.u_beg, oue = co.u_end, ovb = co.v_beg, ove = co.v_end;
                        int32_t oul = a.u_len, ovl = a.v_len;
                        co.u = ov; co.v = ou;
                        if (!co.rc()) {
                            co.u_beg = ovb; co.u_end = ove;
                            co.v_beg = oub; co.v_end = oue;
                            co.flags ^= 2u; // flip u_suffix
                        } else {
                            co.u_beg = ovl - ove; co.u_end = ovl - ovb;
                            co.v_beg = oul - oue; co.v_end = oul - oub;
                        }
                    }
                    tl_dov[tid].push_back(co);
                }
            }
            res.hap_depth[u] = (float)(hap_cov_bp / (double)Lu);
            res.compat_depth[u] = (float)(compat_cov_bp / (double)Lu);
        }
    } // end omp parallel

    idx.clear();

    // Merge pairwise coalescent LLR votes symmetrically (Trio conflicts and binomial-tail divergences remain hard-rejected)
    std::vector<PairVote> all_votes;
    size_t tot_votes = 0, tot_dov = 0;
    for (int t = 0; t < n_threads; ++t) {
        tot_votes += tl_vote[t].size();
        tot_dov += tl_dov[t].size();
        res.n_cross_cut += tl_xcut[t];
        res.n_chim_cut += tl_chim[t];
    }
    all_votes.reserve(tot_votes);
    for (int t = 0; t < n_threads; ++t) {
        all_votes.insert(all_votes.end(), tl_vote[t].begin(), tl_vote[t].end());
        tl_vote[t].clear(); tl_vote[t].shrink_to_fit();
    }
    std::sort(all_votes.begin(), all_votes.end(), [](const PairVote& a, const PairVote& b) {
        if (a.lo != b.lo) return a.lo < b.lo;
        if (a.hi != b.hi) return a.hi < b.hi;
        if (a.hard_rej != b.hard_rej) return a.hard_rej < b.hard_rej;
        return a.llr < b.llr;
    });
    size_t wv = 0;
    for (size_t i = 0; i < all_votes.size(); ) {
        size_t j = i + 1;
        double lsum = (double)all_votes[i].llr;
        uint32_t nobs = all_votes[i].n_obs;
        uint8_t hrej = all_votes[i].hard_rej;
        while (j < all_votes.size() && all_votes[j].lo == all_votes[i].lo && all_votes[j].hi == all_votes[i].hi) {
            lsum += (double)all_votes[j].llr;
            nobs += all_votes[j].n_obs;
            hrej |= all_votes[j].hard_rej;
            ++j;
        }
        all_votes[wv++] = {
            all_votes[i].lo, all_votes[i].hi,
            (float)std::clamp(lsum, -60.0, 60.0),
            (uint8_t)std::min<uint32_t>(nobs, 255u),
            hrej
        };
        i = j;
    }
    all_votes.resize(wv);

    auto find_vote = [&](uint32_t lo, uint32_t hi) -> const PairVote* {
        size_t l = 0, r = all_votes.size();
        while (l < r) {
            size_t m = l + ((r - l) >> 1);
            if (all_votes[m].lo < lo || (all_votes[m].lo == lo && all_votes[m].hi < hi)) l = m + 1;
            else r = m;
        }
        if (l < all_votes.size() && all_votes[l].lo == lo && all_votes[l].hi == hi) return &all_votes[l];
        return nullptr;
    };
    auto is_pair_rejected = [](const PairVote* pv) -> bool {
        if (!pv) return false;
        if (pv->hard_rej) return true;
        return pv->llr < -3.0f * (float)std::max<uint8_t>(1, pv->n_obs);
    };

    // Resolve containment reciprocally after parallel pass
    for (int t = 0; t < n_threads; ++t) {
        for (const auto& [u, v] : tl_cont[t]) {
            if (res.is_chimeric[u] || res.is_chimeric[v]) continue;
            uint32_t lo = std::min(u, v), hi = std::max(u, v);
            if (is_pair_rejected(find_vote(lo, hi))) continue;
            res.is_contained[u] = 1;
        }
        tl_cont[t].clear(); tl_cont[t].shrink_to_fit();
    }

    // Filter dovetails and attach signed coalescent LLR (0.0 when 0 shared SNPs)
    res.dovetails.reserve(tot_dov / 2 + 1024);
    for (int t = 0; t < n_threads; ++t) {
        for (auto co : tl_dov[t]) {
            if (res.is_chimeric[co.u] || res.is_chimeric[co.v]) continue;
            if (res.is_contained[co.u] || res.is_contained[co.v]) continue;
            const PairVote* pv = find_vote(co.u, co.v);
            if (is_pair_rejected(pv)) continue;
            co.j_llr = pv ? pv->llr : 0.0f;
            res.dovetails.push_back(co);
        }
        tl_dov[t].clear(); tl_dov[t].shrink_to_fit();
    }
    // Retain repulsive couplings between non-contained, non-chimeric reads for global unitig Ising BP
    for (const auto& pv : all_votes) {
        if (!is_pair_rejected(&pv)) continue;
        if (res.is_chimeric[pv.lo] || res.is_chimeric[pv.hi]) continue;
        if (res.is_contained[pv.lo] || res.is_contained[pv.hi]) continue;
        res.repulsive_pairs.push_back({(int32_t)pv.lo, (int32_t)pv.hi, std::clamp(pv.llr, -30.0f, -3.0f)});
    }
    all_votes.clear(); all_votes.shrink_to_fit();

    // Deterministic total-order sort + dedup of surviving dovetails (B2-3)
    std::sort(res.dovetails.begin(), res.dovetails.end(), [](const CompactOvl& a, const CompactOvl& b) {
        if (a.u != b.u) return a.u < b.u;
        if (a.v != b.v) return a.v < b.v;
        if (a.flags != b.flags) return a.flags < b.flags;
        if (a.score != b.score) return a.score > b.score;
        if (a.u_beg != b.u_beg) return a.u_beg < b.u_beg;
        if (a.u_end != b.u_end) return a.u_end < b.u_end;
        if (a.v_beg != b.v_beg) return a.v_beg < b.v_beg;
        return a.v_end < b.v_end;
    });
    res.dovetails.erase(std::unique(res.dovetails.begin(), res.dovetails.end(), [](const CompactOvl& a, const CompactOvl& b) {
        return a.u == b.u && a.v == b.v && a.flags == b.flags;
    }), res.dovetails.end());
    res.dovetails.shrink_to_fit();

    uint64_t n_nc = 0;
    for (uint32_t u = 0; u < N; ++u) if (!res.is_contained[u] && !res.is_chimeric[u]) ++n_nc;
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[CARINA-EXT-OVL] Done in " << dt << "s | non_cont=" << n_nc
              << " dovetails=" << res.dovetails.size()
              << " cross_cut=" << res.n_cross_cut
              << " chim_cut=" << res.n_chim_cut
              << " emp_eps_post=" << res.emp_eps_post << "\n";
    return res;
}

} // namespace carina_ext
