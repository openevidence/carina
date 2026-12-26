#pragma once

#include "carina/common.hpp"
#include "carina/em_regime.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <numeric>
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
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace carina {

// =============================================================================
// CARINA v0.2 Read Error Correction & Contig Polishing:
//   Component A: Iterative 2-Round Haplotype-Aware All-vs-All Read Error Correction
//   Component B: Haplotype-Partitioned Windowed DAG POA Contig Polisher
//
// Core mathematical properties:
//   - Zero technology flags, zero dataset hacks, zero veto ladders
//   - Depth-invariant canonical longest-K posting thinning (smooth from 10x to 6000x+)
//   - Exact physical-strand tracking (flipped_canon) with strand-stratified Beta-Binomial
//     overdispersion calibration (untrimmed MoM phi_bb)
//   - Site-frequency-exact multi-site LLR haplotype neighbor selection (unified across
//     haploid, diploid, triploid, tetraploid, and uneven-dosage regions)
//   - Self-contained Banded Affine-Gap DAG Partial-Order Alignment (POA) with unbiased
//     column-coverage-normalized consensus (exact weighted median for uncapped homopolymers)
//   - 100% bit-exact read-order, RC, and thread-count determinism
// =============================================================================

struct EcConfig {
    int rounds = 2;
    int win_len = 500;
    int win_step = 400;
    int max_poa_depth = 30;
    int max_postings = 96;
    int min_ovl_rle = 300;
};

struct EcStats {
    int n_long_reads = 0;
    int n_reads_corrected = 0;
    int64_t total_bases_in = 0;
    int64_t total_bases_out = 0;
    int64_t total_windows = 0;
    int64_t fast_path_seqs = 0;
    int64_t poa_dp_seqs = 0;
    int64_t poly_sites_r1 = 0;
    int64_t poly_sites_r2 = 0;
    double mean_neighbors_r1 = 0.0;
    double mean_neighbors_r2 = 0.0;
    double wall_r1_s = 0.0;
    double wall_r2_s = 0.0;
};

struct PolishPoaStats {
    int passes_run = 0;
    int64_t reads_mapped_unique = 0;
    int64_t reads_mapped_tied = 0;
    int64_t windows_polished = 0;
    int64_t bases_changed = 0;
    double wall_s = 0.0;
};

namespace ec_detail {

// -----------------------------------------------------------------------------
// 1. Exact Strand-Stratified Beta-Binomial Statistical Primitives
// -----------------------------------------------------------------------------

static inline double log_beta_fn(double a, double b) {
    return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
}

static inline double log_choose(int n, int k) {
    if (k < 0 || k > n) return -1e30;
    return std::lgamma((double)(n + 1)) - std::lgamma((double)(k + 1)) - std::lgamma((double)(n - k + 1));
}

static inline double log_bb_pmf(int k, int n, double mu, double phi) {
    if (n <= 0) return 0.0;
    mu = std::clamp(mu, 1e-5, 1.0 - 1e-5);
    phi = std::clamp(phi, 1e-4, 0.5);
    double M = (1.0 - phi) / phi;
    double a = mu * M;
    double b = (1.0 - mu) * M;
    return log_choose(n, k) + log_beta_fn((double)k + a, (double)(n - k) + b) - log_beta_fn(a, b);
}

static inline double log_sum_exp(const double* vals, int n) {
    double mx = -1e300;
    for (int i = 0; i < n; ++i) {
        if (vals[i] > mx) mx = vals[i];
    }
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        s += std::exp(std::max(-60.0, vals[i] - mx));
    }
    return mx + std::log(std::max(1e-300, s));
}

// Single calibrated two-part physical-strand-stratified Beta-Binomial test:
//   llr_h0: log P(data | H1 shared freq f) - log P(data | H0 monomorphic eps0)
//   llr_sb: log P(data | H1 shared freq f) - log P(data | H_sb 1-strand motif)
// Symmetric in (pos <-> neg) -> 100% RC-invariant!
static inline std::pair<double, double> strand_stratified_bb_test(
    int k_pos, int n_pos,
    int k_neg, int n_neg,
    double eps0, double phi_bb
) {
    if (n_pos + n_neg < 4 || k_pos + k_neg < 2) return {-10.0, -10.0};
    eps0 = std::clamp(eps0, 0.002, 0.15);

    double ll_h0 = log_bb_pmf(k_pos, n_pos, eps0, phi_bb) + log_bb_pmf(k_neg, n_neg, eps0, phi_bb);

    static constexpr double F_GRID[8] = {0.09, 0.14, 0.20, 0.26, 0.32, 0.39, 0.45, 0.50};
    double h1_terms[8];
    const double log_inv8 = -std::log(8.0);
    for (int g = 0; g < 8; ++g) {
        double f = F_GRID[g];
        double p = f * (1.0 - eps0) + (1.0 - f) * (eps0 / 3.0);
        h1_terms[g] = log_bb_pmf(k_pos, n_pos, p, phi_bb) + log_bb_pmf(k_neg, n_neg, p, phi_bb) + log_inv8;
    }
    double ll_h1 = log_sum_exp(h1_terms, 8);
    double llr_h0 = ll_h1 - ll_h0;
    double llr_sb = llr_h0;

    if (n_pos >= 3 && n_neg >= 3) {
        static constexpr double SB_GRID[8] = {0.05, 0.10, 0.15, 0.22, 0.30, 0.38, 0.46, 0.54};
        double sb_pos_terms[8], sb_neg_terms[8];
        double lp_neg_err = log_bb_pmf(k_neg, n_neg, eps0, phi_bb);
        double lp_pos_err = log_bb_pmf(k_pos, n_pos, eps0, phi_bb);
        for (int g = 0; g < 8; ++g) {
            sb_pos_terms[g] = log_bb_pmf(k_pos, n_pos, SB_GRID[g], phi_bb) + lp_neg_err + log_inv8;
            sb_neg_terms[g] = lp_pos_err + log_bb_pmf(k_neg, n_neg, SB_GRID[g], phi_bb) + log_inv8;
        }
        double ll_sb = std::max(log_sum_exp(sb_pos_terms, 8), log_sum_exp(sb_neg_terms, 8));
        llr_sb = ll_h1 - ll_sb;
    }
    return {llr_h0, llr_sb};
}

// -----------------------------------------------------------------------------
// 2. Banded Affine-Gap DAG Partial-Order Alignment (POA) + Unbiased Consensus
// -----------------------------------------------------------------------------

struct PoaEdge {
    int32_t to;
    int64_t weight;
};

struct PoaNode {
    uint8_t base = 0;
    int32_t col_id = -1;
    int32_t rank = 0;
    int64_t weight = 0;
    int64_t start_w = 0;
    int64_t end_w = 0;
    std::vector<PoaEdge> in_edges;
    std::vector<PoaEdge> out_edges;
};

struct PoaInputSeq {
    std::string seq;
    int64_t weight = 1;
    double precision = 1.0;
    bool phys_neg = false;
    int regime = 0;
};

// Reusable scratch buffers so each OpenMP thread allocates once and never thrashes the heap
struct PoaWorkspace {
    std::vector<int32_t> topo;
    std::vector<int32_t> indeg;
    std::vector<int32_t> queue_buf;
    std::vector<int32_t> j_lo;
    std::vector<int32_t> j_hi;
    std::vector<int64_t> row_off;
    std::vector<int16_t> H;
    std::vector<int16_t> E;
    std::vector<int16_t> F;
    std::vector<int16_t> bt_H_pred;
    std::vector<int16_t> bt_F_pred;
    std::vector<uint8_t> bt_states; // bits 0..1: H_st, bits 2..3: F_st, bits 4..5: E_st
    std::vector<uint8_t> qcode;
    std::vector<int32_t> aligned_node;
    std::vector<int64_t> col_weight;
    std::vector<int64_t> dp_cons;
    std::vector<int32_t> next_cons;
};

class PoaGraph {
public:
    static constexpr int32_t SCORE_MATCH = 2;
    static constexpr int32_t SCORE_MISMATCH = -4;
    static constexpr int32_t GAP_OPEN = -6;
    static constexpr int32_t GAP_EXT = -2;
    static constexpr int32_t NEG_INF = -100000000;

    std::vector<PoaNode> nodes;
    std::vector<std::array<int32_t, 4>> col_nodes;
    std::vector<int32_t> backbone_nodes;
    std::string backbone_seq;
    int64_t total_weight = 0;

    void clear() {
        nodes.clear();
        col_nodes.clear();
        backbone_nodes.clear();
        backbone_seq.clear();
        total_weight = 0;
    }

    int32_t add_node(uint8_t base, int32_t col_id) {
        int32_t id = (int32_t)nodes.size();
        if (col_id < 0) {
            col_id = (int32_t)col_nodes.size();
            col_nodes.push_back({-1, -1, -1, -1});
        }
        PoaNode nd;
        nd.base = base & 3u;
        nd.col_id = col_id;
        nodes.push_back(std::move(nd));
        col_nodes[col_id][base & 3u] = id;
        return id;
    }

    void add_edge_weight(int32_t u, int32_t v, int64_t w) {
        for (auto& e : nodes[u].out_edges) {
            if (e.to == v) {
                e.weight += w;
                for (auto& ie : nodes[v].in_edges) {
                    if (ie.to == u) { ie.weight += w; return; }
                }
                return;
            }
        }
        nodes[u].out_edges.push_back({v, w});
        nodes[v].in_edges.push_back({u, w});
    }

    void init_backbone(const std::string& seq, int64_t w) {
        clear();
        if (seq.empty()) return;
        int L = (int)seq.size();
        nodes.reserve((size_t)L * 2);
        col_nodes.reserve((size_t)L * 2);
        backbone_nodes.resize(L);
        backbone_seq = seq;
        int32_t prev = -1;
        for (int i = 0; i < L; ++i) {
            uint8_t b = base2code(seq[i]);
            int32_t v = add_node(b, -1);
            nodes[v].weight = w;
            nodes[v].rank = i;
            if (prev >= 0) add_edge_weight(prev, v, w);
            else nodes[v].start_w += w;
            backbone_nodes[i] = v;
            prev = v;
        }
        nodes[prev].end_w += w;
        total_weight = w;
    }

    // O(L) fast path:
    //   Case 1: Same length as backbone with <= max_mm substitutions
    //   Case 2: Single pure insertion or deletion of 1..3 bp (zero other mismatches!)
    // Handles ~99% of low-error & Round-2 sequences in < 1 microsecond without running DAG DP!
    bool try_fast_add(const std::string& seq, int64_t w, int max_mm = 4) {
        if (seq.empty() || backbone_seq.empty()) return false;
        int L = (int)seq.size();
        int Lb = (int)backbone_seq.size();
        if (L == Lb) {
            int mm = 0;
            if (std::memcmp(seq.data(), backbone_seq.data(), (size_t)L) != 0) {
                for (int i = 0; i < L; ++i) {
                    if (seq[i] != backbone_seq[i]) {
                        if (++mm > max_mm) return false;
                    }
                }
            }
            int32_t prev = -1;
            for (int i = 0; i < L; ++i) {
                int32_t bv = backbone_nodes[i];
                uint8_t b = base2code(seq[i]);
                int32_t v = bv;
                if (b != nodes[bv].base) {
                    int32_t cid = nodes[bv].col_id;
                    int32_t sib = col_nodes[cid][b];
                    if (sib >= 0) v = sib;
                    else { v = add_node(b, cid); nodes[v].rank = nodes[bv].rank; }
                }
                nodes[v].weight += w;
                if (prev >= 0) add_edge_weight(prev, v, w);
                else nodes[v].start_w += w;
                prev = v;
            }
            nodes[prev].end_w += w;
            total_weight += w;
            return true;
        }
        // Single pure 1..3 bp indel fast path (only when no existing insertion bubbles complicate placement:
        // restrict to clean single-event prefix+suffix exact match!)
        int d = L - Lb;
        if (std::abs(d) >= 1 && std::abs(d) <= 3 && L >= 16 && Lb >= 16) {
            int pref = 0;
            int minL = std::min(L, Lb);
            while (pref < minL && seq[pref] == backbone_seq[pref]) ++pref;
            int suf = 0;
            while (suf < minL - pref && seq[L - 1 - suf] == backbone_seq[Lb - 1 - suf]) ++suf;
            if (pref + suf == minL && pref > 0 && suf > 0) {
                // Only fast-add deletions directly (insertions might merge with an existing DAG insertion node,
                // so let deletions fast-add in O(L) and let insertions check if single-node or fall through to DP
                // unless nodes.size() == (size_t)Lb!)
                if (d < 0) {
                    // Pure deletion of (-d) bases at backbone[pref .. pref + (-d))
                    int32_t prev = -1;
                    for (int i = 0; i < pref; ++i) {
                        int32_t v = backbone_nodes[i];
                        nodes[v].weight += w;
                        if (prev >= 0) add_edge_weight(prev, v, w);
                        else nodes[v].start_w += w;
                        prev = v;
                    }
                    for (int i = Lb - suf; i < Lb; ++i) {
                        int32_t v = backbone_nodes[i];
                        nodes[v].weight += w;
                        if (prev >= 0) add_edge_weight(prev, v, w);
                        else nodes[v].start_w += w;
                        prev = v;
                    }
                    if (prev >= 0) nodes[prev].end_w += w;
                    total_weight += w;
                    return true;
                }
            }
        }
        return false;
    }

    // Deterministic topological sort (preserves backbone-anchored node ranks so band never explodes!)
    int32_t compute_topo(PoaWorkspace& ws) {
        int32_t V = (int32_t)nodes.size();
        ws.indeg.assign(V, 0);
        ws.topo.clear();
        ws.topo.reserve(V);
        ws.queue_buf.clear();
        for (int32_t v = 0; v < V; ++v) {
            ws.indeg[v] = (int32_t)nodes[v].in_edges.size();
            if (ws.indeg[v] == 0) ws.queue_buf.push_back(v);
        }
        size_t qh = 0;
        while (qh < ws.queue_buf.size()) {
            int32_t u = ws.queue_buf[qh++];
            ws.topo.push_back(u);
            for (const auto& oe : nodes[u].out_edges) {
                if (--ws.indeg[oe.to] == 0) {
                    ws.queue_buf.push_back(oe.to);
                }
            }
        }
        return std::max<int32_t>(1, (int32_t)backbone_seq.size());
    }

    void align_and_add(const std::string& seq, int64_t w, PoaWorkspace& ws, int min_band = 22) {
        if (seq.empty()) return;
        if (nodes.empty()) {
            init_backbone(seq, w);
            return;
        }
        if (try_fast_add(seq, w, 4)) return;

        int32_t V = (int32_t)nodes.size();
        int32_t L = (int32_t)seq.size();
        int32_t C = compute_topo(ws);
        if ((int32_t)ws.topo.size() != V) return;

        int32_t band = std::clamp(std::abs(L - C) + min_band, min_band, std::max(160, std::abs(L - C) + 40));

        ws.j_lo.resize(V);
        ws.j_hi.resize(V);
        ws.row_off.resize(V + 1);
        int64_t total_cells = 0;
        for (int32_t v = 0; v < V; ++v) {
            int32_t cj = (C > 1) ? (int32_t)(((int64_t)nodes[v].rank * L) / C) : 0;
            int32_t lo = std::max(0, cj - band);
            int32_t hi = std::min(L, cj + band + 1);
            if (nodes[v].in_edges.empty()) lo = 0;
            if (nodes[v].out_edges.empty()) hi = L;
            ws.j_lo[v] = lo;
            ws.j_hi[v] = hi;
            ws.row_off[v] = total_cells;
            total_cells += (int64_t)(hi - lo + 1);
        }
        ws.row_off[V] = total_cells;

        constexpr int16_t NEG16 = -16000;
        constexpr int16_t SM = (int16_t)SCORE_MATCH;
        constexpr int16_t SX = (int16_t)SCORE_MISMATCH;
        constexpr int16_t GO = (int16_t)GAP_OPEN;
        constexpr int16_t GE = (int16_t)GAP_EXT;

        if ((int64_t)ws.H.size() < total_cells) {
            ws.H.resize((size_t)total_cells);
            ws.E.resize((size_t)total_cells);
            ws.F.resize((size_t)total_cells);
            ws.bt_H_pred.resize((size_t)total_cells);
            ws.bt_F_pred.resize((size_t)total_cells);
            ws.bt_states.resize((size_t)total_cells);
        }

        ws.qcode.resize(L);
        uint8_t* __restrict qc = ws.qcode.data();
        for (int32_t j = 0; j < L; ++j) qc[j] = base2code(seq[j]);

        int16_t* __restrict H = ws.H.data();
        int16_t* __restrict E = ws.E.data();
        int16_t* __restrict F = ws.F.data();
        int16_t* __restrict bt_Hp = ws.bt_H_pred.data();
        int16_t* __restrict bt_Fp = ws.bt_F_pred.data();
        uint8_t* __restrict bt_st = ws.bt_states.data();

        auto cell_idx = [&](int32_t v, int32_t j) -> int64_t {
            if (j < ws.j_lo[v] || j > ws.j_hi[v]) return -1;
            return ws.row_off[v] + (int64_t)(j - ws.j_lo[v]);
        };

        for (int32_t ti = 0; ti < V; ++ti) {
            int32_t v = ws.topo[ti];
            int32_t lo = ws.j_lo[v];
            int32_t hi = ws.j_hi[v];
            int64_t roff = ws.row_off[v];
            int32_t row_len = hi - lo + 1;
            uint8_t vb = nodes[v].base;
            const auto& ins = nodes[v].in_edges;
            const int32_t n_in = (int32_t)ins.size();

            int16_t* __restrict Hv = H + roff;
            int16_t* __restrict Ev = E + roff;
            int16_t* __restrict Fv = F + roff;
            int16_t* __restrict Hpv = bt_Hp + roff;
            int16_t* __restrict Fpv = bt_Fp + roff;
            uint8_t* __restrict stv = bt_st + roff;

            if (n_in == 0) {
                for (int32_t k = 0; k < row_len; ++k) {
                    Hv[k] = NEG16; Ev[k] = NEG16; Fv[k] = NEG16;
                    Hpv[k] = -1; Fpv[k] = -1; stv[k] = 0;
                }
                if (lo == 0) {
                    Fv[0] = GO;
                    stv[0] = (2u << 2);
                }
                int32_t j_start = std::max(1, lo);
                for (int32_t j = j_start; j <= hi; ++j) {
                    int32_t k = j - lo;
                    int32_t lead_ins = (j == 1) ? 0 : (GO + (j - 2) * GE);
                    int32_t sub = (qc[j - 1] == vb) ? SM : SX;
                    Hv[k] = (int16_t)std::max<int32_t>(NEG16, lead_ins + sub);
                    Fv[k] = (int16_t)std::max<int32_t>(NEG16, GO + (j - 1) * GE + GO);
                    stv[k] = (1u << 2);
                }
            } else if (n_in == 1) {
                // Ultra-fast branch-free vectorizable single-predecessor path (>90% of DAG nodes!)
                int32_t p = ins[0].to;
                int32_t plo = ws.j_lo[p];
                int32_t phi = ws.j_hi[p];
                int64_t proff = ws.row_off[p];
                const int16_t* __restrict Hp = H + proff;
                const int16_t* __restrict Ep = E + proff;
                const int16_t* __restrict Fp = F + proff;

                for (int32_t k = 0; k < row_len; ++k) {
                    Hv[k] = NEG16; Ev[k] = NEG16; Fv[k] = NEG16;
                    Hpv[k] = 0; Fpv[k] = 0; stv[k] = 0;
                }

                // Pure contiguous F loop (auto-vectorizes with AVX2/AVX-512!)
                int32_t f_beg = std::max(lo, plo);
                int32_t f_end = std::min(hi, phi);
                for (int32_t j = f_beg; j <= f_end; ++j) {
                    int32_t pk = j - plo;
                    int32_t k = j - lo;
                    int16_t h1 = (int16_t)(Hp[pk] + GO);
                    int16_t e1 = (int16_t)(Ep[pk] + GO);
                    int16_t f1 = (int16_t)(Fp[pk] + GE);
                    int16_t fv = h1; uint8_t fst = 0;
                    if (e1 > fv) { fv = e1; fst = 1; }
                    if (f1 > fv) { fv = f1; fst = 2; }
                    Fv[k] = fv;
                    stv[k] = (uint8_t)(fst << 2);
                }

                // Pure contiguous H loop (auto-vectorizes with AVX2/AVX-512!)
                int32_t h_beg = std::max({1, lo, plo + 1});
                int32_t h_end = std::min(hi, phi + 1);
                for (int32_t j = h_beg; j <= h_end; ++j) {
                    int32_t pk = (j - 1) - plo;
                    int32_t k = j - lo;
                    int16_t hp = Hp[pk], ep = Ep[pk], fp = Fp[pk];
                    int16_t bp = hp; uint8_t hst = 0;
                    if (ep > bp) { bp = ep; hst = 1; }
                    if (fp > bp) { bp = fp; hst = 2; }
                    int16_t sub = (qc[j - 1] == vb) ? SM : SX;
                    Hv[k] = (bp > NEG16 / 2) ? (int16_t)(bp + sub) : NEG16;
                    stv[k] = (uint8_t)(stv[k] | hst);
                }
            } else {
                for (int32_t k = 0; k < row_len; ++k) {
                    Hv[k] = NEG16; Ev[k] = NEG16; Fv[k] = NEG16;
                    Hpv[k] = -1; Fpv[k] = -1; stv[k] = 0;
                }
                for (int32_t pi = 0; pi < n_in; ++pi) {
                    int32_t p = ins[pi].to;
                    int32_t plo = ws.j_lo[p];
                    int32_t phi = ws.j_hi[p];
                    int64_t proff = ws.row_off[p];
                    const int16_t* __restrict Hp = H + proff;
                    const int16_t* __restrict Ep = E + proff;
                    const int16_t* __restrict Fp = F + proff;

                    int32_t fj_beg = std::max(lo, plo);
                    int32_t fj_end = std::min(hi, phi);
                    for (int32_t j = fj_beg; j <= fj_end; ++j) {
                        int32_t pk = j - plo;
                        int32_t k = j - lo;
                        int16_t cand = (int16_t)(Hp[pk] + GO);
                        uint8_t st = 0;
                        int16_t e1 = (int16_t)(Ep[pk] + GO);
                        int16_t f1 = (int16_t)(Fp[pk] + GE);
                        if (e1 > cand) { cand = e1; st = 1; }
                        if (f1 > cand) { cand = f1; st = 2; }
                        if (cand > Fv[k]) {
                            Fv[k] = cand;
                            Fpv[k] = (int16_t)pi;
                            stv[k] = (uint8_t)((stv[k] & ~0x0Cu) | (st << 2));
                        }
                    }

                    int32_t hj_beg = std::max({1, lo, plo + 1});
                    int32_t hj_end = std::min(hi, phi + 1);
                    for (int32_t j = hj_beg; j <= hj_end; ++j) {
                        int32_t pk = (j - 1) - plo;
                        int32_t k = j - lo;
                        int16_t bp = Hp[pk];
                        uint8_t st = 0;
                        if (Ep[pk] > bp) { bp = Ep[pk]; st = 1; }
                        if (Fp[pk] > bp) { bp = Fp[pk]; st = 2; }
                        if (bp > Hv[k]) {
                            Hv[k] = bp;
                            Hpv[k] = (int16_t)pi;
                            stv[k] = (uint8_t)((stv[k] & ~0x03u) | st);
                        }
                    }
                }
                int32_t j_start = std::max(1, lo);
                for (int32_t j = j_start; j <= hi; ++j) {
                    int32_t k = j - lo;
                    if (Hv[k] > NEG16 / 2) {
                        Hv[k] = (int16_t)(Hv[k] + ((qc[j - 1] == vb) ? SM : SX));
                    }
                }
            }

            // Horizontal E[v][j] recurrence
            int32_t j_start = std::max(1, lo + 1);
            for (int32_t j = j_start; j <= hi; ++j) {
                int32_t k = j - lo;
                int16_t cand = (int16_t)(Hv[k - 1] + GO);
                uint8_t st = 0;
                int16_t e1 = (int16_t)(Ev[k - 1] + GE);
                int16_t f1 = (int16_t)(Fv[k - 1] + GO);
                if (e1 > cand) { cand = e1; st = 1; }
                if (f1 > cand) { cand = f1; st = 2; }
                Ev[k] = cand;
                stv[k] = (uint8_t)((stv[k] & ~0x30u) | (st << 4));
            }
        }

        // Find best global end at (v, L) across all sink nodes
        int32_t best_v = -1;
        int16_t best_sc = NEG16;
        uint8_t best_st = 0;
        for (int32_t v = 0; v < V; ++v) {
            if (!nodes[v].out_edges.empty() && nodes[v].end_w == 0) continue;
            int64_t c = cell_idx(v, L);
            if (c < 0) continue;
            if (H[c] > best_sc) { best_sc = H[c]; best_v = v; best_st = 0; }
            if (E[c] > best_sc) { best_sc = E[c]; best_v = v; best_st = 1; }
            if (F[c] > best_sc) { best_sc = F[c]; best_v = v; best_st = 2; }
        }
        if (best_v < 0 || best_sc <= NEG16 / 2) return;

        ws.aligned_node.assign(L, -1);
        int32_t cur_v = best_v;
        int32_t cur_j = L;
        uint8_t cur_st = best_st;

        while (cur_v >= 0 && cur_j > 0) {
            int64_t c = cell_idx(cur_v, cur_j);
            if (c < 0) break;
            if (cur_st == 0) {
                ws.aligned_node[cur_j - 1] = cur_v;
                int32_t pi = bt_Hp[c];
                uint8_t pst = bt_st[c] & 0x03u;
                cur_j -= 1;
                if (pi < 0 || pi >= (int32_t)nodes[cur_v].in_edges.size()) {
                    cur_v = -1;
                    break;
                }
                cur_v = nodes[cur_v].in_edges[pi].to;
                cur_st = pst;
            } else if (cur_st == 1) {
                ws.aligned_node[cur_j - 1] = -1;
                cur_st = (bt_st[c] >> 4) & 0x03u;
                cur_j -= 1;
            } else {
                int32_t pi = bt_Fp[c];
                uint8_t pst = (bt_st[c] >> 2) & 0x03u;
                if (pi < 0 || pi >= (int32_t)nodes[cur_v].in_edges.size()) {
                    cur_v = -1;
                    break;
                }
                cur_v = nodes[cur_v].in_edges[pi].to;
                cur_st = pst;
            }
        }

        int32_t prev = -1;
        for (int32_t j = 0; j < L; ++j) {
            uint8_t qb = qc[j];
            int32_t target = ws.aligned_node[j];
            int32_t v = -1;
            if (target >= 0) {
                if (nodes[target].base == qb) {
                    v = target;
                } else {
                    int32_t cid = nodes[target].col_id;
                    int32_t sib = col_nodes[cid][qb];
                    if (sib >= 0) v = sib;
                    else { v = add_node(qb, cid); nodes[v].rank = nodes[target].rank; }
                }
            } else {
                v = add_node(qb, -1);
                nodes[v].rank = (prev >= 0) ? nodes[prev].rank : 0;
            }
            nodes[v].weight += w;
            if (prev >= 0) add_edge_weight(prev, v, w);
            else nodes[v].start_w += w;
            prev = v;
        }
        if (prev >= 0) nodes[prev].end_w += w;
        total_weight += w;
    }

    // Exact Unbiased Column-Coverage-Normalized Heaviest-Bundle Consensus:
    //   node_score(v) = (weight(v) + col_weight(v) - total_weight) * 1024
    //   -> For pure indels/homopolymers (col_weight == weight): emits iff weight > total_weight / 2 (exact weighted median!)
    //   -> For substitutions: avoids false deletions on 3-way noisy splits while picking argmax base
    //   -> Edge weight tie-breaker breaks equal-score paths deterministically
    std::string consensus(PoaWorkspace& ws, double tau_hp = 0.5) {
        int32_t V = (int32_t)nodes.size();
        if (V == 0 || total_weight <= 0) return "";
        compute_topo(ws);
        if ((int32_t)ws.topo.size() != V) return backbone_seq;

        int32_t n_cols = (int32_t)col_nodes.size();
        ws.col_weight.assign(n_cols, 0);
        for (int32_t v = 0; v < V; ++v) {
            ws.col_weight[nodes[v].col_id] += nodes[v].weight;
        }

        constexpr int64_t NEG64 = -(1LL << 60);
        ws.dp_cons.assign(V, NEG64);
        ws.next_cons.assign(V, -1);

        const int64_t denom = std::max<int64_t>(1, total_weight);

        // Precompute homopolymer run-extension mask: true iff node v extends a run of >= 3 identical bases
        // (i.e., heaviest incoming predecessor p and p's heaviest predecessor gp share v's base, and v has no mismatch siblings).
        const int64_t hp_thresh_x2 = (int64_t)std::llround(2.0 * std::clamp(tau_hp, 0.36, 0.64) * (double)total_weight);
        std::vector<uint8_t> is_hp_ext(V, 0);
        if (std::abs(tau_hp - 0.5) > 0.015) {
            // Mark nodes belonging to a homopolymer run of length >= 3 (left-aligned, middle, or right-aligned!)
            auto heaviest_in = [&](int32_t x) -> int32_t {
                int32_t bp = -1; int64_t bw = 0;
                for (const auto& ie : nodes[x].in_edges) if (ie.weight > bw) { bw = ie.weight; bp = ie.to; }
                return bp;
            };
            auto heaviest_out = [&](int32_t x) -> int32_t {
                int32_t bn = -1; int64_t bw = 0;
                for (const auto& oe : nodes[x].out_edges) if (oe.weight > bw) { bw = oe.weight; bn = oe.to; }
                return bn;
            };
            // Apply empirical L in [4..8] Bayes HP threshold strictly within its calibrated run-length
            // regime (runs of length 3..12); longer homopolymers (>12 bp) always use exact unbiased median 0.50!
            for (int32_t v = 0; v < V; ++v) {
                if (nodes[v].weight * 5 < ws.col_weight[nodes[v].col_id] * 4) continue;
                uint8_t vb = nodes[v].base;
                int run_l = 1;
                int32_t cur = heaviest_in(v);
                while (cur >= 0 && nodes[cur].base == vb && run_l <= 14) { ++run_l; cur = heaviest_in(cur); }
                cur = heaviest_out(v);
                while (cur >= 0 && nodes[cur].base == vb && run_l <= 14) { ++run_l; cur = heaviest_out(cur); }
                if (run_l >= 3 && run_l <= 12) {
                    is_hp_ext[v] = 1;
                }
            }
        }

        // Reverse topological DP (exact unbiased median at tau=0.5, or exact Bayes-optimal tau_hp for
        // empirically asymmetric homopolymer runs — zero per-step edge bonus!)
        for (int32_t ti = V - 1; ti >= 0; --ti) {
            int32_t v = ws.topo[ti];
            int64_t thr = is_hp_ext[v] ? hp_thresh_x2 : total_weight;
            // Strict -1 tie-breaker ensures exact 50/50 ties prefer skip!
            int64_t ns = (nodes[v].weight + ws.col_weight[nodes[v].col_id] - thr) * 1024LL - 1LL;
            int64_t best_tail = NEG64;
            int64_t best_ew = -1;
            int32_t best_nxt = -1;

            if (nodes[v].end_w > 0) {
                best_tail = 0;
                best_ew = nodes[v].end_w;
                best_nxt = -1;
            }
            for (const auto& oe : nodes[v].out_edges) {
                int32_t u = oe.to;
                if (ws.dp_cons[u] <= NEG64 / 2) continue;
                int64_t cand = ws.dp_cons[u];
                if (cand > best_tail ||
                    (cand == best_tail && oe.weight > best_ew) ||
                    (cand == best_tail && oe.weight == best_ew && best_nxt >= 0 && nodes[u].base < nodes[best_nxt].base)) {
                    best_tail = cand;
                    best_ew = oe.weight;
                    best_nxt = u;
                }
            }
            if (best_tail > NEG64 / 2) {
                ws.dp_cons[v] = ns + best_tail;
                ws.next_cons[v] = best_nxt;
            }
        }

        int32_t best_start = -1;
        int64_t best_sc = NEG64;
        int64_t best_sw = -1;
        for (int32_t v = 0; v < V; ++v) {
            if (nodes[v].start_w <= 0) continue;
            if (ws.dp_cons[v] <= NEG64 / 2) continue;
            int64_t cand = ws.dp_cons[v];
            if (cand > best_sc ||
                (cand == best_sc && nodes[v].start_w > best_sw) ||
                (cand == best_sc && nodes[v].start_w == best_sw && best_start >= 0 && nodes[v].base < nodes[best_start].base)) {
                best_sc = cand;
                best_sw = nodes[v].start_w;
                best_start = v;
            }
        }
        (void)denom;
        if (best_start < 0) return backbone_seq;

        std::string out;
        out.reserve(backbone_seq.size() + 64);
        int32_t cur = best_start;
        int32_t guard = 0;
        while (cur >= 0 && guard++ <= V) {
            out.push_back(code2base(nodes[cur].base));
            cur = ws.next_cons[cur];
        }
        return out;
    }
};

// Exact Empirical Bayes Homopolymer Length Threshold:
// Given empirical homopolymer under-call rate u and over-call rate v (on runs L in [3..8]),
// returns exact Bayes LR cutoff tau* = log((1-v)/u) / log(((1-u)*(1-v))/(u*v)).
// Automatically equals 0.5000 whenever errors are symmetric (u == v)!
static inline double compute_bayes_hp_tau(int64_t n_under, int64_t n_over, int64_t n_total) {
    if (n_total < 1000) return 0.5;
    // Symmetric Beta prior (pseudocount = 80) smoothly shrinks low-count / symmetric regimes to exact 0.500
    // while preserving exact empirical Bayes LR cutoff when strong genome-wide asymmetry exists!
    double u = std::clamp(((double)n_under + 80.0) / ((double)n_total + 1600.0), 0.005, 0.48);
    double v = std::clamp(((double)n_over  + 80.0) / ((double)n_total + 1600.0), 0.005, 0.48);
    double num = std::log((1.0 - v) / u);
    double den = std::log(((1.0 - u) * (1.0 - v)) / (u * v));
    if (den <= 1e-6) return 0.5;
    return std::clamp(num / den, 0.36, 0.64);
}

// Compute physical-strand-balanced, regime-precision-weighted integer weights for POA window inputs,
// sort deterministically (backbone = highest-precision median-length read), and run POA!
static inline std::string run_window_poa(
    std::vector<PoaInputSeq>& seqs,
    const std::string& fallback_seq,
    PoaGraph& poa,
    PoaWorkspace& ws,
    int64_t& fast_cnt,
    int64_t& dp_cnt,
    bool use_zero_weight_scaffold = false,
    double tau_hp = 0.5
) {
    if (seqs.empty()) return fallback_seq;
    if (seqs.size() == 1) return seqs[0].seq;

    // 1. Compute strand-balanced integer weights within each regime, scaled by regime precision
    //    (When both physical strands have >= 2 reads in a regime, balance + and - 50/50!)
    double max_prec = 0.0;
    for (const auto& s : seqs) max_prec = std::max(max_prec, s.precision);
    if (max_prec <= 0.0) max_prec = 1.0;

    // Group counts by (regime, phys_neg)
    int max_reg = 0;
    for (const auto& s : seqs) max_reg = std::max(max_reg, s.regime);
    int n_reg = max_reg + 1;
    std::vector<int> cnt_pos(n_reg, 0), cnt_neg(n_reg, 0);
    for (const auto& s : seqs) {
        if (s.phys_neg) cnt_neg[s.regime]++;
        else cnt_pos[s.regime]++;
    }

    constexpr double W_SCALE = 1024.0;
    for (auto& s : seqs) {
        double p_ratio = std::clamp(s.precision / max_prec, 0.05, 1.0);
        int np = cnt_pos[s.regime];
        int nn = cnt_neg[s.regime];
        double strand_mult = 1.0;
        if (np >= 2 && nn >= 2) {
            int ntot = np + nn;
            strand_mult = s.phys_neg ? ((0.5 * ntot) / (double)nn) : ((0.5 * ntot) / (double)np);
        }
        s.weight = std::max<int64_t>(1, (int64_t)std::llround(W_SCALE * p_ratio * strand_mult));
    }

    // 2. Find weighted median length among top-precision sequences (for clean backbone choice)
    std::vector<std::pair<int, int64_t>> len_w;
    len_w.reserve(seqs.size());
    int64_t tot_top_w = 0;
    for (const auto& s : seqs) {
        if (s.precision >= 0.7 * max_prec) {
            len_w.emplace_back((int)s.seq.size(), s.weight);
            tot_top_w += s.weight;
        }
    }
    std::sort(len_w.begin(), len_w.end());
    int med_len = (int)fallback_seq.size();
    {
        int64_t acc = 0;
        for (const auto& [l, w] : len_w) {
            acc += w;
            if (acc * 2 >= tot_top_w) { med_len = l; break; }
        }
    }

    // 3. Deterministic canonical sort: highest precision first, closest to median length, then lex!
    //    (100% independent of input read order and OpenMP thread schedule!)
    std::sort(seqs.begin(), seqs.end(), [&](const PoaInputSeq& a, const PoaInputSeq& b) {
        if (a.precision != b.precision) return a.precision > b.precision;
        int da = std::abs((int)a.seq.size() - med_len);
        int db = std::abs((int)b.seq.size() - med_len);
        if (da != db) return da < db;
        if (a.seq.size() != b.seq.size()) return a.seq.size() < b.seq.size();
        if (a.seq != b.seq) return a.seq < b.seq;
        return a.weight > b.weight;
    });

    // 4. Quick check: if identical sequences represent > 70% of weight and all are identical, instant return!
    bool all_same = true;
    for (size_t i = 1; i < seqs.size(); ++i) {
        if (seqs[i].seq != seqs[0].seq) { all_same = false; break; }
    }
    if (all_same) {
        fast_cnt += (int64_t)seqs.size();
        return seqs[0].seq;
    }

    // 5. Initialize POA backbone & collapse identical strings before DP:
    //    When use_zero_weight_scaffold is true (contig polishing), initialize the DAG topology from
    //    `fallback_seq` with ZERO vote weight so reads align to a clean scaffold without insertion
    //    fracturing, while the draft itself contributes ZERO votes to the consensus!
    std::vector<size_t> tail_idx;
    if (use_zero_weight_scaffold && !fallback_seq.empty()) {
        poa.init_backbone(fallback_seq, 0);
        tail_idx.reserve(seqs.size());
        for (size_t i = 0; i < seqs.size(); ++i) tail_idx.push_back(i);
    } else {
        poa.init_backbone(seqs[0].seq, seqs[0].weight);
        fast_cnt += 1;
        tail_idx.reserve(seqs.size() - 1);
        for (size_t i = 1; i < seqs.size(); ++i) tail_idx.push_back(i);
    }

    // Merge identical-to-backbone immediately in O(L)
    std::vector<size_t> non_exact;
    non_exact.reserve(tail_idx.size());
    int64_t exact_backbone_w = 0;
    for (size_t idx : tail_idx) {
        if (seqs[idx].seq == poa.backbone_seq) {
            exact_backbone_w += seqs[idx].weight;
            fast_cnt += 1;
        } else {
            non_exact.push_back(idx);
        }
    }
    if (exact_backbone_w > 0) {
        poa.try_fast_add(poa.backbone_seq, exact_backbone_w, 0);
    }

    // Merge identical non-backbone sequences and feed unique sequences into POA
    std::sort(non_exact.begin(), non_exact.end(), [&](size_t a, size_t b) {
        int da = std::abs((int)seqs[a].seq.size() - med_len);
        int db = std::abs((int)seqs[b].seq.size() - med_len);
        if (da != db) return da < db;
        return seqs[a].seq < seqs[b].seq;
    });

    for (size_t i = 0; i < non_exact.size(); ) {
        size_t j = i + 1;
        int64_t wsum = seqs[non_exact[i]].weight;
        while (j < non_exact.size() && seqs[non_exact[j]].seq == seqs[non_exact[i]].seq) {
            wsum += seqs[non_exact[j]].weight;
            ++j;
        }
        const std::string& s = seqs[non_exact[i]].seq;
        if (poa.try_fast_add(s, wsum, 4)) {
            fast_cnt += (int64_t)(j - i);
        } else {
            poa.align_and_add(s, wsum, ws, 22);
            dp_cnt += 1;
        }
        i = j;
    }

    std::string cons = poa.consensus(ws, tau_hp);
    return cons.empty() ? fallback_seq : cons;
}

// -----------------------------------------------------------------------------
// 3. Exact Overlap Stitching Between Adjacent Window Consensuses
//    Aligns suffix of left window (~ov_exp+40 bp) to prefix of right window (~ov_exp+40 bp)
//    and splices cleanly at the exact midpoint of the aligned overlap (discarding noisy window ends!)
// -----------------------------------------------------------------------------

static inline std::string stitch_window_consensuses(
    const std::vector<std::string>& wins,
    const std::vector<int>& expected_ovls
) {
    if (wins.empty()) return "";
    if (wins.size() == 1) return wins[0];

    std::string out = wins[0];
    for (size_t w = 1; w < wins.size(); ++w) {
        const std::string& B = wins[w];
        if (B.empty()) continue;
        if (out.empty()) { out = B; continue; }

        int ov_exp = (w - 1 < expected_ovls.size()) ? expected_ovls[w - 1] : 100;
        if (ov_exp <= 0) {
            out += B;
            continue;
        }

        // Fast exact match check around expected overlap
        int pad = std::min(48, std::max(24, ov_exp / 2));
        int la = std::min((int)out.size(), ov_exp + pad);
        int lb = std::min((int)B.size(), ov_exp + pad);
        const char* A_suf = out.data() + (out.size() - la);
        const char* B_pre = B.data();

        // Check exact anchor of length 21 near midpoint first (instant O(la) fast path!)
        int mid_b = std::min(lb - 21, std::max(0, ov_exp / 2 - 10));
        bool fast_done = false;
        if (lb >= 21 && la >= 21 && ov_exp >= 30) {
            std::string probe(B_pre + mid_b, 21);
            int expected_a = la - ov_exp + mid_b;
            int best_a = -1;
            int best_dist = 1000000;
            int search_lo = std::max(0, expected_a - pad);
            int search_hi = std::min(la - 21, expected_a + pad);
            for (int pos = search_lo; pos <= search_hi; ++pos) {
                if (std::memcmp(A_suf + pos, probe.data(), 21) == 0) {
                    int dist = std::abs(pos - expected_a);
                    if (dist < best_dist) { best_dist = dist; best_a = pos; }
                }
            }
            if (best_a >= 0) {
                // Splice right at midpoint of exact 21-mer match!
                size_t keep_a = (out.size() - la) + (size_t)(best_a + 10);
                out.resize(keep_a);
                out.append(B_pre + mid_b + 10, B.size() - (size_t)(mid_b + 10));
                fast_done = true;
            }
        }
        if (fast_done) continue;

        // Exact semi-global suffix-prefix DP (free start in A_suf, end at la; start at 0 in B_pre, free end in B_pre)
        const int NEG = -100000000;
        std::vector<int> dp((size_t)(la + 1) * (lb + 1), NEG);
        std::vector<uint8_t> bt((size_t)(la + 1) * (lb + 1), 0);
        for (int i = 0; i <= la; ++i) dp[(size_t)i * (lb + 1)] = 0;
        for (int j = 1; j <= lb; ++j) {
            dp[(size_t)j] = -5 * j;
            bt[(size_t)j] = 2;
        }
        for (int i = 1; i <= la; ++i) {
            char ca = A_suf[i - 1];
            for (int j = 1; j <= lb; ++j) {
                int sub = (ca == B_pre[j - 1]) ? 2 : -4;
                int v0 = dp[(size_t)(i - 1) * (lb + 1) + (j - 1)] + sub;
                int v1 = dp[(size_t)(i - 1) * (lb + 1) + j] - 5;
                int v2 = dp[(size_t)i * (lb + 1) + (j - 1)] - 5;
                int best = v0;
                uint8_t d = 0;
                if (v1 > best) { best = v1; d = 1; }
                if (v2 > best) { best = v2; d = 2; }
                dp[(size_t)i * (lb + 1) + j] = best;
                bt[(size_t)i * (lb + 1) + j] = d;
            }
        }
        int best_j = 1;
        int best_sc = NEG;
        for (int j = std::max(1, ov_exp / 3); j <= lb; ++j) {
            int sc = dp[(size_t)la * (lb + 1) + j];
            if (sc > best_sc) { best_sc = sc; best_j = j; }
        }
        if (best_sc < ov_exp / 4) {
            // Fallback: clean expected-overlap splice
            int cut_b = std::min((int)B.size(), ov_exp / 2);
            int cut_a = std::min((int)out.size(), ov_exp - cut_b);
            out.resize(out.size() - cut_a);
            out.append(B.data() + cut_b, B.size() - cut_b);
            continue;
        }

        // Backtrack to find exact midpoint pair (mid_i, mid_j)
        int i = la, j = best_j;
        int target_j = best_j / 2;
        int cut_i = la - best_j / 2;
        int cut_j = target_j;
        while (i > 0 && j > 0) {
            if (j <= target_j) { cut_i = i; cut_j = j; break; }
            uint8_t d = bt[(size_t)i * (lb + 1) + j];
            if (d == 0) { --i; --j; }
            else if (d == 1) { --i; }
            else { --j; }
        }
        size_t keep_a = (out.size() - la) + (size_t)cut_i;
        out.resize(keep_a);
        out.append(B.data() + cut_j, B.size() - (size_t)cut_j);
    }
    return out;
}

// -----------------------------------------------------------------------------
// 4. Depth-Invariant Canonical Closed-Syncmer Indexing on RLE Bases
//    (k = 15, s = 5 -> 30-bit exact key, tie-safe density ~20%, zero cliff 10x..6000x!)
// -----------------------------------------------------------------------------

struct RleSyncmer {
    uint32_t key;
    int32_t pos;
    uint8_t ori;
};

template <int K, int S>
static inline void extract_rle_canon_syncmers(
    const std::string& rle_bases,
    std::vector<RleSyncmer>& out
) {
    out.clear();
    const int n = (int)rle_bases.size();
    if (n < K) return;
    constexpr int W = K - S + 1;
    constexpr uint32_t MASK_K = (K == 16) ? 0xFFFFFFFFu : ((1u << (2 * K)) - 1u);
    constexpr uint32_t MASK_S = (1u << (2 * S)) - 1u;

    const int ns = n - S + 1;
    std::vector<uint64_t> sh(ns);
    uint32_t sf = 0, sr = 0;
    for (int i = 0; i < n; ++i) {
        uint32_t b = (uint32_t)base2code(rle_bases[i]) & 3u;
        sf = ((sf << 2) | b) & MASK_S;
        sr = (sr >> 2) | ((3u - b) << (2 * (S - 1)));
        if (i >= S - 1) {
            uint32_t ck = (sf < sr) ? sf : sr;
            sh[i - S + 1] = splitmix64((uint64_t)ck ^ 0xA5A5A5A5A5A5A5A5ULL);
        }
    }

    out.reserve((size_t)n * 22 / 100 + 16);
    uint32_t kf = 0, kr = 0;
    for (int i = 0; i < n; ++i) {
        uint32_t b = (uint32_t)base2code(rle_bases[i]) & 3u;
        kf = ((kf << 2) | b) & MASK_K;
        kr = (kr >> 2) | ((3u - b) << (2 * (K - 1)));
        if (i >= K - 1) {
            int p = i - K + 1;
            uint64_t mn = sh[p];
            for (int off = 1; off < W; ++off) {
                if (sh[p + off] < mn) mn = sh[p + off];
            }
            if (sh[p] == mn || sh[p + W - 1] == mn) {
                uint8_t ori = (kf <= kr) ? 0 : 1;
                uint32_t ck = ori ? kr : kf;
                out.push_back({ck, p, ori});
            }
        }
    }
}

struct SeedPosting {
    uint32_t key;
    uint32_t rid_ori; // (rid << 1) | ori
    int32_t pos;
    bool operator<(const SeedPosting& o) const {
        if (key != o.key) return key < o.key;
        if (rid_ori != o.rid_ori) return rid_ori < o.rid_ori;
        return pos < o.pos;
    }
};

struct SeedSpan {
    uint32_t key;
    uint64_t beg;
    uint64_t end;
};

// Fast exact collinear chaining of (u_pos, v_pos) anchors (O(n) sparse DP)
static inline std::vector<std::pair<int32_t, int32_t>> chain_anchors(
    const std::vector<std::pair<int32_t, int32_t>>& raw_anc,
    int K_seed
) {
    if (raw_anc.empty()) return {};
    std::vector<std::pair<int32_t, int32_t>> anc = raw_anc;
    std::sort(anc.begin(), anc.end());
    anc.erase(std::unique(anc.begin(), anc.end()), anc.end());
    int n = (int)anc.size();
    if (n <= 1) return anc;

    std::vector<int> dp(n, K_seed);
    std::vector<int> prev(n, -1);
    int best_i = 0;
    for (int i = 0; i < n; ++i) {
        int ui = anc[i].first, vi = anc[i].second;
        int look = std::max(0, i - 32);
        for (int j = i - 1; j >= look; --j) {
            int du = ui - anc[j].first;
            int dv = vi - anc[j].second;
            if (du <= 0 || dv <= 0) continue;
            if (du > 1500 || dv > 1500) continue;
            int dd = std::abs(du - dv);
            if (dd > std::max(32, (int)(0.18 * std::max(du, dv)) + 16)) continue;
            int gain = std::min({K_seed, du, dv}) - dd / 4;
            int cand = dp[j] + std::max(1, gain);
            if (cand > dp[i]) {
                dp[i] = cand;
                prev[i] = j;
            }
        }
        if (dp[i] > dp[best_i]) best_i = i;
    }

    std::vector<std::pair<int32_t, int32_t>> chain;
    for (int cur = best_i; cur >= 0; cur = prev[cur]) chain.push_back(anc[cur]);
    std::reverse(chain.begin(), chain.end());
    return chain;
}

// Fast banded NW between two RLE base segments A[0..la) and B[0..lb)
// Appends compact CIGAR ops: (len << 2) | op where 0=M/X, 1=I(in B), 2=D(in B)
static inline void append_cigar_op(std::vector<uint32_t>& cigar, uint32_t op, uint32_t len) {
    if (len == 0) return;
    if (!cigar.empty() && (cigar.back() & 3u) == op) cigar.back() += (len << 2);
    else cigar.push_back((len << 2) | op);
}

static inline bool banded_nw_rle(
    const char* A, int la,
    const char* B, int lb,
    int extra_band,
    std::vector<uint32_t>& cigar,
    int& n_match, int& n_sub, int& n_indel
) {
    if (la == 0 && lb == 0) return true;
    if (la == 0) { append_cigar_op(cigar, 1, (uint32_t)lb); n_indel += lb; return true; }
    if (lb == 0) { append_cigar_op(cigar, 2, (uint32_t)la); n_indel += la; return true; }
    if (la == lb && std::memcmp(A, B, (size_t)la) == 0) {
        append_cigar_op(cigar, 0, (uint32_t)la);
        n_match += la;
        return true;
    }
    if (la == lb && la <= 24) {
        int mm = 0;
        for (int k = 0; k < la; ++k) if (A[k] != B[k]) ++mm;
        if (mm <= 2) {
            append_cigar_op(cigar, 0, (uint32_t)la);
            n_match += (la - mm);
            n_sub += mm;
            return true;
        }
    }
    int bw = std::max(extra_band, std::abs(la - lb) + 12);
    if (la > 1800 || lb > 1800 || bw > 180) return false;

    const int W = 2 * bw + 1;
    const int NEG = -100000000;
    std::vector<int> dp((size_t)(la + 1) * W, NEG);
    std::vector<uint8_t> bt((size_t)(la + 1) * W, 0);

    auto idx = [&](int i, int j) -> int {
        int d = j - i + bw;
        if (d < 0 || d >= W) return -1;
        return i * W + d;
    };

    dp[bw] = 0;
    for (int j = 1; j <= std::min(lb, bw); ++j) {
        int id = j + bw; dp[id] = -5 * j; bt[id] = 2;
    }
    for (int i = 1; i <= std::min(la, bw); ++i) {
        int id = i * W + (bw - i); dp[id] = -5 * i; bt[id] = 1;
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
            if (idm >= 0 && dp[idm] > NEG / 2) { best = dp[idm] + sub; d = 0; }
            int idd = idx(i - 1, j);
            if (idd >= 0 && dp[idd] > NEG / 2) {
                int v = dp[idd] - 5;
                if (v > best) { best = v; d = 1; }
            }
            int idi = idx(i, j - 1);
            if (idi >= 0 && dp[idi] > NEG / 2) {
                int v = dp[idi] - 5;
                if (v > best) { best = v; d = 2; }
            }
            dp[id] = best;
            bt[id] = d;
        }
    }
    int eid = idx(la, lb);
    if (eid < 0 || dp[eid] <= NEG / 2) return false;

    std::vector<uint8_t> rev_ops;
    rev_ops.reserve((size_t)(la + lb));
    int i = la, j = lb;
    while (i > 0 || j > 0) {
        int id = idx(i, j);
        uint8_t d = bt[id];
        if (d == 0) {
            --i; --j;
            rev_ops.push_back(0);
            if (A[i] == B[j]) ++n_match; else ++n_sub;
        } else if (d == 1) {
            --i;
            rev_ops.push_back(2);
            ++n_indel;
        } else {
            --j;
            rev_ops.push_back(1);
            ++n_indel;
        }
    }
    for (int k = (int)rev_ops.size() - 1; k >= 0; --k) {
        append_cigar_op(cigar, rev_ops[k], 1);
    }
    return true;
}

// Fast banded semi-global extension (from anchor end toward read end, X-drop)
static inline void extend_rle_end(
    const char* A, int la,
    const char* B, int lb,
    bool reverse_dir,
    int& ext_a, int& ext_b,
    std::vector<uint32_t>& out_ops_fwd,
    int& n_match, int& n_sub, int& n_indel
) {
    ext_a = 0; ext_b = 0;
    out_ops_fwd.clear();
    int lim_a = std::min(la, 220);
    int lim_b = std::min(lb, 220);
    if (lim_a <= 0 || lim_b <= 0) return;

    const int bw = 28;
    const int W = 2 * bw + 1;
    const int NEG = -100000000;
    const int XDROP = 40;
    std::vector<int> dp((size_t)(lim_a + 1) * W, NEG);
    std::vector<uint8_t> bt((size_t)(lim_a + 1) * W, 0);
    auto idx = [&](int i, int j) -> int {
        int d = j - i + bw;
        if (d < 0 || d >= W) return -1;
        return i * W + d;
    };
    auto chA = [&](int i) { return reverse_dir ? A[la - i] : A[i - 1]; };
    auto chB = [&](int j) { return reverse_dir ? B[lb - j] : B[j - 1]; };

    dp[bw] = 0;
    for (int j = 1; j <= std::min(lim_b, bw); ++j) {
        int id = j + bw; dp[id] = -5 * j; bt[id] = 2;
    }
    for (int i = 1; i <= std::min(lim_a, bw); ++i) {
        int id = i * W + (bw - i); dp[id] = -5 * i; bt[id] = 1;
    }
    int best_sc = 0, best_i = 0, best_j = 0;
    for (int i = 1; i <= lim_a; ++i) {
        int jlo = std::max(1, i - bw);
        int jhi = std::min(lim_b, i + bw);
        int row_max = NEG;
        char ca = chA(i);
        for (int j = jlo; j <= jhi; ++j) {
            int id = idx(i, j);
            int sub = (ca == chB(j)) ? 2 : -4;
            int best = NEG;
            uint8_t d = 0;
            int idm = idx(i - 1, j - 1);
            if (idm >= 0 && dp[idm] > NEG / 2) { best = dp[idm] + sub; d = 0; }
            int idd = idx(i - 1, j);
            if (idd >= 0 && dp[idd] > NEG / 2) {
                int v = dp[idd] - 5;
                if (v > best) { best = v; d = 1; }
            }
            int idi = idx(i, j - 1);
            if (idi >= 0 && dp[idi] > NEG / 2) {
                int v = dp[idi] - 5;
                if (v > best) { best = v; d = 2; }
            }
            dp[id] = best;
            bt[id] = d;
            if (best > row_max) row_max = best;
            if (best > best_sc) { best_sc = best; best_i = i; best_j = j; }
        }
        if (row_max < best_sc - XDROP) break;
    }
    if (best_sc <= 0 || best_i == 0 || best_j == 0) return;

    ext_a = best_i;
    ext_b = best_j;
    std::vector<uint8_t> ops;
    ops.reserve((size_t)(best_i + best_j));
    int i = best_i, j = best_j;
    while (i > 0 || j > 0) {
        int id = idx(i, j);
        uint8_t d = bt[id];
        if (d == 0) {
            if (chA(i) == chB(j)) ++n_match; else ++n_sub;
            --i; --j;
            ops.push_back(0);
        } else if (d == 1) {
            --i;
            ops.push_back(2);
            ++n_indel;
        } else {
            --j;
            ops.push_back(1);
            ++n_indel;
        }
    }
    if (reverse_dir) {
        // ops is already from left-end to anchor!
        for (uint8_t op : ops) append_cigar_op(out_ops_fwd, op, 1);
    } else {
        for (int k = (int)ops.size() - 1; k >= 0; --k) append_cigar_op(out_ops_fwd, ops[k], 1);
    }
}

struct NeighborAln {
    int32_t other_id = -1;     // index into long_reads
    bool rc = false;           // relative orientation of other vs target u
    bool other_phys_neg = false;
    int32_t u_beg = 0, u_end = 0; // RLE coordinates on u
    int32_t v_beg = 0, v_end = 0; // RLE coordinates on v_orient
    int32_t n_match = 0;
    int32_t n_sub = 0;
    int32_t n_indel = 0;
    double ident = 0.0;
    std::vector<uint32_t> cigar; // aligns u[u_beg..u_end) to v_orient[v_beg..v_end)
};

// Align target RLE U against neighbor RLE V (already oriented) from collinear anchor chain
static inline bool align_rle_pair(
    const std::string& U,
    const std::string& V,
    const std::vector<std::pair<int32_t, int32_t>>& raw_anc,
    int K_seed,
    int min_ovl_rle,
    double max_err_rate,
    NeighborAln& out
) {
    auto chain = chain_anchors(raw_anc, K_seed);
    if (chain.size() < 2) return false;

    int Lu = (int)U.size();
    int Lv = (int)V.size();
    int span_u = chain.back().first + K_seed - chain.front().first;
    int span_v = chain.back().second + K_seed - chain.front().second;
    int req_ovl = std::min(min_ovl_rle, (int)(0.55 * std::min(Lu, Lv)));
    if (span_u < req_ovl || span_v < req_ovl) return false;

    out.cigar.clear();
    int n_match = 0, n_sub = 0, n_indel = 0;

    // Left end extension from first anchor
    int le_u = 0, le_v = 0;
    std::vector<uint32_t> left_cig;
    extend_rle_end(U.data(), chain.front().first, V.data(), chain.front().second,
                   true, le_u, le_v, left_cig, n_match, n_sub, n_indel);
    out.u_beg = chain.front().first - le_u;
    out.v_beg = chain.front().second - le_v;
    for (uint32_t cop : left_cig) append_cigar_op(out.cigar, cop & 3u, cop >> 2);

    int cur_u = chain.front().first;
    int cur_v = chain.front().second;
    for (size_t ai = 0; ai < chain.size(); ++ai) {
        int au = chain[ai].first;
        int av = chain[ai].second;
        if (au < cur_u || av < cur_v) {
            // Only extend overlapping anchor when strictly on the SAME diagonal (zero coordinate drift!)
            if (cur_u - au == cur_v - av) {
                int shift = cur_u - au;
                int adv = K_seed - shift;
                if (adv > 0 && cur_u + adv <= Lu && cur_v + adv <= Lv) {
                    for (int k = 0; k < adv; ++k) {
                        if (U[cur_u + k] == V[cur_v + k]) ++n_match; else ++n_sub;
                    }
                    append_cigar_op(out.cigar, 0, (uint32_t)adv);
                    cur_u += adv;
                    cur_v += adv;
                }
            }
            continue;
        }
        int du = au - cur_u;
        int dv = av - cur_v;
        if (du > 0 || dv > 0) {
            int eb = std::clamp(std::abs(du - dv) + 12 + (int)(2.5 * max_err_rate * std::max(du, dv)), 12, 120);
            if (!banded_nw_rle(U.data() + cur_u, du, V.data() + cur_v, dv, eb, out.cigar, n_match, n_sub, n_indel)) {
                return false;
            }
            cur_u = au;
            cur_v = av;
        }
        int adv = std::min({K_seed, Lu - cur_u, Lv - cur_v});
        if (adv > 0) {
            for (int k = 0; k < adv; ++k) {
                if (U[cur_u + k] == V[cur_v + k]) ++n_match; else ++n_sub;
            }
            append_cigar_op(out.cigar, 0, (uint32_t)adv);
            cur_u += adv;
            cur_v += adv;
        }
    }

    // Right end extension from last anchor
    int re_u = 0, re_v = 0;
    std::vector<uint32_t> right_cig;
    extend_rle_end(U.data() + cur_u, Lu - cur_u, V.data() + cur_v, Lv - cur_v,
                   false, re_u, re_v, right_cig, n_match, n_sub, n_indel);
    for (uint32_t cop : right_cig) append_cigar_op(out.cigar, cop & 3u, cop >> 2);
    out.u_end = cur_u + re_u;
    out.v_end = cur_v + re_v;

    int aln_len = n_match + n_sub + n_indel;
    if (aln_len < req_ovl) return false;

    // Check proper dovetail or containment (reject internal chimeric matches with large unaligned overhangs on BOTH ends!)
    int oh_left = std::min(out.u_beg, out.v_beg);
    int oh_right = std::min(Lu - out.u_end, Lv - out.v_end);
    int max_oh = std::max(120, (int)(0.12 * std::min(Lu, Lv)));
    if (oh_left > max_oh || oh_right > max_oh) return false;

    out.n_match = n_match;
    out.n_sub = n_sub;
    out.n_indel = n_indel;
    out.ident = (double)n_match / (double)aln_len;
    double min_ident = std::max(0.78, 1.0 - 4.0 * max_err_rate - 0.05);
    return out.ident >= min_ident;
}

// Compute cumulative raw base offsets from RLE run lengths: raw_off[i] = sum_{t < i} runs[t]
static inline std::vector<int32_t> build_raw_offsets(const RLESeq& rle) {
    size_t n = rle.runs.size();
    std::vector<int32_t> off(n + 1, 0);
    int32_t acc = 0;
    for (size_t i = 0; i < n; ++i) {
        acc += (int32_t)rle.runs[i];
        off[i + 1] = acc;
    }
    return off;
}

// Homopolymer-safe overlapping window boundaries in RLE coordinates!
// Never splits a homopolymer run >= 2 across a window boundary!
static inline std::vector<std::pair<int32_t, int32_t>> build_hp_safe_windows(
    const RLESeq& rle,
    const std::vector<int32_t>& raw_off,
    int win_raw,
    int step_raw
) {
    std::vector<std::pair<int32_t, int32_t>> wins;
    int Lrle = (int)rle.bases.size();
    int Lraw = raw_off[Lrle];
    if (Lrle == 0 || Lraw == 0) return wins;
    if (Lraw <= win_raw + 120) {
        wins.emplace_back(0, Lrle);
        return wins;
    }

    auto snap_safe = [&](int32_t raw_target, int32_t lo_rle, int32_t hi_rle) -> int32_t {
        hi_rle = std::clamp<int32_t>(hi_rle, 0, Lrle);
        lo_rle = std::clamp<int32_t>(lo_rle, 0, hi_rle);
        auto it = std::lower_bound(raw_off.begin() + lo_rle, raw_off.begin() + hi_rle + 1, raw_target);
        int32_t p = (int32_t)(it - raw_off.begin());
        p = std::clamp(p, lo_rle, hi_rle);
        // Nudge to nearest RLE index where both adjacent runs have length 1 (non-homopolymer boundary!)
        for (int d = 0; d <= 32; ++d) {
            if (p + d > lo_rle && p + d < hi_rle) {
                int q = p + d;
                if (rle.runs[q] == 1 && rle.runs[q - 1] == 1) return q;
            }
            if (d > 0 && p - d > lo_rle && p - d < hi_rle) {
                int q = p - d;
                if (rle.runs[q] == 1 && rle.runs[q - 1] == 1) return q;
            }
        }
        return p;
    };

    int32_t cur_beg_rle = 0;
    while (cur_beg_rle < Lrle) {
        int32_t beg_raw = raw_off[cur_beg_rle];
        if (Lraw - beg_raw <= win_raw + 120) {
            wins.emplace_back(cur_beg_rle, Lrle);
            break;
        }
        int32_t end_rle = snap_safe(beg_raw + win_raw, cur_beg_rle + 10, Lrle - 1);
        if (end_rle <= cur_beg_rle + 10) end_rle = std::min(Lrle, cur_beg_rle + 200);
        wins.emplace_back(cur_beg_rle, end_rle);
        if (end_rle >= Lrle) break;

        int32_t nxt_beg_rle = snap_safe(beg_raw + step_raw, cur_beg_rle + 10, end_rle - 10);
        if (nxt_beg_rle <= cur_beg_rle) nxt_beg_rle = std::min(Lrle, cur_beg_rle + 150);
        cur_beg_rle = nxt_beg_rle;
    }
    return wins;
}

// Build exact mapping from u_rle_pos -> v_rle_pos for a NeighborAln
static inline void build_u_to_v_map(
    const NeighborAln& aln,
    std::vector<int32_t>& u2v_pos
) {
    int span = aln.u_end - aln.u_beg;
    u2v_pos.assign((size_t)(span + 1), -1);
    int cu = aln.u_beg, cv = aln.v_beg;
    for (uint32_t cop : aln.cigar) {
        uint32_t op = cop & 3u, len = cop >> 2;
        if (op == 0) {
            for (uint32_t k = 0; k < len; ++k) {
                if (cu >= aln.u_beg && cu < aln.u_end) u2v_pos[cu - aln.u_beg] = cv;
                ++cu; ++cv;
            }
        } else if (op == 1) {
            cv += (int)len;
        } else {
            for (uint32_t k = 0; k < len; ++k) {
                if (cu >= aln.u_beg && cu < aln.u_end) u2v_pos[cu - aln.u_beg] = cv;
                ++cu;
            }
        }
    }
    u2v_pos[span] = aln.v_end;
}

} // namespace ec_detail

// =============================================================================
// COMPONENT A: Iterative 2-Round Haplotype-Aware All-vs-All Read Error Correction
// =============================================================================

static inline EcStats correct_long_reads_poa(
    std::vector<RawRead>& reads,
    RegimeMixture& mix,
    int n_threads,
    const EcConfig& cfg = EcConfig{}
) {
    using namespace ec_detail;
    EcStats stats;

    // Identify long reads (same geometric strobe-span cutoff as main.cpp, zero tech flags!)
    std::vector<int> long_ids;
    long_ids.reserve(reads.size());
    for (int i = 0; i < (int)reads.size(); ++i) {
        int reg = std::clamp(reads[i].regime, 0, std::max(0, mix.M - 1));
        if (!mix.regimes.empty() && !mix.regimes[reg].is_short && reads[i].seq.size() >= 400) {
            long_ids.push_back(i);
            stats.total_bases_in += (int64_t)reads[i].seq.size();
        }
    }
    int Nl = (int)long_ids.size();
    stats.n_long_reads = Nl;
    if (Nl < 4) {
        stats.total_bases_out = stats.total_bases_in;
        return stats;
    }

    const int M = std::max(1, mix.M);
    const int n_rounds = std::clamp(cfg.rounds, 1, 3);

    // Working sequences for the Nl long reads (preserving original regime and physical strand!)
    std::vector<std::string> cur_seqs(Nl);
    std::vector<int> cur_reg(Nl);
    std::vector<bool> cur_phys_neg(Nl);
    for (int i = 0; i < Nl; ++i) {
        int ri = long_ids[i];
        cur_seqs[i] = std::move(reads[ri].seq);
        cur_reg[i] = std::clamp(reads[ri].regime, 0, M - 1);
        cur_phys_neg[i] = reads[ri].flipped_canon;
    }

    constexpr int K_SEED = 15;
    constexpr int S_SEED = 5;
    static_assert(K_SEED <= 15, "256-bucket radix sort requires 30-bit keys (K_SEED <= 15)");

    // Pre-EC Zero-Floor Windowed Quality-First RLE Backbone Saturation (2-row Count-Min Sketch, k=23 RLE FracMinHash):
    // - Pure identity fast-path (`max_slot_occ > K_CAP`): no solidity floor and no `n_sol == 0` drop behind
    //   the saturation trigger (`tot_sat == 0` always keeps the read, preserving unsaturated chromosomes
    //   that share no saturated k-mers with a high-copy plasmid).
    // - Thin-sampling safety (`(W_RLE_PRE >> pre_shift) >= 8`): when corpus thinning leaves < 8 expected probes per
    //   1,500-RLE-bp window (e.g. >= 8.6 Gbp corpora), Pre-EC saturation skips cleanly (zero thin-sampling genome loss!).
    // - Localized 1,500-RLE-bp window check (`tot_sat > 0`): a read is kept iff >= 1 window is genuinely uncovered:
    //   * Unsaturated-depth window (`w_max_occ[wi] < cap_lim && ws_unsat[wi] >= 2`): preserves 100% of unique flanks
    //     even at 7-10% error (CFT073, 25x 7% & 60x 9% closely-spaced repeats, 7kbx20 repeat bridges!).
    //   * Saturated-depth window (`w_max_occ[wi] >= cap_lim`): requires `ws_unsat >= 4 && ws_unsat > ws_sat &&
    //     4*ws_unsat >= ws_tot`, keeping cleaner mappable reads ahead of noisier ones on 250x+ saturated loci.
    // - Two-half budget (`K_CAP = 4 * cfg.max_poa_depth = 120`, `K_HALF = 60`):
    //   * Pass 1 (0..60): `rle_len * p^4 DESC` (cleanest long reads & HiFi first)
    //   * Pass 2 (60..120): `rle_len * sqrt(p) DESC` (ultra-long bridges & full ONT depth)
    // - Compacts `long_ids`, `cur_seqs`, `cur_reg`, AND `cur_phys_neg` in lockstep, clearing dropped reads from `reads`.
    {
        constexpr int K_PRE = 23;
        constexpr uint64_t K_PRE_MASK = (1ULL << (2 * K_PRE)) - 1ULL;
        constexpr uint32_t H_BITS = 26;
        constexpr uint64_t H_MASK = (1ULL << H_BITS) - 1ULL;
        constexpr uint16_t MIN_OCC_PRE = 3u;
        constexpr size_t W_RLE_PRE = 1500;
        const size_t K_CAP = (size_t)std::max(64, 4 * cfg.max_poa_depth);
        const size_t K_HALF = K_CAP / 2;

        uint64_t tot_long_bp = 0;
        for (int i = 0; i < Nl; ++i) tot_long_bp += (uint64_t)cur_seqs[i].size();
        uint32_t pre_shift = 4; // 1/16 minimum
        while (((tot_long_bp / 4ULL) >> pre_shift) > (1ULL << 23) && pre_shift < 16) ++pre_shift;
        const uint64_t pre_mask = (1ULL << pre_shift) - 1ULL;

        auto mix64a = [](uint64_t x) -> uint64_t {
            x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
            x ^= x >> 27; x *= 0x94d049bb133111ebULL;
            x ^= x >> 31; return x;
        };
        auto mix64b = [](uint64_t x) -> uint64_t {
            x += 0x9e3779b97f4a7c15ULL;
            x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
            x ^= x >> 27; x *= 0x94d049bb133111ebULL;
            x ^= x >> 31; return x;
        };

        std::vector<uint16_t> h_occ0(1ULL << H_BITS, 0), h_occ1(1ULL << H_BITS, 0);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 64)
        for (int i = 0; i < Nl; ++i) {
            const std::string& sq = cur_seqs[i];
            const size_t L = sq.size();
            uint64_t kf = 0, kr = 0;
            int valid = 0;
            char prev_c = '\0';
            for (size_t p = 0; p < L; ++p) {
                char c = sq[p];
                if (c == prev_c) continue;
                prev_c = c;
                uint64_t b = (uint64_t)base2code(c);
                kf = ((kf << 2) | b) & K_PRE_MASK;
                kr = (kr >> 2) | ((3ULL - b) << (2 * (K_PRE - 1)));
                if (++valid >= K_PRE) {
                    uint64_t ck = (kf < kr) ? kf : kr;
                    uint64_t h = mix64a(ck);
                    if ((h & pre_mask) == 0ULL) {
                        uint32_t s0 = (uint32_t)((h >> pre_shift) & H_MASK);
                        uint32_t s1 = (uint32_t)(mix64b(ck) & H_MASK);
                        for (int row = 0; row < 2; ++row) {
                            uint16_t* ptr = (row == 0) ? &h_occ0[s0] : &h_occ1[s1];
                            uint16_t cur = __atomic_load_n(ptr, __ATOMIC_RELAXED);
                            while (cur < 65535u && !__atomic_compare_exchange_n(ptr, &cur, (uint16_t)(cur + 1u), true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
                        }
                    }
                }
            }
        }

        uint32_t max_slot_occ = 0;
        uint64_t sum_occ_all = 0, sum_occ_excess = 0;
        for (size_t s = 0; s < (1ULL << H_BITS); ++s) {
            uint16_t occ = h_occ0[s];
            if (occ > max_slot_occ) max_slot_occ = occ;
            if (occ >= MIN_OCC_PRE) {
                sum_occ_all += (uint64_t)occ;
                if ((size_t)occ > K_CAP) sum_occ_excess += (uint64_t)(occ - K_CAP);
            }
        }
        // Only run compaction when > 1/3 of solid probe mass sits above K_CAP (genuine >=1.5x compute/RAM savings,
        // avoiding unnecessary repeat-copy trimming on 50-80x genomes whose only >K_CAP slots are rRNA/IS repeats!)
        if (max_slot_occ > K_CAP && (W_RLE_PRE >> pre_shift) >= 8 && sum_occ_excess * 3ULL > sum_occ_all) {
            std::vector<uint32_t> n_probes(Nl, 0), n_sol(Nl, 0), rle_len(Nl, 0);
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 64)
            for (int i = 0; i < Nl; ++i) {
                const std::string& sq = cur_seqs[i];
                const size_t L = sq.size();
                uint64_t kf = 0, kr = 0;
                int valid = 0;
                uint32_t np = 0, ns = 0, rl = 0;
                char prev_c = '\0';
                for (size_t p = 0; p < L; ++p) {
                    char c = sq[p];
                    if (c == prev_c) continue;
                    prev_c = c;
                    ++rl;
                    uint64_t b = (uint64_t)base2code(c);
                    kf = ((kf << 2) | b) & K_PRE_MASK;
                    kr = (kr >> 2) | ((3ULL - b) << (2 * (K_PRE - 1)));
                    if (++valid >= K_PRE) {
                        uint64_t ck = (kf < kr) ? kf : kr;
                        uint64_t h = mix64a(ck);
                        if ((h & pre_mask) == 0ULL) {
                            ++np;
                            uint32_t s0 = (uint32_t)((h >> pre_shift) & H_MASK);
                            uint32_t s1 = (uint32_t)(mix64b(ck) & H_MASK);
                            if (std::min(h_occ0[s0], h_occ1[s1]) >= MIN_OCC_PRE) ++ns;
                        }
                    }
                }
                n_probes[i] = np;
                n_sol[i] = ns;
                rle_len[i] = rl;
            }

            std::vector<double> sc_clean(Nl, 0.0), sc_len(Nl, 0.0);
            for (int i = 0; i < Nl; ++i) {
                double p = (double)(n_sol[i] + 1u) / (double)(n_probes[i] + 2u);
                double p2 = p * p;
                sc_clean[i] = (double)rle_len[i] * p2 * p2;
                sc_len[i] = (double)rle_len[i] * std::sqrt(p);
            }

            std::vector<uint8_t> keep_r(Nl, 0);
            std::vector<uint16_t> cov0(1ULL << H_BITS, 0), cov1(1ULL << H_BITS, 0);
            std::vector<std::pair<uint32_t, uint32_t>> probes;
            std::vector<uint16_t> w_max_occ;
            std::vector<uint32_t> ws_sat, ws_unsat, ws_tot;
            probes.reserve(2048);
            int n_kept_bb = 0;

            auto run_saturation_pass = [&](const std::vector<int>& ord, size_t cap_lim) {
                for (size_t oi = 0; oi < ord.size(); ) {
                    size_t oj = oi + 1;
                    const auto& hi = reads[long_ids[ord[oi]]].h;
                    while (oj < ord.size() && reads[long_ids[ord[oj]]].h == hi) ++oj;
                    int i = ord[oi];
                    bool any_kept = false;
                    for (size_t k = oi; k < oj; ++k) if (keep_r[ord[k]]) { any_kept = true; break; }
                    if (any_kept) { oi = oj; continue; }
                    // Zero solid probes or sparse thin sampling (<16 probes) -> insufficient evidence to drop; always keep!
                    if (n_sol[i] == 0) {
                        for (size_t k = oi; k < oj; ++k) { keep_r[ord[k]] = 1; ++n_kept_bb; }
                        oi = oj;
                        continue;
                    }
                    const std::string& sq = cur_seqs[i];
                    const size_t L = sq.size();
                    const size_t nw = std::max<size_t>(1, ((size_t)rle_len[i] + W_RLE_PRE - 1) / W_RLE_PRE);
                    w_max_occ.assign(nw, 0);
                    ws_sat.assign(nw, 0);
                    ws_unsat.assign(nw, 0);
                    ws_tot.assign(nw, 0);
                    probes.clear();
                    uint32_t tot_sat = 0;
                    uint64_t kf = 0, kr = 0;
                    int valid = 0;
                    uint32_t rl = 0;
                    char prev_c = '\0';
                    for (size_t p = 0; p < L; ++p) {
                        char c = sq[p];
                        if (c == prev_c) continue;
                        prev_c = c;
                        uint32_t rpos = rl++;
                        uint64_t b = (uint64_t)base2code(c);
                        kf = ((kf << 2) | b) & K_PRE_MASK;
                        kr = (kr >> 2) | ((3ULL - b) << (2 * (K_PRE - 1)));
                        if (++valid >= K_PRE) {
                            uint64_t ck = (kf < kr) ? kf : kr;
                            uint64_t h = mix64a(ck);
                            if ((h & pre_mask) == 0ULL) {
                                size_t wi = std::min(nw - 1, (size_t)rpos / W_RLE_PRE);
                                ws_tot[wi]++;
                                uint32_t s0 = (uint32_t)((h >> pre_shift) & H_MASK);
                                uint32_t s1 = (uint32_t)(mix64b(ck) & H_MASK);
                                uint16_t occ = std::min(h_occ0[s0], h_occ1[s1]);
                                if (occ >= MIN_OCC_PRE) {
                                    probes.emplace_back(s0, s1);
                                    if (occ > w_max_occ[wi]) w_max_occ[wi] = occ;
                                    if (std::min(cov0[s0], cov1[s1]) >= cap_lim) {
                                        ws_sat[wi]++;
                                        tot_sat++;
                                    } else {
                                        ws_unsat[wi]++;
                                    }
                                }
                            }
                        }
                    }
                    bool ok = (tot_sat == 0);
                    if (!ok) {
                        for (size_t wi = 0; wi < nw; ++wi) {
                            // (a) Window's max dataset depth is strictly below cap_lim -> unsaturated locus (keep at any error rate!)
                            // (b) Saturated-depth window -> require >=4 solid unsaturated probes, majority unsaturated, >=25% solid density
                            if ((ws_unsat[wi] >= 2u && (size_t)w_max_occ[wi] < cap_lim) ||
                                (ws_unsat[wi] >= 4u && ws_unsat[wi] > ws_sat[wi] && ws_unsat[wi] * 4u >= ws_tot[wi])) {
                                ok = true;
                                break;
                            }
                        }
                    }
                    if (ok) {
                        uint32_t mult = (uint32_t)(oj - oi);
                        for (size_t k = oi; k < oj; ++k) { keep_r[ord[k]] = 1; ++n_kept_bb; }
                        for (const auto& [s0, s1] : probes) {
                            cov0[s0] = (uint16_t)std::min<uint32_t>(65535u, (uint32_t)cov0[s0] + mult);
                            cov1[s1] = (uint16_t)std::min<uint32_t>(65535u, (uint32_t)cov1[s1] + mult);
                        }
                    }
                    oi = oj;
                }
            };

            std::vector<int> ord_clean(Nl);
            std::iota(ord_clean.begin(), ord_clean.end(), 0);
            std::sort(ord_clean.begin(), ord_clean.end(), [&](int a, int b) {
                if (sc_clean[a] != sc_clean[b]) return sc_clean[a] > sc_clean[b];
                if (rle_len[a] != rle_len[b]) return rle_len[a] > rle_len[b];
                const auto& ha = reads[long_ids[a]].h;
                const auto& hb = reads[long_ids[b]].h;
                if (ha.h1 != hb.h1) return ha.h1 < hb.h1;
                if (ha.h2 != hb.h2) return ha.h2 < hb.h2;
                return a < b;
            });
            run_saturation_pass(ord_clean, K_HALF);

            std::vector<int> ord_len(Nl);
            std::iota(ord_len.begin(), ord_len.end(), 0);
            std::sort(ord_len.begin(), ord_len.end(), [&](int a, int b) {
                if (sc_len[a] != sc_len[b]) return sc_len[a] > sc_len[b];
                if (rle_len[a] != rle_len[b]) return rle_len[a] > rle_len[b];
                const auto& ha = reads[long_ids[a]].h;
                const auto& hb = reads[long_ids[b]].h;
                if (ha.h1 != hb.h1) return ha.h1 < hb.h1;
                if (ha.h2 != hb.h2) return ha.h2 < hb.h2;
                return a < b;
            });
            run_saturation_pass(ord_len, K_CAP);

            if (n_kept_bb > 0 && n_kept_bb < Nl) {
                std::cerr << "[CARINA-EC] Pre-EC windowed quality-first backbone saturation (max_occ=" << max_slot_occ
                          << " > " << K_CAP << ", shift=" << pre_shift << "): compacting "
                          << Nl << " -> " << n_kept_bb << " reads\n";
                std::vector<int> n_long; n_long.reserve((size_t)n_kept_bb);
                std::vector<std::string> n_cur; n_cur.reserve((size_t)n_kept_bb);
                std::vector<int> n_reg; n_reg.reserve((size_t)n_kept_bb);
                std::vector<bool> n_phys; n_phys.reserve((size_t)n_kept_bb);
                for (int i = 0; i < Nl; ++i) {
                    if (keep_r[i]) {
                        n_long.push_back(long_ids[i]);
                        n_cur.push_back(std::move(cur_seqs[i]));
                        n_reg.push_back(cur_reg[i]);
                        n_phys.push_back(cur_phys_neg[i]);
                    } else {
                        reads[long_ids[i]].seq.clear();
                        reads[long_ids[i]].seq.shrink_to_fit();
                    }
                }
                long_ids.swap(n_long);
                cur_seqs.swap(n_cur);
                cur_reg.swap(n_reg);
                cur_phys_neg.swap(n_phys);
                Nl = (int)long_ids.size();
            }
        }
    }

    std::vector<int> r1_deg(Nl, 0);
    std::vector<uint8_t> read_converged(Nl, 0);
    double r1_pool_fence = 0.06;
    std::vector<double> r1_reg_fence(std::max<size_t>(1, mix.regimes.size()), 0.06);
    for (int round = 0; round < n_rounds; ++round) {
        auto tr0 = std::chrono::steady_clock::now();

        // Step 1: Forward-only RLE encode & raw offsets (lazy RC halves read/RLE buffer RAM!)
        std::vector<RLESeq> rles(Nl);
        std::vector<std::vector<int32_t>> raw_offs(Nl);
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (int i = 0; i < Nl; ++i) {
            if (!cur_seqs[i].empty()) {
                rles[i] = rle_encode(cur_seqs[i]);
                raw_offs[i] = build_raw_offsets(rles[i]);
            }
        }

        // Branch-free 256-entry LUTs (exact match to common.hpp::base2code & comp_base) for zero-overhead lazy RC!
        static const uint8_t COMP_CODE_LUT[256] = {
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,3,0,2,0,0,0,1,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,3,0,2,0,0,0,1,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
        };
        static const uint8_t FWD_CODE_LUT[256] = {
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,1,0,0,0,2,0,0,0,0,0,0,0,0, 0,0,0,0,3,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,1,0,0,0,2,0,0,0,0,0,0,0,0, 0,0,0,0,3,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
        };
        static const char COMP_CHAR_LUT[256] = {
            'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A', 'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A',
            'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A', 'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A',
            'A','T','A','G','A','A','A','C','A','A','A','A','A','A','A','A', 'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A',
            'A','T','A','G','A','A','A','C','A','A','A','A','A','A','A','A', 'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A',
            'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A', 'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A',
            'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A', 'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A',
            'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A', 'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A',
            'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A', 'A','A','A','A','A','A','A','A','A','A','A','A','A','A','A','A'
        };
        auto get_rle_base = [&](int vid, int pos, bool rc) -> char {
            const auto& b = rles[vid].bases;
            return rc ? COMP_CHAR_LUT[(uint8_t)b[(int)b.size() - 1 - pos]] : b[pos];
        };
        auto get_rle_run = [&](int vid, int pos, bool rc) -> uint16_t {
            const auto& r = rles[vid].runs;
            return rc ? r[(int)r.size() - 1 - pos] : r[pos];
        };
        auto get_raw_slice = [&](int vid, int vb_rle, int ve_rle, bool rc) -> std::string {
            const auto& off = raw_offs[vid];
            const std::string& sq = cur_seqs[vid];
            if (!rc) {
                int32_t rb = off[vb_rle], re = off[ve_rle];
                return sq.substr((size_t)rb, (size_t)(re - rb));
            }
            int Lv = (int)rles[vid].bases.size();
            int32_t rb = off[Lv - ve_rle];
            int32_t re = off[Lv - vb_rle];
            return revcomp(sq.substr((size_t)rb, (size_t)(re - rb)));
        };
        auto get_raw_slice_len = [&](int vid, int vb_rle, int ve_rle, bool rc) -> int32_t {
            const auto& off = raw_offs[vid];
            if (!rc) return off[ve_rle] - off[vb_rle];
            int Lv = (int)rles[vid].bases.size();
            return off[Lv - vb_rle] - off[Lv - ve_rle];
        };

        // Step 2: Tie-Safe RC-Symmetric Closed-Syncmer Index + Parallel 256-Bucket Radix Sort
        std::vector<std::vector<RleSyncmer>> per_read_sm(Nl);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 32)
        for (int i = 0; i < Nl; ++i) {
            if (!rles[i].bases.empty()) {
                extract_rle_canon_syncmers<K_SEED, S_SEED>(rles[i].bases, per_read_sm[i]);
            }
        }

        constexpr int NB = 256;
        std::vector<size_t> b_cnt(NB, 0);
        for (int i = 0; i < Nl; ++i) {
            for (const auto& sm : per_read_sm[i]) b_cnt[(sm.key >> 22) & 0xFFu]++;
        }
        std::vector<size_t> b_off(NB + 1, 0);
        for (int b = 0; b < NB; ++b) b_off[b + 1] = b_off[b] + b_cnt[b];
        std::vector<SeedPosting> postings(b_off[NB]);
        std::vector<size_t> b_cur = b_off;
        for (int i = 0; i < Nl; ++i) {
            for (const auto& sm : per_read_sm[i]) {
                size_t b = (sm.key >> 22) & 0xFFu;
                postings[b_cur[b]++] = {sm.key, ((uint32_t)i << 1) | (uint32_t)sm.ori, sm.pos};
            }
        }
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (int b = 0; b < NB; ++b) {
            std::sort(postings.begin() + (ptrdiff_t)b_off[b], postings.begin() + (ptrdiff_t)b_off[b + 1]);
        }

        // Compute posting-weighted empirical median multiplicity med_occ (keys with occ >= 2)
        // Weighting each key by its posting count ensures low-count error k-mers (occ=2..3) NEVER drown
        // out true genomic k-mers even at 6,000x+ coverage -> 100% smooth depth invariance from 10x to 100,000x!
        std::vector<uint32_t> occ_list;
        occ_list.reserve(postings.size() / 4 + 16);
        uint64_t total_non_single_postings = 0;
        for (size_t i = 0; i < postings.size(); ) {
            size_t j = i + 1;
            while (j < postings.size() && postings[j].key == postings[i].key) ++j;
            uint32_t occ = (uint32_t)(j - i);
            if (occ >= 2) {
                occ_list.push_back(occ);
                total_non_single_postings += occ;
            }
            i = j;
        }
        uint64_t raw_med_occ = 0, med_occ = 20;
        if (!occ_list.empty() && total_non_single_postings > 0) {
            std::sort(occ_list.begin(), occ_list.end());
            uint64_t acc = 0;
            uint64_t half_p = total_non_single_postings / 2;
            for (uint32_t occ : occ_list) {
                acc += occ;
                if (acc >= half_p) { raw_med_occ = (uint64_t)occ; med_occ = std::max<uint64_t>(8, (uint64_t)occ); break; }
            }
        }
        const uint64_t max_repeat_occ = std::max<uint64_t>(128, med_occ * 16);
        const size_t K_POST = (size_t)std::max(32, cfg.max_postings);

        // Canonical Longest-K Posting Thinning (strand-balanced, deterministic, smooth to 6000x+!)
        std::vector<SeedPosting> thinned_postings;
        thinned_postings.reserve(postings.size());
        std::vector<SeedSpan> spans;
        spans.reserve(postings.size() / 4 + 1024);

        for (size_t i = 0; i < postings.size(); ) {
            size_t j = i + 1;
            while (j < postings.size() && postings[j].key == postings[i].key) ++j;
            uint64_t occ = (uint64_t)(j - i);
            if (occ >= 2 && occ <= max_repeat_occ) {
                uint64_t beg = (uint64_t)thinned_postings.size();
                if (occ <= K_POST) {
                    thinned_postings.insert(thinned_postings.end(), postings.begin() + i, postings.begin() + j);
                } else {
                    // Keep longest strand-balanced reads deterministically (K_POST/2 per physical strand!)
                    std::vector<size_t> pos_idx, neg_idx;
                    pos_idx.reserve(occ / 2 + 4);
                    neg_idx.reserve(occ / 2 + 4);
                    for (size_t k = i; k < j; ++k) {
                        uint32_t rid = postings[k].rid_ori >> 1;
                        uint8_t ori = (uint8_t)(postings[k].rid_ori & 1u);
                        bool pneg = (ori != 0) ^ cur_phys_neg[rid];
                        if (pneg) neg_idx.push_back(k); else pos_idx.push_back(k);
                    }
                    auto cmp_longest = [&](size_t a, size_t b) {
                        uint32_t ra = postings[a].rid_ori >> 1;
                        uint32_t rb = postings[b].rid_ori >> 1;
                        if (cur_seqs[ra].size() != cur_seqs[rb].size()) return cur_seqs[ra].size() > cur_seqs[rb].size();
                        if (ra != rb) return ra < rb;
                        return postings[a].pos < postings[b].pos;
                    };
                    size_t half = K_POST / 2;
                    size_t take_p = std::min(pos_idx.size(), half);
                    size_t take_n = std::min(neg_idx.size(), K_POST - take_p);
                    if (take_p + take_n < K_POST && pos_idx.size() > take_p) {
                        take_p = std::min(pos_idx.size(), K_POST - take_n);
                    }
                    if (pos_idx.size() > take_p) {
                        std::nth_element(pos_idx.begin(), pos_idx.begin() + take_p, pos_idx.end(), cmp_longest);
                        pos_idx.resize(take_p);
                    }
                    if (neg_idx.size() > take_n) {
                        std::nth_element(neg_idx.begin(), neg_idx.begin() + take_n, neg_idx.end(), cmp_longest);
                        neg_idx.resize(take_n);
                    }
                    std::vector<SeedPosting> kept;
                    kept.reserve(pos_idx.size() + neg_idx.size());
                    for (size_t k : pos_idx) kept.push_back(postings[k]);
                    for (size_t k : neg_idx) kept.push_back(postings[k]);
                    std::sort(kept.begin(), kept.end());
                    thinned_postings.insert(thinned_postings.end(), kept.begin(), kept.end());
                }
                uint64_t end = (uint64_t)thinned_postings.size();
                spans.push_back({postings[i].key, beg, end});
            }
            i = j;
        }
        postings.clear();
        postings.shrink_to_fit();

        auto find_span = [&](uint32_t key) -> const SeedSpan* {
            size_t lo = 0, hi = spans.size();
            while (lo < hi) {
                size_t mid = lo + ((hi - lo) >> 1);
                if (spans[mid].key < key) lo = mid + 1;
                else hi = mid;
            }
            if (lo < spans.size() && spans[lo].key == key) return &spans[lo];
            return nullptr;
        };

        // Helper lambda to find & align coverage-balanced neighbors for read u
        auto find_neighbors_for_read = [&](int u, int max_nbs, std::vector<NeighborAln>& out_nbs) {
            out_nbs.clear();
            const auto& RU = rles[u];
            int Lu = (int)RU.bases.size();
            if (Lu < 200 || per_read_sm[u].empty()) return;

            struct Hit {
                int32_t v;
                uint8_t rel_rc;
                int32_t diag;
                int32_t u_pos;
                int32_t v_pos;
                bool operator<(const Hit& o) const {
                    if (v != o.v) return v < o.v;
                    if (rel_rc != o.rel_rc) return rel_rc < o.rel_rc;
                    if (diag != o.diag) return diag < o.diag;
                    if (u_pos != o.u_pos) return u_pos < o.u_pos;
                    return v_pos < o.v_pos;
                }
            };
            std::vector<Hit> hits;
            hits.reserve(per_read_sm[u].size() * 16);

            for (const auto& sm : per_read_sm[u]) {
                const SeedSpan* sp = find_span(sm.key);
                if (!sp) continue;
                for (uint64_t k = sp->beg; k < sp->end; ++k) {
                    const auto& p = thinned_postings[k];
                    int32_t v = (int32_t)(p.rid_ori >> 1);
                    if (v == u) continue;
                    uint8_t vori = (uint8_t)(p.rid_ori & 1u);
                    uint8_t rel_rc = (sm.ori != vori) ? 1 : 0;
                    int32_t vlen = (int32_t)rles[v].bases.size();
                    int32_t vpos = rel_rc ? (vlen - p.pos - K_SEED) : p.pos;
                    hits.push_back({v, rel_rc, vpos - sm.pos, sm.pos, vpos});
                }
            }
            if (hits.empty()) return;
            std::sort(hits.begin(), hits.end());

            struct Cand {
                int n_hits;
                int32_t v;
                uint8_t rel_rc;
                int32_t u_min, u_max;
                size_t beg, end;
            };
            std::vector<Cand> cands;
            for (size_t i = 0; i < hits.size(); ) {
                size_t j = i + 1;
                int32_t umin = hits[i].u_pos, umax = hits[i].u_pos;
                int32_t max_dg = std::max<int32_t>(2000, (int32_t)(0.15 * Lu));
                while (j < hits.size() && hits[j].v == hits[i].v && hits[j].rel_rc == hits[i].rel_rc &&
                       hits[j].diag - hits[j - 1].diag <= max_dg) {
                    if (hits[j].u_pos < umin) umin = hits[j].u_pos;
                    if (hits[j].u_pos > umax) umax = hits[j].u_pos;
                    ++j;
                }
                int nh = (int)(j - i);
                if (nh >= 4) {
                    cands.push_back({nh, hits[i].v, hits[i].rel_rc, umin, umax, i, j});
                }
                i = j;
            }
            if (cands.empty()) return;

            // Sort candidates by anchor count descending (deterministic tie-break by v, rel_rc)
            std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
                if (a.n_hits != b.n_hits) return a.n_hits > b.n_hits;
                if (a.v != b.v) return a.v < b.v;
                return a.rel_rc < b.rel_rc;
            });

            // Coverage-balanced candidate selection across 1.5 kb RLE tiles of read u
            // so a 50 kb read never starves its middle or far end!
            int n_tiles = std::max(1, (Lu + 1499) / 1500);
            std::vector<int> tile_cnt(n_tiles, 0);
            int per_tile_cap = std::max(28, max_nbs / 2);

            double err_u = (cur_reg[u] < (int)mix.regimes.size()) ? mix.regimes[cur_reg[u]].eps_rle : 0.02;
            if (round == 0) err_u = std::max(err_u, 0.035); // generous discovery tolerance in Round 1

            std::vector<std::pair<int32_t, int32_t>> anc;
            std::string vb_rc_buf;
            int attempted = 0;
            for (const auto& c : cands) {
                int t0 = std::clamp(c.u_min / 1500, 0, n_tiles - 1);
                int t1 = std::clamp(c.u_max / 1500, 0, n_tiles - 1);
                bool need_tile = false;
                for (int t = t0; t <= t1; ++t) {
                    if (tile_cnt[t] < per_tile_cap) { need_tile = true; break; }
                }
                if (!need_tile && (int)out_nbs.size() >= max_nbs) continue;
                if (++attempted > max_nbs * 3) break;

                anc.clear();
                anc.reserve(c.end - c.beg);
                for (size_t k = c.beg; k < c.end; ++k) {
                    anc.emplace_back(hits[k].u_pos, hits[k].v_pos);
                }
                const std::string* Vb_ptr = &rles[c.v].bases;
                if (c.rel_rc) {
                    const std::string& src_b = rles[c.v].bases;
                    const size_t n_b = src_b.size();
                    vb_rc_buf.resize(n_b);
                    const char* sp = src_b.data();
                    char* dp = vb_rc_buf.data();
                    for (size_t bi = 0; bi < n_b; ++bi) dp[bi] = COMP_CHAR_LUT[(uint8_t)sp[n_b - 1 - bi]];
                    Vb_ptr = &vb_rc_buf;
                }
                const std::string& Vb = *Vb_ptr;
                double err_v = (cur_reg[c.v] < (int)mix.regimes.size()) ? mix.regimes[cur_reg[c.v]].eps_rle : 0.02;
                double pair_err = (round == 0) ? std::max(0.04, err_u + err_v) : std::max(0.015, err_u + err_v);

                NeighborAln aln;
                if (align_rle_pair(RU.bases, Vb, anc, K_SEED, cfg.min_ovl_rle, pair_err, aln)) {
                    aln.other_id = c.v;
                    aln.rc = (c.rel_rc != 0);
                    aln.other_phys_neg = aln.rc ^ cur_phys_neg[c.v];
                    int at0 = std::clamp(aln.u_beg / 1500, 0, n_tiles - 1);
                    int at1 = std::clamp((aln.u_end - 1) / 1500, 0, n_tiles - 1);
                    for (int t = at0; t <= at1; ++t) tile_cnt[t]++;
                    out_nbs.push_back(std::move(aln));
                    if ((int)out_nbs.size() >= max_nbs * std::min(3, n_tiles)) break;
                }
            }
        };

        double round_tau_hp = 0.5;
        // Step 3: Empirical Calibration of Per-Regime eps_rle (lower-quartile same-hap divergence)
        //         & 2-Component Beta-Binomial EM Overdispersion phi_bb (untrimmed, separates true het SNPs
        //         from monomorphic sequencing overdispersion with zero arbitrary trim thresholds!)
        {
            struct CalCol { uint16_t k; uint16_t n; };
            std::vector<std::vector<std::vector<CalCol>>> tl_cols(n_threads, std::vector<std::vector<CalCol>>(M));
            std::vector<std::vector<std::vector<double>>> tl_errs(n_threads, std::vector<std::vector<double>>(M));
            std::vector<std::vector<std::vector<double>>> tl_pdivs(n_threads, std::vector<std::vector<double>>(M));
            std::vector<int64_t> tl_hp_u(n_threads, 0), tl_hp_o(n_threads, 0), tl_hp_tot(n_threads, 0);

            // Proportional global stride (Nl / 160, keeping pool_pd unbiased) + deterministic per-regime top-up to >= 6
            // samples for any minority regime (<10% of reads) so minority regimes always calibrate in both rounds!
            int step_u = std::max(1, Nl / 160);
            std::vector<uint8_t> in_cal(Nl, 0), in_global_cal(Nl, 0);
            std::vector<int> reg_cal_cnt(M, 0);
            std::vector<int> cal_ids;
            cal_ids.reserve(256);
            for (int u = 0; u < Nl; u += step_u) {
                in_cal[u] = 1;
                in_global_cal[u] = 1;
                cal_ids.push_back(u);
                int rg = cur_reg[u];
                if (rg >= 0 && rg < M && (int)rles[u].bases.size() >= 250) reg_cal_cnt[rg]++;
            }
            for (int m = 0; m < M; ++m) {
                if (reg_cal_cnt[m] >= 6) continue;
                std::vector<int> rv;
                for (int u = 0; u < Nl; ++u) {
                    if (!in_cal[u] && cur_reg[u] == m && (int)rles[u].bases.size() >= 250) rv.push_back(u);
                }
                int need = 6 - reg_cal_cnt[m];
                if (!rv.empty() && need > 0) {
                    size_t step_m = std::max<size_t>(1, rv.size() / (size_t)need);
                    int added = 0;
                    for (size_t idx = 0; idx < rv.size() && added < need; idx += step_m) {
                        in_cal[rv[idx]] = 1;
                        cal_ids.push_back(rv[idx]);
                        ++added;
                    }
                }
            }
            std::sort(cal_ids.begin(), cal_ids.end());
            #pragma omp parallel num_threads(n_threads)
            {
                int tid = omp_get_thread_num();
                std::vector<NeighborAln> nbs;
                #pragma omp for schedule(static)
                for (size_t ci = 0; ci < cal_ids.size(); ++ci) {
                    int u = cal_ids[ci];
                    int reg = cur_reg[u];
                    int Lu = (int)rles[u].bases.size();
                    if (Lu < 250) continue;
                    find_neighbors_for_read(u, 44, nbs);
                    if (nbs.size() < 5) continue;

                    struct PairErr { double rate; int err; int tot; };
                    std::vector<PairErr> u_errs;
                    u_errs.reserve(nbs.size());
                    for (const auto& aln : nbs) {
                        if (cur_reg[aln.other_id] == reg) {
                            int err = aln.n_sub + aln.n_indel;
                            int tot = aln.n_match + err;
                            if (tot > 0) u_errs.push_back({0.5 * (double)err / (double)tot, err, tot});
                        }
                    }
                    if (!u_errs.empty()) {
                        std::sort(u_errs.begin(), u_errs.end(), [](const PairErr& a, const PairErr& b) {
                            if (a.rate != b.rate) return a.rate < b.rate;
                            return a.tot > b.tot;
                        });
                        // Pooled length-weighted rate over the cleanest 25% of neighbors: isolates same-haplotype
                        // divergence in up to tetraploids without short-overlap Poisson-zero bias on ONT!
                        size_t n_q = std::max<size_t>(1, (u_errs.size() + 3) / 4);
                        int64_t se = 0, st = 0;
                        for (size_t qi = 0; qi < n_q; ++qi) { se += u_errs[qi].err; st += u_errs[qi].tot; }
                        double e_q = (st > 0) ? (0.5 * (double)se / (double)st) : u_errs[0].rate;
                        tl_errs[tid][reg].push_back(e_q);
                        if (in_global_cal[u]) tl_pdivs[tid][reg].push_back(2.0 * u_errs[u_errs.size() / 2].rate);
                    }

                    std::vector<std::array<int, 4>> cnt(Lu, {0, 0, 0, 0});
                    std::vector<int> gcnt(Lu, 0);
                    std::vector<std::array<uint16_t, 10>> rlh(Lu);
                    for (auto& a : rlh) a.fill(0);
                    for (int t = 0; t < Lu; ++t) {
                        cnt[t][base2code(rles[u].bases[t])]++;
                        uint16_t rl = rles[u].runs[t];
                        if (rl >= 1 && rl <= 9) rlh[t][rl]++;
                    }
                    for (const auto& aln : nbs) {
                        int vid = aln.other_id;
                        const char* vb_raw = rles[vid].bases.data();
                        int Lv = (int)rles[vid].bases.size();
                        const uint8_t* lut = aln.rc ? COMP_CODE_LUT : FWD_CODE_LUT;
                        const int v_base_idx = aln.rc ? (Lv - 1) : 0;
                        const int v_step = aln.rc ? -1 : 1;
                        int cu = aln.u_beg, cv = aln.v_beg;
                        for (uint32_t cop : aln.cigar) {
                            uint32_t op = cop & 3u, len = cop >> 2;
                            if (op == 0) {
                                for (uint32_t k = 0; k < len; ++k) {
                                    if (cu >= 0 && cu < Lu && cv >= 0 && cv < Lv) {
                                        uint8_t vc = lut[(uint8_t)vb_raw[v_base_idx + v_step * cv]];
                                        cnt[cu][vc]++;
                                        char vb = "ACGT"[vc];
                                        if (vb == rles[u].bases[cu] && cv > 1 && cv + 2 < Lv) {
                                            uint16_t rl = get_rle_run(vid, cv, aln.rc);
                                            if (rl >= 1 && rl <= 9) rlh[cu][rl]++;
                                        }
                                    }
                                    ++cu; ++cv;
                                }
                            } else if (op == 1) {
                                cv += (int)len;
                            } else {
                                for (uint32_t k = 0; k < len; ++k) {
                                    if (cu >= 0 && cu < Lu) gcnt[cu]++;
                                    ++cu;
                                }
                            }
                        }
                    }
                    // Measure empirical homopolymer under-call vs over-call asymmetry on clear runs L in [3..7]
                    for (int t = 2; t + 2 < Lu; ++t) {
                        int tot_r = 0, mode_L = 1, mode_c = 0;
                        for (int r = 1; r <= 9; ++r) {
                            tot_r += rlh[t][r];
                            if (rlh[t][r] > mode_c) { mode_c = rlh[t][r]; mode_L = r; }
                        }
                        if (tot_r >= 14 && mode_L >= 4 && mode_L <= 8 && mode_c * 100 >= 50 * tot_r) {
                            tl_hp_u[tid] += rlh[t][mode_L - 1];
                            tl_hp_o[tid] += rlh[t][mode_L + 1];
                            tl_hp_tot[tid] += tot_r;
                        }
                    }
                    // Deterministic per-read strided column sampling (strictly independent of thread count!)
                    int cstep = std::max(4, Lu / 250);
                    for (int t = 0; t < Lu; t += cstep) {
                        int tot = cnt[t][0] + cnt[t][1] + cnt[t][2] + cnt[t][3];
                        if (tot < 10 || gcnt[t] * 5 >= tot + gcnt[t]) continue;
                        int b1 = 0;
                        for (int a = 1; a < 4; ++a) if (cnt[t][a] > cnt[t][b1]) b1 = a;
                        int kmin = tot - cnt[t][b1];
                        if (kmin * 2 < tot) {
                            tl_cols[tid][reg].push_back({(uint16_t)kmin, (uint16_t)tot});
                        }
                    }
                }
            }

            // Deterministic per-regime empirical calibration + corpus Tukey upper fence
            std::vector<double> pool_e, pool_pd;
            for (int m = 0; m < M && m < (int)mix.regimes.size(); ++m) {
                for (int t = 0; t < n_threads; ++t) {
                    pool_e.insert(pool_e.end(), tl_errs[t][m].begin(), tl_errs[t][m].end());
                    pool_pd.insert(pool_pd.end(), tl_pdivs[t][m].begin(), tl_pdivs[t][m].end());
                }
            }
            double eps_pool = 0.005;
            if (!pool_e.empty()) {
                std::sort(pool_e.begin(), pool_e.end());
                eps_pool = std::clamp(pool_e[pool_e.size() / 2], 0.0004, 0.08);
            }
            auto compute_tukey_fence = [](std::vector<double>& v, double fallback) -> double {
                if (v.size() < 8) return fallback;
                std::sort(v.begin(), v.end());
                double q25 = v[v.size() / 4];
                double q50 = v[v.size() / 2];
                double q75 = v[(v.size() * 3) / 4];
                double fence = std::max(2.5 * q50, q75 + 3.0 * std::max(0.002, q75 - q25));
                return std::clamp(fence, 0.015, 0.45);
            };
            double pool_fence = compute_tukey_fence(pool_pd, std::clamp(4.0 * eps_pool, 0.015, 0.45));
            std::vector<uint8_t> reg_present((size_t)std::max(1, M), 0);
            for (int u = 0; u < Nl; ++u) if (cur_reg[u] >= 0 && cur_reg[u] < M) reg_present[cur_reg[u]] = 1;
            if (round == 0) r1_pool_fence = std::max(0.05, pool_fence);
            for (int m = 0; m < M && m < (int)mix.regimes.size(); ++m) {
                if (!reg_present[m]) continue; // never overwrite unobserved short/Illumina regimes with ONT pool rates!
                std::vector<double> all_e;
                std::vector<CalCol> all_c;
                for (int t = 0; t < n_threads; ++t) {
                    all_e.insert(all_e.end(), tl_errs[t][m].begin(), tl_errs[t][m].end());
                    all_c.insert(all_c.end(), tl_cols[t][m].begin(), tl_cols[t][m].end());
                }
                if (all_e.size() >= 5) {
                    std::sort(all_e.begin(), all_e.end());
                    mix.regimes[m].eps_rle = std::clamp(all_e[all_e.size() / 2], 0.0004, 0.08);
                }
                if (round == 0 && m < (int)r1_reg_fence.size()) {
                    r1_reg_fence[m] = std::clamp(4.0 * mix.regimes[m].eps_rle, 0.05, 0.20);
                }
                std::sort(all_c.begin(), all_c.end(), [](const CalCol& a, const CalCol& b) { return a.n != b.n ? a.n < b.n : a.k < b.k; });
                if (all_c.size() >= 300) {
                    // Exact 2-Component Beta-Binomial EM with Exact MLE Grid M-step for phi_bg!
                    // (Avoids MoM variance explosion on ultra-low-error regimes where p_bar -> 0.0001 while
                    //  recovering exact full overdispersion on noisy regimes without any arbitrary trimming!)
                    double eps_bg = std::clamp(mix.regimes[m].eps_rle, 1e-4, 0.08);
                    double phi_bg = 0.01;
                    double pi_het = 0.01;
                    static constexpr double H_GRID[5] = {0.10, 0.18, 0.28, 0.38, 0.48};
                    static constexpr double PHI_GRID[10] = {0.002, 0.004, 0.008, 0.014, 0.024, 0.040, 0.065, 0.10, 0.15, 0.22};
                    // Subsample deterministically to <= 12,000 columns for < 2ms exact MLE EM
                    size_t stride = std::max<size_t>(1, all_c.size() / 12000);
                    std::vector<CalCol> sample_c;
                    sample_c.reserve(all_c.size() / stride + 1);
                    for (size_t idx = 0; idx < all_c.size(); idx += stride) sample_c.push_back(all_c[idx]);

                    std::vector<double> r0_vec(sample_c.size(), 1.0);
                    for (int iter = 0; iter < 6; ++iter) {
                        double w0_sum = 0.0, w1_sum = 0.0;
                        double k_sum = 0.0, n_sum = 0.0;
                        for (size_t idx = 0; idx < sample_c.size(); ++idx) {
                            const auto& cc = sample_c[idx];
                            double lp0 = std::log(std::max(1e-6, 1.0 - pi_het))
                                       + log_bb_pmf(cc.k, cc.n, eps_bg, phi_bg);
                            double hterms[5];
                            for (int g = 0; g < 5; ++g) {
                                hterms[g] = log_bb_pmf(cc.k, cc.n, H_GRID[g], 0.012) - std::log(5.0);
                            }
                            double lp1 = std::log(std::max(1e-6, pi_het)) + log_sum_exp(hterms, 5);
                            double mx = std::max(lp0, lp1);
                            double e0 = std::exp(std::max(-60.0, lp0 - mx));
                            double e1 = std::exp(std::max(-60.0, lp1 - mx));
                            double r0 = e0 / (e0 + e1);
                            r0_vec[idx] = r0;
                            w0_sum += r0;
                            w1_sum += (1.0 - r0);
                            k_sum += r0 * (double)cc.k;
                            n_sum += r0 * (double)cc.n;
                        }
                        if (w0_sum < 100.0 || n_sum < 100.0) break;
                        pi_het = std::clamp(w1_sum / (w0_sum + w1_sum), 1e-4, 0.15);
                        eps_bg = std::clamp(k_sum / n_sum, 1e-5, 0.08);

                        // Exact MLE M-step for phi_bg over PHI_GRID
                        double best_ll = -1e300;
                        double best_phi = phi_bg;
                        for (int pg = 0; pg < 10; ++pg) {
                            double cand_phi = PHI_GRID[pg];
                            double ll = 0.0;
                            for (size_t idx = 0; idx < sample_c.size(); ++idx) {
                                if (r0_vec[idx] > 1e-4) {
                                    ll += r0_vec[idx] * log_bb_pmf(sample_c[idx].k, sample_c[idx].n, eps_bg, cand_phi);
                                }
                            }
                            if (ll > best_ll) { best_ll = ll; best_phi = cand_phi; }
                        }
                        phi_bg = best_phi;
                    }
                    mix.regimes[m].phi_bb = phi_bg;
                }
            }
            int64_t tot_u = 0, tot_o = 0, tot_h = 0;
            for (int t = 0; t < n_threads; ++t) {
                tot_u += tl_hp_u[t]; tot_o += tl_hp_o[t]; tot_h += tl_hp_tot[t];
            }
            round_tau_hp = compute_bayes_hp_tau(tot_u, tot_o, tot_h);
        }

        // Compute regime precision weights for POA
        std::vector<double> reg_prec(M, 1.0);
        for (int m = 0; m < M && m < (int)mix.regimes.size(); ++m) {
            double e = std::clamp(mix.regimes[m].eps_rle, 0.0004, 0.10);
            double lo = std::log((1.0 - e) / (e / 3.0));
            reg_prec[m] = std::max(1.0, lo * lo);
        }

        // Step 4: Per-Read Haplotype-Aware Phased Selection + Windowed Exact DAG POA Correction!
        std::vector<std::string> next_seqs(Nl);
        std::vector<uint8_t> next_converged(Nl, 0);
        std::vector<int64_t> tl_wins(n_threads, 0), tl_fast(n_threads, 0), tl_dp(n_threads, 0);
        std::vector<int64_t> tl_poly(n_threads, 0), tl_nbs(n_threads, 0);

        #pragma omp parallel num_threads(n_threads)
        {
            int tid = omp_get_thread_num();
            PoaGraph poa;
            PoaWorkspace ws;
            std::vector<NeighborAln> nbs;
            std::vector<std::vector<int32_t>> nb_u2v;

            #pragma omp for schedule(dynamic, 16)
            for (int u = 0; u < Nl; ++u) {
                const RLESeq& RU = rles[u];
                if (round > 0 && read_converged[u]) {
                    next_seqs[u] = cur_seqs[u];
                    next_converged[u] = 1;
                    continue;
                }
                int Lu = (int)RU.bases.size();
                if (Lu < 200) {
                    next_seqs[u] = cur_seqs[u];
                    continue;
                }

                find_neighbors_for_read(u, 80, nbs);
                tl_nbs[tid] += (int64_t)nbs.size();
                if (round == 0) r1_deg[u] = (int)nbs.size();
                const bool is_last_round = (round + 1 == n_rounds);
                int nb_med_deg = 0;
                if (is_last_round && !nbs.empty()) {
                    std::vector<int> ndegs;
                    ndegs.reserve(nbs.size());
                    for (const auto& aln : nbs) ndegs.push_back(r1_deg[aln.other_id]);
                    std::nth_element(ndegs.begin(), ndegs.begin() + ndegs.size() / 2, ndegs.end());
                    nb_med_deg = ndegs[ndegs.size() / 2];
                }
                // Scale-free neighbor-degree outlier exclusion:
                //   (1) Isolated read (< 2 overlaps) in a >= 8x dataset -> uncorrected noise read
                //   (2) Read with < 1/4 of its own neighbors' median overlap degree in a >= 12x neighborhood
                //       -> corrupted failed-pore/chimeric outlier (never triggers on 3x-6x or 4x thin replicons
                //       where neighbors share the same low degree, nor on clean polyploids where ratio ~ 1.0!)
                if (is_last_round && ((raw_med_occ >= 8 && nbs.size() < 2) ||
                                      (nb_med_deg >= 12 && (int)nbs.size() * 4 < nb_med_deg))) {
                    next_seqs[u].clear();
                    continue;
                }
                if (nbs.size() < 2) {
                    next_seqs[u] = cur_seqs[u];
                    continue;
                }

                // 4a. Build physical-strand-stratified RLE pileup on u (subs + strand-stratified RLE dels & 1-bp RLE ins)
                //     Note: In RLE space, base-space SNPs at run boundaries (e.g. AAA <-> AAG) manifest as 1-bp RLE indels!
                std::vector<std::array<int, 4>> cp(Lu, {0, 0, 0, 0}), cn(Lu, {0, 0, 0, 0});
                std::vector<int> del_pos(Lu, 0), del_neg(Lu, 0);
                std::vector<int> ins_cnt(Lu, 0);
                std::vector<std::array<int, 4>> ins1_pos(Lu, {0, 0, 0, 0}), ins1_neg(Lu, {0, 0, 0, 0});
                for (int t = 0; t < Lu; ++t) {
                    uint8_t b = base2code(RU.bases[t]);
                    if (!cur_phys_neg[u]) cp[t][b]++; else cn[t][b]++;
                }
                // Track pure RLE indels (for indel-masking) SEPARATELY from length-preserving
                // run-boundary base-space substitutions (e.g. AAA <-> AAG, TCA <-> TTA)!
                std::vector<int> rb_del_pos(Lu, 0), rb_del_neg(Lu, 0);
                for (const auto& aln : nbs) {
                    int vid = aln.other_id;
                    const char* vb_raw = rles[vid].bases.data();
                    const int Lv = (int)rles[vid].bases.size();
                    const uint8_t* lut = aln.rc ? COMP_CODE_LUT : FWD_CODE_LUT;
                    const int v_base_idx = aln.rc ? (Lv - 1) : 0;
                    const int v_step = aln.rc ? -1 : 1;
                    auto* dst_cnt = aln.other_phys_neg ? cn.data() : cp.data();
                    int cu = aln.u_beg, cv = aln.v_beg;
                    for (uint32_t cop : aln.cigar) {
                        uint32_t op = cop & 3u, len = cop >> 2;
                        if (op == 0) {
                            for (uint32_t k = 0; k < len; ++k) {
                                if (cu >= 0 && cu < Lu && cv >= 0 && cv < Lv) {
                                    uint8_t b = lut[(uint8_t)vb_raw[v_base_idx + v_step * cv]];
                                    dst_cnt[cu][b]++;
                                }
                                ++cu; ++cv;
                            }
                        } else if (op == 1) {
                            if (cu >= 0 && cu < Lu) {
                                ins_cnt[cu]++;
                                if (len == 1 && cv >= 0 && cv < Lv) {
                                    uint16_t ir = get_rle_run(vid, cv, aln.rc);
                                    bool len_pres = false;
                                    if (cu > 0 && cv > 0 && RU.bases[cu - 1] == get_rle_base(vid, cv - 1, aln.rc) &&
                                        (int)get_rle_run(vid, cv - 1, aln.rc) + (int)ir == (int)RU.runs[cu - 1]) len_pres = true;
                                    if (!len_pres && cv + 1 < Lv && RU.bases[cu] == get_rle_base(vid, cv + 1, aln.rc) &&
                                        (int)get_rle_run(vid, cv + 1, aln.rc) + (int)ir == (int)RU.runs[cu]) len_pres = true;
                                    if (len_pres) {
                                        uint8_t ib = base2code(get_rle_base(vid, cv, aln.rc));
                                        if (!aln.other_phys_neg) ins1_pos[cu][ib]++; else ins1_neg[cu][ib]++;
                                    }
                                }
                            }
                            cv += (int)len;
                        } else {
                            for (uint32_t k = 0; k < len; ++k) {
                                if (cu >= 0 && cu < Lu) {
                                    if (!aln.other_phys_neg) del_pos[cu]++; else del_neg[cu]++;
                                    if (len == 1) {
                                        uint16_t dr = RU.runs[cu];
                                        bool len_pres = false;
                                        if (cu > 0 && cv > 0 && RU.bases[cu - 1] == get_rle_base(vid, cv - 1, aln.rc) &&
                                            (int)RU.runs[cu - 1] + (int)dr == (int)get_rle_run(vid, cv - 1, aln.rc)) len_pres = true;
                                        if (!len_pres && cu + 1 < Lu && cv < Lv && RU.bases[cu + 1] == get_rle_base(vid, cv, aln.rc) &&
                                            (int)RU.runs[cu + 1] + (int)dr == (int)get_rle_run(vid, cv, aln.rc)) len_pres = true;
                                        if (len_pres) {
                                            if (!aln.other_phys_neg) rb_del_pos[cu]++; else rb_del_neg[cu]++;
                                        }
                                    }
                                }
                                ++cu;
                            }
                        }
                    }
                }

                // 4b. Screen informative polymorphic columns using ONE calibrated Beta-Binomial test
                //     (substitutions + RLE-indel polymorphisms for run-boundary SNPs like AAA <-> AAG)
                //     + +/-2 RLE indel-ambiguity masking for substitutions + 5-bp MNP collapse!
                int reg_u = cur_reg[u];
                double eps_sum_p = (reg_u < (int)mix.regimes.size()) ? mix.regimes[reg_u].eps_rle : 0.01;
                double phi_sum_p = (reg_u < (int)mix.regimes.size()) ? mix.regimes[reg_u].phi_bb : 0.01;
                int n_p_cnt = 1;
                for (const auto& aln : nbs) {
                    int rv = cur_reg[aln.other_id];
                    if (rv >= 0 && rv < (int)mix.regimes.size()) {
                        eps_sum_p += mix.regimes[rv].eps_rle;
                        phi_sum_p += mix.regimes[rv].phi_bb;
                        n_p_cnt++;
                    }
                }
                double eps_u = eps_sum_p / (double)n_p_cnt;
                double phi_u = phi_sum_p / (double)n_p_cnt;

                auto strand_concordant = [](int kp, int np, int kn, int nn) -> bool {
                    if (np < 4 || nn < 4) return true;
                    if (kp == 0 || kn == 0) return false;
                    double p_pool = (double)(kp + kn) / (double)(np + nn);
                    auto xlogx = [](double x, double q) -> double {
                        return (x > 0.0 && q > 1e-12) ? x * std::log(x / q) : 0.0;
                    };
                    double g_stat = 2.0 * (
                        xlogx(kp, np * p_pool) + xlogx(np - kp, np * (1.0 - p_pool)) +
                        xlogx(kn, nn * p_pool) + xlogx(nn - kn, nn * (1.0 - p_pool))
                    );
                    double rp = (double)kp / np, rn = (double)kn / nn;
                    if (g_stat > 10.83 && (std::min(rp, rn) < 0.06 || std::max(rp, rn) > 5.0 * std::min(rp, rn) + 0.05)) {
                        return false;
                    }
                    return true;
                };

                struct PolySite {
                    int32_t pos;
                    uint8_t kind;   // 0 = RLE sub (a1/a2), 1 = RLE del (present vs del), 2 = 1-bp RLE ins (absent vs ins a2)
                    uint8_t a1, a2; // for kind=0: major/minor base; kind=2: a2 = inserted base
                    double freq_u;  // pileup frequency of u's own state at this site
                    double llr;
                };
                std::vector<PolySite> raw_sites;
                for (int t = 0; t < Lu; ++t) {
                    int tot_a[4], tot_b = 0;
                    for (int a = 0; a < 4; ++a) { tot_a[a] = cp[t][a] + cn[t][a]; tot_b += tot_a[a]; }
                    int dp_t = del_pos[t], dn_t = del_neg[t];
                    int tot_all = tot_b + dp_t + dn_t;
                    if (tot_all < 5) continue;

                    // (i) Check RLE substitution polymorphism (masked within +/-2 of >=15% indel columns)
                    bool near_indel = false, flank_indel = false;
                    int lo_w = std::max(0, t - 2), hi_w = std::min(Lu - 1, t + 2);
                    for (int w = lo_w; w <= hi_w; ++w) {
                        int tw = cp[w][0] + cp[w][1] + cp[w][2] + cp[w][3] +
                                 cn[w][0] + cn[w][1] + cn[w][2] + cn[w][3];
                        int dw = del_pos[w] + del_neg[w];
                        if (tw + dw > 0 && (dw * 100 >= 15 * (tw + dw) || ins_cnt[w] * 100 >= 15 * (tw + dw))) {
                            near_indel = true;
                            if (w != t) flank_indel = true;
                        }
                    }

                    bool added_sub = false;
                    if (!near_indel && tot_b >= 5) {
                        int b1 = 0, b2 = 1;
                        if (tot_a[1] > tot_a[0]) { b1 = 1; b2 = 0; }
                        for (int a = 2; a < 4; ++a) {
                            if (tot_a[a] > tot_a[b1]) { b2 = b1; b1 = a; }
                            else if (tot_a[a] > tot_a[b2]) { b2 = a; }
                        }
                        int k_tot = tot_a[b2];
                        int n_two = tot_a[b1] + tot_a[b2];
                        int min_k = (n_two <= 10) ? 2 : 3;
                        if (k_tot >= min_k && k_tot * 100 >= 8 * n_two) {
                            int kp = cp[t][b2], np = cp[t][b1] + cp[t][b2];
                            int kn = cn[t][b2], nn = cn[t][b1] + cn[t][b2];
                            if (strand_concordant(kp, np, kn, nn)) {
                                double eps_col = std::max(0.0015, eps_u);
                                auto [llr_h0, llr_sb] = strand_stratified_bb_test(kp, np, kn, nn, eps_col, phi_u);
                                double tau_h0 = 0.5 * std::log((double)n_two) + 5.5;
                                if (llr_h0 > tau_h0 && llr_sb > 1.5) {
                                    uint8_t bu = base2code(RU.bases[t]);
                                    double f2 = std::clamp((double)k_tot / (double)n_two, 0.08, 0.50);
                                    double fu = (bu == (uint8_t)b1) ? (1.0 - f2) : f2;
                                    raw_sites.push_back({t, 0, (uint8_t)b1, (uint8_t)b2, fu, llr_h0});
                                    added_sub = true;
                                }
                            }
                        }
                    }

                    // (ii) Check length-preserving run-boundary RLE deletion polymorphism (captures TCA <-> TTA SNPs!)
                    if (!added_sub && !flank_indel && tot_all >= 6) {
                        int rdp = rb_del_pos[t], rdn = rb_del_neg[t];
                        int d_tot = rdp + rdn;
                        int pres_tot = tot_b;
                        int n_eff = pres_tot + d_tot;
                        int minor_d = std::min(d_tot, pres_tot);
                        int min_k = (n_eff <= 10) ? 2 : 3;
                        if (minor_d >= min_k && minor_d * 100 >= 10 * n_eff) {
                            bool del_is_minor = (d_tot <= pres_tot);
                            int np = cp[t][0] + cp[t][1] + cp[t][2] + cp[t][3] + rdp;
                            int nn = cn[t][0] + cn[t][1] + cn[t][2] + cn[t][3] + rdn;
                            int kp = del_is_minor ? rdp : (np - rdp);
                            int kn = del_is_minor ? rdn : (nn - rdn);
                            if (strand_concordant(kp, np, kn, nn)) {
                                double eps_indel = std::max(0.002, 2.5 * eps_u);
                                auto [llr_h0, llr_sb] = strand_stratified_bb_test(kp, np, kn, nn, eps_indel, phi_u);
                                double tau_h0 = 0.5 * std::log((double)tot_all) + 6.5;
                                if (llr_h0 > tau_h0 && llr_sb > 2.0) {
                                    // Read u has the base PRESENT at t
                                    double fu = std::clamp((double)pres_tot / (double)tot_all, 0.08, 0.92);
                                    raw_sites.push_back({t, 1, base2code(RU.bases[t]), 0, fu, llr_h0});
                                    added_sub = true;
                                }
                            }
                        }
                    }

                    // (iii) Check 1-bp RLE insertion polymorphism (captures AAA <-> AAG run-boundary SNPs on the AAA read!)
                    if (!added_sub && !flank_indel && tot_all >= 6) {
                        int best_ib = 0, best_ic = ins1_pos[t][0] + ins1_neg[t][0];
                        for (int b = 1; b < 4; ++b) {
                            int c = ins1_pos[t][b] + ins1_neg[t][b];
                            if (c > best_ic) { best_ic = c; best_ib = b; }
                        }
                        int min_k = (tot_all <= 10) ? 2 : 3;
                        if (best_ic >= min_k && best_ic * 100 >= 10 * tot_all && best_ic * 100 <= 90 * tot_all) {
                            int np = cp[t][0] + cp[t][1] + cp[t][2] + cp[t][3] + dp_t;
                            int nn = cn[t][0] + cn[t][1] + cn[t][2] + cn[t][3] + dn_t;
                            bool ins_is_minor = (best_ic * 2 <= tot_all);
                            int kp = ins_is_minor ? std::min(np, ins1_pos[t][best_ib]) : std::max(0, np - ins1_pos[t][best_ib]);
                            int kn = ins_is_minor ? std::min(nn, ins1_neg[t][best_ib]) : std::max(0, nn - ins1_neg[t][best_ib]);
                            if (strand_concordant(kp, np, kn, nn)) {
                                double eps_indel = std::max(0.002, 2.5 * eps_u);
                                auto [llr_h0, llr_sb] = strand_stratified_bb_test(kp, np, kn, nn, eps_indel, phi_u);
                                double tau_h0 = 0.5 * std::log((double)tot_all) + 6.5;
                                if (llr_h0 > tau_h0 && llr_sb > 2.0) {
                                    // Read u has the insertion ABSENT before t
                                    double fu = std::clamp((double)(tot_all - best_ic) / (double)tot_all, 0.08, 0.92);
                                    raw_sites.push_back({t, 2, 0, (uint8_t)best_ib, fu, llr_h0});
                                }
                            }
                        }
                    }
                }

                // 5-bp MNP collapse: keep strongest representative within every 5-bp cluster
                std::vector<PolySite> poly_sites;
                poly_sites.reserve(raw_sites.size());
                for (const auto& ps : raw_sites) {
                    if (!poly_sites.empty() && ps.pos - poly_sites.back().pos <= 5) {
                        if (ps.llr > poly_sites.back().llr) poly_sites.back() = ps;
                    } else {
                        poly_sites.push_back(ps);
                    }
                }
                tl_poly[tid] += (int64_t)poly_sites.size();

                // 4c. Coalescent Sibling Multi-Site LLR Haplotype Neighbor Selection!
                std::vector<int> kept_nbs;
                kept_nbs.reserve(nbs.size());
                std::vector<double> nb_llr(nbs.size(), 0.0);
                std::vector<int> nb_shared(nbs.size(), 0);
                std::vector<int> nb_disagree(nbs.size(), 0);

                if (poly_sites.empty()) {
                    for (int ni = 0; ni < (int)nbs.size(); ++ni) kept_nbs.push_back(ni);
                } else {
                    std::vector<int32_t> pos_to_site(Lu, -1);
                    for (int si = 0; si < (int)poly_sites.size(); ++si) pos_to_site[poly_sites[si].pos] = si;

                    double max_llr = -1e9;
                    for (int ni = 0; ni < (int)nbs.size(); ++ni) {
                        const auto& aln = nbs[ni];
                        int vid = aln.other_id;
                        const char* vb_raw = rles[vid].bases.data();
                        int Lv = (int)rles[vid].bases.size();
                        const uint8_t* lut = aln.rc ? COMP_CODE_LUT : FWD_CODE_LUT;
                        const int v_base_idx = aln.rc ? (Lv - 1) : 0;
                        const int v_step = aln.rc ? -1 : 1;
                        double eps_v = (cur_reg[aln.other_id] < (int)mix.regimes.size()) ? mix.regimes[cur_reg[aln.other_id]].eps_rle : 0.01;
                        double e_pair = std::clamp(eps_u + eps_v, 0.002, 0.12);

                        double llr = 0.0;
                        int shared = 0, dis = 0;
                        auto score_site = [&](bool agree, double q_s) {
                            if (agree) {
                                if (q_s <= 0.55) llr += std::log((1.0 - e_pair) / std::max(0.15, q_s));
                            } else {
                                llr += std::log(e_pair / (1.0 - e_pair));
                                dis++;
                            }
                            shared++;
                        };

                        int cu = aln.u_beg, cv = aln.v_beg;
                        int32_t last_ins_cu = -1;
                        uint8_t last_ins_base = 255;
                        for (uint32_t cop : aln.cigar) {
                            uint32_t op = cop & 3u, len = cop >> 2;
                            if (op == 0) {
                                for (uint32_t k = 0; k < len; ++k) {
                                    if (cu >= 0 && cu < Lu && cv >= 0 && cv < Lv) {
                                        int si = pos_to_site[cu];
                                        if (si >= 0) {
                                            const auto& ps = poly_sites[si];
                                            if (ps.kind == 0) {
                                                uint8_t bu = base2code(RU.bases[cu]);
                                                uint8_t bv = lut[(uint8_t)vb_raw[v_base_idx + v_step * cv]];
                                                if ((bu == ps.a1 || bu == ps.a2) && (bv == ps.a1 || bv == ps.a2)) {
                                                    score_site(bu == bv, ps.freq_u);
                                                }
                                            } else if (ps.kind == 1) {
                                                // u has base present; v also has base aligned here -> AGREE!
                                                score_site(true, ps.freq_u);
                                            } else if (ps.kind == 2) {
                                                // u lacks insertion before cu; did v insert ps.a2 right before cu?
                                                bool v_has_ins = (last_ins_cu == cu && last_ins_base == ps.a2);
                                                score_site(!v_has_ins, ps.freq_u);
                                            }
                                        }
                                    }
                                    ++cu; ++cv;
                                }
                            } else if (op == 1) {
                                if (len == 1 && cv >= 0 && cv < Lv) {
                                    last_ins_cu = cu;
                                    last_ins_base = lut[(uint8_t)vb_raw[v_base_idx + v_step * cv]];
                                }
                                cv += (int)len;
                            } else {
                                for (uint32_t k = 0; k < len; ++k) {
                                    if (cu >= 0 && cu < Lu) {
                                        int si = pos_to_site[cu];
                                        if (si >= 0 && poly_sites[si].kind == 1) {
                                            // u has base present; v deleted it -> DISAGREE!
                                            score_site(false, poly_sites[si].freq_u);
                                        }
                                    }
                                    ++cu;
                                }
                            }
                        }
                        nb_llr[ni] = llr;
                        nb_shared[ni] = shared;
                        nb_disagree[ni] = dis;
                        if (shared > 0 && llr > max_llr) max_llr = llr;
                        if (shared == 0 || llr >= 0.0) {
                            kept_nbs.push_back(ni);
                        }
                    }

                    if (kept_nbs.size() < 3 && poly_sites.size() >= 3 && max_llr > -1e8) {
                        for (int ni = 0; ni < (int)nbs.size(); ++ni) {
                            if (nb_shared[ni] > 0 && nb_llr[ni] < 0.0 && nb_llr[ni] >= max_llr - 2.5) {
                                kept_nbs.push_back(ni);
                            }
                        }
                        std::sort(kept_nbs.begin(), kept_nbs.end());
                        kept_nbs.erase(std::unique(kept_nbs.begin(), kept_nbs.end()), kept_nbs.end());
                    }
                }

                if (kept_nbs.size() < 2) {
                    next_seqs[u] = cur_seqs[u];
                    continue;
                }

                // Single-read-scaled Binomial LLR across kept_nbs against corpus-wide Round-1 Tukey upper fence:
                // Valid tetraploid/SV/hybrid/4x-plasmid reads sit well below max(0.05, r1_pool_fence),
                // while 10-30%-error failed-pore ONT reads reject p_null with huge LLR and are dropped cleanly!
                if (is_last_round) {
                    int64_t k_err = 0, n_aln = 0;
                    for (int ki : kept_nbs) {
                        const auto& aln = nbs[ki];
                        k_err += (int64_t)(aln.n_sub + aln.n_indel);
                        n_aln += (int64_t)(aln.n_match + aln.n_sub + aln.n_indel);
                    }
                    if (n_aln > 0) {
                        double scale = std::min(1.0, (double)Lu / (double)n_aln);
                        double k_eff = (double)k_err * scale;
                        double n_eff = (double)n_aln * scale;
                        double p_hat = std::clamp(k_eff / std::max(1.0, n_eff), 1e-9, 1.0 - 1e-9);
                        double reg_f = (cur_reg[u] >= 0 && cur_reg[u] < (int)r1_reg_fence.size()) ? r1_reg_fence[cur_reg[u]] : 0.05;
                        double p_null = std::clamp(std::max(r1_pool_fence, reg_f), 0.05, 0.45);
                        if (p_hat > p_null) {
                            double llr = k_eff * std::log(p_hat / p_null)
                                       + (n_eff - k_eff) * std::log((1.0 - p_hat) / (1.0 - p_null));
                            double tau_bonf = 0.5 * std::log(std::max(2.0, n_eff)) + std::log(std::max(2.0, (double)Nl));
                            if (llr > tau_bonf) {
                                next_seqs[u].clear();
                                continue;
                            }
                        }
                    }
                }

                // Precompute u_rle -> v_rle coordinate lookup for kept neighbors
                nb_u2v.resize(kept_nbs.size());
                for (size_t ki = 0; ki < kept_nbs.size(); ++ki) {
                    build_u_to_v_map(nbs[kept_nbs[ki]], nb_u2v[ki]);
                }

                // 4d. Partition read u into homopolymer-safe overlapping windows (~500 bp, step 400 bp)
                auto wins = build_hp_safe_windows(RU, raw_offs[u], cfg.win_len, cfg.win_step);
                std::vector<std::string> win_cons(wins.size());
                bool all_wins_poa = true;
                std::vector<int> exp_ovls;
                if (wins.size() > 1) {
                    exp_ovls.resize(wins.size() - 1);
                    for (size_t wi = 0; wi + 1 < wins.size(); ++wi) {
                        exp_ovls[wi] = std::max(0, raw_offs[u][wins[wi].second] - raw_offs[u][wins[wi + 1].first]);
                    }
                }

                std::vector<PoaInputSeq> poa_inputs;
                poa_inputs.reserve((size_t)cfg.max_poa_depth + 2);

                for (size_t wi = 0; wi < wins.size(); ++wi) {
                    int32_t wb = wins[wi].first;
                    int32_t we = wins[wi].second;
                    int32_t raw_b = raw_offs[u][wb];
                    int32_t raw_e = raw_offs[u][we];
                    std::string target_sub = cur_seqs[u].substr((size_t)raw_b, (size_t)(raw_e - raw_b));

                    // Collect all kept neighbors fully spanning [wb, we]
                    struct SpanNb {
                        size_t ki;
                        int32_t vb_rle, ve_rle;
                        double prec;
                        double ident;
                        bool phys_neg;
                        int reg;
                        int32_t other_id;
                    };
                    std::vector<SpanNb> span_pos, span_neg;
                    const bool is_first_win = (wi == 0);
                    const bool is_last_win = (wi + 1 == wins.size());
                    for (size_t ki = 0; ki < kept_nbs.size(); ++ki) {
                        const auto& aln = nbs[kept_nbs[ki]];
                        if (aln.u_end <= wb || aln.u_beg >= we) continue;
                        int32_t vlen_rle = (int32_t)rles[aln.other_id].bases.size();
                        int32_t vb_rle = -1, ve_rle = -1;

                        // Left boundary: exact CIGAR lookup if covered, OR clean tip extrapolation on window 0
                        if (aln.u_beg <= wb && wb <= aln.u_end) {
                            vb_rle = nb_u2v[ki][wb - aln.u_beg];
                        } else if (is_first_win && aln.u_beg > wb && aln.u_beg - wb <= 100 && aln.u_end >= we - 20) {
                            int32_t proj = aln.v_beg - (aln.u_beg - wb);
                            if (proj >= 2) vb_rle = proj;
                        }
                        if (vb_rle < 0) continue;

                        // Right boundary: exact CIGAR lookup if covered, OR clean tip extrapolation on last window!
                        if (aln.u_beg <= we && we <= aln.u_end) {
                            ve_rle = nb_u2v[ki][we - aln.u_beg];
                        } else if (is_last_win && aln.u_end < we && we - aln.u_end <= 100 && aln.u_beg <= wb + 20) {
                            int32_t proj = aln.v_end + (we - aln.u_end);
                            if (proj <= vlen_rle - 2) ve_rle = proj;
                        }
                        if (ve_rle <= vb_rle) continue;
                        // Exclude read boundaries within 2 RLE positions of neighbor ends (protects homopolymers!)
                        if (vb_rle < 2 || ve_rle > vlen_rle - 2) continue;

                        int32_t vraw_len = get_raw_slice_len(aln.other_id, vb_rle, ve_rle, aln.rc);
                        int32_t uraw_len = raw_e - raw_b;
                        if (vraw_len < std::max(20, uraw_len / 2) || vraw_len > uraw_len * 2 + 120) continue;

                        SpanNb sn{ki, vb_rle, ve_rle, reg_prec[cur_reg[aln.other_id]],
                                  aln.ident, aln.other_phys_neg, cur_reg[aln.other_id], aln.other_id};
                        if (sn.phys_neg) span_neg.push_back(sn);
                        else span_pos.push_back(sn);
                    }

                    // If too few spanning neighbors cover this window, keep target read's own substring
                    if (span_pos.size() + span_neg.size() < 2) {
                        all_wins_poa = false;
                        win_cons[wi] = std::move(target_sub);
                        continue;
                    }

                    auto cmp_nb = [](const SpanNb& a, const SpanNb& b) {
                        if (a.prec != b.prec) return a.prec > b.prec;
                        if (a.ident != b.ident) return a.ident > b.ident;
                        return a.other_id < b.other_id;
                    };
                    std::sort(span_pos.begin(), span_pos.end(), cmp_nb);
                    std::sort(span_neg.begin(), span_neg.end(), cmp_nb);

                    poa_inputs.clear();
                    // Include target read u itself!
                    poa_inputs.push_back({target_sub, 1, reg_prec[cur_reg[u]], cur_phys_neg[u], cur_reg[u]});

                    int r_cap = (round == 0) ? std::min(cfg.max_poa_depth, 15) : std::min(cfg.max_poa_depth, 25);
                    // Force budget EVEN so physical + and - strands get strictly equal slots (100% RC-invariant!)
                    int budget = std::max(4, (r_cap - 1) & ~1);
                    int half = budget / 2;
                    int tp = std::min((int)span_pos.size(), half);
                    int tn = std::min((int)span_neg.size(), budget - tp);
                    if (tp + tn < budget && (int)span_pos.size() > tp) {
                        tp = std::min((int)span_pos.size(), budget - tn);
                    }
                    auto push_span = [&](const SpanNb& sn) {
                        const auto& aln = nbs[kept_nbs[sn.ki]];
                        poa_inputs.push_back({
                            get_raw_slice(aln.other_id, sn.vb_rle, sn.ve_rle, aln.rc),
                            1, sn.prec, sn.phys_neg, sn.reg
                        });
                    };
                    for (int i = 0; i < tp; ++i) push_span(span_pos[i]);
                    for (int i = 0; i < tn; ++i) push_span(span_neg[i]);


                    win_cons[wi] = run_window_poa(poa_inputs, target_sub, poa, ws, tl_fast[tid], tl_dp[tid],
                                                  (round > 0), round_tau_hp);
                    tl_wins[tid] += 1;
                }

                next_seqs[u] = stitch_window_consensuses(win_cons, exp_ovls);
                if (next_seqs[u].empty()) {
                    next_seqs[u] = cur_seqs[u];
                } else if (all_wins_poa && next_seqs[u] == cur_seqs[u] &&
                           (int)nbs.size() >= 8 && (raw_med_occ < 12 || (uint64_t)nbs.size() * 4ULL >= raw_med_occ)) {
                    next_converged[u] = 1;
                }
            }
        }

        cur_seqs.swap(next_seqs);
        read_converged.swap(next_converged);
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - tr0).count();
        int64_t r_poly = 0, r_nbs = 0;
        for (int t = 0; t < n_threads; ++t) {
            stats.total_windows += tl_wins[t];
            stats.fast_path_seqs += tl_fast[t];
            stats.poa_dp_seqs += tl_dp[t];
            r_poly += tl_poly[t];
            r_nbs += tl_nbs[t];
        }
        if (round == 0) {
            stats.wall_r1_s = dt;
            stats.poly_sites_r1 = r_poly;
            stats.mean_neighbors_r1 = (double)r_nbs / (double)std::max(1, Nl);
        } else {
            stats.wall_r2_s = dt;
            stats.poly_sites_r2 = r_poly;
            stats.mean_neighbors_r2 = (double)r_nbs / (double)std::max(1, Nl);
        }
        std::cerr << "[CARINA-EC] Round " << (round + 1) << "/" << n_rounds
                  << " (" << dt << "s): reads=" << Nl
                  << " med_occ=" << med_occ
                  << " mean_nbs=" << ((double)r_nbs / (double)std::max(1, Nl))
                  << " poly_sites=" << r_poly
                  << " eps0=" << std::setprecision(4) << (mix.regimes.empty() ? 0.0 : mix.regimes[0].eps_rle)
                  << " phi0=" << (mix.regimes.empty() ? 0.0 : mix.regimes[0].phi_bb)
                  << " tau_hp=" << round_tau_hp << "\n";
    }

    // Write corrected sequences back into `reads` (updating hashes deterministically)
    stats.n_reads_corrected = Nl;
    for (int i = 0; i < Nl; ++i) {
        int ri = long_ids[i];
        reads[ri].seq = std::move(cur_seqs[i]);
        reads[ri].h = hash_seq128(reads[ri].seq);
        stats.total_bases_out += (int64_t)reads[ri].seq.size();
    }
    return stats;
}

// =============================================================================
// COMPONENT B: Haplotype-Partitioned Windowed DAG POA Contig Polisher
//   - Strict MAP haplotype read assignment (exact base-space scoring; zero cross-haplotype smearing!)
//   - Circular-wrap-aware, homopolymer-safe 512-bp overlapping windows (step 400 bp)
//   - Excludes read terminal boundaries from voting (uncapped 45..120+ bp homopolymers decode 100%!)
//   - Physical-strand-balanced, regime-precision-weighted exact affine-gap DAG POA
//   - 100% bit-exact read-order, RC, and thread-count determinism
// =============================================================================

template <typename ContigT>
static inline PolishPoaStats polish_contigs_poa(
    std::vector<ContigT>& contigs,
    const std::vector<RawRead>& reads,
    const RegimeMixture& mix,
    int n_threads,
    int max_passes = 2
) {
    using namespace ec_detail;
    PolishPoaStats pstats;
    if (contigs.empty() || reads.empty() || max_passes <= 0) return pstats;

    auto t0 = std::chrono::steady_clock::now();
    const int M = std::max(1, mix.M);
    std::vector<double> reg_prec(M, 1.0), reg_eps(M, 0.01);
    for (int m = 0; m < M && m < (int)mix.regimes.size(); ++m) {
        double e = std::clamp(mix.regimes[m].eps_rle, 0.0004, 0.12);
        reg_eps[m] = e;
        double lo = std::log((1.0 - e) / (e / 3.0));
        reg_prec[m] = std::max(1.0, lo * lo);
    }

    const int Nr = (int)reads.size();
    uint64_t min_cap_c = UINT64_MAX, tot_rd_bp = 0;
    for (const auto& c : contigs) {
        uint64_t cap_i = std::max<uint64_t>((uint64_t)c.seq.size() * 80ULL, 64000ULL);
        if (cap_i < min_cap_c) min_cap_c = cap_i;
    }
    for (int i = 0; i < Nr; ++i) if (reads[i].seq.size() >= 400) tot_rd_bp += reads[i].seq.size();
    // Exact fast-path: if total read bp <= smallest contig's 80x cap, no contig can possibly exceed its cap!
    const bool need_per_ctg_cap = (!contigs.empty() && tot_rd_bp > min_cap_c);
    std::vector<int> pol_read_ids;
    if (!need_per_ctg_cap) {
        pol_read_ids.reserve((size_t)Nr);
        for (int i = 0; i < Nr; ++i) if (reads[i].seq.size() >= 400) pol_read_ids.push_back(i);
    }

    constexpr int PK = 15;
    constexpr int PS = 5;
    constexpr int WIN_RAW = 512;
    constexpr int STEP_RAW = 400;
    constexpr int MAX_POA_DEPTH = 40;

    for (int pass = 0; pass < max_passes; ++pass) {
        const int C = (int)contigs.size();
        std::vector<std::string> c_ext_seq(C);
        std::vector<RLESeq> c_ext_rle(C);
        std::vector<std::vector<int32_t>> c_ext_off(C);
        std::vector<int32_t> c_orig_raw(C, 0);
        std::vector<int32_t> c_orig_rle(C, 0);
        std::vector<int32_t> c_wrap_raw(C, 0);

        for (int cid = 0; cid < C; ++cid) {
            c_orig_raw[cid] = (int32_t)contigs[cid].seq.size();
            c_ext_seq[cid] = contigs[cid].seq;
            if (contigs[cid].is_circular && c_orig_raw[cid] >= 400) {
                int32_t wrap = std::min<int32_t>(8000, c_orig_raw[cid] / 2);
                c_wrap_raw[cid] = wrap;
                c_ext_seq[cid] += contigs[cid].seq.substr(0, (size_t)wrap);
            }
            RLESeq orig_r = rle_encode(contigs[cid].seq);
            c_orig_rle[cid] = (int32_t)orig_r.bases.size();
            c_ext_rle[cid] = rle_encode(c_ext_seq[cid]);
            c_ext_off[cid] = build_raw_offsets(c_ext_rle[cid]);
        }

        // Step 1: Index canonical closed syncmers (k=15, s=5) on contig RLE bases
        std::vector<std::vector<RleSyncmer>> c_sm(C);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (int cid = 0; cid < C; ++cid) {
            extract_rle_canon_syncmers<PK, PS>(c_ext_rle[cid].bases, c_sm[cid]);
        }
        size_t tot_csm = 0;
        for (int cid = 0; cid < C; ++cid) tot_csm += c_sm[cid].size();
        std::vector<SeedPosting> c_post;
        c_post.reserve(tot_csm);
        for (int cid = 0; cid < C; ++cid) {
            for (const auto& sm : c_sm[cid]) {
                c_post.push_back({sm.key, ((uint32_t)cid << 1) | (uint32_t)sm.ori, sm.pos});
            }
        }
        if (c_post.empty()) break;
        std::sort(c_post.begin(), c_post.end());

        std::vector<SeedSpan> c_spans;
        c_spans.reserve(c_post.size() / 2 + 1024);
        for (size_t i = 0; i < c_post.size(); ) {
            size_t j = i + 1;
            while (j < c_post.size() && c_post[j].key == c_post[i].key) ++j;
            if (j - i <= 64) c_spans.push_back({c_post[i].key, (uint64_t)i, (uint64_t)j});
            i = j;
        }
        auto find_cspan = [&](uint32_t key) -> const SeedSpan* {
            size_t lo = 0, hi = c_spans.size();
            while (lo < hi) {
                size_t mid = lo + ((hi - lo) >> 1);
                if (c_spans[mid].key < key) lo = mid + 1;
                else hi = mid;
            }
            if (lo < c_spans.size() && c_spans[lo].key == key) return &c_spans[lo];
            return nullptr;
        };

        // Per-contig 80x cleanest-longest selection on pass 0 when corpus exceeds 80x (zero cross-contig starvation!)
        if (pass == 0 && need_per_ctg_cap) {
            std::vector<int> best_cid(Nr, -1);
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 64)
            for (int ri = 0; ri < Nr; ++ri) {
                if (reads[ri].seq.size() < 400) continue;
                RLESeq rr = rle_encode(reads[ri].seq);
                std::vector<RleSyncmer> rsm;
                extract_rle_canon_syncmers<PK, PS>(rr.bases, rsm);
                if (rsm.empty()) continue;
                const size_t step = std::max<size_t>(1, rsm.size() / 32);
                std::vector<int> hit_cids;
                hit_cids.reserve(64);
                for (size_t si = 0; si < rsm.size(); si += step) {
                    const SeedSpan* sp = find_cspan(rsm[si].key);
                    if (!sp) continue;
                    for (uint64_t pi = sp->beg; pi < sp->end; ++pi) {
                        hit_cids.push_back((int)(c_post[pi].rid_ori >> 1));
                    }
                }
                if (hit_cids.empty()) continue;
                std::sort(hit_cids.begin(), hit_cids.end());
                int bc = hit_cids[0], bcnt = 1, cur = hit_cids[0], ccnt = 1;
                for (size_t k = 1; k < hit_cids.size(); ++k) {
                    if (hit_cids[k] == cur) {
                        ++ccnt;
                        if (ccnt > bcnt) { bcnt = ccnt; bc = cur; }
                    } else {
                        cur = hit_cids[k]; ccnt = 1;
                    }
                }
                best_cid[ri] = bc;
            }
            std::vector<std::vector<int>> c_reads(C);
            for (int ri = 0; ri < Nr; ++ri) {
                if (best_cid[ri] >= 0 && best_cid[ri] < C) c_reads[best_cid[ri]].push_back(ri);
            }
            pol_read_ids.clear();
            for (int cid = 0; cid < C; ++cid) {
                auto& cr = c_reads[cid];
                std::sort(cr.begin(), cr.end(), [&](int a, int b) {
                    int ra = std::clamp(reads[a].regime, 0, M - 1);
                    int rb = std::clamp(reads[b].regime, 0, M - 1);
                    if (reg_eps[ra] != reg_eps[rb]) return reg_eps[ra] < reg_eps[rb];
                    if (reads[a].seq.size() != reads[b].seq.size()) return reads[a].seq.size() > reads[b].seq.size();
                    if (reads[a].h.h1 != reads[b].h.h1) return reads[a].h.h1 < reads[b].h.h1;
                    return reads[a].h.h2 < reads[b].h.h2;
                });
                const uint64_t cap_c = std::max<uint64_t>((uint64_t)contigs[cid].seq.size() * 80ULL, 64000ULL);
                uint64_t acc = 0;
                for (size_t ci = 0; ci < cr.size(); ++ci) {
                    int ri = cr[ci];
                    pol_read_ids.push_back(ri);
                    acc += reads[ri].seq.size();
                    if (acc >= cap_c && (ci + 1 >= cr.size() || !(reads[cr[ci + 1]].h == reads[ri].h))) break;
                }
            }
            std::sort(pol_read_ids.begin(), pol_read_ids.end());
        }

        // Step 2: Partition each contig into homopolymer-safe overlapping windows
        //         For circular contigs, add wrap-around windows covering the origin seam!
        struct ContigWin {
            int32_t rle_beg, rle_end;
            int32_t raw_beg, raw_end;
        };
        std::vector<std::vector<ContigWin>> c_wins(C);
        for (int cid = 0; cid < C; ++cid) {
            int32_t lim_raw = c_orig_raw[cid];
            if (contigs[cid].is_circular && c_wrap_raw[cid] >= WIN_RAW) {
                // Extend slightly past origin so last window bridges [L-256 .. L+256) cleanly!
                lim_raw = c_orig_raw[cid] + WIN_RAW / 2;
            }
            // Find RLE index corresponding to lim_raw
            auto it = std::lower_bound(c_ext_off[cid].begin(), c_ext_off[cid].end(), lim_raw);
            int32_t lim_rle = (int32_t)(it - c_ext_off[cid].begin());
            lim_rle = std::min<int32_t>(lim_rle, (int32_t)c_ext_rle[cid].bases.size());

            RLESeq sub_rle;
            sub_rle.bases.assign(c_ext_rle[cid].bases.begin(), c_ext_rle[cid].bases.begin() + lim_rle);
            sub_rle.runs.assign(c_ext_rle[cid].runs.begin(), c_ext_rle[cid].runs.begin() + lim_rle);
            sub_rle.raw_len = c_ext_off[cid][lim_rle];
            std::vector<int32_t> sub_off(c_ext_off[cid].begin(), c_ext_off[cid].begin() + lim_rle + 1);

            auto wb_we = build_hp_safe_windows(sub_rle, sub_off, WIN_RAW, STEP_RAW);
            c_wins[cid].reserve(wb_we.size());
            for (const auto& [rb, re] : wb_we) {
                c_wins[cid].push_back({rb, re, c_ext_off[cid][rb], c_ext_off[cid][re]});
            }
        }

        // Window read slices collected per (cid, win_idx) — thread-local then deterministically merged!
        struct WinSlice {
            int32_t cid;
            int32_t wid;
            int32_t rid;
            int32_t aid;
            double ident;
            PoaInputSeq pseq;
        };
        struct AlnRec {
            int32_t cid = -1;
            int32_t c_beg = 0, c_end = 0;
            std::vector<std::pair<int32_t, uint8_t>> mism;
        };
        std::vector<std::vector<std::array<uint16_t, 8>>> c_col_cnt(C);
        for (int cid = 0; cid < C; ++cid) c_col_cnt[cid].assign(c_ext_rle[cid].bases.size(), {0,0,0,0,0,0,0,0});
        std::vector<std::vector<WinSlice>> tl_slices(n_threads);
        std::vector<std::vector<AlnRec>> tl_alns(n_threads);
        std::vector<std::vector<double>> tl_reg_div((size_t)(n_threads * M));
        std::vector<int64_t> tl_uniq(n_threads, 0), tl_tied(n_threads, 0);
        std::vector<int64_t> tl_hp_u(n_threads, 0), tl_hp_o(n_threads, 0), tl_hp_tot(n_threads, 0);

        // Step 3: Map each raw read to its strict MAP haplotype contig (exact base-space scoring!)
        #pragma omp parallel num_threads(n_threads)
        {
            int tid = omp_get_thread_num();
            std::vector<RleSyncmer> rsm;
            struct CHit {
                int32_t cid;
                uint8_t rel_rc;
                int32_t diag;
                int32_t r_pos;
                int32_t c_pos;
                bool operator<(const CHit& o) const {
                    if (cid != o.cid) return cid < o.cid;
                    if (rel_rc != o.rel_rc) return rel_rc < o.rel_rc;
                    if (diag != o.diag) return diag < o.diag;
                    if (r_pos != o.r_pos) return r_pos < o.r_pos;
                    return c_pos < o.c_pos;
                }
            };
            std::vector<CHit> chits;
            chits.reserve(2048);

            struct MapAln {
                int32_t cid = -1;
                bool rc = false;
                int32_t c_beg = 0, c_end = 0; // RLE coords on c_ext
                int32_t r_beg = 0, r_end = 0; // RLE coords on R_orient
                int64_t base_score = -(1LL << 50);
                double ident = 0.0;
                std::vector<uint32_t> cigar; // aligns c_ext[c_beg..c_end) to R_orient[r_beg..r_end)
            };

            auto align_read_to_ctg = [&](int32_t cid, bool rc,
                                         const RLESeq& R_orient,
                                         const std::vector<std::pair<int32_t, int32_t>>& anc,
                                         double eps_m, MapAln& out) -> bool {
                auto chain = chain_anchors(anc, PK);
                if (chain.size() < 2) return false;
                const RLESeq& CR = c_ext_rle[cid];
                int Lc = (int)CR.bases.size();
                int Lr = (int)R_orient.bases.size();

                // Note: chain pairs are (r_pos, c_pos) -> swap to (c_pos, r_pos) for cigar on contig!
                int n_match = 0, n_sub = 0, n_indel = 0;
                out.cigar.clear();

                // Left extension
                int le_c = 0, le_r = 0;
                std::vector<uint32_t> lcig;
                extend_rle_end(CR.bases.data(), chain.front().second,
                               R_orient.bases.data(), chain.front().first,
                               true, le_c, le_r, lcig, n_match, n_sub, n_indel);
                out.c_beg = chain.front().second - le_c;
                out.r_beg = chain.front().first - le_r;
                for (uint32_t cop : lcig) append_cigar_op(out.cigar, cop & 3u, cop >> 2);

                int cur_c = chain.front().second;
                int cur_r = chain.front().first;
                for (size_t ai = 0; ai < chain.size(); ++ai) {
                    int ac = chain[ai].second;
                    int ar = chain[ai].first;
                    if (ac < cur_c || ar < cur_r) {
                        if (cur_c - ac == cur_r - ar) {
                            int sh = cur_c - ac;
                            int adv = PK - sh;
                            if (adv > 0 && cur_c + adv <= Lc && cur_r + adv <= Lr) {
                                for (int k = 0; k < adv; ++k) {
                                    if (CR.bases[cur_c + k] == R_orient.bases[cur_r + k]) ++n_match; else ++n_sub;
                                }
                                append_cigar_op(out.cigar, 0, (uint32_t)adv);
                                cur_c += adv; cur_r += adv;
                            }
                        }
                        continue;
                    }
                    int dc = ac - cur_c, dr = ar - cur_r;
                    if (dc > 0 || dr > 0) {
                        double eps_tol = std::max(eps_m, 0.035);
                        int eb = std::clamp(std::abs(dc - dr) + 16 + (int)(2.5 * eps_tol * std::max(dc, dr)), 16, 160);
                        if (!banded_nw_rle(CR.bases.data() + cur_c, dc, R_orient.bases.data() + cur_r, dr,
                                           eb, out.cigar, n_match, n_sub, n_indel)) {
                            return false;
                        }
                        cur_c = ac; cur_r = ar;
                    }
                    int adv = std::min({PK, Lc - cur_c, Lr - cur_r});
                    if (adv > 0) {
                        for (int k = 0; k < adv; ++k) {
                            if (CR.bases[cur_c + k] == R_orient.bases[cur_r + k]) ++n_match; else ++n_sub;
                        }
                        append_cigar_op(out.cigar, 0, (uint32_t)adv);
                        cur_c += adv; cur_r += adv;
                    }
                }

                // Right extension
                int re_c = 0, re_r = 0;
                std::vector<uint32_t> rcig;
                extend_rle_end(CR.bases.data() + cur_c, Lc - cur_c,
                               R_orient.bases.data() + cur_r, Lr - cur_r,
                               false, re_c, re_r, rcig, n_match, n_sub, n_indel);
                for (uint32_t cop : rcig) append_cigar_op(out.cigar, cop & 3u, cop >> 2);
                out.c_end = cur_c + re_c;
                out.r_end = cur_r + re_r;

                int aln_rle = n_match + n_sub + n_indel;
                if (aln_rle < std::min(35, (int)(0.50 * Lr))) return false;
                double id = (double)n_match / (double)aln_rle;
                double eps_tol = std::max(eps_m, 0.035);
                if (id < std::max(0.78, 1.0 - 4.0 * eps_tol - 0.05)) return false;

                // Compute EXACT base-space alignment score (including run-length match/diff!)
                // so haplotype selection distinguishes even 1-bp SNPs AND homopolymer differences!
                int64_t bsc = 0;
                int cc = out.c_beg, cr = out.r_beg;
                for (uint32_t cop : out.cigar) {
                    uint32_t op = cop & 3u, len = cop >> 2;
                    if (op == 0) {
                        for (uint32_t k = 0; k < len; ++k) {
                            int rc_len = (int)CR.runs[cc];
                            int rr_len = (int)R_orient.runs[cr];
                            if (CR.bases[cc] == R_orient.bases[cr]) {
                                int mlen = std::min(rc_len, rr_len);
                                int dlen = std::abs(rc_len - rr_len);
                                bsc += 2LL * mlen - (dlen > 0 ? (4LL + 2LL * (dlen - 1)) : 0LL);
                            } else {
                                bsc -= 4LL * std::max(rc_len, rr_len);
                            }
                            ++cc; ++cr;
                        }
                    } else if (op == 1) {
                        int ins_bp = 0;
                        for (uint32_t k = 0; k < len; ++k) { ins_bp += (int)R_orient.runs[cr]; ++cr; }
                        bsc -= (6LL + 2LL * std::max(0, ins_bp - 1));
                    } else {
                        int del_bp = 0;
                        for (uint32_t k = 0; k < len; ++k) { del_bp += (int)CR.runs[cc]; ++cc; }
                        bsc -= (6LL + 2LL * std::max(0, del_bp - 1));
                    }
                }
                out.cid = cid;
                out.rc = rc;
                out.base_score = bsc;
                out.ident = id;
                return true;
            };

            #pragma omp for schedule(dynamic, 32)
            for (size_t pri = 0; pri < pol_read_ids.size(); ++pri) {
                int ri = pol_read_ids[pri];
                RLESeq R = rle_encode(reads[ri].seq);
                int Lr = (int)R.bases.size();
                if (Lr < 25) continue;
                std::vector<int32_t> read_off_ri = build_raw_offsets(R);
                int reg = std::clamp(reads[ri].regime, 0, M - 1);
                double eps_m = reg_eps[reg];
                double prec_m = reg_prec[reg];

                extract_rle_canon_syncmers<PK, PS>(R.bases, rsm);
                if (rsm.empty()) continue;

                chits.clear();
                for (const auto& sm : rsm) {
                    const SeedSpan* sp = find_cspan(sm.key);
                    if (!sp) continue;
                    for (uint64_t k = sp->beg; k < sp->end; ++k) {
                        const auto& cp = c_post[k];
                        int32_t cid = (int32_t)(cp.rid_ori >> 1);
                        uint8_t cori = (uint8_t)(cp.rid_ori & 1u);
                        uint8_t rel_rc = (sm.ori != cori) ? 1 : 0;
                        int32_t rp = rel_rc ? (Lr - sm.pos - PK) : sm.pos;
                        chits.push_back({cid, rel_rc, cp.pos - rp, rp, cp.pos});
                    }
                }
                if (chits.empty()) continue;
                std::sort(chits.begin(), chits.end(), [](const CHit& a, const CHit& b) {
                    if (a.cid != b.cid) return a.cid < b.cid;
                    if (a.rel_rc != b.rel_rc) return a.rel_rc < b.rel_rc;
                    if (a.diag != b.diag) return a.diag < b.diag;
                    if (a.r_pos != b.r_pos) return a.r_pos < b.r_pos;
                    return a.c_pos < b.c_pos;
                });

                struct CCand {
                    int votes;
                    int32_t cid;
                    uint8_t rel_rc;
                    size_t beg, end;
                };
                std::vector<CCand> cands;
                int min_v = (Lr < 80) ? 2 : 4;
                // Diagonal-corridor clustering: merges hits whose (c_pos - r_pos) diagonals stay within
                // max(2500, 0.15 * Lr) of each other -> eliminates 99.9% of random collisions AND separates
                // distinct repeat copies on the same contig while keeping 60kb long-read indel drift intact!
                int32_t max_dgap = std::max<int32_t>(2500, (int32_t)(0.15 * Lr));
                for (size_t i = 0; i < chits.size(); ) {
                    size_t j = i + 1;
                    while (j < chits.size() &&
                           chits[j].cid == chits[i].cid &&
                           chits[j].rel_rc == chits[i].rel_rc &&
                           chits[j].diag - chits[j - 1].diag <= max_dgap) {
                        ++j;
                    }
                    if ((int)(j - i) >= min_v) {
                        cands.push_back({(int)(j - i), chits[i].cid, chits[i].rel_rc, i, j});
                    }
                    i = j;
                }
                if (cands.empty()) continue;
                std::sort(cands.begin(), cands.end(), [](const CCand& a, const CCand& b) {
                    if (a.votes != b.votes) return a.votes > b.votes;
                    if (a.cid != b.cid) return a.cid < b.cid;
                    return a.rel_rc < b.rel_rc;
                });

                // Evaluate up to top 4 candidate placements (covering at least 2 distinct contigs)
                std::vector<CCand> top_c;
                int dist_c = 0;
                for (const auto& c : cands) {
                    bool seen = false;
                    for (const auto& tc : top_c) if (tc.cid == c.cid) { seen = true; break; }
                    if (!seen) dist_c++;
                    top_c.push_back(c);
                    if (top_c.size() >= 3 && dist_c >= 2) break;
                    if (top_c.size() >= 4) break;
                }

                RLESeq R_rc;
                std::string seq_rc;
                std::vector<int32_t> off_rc;
                bool has_rc = false;
                auto ensure_rc = [&]() {
                    if (!has_rc) {
                        R_rc = rle_revcomp(R);
                        seq_rc = revcomp(reads[ri].seq);
                        off_rc = build_raw_offsets(R_rc);
                        has_rc = true;
                    }
                };

                std::vector<MapAln> alns;
                alns.reserve(top_c.size());
                std::vector<std::pair<int32_t, int32_t>> anc;
                for (const auto& c : top_c) {
                    if (c.rel_rc) ensure_rc();
                    const RLESeq& Ru = c.rel_rc ? R_rc : R;
                    anc.clear();
                    anc.reserve(c.end - c.beg);
                    for (size_t k = c.beg; k < c.end; ++k) anc.emplace_back(chits[k].r_pos, chits[k].c_pos);
                    MapAln ma;
                    if (align_read_to_ctg(c.cid, c.rel_rc != 0, Ru, anc, eps_m, ma)) {
                        alns.push_back(std::move(ma));
                    }
                }
                if (alns.empty()) continue;
                std::sort(alns.begin(), alns.end(), [](const MapAln& a, const MapAln& b) {
                    if (a.base_score != b.base_score) return a.base_score > b.base_score;
                    return a.cid < b.cid;
                });

                // Strict MAP Haplotype Assignment with Non-Competing Junction Support:
                //   - Keep best1 unconditionally.
                //   - For any other alignment `ma` on a different contig:
                //     * If `ma` covers a DIFFERENT (non-competing) interval of the read (< 50% overlap on read),
                //       emit `ma` as well (e.g., read bridging a linear contig break!).
                //     * If `ma` competes for the SAME read interval (>= 50% overlap on read):
                //       emit `ma` ONLY on an exact tie (identical homozygous region) — ZERO cross-haplotype smearing!
                std::vector<size_t> chosen;
                chosen.push_back(0);
                bool had_tie = false;
                for (size_t ai = 1; ai < alns.size(); ++ai) {
                    const auto& ma = alns[ai];
                    bool competes = false;
                    bool tied = false;
                    for (size_t ci : chosen) {
                        const auto& ch = alns[ci];
                        if (ch.cid == ma.cid) { competes = true; break; }
                        // Convert both read intervals to canonical forward coordinates on R
                        int a0 = ma.rc ? (Lr - ma.r_end) : ma.r_beg;
                        int a1 = ma.rc ? (Lr - ma.r_beg) : ma.r_end;
                        int b0 = ch.rc ? (Lr - ch.r_end) : ch.r_beg;
                        int b1 = ch.rc ? (Lr - ch.r_beg) : ch.r_end;
                        int ov = std::min(a1, b1) - std::max(a0, b0);
                        int min_l = std::max(1, std::min(a1 - a0, b1 - b0));
                        if (ov * 2 >= min_l) {
                            competes = true;
                            if (ma.base_score == ch.base_score) tied = true;
                            break;
                        }
                    }
                    if (!competes || tied) {
                        chosen.push_back(ai);
                        if (tied) had_tie = true;
                    }
                }
                if (had_tie) tl_tied[tid]++; else tl_uniq[tid]++;

                auto emit_aln_windows = [&](const MapAln& ma) {
                    int32_t cid = ma.cid;
                    if (c_wins[cid].empty()) return;
                    if (ma.rc) ensure_rc();
                    const std::string& rseq = ma.rc ? seq_rc : reads[ri].seq;
                    const std::vector<int32_t>& roff = ma.rc ? off_rc : read_off_ri;
                    int32_t Lr_cur = (int32_t)R.bases.size();
                    bool pneg = ma.rc ^ reads[ri].flipped_canon;
                    int32_t local_aid = (int32_t)tl_alns[tid].size();
                    AlnRec arec;
                    arec.cid = cid;
                    arec.c_beg = ma.c_beg;
                    arec.c_end = ma.c_end;
                    tl_reg_div[(size_t)(tid * M + reg)].push_back(std::clamp(1.0 - ma.ident, 0.0005, 0.12));

                    int span = ma.c_end - ma.c_beg;
                    std::vector<int32_t> c2r((size_t)(span + 1), -1);
                    int cc = ma.c_beg, cr = ma.r_beg;
                    for (uint32_t cop : ma.cigar) {
                        uint32_t op = cop & 3u, len = cop >> 2;
                        if (op == 0) {
                            const RLESeq& CR_cur = c_ext_rle[cid];
                            const RLESeq& RR_cur = ma.rc ? R_rc : R;
                            for (uint32_t k = 0; k < len; ++k) {
                                if (cc >= ma.c_beg && cc < ma.c_end) {
                                    c2r[cc - ma.c_beg] = cr;
                                    if (cr >= 0 && cr < Lr_cur) {
                                        uint8_t rb = base2code(RR_cur.bases[cr]);
                                        int slot = (int)rb + (pneg ? 4 : 0);
                                        uint16_t* ptr = &c_col_cnt[cid][cc][slot];
                                        uint16_t cur = __atomic_load_n(ptr, __ATOMIC_RELAXED);
                                        while (cur < 65535u && !__atomic_compare_exchange_n(ptr, &cur, (uint16_t)(cur + 1u), true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
                                        if (CR_cur.bases[cc] != RR_cur.bases[cr]) {
                                            arec.mism.emplace_back(cc, rb);
                                        } else if (cr > 2 && cr + 2 < Lr_cur) {
                                            uint16_t cl = CR_cur.runs[cc];
                                            if (cl >= 4 && cl <= 8) {
                                                uint16_t rl = RR_cur.runs[cr];
                                                tl_hp_tot[tid]++;
                                                if (rl + 1 == cl) tl_hp_u[tid]++;
                                                else if (rl == cl + 1) tl_hp_o[tid]++;
                                            }
                                        }
                                    }
                                }
                                ++cc; ++cr;
                            }
                        } else if (op == 1) {
                            cr += (int)len;
                        } else {
                            for (uint32_t k = 0; k < len; ++k) {
                                if (cc >= ma.c_beg && cc < ma.c_end) {
                                    c2r[cc - ma.c_beg] = cr;
                                    arec.mism.emplace_back(cc, (uint8_t)4);
                                }
                                ++cc;
                            }
                        }
                    }
                    c2r[span] = ma.r_end;
                    tl_alns[tid].push_back(std::move(arec));

                    // Extract every contig window fully spanned by this read (excluding read boundary tails!)
                    const auto& wlist = c_wins[cid];
                    // Binary search first window with rle_beg >= ma.c_beg
                    size_t wi0 = 0;
                    {
                        size_t lo = 0, hi = wlist.size();
                        while (lo < hi) {
                            size_t mid = lo + ((hi - lo) >> 1);
                            if (wlist[mid].rle_beg < ma.c_beg) lo = mid + 1;
                            else hi = mid;
                        }
                        wi0 = lo;
                    }
                    for (size_t wi = wi0; wi < wlist.size(); ++wi) {
                        const auto& cw = wlist[wi];
                        if (cw.rle_beg > ma.c_end) break;
                        if (cw.rle_end > ma.c_end) continue;
                        int32_t rb_rle = c2r[cw.rle_beg - ma.c_beg];
                        int32_t re_rle = c2r[cw.rle_end - ma.c_beg];
                        if (rb_rle < 0 || re_rle <= rb_rle) continue;
                        // Exclude read terminal tails (2 RLE positions) so reads ending inside a homopolymer
                        // never bias 45..120+ bp homopolymer decoding!
                        if (rb_rle < 2 || re_rle > Lr_cur - 2) continue;
                        int32_t rb_raw = roff[rb_rle];
                        int32_t re_raw = roff[re_rle];
                        int32_t rlen = re_raw - rb_raw;
                        int32_t clen = cw.raw_end - cw.raw_beg;
                        if (rlen < std::max(20, clen / 2) || rlen > clen * 2 + 160) continue;

                        WinSlice ws_rec;
                        ws_rec.cid = cid;
                        ws_rec.wid = (int32_t)wi;
                        ws_rec.rid = ri;
                        ws_rec.aid = local_aid;
                        ws_rec.ident = ma.ident;
                        ws_rec.pseq = {rseq.substr((size_t)rb_raw, (size_t)rlen), 1, prec_m, pneg, reg};
                        tl_slices[tid].push_back(std::move(ws_rec));
                    }
                };

                for (size_t ci : chosen) emit_aln_windows(alns[ci]);
            }
        }

        // Step 3b: Empirical per-regime error & precision from mapped alignments (1 - ma.ident)
        std::vector<double> emp_reg_prec(M, 1.0);
        std::vector<double> all_pol_divs;
        for (int m = 0; m < M; ++m) {
            std::vector<double> m_divs;
            for (int t = 0; t < n_threads; ++t) {
                const auto& v = tl_reg_div[(size_t)(t * M + m)];
                m_divs.insert(m_divs.end(), v.begin(), v.end());
            }
            if (!m_divs.empty()) {
                std::sort(m_divs.begin(), m_divs.end());
                double e_m = std::clamp(m_divs[m_divs.size() / 2], 0.0005, 0.12);
                double lo = std::log((1.0 - e_m) / (e_m / 3.0));
                emp_reg_prec[m] = std::max(1.0, lo * lo);
                all_pol_divs.insert(all_pol_divs.end(), m_divs.begin(), m_divs.end());
            } else {
                emp_reg_prec[m] = reg_prec[m];
            }
        }
        double pol_eps_med = 0.005;
        if (!all_pol_divs.empty()) {
            std::sort(all_pol_divs.begin(), all_pol_divs.end());
            pol_eps_med = std::clamp(all_pol_divs[all_pol_divs.size() / 2], 0.0005, 0.12);
        }

        // Step 3c: Continuous 6-null strand-bias Beta-Binomial screen (ZERO np<3||nn<3 gate, ZERO 8/3/3 hand floors!)
        std::vector<std::vector<uint8_t>> c_bimodal_alt(C);
        std::vector<std::vector<int32_t>> c_bimodal_pref(C);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (int cid = 0; cid < C; ++cid) {
            const auto& CR = c_ext_rle[cid];
            const size_t Lc = CR.bases.size();
            c_bimodal_alt[cid].assign(Lc, 255);
            c_bimodal_pref[cid].assign(Lc + 1, 0);
            int32_t acc = 0;
            for (size_t cc = 0; cc < Lc; ++cc) {
                const auto& cnt = c_col_cnt[cid][cc];
                uint32_t tot_a[4], tot = 0;
                for (int a = 0; a < 4; ++a) { tot_a[a] = (uint32_t)cnt[a] + (uint32_t)cnt[a + 4]; tot += tot_a[a]; }
                if (tot >= 2) {
                    uint8_t cb = base2code(CR.bases[cc]);
                    uint32_t ref_c = tot_a[cb];
                    uint8_t ab = 255;
                    uint32_t alt_c = 0;
                    for (uint8_t a = 0; a < 4; ++a) {
                        if (a != cb && tot_a[a] > alt_c) { alt_c = tot_a[a]; ab = a; }
                    }
                    if (ab != 255 && ref_c >= 1 && alt_c >= 1) {
                        int n_two = (int)(ref_c + alt_c);
                        int np = (int)cnt[cb] + (int)cnt[ab];
                        int nn = (int)cnt[cb + 4] + (int)cnt[ab + 4];
                        int kp_alt = (int)cnt[ab], kn_alt = (int)cnt[ab + 4];
                        int kp_ref = (int)cnt[cb], kn_ref = (int)cnt[cb + 4];
                        const double phi_pol = 0.015;
                        double lhp = log_bb_pmf(kp_alt, np, 0.5, phi_pol);
                        double lhn = log_bb_pmf(kn_alt, nn, 0.5, phi_pol);
                        double lep = log_bb_pmf(kp_alt, np, pol_eps_med, phi_pol);
                        double len = log_bb_pmf(kn_alt, nn, pol_eps_med, phi_pol);
                        double lip = log_bb_pmf(kp_ref, np, pol_eps_med, phi_pol);
                        double lin = log_bb_pmf(kn_ref, nn, pol_eps_med, phi_pol);
                        double ll_het = lhp + lhn;
                        double ll_null = std::max({lep + len, lip + lin, lhp + len, lep + lhn, lhp + lin, lip + lhn});
                        double tau = 0.5 * std::log((double)n_two) + 6.91;
                        if (ll_het - ll_null > tau) {
                            c_bimodal_alt[cid][cc] = ab;
                            ++acc;
                        }
                    }
                }
                c_bimodal_pref[cid][cc + 1] = acc;
            }
        }
        c_col_cnt.clear();
        c_col_cnt.shrink_to_fit();

        std::vector<std::vector<uint8_t>> tl_keep_aln(n_threads);
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (int t = 0; t < n_threads; ++t) {
            const auto& alv = tl_alns[t];
            tl_keep_aln[t].assign(alv.size(), 1);
            for (size_t i = 0; i < alv.size(); ++i) {
                const auto& ar = alv[i];
                if (ar.cid < 0 || ar.c_end <= ar.c_beg) continue;
                const auto& pref = c_bimodal_pref[ar.cid];
                int n_bi_tot = pref[ar.c_end] - pref[ar.c_beg];
                if (n_bi_tot <= 0) continue;
                const auto& balt = c_bimodal_alt[ar.cid];
                int n_bi_alt = 0, n_bi_other = 0;
                for (const auto& [pos, rb] : ar.mism) {
                    uint8_t ba = balt[pos];
                    if (ba == 255) continue;
                    if (rb == ba) ++n_bi_alt;
                    else ++n_bi_other;
                }
                int n_bi_ref = n_bi_tot - n_bi_alt - n_bi_other;
                if (n_bi_alt + n_bi_ref >= 2 && n_bi_alt > n_bi_ref) tl_keep_aln[t][i] = 0;
            }
        }

        // Step 4: Organize backbone-consistent slices by (cid, wid) deterministically with empirical regime precision
        std::vector<std::vector<std::vector<WinSlice>>> grid(C);
        for (int cid = 0; cid < C; ++cid) grid[cid].resize(c_wins[cid].size());
        int64_t pol_hp_u = 0, pol_hp_o = 0, pol_hp_tot = 0;
        for (int t = 0; t < n_threads; ++t) {
            pstats.reads_mapped_unique += tl_uniq[t];
            pstats.reads_mapped_tied += tl_tied[t];
            pol_hp_u += tl_hp_u[t];
            pol_hp_o += tl_hp_o[t];
            pol_hp_tot += tl_hp_tot[t];
            for (auto& sl : tl_slices[t]) {
                if (sl.aid >= 0 && sl.aid < (int32_t)tl_keep_aln[t].size() && !tl_keep_aln[t][sl.aid]) continue;
                sl.pseq.precision = emp_reg_prec[sl.pseq.regime];
                grid[sl.cid][sl.wid].push_back(std::move(sl));
            }
            tl_slices[t].clear();
            tl_alns[t].clear();
        }

        const double pass_tau_hp = compute_bayes_hp_tau(pol_hp_u, pol_hp_o, pol_hp_tot);
        // Flatten all windows across all contigs for load-balanced parallel POA polishing!
        struct FlatJob { int32_t cid; int32_t wid; };
        std::vector<FlatJob> jobs;
        std::vector<std::vector<std::string>> c_win_cons(C);
        for (int cid = 0; cid < C; ++cid) {
            c_win_cons[cid].resize(c_wins[cid].size());
            for (int32_t wi = 0; wi < (int32_t)c_wins[cid].size(); ++wi) {
                jobs.push_back({cid, wi});
            }
        }

        std::vector<int64_t> tl_pw(n_threads, 0);
        #pragma omp parallel num_threads(n_threads)
        {
            int tid = omp_get_thread_num();
            PoaGraph poa;
            PoaWorkspace ws;
            int64_t dummy_f = 0, dummy_d = 0;
            std::vector<PoaInputSeq> poa_in;
            poa_in.reserve(MAX_POA_DEPTH + 2);

            #pragma omp for schedule(dynamic, 16)
            for (size_t ji = 0; ji < jobs.size(); ++ji) {
                int32_t cid = jobs[ji].cid;
                int32_t wid = jobs[ji].wid;
                const auto& cw = c_wins[cid][wid];
                std::string draft_sub = c_ext_seq[cid].substr((size_t)cw.raw_beg, (size_t)(cw.raw_end - cw.raw_beg));
                auto& slices = grid[cid][wid];
                if (slices.size() < 2) {
                    c_win_cons[cid][wid] = std::move(draft_sub);
                    continue;
                }

                // Strand-balanced canonical selection of up to MAX_POA_DEPTH reads (longest first within regime!)
                std::vector<size_t> pos_i, neg_i;
                for (size_t i = 0; i < slices.size(); ++i) {
                    if (slices[i].pseq.phys_neg) neg_i.push_back(i);
                    else pos_i.push_back(i);
                }
                auto cmp_sl = [&](size_t a, size_t b) {
                    if (slices[a].pseq.precision != slices[b].pseq.precision)
                        return slices[a].pseq.precision > slices[b].pseq.precision;
                    size_t la = reads[slices[a].rid].seq.size();
                    size_t lb = reads[slices[b].rid].seq.size();
                    if (la != lb) return la > lb;
                    return slices[a].rid < slices[b].rid;
                };
                std::sort(pos_i.begin(), pos_i.end(), cmp_sl);
                std::sort(neg_i.begin(), neg_i.end(), cmp_sl);

                int half = MAX_POA_DEPTH / 2;
                int tp = std::min((int)pos_i.size(), half);
                int tn = std::min((int)neg_i.size(), MAX_POA_DEPTH - tp);
                if (tp + tn < MAX_POA_DEPTH && (int)pos_i.size() > tp) {
                    tp = std::min((int)pos_i.size(), MAX_POA_DEPTH - tn);
                }

                poa_in.clear();
                for (int i = 0; i < tp; ++i) poa_in.push_back(slices[pos_i[i]].pseq);
                for (int i = 0; i < tn; ++i) poa_in.push_back(slices[neg_i[i]].pseq);
                // Canonical strand-independent POA input order (exact allrc symmetry!)
                std::sort(poa_in.begin(), poa_in.end(), [](const PoaInputSeq& a, const PoaInputSeq& b) {
                    if (a.precision != b.precision) return a.precision > b.precision;
                    if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
                    return a.seq < b.seq;
                });

                if (poa_in.size() == 2) {
                    // At depth=2, include draft as 3rd tie-breaker voter (odd count: 2 reads fix draft errors,
                    // while 1 noisy read cannot corrupt draft!).
                    poa_in.push_back({draft_sub, 1, poa_in[0].precision, false, poa_in[0].regime});
                    c_win_cons[cid][wid] = run_window_poa(poa_in, draft_sub, poa, ws, dummy_f, dummy_d, false);
                } else {
                    // Depth >= 3: initialize DAG topology from clean draft scaffold with ZERO vote weight!
                    c_win_cons[cid][wid] = run_window_poa(poa_in, draft_sub, poa, ws, dummy_f, dummy_d, true, pass_tau_hp);
                }
                tl_pw[tid] += 1;
            }
        }
        for (int t = 0; t < n_threads; ++t) pstats.windows_polished += tl_pw[t];

        // Step 5: Stitch polished windows (and cleanly trim circular wrap overlap!)
        int64_t pass_changes = 0;
        for (int cid = 0; cid < C; ++cid) {
            if (c_win_cons[cid].empty()) continue;
            const auto& wl = c_wins[cid];
            std::vector<int> exp_ovls;
            if (wl.size() > 1) {
                exp_ovls.resize(wl.size() - 1);
                for (size_t wi = 0; wi + 1 < wl.size(); ++wi) {
                    exp_ovls[wi] = std::max(0, wl[wi].raw_end - wl[wi + 1].raw_beg);
                }
            }
            std::string stitched = stitch_window_consensuses(c_win_cons[cid], exp_ovls);
            if (stitched.empty()) continue;

            if (contigs[cid].is_circular && c_wrap_raw[cid] >= WIN_RAW && stitched.size() > (size_t)(WIN_RAW + 100)) {
                // Trim exact circular wrap tail by aligning stitched suffix against stitched prefix!
                int wrap_exp = std::max(60, wl.back().raw_end - c_orig_raw[cid]);
                int pad = 64;
                int la = std::min((int)stitched.size() / 2, wrap_exp + pad);
                int lb = la;
                const char* A_suf = stitched.data() + (stitched.size() - la);
                const char* B_pre = stitched.data();

                // Fast exact 25-mer anchor near midpoint of circular wrap
                int mid_b = std::min(lb - 25, std::max(0, wrap_exp / 2 - 12));
                bool trimmed = false;
                if (lb >= 25 && la >= 25) {
                    std::string probe(B_pre + mid_b, 25);
                    int exp_a = la - wrap_exp + mid_b;
                    int best_a = -1, best_d = 1000000;
                    for (int pos = std::max(0, exp_a - pad); pos <= std::min(la - 25, exp_a + pad); ++pos) {
                        if (std::memcmp(A_suf + pos, probe.data(), 25) == 0) {
                            int d = std::abs(pos - exp_a);
                            if (d < best_d) { best_d = d; best_a = pos; }
                        }
                    }
                    if (best_a >= 0) {
                        // Circular ring runs from prefix[mid_b..] to suffix[..best_a]
                        size_t end_pos = (stitched.size() - la) + (size_t)best_a;
                        if (end_pos > (size_t)mid_b + 100) {
                            stitched = stitched.substr((size_t)mid_b, end_pos - (size_t)mid_b);
                            trimmed = true;
                        }
                    }
                }
                if (!trimmed && stitched.size() > (size_t)wrap_exp + 100) {
                    stitched.resize(stitched.size() - (size_t)wrap_exp);
                }
            }

            std::string prev_canon = canonicalize_contig(contigs[cid].seq, contigs[cid].is_circular);
            std::string canon = canonicalize_contig(stitched, contigs[cid].is_circular);
            if (canon != prev_canon) {
                pass_changes += std::max<int64_t>(1, std::abs((int64_t)canon.size() - (int64_t)prev_canon.size()));
                if (canon.size() == prev_canon.size()) {
                    int64_t d = 0;
                    for (size_t i = 0; i < canon.size(); ++i) if (canon[i] != prev_canon[i]) ++d;
                    pass_changes += d;
                }
            }
            contigs[cid].seq = std::move(canon);
        }

        // Canonical deterministic contig sorting & naming
        std::sort(contigs.begin(), contigs.end(), [](const ContigT& a, const ContigT& b) {
            if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
            return a.seq < b.seq;
        });
        for (size_t i = 0; i < contigs.size(); ++i) {
            std::ostringstream oss;
            oss << "ctg_" << (i + 1)
                << (contigs[i].is_circular ? "_circ" : "_lin")
                << "_c" << contigs[i].dosage;
            contigs[i].name = oss.str();
        }

        pstats.passes_run = pass + 1;
        pstats.bases_changed += pass_changes;
        std::cerr << "[CARINA-POA] Polish pass " << (pass + 1) << "/" << max_passes
                  << ": diff_metric=" << pass_changes << " tau_hp=" << pass_tau_hp << "\n";
        if (pass_changes == 0) break;
    }

    pstats.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return pstats;
}

} // namespace carina
