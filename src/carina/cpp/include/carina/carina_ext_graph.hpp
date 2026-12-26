#pragma once

#include "carina/common.hpp"
#include "carina/string_graph.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/carina_ext_index.hpp"
#include "carina/carina_ext_ec_ovl.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <queue>
#include <sstream>
#include <string>
#include <unordered_map>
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
// 1. Exact Base-Space Overlap Stitching & Unitig Spelling from PackedReadStore
// =============================================================================
struct BaseSplice {
    int a_cut = 0;   // keep a[0..a_cut)
    int b_cut = 0;   // append b[b_cut..lb)
    int ovl_bp = 0;  // (la - a_cut) + b_cut
};

static inline BaseSplice find_exact_base_splice(const std::string& a, const std::string& b, int approx_rle_ovl) {
    const int la = (int)a.size(), lb = (int)b.size();
    if (la == 0 || lb == 0 || approx_rle_ovl <= 0) return {la, 0, 0};

    // Exact raw-bp span of approx_rle_ovl RLE tokens from end of a and start of b
    auto rle_prefix_bp = [](const std::string& s, int n_tok) -> int {
        int bp = 0, tok = 0, n = (int)s.size();
        char prev = 0;
        while (bp < n) {
            char c = s[bp];
            if (c != prev) {
                if (tok >= n_tok) break;
                prev = c; ++tok;
            }
            ++bp;
        }
        return bp;
    };
    auto rle_suffix_bp = [](const std::string& s, int n_tok) -> int {
        int n = (int)s.size(), bp = 0, tok = 0;
        char prev = 0;
        while (bp < n) {
            char c = s[n - 1 - bp];
            if (c != prev) {
                if (tok >= n_tok) break;
                prev = c; ++tok;
            }
            ++bp;
        }
        return bp;
    };

    const int ra = rle_suffix_bp(a, approx_rle_ovl);
    const int rb = rle_prefix_bp(b, approx_rle_ovl);
    const int max_win = std::min(la, lb);
    const int approx_bp = std::clamp((ra + rb) / 2, std::min(50, max_win), max_win);
    const int search_tol = std::max(600, approx_bp / 4);

    // Search outward from the overlap midpoint for an exact, locally unique K-mer anchor
    // so both noisy read ends (3' tip of a, 5' tip of b) are discarded and indels near the
    // tips never shift the splice coordinate.
    auto search_k = [&](int K, BaseSplice& out) -> bool {
        if (max_win < K || approx_bp < K) return false;
        const int margin = std::min(600, std::max(0, (approx_bp - K) / 2));
        const int outer_lo = K;
        const int outer_hi = std::min(la, approx_bp);
        const int inner_lo = std::clamp(K + margin, outer_lo, outer_hi);
        const int inner_hi = std::clamp(approx_bp - std::min(500, std::max(0, (approx_bp - K) / 3)), inner_lo, outer_hi);
        const int mid = inner_lo;
        const int step = std::max(60, approx_bp / 32);

        bool have_rep = false;
        int rep_best_d = 1000000000;
        BaseSplice rep_sp{la, approx_bp, approx_bp};

        auto probe_at = [&](int a_from_end) -> bool {
            if (a_from_end < K || a_from_end > la) return false;
            const int a_pos = la - a_from_end;
            const int exp_b = approx_bp - a_from_end;
            const int lo = std::max(0, exp_b - search_tol);
            const int hi = std::min(lb - K, exp_b + search_tol);
            if (lo > hi) return false;
            const char* probe = a.data() + a_pos;
            const char* p = b.data() + lo;
            const char* end = b.data() + hi + 1;
            int hits = 0, best_b = -1, best_d = 1000000000;
            while (p < end) {
                const char* hit = (const char*)std::memchr(p, probe[0], (size_t)(end - p));
                if (!hit) break;
                if (std::memcmp(hit, probe, (size_t)K) == 0) {
                    ++hits;
                    const int pos_b = (int)(hit - b.data());
                    const int d = std::abs(pos_b - exp_b);
                    if (d < best_d) { best_d = d; best_b = pos_b; }
                    if (hits >= 3 && best_d == 0) break;
                }
                p = hit + 1;
            }
            if (best_b < 0) return false;
            const int ovl = best_b + a_from_end;
            if (ovl < K) return false;
            if (hits == 1) {
                out = {a_pos, best_b, ovl};
                return true;
            }
            if (best_d < rep_best_d) {
                rep_best_d = best_d;
                rep_sp = {a_pos, best_b, ovl};
                have_rep = true;
            }
            return false;
        };

        auto scan_range_outward = [&](int r_lo, int r_hi) -> bool {
            const int max_span = std::max(mid - r_lo, r_hi - mid);
            for (int off = 0; off <= max_span; off += step) {
                const int p1 = mid + off;
                if (p1 >= r_lo && p1 <= r_hi && probe_at(p1)) return true;
                if (off > 0) {
                    const int p2 = mid - off;
                    if (p2 >= r_lo && p2 <= r_hi && probe_at(p2)) return true;
                }
            }
            return false;
        };

        if (scan_range_outward(inner_lo, inner_hi)) return true;
        if (inner_lo > outer_lo || inner_hi < outer_hi) {
            if (scan_range_outward(outer_lo, outer_hi)) return true;
        }
        if (have_rep) {
            out = rep_sp;
            return true;
        }
        return false;
    };

    BaseSplice sp{la, approx_bp, approx_bp};
    for (int K : {49, 31, 19}) {
        if (search_k(K, sp)) return sp;
    }
    return {la, std::clamp(approx_bp, 0, max_win), std::clamp(approx_bp, 0, max_win)};
}

static inline int find_exact_base_overlap(const std::string& a, const std::string& b, int approx_rle_ovl) {
    const int max_win = std::min((int)a.size(), (int)b.size());
    return std::clamp(find_exact_base_splice(a, b, approx_rle_ovl).ovl_bp, 0, max_win);
}

static inline void stitch_base_pair(std::string& dst, const std::string& add, int approx_rle_ovl) {
    if (add.empty()) return;
    if (dst.empty()) { dst = add; return; }
    BaseSplice sp = find_exact_base_splice(dst, add, approx_rle_ovl);
    dst.resize((size_t)sp.a_cut);
    if (sp.b_cut < (int)add.size()) {
        dst.append(add.data() + sp.b_cut, add.size() - (size_t)sp.b_cut);
    }
}

static inline void trim_circular_base_seq(std::string& s, int approx_rle_ovl) {
    if (s.size() < 400) return;
    BaseSplice sp = find_exact_base_splice(s, s, approx_rle_ovl);
    if (sp.ovl_bp > 0 && sp.a_cut > sp.b_cut && (size_t)sp.ovl_bp + 200 < s.size()) {
        s.resize((size_t)sp.a_cut);
        if (sp.b_cut > 0) s.erase(0, (size_t)sp.b_cut);
    }
}

// =============================================================================
// 2. Scalable Parallel Bidirected Myers String Graph + Diploid Dual Assembly
// =============================================================================
struct ExtAssemblyOut {
    std::vector<carina::ContigOut> all_contigs;
    std::vector<carina::ContigOut> primary_contigs;
    std::vector<carina::ContigOut> hap1_contigs;
    std::vector<carina::ContigOut> hap2_contigs;

    // Real bidirected unitig GFA records (S + L links)
    struct GfaSeg { std::string name; std::string seq; float depth = 1.0f; };
    struct GfaLink { std::string from; char f_ori; std::string to; char t_ori; int ovl_bp = 0; };
    std::vector<GfaSeg> gfa_segs;
    std::vector<GfaLink> gfa_links;

    uint64_t n_non_contained = 0;
    uint64_t n_dovetail_edges = 0;
    uint64_t n_irred_edges = 0;
    uint64_t n_raw_unitigs = 0;
    uint64_t n_tips_pruned = 0;
    uint64_t n_err_bubbles_popped = 0;
    uint64_t n_superbridges_reduced = 0;
    uint64_t n_superbridge_killed_bp = 0;
    uint64_t n_iso_dropped = 0;
    uint64_t n_iso_dropped_bp = 0;
    uint64_t n_dip_bubbles_unzipped = 0;
    uint64_t n_circular = 0;
};

static inline ExtAssemblyOut ext_assemble_string_graph(
    const PackedReadStore& store,
    const ExtOvlResult& ovl_res,
    const TrioYakFilter& trio,
    int n_threads
) {
    ExtAssemblyOut out;
    auto t0 = std::chrono::steady_clock::now();
    const uint32_t N = (uint32_t)store.size();
    if (N == 0) return out;

    // Step 1: Compact non-contained active reads to dense local IDs 0 .. M-1
    std::vector<int32_t> global2local(N, -1);
    std::vector<uint32_t> local2global;
    local2global.reserve(N / 4 + 64);
    for (uint32_t u = 0; u < N; ++u) {
        if (!ovl_res.is_contained[u] && !ovl_res.is_chimeric[u] && store.meta[u].rle_len >= 250) {
            global2local[u] = (int32_t)local2global.size();
            local2global.push_back(u);
        }
    }
    const int32_t M = (int32_t)local2global.size();
    out.n_non_contained = (uint64_t)M;
    if (M == 0) return out;

    // Strided (step=4) post-EC Trio hap-mer counts on non-contained reads (avoids pre-EC read-label noise)
    std::vector<int32_t> nc_trio1, nc_trio2;
    if (trio.active) {
        nc_trio1.assign((size_t)M, 0);
        nc_trio2.assign((size_t)M, 0);
        #pragma omp parallel num_threads(n_threads)
        {
            std::string rseq;
            #pragma omp for schedule(dynamic, 64)
            for (int32_t i = 0; i < M; ++i) {
                store.decode_seq(local2global[i], rseq);
                auto [c1, c2] = trio.count_seq(rseq, 4);
                nc_trio1[i] = c1;
                nc_trio2[i] = c2;
            }
        }
    }

    // Median active read length
    int med_read_bp = 12000;
    {
        std::vector<uint32_t> lens(M);
        for (int32_t i = 0; i < M; ++i) lens[i] = store.meta[local2global[i]].len;
        std::nth_element(lens.begin(), lens.begin() + M / 2, lens.end());
        med_read_bp = std::max(1000, (int)lens[M / 2]);
    }

    // Step 2: Build compact bidirected dovetail graph on V = 2*M oriented vertices
    struct Edge {
        int32_t to;
        int32_t ext;
        int32_t shift;
        int32_t ovl;
        float score;
        uint8_t trans;
    };
    const int32_t V = 2 * M;
    std::vector<std::vector<Edge>> adj(V);

    auto add_bidir = [&](int32_t a, int32_t b, int32_t ext_f, int32_t sh_f, int32_t ovl, float sc) {
        if (a == b || a == (b ^ 1) || ext_f <= 0 || sh_f <= 0) return;
        adj[a].push_back({b, ext_f, sh_f, ovl, sc, 0});
        adj[b ^ 1].push_back({a ^ 1, sh_f, ext_f, ovl, sc, 0});
        out.n_dovetail_edges++;
    };

    for (const auto& co : ovl_res.dovetails) {
        int32_t lu = global2local[co.u];
        int32_t lv = global2local[co.v];
        if (lu < 0 || lv < 0) continue;
        int32_t Lu = (int32_t)store.meta[co.u].rle_len;
        int32_t Lv = (int32_t)store.meta[co.v].rle_len;
        int32_t ovl_len = ((co.u_end - co.u_beg) + (co.v_end - co.v_beg)) / 2;
        if (co.u_suffix()) {
            int32_t a = 2 * lu;
            int32_t b = 2 * lv + (co.rc() ? 1 : 0);
            int32_t sh_f = co.u_beg - co.v_beg;
            int32_t ex_f = (Lv - co.v_end) - (Lu - co.u_end);
            add_bidir(a, b, ex_f, sh_f, ovl_len, co.score);
        } else {
            int32_t a = 2 * lv + (co.rc() ? 1 : 0);
            int32_t b = 2 * lu;
            int32_t sh_f = co.v_beg - co.u_beg;
            int32_t ex_f = (Lu - co.u_end) - (Lv - co.v_end);
            add_bidir(a, b, ex_f, sh_f, ovl_len, co.score);
        }
    }

    // Parallel deduplicate & sort each adjacency list by (ext ascending, to ascending)
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1024)
    for (int32_t x = 0; x < V; ++x) {
        auto& ex = adj[x];
        if (ex.size() <= 1) continue;
        std::sort(ex.begin(), ex.end(), [](const Edge& a, const Edge& b) {
            if (a.to != b.to) return a.to < b.to;
            if (a.ovl != b.ovl) return a.ovl > b.ovl;
            return a.ext < b.ext;
        });
        size_t w = 0;
        for (size_t i = 0; i < ex.size(); ++i) {
            if (w == 0 || ex[w - 1].to != ex[i].to) ex[w++] = ex[i];
        }
        ex.resize(w);
        std::sort(ex.begin(), ex.end(), [](const Edge& a, const Edge& b) {
            if (a.ext != b.ext) return a.ext < b.ext;
            return a.to < b.to;
        });
    }

    // Step 3: Parallel Exact Myers Transitive Reduction (zero unordered_set, O(1) L1-cached per-node map!)
    #pragma omp parallel num_threads(n_threads)
    {
        // Tiny flat sorted-neighbor lookup (degree <= 64 -> < 4 KB per thread!)
        struct NbInfo { int32_t to; int32_t ext; int32_t ovl; uint8_t state; };
        std::vector<NbInfo> nb;
        nb.reserve(128);

        auto find_nb = [&](int32_t target) -> NbInfo* {
            size_t lo = 0, hi = nb.size();
            while (lo < hi) {
                size_t mid = lo + ((hi - lo) >> 1);
                if (nb[mid].to < target) lo = mid + 1;
                else hi = mid;
            }
            if (lo < nb.size() && nb[lo].to == target) return &nb[lo];
            return nullptr;
        };

        #pragma omp for schedule(dynamic, 512)
        for (int32_t v = 0; v < V; ++v) {
            auto& ev = adj[v];
            if (ev.size() < 2) continue;
            int32_t max_ext = ev.back().ext;
            int32_t base_fuzz = std::clamp(std::max(150, max_ext / 10), 150, 1200);
            int32_t longest = max_ext + base_fuzz;

            nb.clear();
            for (const auto& e : ev) nb.push_back({e.to, e.ext, e.ovl, 1});
            std::sort(nb.begin(), nb.end(), [](const NbInfo& a, const NbInfo& b) { return a.to < b.to; });

            // Pass 1: standard Myers reduction
            for (const auto& ew : ev) {
                auto* nw = find_nb(ew.to);
                if (!nw || nw->state != 1) continue;
                int32_t ext_vw = ew.ext;
                for (const auto& ex : adj[ew.to]) {
                    int32_t tot_ext = ext_vw + ex.ext;
                    if (tot_ext > longest) break;
                    auto* nx = find_nb(ex.to);
                    if (nx && nx->state == 1) {
                        int32_t fuzz_vx = std::max(150, (int32_t)(0.10 * std::max(nx->ext, nx->ovl)));
                        if (std::abs(tot_ext - nx->ext) <= fuzz_vx) nx->state = 2;
                    }
                }
            }
            // Pass 2: Myers short-edge fuzz pass
            for (const auto& ew : ev) {
                int32_t ext_vw = ew.ext;
                const auto& aw = adj[ew.to];
                for (size_t k = 0; k < aw.size(); ++k) {
                    const auto& ex = aw[k];
                    if (k > 0 && ex.ext >= base_fuzz) break;
                    auto* nx = find_nb(ex.to);
                    if (nx && nx->state == 1) {
                        int32_t fuzz_vx = std::max(150, (int32_t)(0.10 * std::max(nx->ext, nx->ovl)));
                        if (std::abs((ext_vw + ex.ext) - nx->ext) <= fuzz_vx) nx->state = 2;
                    }
                }
            }
            for (auto& e : ev) {
                auto* nx = find_nb(e.to);
                if (nx && nx->state == 2) e.trans = 1;
            }
        }
    }

    // Twin-symmetric irreducible graph extraction (zero unordered_set!)
    std::vector<std::vector<Edge>> irred(V);
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1024)
    for (int32_t x = 0; x < V; ++x) {
        for (const auto& e : adj[x]) {
            if (e.trans) continue;
            // Check twin edge (e.to^1 -> x^1)
            bool twin_trans = false;
            for (const auto& te : adj[e.to ^ 1]) {
                if (te.to == (x ^ 1)) { twin_trans = (te.trans != 0); break; }
            }
            if (!twin_trans) irred[x].push_back(e);
        }
    }
    adj.clear(); adj.shrink_to_fit();

    // Gentle bidirected dominated-chord pruning (twin-symmetric, up to 2 passes)
    for (int iter = 0; iter < 2; ++iter) {
        std::vector<int32_t> best_out(V, 0), out_deg(V, 0);
        for (int32_t x = 0; x < V; ++x) {
            out_deg[x] = (int32_t)irred[x].size();
            for (const auto& e : irred[x]) if (e.ovl > best_out[x]) best_out[x] = e.ovl;
        }
        uint64_t n_pruned = 0;
        std::vector<std::vector<Edge>> next_irred(V);
        #pragma omp parallel for num_threads(n_threads) reduction(+:n_pruned) schedule(dynamic, 1024)
        for (int32_t x = 0; x < V; ++x) {
            for (const auto& e : irred[x]) {
                int32_t y = e.to;
                bool dom = (out_deg[x] >= 2 && out_deg[y ^ 1] >= 2 &&
                            (double)e.ovl < 0.65 * (double)std::min(best_out[x], best_out[y ^ 1]));
                if (!dom) next_irred[x].push_back(e);
                else ++n_pruned;
            }
        }
        irred.swap(next_irred);
        if (n_pruned == 0) break;
    }

    for (int32_t x = 0; x < V; ++x) out.n_irred_edges += irred[x].size();
    out.n_irred_edges /= 2;

    // Step 4: Compact Maximal Non-Branching Bidirected Unitigs
    struct Unitig {
        int32_t id = 0;
        std::vector<int32_t> onodes; // oriented local vertices (2*local_id + strand)
        std::vector<int32_t> ovls;   // RLE overlap between onodes[i] and onodes[i+1]
        bool is_circular = false;
        int32_t wrap_ovl = 0;
        float mean_depth = 1.0f;
        float mean_tot_depth = 1.0f;
        float mean_compat = 1.0f;
        float mean_mocc = 0.0f;
        float phased_frac = 0.0f;
        int32_t est_bp = 0;
        int32_t read_trio1 = 0, read_trio2 = 0; // read-level Trio votes (available immediately!)
        int32_t pre_trio1 = 0, pre_trio2 = 0;   // post-EC non-contained read Trio hap-mer sums
        int32_t trio_c1 = 0, trio_c2 = 0;       // exact sequence-level Trio hap-mer counts
        float bp_belief = 0.0f;                 // global signed-edge Ising BP marginal log-odds
        std::string seq;
        bool alive = true;
        bool duplicated = false;
    };

    struct UEdge { int32_t to; int32_t ovl_rle; };
    std::vector<Unitig> unitigs;
    std::vector<uint8_t> visited(V, 0);

    auto out_deg = [&](int32_t x) -> int { return (int)irred[x].size(); };
    auto in_deg  = [&](int32_t x) -> int { return (int)irred[x ^ 1].size(); };

    auto emit_unitig = [&](std::vector<int32_t>&& nodes, std::vector<int32_t>&& ovls, bool circ, int32_t wovl) {
        if (nodes.empty()) return;
        Unitig U;
        U.id = (int32_t)unitigs.size();
        U.onodes = std::move(nodes);
        U.ovls = std::move(ovls);
        U.is_circular = circ;
        U.wrap_ovl = wovl;
        const bool has_compat = (ovl_res.compat_depth.size() == N);
        const bool has_mocc = (ovl_res.med_kmer_occ.size() == N);
        double dsum = 0.0, tsum = 0.0, csum = 0.0, msum = 0.0;
        int ph = 0, rt1 = 0, rt2 = 0;
        int64_t pt1 = 0, pt2 = 0;
        int64_t est = (int64_t)store.meta[local2global[U.onodes[0] >> 1]].len;
        for (size_t i = 0; i < U.onodes.size(); ++i) {
            int32_t lid = U.onodes[i] >> 1;
            uint32_t gid = local2global[lid];
            dsum += ovl_res.hap_depth[gid];
            tsum += ovl_res.tot_depth[gid];
            csum += has_compat ? ovl_res.compat_depth[gid] : ovl_res.hap_depth[gid];
            if (has_mocc) msum += ovl_res.med_kmer_occ[gid];
            if (ovl_res.k_loc[gid] >= 2) ++ph;
            if (store.meta[gid].trio_hap == 1) ++rt1;
            else if (store.meta[gid].trio_hap == 2) ++rt2;
            if (trio.active) {
                pt1 += nc_trio1[lid];
                pt2 += nc_trio2[lid];
            }
            if (i > 0) {
                int add_bp = (int)store.meta[gid].len - (int)(U.ovls[i - 1] * 1.33);
                est += std::max(1, add_bp);
            }
        }
        const double inv_n = 1.0 / (double)U.onodes.size();
        U.mean_depth = (float)(dsum * inv_n);
        U.mean_tot_depth = (float)(tsum * inv_n);
        U.mean_compat = (float)(csum * inv_n);
        U.mean_mocc = (float)(msum * inv_n);
        U.phased_frac = (float)ph * (float)inv_n;
        U.est_bp = (int32_t)std::min<int64_t>(est, 2000000000LL);
        U.read_trio1 = rt1;
        U.read_trio2 = rt2;
        U.pre_trio1 = (int32_t)std::min<int64_t>(pt1, 1000000000LL);
        U.pre_trio2 = (int32_t)std::min<int64_t>(pt2, 1000000000LL);
        unitigs.push_back(std::move(U));
    };

    // Pass A: Start from branching / dead-end vertices
    for (int32_t v = 0; v < V; ++v) {
        if (visited[v]) continue;
        if (in_deg(v) == 1 && out_deg(v) == 1) continue;
        if (in_deg(v) != 1) {
            visited[v] = visited[v ^ 1] = 1;
            if (out_deg(v) != 1) {
                emit_unitig({v}, {}, false, 0);
            } else {
                std::vector<int32_t> path = {v};
                std::vector<int32_t> ovls;
                int32_t cur = v;
                while (out_deg(cur) == 1) {
                    int32_t nxt = irred[cur][0].to;
                    int32_t ovl = irred[cur][0].ovl;
                    if (in_deg(nxt) != 1 || visited[nxt]) break;
                    visited[nxt] = visited[nxt ^ 1] = 1;
                    path.push_back(nxt);
                    ovls.push_back(ovl);
                    cur = nxt;
                }
                emit_unitig(std::move(path), std::move(ovls), false, 0);
            }
        }
    }
    // Pass B: Remaining pure cycles / unvisited chains
    for (int32_t v = 0; v < V; ++v) {
        if (visited[v]) continue;
        std::vector<int32_t> path = {v};
        std::vector<int32_t> ovls;
        visited[v] = visited[v ^ 1] = 1;
        int32_t cur = v;
        bool circ = false;
        int32_t wovl = 0;
        while (out_deg(cur) == 1) {
            int32_t nxt = irred[cur][0].to;
            int32_t ovl = irred[cur][0].ovl;
            if (nxt == v && in_deg(v) == 1) { circ = true; wovl = ovl; break; }
            if (in_deg(nxt) != 1 || visited[nxt]) break;
            visited[nxt] = visited[nxt ^ 1] = 1;
            path.push_back(nxt);
            ovls.push_back(ovl);
            cur = nxt;
        }
        emit_unitig(std::move(path), std::move(ovls), circ, wovl);
    }

    int32_t Nu = (int32_t)unitigs.size();
    out.n_raw_unitigs = (uint64_t)Nu;

    // Estimate 1n haploid depth across phased unitigs
    double est_1n_depth = 15.0;
    {
        std::vector<double> ph_d;
        for (int32_t uid = 0; uid < Nu; ++uid) {
            if (unitigs[uid].est_bp >= 20000 && unitigs[uid].phased_frac >= 0.30f) {
                ph_d.push_back((double)unitigs[uid].mean_depth);
            }
        }
        if (ph_d.size() >= 4) {
            std::sort(ph_d.begin(), ph_d.end());
            est_1n_depth = std::max(3.0, ph_d[ph_d.size() / 2]);
        } else {
            std::vector<double> all_d;
            for (int32_t uid = 0; uid < Nu; ++uid) if (unitigs[uid].est_bp >= 5000) all_d.push_back((double)unitigs[uid].mean_depth);
            if (!all_d.empty()) {
                std::sort(all_d.begin(), all_d.end());
                est_1n_depth = std::max(3.0, all_d[all_d.size() / 2]);
            }
        }
    }

    // Uncapped compatible 1n haploid depth & local-coverage-normalized copy-number predicates
    double est_1n_compat = est_1n_depth;
    {
        std::vector<double> ph_c;
        for (int32_t uid = 0; uid < Nu; ++uid) {
            if (unitigs[uid].est_bp >= 20000 && unitigs[uid].phased_frac >= 0.30f) {
                ph_c.push_back((double)unitigs[uid].mean_compat);
            }
        }
        if (ph_c.size() >= 4) {
            std::sort(ph_c.begin(), ph_c.end());
            est_1n_compat = std::max(3.0, ph_c[ph_c.size() / 2]);
        } else {
            std::vector<double> all_c;
            for (int32_t uid = 0; uid < Nu; ++uid) if (unitigs[uid].est_bp >= 5000) all_c.push_back((double)unitigs[uid].mean_compat);
            if (!all_c.empty()) {
                std::sort(all_c.begin(), all_c.end());
                est_1n_compat = std::max(3.0, all_c[all_c.size() / 2]);
            }
        }
    }
    const double idx_mocc = ovl_res.idx_med_occ;
    auto local_1n = [&](int32_t uid) -> double {
        if (idx_mocc >= 6.0 && unitigs[uid].mean_mocc >= 2.0f) {
            double rel = std::clamp((double)unitigs[uid].mean_mocc / idx_mocc, 0.5, 1.5);
            return std::max(3.0, est_1n_compat * rel);
        }
        return est_1n_compat;
    };
    auto is_high_repeat = [&](int32_t uid) -> bool {
        if (idx_mocc >= 6.0 && (double)unitigs[uid].mean_mocc > 1.65 * idx_mocc) return true;
        if ((double)unitigs[uid].mean_compat > 3.2 * est_1n_compat) return true;
        return false;
    };
    // Count Trio-labeled reads strictly in the interior of a unitig (excluding the first/last read
    // when >= 3 reads) so a single boundary read touching a flanking SNP does not mask a true 2n bridge,
    // while a phased 1n arm fused onto a 2n prefix is cleanly detected and never duplicated across haplotypes.
    auto interior_trio_reads = [&](int32_t uid) -> std::pair<int, int> {
        const auto& U = unitigs[uid];
        int i1 = U.read_trio1, i2 = U.read_trio2;
        if (U.onodes.size() >= 3) {
            uint8_t tf = store.meta[local2global[U.onodes.front() >> 1]].trio_hap;
            uint8_t tb = store.meta[local2global[U.onodes.back() >> 1]].trio_hap;
            if (tf == 1) --i1; else if (tf == 2) --i2;
            if (tb == 1) --i1; else if (tb == 2) --i2;
        }
        return {std::max(0, i1), std::max(0, i2)};
    };
    auto is_likely_2n = [&](int32_t uid) -> bool {
        if (is_high_repeat(uid)) return false;
        if ((double)unitigs[uid].mean_compat < 1.32 * local_1n(uid)) return false;
        if (trio.active) {
            auto [i1, i2] = interior_trio_reads(uid);
            int imaj = std::max(i1, i2), imin = std::min(i1, i2);
            if (imaj >= 3 && imaj >= 4 * imin + 1) return false;
        }
        return true;
    };
    auto has_phased_interior = [&](int32_t uid) -> bool {
        if (!trio.active) return false;
        auto [i1, i2] = interior_trio_reads(uid);
        int imaj = std::max(i1, i2), imin = std::min(i1, i2);
        return (imaj >= 2 && imaj >= 3 * imin + 1);
    };

    // Build unitig-level bidirected adjacency graph u_adj (2*Nu oriented unitigs)
    std::vector<int32_t> end_to_ou(V, -1);
    for (int32_t uid = 0; uid < Nu; ++uid) {
        end_to_ou[unitigs[uid].onodes.front()] = 2 * uid;
        end_to_ou[unitigs[uid].onodes.back() ^ 1] = 2 * uid + 1;
    }

    std::vector<std::vector<UEdge>> u_adj(2 * Nu);
    for (int32_t uid = 0; uid < Nu; ++uid) {
        if (unitigs[uid].is_circular) continue;
        int32_t tail_fwd = unitigs[uid].onodes.back();
        int32_t tail_rev = unitigs[uid].onodes.front() ^ 1;
        for (const auto& e : irred[tail_fwd]) {
            int32_t dst_ou = end_to_ou[e.to];
            if (dst_ou >= 0) u_adj[2 * uid].push_back({dst_ou, e.ovl});
        }
        for (const auto& e : irred[tail_rev]) {
            int32_t dst_ou = end_to_ou[e.to];
            if (dst_ou >= 0) u_adj[2 * uid + 1].push_back({dst_ou, e.ovl});
        }
    }

    auto dedup_u_adj = [&]() {
        for (auto& vec : u_adj) {
            std::sort(vec.begin(), vec.end(), [](const UEdge& a, const UEdge& b) {
                if (a.to != b.to) return a.to < b.to;
                return a.ovl_rle > b.ovl_rle;
            });
            vec.erase(std::unique(vec.begin(), vec.end(), [](const UEdge& a, const UEdge& b) {
                return a.to == b.to;
            }), vec.end());
        }
    };
    dedup_u_adj();

    auto remove_u_edge = [&](int32_t a, int32_t b) {
        auto rm = [](std::vector<UEdge>& vec, int32_t target) {
            vec.erase(std::remove_if(vec.begin(), vec.end(),
                      [&](const UEdge& e) { return e.to == target; }), vec.end());
        };
        rm(u_adj[a], b);
        rm(u_adj[b ^ 1], a ^ 1);
    };

    auto kill_unitig = [&](int32_t uid) {
        if (!unitigs[uid].alive) return;
        unitigs[uid].alive = false;
        int32_t o0 = 2 * uid, o1 = 2 * uid + 1;
        auto outs0 = u_adj[o0];
        auto outs1 = u_adj[o1];
        for (const auto& e : outs0) remove_u_edge(o0, e.to);
        for (const auto& e : outs1) remove_u_edge(o1, e.to);
    };

    auto compact_unitig_chains = [&]() {
        bool merged_any = true;
        while (merged_any) {
            merged_any = false;
            for (int32_t uid = 0; uid < Nu; ++uid) {
                if (!unitigs[uid].alive || unitigs[uid].is_circular) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    int32_t ou = 2 * uid + dir;
                    if (u_adj[ou].size() != 1) continue;
                    int32_t nxt = u_adj[ou][0].to;
                    int32_t ovl = u_adj[ou][0].ovl_rle;
                    int32_t nuid = nxt >> 1;
                    if (nuid == uid) {
                        if (u_adj[ou ^ 1].size() == 1 && u_adj[ou ^ 1][0].to == (ou ^ 1)) {
                            unitigs[uid].is_circular = true;
                            unitigs[uid].wrap_ovl = ovl;
                            remove_u_edge(ou, nxt);
                            merged_any = true;
                        }
                        continue;
                    }
                    if (!unitigs[nuid].alive || unitigs[nuid].is_circular) continue;
                    if (u_adj[nxt ^ 1].size() != 1 || u_adj[nxt ^ 1][0].to != (ou ^ 1)) continue;

                    if (dir == 1) {
                        std::reverse(unitigs[uid].onodes.begin(), unitigs[uid].onodes.end());
                        for (int32_t& nd : unitigs[uid].onodes) nd ^= 1;
                        std::reverse(unitigs[uid].ovls.begin(), unitigs[uid].ovls.end());
                        std::vector<UEdge> e_fwd = u_adj[2 * uid];
                        std::vector<UEdge> e_rev = u_adj[2 * uid + 1];
                        for (const auto& e : e_fwd) remove_u_edge(2 * uid, e.to);
                        for (const auto& e : e_rev) remove_u_edge(2 * uid + 1, e.to);
                        for (const auto& e : e_fwd) {
                            u_adj[2 * uid + 1].push_back(e);
                            u_adj[e.to ^ 1].push_back({2 * uid, e.ovl_rle});
                        }
                        for (const auto& e : e_rev) {
                            u_adj[2 * uid].push_back(e);
                            u_adj[e.to ^ 1].push_back({2 * uid + 1, e.ovl_rle});
                        }
                        ou = 2 * uid;
                    }

                    remove_u_edge(ou, nxt);
                    unitigs[uid].ovls.push_back(ovl);
                    const auto& n_nodes = unitigs[nuid].onodes;
                    const auto& n_ovls  = unitigs[nuid].ovls;
                    if ((nxt & 1) == 0) {
                        for (int32_t nd : n_nodes) unitigs[uid].onodes.push_back(nd);
                        for (int32_t ov : n_ovls)  unitigs[uid].ovls.push_back(ov);
                    } else {
                        for (int k = (int)n_nodes.size() - 1; k >= 0; --k) unitigs[uid].onodes.push_back(n_nodes[k] ^ 1);
                        for (int k = (int)n_ovls.size() - 1; k >= 0; --k)  unitigs[uid].ovls.push_back(n_ovls[k]);
                    }
                    double w1 = (double)unitigs[uid].est_bp, w2 = (double)unitigs[nuid].est_bp;
                    double wsum = std::max(1.0, w1 + w2);
                    unitigs[uid].mean_depth = (float)((unitigs[uid].mean_depth * w1 + unitigs[nuid].mean_depth * w2) / wsum);
                    unitigs[uid].mean_tot_depth = (float)((unitigs[uid].mean_tot_depth * w1 + unitigs[nuid].mean_tot_depth * w2) / wsum);
                    unitigs[uid].mean_compat = (float)((unitigs[uid].mean_compat * w1 + unitigs[nuid].mean_compat * w2) / wsum);
                    unitigs[uid].mean_mocc = (float)((unitigs[uid].mean_mocc * w1 + unitigs[nuid].mean_mocc * w2) / wsum);
                    unitigs[uid].phased_frac = (float)((unitigs[uid].phased_frac * w1 + unitigs[nuid].phased_frac * w2) / wsum);
                    unitigs[uid].est_bp = (int32_t)std::min<int64_t>((int64_t)unitigs[uid].est_bp + std::max(1, unitigs[nuid].est_bp - (int)(ovl * 1.33)), 2000000000LL);
                    unitigs[uid].read_trio1 += unitigs[nuid].read_trio1;
                    unitigs[uid].read_trio2 += unitigs[nuid].read_trio2;
                    unitigs[uid].pre_trio1 = (int32_t)std::min<int64_t>((int64_t)unitigs[uid].pre_trio1 + unitigs[nuid].pre_trio1, 1000000000LL);
                    unitigs[uid].pre_trio2 = (int32_t)std::min<int64_t>((int64_t)unitigs[uid].pre_trio2 + unitigs[nuid].pre_trio2, 1000000000LL);
                    // Clear duplicated flag when merging with an unduplicated segment; halved mean_compat already marks the copy 1n.
                    unitigs[uid].duplicated = (unitigs[uid].duplicated && unitigs[nuid].duplicated);

                    auto nxt_outs = u_adj[nxt];
                    for (const auto& e : nxt_outs) {
                        remove_u_edge(nxt, e.to);
                        int32_t dst = (e.to == (nxt ^ 1)) ? (ou ^ 1) : e.to;
                        u_adj[ou].push_back({dst, e.ovl_rle});
                        u_adj[dst ^ 1].push_back({ou ^ 1, e.ovl_rle});
                    }
                    unitigs[nuid].alive = false;
                    merged_any = true;
                    break;
                }
            }
        }
        dedup_u_adj();
    };

    auto run_unitig_ising_bp = [&](bool use_seq_trio) {
        if (!trio.active) return;
        std::vector<int32_t> read2uid(N, -1);
        for (int32_t uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive) continue;
            for (int32_t nd : unitigs[uid].onodes) {
                uint32_t gid = local2global[nd >> 1];
                if (gid < N && read2uid[gid] < 0) read2uid[gid] = uid;
            }
        }
        std::vector<uint8_t> skip_bp(Nu, 0);
        if (!use_seq_trio) {
            for (int32_t uid = 0; uid < Nu; ++uid) {
                if (unitigs[uid].alive && is_likely_2n(uid)) skip_bp[uid] = 1;
            }
        }
        std::vector<double> h(Nu, 0.0);
        for (int32_t uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive || skip_bp[uid]) continue;
            int c1 = use_seq_trio ? unitigs[uid].trio_c1 : unitigs[uid].pre_trio1;
            int c2 = use_seq_trio ? unitigs[uid].trio_c2 : unitigs[uid].pre_trio2;
            h[uid] = std::clamp((double)(c1 - c2) * 0.5, -20.0, 20.0);
        }
        // Aggregate signed read-pair coalescent LLRs onto unitig pairs (0-SNP edges carry J = 0!)
        struct UE { int32_t a, b; float j; };
        std::vector<UE> raw_e;
        raw_e.reserve(ovl_res.repulsive_pairs.size() / 4 + 1024);
        for (const auto& co : ovl_res.dovetails) {
            if (std::abs(co.j_llr) < 1e-3f) continue;
            int32_t ua = (co.u < N) ? read2uid[co.u] : -1;
            int32_t ub = (co.v < N) ? read2uid[co.v] : -1;
            if (ua >= 0 && ub >= 0 && ua != ub && !skip_bp[ua] && !skip_bp[ub]) {
                if (ua > ub) std::swap(ua, ub);
                raw_e.push_back({ua, ub, co.j_llr});
            }
        }
        for (const auto& re : ovl_res.repulsive_pairs) {
            if (re.u < 0 || re.v < 0) continue;
            int32_t ua = ((uint32_t)re.u < N) ? read2uid[(uint32_t)re.u] : -1;
            int32_t ub = ((uint32_t)re.v < N) ? read2uid[(uint32_t)re.v] : -1;
            if (ua >= 0 && ub >= 0 && ua != ub && !skip_bp[ua] && !skip_bp[ub]) {
                if (ua > ub) std::swap(ua, ub);
                raw_e.push_back({ua, ub, re.J});
            }
        }
        std::sort(raw_e.begin(), raw_e.end(), [](const UE& x, const UE& y) {
            if (x.a != y.a) return x.a < y.a;
            return x.b < y.b;
        });
        std::vector<carina::IsingEdge> iedges;
        iedges.reserve(raw_e.size() / 2 + 64);
        for (size_t i = 0; i < raw_e.size(); ) {
            size_t j = i + 1;
            double js = (double)raw_e[i].j;
            while (j < raw_e.size() && raw_e[j].a == raw_e[i].a && raw_e[j].b == raw_e[i].b) {
                js += (double)raw_e[j].j;
                ++j;
            }
            if (std::abs(js) >= 1.0) {
                iedges.push_back({raw_e[i].a, raw_e[i].b, (float)std::clamp(js * 0.25, -10.0, 10.0)});
            }
            i = j;
        }
        auto bel = carina::solve_ising_bp(Nu, h, iedges, 40, 0.5, 1e-4);
        for (int32_t uid = 0; uid < Nu; ++uid) unitigs[uid].bp_belief = (float)bel[uid];
    };

    auto trio_polarity = [&](int32_t uid) -> int {
        if (!trio.active) return 0;
        if (is_likely_2n(uid)) return 0; // collapsed 2n homozygous bridge belongs to both haplotypes
        int c1 = unitigs[uid].pre_trio1, c2 = unitigs[uid].pre_trio2;
        if (c1 >= 3 && c1 >= 4 * c2 + 1) return +1;
        if (c2 >= 3 && c2 >= 4 * c1 + 1) return -1;
        if (unitigs[uid].bp_belief >= 4.0f) return +1;
        if (unitigs[uid].bp_belief <= -4.0f) return -1;
        return 0;
    };
    auto is_strict_1n_phased = [&](int32_t uid, int pol) -> bool {
        if (pol == 0 || is_high_repeat(uid) || is_likely_2n(uid)) return false;
        double l1n = local_1n(uid);
        auto [i1, i2] = interior_trio_reads(uid);
        int imaj = (pol > 0) ? i1 : i2;
        int imin = (pol > 0) ? i2 : i1;
        bool strong_int = (imaj >= 3 && imaj >= 4 * imin + 1);
        if ((double)unitigs[uid].mean_compat >= (strong_int ? 1.65 : 1.25) * l1n) return false;
        int cmaj = (pol > 0) ? unitigs[uid].pre_trio1 : unitigs[uid].pre_trio2;
        int cmin = (pol > 0) ? unitigs[uid].pre_trio2 : unitigs[uid].pre_trio1;
        if (cmaj >= 4 && cmaj >= 4 * cmin + 1) return true;
        double bb = (double)pol * (double)unitigs[uid].bp_belief;
        return (bb >= 8.0 && cmin == 0);
    };

    // Compact any split non-branching chains created during initial unitig extraction (B2-1)
    compact_unitig_chains();
    run_unitig_ising_bp(false);
    bool bp_dirty = false;
    uint64_t n_sg_xcut = 0;

    // Step 5: Iterative String-Graph Simplification:
    //   5.0 Trio cross-parental edge pruning between 1n unitigs (avoids severing bridges above the 2n depth threshold)
    //   5a. Dead-end tip clipping
    //   5b. Bounded-size superbubble & error/same-haplotype bubble popping
    //   5c. Trio-evidenced 2-in -> H -> 2-out homozygous bridge unzipping
    //   5d. Terminal diploid fork duplication
    for (int round = 0; round < 200; ++round) {
        int changes = 0;
        if (trio.active && bp_dirty) {
            run_unitig_ising_bp(false);
            bp_dirty = false;
        }

        // 5.0 (Trio mode): Prune impossible direct cross-parental edges (PAT <-> MAT)
        //     strictly between 1n unitigs with strong opposite Trio or Ising-BP polarity.
        if (trio.active) {
            int xcut = 0;
            for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
                int32_t u = ou >> 1;
                if (!unitigs[u].alive) continue;
                int pu = trio_polarity(u);
                if (!is_strict_1n_phased(u, pu)) continue;
                auto outs = u_adj[ou];
                for (const auto& e : outs) {
                    int32_t v = e.to >> 1;
                    if (!unitigs[v].alive) continue;
                    int pv = trio_polarity(v);
                    if (pv != 0 && pu * pv < 0 && is_strict_1n_phased(v, pv)) {
                        remove_u_edge(ou, e.to);
                        xcut++;
                    }
                }
            }
            if (xcut > 0) {
                changes += xcut;
                n_sg_xcut += (uint64_t)xcut;
                compact_unitig_chains();
                bp_dirty = true;
            }
            // 5.0b: Remove short (1,1) unphased cross-parental bridges L -> b -> R where L and R
            //       have opposite strong polarity and each already continues to a same-polarity unitig.
            int xbr = 0;
            for (int32_t b = 0; b < Nu; ++b) {
                if (!unitigs[b].alive || unitigs[b].is_circular) continue;
                if (unitigs[b].est_bp >= (int32_t)(2.5 * med_read_bp)) continue;
                if (u_adj[2 * b].size() != 1 || u_adj[2 * b + 1].size() != 1) continue;
                if (trio_polarity(b) != 0) continue;
                int32_t L = u_adj[2 * b + 1][0].to ^ 1;
                int32_t R = u_adj[2 * b][0].to;
                int32_t uL = L >> 1, uR = R >> 1;
                if (uL == b || uR == b || uL == uR || !unitigs[uL].alive || !unitigs[uR].alive) continue;
                int pL = trio_polarity(uL), pR = trio_polarity(uR);
                if (pL * pR >= 0 || !is_strict_1n_phased(uL, pL) || !is_strict_1n_phased(uR, pR)) continue;
                bool L_has_same = false, R_has_same = false;
                for (const auto& e : u_adj[L]) {
                    if ((e.to >> 1) != b && trio_polarity(e.to >> 1) == pL) { L_has_same = true; break; }
                }
                for (const auto& e : u_adj[R ^ 1]) {
                    if ((e.to >> 1) != b && trio_polarity(e.to >> 1) == pR) { R_has_same = true; break; }
                }
                if (L_has_same && R_has_same) {
                    kill_unitig(b);
                    xbr++;
                }
            }
            if (xbr > 0) {
                changes += xbr;
                n_sg_xcut += (uint64_t)xbr;
                compact_unitig_chains();
                bp_dirty = true;
            }
        }

        // 5a. Dead-end tip clipping (<= 4 unitigs and < 2.5 * med_read_bp)
        for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
            if (!unitigs[ou >> 1].alive || unitigs[ou >> 1].is_circular) continue;
            if (u_adj[ou].size() < 2) continue;
            struct TipBr { std::vector<int32_t> uids; int32_t bp = 0; bool dead = false; };
            std::vector<TipBr> brs(u_adj[ou].size());
            bool any_live = false;
            int32_t max_bp = 0;
            for (size_t i = 0; i < u_adj[ou].size(); ++i) {
                int32_t cur = u_adj[ou][i].to;
                for (int step = 0; step < 4; ++step) {
                    int32_t cu = cur >> 1;
                    if (!unitigs[cu].alive) { brs[i].dead = true; break; }
                    brs[i].uids.push_back(cu);
                    brs[i].bp += unitigs[cu].est_bp;
                    if (step > 0 && u_adj[cur ^ 1].size() > 1) break;
                    if (u_adj[cur].empty()) { brs[i].dead = true; break; }
                    if (u_adj[cur].size() > 1) break;
                    cur = u_adj[cur][0].to;
                }
                if (!brs[i].dead) any_live = true;
                max_bp = std::max(max_bp, brs[i].bp);
            }
            for (const auto& tb : brs) {
                if (tb.dead && tb.bp < (int32_t)(2.5 * med_read_bp) &&
                    (any_live || max_bp > tb.bp + med_read_bp / 2)) {
                    for (int32_t u_kill : tb.uids) {
                        if (unitigs[u_kill].alive) {
                            kill_unitig(u_kill);
                            out.n_tips_pruned++;
                            changes++;
                        }
                    }
                }
            }
        }
        if (changes > 0) { compact_unitig_chains(); bp_dirty = true; }

        // 5b. Bounded-size superbubble & error/same-haplotype bubble popping (<= 32 interior nodes)
        int bub_pop = 0;
        for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
            if (!unitigs[ou >> 1].alive || unitigs[ou >> 1].is_circular) continue;
            if (u_adj[ou].size() < 2) continue;

            std::unordered_map<int32_t, int> seen_in;
            std::vector<int32_t> ready;
            std::vector<int32_t> visited_sb;
            auto is_in_sb = [&](int32_t x) {
                return std::find(visited_sb.begin(), visited_sb.end(), x) != visited_sb.end();
            };

            int32_t sink = -1;
            bool ok = true;
            for (const auto& e : u_adj[ou]) {
                int32_t w = e.to;
                if ((w >> 1) == (ou >> 1)) { ok = false; break; }
                seen_in[w]++;
                if (seen_in[w] == (int)u_adj[w ^ 1].size()) ready.push_back(w);
            }
            while (ok && !ready.empty()) {
                if (ready.size() == 1 && seen_in.size() == visited_sb.size() + 1) {
                    int32_t cand = ready.back();
                    bool back_loop = false;
                    for (const auto& e : u_adj[cand]) if (e.to == ou || is_in_sb(e.to)) { back_loop = true; break; }
                    if (!back_loop && !visited_sb.empty()) { sink = cand; break; }
                }
                int32_t v = ready.back();
                ready.pop_back();
                if ((v >> 1) == (ou >> 1) || is_in_sb(v) || is_in_sb(v ^ 1)) { ok = false; break; }
                visited_sb.push_back(v);
                if (visited_sb.size() > 32) { ok = false; break; }
                if (u_adj[v].empty()) { ok = false; break; }
                for (const auto& e : u_adj[v]) {
                    int32_t w = e.to;
                    if (w == ou || is_in_sb(w)) { ok = false; break; }
                    seen_in[w]++;
                    if (seen_in[w] == (int)u_adj[w ^ 1].size()) ready.push_back(w);
                }
            }

            if (!ok || sink < 0 || visited_sb.empty()) continue;
            int32_t max_int_bp = 0;
            for (int32_t v : visited_sb) {
                if (!unitigs[v >> 1].alive || (v >> 1) == (sink >> 1)) { ok = false; break; }
                max_int_bp = std::max(max_int_bp, unitigs[v >> 1].est_bp);
            }
            if (!ok) continue;

            // Case 1: Clean 2-arm symmetric bubble ou -> {a, b} -> sink
            if (visited_sb.size() == 2 && u_adj[ou].size() == 2) {
                int32_t a = u_adj[ou][0].to, b = u_adj[ou][1].to;
                int32_t ua = a >> 1, ub = b >> 1;
                if (u_adj[a].size() == 1 && u_adj[b].size() == 1 &&
                    u_adj[a][0].to == sink && u_adj[b][0].to == sink) {
                    int pa = trio_polarity(ua), pb = trio_polarity(ub);
                    int pou = trio_polarity(ou >> 1), psink = trio_polarity(sink >> 1);
                    bool same_trio = (trio.active && pa != 0 && pb != 0 && pa == pb);
                    bool same_flank = (trio.active && pou != 0 && pou == psink && pa != -pou && pb != -pou &&
                                       std::max(unitigs[ua].est_bp, unitigs[ub].est_bp) < (int32_t)(4.0 * med_read_bp));
                    size_t na = unitigs[ua].onodes.size(), nb = unitigs[ub].onodes.size();
                    float da = unitigs[ua].mean_depth, db = unitigs[ub].mean_depth;
                    bool tiny_err = (std::min(na, nb) <= 2 && std::max(unitigs[ua].est_bp, unitigs[ub].est_bp) < (int32_t)(2.2 * med_read_bp) &&
                                     (std::max(na, nb) >= std::min(na, nb) * 2 || std::min(da, db) < 0.35f * std::max(da, db)));
                    if (same_trio || same_flank || tiny_err) {
                        bool kill_a = false;
                        if (same_flank && pa == pou && pb != pou) kill_a = false;
                        else if (same_flank && pb == pou && pa != pou) kill_a = true;
                        else kill_a = (na != nb) ? (na < nb) :
                                      (unitigs[ua].est_bp != unitigs[ub].est_bp ? unitigs[ua].est_bp < unitigs[ub].est_bp : da < db);
                        kill_unitig(kill_a ? ua : ub);
                        bub_pop++;
                        out.n_err_bubbles_popped++;
                    }
                    continue;
                }
            }

            // Case 2: Triangle detour ou -> {a, sink} with a -> sink
            if (visited_sb.size() == 1 && u_adj[ou].size() == 2) {
                int32_t uarm = visited_sb[0] >> 1;
                if (unitigs[uarm].est_bp < (int32_t)(2.5 * med_read_bp) && unitigs[uarm].onodes.size() <= 3) {
                    kill_unitig(uarm);
                    bub_pop++;
                    out.n_err_bubbles_popped++;
                    continue;
                }
            }

            // Case 3: Multi-node short superbubble (<= 32 nodes)
            bool pop_multi = false;
            if (trio.active) {
                bool has_p = false, has_m = false;
                for (int32_t v : visited_sb) {
                    int p = trio_polarity(v >> 1);
                    if (p > 0) has_p = true;
                    if (p < 0) has_m = true;
                }
                if (!(has_p && has_m) && max_int_bp < (int32_t)(3.0 * med_read_bp)) pop_multi = true;
            } else if (max_int_bp < (int32_t)(2.2 * med_read_bp)) {
                pop_multi = true;
            }

            if (pop_multi) {
                std::unordered_map<int32_t, int64_t> best_sc;
                std::unordered_map<int32_t, int32_t> prev_nd;
                best_sc[ou] = 0;
                std::vector<int32_t> order_sb = {ou};
                for (int32_t v : visited_sb) order_sb.push_back(v);
                for (int32_t u_sb : order_sb) {
                    auto it = best_sc.find(u_sb);
                    if (it == best_sc.end()) continue;
                    for (const auto& e : u_adj[u_sb]) {
                        int32_t w = e.to;
                        if (w != sink && !is_in_sb(w)) continue;
                        int64_t add = (w == sink) ? 0 : (int64_t)unitigs[w >> 1].onodes.size() * 1000LL + (int64_t)unitigs[w >> 1].est_bp / 100LL;
                        int64_t cand = it->second + add;
                        if (!best_sc.count(w) || cand > best_sc[w]) {
                            best_sc[w] = cand;
                            prev_nd[w] = u_sb;
                        }
                    }
                }
                if (prev_nd.count(sink)) {
                    std::vector<uint8_t> keep_sb(visited_sb.size(), 0);
                    int32_t cur = prev_nd[sink];
                    while (cur != ou) {
                        for (size_t i = 0; i < visited_sb.size(); ++i) if (visited_sb[i] == cur) keep_sb[i] = 1;
                        if (!prev_nd.count(cur)) break;
                        cur = prev_nd[cur];
                    }
                    bool best_uses_int = (prev_nd[sink] != ou);
                    if (best_uses_int) remove_u_edge(ou, sink);
                    for (size_t i = 0; i < visited_sb.size(); ++i) {
                        if (!keep_sb[i] && unitigs[visited_sb[i] >> 1].alive) {
                            kill_unitig(visited_sb[i] >> 1);
                            bub_pop++;
                            out.n_err_bubbles_popped++;
                        }
                    }
                }
            }
        }
        if (bub_pop > 0) {
            changes += bub_pop;
            compact_unitig_chains();
            bp_dirty = true;
        }

        // 5c. General 2-in -> H -> 2-out Homozygous Bridge Duplication & Phased Unzipping!
        int hb_ops = 0;
        if (changes == 0) {
            if (trio.active && bp_dirty) { run_unitig_ising_bp(false); bp_dirty = false; }
            struct HomBridge {
                int32_t h_uid;
                int32_t i0, i1, o0, o1;
                int32_t ovl_i1, ovl_o1;
            };
            std::vector<HomBridge> bridges;
            std::vector<uint8_t> touched(Nu, 0);

            for (int32_t h_uid = 0; h_uid < Nu; ++h_uid) {
                if (!unitigs[h_uid].alive || unitigs[h_uid].is_circular || unitigs[h_uid].duplicated) continue;
                if (touched[h_uid]) continue;
                int32_t H = 2 * h_uid;
                if (u_adj[H].size() != 2 || u_adj[H ^ 1].size() != 2) continue;

                int32_t i0 = u_adj[H ^ 1][0].to ^ 1;
                int32_t i1 = u_adj[H ^ 1][1].to ^ 1;
                int32_t ovl_i1 = u_adj[H ^ 1][1].ovl_rle;
                int32_t o0 = u_adj[H][0].to;
                int32_t o1 = u_adj[H][1].to;
                int32_t ovl_o0 = u_adj[H][0].ovl_rle;
                int32_t ovl_o1 = u_adj[H][1].ovl_rle;

                int32_t ui0 = i0 >> 1, ui1 = i1 >> 1, uo0 = o0 >> 1, uo1 = o1 >> 1;
                if (ui0 == h_uid || ui1 == h_uid || uo0 == h_uid || uo1 == h_uid) continue;
                if (ui0 == ui1 || uo0 == uo1) continue;
                if (touched[ui0] || touched[ui1] || touched[uo0] || touched[uo1]) continue;

                // Candidate diploid bridge H (2-in -> H -> 2-out, Trio mode only).
                // Requires 2n depth via is_likely_2n unless BOTH sides are already strongly polarized
                // (PAT, MAT) before any weak-marker tie-break (in which case 0.75 * min(est_1n, flank_mean)
                // accommodates local/subtelomeric depth dips), or at least one side is strongly (PAT, MAT)
                // with bridge depth >= 1.05 * min(est_1n, flank_mean).
                if (!trio.active) continue;
                if ((double)unitigs[h_uid].mean_compat > 3.2 * est_1n_compat) continue;

                int pi0 = trio_polarity(ui0), pi1 = trio_polarity(ui1);
                int po0 = trio_polarity(uo0), po1 = trio_polarity(uo1);
                const bool in_opp_strong = (pi0 * pi1 < 0);
                const bool out_opp_strong = (po0 * po1 < 0);
                const bool both_opp_strong = (in_opp_strong && out_opp_strong);
                // Resolve opposite-side weak disjoint hap-mer polarity when one side is already strongly (PAT, MAT);
                // weak calls never unlock the relaxed both_opp_strong depth/repeat/interior guards.
                bool used_weak_pol = false;
                auto disjoint_weak_pol = [&](int32_t ua, int32_t ub, int& pa, int& pb) {
                    if (pa != 0 || pb != 0) return;
                    if (is_high_repeat(ua) || is_high_repeat(ub)) return;
                    int a1 = unitigs[ua].pre_trio1, a2 = unitigs[ua].pre_trio2;
                    int b1 = unitigs[ub].pre_trio1, b2 = unitigs[ub].pre_trio2;
                    if (a1 >= 1 && a2 == 0 && b2 >= 1 && b1 == 0) { pa = +1; pb = -1; used_weak_pol = true; }
                    else if (a2 >= 1 && a1 == 0 && b1 >= 1 && b2 == 0) { pa = -1; pb = +1; used_weak_pol = true; }
                };
                if (in_opp_strong) disjoint_weak_pol(uo0, uo1, po0, po1);
                if (out_opp_strong) disjoint_weak_pol(ui0, ui1, pi0, pi1);

                if (!both_opp_strong && is_high_repeat(h_uid)) continue;
                if (both_opp_strong && idx_mocc >= 6.0 && (double)unitigs[h_uid].mean_mocc > 2.2 * idx_mocc) continue;
                double flank_mean = 0.25 * ((double)unitigs[ui0].mean_compat + unitigs[ui1].mean_compat +
                                            unitigs[uo0].mean_compat + unitigs[uo1].mean_compat);
                double ref_1n = std::min(est_1n_compat, std::max(3.0, flank_mean));
                bool h_ok_depth = is_likely_2n(h_uid) ||
                                  (both_opp_strong && (double)unitigs[h_uid].mean_compat >= 0.75 * ref_1n) ||
                                  (!used_weak_pol && (in_opp_strong || out_opp_strong) && (double)unitigs[h_uid].mean_compat >= 1.05 * ref_1n);
                bool h_ok_int = !has_phased_interior(h_uid);
                if (!h_ok_int && both_opp_strong) {
                    auto [i1c, i2c] = interior_trio_reads(h_uid);
                    int imaj = std::max(i1c, i2c), imin = std::min(i1c, i2c);
                    int pmaj = std::max(unitigs[h_uid].pre_trio1, unitigs[h_uid].pre_trio2);
                    h_ok_int = !(pmaj >= 12 && imaj >= 4 && imaj >= 5 * imin + 1);
                }
                if (!h_ok_depth || !h_ok_int) continue;

                bool ok_bridge = false;
                bool swap_out = false;
                // Strictly forbid any PAT(+1) <-> MAT(-1) switch across homozygous bridge H
                bool cis_valid   = (pi0 * po0 >= 0 && pi1 * po1 >= 0);
                bool trans_valid = (pi0 * po1 >= 0 && pi1 * po0 >= 0);
                int cis_score    = pi0 * po0 + pi1 * po1;
                int trans_score  = pi0 * po1 + pi1 * po0;
                if (cis_valid && cis_score >= 1 && (!trans_valid || cis_score > trans_score)) {
                    ok_bridge = true; swap_out = false;
                } else if (trans_valid && trans_score >= 1 && (!cis_valid || trans_score > cis_score)) {
                    ok_bridge = true; swap_out = true;
                } else if (!is_high_repeat(h_uid) && (double)unitigs[h_uid].mean_compat >= 1.05 * ref_1n && !has_phased_interior(h_uid)) {
                    // Unzipping of a short closed 2-arm 0/0-Trio bubble (e.g. Het x Het or STR; zero parental switch errors, local allele assignment follows canonical unitig order)
                    // directly adjacent to a (PAT, MAT) pair: both arms are preserved (one per haplotype) and
                    // immediately reconverge at a single shared non-repeat node W, so no long-range phase
                    // is guessed across the bubble and W becomes directly flanked by (PAT, MAT).
                    auto is_closed_zero_bub = [&](int32_t a, int32_t b, int32_t from_end) -> bool {
                        int32_t ua = a >> 1, ub = b >> 1;
                        if (unitigs[ua].pre_trio1 != 0 || unitigs[ua].pre_trio2 != 0) return false;
                        if (unitigs[ub].pre_trio1 != 0 || unitigs[ub].pre_trio2 != 0) return false;
                        if (unitigs[ua].read_trio1 != 0 || unitigs[ua].read_trio2 != 0) return false;
                        if (unitigs[ub].read_trio1 != 0 || unitigs[ub].read_trio2 != 0) return false;
                        if (std::max(unitigs[ua].est_bp, unitigs[ub].est_bp) >= (int32_t)(4.0 * med_read_bp)) return false;
                        if (u_adj[a ^ 1].size() != 1 || u_adj[a ^ 1][0].to != (from_end ^ 1)) return false;
                        if (u_adj[b ^ 1].size() != 1 || u_adj[b ^ 1][0].to != (from_end ^ 1)) return false;
                        if (u_adj[a].size() != 1 || u_adj[b].size() != 1) return false;
                        int32_t w = u_adj[a][0].to;
                        if (w != u_adj[b][0].to || (w >> 1) == h_uid || (w >> 1) == ua || (w >> 1) == ub) return false;
                        return !is_high_repeat(w >> 1) && u_adj[w ^ 1].size() == 2;
                    };
                    if (pi0 * pi1 < 0 && po0 == 0 && po1 == 0 && is_closed_zero_bub(o0, o1, H)) {
                        ok_bridge = true; swap_out = false;
                    } else if (po0 * po1 < 0 && pi0 == 0 && pi1 == 0 && is_closed_zero_bub(i0 ^ 1, i1 ^ 1, H ^ 1)) {
                        ok_bridge = true; swap_out = false;
                    }
                }

                if (ok_bridge) {
                    int32_t t_o0 = swap_out ? o1 : o0;
                    int32_t t_o1 = swap_out ? o0 : o1;
                    int32_t t_ovl_o1 = swap_out ? ovl_o0 : ovl_o1;
                    bridges.push_back({h_uid, i0, i1, t_o0, t_o1, ovl_i1, t_ovl_o1});
                    touched[h_uid] = touched[ui0] = touched[ui1] = touched[uo0] = touched[uo1] = 1;
                }
            }

            for (const auto& br : bridges) {
                int32_t copy_uid = (int32_t)unitigs.size();
                Unitig cu = unitigs[br.h_uid];
                cu.id = copy_uid; cu.duplicated = true; cu.mean_depth *= 0.5f; cu.mean_compat *= 0.5f;
                cu.read_trio1 = cu.read_trio2 = cu.pre_trio1 = cu.pre_trio2 = 0;
                unitigs[br.h_uid].duplicated = true; unitigs[br.h_uid].mean_depth *= 0.5f; unitigs[br.h_uid].mean_compat *= 0.5f;
                unitigs[br.h_uid].read_trio1 = unitigs[br.h_uid].read_trio2 = unitigs[br.h_uid].pre_trio1 = unitigs[br.h_uid].pre_trio2 = 0;
                unitigs.push_back(std::move(cu));
                u_adj.resize(unitigs.size() * 2);
                Nu = (int32_t)unitigs.size();

                int32_t H  = 2 * br.h_uid;
                int32_t H2 = 2 * copy_uid;
                remove_u_edge(br.i1, H);
                remove_u_edge(H, br.o1);
                u_adj[br.i1].push_back({H2, br.ovl_i1});
                u_adj[H2 ^ 1].push_back({br.i1 ^ 1, br.ovl_i1});
                u_adj[H2].push_back({br.o1, br.ovl_o1});
                u_adj[br.o1 ^ 1].push_back({H2 ^ 1, br.ovl_o1});
                hb_ops++;
                out.n_dip_bubbles_unzipped++;
            }
            if (hb_ops > 0) {
                changes += hb_ops;
                compact_unitig_chains();
                bp_dirty = true;
            }
        }

        // 5c2. Closed 2-exit unphased homozygous superbridge reduction (Trio mode):
        //      When a candidate 2n bridge H (2 opposite-phase inputs) opens into a short, strictly
        //      closed acyclic DAG S (<= 16 nodes, zero Trio hap-mers) terminating at exactly 2
        //      opposite-phase exits {o0, o1}, collapse S to its highest-support path P -> z -> {o0, o1}
        //      so compaction + Step 5c unzip the resulting single 2n bridge cleanly without guessing phase.
        if (changes == 0 && trio.active) {
            int sb_ops = 0;
            std::vector<uint8_t> touched(Nu, 0);
            for (int32_t h_uid = 0; h_uid < Nu; ++h_uid) {
                if (!unitigs[h_uid].alive || unitigs[h_uid].is_circular || unitigs[h_uid].duplicated || touched[h_uid]) continue;
                if (!is_likely_2n(h_uid) || has_phased_interior(h_uid)) continue;
                if (unitigs[h_uid].pre_trio1 != 0 || unitigs[h_uid].pre_trio2 != 0) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    int32_t H = 2 * h_uid + dir;
                    if (u_adj[H ^ 1].size() != 2 || u_adj[H].size() < 2) continue;
                    int32_t i0 = u_adj[H ^ 1][0].to ^ 1, i1 = u_adj[H ^ 1][1].to ^ 1;
                    int32_t ui0 = i0 >> 1, ui1 = i1 >> 1;
                    if (ui0 == h_uid || ui1 == h_uid || ui0 == ui1 || touched[ui0] || touched[ui1]) continue;
                    int pi0 = trio_polarity(ui0), pi1 = trio_polarity(ui1);
                    if (pi0 * pi1 >= 0) continue;

                    auto is_int_cand = [&](int32_t w) -> bool {
                        int32_t wu = w >> 1;
                        if (wu == h_uid || wu == ui0 || wu == ui1 || !unitigs[wu].alive || unitigs[wu].is_circular) return false;
                        if (touched[wu]) return false;
                        if (unitigs[wu].est_bp >= (int32_t)(2.5 * med_read_bp)) return false;
                        if (is_high_repeat(wu)) return false;
                        if (unitigs[wu].pre_trio1 != 0 || unitigs[wu].pre_trio2 != 0) return false;
                        return !u_adj[w].empty();
                    };

                    std::unordered_map<int32_t, int> seen_in;
                    std::unordered_map<int32_t, int> idx_in_S;
                    std::vector<int32_t> ready, S, exits;
                    auto add_exit = [&](int32_t w) {
                        if (std::find(exits.begin(), exits.end(), w) == exits.end()) exits.push_back(w);
                    };

                    bool ok = true;
                    for (const auto& e : u_adj[H]) {
                        int32_t w = e.to;
                        if ((w >> 1) == h_uid || w == (i0 ^ 1) || w == (i1 ^ 1)) { ok = false; break; }
                        int sc = ++seen_in[w];
                        if (is_int_cand(w)) {
                            if (sc == (int)u_adj[w ^ 1].size()) ready.push_back(w);
                        } else {
                            add_exit(w);
                        }
                    }
                    while (ok && !ready.empty()) {
                        int32_t v = ready.back();
                        ready.pop_back();
                        if (idx_in_S.count(v) || idx_in_S.count(v ^ 1)) { ok = false; break; }
                        idx_in_S[v] = (int)S.size();
                        S.push_back(v);
                        if (S.size() > 16) { ok = false; break; }
                        for (const auto& e : u_adj[v]) {
                            int32_t w = e.to;
                            if (w == H || w == (H ^ 1) || idx_in_S.count(w) || idx_in_S.count(w ^ 1)) { ok = false; break; }
                            int sc = ++seen_in[w];
                            if (is_int_cand(w)) {
                                if (sc == (int)u_adj[w ^ 1].size()) ready.push_back(w);
                            } else {
                                add_exit(w);
                            }
                        }
                    }
                    if (!ok || S.size() < 2 || exits.size() != 2 || seen_in.size() != S.size() + exits.size()) continue;
                    std::sort(exits.begin(), exits.end());
                    int32_t o0 = exits[0], o1 = exits[1];
                    int32_t uo0 = o0 >> 1, uo1 = o1 >> 1;
                    if (uo0 == uo1 || uo0 == h_uid || uo1 == h_uid || uo0 == ui0 || uo0 == ui1 || uo1 == ui0 || uo1 == ui1) continue;
                    if (touched[uo0] || touched[uo1]) continue;
                    if (seen_in[o0] != (int)u_adj[o0 ^ 1].size() || seen_in[o1] != (int)u_adj[o1 ^ 1].size()) continue;
                    if (trio_polarity(uo0) * trio_polarity(uo1) >= 0) continue;

                    // Topological-order longest-support path from H to a terminal z in S reaching both o0 and o1
                    const size_t ns = S.size();
                    std::vector<int64_t> best_sc(ns, -1);
                    std::vector<int32_t> prev_nd(ns, -2); // -1 = from H
                    auto node_w = [&](int32_t v) -> int64_t {
                        return (int64_t)unitigs[v >> 1].onodes.size() * 1000000LL
                             + (int64_t)unitigs[v >> 1].est_bp * 10LL
                             + (int64_t)std::llround(unitigs[v >> 1].mean_compat);
                    };
                    for (const auto& e : u_adj[H]) {
                        auto it = idx_in_S.find(e.to);
                        if (it != idx_in_S.end()) {
                            int64_t cand = node_w(e.to);
                            if (cand > best_sc[it->second]) { best_sc[it->second] = cand; prev_nd[it->second] = -1; }
                        }
                    }
                    for (size_t si = 0; si < ns; ++si) {
                        if (best_sc[si] < 0) continue;
                        for (const auto& e : u_adj[S[si]]) {
                            auto it = idx_in_S.find(e.to);
                            if (it != idx_in_S.end()) {
                                int64_t cand = best_sc[si] + node_w(e.to);
                                if (cand > best_sc[it->second]) { best_sc[it->second] = cand; prev_nd[it->second] = (int32_t)si; }
                            }
                        }
                    }
                    int best_z = -1;
                    for (size_t si = 0; si < ns; ++si) {
                        if (best_sc[si] < 0) continue;
                        bool r0 = false, r1 = false;
                        for (const auto& e : u_adj[S[si]]) {
                            if (e.to == o0) r0 = true;
                            else if (e.to == o1) r1 = true;
                        }
                        if (r0 && r1 && (best_z < 0 || best_sc[si] > best_sc[best_z])) best_z = (int)si;
                    }
                    if (best_z < 0) continue;

                    std::vector<int32_t> path_idx;
                    for (int cur = best_z; cur >= 0; cur = prev_nd[cur]) path_idx.push_back(cur);
                    std::reverse(path_idx.begin(), path_idx.end());
                    std::vector<uint8_t> keep_s(ns, 0);
                    for (int pi : path_idx) keep_s[pi] = 1;

                    // Preserve H's collapsed 2n copy-number ratio across the consensus path replacing S
                    double h_rat = (double)unitigs[h_uid].mean_compat / std::max(1.0, local_1n(h_uid));
                    for (int pi : path_idx) {
                        int32_t vu = S[pi] >> 1;
                        unitigs[vu].mean_compat = std::max(unitigs[vu].mean_compat, (float)(h_rat * local_1n(vu)));
                    }
                    // Strip any bypass edges from H or non-terminal path nodes directly to exits or later path nodes
                    std::vector<int32_t> chain;
                    chain.push_back(H);
                    for (int pi : path_idx) chain.push_back(S[pi]);
                    for (size_t ci = 0; ci + 1 < chain.size(); ++ci) {
                        int32_t u = chain[ci], nxt = chain[ci + 1];
                        auto outs = u_adj[u];
                        for (const auto& e : outs) {
                            if (e.to != nxt) remove_u_edge(u, e.to);
                        }
                    }
                    for (size_t si = 0; si < ns; ++si) {
                        touched[S[si] >> 1] = 1;
                        if (!keep_s[si] && unitigs[S[si] >> 1].alive) {
                            out.n_superbridge_killed_bp += (uint64_t)std::max(0, unitigs[S[si] >> 1].est_bp);
                            kill_unitig(S[si] >> 1);
                        }
                    }
                    touched[h_uid] = touched[ui0] = touched[ui1] = touched[uo0] = touched[uo1] = 1;
                    out.n_superbridges_reduced++;
                    sb_ops++;
                    break;
                }
            }
            if (sb_ops > 0) {
                changes += sb_ops;
                compact_unitig_chains();
                bp_dirty = true;
            }
        }

        // 5d. Terminal Diploid Fork Duplication: dead-end homozygous flank H -> {o0, o1}
        if (changes == 0) {
            struct TermFork { int32_t h_ou; int32_t o1; int32_t ovl1; };
            std::vector<TermFork> tfs;
            std::vector<uint8_t> touched(Nu, 0);
            for (int32_t h_uid = 0; h_uid < Nu; ++h_uid) {
                if (!unitigs[h_uid].alive || unitigs[h_uid].is_circular || unitigs[h_uid].duplicated || touched[h_uid]) continue;
                if (is_high_repeat(h_uid) || has_phased_interior(h_uid)) continue;
                if (trio.active) {
                    if ((double)unitigs[h_uid].mean_compat < 1.05 * est_1n_compat) continue;
                } else if (!is_likely_2n(h_uid)) {
                    continue;
                }
                for (int dir = 0; dir < 2; ++dir) {
                    int32_t H = 2 * h_uid + dir;
                    if (u_adj[H ^ 1].empty() && u_adj[H].size() == 2) {
                        int32_t o0 = u_adj[H][0].to, o1 = u_adj[H][1].to;
                        int32_t uo0 = o0 >> 1, uo1 = o1 >> 1;
                        if (uo0 == h_uid || uo1 == h_uid || uo0 == uo1 || touched[uo0] || touched[uo1]) continue;
                        bool is_dip_fork = false;
                        if (trio.active) {
                            int p0 = trio_polarity(uo0), p1 = trio_polarity(uo1);
                            if (p0 * p1 < 0) is_dip_fork = true;
                        } else if (unitigs[uo0].est_bp >= med_read_bp * 2 && unitigs[uo1].est_bp >= med_read_bp * 2) {
                            is_dip_fork = true;
                        }
                        if (is_dip_fork) {
                            tfs.push_back({H, o1, u_adj[H][1].ovl_rle});
                            touched[h_uid] = touched[uo0] = touched[uo1] = 1;
                            break;
                        }
                    }
                }
            }
            for (const auto& tf : tfs) {
                int32_t h_uid = tf.h_ou >> 1;
                int dir = tf.h_ou & 1;
                int32_t copy_uid = (int32_t)unitigs.size();
                Unitig cu = unitigs[h_uid];
                cu.id = copy_uid; cu.duplicated = true; cu.mean_depth *= 0.5f; cu.mean_compat *= 0.5f;
                cu.read_trio1 = cu.read_trio2 = cu.pre_trio1 = cu.pre_trio2 = 0;
                unitigs[h_uid].duplicated = true; unitigs[h_uid].mean_depth *= 0.5f; unitigs[h_uid].mean_compat *= 0.5f;
                unitigs[h_uid].read_trio1 = unitigs[h_uid].read_trio2 = unitigs[h_uid].pre_trio1 = unitigs[h_uid].pre_trio2 = 0;
                unitigs.push_back(std::move(cu));
                u_adj.resize(unitigs.size() * 2);
                Nu = (int32_t)unitigs.size();
                int32_t H2 = 2 * copy_uid + dir;
                remove_u_edge(tf.h_ou, tf.o1);
                u_adj[H2].push_back({tf.o1, tf.ovl1});
                u_adj[tf.o1 ^ 1].push_back({H2 ^ 1, tf.ovl1});
                changes++;
                out.n_dip_bubbles_unzipped++;
            }
            if (changes > 0) { compact_unitig_chains(); bp_dirty = true; }
        }

        if (changes == 0) break;
    }

    // Step 6: Parallel Streaming Sequence Spelling for ALL Alive Unitigs
    std::vector<int32_t> alive_uids;
    alive_uids.reserve(Nu);
    for (int32_t uid = 0; uid < Nu; ++uid) {
        if (unitigs[uid].alive && !unitigs[uid].onodes.empty()) alive_uids.push_back(uid);
    }

    #pragma omp parallel num_threads(n_threads)
    {
        std::string rseq;
        #pragma omp for schedule(dynamic, 16)
        for (size_t i = 0; i < alive_uids.size(); ++i) {
            int32_t uid = alive_uids[i];
            auto& U = unitigs[uid];
            U.seq.clear();
            U.seq.reserve((size_t)U.est_bp + 1024);
            for (size_t k = 0; k < U.onodes.size(); ++k) {
                int32_t nd = U.onodes[k];
                uint32_t gid = local2global[nd >> 1];
                if (nd & 1) store.decode_seq_rc(gid, rseq);
                else store.decode_seq(gid, rseq);
                if (k == 0) U.seq = rseq;
                else stitch_base_pair(U.seq, rseq, U.ovls[k - 1]);
            }
            if (U.is_circular && U.wrap_ovl > 0) trim_circular_base_seq(U.seq, U.wrap_ovl);
            if (trio.active && !U.seq.empty()) {
                auto [c1, c2] = trio.count_seq(U.seq, 4);
                U.trio_c1 = c1;
                U.trio_c2 = c2;
            }
        }
    }

    // Emit real bidirected unitig GFA records (S + L links)
    {
        std::vector<int32_t> uid2gfa(Nu, -1);
        int32_t gidx = 0;
        for (int32_t uid : alive_uids) {
            if (unitigs[uid].seq.size() < 250) continue;
            uid2gfa[uid] = ++gidx;
            out.gfa_segs.push_back({"utg" + std::to_string(gidx), unitigs[uid].seq, unitigs[uid].mean_compat});
        }
        for (int32_t uid : alive_uids) {
            if (uid2gfa[uid] < 0) continue;
            for (int dir = 0; dir < 2; ++dir) {
                int32_t ou = 2 * uid + dir;
                for (const auto& e : u_adj[ou]) {
                    int32_t duid = e.to >> 1;
                    if (uid2gfa[duid] < 0) continue;
                    if (ou <= (e.to ^ 1)) {
                        int ovl_bp = std::max(1, (int)(e.ovl_rle * 1.33));
                        out.gfa_links.push_back({
                            "utg" + std::to_string(uid2gfa[uid]), (dir == 0 ? '+' : '-'),
                            "utg" + std::to_string(uid2gfa[duid]), ((e.to & 1) == 0 ? '+' : '-'),
                            ovl_bp
                        });
                    }
                }
            }
        }
    }

    // Step 7: Final Phased Diploid Bubble-Chain Unzipping & Primary/Hap1/Hap2 Partitioning
    auto get_ou_seq = [&](int32_t ou) -> std::string {
        const auto& s = unitigs[ou >> 1].seq;
        return ((ou & 1) == 0) ? s : carina::revcomp(s);
    };

    struct DipBub {
        int32_t ou, oa, ob, ow;
        int32_t ovl_ua, ovl_ub, ovl_aw, ovl_bw;
        bool is_dip;
    };
    std::unordered_map<int32_t, DipBub> bub_from;
    std::vector<uint8_t> is_bub_sink(2 * Nu, 0);
    std::vector<uint8_t> is_bub_arm(Nu, 0);

    for (int32_t uid : alive_uids) {
        if (unitigs[uid].is_circular) continue;
        for (int dir = 0; dir < 2; ++dir) {
            int32_t ou = 2 * uid + dir;
            if (u_adj[ou].size() != 2) continue;
            int32_t e0 = u_adj[ou][0].to, ov0 = u_adj[ou][0].ovl_rle;
            int32_t e1 = u_adj[ou][1].to, ov1 = u_adj[ou][1].ovl_rle;
            int32_t u0 = e0 >> 1, u1 = e1 >> 1;
            if (u0 == u1 || u0 == uid || u1 == uid) continue;
            if (!unitigs[u0].alive || !unitigs[u1].alive) continue;

            if (u_adj[e0].size() == 1 && u_adj[e1].size() == 1 &&
                u_adj[e0 ^ 1].size() == 1 && u_adj[e1 ^ 1].size() == 1 &&
                u_adj[e0][0].to == u_adj[e1][0].to &&
                u_adj[e0 ^ 1][0].to == (ou ^ 1) && u_adj[e1 ^ 1][0].to == (ou ^ 1))
            {
                int32_t ow = u_adj[e0][0].to;
                int32_t ut = ow >> 1;
                if (ut != uid && ut != u0 && ut != u1 && u_adj[ow ^ 1].size() == 2) {
                    float da = unitigs[u0].mean_depth, db = unitigs[u1].mean_depth;
                    bool is_dip = (std::min(da, db) >= 2.5f && std::min(da, db) >= 0.25f * std::max(da, db));
                    int32_t oa = e0, ob = e1, oua = ov0, oub = ov1;
                    int32_t oaw = u_adj[e0][0].ovl_rle, obw = u_adj[e1][0].ovl_rle;
                    if (trio.active) {
                        auto seq_pol = [&](int32_t x) -> int {
                            int c1 = unitigs[x].trio_c1, c2 = unitigs[x].trio_c2;
                            if (c1 >= 3 && c1 >= 4 * c2 + 1) return +1;
                            if (c2 >= 3 && c2 >= 4 * c1 + 1) return -1;
                            return 0;
                        };
                        int pu = seq_pol(uid), pw = seq_pol(ut), p0 = seq_pol(u0), p1 = seq_pol(u1);
                        if ((pu != 0 && pu == pw && p0 != -pu && p1 != -pu) || (p0 != 0 && p0 == p1)) {
                            is_dip = false;
                            if (pu != 0 && p1 == pu && p0 != pu) { std::swap(oa, ob); std::swap(oua, oub); std::swap(oaw, obw); }
                            else if (unitigs[u1].onodes.size() > unitigs[u0].onodes.size()) { std::swap(oa, ob); std::swap(oua, oub); std::swap(oaw, obw); }
                        } else {
                            int d0 = unitigs[u0].trio_c1 - unitigs[u0].trio_c2;
                            int d1 = unitigs[u1].trio_c1 - unitigs[u1].trio_c2;
                            if (d1 > d0) { std::swap(oa, ob); std::swap(oua, oub); std::swap(oaw, obw); }
                        }
                    } else if (unitigs[u1].seq.size() > unitigs[u0].seq.size() ||
                              (unitigs[u1].seq.size() == unitigs[u0].seq.size() && unitigs[u1].mean_depth > unitigs[u0].mean_depth)) {
                        std::swap(oa, ob); std::swap(oua, oub); std::swap(oaw, obw);
                    }
                    bub_from[ou] = {ou, oa, ob, ow, oua, oub, oaw, obw, is_dip};
                    is_bub_sink[ow] = 1;
                    is_bub_arm[oa >> 1] = 1;
                    is_bub_arm[ob >> 1] = 1;
                }
            }
        }
    }

    std::vector<uint8_t> used_u(Nu, 0);
    auto make_ctg = [](std::string&& s, bool circ, float depth, int dosage, int n_t) {
        carina::ContigOut c;
        c.seq = carina::canonicalize_contig(s, circ);
        c.is_circular = circ;
        c.mean_depth = depth;
        c.dosage = dosage;
        c.n_templates = n_t;
        return c;
    };

    auto walk_chain = [&](int32_t start_ou) {
        std::string h1 = get_ou_seq(start_ou);
        std::string h2 = h1;
        bool chain_dip = false, chain_circ = false;
        int32_t wovl1 = 0, wovl2 = 0;
        used_u[start_ou >> 1] = 1;
        float d1 = unitigs[start_ou >> 1].mean_depth, d2 = d1;
        int n_nodes = (int)unitigs[start_ou >> 1].onodes.size();
        int cnt = 1;
        int32_t cur = start_ou;

        while (true) {
            auto it = bub_from.find(cur);
            if (it != bub_from.end()) {
                const auto& B = it->second;
                bool closes = (B.ow == start_ou);
                if (used_u[B.oa >> 1] || used_u[B.ob >> 1] || (!closes && used_u[B.ow >> 1])) break;
                used_u[B.oa >> 1] = 1;
                used_u[B.ob >> 1] = 1;
                if (!closes) used_u[B.ow >> 1] = 1;

                if (B.is_dip) {
                    chain_dip = true;
                    stitch_base_pair(h1, get_ou_seq(B.oa), B.ovl_ua);
                    stitch_base_pair(h2, get_ou_seq(B.ob), B.ovl_ub);
                    d1 += unitigs[B.oa >> 1].mean_depth;
                    d2 += unitigs[B.ob >> 1].mean_depth;
                    n_nodes += (int)unitigs[B.oa >> 1].onodes.size();
                    out.n_dip_bubbles_unzipped++;
                    if (closes) { chain_circ = true; wovl1 = B.ovl_aw; wovl2 = B.ovl_bw; break; }
                    std::string ws = get_ou_seq(B.ow);
                    stitch_base_pair(h1, ws, B.ovl_aw);
                    stitch_base_pair(h2, ws, B.ovl_bw);
                } else {
                    std::string as = get_ou_seq(B.oa);
                    stitch_base_pair(h1, as, B.ovl_ua);
                    stitch_base_pair(h2, as, B.ovl_ua);
                    if (closes) { chain_circ = true; wovl1 = B.ovl_aw; wovl2 = B.ovl_aw; break; }
                    std::string ws = get_ou_seq(B.ow);
                    stitch_base_pair(h1, ws, B.ovl_aw);
                    stitch_base_pair(h2, ws, B.ovl_aw);
                }
                ++cnt;
                cur = B.ow;
            } else if (u_adj[cur].size() == 1) {
                int32_t nxt = u_adj[cur][0].to;
                int32_t ovl = u_adj[cur][0].ovl_rle;
                if (nxt == start_ou && u_adj[start_ou ^ 1].size() == 1) {
                    chain_circ = true; wovl1 = wovl2 = ovl; break;
                }
                if (used_u[nxt >> 1] || is_bub_arm[nxt >> 1] || u_adj[nxt ^ 1].size() != 1) break;
                used_u[nxt >> 1] = 1;
                std::string ns = get_ou_seq(nxt);
                stitch_base_pair(h1, ns, ovl);
                stitch_base_pair(h2, ns, ovl);
                cur = nxt;
            } else {
                break;
            }
        }
        if (chain_circ) {
            trim_circular_base_seq(h1, wovl1);
            if (chain_dip) trim_circular_base_seq(h2, wovl2);
        }
        if (h1.size() >= 250) {
            if (chain_dip && h2.size() >= 250) {
                auto c1 = make_ctg(std::string(h1), chain_circ, d1 / cnt, 1, n_nodes);
                auto c2 = make_ctg(std::string(h2), chain_circ, d2 / cnt, 1, n_nodes);
                out.primary_contigs.push_back(c1);
                out.hap1_contigs.push_back(c1);
                out.hap2_contigs.push_back(c2);
                out.all_contigs.push_back(c1);
                out.all_contigs.push_back(c2);
            } else {
                uint8_t clab = trio.active ? trio.classify_seq(h1) : 0;
                auto c1 = make_ctg(std::string(h1), chain_circ, d1 / cnt, (clab != 0) ? 1 : 2, n_nodes);
                out.all_contigs.push_back(c1);
                if (clab == 1) { out.hap1_contigs.push_back(c1); out.primary_contigs.push_back(c1); }
                else if (clab == 2) { out.hap2_contigs.push_back(c1); }
                else { out.hap1_contigs.push_back(c1); out.hap2_contigs.push_back(c1); out.primary_contigs.push_back(c1); }
            }
        }
    };

    for (int32_t uid : alive_uids) {
        if (used_u[uid] || is_bub_arm[uid]) continue;
        for (int dir = 0; dir < 2; ++dir) {
            int32_t ou = 2 * uid + dir;
            if (bub_from.count(ou) && !is_bub_sink[ou]) { walk_chain(ou); break; }
        }
    }
    for (int32_t uid : alive_uids) {
        if (used_u[uid] || is_bub_arm[uid]) continue;
        for (int dir = 0; dir < 2; ++dir) {
            int32_t ou = 2 * uid + dir;
            if (bub_from.count(ou)) { walk_chain(ou); break; }
        }
    }

    // Pass 3: Standalone unitigs (fully phased chromosome arms & homozygous blocks!)
    std::vector<int32_t> rem_uids;
    for (int32_t uid : alive_uids) {
        if (used_u[uid]) continue;
        const auto& U = unitigs[uid];
        if (U.seq.size() < 250) continue;
        if (U.onodes.size() == 1 && U.mean_tot_depth < 2.5f) continue;
        // Filter isolated (0,0) single-read low-depth noise fragments when haploid depth is well-supported
        if (U.onodes.size() == 1 && !U.is_circular && u_adj[2 * uid].empty() && u_adj[2 * uid + 1].empty() &&
            est_1n_depth >= 8.0 && U.mean_depth < 0.70f * (float)est_1n_depth) {
            out.n_iso_dropped++;
            out.n_iso_dropped_bp += (uint64_t)U.seq.size();
            continue;
        }
        rem_uids.push_back(uid);
    }

    if (trio.active) {
        run_unitig_ising_bp(true);
        for (int32_t uid : rem_uids) {
            auto& U = unitigs[uid];
            int c1 = U.trio_c1, c2 = U.trio_c2;
            bool depth_hom = ((c1 + c2 < 10) && is_likely_2n(uid));
            bool is_hom = depth_hom || (c1 == c2 && std::abs(U.bp_belief) < 3.0f);
            bool is_h1 = !is_hom && (c1 > c2 || (c1 == c2 && U.bp_belief >= 3.0f));
            bool is_h2 = !is_hom && (c2 > c1 || (c1 == c2 && U.bp_belief <= -3.0f));
            auto co = make_ctg(std::string(U.seq), U.is_circular, U.mean_depth, is_hom ? 2 : 1, (int)U.onodes.size());
            out.all_contigs.push_back(co);
            if (is_h1) { out.hap1_contigs.push_back(co); out.primary_contigs.push_back(co); }
            else if (is_h2) { out.hap2_contigs.push_back(co); }
            else { out.hap1_contigs.push_back(co); out.hap2_contigs.push_back(co); out.primary_contigs.push_back(co); }
        }
    } else {
        const size_t R = rem_uids.size();
        std::sort(rem_uids.begin(), rem_uids.end(), [&](int32_t a, int32_t b) {
            if (unitigs[a].seq.size() != unitigs[b].seq.size()) return unitigs[a].seq.size() > unitigs[b].seq.size();
            return unitigs[a].seq < unitigs[b].seq;
        });

        std::vector<std::string> rle_rem(R);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 4)
        for (size_t i = 0; i < R; ++i) {
            rle_rem[i] = carina::rle_encode(unitigs[rem_uids[i]].seq).bases;
        }
        ShardedRleIndex cidx;
        if (R >= 2) cidx.build_from_contigs(rle_rem, 23, 81, n_threads, 8);

        std::vector<uint8_t> assign(R, 0); // 0=hom(both), 1=hap1+pri, 2=hap2
        std::vector<uint8_t> decided(R, 0);
        std::vector<RleMin> mins;
        std::vector<uint32_t> hit_ids;

        for (size_t i = 0; i < R; ++i) {
            if (decided[i]) continue;
            const auto& U = unitigs[rem_uids[i]];
            bool likely_hom = (U.phased_frac < 0.12f && is_likely_2n(rem_uids[i]));
            if (likely_hom || R < 2) {
                assign[i] = 0; decided[i] = 1;
                continue;
            }
            extract_rle_minimizers(rle_rem[i], 23, 81, mins);
            hit_ids.clear();
            for (const auto& m : mins) {
                const auto* ke = cidx.find_span(m.key);
                if (!ke) continue;
                for (uint32_t j = 0; j < ke->len; ++j) {
                    uint32_t cid = ShardedRleIndex::unpack_rid(cidx.postings[ke->beg + j]);
                    if (cid > i && !decided[cid]) hit_ids.push_back(cid);
                }
            }
            std::sort(hit_ids.begin(), hit_ids.end());
            bool found_partner = false;
            for (size_t hi = 0; hi < hit_ids.size(); ) {
                size_t hj = hi + 1;
                while (hj < hit_ids.size() && hit_ids[hj] == hit_ids[hi]) ++hj;
                uint32_t partner = hit_ids[hi];
                size_t nh = hj - hi;
                size_t est_partner_mins = std::max<size_t>(10, rle_rem[partner].size() / 42);
                if (nh >= 4 && nh * 4 >= est_partner_mins) {
                    assign[partner] = 2;
                    decided[partner] = 1;
                    found_partner = true;
                }
                hi = hj;
            }
            assign[i] = (found_partner || U.phased_frac >= 0.25f) ? 1 : 0;
            decided[i] = 1;
        }

        for (size_t i = 0; i < R; ++i) {
            const auto& U = unitigs[rem_uids[i]];
            auto co = make_ctg(std::string(U.seq), U.is_circular, U.mean_depth, assign[i] == 0 ? 2 : 1, (int)U.onodes.size());
            out.all_contigs.push_back(co);
            if (assign[i] == 1) { out.hap1_contigs.push_back(co); out.primary_contigs.push_back(co); }
            else if (assign[i] == 2) { out.hap2_contigs.push_back(co); }
            else { out.hap1_contigs.push_back(co); out.hap2_contigs.push_back(co); out.primary_contigs.push_back(co); }
        }
    }

    auto finalize_list = [](std::vector<carina::ContigOut>& vec, const std::string& pfx) {
        std::sort(vec.begin(), vec.end(), [](const carina::ContigOut& a, const carina::ContigOut& b) {
            if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
            return a.seq < b.seq;
        });
        for (size_t i = 0; i < vec.size(); ++i) {
            std::ostringstream oss;
            oss << pfx << (i + 1) << (vec[i].is_circular ? "_circ" : "_lin") << "_c" << vec[i].dosage;
            vec[i].name = oss.str();
        }
    };
    finalize_list(out.all_contigs, "ctg_");
    finalize_list(out.primary_contigs, "pri_");
    finalize_list(out.hap1_contigs, "h1_");
    finalize_list(out.hap2_contigs, "h2_");
    for (const auto& c : out.all_contigs) if (c.is_circular) out.n_circular++;

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[CARINA-EXT-SG] Assembled in " << dt << "s | non_cont=" << out.n_non_contained
              << " irred=" << out.n_irred_edges << " raw_utgs=" << out.n_raw_unitigs
              << " tips=" << out.n_tips_pruned << " err_bub=" << out.n_err_bubbles_popped
              << " dip_bub=" << out.n_dip_bubbles_unzipped << " sb_red=" << out.n_superbridges_reduced
              << " sb_bp=" << out.n_superbridge_killed_bp << " iso_drop=" << out.n_iso_dropped
              << " iso_bp=" << out.n_iso_dropped_bp << " xcut=" << n_sg_xcut << " est1n=" << std::fixed << std::setprecision(1) << est_1n_compat
              << " | all=" << out.all_contigs.size()
              << " pri=" << out.primary_contigs.size()
              << " h1=" << out.hap1_contigs.size()
              << " h2=" << out.hap2_contigs.size()
              << " circ=" << out.n_circular << "\n";
    return out;
}

// =============================================================================
// 3. Chunked Strand-Concordant Contig Polishing (Run-Length Histogram Median)
// =============================================================================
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
    for (int k = 0; k < n; ++k) {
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

    sc.dp.assign((size_t)m, K_seed);
    sc.prev.assign((size_t)m, -1);
    auto& prefix = sc.nw_dp;
    prefix.resize((size_t)m);
    int best_i = 0;
    for (int i = 0; i < m; ++i) {
        const int ui = raw_anc[i].first, vi = raw_anc[i].second;
        const int look = std::max(0, i - 32);
        for (int j = i - 1; j >= look; --j) {
            // A predecessor can add at most one seed. Ties keep the
            // more recent anchor, so no earlier index can improve this.
            if (sc.dp[i] - std::max(1, K_seed) >= prefix[j]) break;
            const int du = ui - raw_anc[j].first;
            const int dv = vi - raw_anc[j].second;
            if (du <= 0 || dv <= 0 || du > 3500 || dv > 3500) continue;
            const int dd = std::abs(du - dv);
            if (dd > std::max(32, (int)(0.16 * std::max(du, dv)) + 16)) continue;
            const int gain = std::min({K_seed, du, dv}) - dd / 4;
            const int cand = sc.dp[j] + std::max(1, gain);
            if (cand > sc.dp[i]) { sc.dp[i] = cand; sc.prev[i] = j; }
        }
        if (sc.dp[i] > sc.dp[best_i]) best_i = i;
        prefix[i] = sc.dp[best_i];
    }

    sc.chain.clear();
    for (int cur = best_i; cur >= 0; cur = sc.prev[cur]) sc.chain.push_back(raw_anc[cur]);
    std::reverse(sc.chain.begin(), sc.chain.end());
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

static inline uint64_t ext_polish_contigs_stream(
    std::vector<carina::ContigOut>& contigs,
    const PackedReadStore& raw_store,
    int n_threads,
    double emp_eps_rle = 0.005,
    const std::vector<uint8_t>* contig_hap = nullptr
) {
    if (contigs.empty() || raw_store.empty()) return 0;
    auto t_all0 = std::chrono::steady_clock::now();
    const int C = (int)contigs.size();
    const uint32_t N = (uint32_t)raw_store.size();

    std::vector<carina::RLESeq> c_rle(C);
    std::vector<std::string> c_rle_bases(C);
    std::vector<uint8_t> dirty(C, 1);
    std::vector<uint8_t> need_rle_refresh(C, 0);
    // Per-contig canonical raw-base edit intervals (4096-bp bins) guiding Round 2+ re-alignment
    constexpr uint32_t DBIN_SHIFT = 12u; // 4096 RLE/raw bases per spatial bin
    constexpr int DBIN_PAD = 4;          // +-16 kb pad so reads whose placement LL shifted are re-aligned
    constexpr uint32_t COV_SHIFT = 4u;   // 16 RLE bases per raw-coverage bin (16x less RAM & atomic traffic)
    std::vector<std::vector<uint8_t>> raw_dirty_bins((size_t)C);
    std::vector<uint8_t> rle_dirty_bins;
    std::vector<uint64_t> rle_dbin_off((size_t)C + 1, 0);

    uint64_t grand_changed = 0, grand_ins = 0, grand_del = 0, grand_sub = 0, grand_hp = 0, grand_trim = 0;
    constexpr int MAX_ROUNDS = 3;
    constexpr uint64_t CHUNK_MAX_RLE = 450000000ULL;
    constexpr uint32_t W_UNIT = 16u;
    constexpr uint32_t MAX_INS_RLE = 128u;

    // Compact 64-byte (single cache line) column vote table: rhp/rhn[r-1] for r=1..10, [10] for r>=11.
    struct ColVote {
        uint16_t bp[4], bn[4];
        uint16_t del_p, del_n;
        uint16_t rhp[11], rhn[11];
    };
    static_assert(sizeof(ColVote) == 64, "ColVote must stay 64 bytes for bounded WGS RAM");

    struct InsObs {
        uint64_t pos_key;
        uint32_t tok_off;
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

    auto weighted_med_u16 = [](std::vector<std::pair<uint16_t, uint32_t>>& obs) -> int {
        if (obs.empty()) return 1;
        std::sort(obs.begin(), obs.end(), [](const auto& a, const auto& b) {
            if (a.first != b.first) return a.first < b.first;
            return a.second < b.second;
        });
        uint64_t tot = 0;
        for (const auto& o : obs) tot += o.second;
        uint64_t acc = 0, half = (tot + 1) / 2;
        for (const auto& o : obs) { acc += o.second; if (acc >= half) return (int)o.first; }
        return (int)obs.back().first;
    };

    // Strand-symmetric concordance guard: blocks single-strand systematic artifacts
    // without rejecting low-depth minority-strand binomial variance (e.g., 10+ / 2-).
    auto strand_ok = [](uint32_t ap, uint32_t an, uint32_t np, uint32_t nn) -> bool {
        if (ap + an < 4u * W_UNIT) return false;
        if (np >= 3u * W_UNIT && ap * 4u < np) return false;
        if (nn >= 3u * W_UNIT && an * 4u < nn) return false;
        if (np >= 2u * W_UNIT && nn >= 2u * W_UNIT && (ap < W_UNIT || an < W_UNIT)) return false;
        return true;
    };

    // Interior affine-gap + local-burst-capped log-likelihood so one localized
    // unpolished complex/STR burst cannot drown out spaced heterozygous SNPs.
    auto score_aln_ll = [](const carina::RLESeq& CU, const carina::RLESeq& RV, const FastAln& aln) -> double {
        const int aln_len = aln.n_match + aln.n_sub + aln.n_indel;
        const int margin = (aln_len > 200) ? 40 : 0;
        const int ib_u = aln.u_beg + margin;
        const int ie_u = aln.u_end - margin;
        const int ib_v = aln.v_beg + margin;
        const int ie_v = aln.v_end - margin;
        int cu = aln.u_beg, cv = aln.v_beg;
        int last_ev_u = -1000000;
        double ll = 0.0;
        for (uint32_t cop : aln.cigar) {
            const uint32_t op = cop & 3u, len = cop >> 2;
            if (op == 0) {
                for (uint32_t k = 0; k < len; ++k) {
                    if (cu >= ib_u && cu < ie_u && cv >= ib_v && cv < ie_v) {
                        if (CU.bases[cu] != RV.bases[cv]) {
                            ll -= (cu - last_ev_u >= 50) ? 5.0 : 0.25;
                            last_ev_u = cu;
                        } else {
                            int dhp = std::abs((int)CU.runs[cu] - (int)RV.runs[cv]);
                            if (dhp >= 2) ll -= 1.0;
                        }
                    }
                    ++cu; ++cv;
                }
            } else {
                if (cu >= ib_u && cu < ie_u && cv >= ib_v && cv < ie_v) {
                    if (cu - last_ev_u >= 50) ll -= 5.5 + 0.25 * (double)(len - 1u);
                    else ll -= 0.25 * (double)len;
                    last_ev_u = cu;
                }
                if (op == 1) cv += (int)len;
                else cu += (int)len;
            }
        }
        return ll;
    };

    for (int round = 0; round < MAX_ROUNDS; ++round) {
        auto tr0 = std::chrono::steady_clock::now();
        const bool is_r0 = (round == 0);
        uint64_t tot_c_rle = 0;
        #pragma omp parallel for num_threads(n_threads) reduction(+:tot_c_rle) schedule(dynamic, 4)
        for (int cid = 0; cid < C; ++cid) {
            if (is_r0 || dirty[cid] || need_rle_refresh[cid]) {
                c_rle[cid] = carina::rle_encode(contigs[cid].seq);
                c_rle_bases[cid] = c_rle[cid].bases;
                need_rle_refresh[cid] = 0;
            }
            tot_c_rle += c_rle[cid].bases.size();
        }
        if (tot_c_rle == 0) break;

        // Map canonical raw-base edit bins to RLE-space bins for Round 2+ targeted re-alignment
        if (!is_r0) {
            rle_dbin_off.assign((size_t)C + 1, 0);
            for (int cid = 0; cid < C; ++cid) {
                uint64_t nb = dirty[cid] ? ((c_rle[cid].bases.size() >> DBIN_SHIFT) + 1ULL) : 0ULL;
                rle_dbin_off[(size_t)cid + 1] = rle_dbin_off[(size_t)cid] + nb;
            }
            rle_dirty_bins.assign(rle_dbin_off[(size_t)C], 0);
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 8)
            for (int cid = 0; cid < C; ++cid) {
                if (!dirty[cid]) continue;
                const auto& rdb = raw_dirty_bins[(size_t)cid];
                uint64_t bo = rle_dbin_off[(size_t)cid];
                uint64_t nb = rle_dbin_off[(size_t)cid + 1] - bo;
                if (contigs[cid].is_circular || rdb.empty()) {
                    std::memset(rle_dirty_bins.data() + bo, 1, nb);
                    continue;
                }
                const auto& runs = c_rle[cid].runs;
                size_t bp = 0;
                for (size_t p = 0; p < runs.size(); ++p) {
                    size_t rb = bp >> DBIN_SHIFT;
                    if (rb < rdb.size() && rdb[rb]) {
                        rle_dirty_bins[bo + (p >> DBIN_SHIFT)] = 1;
                    }
                    bp += runs[p];
                }
            }
        }

        auto is_rle_col_dirty = [&](int cid, uint32_t rle_p) -> bool {
            if (is_r0) return true;
            if (!dirty[cid]) return false;
            uint64_t bo = rle_dbin_off[(size_t)cid];
            uint64_t b = (uint64_t)(rle_p >> DBIN_SHIFT);
            uint64_t nb = rle_dbin_off[(size_t)cid + 1] - bo;
            return (b < nb) && (rle_dirty_bins[bo + b] != 0);
        };

        RleSeedParams sp = calibrate_rle_seed(tot_c_rle * 20ULL, emp_eps_rle);
        ShardedRleIndex cidx;
        cidx.build_from_contigs(c_rle_bases, sp.K, sp.W, n_threads, 64);

        uint64_t round_changed = 0, round_ins = 0, round_del = 0, round_sub = 0, round_hp = 0, round_trim = 0;
        std::vector<uint8_t> next_dirty(C, 0);
        std::vector<std::vector<uint8_t>> next_raw_dirty_bins((size_t)C);

        int c_start = 0;
        while (c_start < C) {
            int c_end = c_start;
            uint64_t chunk_rle = 0;
            while (c_end < C && (c_end == c_start || chunk_rle + c_rle[c_end].bases.size() <= CHUNK_MAX_RLE)) {
                chunk_rle += c_rle[c_end].bases.size();
                ++c_end;
            }
            const int Nc = c_end - c_start;
            bool any_dirty = false;
            for (int i = 0; i < Nc; ++i) if (dirty[c_start + i]) { any_dirty = true; break; }
            if (!any_dirty) { c_start = c_end; continue; }

            std::vector<uint64_t> c_off(Nc + 1, 0);
            std::vector<uint64_t> cov_off(Nc + 1, 0);
            for (int i = 0; i < Nc; ++i) {
                uint64_t lr = dirty[c_start + i] ? c_rle[c_start + i].bases.size() : 0ULL;
                c_off[i + 1] = c_off[i] + lr;
                uint64_t cb = (is_r0 && lr > 0 && !contigs[c_start + i].is_circular)
                    ? ((lr >> COV_SHIFT) + 1ULL) : 0ULL;
                cov_off[i + 1] = cov_off[i] + cb;
            }
            const uint64_t active_rle = c_off[Nc];
            std::vector<ColVote> votes(active_rle);
            std::memset(votes.data(), 0, votes.size() * sizeof(ColVote));
            std::vector<uint8_t> raw_cov(cov_off[Nc], 0);

            std::vector<std::vector<InsObs>> tl_ins((size_t)n_threads);
            std::vector<std::vector<uint8_t>> tl_ins_b((size_t)n_threads);
            std::vector<std::vector<uint16_t>> tl_ins_r((size_t)n_threads);
            std::vector<std::vector<LongRunObs>> tl_lrun((size_t)n_threads);

            #pragma omp parallel num_threads(n_threads)
            {
                const int tid = omp_get_thread_num();
                carina::RLESeq R_fwd, R_rc;
                std::vector<RleMin> mins;
                struct CHit { uint32_t cid; uint8_t rc; int32_t diag; int32_t cp; int32_t rp; };
                std::vector<CHit> chits;
                struct CCand { int nh; uint32_t cid; uint8_t rc; size_t beg, end; };
                std::vector<CCand> ccands;
                std::vector<std::pair<int32_t, int32_t>> anc;
                AlnScratch sc;
                PolGotohScratch gs;

                #pragma omp for schedule(dynamic, 64)
                for (uint32_t rid = 0; rid < N; ++rid) {
                    if (raw_store.meta[rid].rle_len < 200) continue;
                    raw_store.decode_rle(rid, R_fwd);
                    const int Lr = (int)R_fwd.bases.size();
                    extract_rle_minimizers(R_fwd.bases, sp.K, sp.W, mins);
                    if (mins.empty()) continue;

                    chits.clear();
                    for (const auto& m : mins) {
                        const auto* ke = cidx.find_span(m.key);
                        if (!ke) continue;
                        for (uint32_t j = 0; j < ke->len; ++j) {
                            uint64_t val = cidx.postings[ke->beg + j];
                            uint32_t cid = ShardedRleIndex::unpack_rid(val);
                            uint8_t cori = ShardedRleIndex::unpack_ori(val);
                            uint8_t rc = (m.ori != cori) ? 1u : 0u;
                            int32_t cp = (int32_t)ShardedRleIndex::unpack_pos(val);
                            int32_t rp = rc ? (Lr - (int32_t)m.pos - sp.K) : (int32_t)m.pos;
                            chits.push_back({cid, rc, cp - rp, cp, rp});
                        }
                    }
                    if (chits.empty()) continue;
                    std::sort(chits.begin(), chits.end(), [](const CHit& a, const CHit& b) {
                        if (a.cid != b.cid) return a.cid < b.cid;
                        if (a.rc != b.rc) return a.rc < b.rc;
                        if (a.diag != b.diag) return a.diag < b.diag;
                        return a.cp < b.cp;
                    });

                    ccands.clear();
                    const int32_t max_dg = std::max<int32_t>(1500, (int32_t)(0.12 * Lr));
                    for (size_t i = 0; i < chits.size(); ) {
                        size_t j = i + 1;
                        while (j < chits.size() && chits[j].cid == chits[i].cid && chits[j].rc == chits[i].rc &&
                               chits[j].diag - chits[j - 1].diag <= max_dg) ++j;
                        if (j - i >= 4) ccands.push_back({(int)(j - i), chits[i].cid, chits[i].rc, i, j});
                        i = j;
                    }
                    if (ccands.empty()) continue;
                    std::sort(ccands.begin(), ccands.end(), [](const CCand& a, const CCand& b) {
                        if (a.nh != b.nh) return a.nh > b.nh;
                        if (a.cid != b.cid) return a.cid < b.cid;
                        if (a.rc != b.rc) return a.rc < b.rc;
                        return a.beg < b.beg;
                    });

                    const size_t top_k = std::min<size_t>(6, ccands.size());
                    bool touches_dirty = false;
                    for (size_t k = 0; k < top_k && !touches_dirty; ++k) {
                        const int cid = (int)ccands[k].cid;
                        if (cid < c_start || cid >= c_end || !dirty[cid]) continue;
                        if (is_r0) { touches_dirty = true; break; }
                        for (size_t p = ccands[k].beg; p < ccands[k].end; ++p) {
                            if (is_rle_col_dirty(cid, (uint32_t)chits[p].cp)) { touches_dirty = true; break; }
                        }
                    }
                    if (!touches_dirty) continue;

                    struct ScoredAln { double ll; int32_t n_match; int k; FastAln aln; };
                    std::vector<ScoredAln> salns;
                    salns.reserve(top_k);
                    bool rc_decoded = false;
                    int32_t max_match = 0;
                    const uint8_t r_thap = raw_store.meta[rid].trio_hap;

                    for (size_t k = 0; k < top_k; ++k) {
                        const auto& cc = ccands[k];
                        if (cc.rc && !rc_decoded) { raw_store.decode_rle_rc(rid, R_rc); rc_decoded = true; }
                        const auto& RR = cc.rc ? R_rc : R_fwd;
                        anc.clear();
                        for (size_t p = cc.beg; p < cc.end; ++p) anc.emplace_back(chits[p].cp, chits[p].rp);
                        FastAln aln;
                        if (!pol_align_rle_pair(c_rle[cc.cid], RR, anc, sp.K, 300, std::max(0.025, emp_eps_rle * 4.0), aln, sc, gs)) continue;

                        double ll = score_aln_ll(c_rle[cc.cid], RR, aln);
                        if (contig_hap && r_thap != 0 && cc.cid < contig_hap->size()) {
                            uint8_t ch = (*contig_hap)[cc.cid];
                            if (ch == 1u || ch == 2u) {
                                ll += (ch == r_thap) ? 8.0 : -8.0;
                            }
                        }
                        if (aln.n_match > max_match) max_match = aln.n_match;
                        salns.push_back({ll, aln.n_match, (int)k, std::move(aln)});
                    }
                    if (salns.empty()) continue;

                    // Continuous log-odds softmax responsibility over candidate placements
                    double max_ll = -1e300;
                    for (auto& sa : salns) {
                        sa.ll += 0.02 * (double)(sa.n_match - max_match);
                        if (sa.ll > max_ll) max_ll = sa.ll;
                    }
                    double sum_exp = 0.0;
                    for (const auto& sa : salns) {
                        double d = sa.ll - max_ll;
                        if (d > -30.0) sum_exp += std::exp(d);
                    }
                    if (sum_exp <= 0.0) continue;

                    // Round 0: track uncorroborated single-read terminal coverage across all valid alignments
                    if (is_r0) {
                        for (const auto& sa : salns) {
                            const int rcid = (int)ccands[sa.k].cid;
                            if (rcid < c_start || rcid >= c_end) continue;
                            const int li = rcid - c_start;
                            const uint64_t cb_beg = cov_off[li], cb_end = cov_off[li + 1];
                            if (cb_beg == cb_end) continue;
                            const int Lc = (int)c_rle[rcid].bases.size();
                            const int ub = std::max<int>(0, sa.aln.u_beg);
                            const int ue = std::min<int>(Lc, sa.aln.u_end);
                            if (ue <= ub) continue;
                            const uint64_t b0 = cb_beg + (uint64_t)(ub >> COV_SHIFT);
                            const uint64_t b1 = std::min<uint64_t>(cb_end - 1ULL, cb_beg + (uint64_t)((ue - 1) >> COV_SHIFT));
                            for (uint64_t b = b0; b <= b1; ++b) {
                                uint8_t* ptr = &raw_cov[b];
                                if (__atomic_load_n(ptr, __ATOMIC_RELAXED) < 8u) {
                                    __atomic_fetch_add(ptr, 1u, __ATOMIC_RELAXED);
                                }
                            }
                        }
                    }

                    auto& my_ins = tl_ins[(size_t)tid];
                    auto& my_ins_b = tl_ins_b[(size_t)tid];
                    auto& my_ins_r = tl_ins_r[(size_t)tid];
                    auto& my_lrun = tl_lrun[(size_t)tid];

                    for (const auto& sa : salns) {
                        double d = sa.ll - max_ll;
                        if (d <= -30.0) continue;
                        double resp = std::exp(d) / sum_exp;
                        uint16_t wq = (uint16_t)std::clamp((int)std::llround(resp * (double)W_UNIT), 0, (int)W_UNIT);
                        if (wq == 0) continue;
                        const uint32_t win_cid = ccands[sa.k].cid;
                        if ((int)win_cid < c_start || (int)win_cid >= c_end || !dirty[win_cid]) continue;
                        const auto& RR = ccands[sa.k].rc ? R_rc : R_fwd;
                        const bool pneg = ((ccands[sa.k].rc != 0) ^ raw_store.is_flipped(rid));
                        const int Lrr = (int)RR.bases.size();
                        const uint64_t base_off = c_off[(int)win_cid - c_start];
                        const int Lc = (int)c_rle[win_cid].bases.size();
                        int cc_p = sa.aln.u_beg, rr_p = sa.aln.v_beg;
                        for (uint32_t cop : sa.aln.cigar) {
                            const uint32_t op = cop & 3u, len = cop >> 2;
                            if (op == 0) {
                                for (uint32_t k = 0; k < len; ++k) {
                                    if (cc_p >= 0 && cc_p < Lc && rr_p >= 2 && rr_p + 2 < Lrr &&
                                        is_rle_col_dirty((int)win_cid, (uint32_t)cc_p)) {
                                        uint8_t b = carina::base2code(RR.bases[rr_p]);
                                        auto& v = votes[base_off + (uint64_t)cc_p];
                                        if (pneg) {
                                            if (__atomic_load_n(&v.bn[b], __ATOMIC_RELAXED) <= 60000u) {
                                                #pragma omp atomic
                                                v.bn[b] += wq;
                                            }
                                        } else {
                                            if (__atomic_load_n(&v.bp[b], __ATOMIC_RELAXED) <= 60000u) {
                                                #pragma omp atomic
                                                v.bp[b] += wq;
                                            }
                                        }
                                        if (RR.bases[rr_p] == c_rle[win_cid].bases[cc_p]) {
                                            uint32_t rl = (uint32_t)RR.runs[rr_p];
                                            uint32_t bin = (rl < 11u) ? (rl - 1u) : 10u;
                                            if (pneg) {
                                                if (__atomic_load_n(&v.rhn[bin], __ATOMIC_RELAXED) <= 60000u) {
                                                    #pragma omp atomic
                                                    v.rhn[bin] += wq;
                                                }
                                            } else {
                                                if (__atomic_load_n(&v.rhp[bin], __ATOMIC_RELAXED) <= 60000u) {
                                                    #pragma omp atomic
                                                    v.rhp[bin] += wq;
                                                }
                                            }
                                            if (rl >= 11u) {
                                                my_lrun.push_back({
                                                    base_off + (uint64_t)cc_p,
                                                    (uint16_t)std::min<uint32_t>(rl, 65000u),
                                                    (uint8_t)(pneg ? 1u : 0u),
                                                    (uint8_t)wq
                                                });
                                            }
                                        }
                                    }
                                    ++cc_p; ++rr_p;
                                }
                            } else if (op == 1) {
                                if (len >= 1u && len <= MAX_INS_RLE && cc_p > 0 && cc_p < Lc &&
                                    rr_p >= 2 && rr_p + (int)len + 2 <= Lrr &&
                                    is_rle_col_dirty((int)win_cid, (uint32_t)cc_p)) {
                                    uint32_t toff = (uint32_t)my_ins_b.size();
                                    my_ins.push_back({
                                        base_off + (uint64_t)cc_p,
                                        toff,
                                        (uint16_t)len,
                                        (uint8_t)(pneg ? 1u : 0u),
                                        (uint8_t)wq
                                    });
                                    for (uint32_t k = 0; k < len; ++k) {
                                        my_ins_b.push_back(carina::base2code(RR.bases[rr_p + (int)k]));
                                        my_ins_r.push_back(RR.runs[rr_p + (int)k]);
                                    }
                                }
                                rr_p += (int)len;
                            } else {
                                for (uint32_t k = 0; k < len; ++k) {
                                    if (cc_p >= 0 && cc_p < Lc && is_rle_col_dirty((int)win_cid, (uint32_t)cc_p)) {
                                        auto& v = votes[base_off + (uint64_t)cc_p];
                                        if (pneg) {
                                            if (__atomic_load_n(&v.del_n, __ATOMIC_RELAXED) <= 60000u) {
                                                #pragma omp atomic
                                                v.del_n += wq;
                                            }
                                        } else {
                                            if (__atomic_load_n(&v.del_p, __ATOMIC_RELAXED) <= 60000u) {
                                                #pragma omp atomic
                                                v.del_p += wq;
                                            }
                                        }
                                    }
                                    ++cc_p;
                                }
                            }
                        }
                    }
                }
            }

            // Deterministic merge & sort of sparse variable-length insertions and long runs
            std::vector<InsObs> all_ins;
            std::vector<uint8_t> all_ins_b;
            std::vector<uint16_t> all_ins_r;
            std::vector<LongRunObs> all_lrun;
            {
                size_t ni = 0, nt = 0, nl = 0;
                for (int t = 0; t < n_threads; ++t) {
                    ni += tl_ins[(size_t)t].size();
                    nt += tl_ins_b[(size_t)t].size();
                    nl += tl_lrun[(size_t)t].size();
                }
                all_ins.reserve(ni);
                all_ins_b.reserve(nt);
                all_ins_r.reserve(nt);
                all_lrun.reserve(nl);
                uint32_t cur_tok = 0;
                for (int t = 0; t < n_threads; ++t) {
                    for (auto io : tl_ins[(size_t)t]) {
                        io.tok_off += cur_tok;
                        all_ins.push_back(io);
                    }
                    all_ins_b.insert(all_ins_b.end(), tl_ins_b[(size_t)t].begin(), tl_ins_b[(size_t)t].end());
                    all_ins_r.insert(all_ins_r.end(), tl_ins_r[(size_t)t].begin(), tl_ins_r[(size_t)t].end());
                    cur_tok += (uint32_t)tl_ins_b[(size_t)t].size();
                    tl_ins[(size_t)t].clear(); tl_ins[(size_t)t].shrink_to_fit();
                    tl_ins_b[(size_t)t].clear(); tl_ins_b[(size_t)t].shrink_to_fit();
                    tl_ins_r[(size_t)t].clear(); tl_ins_r[(size_t)t].shrink_to_fit();
                    all_lrun.insert(all_lrun.end(), tl_lrun[(size_t)t].begin(), tl_lrun[(size_t)t].end());
                    tl_lrun[(size_t)t].clear(); tl_lrun[(size_t)t].shrink_to_fit();
                }
                std::sort(all_ins.begin(), all_ins.end(), [&](const InsObs& a, const InsObs& b) {
                    if (a.pos_key != b.pos_key) return a.pos_key < b.pos_key;
                    if (a.len != b.len) return a.len < b.len;
                    int cmp = std::memcmp(all_ins_b.data() + a.tok_off, all_ins_b.data() + b.tok_off, a.len);
                    if (cmp != 0) return cmp < 0;
                    if (a.pneg != b.pneg) return a.pneg < b.pneg;
                    if (a.wq != b.wq) return a.wq < b.wq;
                    for (uint16_t k = 0; k < a.len; ++k) {
                        if (all_ins_r[a.tok_off + k] != all_ins_r[b.tok_off + k])
                            return all_ins_r[a.tok_off + k] < all_ins_r[b.tok_off + k];
                    }
                    return false;
                });
                std::sort(all_lrun.begin(), all_lrun.end(), [](const LongRunObs& a, const LongRunObs& b) {
                    if (a.pos_key != b.pos_key) return a.pos_key < b.pos_key;
                    if (a.rl != b.rl) return a.rl < b.rl;
                    if (a.pneg != b.pneg) return a.pneg < b.pneg;
                    return a.wq < b.wq;
                });
            }

            #pragma omp parallel for num_threads(n_threads) reduction(+:round_changed,round_ins,round_del,round_sub,round_hp,round_trim) schedule(dynamic, 4)
            for (int i = 0; i < Nc; ++i) {
                const int cid = c_start + i;
                if (!dirty[cid]) continue;
                const auto& CR = c_rle[cid];
                const uint64_t bo = c_off[i];
                const uint64_t cbo = cov_off[i];
                const bool have_cov = (cov_off[i + 1] > cbo);
                std::string pol;
                pol.reserve(contigs[cid].seq.size() + 64);
                uint64_t chg = 0;
                std::vector<size_t> edit_raw_pos;
                size_t first_out = SIZE_MAX, last_out = 0;
                uint64_t n_cov_ge4 = 0;
                size_t ins_ptr = (size_t)(std::lower_bound(all_ins.begin(), all_ins.end(), bo,
                    [](const InsObs& o, uint64_t key) { return o.pos_key < key; }) - all_ins.begin());
                size_t lr_ptr = (size_t)(std::lower_bound(all_lrun.begin(), all_lrun.end(), bo,
                    [](const LongRunObs& o, uint64_t key) { return o.pos_key < key; }) - all_lrun.begin());
                std::vector<std::pair<uint16_t, uint32_t>> r_obs;

                auto same_al = [&](const InsObs& x, const InsObs& y) -> bool {
                    return x.len == y.len &&
                           std::memcmp(all_ins_b.data() + x.tok_off, all_ins_b.data() + y.tok_off, x.len) == 0;
                };

                for (size_t p = 0; p < CR.bases.size(); ++p) {
                    const size_t pol_before = pol.size();
                    const uint8_t rcv = have_cov ? raw_cov[cbo + (p >> COV_SHIFT)] : 0u;
                    if (rcv >= 4u) ++n_cov_ge4;

                    if (!is_r0 && !is_rle_col_dirty(cid, (uint32_t)p)) {
                        pol.append(CR.runs[p], CR.bases[p]);
                        continue;
                    }

                    const uint64_t pkey = bo + p;
                    const auto& v = votes[pkey];
                    const uint8_t cur_b = carina::base2code(CR.bases[p]);
                    const uint32_t btot_p = (uint32_t)v.bp[0] + v.bp[1] + v.bp[2] + v.bp[3];
                    const uint32_t btot_n = (uint32_t)v.bn[0] + v.bn[1] + v.bn[2] + v.bn[3];
                    const uint32_t btot = btot_p + btot_n;
                    const uint32_t tot_p = btot_p + v.del_p;
                    const uint32_t tot_n = btot_n + v.del_n;
                    const uint32_t del_tot = (uint32_t)v.del_p + v.del_n;
                    const uint32_t tot = btot + del_tot;

                    // 1. Strand-concordant consensus insertion before column p (>=60% total, up to 128 RLE tokens)
                    while (ins_ptr < all_ins.size() && all_ins[ins_ptr].pos_key < pkey) ++ins_ptr;
                    size_t ins_end = ins_ptr;
                    while (ins_end < all_ins.size() && all_ins[ins_end].pos_key == pkey) ++ins_end;
                    if (ins_end > ins_ptr && tot >= 5u * W_UNIT) {
                        size_t best_gb = ins_ptr, best_ge = ins_ptr;
                        uint32_t best_w = 0, best_wp = 0, best_wn = 0;
                        for (size_t gb = ins_ptr; gb < ins_end; ) {
                            size_t ge = gb + 1;
                            while (ge < ins_end && same_al(all_ins[gb], all_ins[ge])) ++ge;
                            uint32_t wp = 0, wn = 0;
                            for (size_t q = gb; q < ge; ++q) {
                                if (all_ins[q].pneg) wn += all_ins[q].wq; else wp += all_ins[q].wq;
                            }
                            if (wp + wn > best_w) {
                                best_w = wp + wn; best_wp = wp; best_wn = wn; best_gb = gb; best_ge = ge;
                            }
                            gb = ge;
                        }
                        if (best_w * 5u >= tot * 3u && strand_ok(best_wp, best_wn, tot_p, tot_n)) {
                            const uint16_t ilen = all_ins[best_gb].len;
                            const uint32_t ref_off = all_ins[best_gb].tok_off;
                            edit_raw_pos.push_back(pol_before);
                            for (uint16_t k = 0; k < ilen; ++k) {
                                r_obs.clear();
                                for (size_t q = best_gb; q < best_ge; ++q) {
                                    uint16_t rk = all_ins_r[all_ins[q].tok_off + k];
                                    r_obs.emplace_back(std::max<uint16_t>(1, rk), (uint32_t)all_ins[q].wq);
                                }
                                int rl_k = std::clamp(weighted_med_u16(r_obs), 1, 65000);
                                pol.append((size_t)rl_k, carina::code2base(all_ins_b[ref_off + k]));
                                chg += (uint64_t)rl_k;
                                round_ins += (uint64_t)rl_k;
                            }
                        }
                    }
                    ins_ptr = ins_end;

                    // 2. Strict strand-concordant deletion (>=80% total)
                    if (tot >= 5u * W_UNIT && del_tot * 5u >= tot * 4u &&
                        strand_ok(v.del_p, v.del_n, tot_p, tot_n)) {
                        edit_raw_pos.push_back(pol_before);
                        chg += CR.runs[p];
                        round_del += CR.runs[p];
                        if (rcv >= 2u && pol.size() > pol_before) {
                            if (first_out == SIZE_MAX) first_out = pol_before;
                            last_out = pol.size();
                        }
                        continue;
                    }

                    // 3. Strict strand-concordant substitution (>=80% alt, <=12.5% ref)
                    uint8_t call_b = cur_b;
                    if (btot >= 5u * W_UNIT) {
                        uint8_t best_a = cur_b;
                        uint32_t best_c = (uint32_t)v.bp[cur_b] + v.bn[cur_b];
                        for (uint8_t a = 0; a < 4; ++a) {
                            uint32_t ca = (uint32_t)v.bp[a] + v.bn[a];
                            if (ca > best_c) { best_c = ca; best_a = a; }
                        }
                        uint32_t cur_c = (uint32_t)v.bp[cur_b] + v.bn[cur_b];
                        if (best_a != cur_b && best_c * 5u >= 4u * btot && cur_c * 8u <= btot &&
                            strand_ok(v.bp[best_a], v.bn[best_a], btot_p, btot_n)) {
                            edit_raw_pos.push_back(pol_before);
                            call_b = best_a;
                            chg++;
                            round_sub++;
                        }
                    }

                    // 4. Exact strand-concordant homopolymer run-length median (all run lengths,
                    //    including exact per-strand resolution for rl >= 11 and continuous dispersion margin)
                    uint16_t call_run = CR.runs[p];
                    if (call_b == cur_b) {
                        uint32_t rtp = 0, rtn = 0;
                        for (int r = 0; r < 11; ++r) { rtp += v.rhp[r]; rtn += v.rhn[r]; }
                        const uint32_t rtot = rtp + rtn;
                        if (rtot >= 6u * W_UNIT) {
                            auto hist_med = [](const auto* h, uint32_t n) -> int {
                                uint32_t acc = 0, half = (n + 1u) / 2u;
                                for (int r = 0; r < 11; ++r) { acc += (uint32_t)h[r]; if (acc >= half) return r + 1; }
                                return 1;
                            };
                            uint32_t h_all[11];
                            for (int r = 0; r < 11; ++r) h_all[r] = (uint32_t)v.rhp[r] + v.rhn[r];
                            int target_r = hist_med(h_all, rtot);
                            int mp = (rtp > 0) ? hist_med(v.rhp, rtp) : target_r;
                            int mn = (rtn > 0) ? hist_med(v.rhn, rtn) : target_r;

                            const bool need_lrun = (target_r == 11 || mp == 11 || mn == 11 || call_run >= 11u);
                            size_t lr_beg = lr_ptr, lr_end = lr_ptr;
                            bool can_edit = true;
                            if (need_lrun) {
                                while (lr_ptr < all_lrun.size() && all_lrun[lr_ptr].pos_key < pkey) ++lr_ptr;
                                lr_beg = lr_ptr;
                                lr_end = lr_ptr;
                                uint32_t lw = 0, lwp = 0, lwn = 0;
                                while (lr_end < all_lrun.size() && all_lrun[lr_end].pos_key == pkey) {
                                    uint32_t w = all_lrun[lr_end].wq;
                                    lw += w;
                                    if (all_lrun[lr_end].pneg) lwn += w; else lwp += w;
                                    ++lr_end;
                                }
                                lr_ptr = lr_end;

                                uint32_t below_all = rtot - h_all[10];
                                uint32_t below_p = rtp - v.rhp[10];
                                uint32_t below_n = rtn - v.rhn[10];
                                if (target_r == 11) {
                                    if (lw == 0) {
                                        can_edit = false;
                                    } else {
                                        uint64_t acc = below_all, half = ((uint64_t)below_all + lw + 1ULL) / 2ULL;
                                        target_r = (int)all_lrun[lr_end - 1].rl;
                                        for (size_t q = lr_beg; q < lr_end; ++q) {
                                            acc += all_lrun[q].wq;
                                            if (acc >= half) { target_r = (int)all_lrun[q].rl; break; }
                                        }
                                    }
                                }
                                if (can_edit && mp == 11 && lwp > 0) {
                                    uint64_t acc = below_p, half = ((uint64_t)below_p + lwp + 1ULL) / 2ULL;
                                    mp = (int)all_lrun[lr_end - 1].rl;
                                    for (size_t q = lr_beg; q < lr_end; ++q) {
                                        if (!all_lrun[q].pneg) {
                                            acc += all_lrun[q].wq;
                                            if (acc >= half) { mp = (int)all_lrun[q].rl; break; }
                                        }
                                    }
                                }
                                if (can_edit && mn == 11 && lwn > 0) {
                                    uint64_t acc = below_n, half = ((uint64_t)below_n + lwn + 1ULL) / 2ULL;
                                    mn = (int)all_lrun[lr_end - 1].rl;
                                    for (size_t q = lr_beg; q < lr_end; ++q) {
                                        if (all_lrun[q].pneg) {
                                            acc += all_lrun[q].wq;
                                            if (acc >= half) { mn = (int)all_lrun[q].rl; break; }
                                        }
                                    }
                                }
                            }

                            if (can_edit && target_r >= 1 && target_r != (int)call_run) {
                                const int dir = (target_r > (int)call_run) ? 1 : -1;
                                const bool strand_no_opp =
                                    (rtp < 3u * W_UNIT || (mp - (int)call_run) * dir >= 0) &&
                                    (rtn < 3u * W_UNIT || (mn - (int)call_run) * dir >= 0);
                                if (strand_no_opp) {
                                    uint32_t cur_sup = 0, tgt_sup = 0, sp_dir = 0, sn_dir = 0;
                                    for (int r = 1; r <= 10; ++r) {
                                        uint32_t wp = v.rhp[r - 1], wn = v.rhn[r - 1];
                                        if (r == (int)call_run) cur_sup += wp + wn;
                                        if (r == target_r) tgt_sup += wp + wn;
                                        if ((r - (int)call_run) * dir > 0) { sp_dir += wp; sn_dir += wn; }
                                    }
                                    if (need_lrun) {
                                        for (size_t q = lr_beg; q < lr_end; ++q) {
                                            int r = (int)all_lrun[q].rl;
                                            uint32_t w = all_lrun[q].wq;
                                            if (r == (int)call_run) cur_sup += w;
                                            if (r == target_r) tgt_sup += w;
                                            if ((r - (int)call_run) * dir > 0) {
                                                if (all_lrun[q].pneg) sn_dir += w; else sp_dir += w;
                                            }
                                        }
                                    } else {
                                        if (dir > 0) { sp_dir += v.rhp[10]; sn_dir += v.rhn[10]; }
                                    }
                                    const uint32_t n_other = (rtot > cur_sup + tgt_sup) ? (rtot - cur_sup - tgt_sup) : 0u;
                                    const bool dir_strand_ok = strand_ok(sp_dir, sn_dir, rtp, rtn);
                                    if (dir_strand_ok && tgt_sup > cur_sup &&
                                        cur_sup * 4u < rtot + 2u * n_other) {
                                        edit_raw_pos.push_back(pol_before);
                                        uint64_t dhp = (uint64_t)std::abs(target_r - (int)call_run);
                                        chg += dhp;
                                        round_hp += dhp;
                                        call_run = (uint16_t)target_r;
                                    }
                                }
                            }
                        }
                    }
                    pol.append(call_run, carina::code2base(call_b));
                    if (rcv >= 2u) {
                        if (first_out == SIZE_MAX) first_out = pol_before;
                        last_out = pol.size();
                    }
                }

                // Trim strictly uncorroborated single-read (raw_cov <= 1) terminal overhangs on linear contigs
                bool did_trim = false;
                size_t trim_shift = 0;
                if (is_r0 && have_cov && n_cov_ge4 >= 100 &&
                    first_out < last_out && last_out - first_out >= 250 &&
                    (first_out > 0 || last_out < pol.size())) {
                    round_trim += (uint64_t)(pol.size() - (last_out - first_out));
                    pol = pol.substr(first_out, last_out - first_out);
                    trim_shift = first_out;
                    did_trim = true;
                }
                if ((chg > 0 || did_trim) && !pol.empty()) {
                    std::string canon = carina::canonicalize_contig(pol, contigs[cid].is_circular);
                    const bool flipped = (!contigs[cid].is_circular && canon != pol);
                    const size_t new_len = canon.size();
                    contigs[cid].seq = std::move(canon);
                    round_changed += chg;
                    if (chg > 0) {
                        need_rle_refresh[cid] = 1;
                        if (contigs[cid].is_circular) {
                            next_dirty[cid] = 1;
                        } else if (new_len > 0) {
                            const int nbins = (int)((new_len >> DBIN_SHIFT) + 1ULL);
                            auto& rdb = next_raw_dirty_bins[(size_t)cid];
                            rdb.assign((size_t)nbins, 0);
                            bool any_in = false;
                            for (size_t ep : edit_raw_pos) {
                                if (did_trim) {
                                    if (ep < trim_shift || ep - trim_shift >= new_len) continue;
                                    ep -= trim_shift;
                                } else if (ep >= new_len) {
                                    ep = new_len - 1;
                                }
                                if (flipped) ep = new_len - 1 - ep;
                                int b = (int)(ep >> DBIN_SHIFT);
                                int lo = std::max(0, b - DBIN_PAD);
                                int hi = std::min(nbins - 1, b + DBIN_PAD);
                                for (int q = lo; q <= hi; ++q) rdb[(size_t)q] = 1;
                                any_in = true;
                            }
                            if (any_in) next_dirty[cid] = 1;
                            else { rdb.clear(); rdb.shrink_to_fit(); }
                        }
                    } else if (did_trim) {
                        need_rle_refresh[cid] = 1;
                    }
                }
            }
            c_start = c_end;
        }

        grand_changed += round_changed;
        grand_ins += round_ins;
        grand_del += round_del;
        grand_sub += round_sub;
        grand_hp += round_hp;
        grand_trim += round_trim;
        double dtr = std::chrono::duration<double>(std::chrono::steady_clock::now() - tr0).count();
        std::cerr << "[CARINA-EXT-POL] Round " << (round + 1) << "/" << MAX_ROUNDS
                  << " in " << dtr << "s | round_changed=" << round_changed
                  << " (ins=" << round_ins << " del=" << round_del
                  << " sub=" << round_sub << " hp=" << round_hp << ")\n";
        if (round_changed == 0 || (round >= 1 && round_changed * 200000ULL < tot_c_rle)) break;
        dirty.swap(next_dirty);
        raw_dirty_bins.swap(next_raw_dirty_bins);
    }

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all0).count();
    std::cerr << "[CARINA-EXT-POL] Chunked strand-concordant polish in " << dt
              << "s | bases_changed=" << grand_changed
              << " (ins=" << grand_ins << " del=" << grand_del
              << " sub=" << grand_sub << " hp=" << grand_hp << ") | trim_bp=" << grand_trim << "\n";
    return grand_changed;
}

// =============================================================================
// 4. Write FASTA & Real Bidirected GFA v1.0 Helpers
// =============================================================================
static inline bool write_fasta_contigs(const std::string& path, const std::vector<carina::ContigOut>& contigs) {
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    for (const auto& c : contigs) {
        ofs << ">" << c.name << " len=" << c.seq.size()
            << " circ=" << (c.is_circular ? 1 : 0)
            << " dosage=" << c.dosage
            << " depth=" << std::fixed << std::setprecision(1) << c.mean_depth << "\n";
        const size_t W = 80;
        for (size_t p = 0; p < c.seq.size(); p += W) {
            ofs.write(c.seq.data() + p, (std::streamsize)std::min(W, c.seq.size() - p));
            ofs << "\n";
        }
    }
    ofs.flush();
    return ofs.good();
}

static inline bool write_ext_gfa1(const std::string& path, const ExtAssemblyOut& asm_out) {
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    ofs << "H\tVN:Z:1.0\n";
    for (const auto& s : asm_out.gfa_segs) {
        ofs << "S\t" << s.name << "\t" << s.seq << "\tLN:i:" << s.seq.size()
            << "\tRD:i:" << (int)std::llround(s.depth) << "\n";
    }
    for (const auto& l : asm_out.gfa_links) {
        ofs << "L\t" << l.from << "\t" << l.f_ori << "\t" << l.to << "\t" << l.t_ori
            << "\t" << l.ovl_bp << "M\n";
    }
    ofs.flush();
    return ofs.good();
}

} // namespace carina_ext

