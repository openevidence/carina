#pragma once

#include "carina/v10/hap_ec.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <queue>
#include <string>
#include <utility>
#include <vector>

namespace carina::v10 {

// Exact upper tail test P(Poisson(mu) >= k) < alpha for residual post-EC error screening.
// Smoothly yields exact 0-mismatch (k >= 1 rejected) on polished HiFi (mu << 0.05) while
// tolerating occasional random residual errors on noisy long reads (mu ~ 1).
static inline bool poisson_tail_below(int k, double mu, double alpha) noexcept {
    if (k <= 0) return false;
    if (mu <= 1e-12) return true;
    if (mu > 50.0) {
        // Normal approximation for large mu (prevents exp(-mu) underflow).
        const double z = ((double)k - 0.5 - mu) / std::sqrt(mu);
        return z > 2.0 && 0.5 * std::erfc(z * 0.7071067811865475) < alpha;
    }
    const double e_neg = std::exp(-mu);
    double term = e_neg;
    double cdf = term;
    for (int i = 1; i < k; ++i) {
        term *= mu / (double)i;
        cdf += term;
        if (1.0 - cdf < alpha) return true;
    }
    return (1.0 - cdf) < alpha;
}

// A seed of a read, how often it occurs in all reads, and whether every pair of this read with another one that holds the
// seed is seen: because the index kept all places of the seed, or because it kept this one, so that the others find it.
struct SeedPlaces {
    int32_t pos = 0;
    uint32_t places = 0;
    bool complete = true;
};
// The search finds a read by three seeds. The third rarest seed of a stretch therefore decides how completely the reads
// that hold the stretch are listed.
struct ThirdRarest {
    uint32_t low[3] = {UINT32_MAX, UINT32_MAX, UINT32_MAX};
    void add(uint32_t places) noexcept { for (uint32_t& l : low) if (places < l) std::swap(places, l); }
    bool known() const noexcept { return low[2] != UINT32_MAX; }
};

// Of a frequent seed the index keeps `kept` places only, so the read that continues this one may be missing from its
// list. Appends the overlaps of which it lists a share only: places kept over places of the third rarest seed inside.
static inline void listed_share(const std::vector<SeedPlaces>& seeds, int K, int read_len, uint32_t end, uint64_t kept, std::vector<ListedShare>& out) {
    const bool right = (end & 1u) == 0u;
    ThirdRarest rare;
    const size_t first = out.size();
    float from = 0.0f, share = 0.0f; // an overlap without three seeds is never found
    auto up_to = [&](int x) {
        if ((float)x > from && share < 1.0f) {
            if (out.size() > first && out.back().share == share && out.back().to == from) out.back().to = (float)x;
            else out.push_back({end, from, (float)x, share});
        }
        from = (float)x;
    };
    bool complete = true;
    for (size_t i = 0; i < seeds.size(); ++i) {
        const SeedPlaces& s = seeds[right ? seeds.size() - 1 - i : i];
        up_to(right ? read_len - s.pos : s.pos + K); // the shortest overlap that holds the seed
        rare.add(s.complete ? (uint32_t)std::min<uint64_t>(s.places, kept) : s.places);
        if (rare.known()) share = (float)std::min(1.0, (double)kept / (double)rare.low[2]);
        complete = complete && (!rare.known() || share == 1.0f);
    }
    up_to(read_len);
    if (complete) out.resize(first); // where all lists are complete nothing is missing but what no search could find
}

// How often the sequence shared by two reads occurs in all reads: the third rarest seed of `u` inside the overlap, seeds
// over a difference between the two reads left out. `diffs` is scratch space.
static inline float shared_places(const carina_ext::FastAln& a, const std::string& u, const std::string& v,
                                  const std::vector<SeedPlaces>& seeds, int K, std::vector<int32_t>& diffs) {
    diffs.clear();
    if (a.n_sub + a.n_indel > 0) {
        int32_t i = a.u_beg, j = a.v_beg;
        for (const uint32_t c : a.cigar) {
            const uint32_t op = c & 3u;
            const int32_t len = (int32_t)(c >> 2);
            for (int32_t k = 0; k < (op == 1u ? 1 : len); ++k) if (op != 0u || u[(size_t)(i + k)] != v[(size_t)(j + k)]) diffs.push_back(i + k);
            if (op != 1u) i += len;
            if (op != 2u) j += len;
        }
    }
    ThirdRarest rare;
    size_t d = 0;
    for (const SeedPlaces& s : seeds) {
        if (s.pos < a.u_beg || s.pos + K > a.u_end) continue;
        while (d < diffs.size() && diffs[d] < s.pos) ++d;
        if (d == diffs.size() || diffs[d] >= s.pos + K) rare.add(s.places);
    }
    return rare.known() ? (float)rare.low[2] : 0.0f;
}

// =============================================================================
// Exact Post-EC Overlap Discovery & Non-Transitive Containment (OvlGraph)
// - K <= 51 occurrence-aware PSV-preserving HpcIndex.
// - Applies informative-site 0-mismatch check to ALL read pairs, including
//   same_trio_hap == true, separating 99.9%-identity paralogs and centromeric
//   HOR copies within the same parental haplotype.
// - Divergence gate derived from Bonferroni over expected pairwise tests
//   (no hardcoded LLR constant).
// - Non-transitive containment rule (Trio hap-mask AND Heng Li's general rule
//   rescuing any contained read u bridging a non-contained dovetail w where
//   every container v of u has a repulsive conflict with w).
// - Records cont_parent[u] in forward-parent HPC coordinates for polishing.
// =============================================================================
static inline OvlGraph discover_overlaps(
    const carina_ext::PackedReadStore& store,
    const std::string& tmp_dir,
    int n_threads,
    double init_eps_hpc = 0.001
) {
    (void)n_threads;
    OvlGraph res;
    const uint32_t N = (uint32_t)store.size();
    res.n_reads = N;
    res.is_contained.assign(N, 0u);
    res.is_chimeric.assign(N, 0u);
    res.cont_parent.assign(N, ContAnchor{});
    res.k_loc.assign(N, 1u);
    for (uint32_t u = 0; u < N && res.other_version.empty(); ++u) if (store.meta[u].trio_hap != 0u) res.other_version.resize(N);
    res.hap_depth.assign(N, 1.0f);
    res.tot_depth.assign(N, 1.0f);
    res.compat_depth.assign(N, 1.0f);
    res.med_kmer_occ.assign(N, 1.0f);
    if (N < 2u) return res;

    const auto t0 = std::chrono::steady_clock::now();

    // Canonical longest-first read rank (strict total order).
    std::vector<uint32_t> order(N), rank(N);
    std::iota(order.begin(), order.end(), 0u);
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        if (store.meta[a].rle_len != store.meta[b].rle_len) return store.meta[a].rle_len > store.meta[b].rle_len;
        if (!(store.meta[a].h == store.meta[b].h)) return store.meta[a].h < store.meta[b].h;
        return a < b;
    });
    for (uint32_t r = 0; r < N; ++r) rank[order[r]] = r;
    std::vector<uint32_t>().swap(order);

    const HpcSeedParams sp = calibrate_hpc_seed(store.total_rle_bases, std::min(init_eps_hpc, 0.5), 51);
    HpcIndex idx;
    if (!idx.build_from_reads(store, sp.K, sp.W, tmp_dir + "/ovl_idx", n_threads)) {
        std::cerr << "[ERROR] Failed building v10 Overlap HpcIndex\n";
        res.ok = false;
        return res;
    }
    const double t_idx = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const double emp_eps_post = estimate_emp_eps_hpc(store, idx, n_threads, init_eps_hpc * 0.5);
    res.emp_eps_post = emp_eps_post;
    res.idx_med_occ = (double)idx.med_occ;
    res.seed = (uint32_t)sp.K;
    std::vector<uint8_t> read_thinned = std::move(idx.read_thinned);

    constexpr double kPhiBasePost = 0.002;  // baseline Beta-Binomial overdispersion post-EC
    constexpr double kPhiSlopePost = 0.35;  // overdispersion slope with post-EC error
    constexpr double kTauOffsetOvl = 4.0;   // BIC offset for post-EC informative sites
    constexpr double kMatchLlr = 0.788;     // log(0.99 / 0.45) approx base-3 match score
    constexpr double kDiffLlr = 1.609;      // -log(0.20) mismatch/indel penalty
    constexpr double kResidAlpha = 0.05;    // residual-error tail threshold for exact 0-mismatch check
    const double phi_post = std::min(0.5, kPhiBasePost + kPhiSlopePost * emp_eps_post);
    const double eps_screen = emp_eps_post + kResidualEps;
    const double eps_pair_alt = std::max(1e-6, (2.0 * emp_eps_post) / 3.0);
    const double w_agree = nats_per_site(emp_eps_post);
    const double min_ovl_llr = std::log(std::max(10000.0, (double)store.total_rle_bases * 10.0));
    // Bonferroni divergence threshold over expected pairwise overlap comparisons.
    const double min_div_llr = std::log(std::max(1000.0, (double)N * (double)std::max<uint64_t>(4ULL, idx.med_occ)));

    const size_t cap_b[3] = {
        std::max<size_t>(48, std::min<size_t>(96, (size_t)(idx.med_occ * 2ULL))),
        std::max<size_t>(32, std::min<size_t>(64, (size_t)(idx.med_occ * 2ULL))),
        std::max<size_t>(32, std::min<size_t>(64, (size_t)(idx.med_occ * 2ULL)))
    };

    std::cerr << "[CARINA-V10-OVL] idx " << std::fixed << std::setprecision(2) << t_idx
              << "s (K=" << sp.K << " W=" << sp.W << " S=" << (idx.sketch_mask + 1ULL)
              << " med=" << idx.med_occ << " keys=" << idx.total_kept_keys
              << " post=" << idx.total_kept_postings << " eps_post=" << std::scientific << std::setprecision(2)
              << emp_eps_post << std::fixed << " div_llr=" << std::setprecision(2) << min_div_llr << ")\n";

    // Pairwise votes are keyed by (lo, hi, rc, canon_diag) so a rejected shifted
    // tandem-repeat diagonal (e.g. shifted by one repeat period) NEVER poisons an exact d=0 overlap!
    struct PairVote {
        uint32_t lo, hi;
        int32_t diag;
        float llr;
        uint8_t rc;
        uint8_t n_obs;
        uint8_t hard_rej;
    };
    struct MergedVote {
        uint32_t lo, hi;
        int32_t diag_lo, diag_hi;
        float llr;
        uint8_t rc;
        uint8_t n_obs;
        uint8_t hard_rej;
    };
    struct ContCand {
        uint32_t u, v;
        int32_t p_beg, p_end; // forward-parent HPC coordinates
        int32_t canon_diag;
        uint8_t rc;
        float score;
    };

    const int nt = std::max(1, n_threads);
    std::vector<std::vector<OvlEdge>> tl_dov((size_t)nt);
    std::vector<std::vector<ContCand>> tl_cont((size_t)nt);
    std::vector<std::vector<PairVote>> tl_vote((size_t)nt);
    std::vector<std::vector<ListedShare>> tl_listed((size_t)nt);
    std::vector<uint64_t> tl_chim((size_t)nt, 0ULL);
    // Per-oriented-end flag recording whether at least one queried minimizer inside the terminal
    // kEndScanWin RLE tokens has raw_occ <= 2 * idx.med_occ (preserves unique-anchor screening
    // in Step 3 dead-end rescue after idx is freed).
    constexpr int kShortMinOvl = 150; // minimum exact-0-diff dead-end bridge overlap (RLE)
    constexpr int kShortMaxOvl = 300; // upper bound (already covered by main overlap discovery)
    constexpr int kShortEndWin = 350; // terminal RLE window scanned for dead-end anchors
    std::vector<uint8_t> tip_unique((size_t)2u * N, 0u);
    const uint64_t idx_med_occ = idx.med_occ;
    const uint64_t idx_soft_keep = idx.soft_keep;
    const int seed_k = sp.K;

    #pragma omp parallel num_threads(n_threads)
    {
        const int tid = omp_get_thread_num();
        carina::RLESeq RU;
        std::vector<HpcMin> mins;
        HitAxes hits;
        struct CandG {
            uint64_t score_w;
            int cnt;
            int32_t est_ovl;
            size_t beg, end;
            uint32_t v;
            uint8_t rc;
            uint8_t bkt;
            uint8_t full_col;
        };
        std::vector<CandG> bkts[3], cgroups;
        std::vector<uint32_t> occs;
        std::vector<SeedPlaces> seeds;
        std::vector<int32_t> diffs;
        std::vector<uint8_t> aln_bkt;
        std::vector<std::pair<int32_t, int32_t>> anc;
        AlnScratchV10 asc;
        std::vector<carina_ext::FastAln> alns;
        std::vector<carina::RLESeq> nb_rles;
        InfoSiteScratch isc;
        std::vector<int> span_c, aln_c, clip_c, pref_max, suff_max;
        std::vector<std::pair<uint32_t, ReadPlace>> across; // reads of the other parent, once per seed they share: over the same place, but never aligned

        const double pair_err = emp_eps_post * 6.0 + 0.015;
        const double p0_div = std::min(0.5, 2.0 * emp_eps_post + 0.0005);
        double p1_div = 4.0 * p0_div + 0.002;
        if (p1_div > 0.5) p1_div = 0.5;
        const double p0_safe = std::max(1e-6, p0_div);
        const double log_p1_p0 = (p1_div > p0_safe) ? std::log(p1_div / p0_safe) : 0.0;
        const double log_q1_q0 = (p1_div > p0_safe) ? std::log((1.0 - p1_div) / (1.0 - p0_safe)) : 0.0;

        #pragma omp for schedule(dynamic, 16)
        for (uint32_t u = 0; u < N; ++u) {
            if (store.meta[u].rle_len < 250u) continue;
            store.decode_rle(u, RU);
            const int Lu = (int)RU.bases.size();
            const bool u_pneg = store.is_flipped(u);
            const uint8_t u_thap = store.meta[u].trio_hap;
            const uint32_t ru = rank[u];

            idx.extract_minimizers(RU.bases, mins);
            hits.clear();
            occs.clear();
            occs.reserve(mins.size());
            seeds.clear();
            across.clear();
            for (const auto& m : mins) {
                const auto* ke = idx.find_span(m.key, m.hash);
                if (!ke) continue;
                occs.push_back(ke->raw_occ);
                bool complete = ke->len >= ke->raw_occ;
                if (ke->raw_occ <= idx_med_occ * 2ULL) {
                    const int mp = (int)m.pos;
                    if (mp + seed_k >= Lu - kShortEndWin) tip_unique[(size_t)2u * u] = 1u;
                    if (mp <= kShortEndWin) tip_unique[(size_t)2u * u + 1u] = 1u;
                }
                for (uint32_t j = 0; j < ke->len; ++j) {
                    const uint64_t val = idx.postings[(size_t)(ke->beg + j)];
                    const uint32_t v = HpcIndex::unpack_rid(val);
                    if (v == u) { complete = true; continue; }
                    const uint8_t v_thap = store.meta[v].trio_hap;
                    const uint8_t rc = (m.ori != HpcIndex::unpack_ori(val)) ? 1u : 0u;
                    int32_t vp = (int32_t)HpcIndex::unpack_pos(val);
                    if (rc) vp = (int32_t)store.meta[v].rle_len - vp - sp.K;
                    if (u_thap != 0u && v_thap != 0u && u_thap != v_thap) { across.push_back({v, ReadPlace((int32_t)m.pos - vp, rc != 0u)}); continue; }
                    hits.push_back(WeightedHit::make(v, rc, (int32_t)m.pos, vp, ke->raw_occ));
                }
                seeds.push_back({(int32_t)m.pos, ke->raw_occ, complete});
            }
            if (!occs.empty()) {
                std::nth_element(occs.begin(), occs.begin() + (ptrdiff_t)(occs.size() / 2), occs.end());
                res.med_kmer_occ[u] = (float)occs[occs.size() / 2];
            }
            for (uint32_t end = 0; end < 2u; ++end) listed_share(seeds, sp.K, Lu, 2u * u + end, idx.soft_keep, tl_listed[(size_t)tid]);
            if (!across.empty()) {
                std::sort(across.begin(), across.end(), [](const auto& x, const auto& y) { return std::make_tuple(x.first, x.second.turned(), x.second.start()) < std::make_tuple(y.first, y.second.turned(), y.second.start()); });
                size_t most = 0;
                for (size_t i = 0, k = 0; i < across.size(); i = k) {
                    while (k < across.size() && across[k].first == across[i].first && across[k].second.turned() == across[i].second.turned()) ++k;
                    if (k - i > most) { most = k - i; res.other_version[u] = {across[i].first, across[i + (k - i) / 2].second}; }
                }
            }
            if (hits.empty()) continue;
            hits.sort();

            // 3-bucket geometric candidate selection (0=containment, 1=right-dov, 2=left-dov).
            // Error-scaled max_dg prevents tandem-repeat HOR copies from merging into one group,
            // and keeping at most the top 2 highest-weight diagonals per (v, rc) keeps bucket
            // slots dedicated to distinct neighbor reads inside tandem-repeat arrays.
            bkts[0].clear(); bkts[1].clear(); bkts[2].clear();
            const uint32_t max_dg = (uint32_t)std::max(128, std::min(1000, (int)std::ceil(4.0 * emp_eps_post * (double)Lu) + 128));
            for (size_t gi = 0; gi < hits.size(); ) {
                const uint32_t v = hits[gi].v();
                const uint8_t rc = hits[gi].rc();
                const int Lv = (int)store.meta[v].rle_len;
                CandG top2[2]{};
                int n_top = 0;
                while (gi < hits.size() && hits[gi].v() == v && hits[gi].rc() == rc) {
                    const auto selection = hits.gather(gi, max_dg);
                    const size_t hj = selection.end;
                    const uint64_t sw = selection.sum;
                    const int32_t min_up = selection.lo, max_up = selection.hi;
                    const int cnt = (int)selection.count;
                    if (cnt >= 3) {
                        const size_t stp = std::max<size_t>(1, selection.count / 9);
                        const int v_on_u_beg = hits.sampled_median(gi, selection.count, stp);
                        const int v_on_u_end = v_on_u_beg + Lv;
                        int b = 0;
                        if ((v_on_u_beg <= 120 && v_on_u_end >= Lu - 120) ||
                            (v_on_u_beg >= -120 && v_on_u_end <= Lu + 120)) b = 0;
                        else if (v_on_u_beg > 120 && v_on_u_end > Lu + 120) b = 1;
                        else if (v_on_u_beg < -120 && v_on_u_end < Lu - 120) b = 2;
                        else b = (v_on_u_end - Lu > -v_on_u_beg) ? 1 : 2;
                        const int32_t est_ovl = std::max(0, std::min(Lu, v_on_u_end) - std::max(0, v_on_u_beg));
                        const int32_t anc_span = (max_up - min_up) + sp.K;
                        const int32_t min_col_cnt = std::max(3, est_ovl / std::max(1, sp.W * 4));
                        const uint8_t full_col = (est_ovl >= 300 && cnt >= min_col_cnt &&
                                                  (int64_t)anc_span * 10 >= (int64_t)est_ovl * 8) ? 1u : 0u;
                        CandG cg{sw, cnt, est_ovl, gi, hj, v, rc, (uint8_t)b, full_col};
                        auto better_cg = [](const CandG& x, const CandG& y) noexcept {
                            if (x.score_w != y.score_w) return x.score_w > y.score_w;
                            if (x.cnt != y.cnt) return x.cnt > y.cnt;
                            return x.est_ovl > y.est_ovl;
                        };
                        if (n_top == 0) { top2[0] = cg; n_top = 1; }
                        else if (better_cg(cg, top2[0])) { top2[1] = top2[0]; top2[0] = cg; n_top = 2; }
                        else if (n_top == 1 || better_cg(cg, top2[1])) { top2[1] = cg; n_top = 2; }
                    }
                    gi = hj;
                }
                for (int ti = 0; ti < n_top; ++ti) bkts[top2[ti].bkt].push_back(top2[ti]);
            }

            double bkt_scale[3] = {1.0, 1.0, 1.0};
            cgroups.clear();
            for (int b = 0; b < 3; ++b) {
                auto& bv = bkts[b];
                if (bv.empty()) continue;
                uint64_t max_w = 0;
                int max_c = 0;
                if (b == 0) {
                    for (const auto& cg : bv) {
                        if (cg.score_w > max_w) max_w = cg.score_w;
                        if (cg.cnt > max_c) max_c = cg.cnt;
                    }
                }
                const uint64_t w_thr = std::max<uint64_t>(1ULL, max_w / 5ULL);
                const int c_thr = std::max(3, max_c / 5);
                std::sort(bv.begin(), bv.end(), [&](const CandG& a, const CandG& c) {
                    if (b == 0) {
                        const bool sa = (a.score_w >= w_thr && a.cnt >= c_thr);
                        const bool sc_ok = (c.score_w >= w_thr && c.cnt >= c_thr);
                        if (sa != sc_ok) return sa;
                        if (sa) {
                            if (rank[a.v] != rank[c.v]) return rank[a.v] < rank[c.v];
                            if (a.score_w != c.score_w) return a.score_w > c.score_w;
                            return a.rc < c.rc;
                        }
                    }
                    if (a.score_w != c.score_w) return a.score_w > c.score_w;
                    if (a.cnt != c.cnt) return a.cnt > c.cnt;
                    if (rank[a.v] != rank[c.v]) return rank[a.v] < rank[c.v];
                    return a.rc < c.rc;
                });
                size_t keep = std::min(bv.size(), cap_b[b]);
                // Zero-eviction additive extension for dovetail buckets (b != 0): retain all top
                // cap_b[b] candidates by score_w and append up to cap_b[b]/2 overflow full-colinear
                // dovetails spanning >= 1/4 of min(Lu, Lv) (blocking short repeat bridges while
                // admitting genuine long dovetails crowded past cap_b by repeat/TE paralogs).
                if (b != 0 && bv.size() > keep) {
                    const size_t max_add = cap_b[b] / 2;
                    auto is_long_fc = [&](const CandG& cg) noexcept {
                        if (cg.full_col == 0u) return false;
                        const int min_l = std::min(Lu, (int)store.meta[cg.v].rle_len);
                        return (int64_t)cg.est_ovl * 4LL >= (int64_t)min_l;
                    };
                    auto mid = std::stable_partition(bv.begin() + (ptrdiff_t)keep, bv.end(), is_long_fc);
                    keep += std::min<size_t>((size_t)(mid - (bv.begin() + (ptrdiff_t)keep)), max_add);
                }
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

            size_t n_alns_used = 0;
            aln_bkt.clear();
            for (const auto& cg : cgroups) {
                if (n_alns_used == nb_rles.size()) nb_rles.emplace_back();
                if (n_alns_used == alns.size()) alns.emplace_back();
                auto& RV = nb_rles[n_alns_used];
                auto& aln = alns[n_alns_used];
                if (cg.rc) store.decode_rle_rc(cg.v, RV);
                else store.decode_rle(cg.v, RV);
                if (!align_axes(RU, RV, hits, cg.beg, cg.end, anc, sp.K, 300, pair_err, aln, asc)) continue;
                const int aln_len = aln.n_match + aln.n_sub + aln.n_indel;
                const double llr_ovl = kMatchLlr * (double)aln.n_match - kDiffLlr * (double)(aln.n_sub + aln.n_indel);
                if (llr_ovl < min_ovl_llr) continue;

                const int Lv = (int)RV.bases.size();
                const int oh_uL = aln.u_beg, oh_uR = Lu - aln.u_end;
                const int oh_vL = aln.v_beg, oh_vR = Lv - aln.v_end;
                const int max_oh = std::max(80, std::min(250, aln_len / 10));
                constexpr int kProtTol = 60; // protrusion tolerance (RLE tokens) for containment

                if (std::min(oh_uL, oh_vL) <= max_oh && std::min(oh_uR, oh_vR) <= max_oh) {
                    const bool v_in_u = (oh_vL <= max_oh && oh_vR <= max_oh && oh_vL <= oh_uL + kProtTol && oh_vR <= oh_uR + kProtTol);
                    const bool u_in_v = (oh_uL <= max_oh && oh_uR <= max_oh && oh_uL <= oh_vL + kProtTol && oh_uR <= oh_vR + kProtTol);
                    if (v_in_u || u_in_v) {
                        aln.type = 1;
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
                } else if (aln_len >= 400 && (double)aln.n_match * 20.0 >= (double)aln_len * 17.0) {
                    aln.type = 3;
                } else {
                    continue;
                }

                aln.v = cg.v;
                aln.rc = cg.rc;
                aln.v_phys_neg = (uint8_t)((cg.rc != 0u) ^ store.is_flipped(cg.v));
                aln_bkt.push_back(cg.bkt);
                ++n_alns_used;
            }
            if (n_alns_used == 0) continue;

            // Linear-time chimera breakpoint screen.
            bool is_chim = false;
            if (Lu >= 800) {
                constexpr int kBin = 200; // chimera coverage-bin width (RLE tokens)
                const int nb = (Lu + kBin - 1) / kBin;
                span_c.assign((size_t)nb, 0);
                aln_c.assign((size_t)nb, 0);
                clip_c.assign((size_t)nb, 0);
                const double chim_min_id = 1.0 - 4.0 * emp_eps_post - 0.02;
                for (size_t ai = 0; ai < n_alns_used; ++ai) {
                    const auto& a = alns[ai];
                    if (a.type == 3 && a.ident < chim_min_id) continue;
                    const int ab = std::max(0, (a.u_beg + 100) / kBin);
                    const int ae = std::min(nb - 1, (a.u_end - 100) / kBin);
                    for (int b = ab; b <= ae; ++b) aln_c[(size_t)b]++;
                    if (a.type == 1 || a.type == 2) {
                        const int sb = std::max(0, (a.u_beg + 250) / kBin);
                        const int se = std::min(nb - 1, (a.u_end - 250) / kBin);
                        for (int b = sb; b <= se; ++b) span_c[(size_t)b]++;
                    } else if (a.type == 3) {
                        if (a.u_beg > 250 && a.v_beg > 250) clip_c[(size_t)std::max(0, std::min(a.u_beg / kBin, nb - 1))]++;
                        if (Lu - a.u_end > 250 && a.v_len - a.v_end > 250) clip_c[(size_t)std::max(0, std::min(a.u_end / kBin, nb - 1))]++;
                    }
                }
                pref_max.assign((size_t)nb, 0);
                suff_max.assign((size_t)nb, 0);
                for (int b = 1; b < nb; ++b) pref_max[(size_t)b] = std::max(pref_max[(size_t)b - 1], aln_c[(size_t)b - 1]);
                for (int b = nb - 2; b >= 0; --b) suff_max[(size_t)b] = std::max(suff_max[(size_t)b + 1], aln_c[(size_t)b + 1]);
                for (int b = 1; b < nb - 1; ++b) {
                    const int fl = std::min(pref_max[(size_t)b], suff_max[(size_t)b]);
                    const int cl = clip_c[(size_t)b] + clip_c[(size_t)b - 1] + clip_c[(size_t)b + 1];
                    const int spc = span_c[(size_t)b];
                    if (fl >= 5 && cl >= 5 && spc <= 1 && (spc + 1) * 20 < std::max(fl, cl) * 3) {
                        is_chim = true;
                        break;
                    }
                }
            }
            if (is_chim) {
                res.is_chimeric[u] = 1u;
                tl_chim[(size_t)tid]++;
                continue;
            }

            double tot_cov_bp = (double)Lu * (1.0 + (double)across.size() / (double)std::max<size_t>(1, occs.size()));
            for (size_t ai = 0; ai < n_alns_used; ++ai) {
                const auto& a = alns[ai];
                if (a.type == 1 || a.type == 2) tot_cov_bp += (double)(a.u_end - a.u_beg);
            }
            res.tot_depth[u] = (float)(tot_cov_bp / (double)Lu);

            const int n_info = screen_informative_sites_v10(
                RU, u_pneg, alns, nb_rles, true, eps_screen, phi_post, kTauOffsetOvl, 5, isc, (int)n_alns_used);
            res.k_loc[u] = (uint8_t)std::min(255, isc.max_alleles);

            double hap_cov_bp = (double)Lu;
            double compat_cov_bp = (double)Lu;

            for (size_t ni = 0; ni < n_alns_used; ++ni) {
                const auto& a = alns[ni];
                if (a.type != 1 && a.type != 2) continue;
                const uint32_t v = a.v;
                const uint8_t v_thap = store.meta[v].trio_hap;
                uint32_t lo = u, hi = v;
                int32_t lo_b = a.u_beg, hi_b = a.v_beg;
                if (u > v) {
                    lo = v; hi = u;
                    if (!a.rc) { lo_b = a.v_beg; hi_b = a.u_beg; }
                    else       { lo_b = a.v_len - a.v_end; hi_b = a.u_len - a.u_end; }
                }
                const int32_t canon_diag = lo_b - hi_b;

                bool hard_rej = (u_thap != 0u && v_thap != 0u && u_thap != v_thap);
                int agree = 0, dis = 0;
                double llr = 0.0;

                // Apply exact informative-site 0-mismatch check to ALL pairs including same_trio_hap!
                if (!hard_rej && n_info > 0) {
                    agree = isc.nb_agree[ni];
                    dis = isc.nb_dis[ni];
                    const int n_sites = agree + dis;
                    if (n_sites > 0) {
                        if (dis > 0) {
                            const double mu_err = (double)n_sites * eps_pair_alt;
                            if (poisson_tail_below(dis, mu_err, kResidAlpha)) {
                                hard_rej = true;
                                llr = -(double)dis * w_agree;
                            } else {
                                llr = (double)(agree - dis) * w_agree;
                            }
                        } else {
                            llr = (double)agree * w_agree;
                        }
                    }
                }

                // Bonferroni-calibrated binomial tail test on interior substitutions (no hardcoded 12.0!).
                if (!hard_rej && a.int_len >= 500 && a.int_sub >= 2) {
                    const double k_sub = (double)a.int_sub;
                    const double n_int = (double)a.int_len;
                    const double llr_div = k_sub * log_p1_p0 + (n_int - k_sub) * log_q1_q0;
                    if (llr_div > min_div_llr) {
                        hard_rej = true;
                        llr = std::min(llr, -llr_div);
                    }
                }

                if (hard_rej) {
                    const float clamped_llr = (float)std::max(-50.0, std::min(llr, -1.0));
                    tl_vote[(size_t)tid].push_back({lo, hi, canon_diag, clamped_llr, a.rc, 1u, 1u});
                    continue;
                }
                // Always record accepted alignment votes (even when agree==0) so repulsive_pairs
                // and dead-end conflict checks know an exact compatible diagonal exists for (lo, hi).
                const float clamped_llr = (agree + dis > 0) ? (float)std::max(-50.0, std::min(llr, 50.0)) : 0.0f;
                tl_vote[(size_t)tid].push_back({lo, hi, canon_diag, clamped_llr, a.rc, 1u, 0u});

                const bool same_trio_hap = (u_thap != 0u && v_thap == u_thap);
                const double dw = (same_trio_hap || agree > 0) ? 1.0 : (res.k_loc[u] >= 2u ? 0.5 : 1.0);
                hap_cov_bp += dw * (double)(a.u_end - a.u_beg);
                compat_cov_bp += bkt_scale[aln_bkt[ni]] * (double)(a.u_end - a.u_beg);

                const float ovl_score = (float)(kMatchLlr * (double)a.n_match - kDiffLlr * (double)(a.n_sub + a.n_indel));
                if (a.type == 1) {
                    const int Lv = a.v_len;
                    const int oh_uL = a.u_beg, oh_uR = Lu - a.u_end;
                    const int oh_vL = a.v_beg, oh_vR = Lv - a.v_end;
                    const int aln_len = a.n_match + a.n_sub + a.n_indel;
                    const int max_oh = std::max(80, std::min(250, aln_len / 10));
                    const bool u_in_v = (oh_uL <= max_oh && oh_uR <= max_oh && oh_uL <= oh_vL + 60 && oh_uR <= oh_vR + 60);
                    if (u_in_v && rank[v] < ru) {
                        // Convert oriented-v coordinates into forward-parent HPC coordinates.
                        const int32_t pb = a.rc ? (Lv - a.v_end) : a.v_beg;
                        const int32_t pe = a.rc ? (Lv - a.v_beg) : a.v_end;
                        tl_cont[(size_t)tid].push_back({u, v, pb, pe, canon_diag, a.rc, ovl_score});
                    }
                } else if (a.type == 2) {
                    OvlEdge oe{};
                    oe.u = u;
                    oe.v = v;
                    oe.u_beg = a.u_beg;
                    oe.u_end = a.u_end;
                    oe.v_beg = a.v_beg;
                    oe.v_end = a.v_end;
                    oe.flags = (uint32_t)(a.rc ? 1u : 0u) | (uint32_t)(a.u_suffix ? 2u : 0u);
                    oe.n_diff = a.int_sub + a.int_indel;
                    oe.n_psv_agree = (int16_t)std::min(agree, 32767);
                    oe.n_psv_dis = (int16_t)std::min(dis, 32767);
                    oe.score = ovl_score;
                    oe.places = shared_places(a, RU.bases, nb_rles[ni].bases, seeds, sp.K, diffs);
                    if (oe.u > oe.v) {
                        const uint32_t ou = oe.u, ov = oe.v;
                        const int32_t oub = oe.u_beg, oue = oe.u_end, ovb = oe.v_beg, ove = oe.v_end;
                        const int32_t oul = a.u_len, ovl = a.v_len;
                        oe.u = ov;
                        oe.v = ou;
                        if (!oe.rc()) {
                            oe.u_beg = ovb; oe.u_end = ove;
                            oe.v_beg = oub; oe.v_end = oue;
                            oe.flags ^= 2u;
                        } else {
                            oe.u_beg = ovl - ove; oe.u_end = ovl - ovb;
                            oe.v_beg = oul - oue; oe.v_end = oul - oub;
                        }
                    }
                    tl_dov[(size_t)tid].push_back(oe);
                }
            }
            res.hap_depth[u] = (float)(hap_cov_bp / (double)Lu);
            res.compat_depth[u] = (float)(compat_cov_bp / (double)Lu);
        }
    } // end omp parallel

    // Release the full-corpus index immediately after Step 1 (Step 3 builds a
    // tiny local index strictly over dead-end terminal slices, avoiding ~26 GB WGS retention).
    idx = HpcIndex{};

    // Sort per-thread vote buffers in parallel and stream-merge straight into mvotes via an
    // nt-way min-heap (frees each thread buffer as it finishes; eliminates all_votes copy).
    size_t tot_votes = 0, tot_cont = 0;
    for (int t = 0; t < nt; ++t) {
        tot_votes += tl_vote[(size_t)t].size();
        tot_cont += tl_cont[(size_t)t].size();
        res.n_chim_cut += tl_chim[(size_t)t];
    }
    auto vote_less = [](const PairVote& a, const PairVote& b) noexcept -> bool {
        if (a.lo != b.lo) return a.lo < b.lo;
        if (a.hi != b.hi) return a.hi < b.hi;
        if (a.rc != b.rc) return a.rc < b.rc;
        if (a.diag != b.diag) return a.diag < b.diag;
        if (a.hard_rej != b.hard_rej) return a.hard_rej < b.hard_rej;
        return a.llr < b.llr;
    };
    #pragma omp parallel for num_threads(nt) schedule(dynamic, 1)
    for (int t = 0; t < nt; ++t) {
        std::sort(tl_vote[(size_t)t].begin(), tl_vote[(size_t)t].end(), vote_less);
    }
    constexpr int32_t kDiagMergeTol = 256; // max tip-shift tolerance merging reciprocal votes on the same diagonal
    std::vector<MergedVote> mvotes;
    mvotes.reserve(tot_votes / 2 + 1024);
    {
        struct VHeapItem { int t; size_t idx; };
        auto vheap_cmp = [&](const VHeapItem& a, const VHeapItem& b) noexcept -> bool {
            const PairVote& va = tl_vote[(size_t)a.t][a.idx];
            const PairVote& vb = tl_vote[(size_t)b.t][b.idx];
            if (vote_less(vb, va)) return true;
            if (vote_less(va, vb)) return false;
            return a.t > b.t;
        };
        std::priority_queue<VHeapItem, std::vector<VHeapItem>, decltype(vheap_cmp)> pq(vheap_cmp);
        for (int t = 0; t < nt; ++t) {
            if (!tl_vote[(size_t)t].empty()) pq.push({t, 0});
            else std::vector<PairVote>().swap(tl_vote[(size_t)t]);
        }
        bool have_cur = false;
        uint32_t cur_lo = 0, cur_hi = 0;
        uint8_t cur_rc = 0, cur_hrej = 0;
        int32_t cur_dlo = 0, cur_dhi = 0;
        double cur_lsum = 0.0;
        uint32_t cur_nobs = 0;
        auto flush_cur = [&]() {
            if (!have_cur) return;
            mvotes.push_back({
                cur_lo, cur_hi, cur_dlo, cur_dhi,
                (float)std::max(-50.0, std::min(cur_lsum, 50.0)),
                cur_rc,
                (uint8_t)std::min<uint32_t>(cur_nobs, 255u),
                cur_hrej
            });
            have_cur = false;
        };
        while (!pq.empty()) {
            const VHeapItem top = pq.top();
            pq.pop();
            const PairVote pv = tl_vote[(size_t)top.t][top.idx];
            if (top.idx + 1 < tl_vote[(size_t)top.t].size()) {
                pq.push({top.t, top.idx + 1});
            } else {
                std::vector<PairVote>().swap(tl_vote[(size_t)top.t]);
            }
            if (have_cur && pv.lo == cur_lo && pv.hi == cur_hi && pv.rc == cur_rc &&
                (int64_t)pv.diag - (int64_t)cur_dhi <= (int64_t)kDiagMergeTol) {
                cur_lsum += (double)pv.llr;
                cur_nobs += pv.n_obs;
                cur_hrej |= pv.hard_rej;
                cur_dhi = pv.diag;
            } else {
                flush_cur();
                have_cur = true;
                cur_lo = pv.lo; cur_hi = pv.hi; cur_rc = pv.rc;
                cur_dlo = pv.diag; cur_dhi = pv.diag;
                cur_lsum = (double)pv.llr;
                cur_nobs = pv.n_obs;
                cur_hrej = pv.hard_rej;
            }
        }
        flush_cur();
    }
    std::vector<std::vector<PairVote>>().swap(tl_vote);

    auto find_vote = [&](uint32_t lo, uint32_t hi, uint8_t rc, int32_t diag) noexcept -> const MergedVote* {
        size_t l = 0, r = mvotes.size();
        while (l < r) {
            const size_t m = l + ((r - l) >> 1);
            if (mvotes[m].lo < lo || (mvotes[m].lo == lo && mvotes[m].hi < hi) ||
                (mvotes[m].lo == lo && mvotes[m].hi == hi && mvotes[m].rc < rc)) l = m + 1;
            else r = m;
        }
        while (l < mvotes.size() && mvotes[l].lo == lo && mvotes[l].hi == hi && mvotes[l].rc == rc) {
            if ((int64_t)diag >= (int64_t)mvotes[l].diag_lo - (int64_t)kDiagMergeTol &&
                (int64_t)diag <= (int64_t)mvotes[l].diag_hi + (int64_t)kDiagMergeTol) {
                return &mvotes[l];
            }
            if ((int64_t)mvotes[l].diag_lo > (int64_t)diag + (int64_t)kDiagMergeTol) break;
            ++l;
        }
        return nullptr;
    };
    auto is_vote_rejected = [&](uint32_t a, uint32_t b, const MergedVote* mv) noexcept -> bool {
        const uint8_t ta = store.meta[a].trio_hap;
        const uint8_t tb = store.meta[b].trio_hap;
        if (ta != 0u && tb != 0u && ta != tb) return true;
        if (!mv) return false;
        if (mv->hard_rej != 0u) return true;
        return mv->llr < -3.0f * (float)std::max<uint8_t>(1u, mv->n_obs);
    };

    // Collapse to per-(lo, hi) summary for repulsive_pairs & dead-end conflict checks:
    // a pair (lo, hi) is globally repulsive ONLY if it has a rejected diagonal AND NO accepted diagonal!
    struct PairRej { uint32_t lo, hi; float worst_llr; ReadPlace place; };
    std::vector<PairRej> global_rej;
    for (size_t i = 0; i < mvotes.size(); ) {
        size_t j = i;
        bool any_good = false, any_rej = false;
        float wllr = 0.0f;
        ReadPlace place;
        const uint32_t lo = mvotes[i].lo, hi = mvotes[i].hi;
        while (j < mvotes.size() && mvotes[j].lo == lo && mvotes[j].hi == hi) {
            if (is_vote_rejected(lo, hi, &mvotes[j])) {
                if (!any_rej || mvotes[j].llr < wllr) place = ReadPlace(mvotes[j].diag_lo, mvotes[j].rc != 0u);
                any_rej = true;
                if (mvotes[j].llr < wllr) wllr = mvotes[j].llr;
            } else {
                any_good = true;
            }
            ++j;
        }
        if (any_rej && !any_good) {
            global_rej.push_back({lo, hi, wllr, place});
            ++res.n_cross_cut;
        }
        i = j;
    }
    auto is_pair_globally_rejected = [&](uint32_t a, uint32_t b) noexcept -> bool {
        const uint8_t ta = store.meta[a].trio_hap;
        const uint8_t tb = store.meta[b].trio_hap;
        if (ta != 0u && tb != 0u && ta != tb) return true;
        const uint32_t lo = std::min(a, b), hi = std::max(a, b);
        size_t l = 0, r = global_rej.size();
        while (l < r) {
            const size_t m = l + ((r - l) >> 1);
            if (global_rej[m].lo < lo || (global_rej[m].lo == lo && global_rej[m].hi < hi)) l = m + 1;
            else r = m;
        }
        return (l < global_rej.size() && global_rej[l].lo == lo && global_rej[l].hi == hi);
    };

    // Collect valid (non-chimeric, non-rejected on its own diagonal) containment candidates.
    std::vector<ContCand> valid_cont;
    valid_cont.reserve(tot_cont);
    for (int t = 0; t < nt; ++t) {
        for (const auto& cc : tl_cont[(size_t)t]) {
            if (res.is_chimeric[cc.u] || res.is_chimeric[cc.v]) continue;
            const uint32_t lo = std::min(cc.u, cc.v), hi = std::max(cc.u, cc.v);
            if (is_vote_rejected(lo, hi, find_vote(lo, hi, cc.rc, cc.canon_diag))) continue;
            valid_cont.push_back(cc);
        }
        std::vector<ContCand>().swap(tl_cont[(size_t)t]);
    }
    std::vector<std::vector<ContCand>>().swap(tl_cont);
    std::sort(valid_cont.begin(), valid_cont.end(), [&](const ContCand& a, const ContCand& b) {
        if (a.u != b.u) return a.u < b.u;
        if (rank[a.v] != rank[b.v]) return rank[a.v] < rank[b.v];
        if (a.score != b.score) return a.score > b.score;
        if (a.v != b.v) return a.v < b.v;
        if (a.rc != b.rc) return a.rc < b.rc;
        if (a.p_beg != b.p_beg) return a.p_beg < b.p_beg;
        return a.p_end < b.p_end;
    });
    // Deduplicate identical (u, v) keeping the highest-scoring anchor.
    std::vector<size_t> cont_off((size_t)N + 1, 0);
    std::vector<uint32_t> cont_parents_flat;
    cont_parents_flat.reserve(valid_cont.size());
    {
        size_t i = 0;
        while (i < valid_cont.size()) {
            const uint32_t u = valid_cont[i].u;
            size_t j = i;
            while (j < valid_cont.size() && valid_cont[j].u == u) ++j;
            const auto& best = valid_cont[i];
            res.cont_parent[u] = {best.v, best.p_beg, best.p_end, best.rc, {0, 0, 0}};
            for (size_t k = i; k < j; ++k) {
                const uint32_t v = valid_cont[k].v;
                if (k == i || v != valid_cont[k - 1].v) {
                    cont_parents_flat.push_back(v);
                    cont_off[(size_t)u + 1]++;
                }
            }
            i = j;
        }
        for (uint32_t u = 0; u < N; ++u) cont_off[(size_t)u + 1] += cont_off[u];
    }
    std::vector<ContCand>().swap(valid_cont);
    res.containers.reserve(cont_parents_flat.size());
    for (uint32_t u = 0; u < N; ++u) for (size_t k = cont_off[u]; k < cont_off[(size_t)u + 1]; ++k) res.containers.push_back({u, cont_parents_flat[k]});

    // Step 1: Mark all reads with at least one valid same-haplotype container as provisionally contained.
    // (Asymmetric containment is rescued strictly at dead-ends in Step 2 below so
    // already-connected regions never acquire redundant parallel chords.)
    for (uint32_t u = 0; u < N; ++u) {
        if (cont_off[(size_t)u + 1] > cont_off[u]) res.is_contained[u] = 1u;
    }

    // Filter, sort, and deduplicate per-thread dovetails in place with a strict total order,
    // then stream-merge straight into all_dov (freeing each thread buffer when exhausted).
    auto ovl_edge_less = [](const OvlEdge& a, const OvlEdge& b) noexcept -> bool {
        if (a.u != b.u) return a.u < b.u;
        if (a.v != b.v) return a.v < b.v;
        if (a.flags != b.flags) return a.flags < b.flags;
        if (a.score != b.score) return a.score > b.score;
        if (a.u_beg != b.u_beg) return a.u_beg < b.u_beg;
        if (a.u_end != b.u_end) return a.u_end < b.u_end;
        if (a.v_beg != b.v_beg) return a.v_beg < b.v_beg;
        if (a.v_end != b.v_end) return a.v_end < b.v_end;
        if (a.n_psv_agree != b.n_psv_agree) return a.n_psv_agree > b.n_psv_agree;
        if (a.n_psv_dis != b.n_psv_dis) return a.n_psv_dis < b.n_psv_dis;
        if (a.n_diff != b.n_diff) return a.n_diff < b.n_diff;
        if (a.j_llr != b.j_llr) return a.j_llr > b.j_llr;
        return a.places < b.places;
    };
    auto ovl_edge_same_key = [](const OvlEdge& a, const OvlEdge& b) noexcept -> bool {
        return a.u == b.u && a.v == b.v && a.flags == b.flags;
    };
    #pragma omp parallel for num_threads(nt) schedule(dynamic, 1)
    for (int t = 0; t < nt; ++t) {
        auto& tv = tl_dov[(size_t)t];
        size_t w = 0;
        for (size_t i = 0; i < tv.size(); ++i) {
            OvlEdge oe = tv[i];
            if (res.is_chimeric[oe.u] || res.is_chimeric[oe.v]) continue;
            const MergedVote* mv = find_vote(oe.u, oe.v, (uint8_t)(oe.rc() ? 1u : 0u), oe.u_beg - oe.v_beg);
            if (is_vote_rejected(oe.u, oe.v, mv)) continue;
            oe.j_llr = mv ? mv->llr : 0.0f;
            tv[w++] = oe;
        }
        tv.resize(w);
        std::sort(tv.begin(), tv.end(), ovl_edge_less);
        w = 0;
        for (const OvlEdge& oe : tv) { // seen from both reads: the rarer seeds of the two count
            if (w > 0 && ovl_edge_same_key(tv[w - 1], oe)) tv[w - 1].places = std::min(tv[w - 1].places, oe.places);
            else tv[w++] = oe;
        }
        tv.resize(w);
        tv.shrink_to_fit();
    }
    size_t keep_dov = 0;
    for (int t = 0; t < nt; ++t) keep_dov += tl_dov[(size_t)t].size();
    std::vector<OvlEdge> all_dov;
    all_dov.reserve(keep_dov / 2 + 1024);
    {
        struct DHeapItem { int t; size_t idx; };
        auto dheap_cmp = [&](const DHeapItem& a, const DHeapItem& b) noexcept -> bool {
            const OvlEdge& ea = tl_dov[(size_t)a.t][a.idx];
            const OvlEdge& eb = tl_dov[(size_t)b.t][b.idx];
            if (ovl_edge_less(eb, ea)) return true;
            if (ovl_edge_less(ea, eb)) return false;
            return a.t > b.t;
        };
        std::priority_queue<DHeapItem, std::vector<DHeapItem>, decltype(dheap_cmp)> pq(dheap_cmp);
        for (int t = 0; t < nt; ++t) {
            if (!tl_dov[(size_t)t].empty()) pq.push({t, 0});
            else std::vector<OvlEdge>().swap(tl_dov[(size_t)t]);
        }
        while (!pq.empty()) {
            const DHeapItem top = pq.top();
            pq.pop();
            const OvlEdge oe = tl_dov[(size_t)top.t][top.idx];
            if (top.idx + 1 < tl_dov[(size_t)top.t].size()) {
                pq.push({top.t, top.idx + 1});
            } else {
                std::vector<OvlEdge>().swap(tl_dov[(size_t)top.t]);
            }
            if (all_dov.empty() || !ovl_edge_same_key(all_dov.back(), oe)) {
                all_dov.push_back(oe);
            } else {
                all_dov.back().places = std::min(all_dov.back().places, oe.places);
            }
        }
    }
    std::vector<std::vector<OvlEdge>>().swap(tl_dov);

    // Step 2: General non-transitive containment rule (Trio AND HiFi-only).
    // Do NOT drop contained read u if u has a valid dovetail u <-> w with a non-contained
    // read w such that EVERY valid container v of u has a repulsive/rejected conflict with w.
    auto all_containers_conflict = [&](uint32_t u, uint32_t w) noexcept -> bool {
        const size_t cb = cont_off[u], ce = cont_off[(size_t)u + 1];
        if (cb == ce) return false;
        for (size_t k = cb; k < ce; ++k) {
            const uint32_t v = cont_parents_flat[k];
            if (v == w) return false;
            if (!is_pair_globally_rejected(v, w)) return false;
        }
        return true;
    };

    auto orient_dov = [&](const OvlEdge& oe, uint32_t& oa, uint32_t& ob, int32_t& ex_f, int32_t& ovl_l) noexcept -> bool {
        const int32_t Lu = (int32_t)store.meta[oe.u].rle_len;
        const int32_t Lv = (int32_t)store.meta[oe.v].rle_len;
        ovl_l = ((oe.u_end - oe.u_beg) + (oe.v_end - oe.v_beg)) / 2;
        int32_t sh_f = 0;
        if (oe.u_suffix()) {
            oa = 2u * oe.u;
            ob = 2u * oe.v + (oe.rc() ? 1u : 0u);
            sh_f = oe.u_beg - oe.v_beg;
            ex_f = (Lv - oe.v_end) - (Lu - oe.u_end);
        } else {
            oa = 2u * oe.v + (oe.rc() ? 1u : 0u);
            ob = 2u * oe.u;
            sh_f = oe.v_beg - oe.u_beg;
            ex_f = (Lu - oe.u_end) - (Lv - oe.v_end);
        }
        return (oa != ob && oa != (ob ^ 1u) && sh_f > 0 && ex_f > 0);
    };

    // Rescue strictly the furthest-extending non-transitive bridge at each dead-end oriented
    // tip (has_out[tip] == 0) whose containers all conflict with the tip read. Unified across
    // Trio (opposite parental hap conflicts automatically) and HiFi-only, iterating to fixed point.
    std::vector<uint8_t> has_out((size_t)2u * N, 0u);
    std::vector<int32_t> best_ex((size_t)2u * N, 0);
    std::vector<uint32_t> best_cand((size_t)2u * N, UINT32_MAX);
    std::vector<uint8_t> rescue_flag(N, 0u);
    constexpr int kDiagMaxContRescuePasses = 64; // diagnostic guard only; breaks on n_new == 0
    bool cont_rescue_hit_guard = true;
    for (int pass = 0; pass < kDiagMaxContRescuePasses; ++pass) {
        std::fill(has_out.begin(), has_out.end(), 0u);
        for (const auto& oe : all_dov) {
            if (res.is_contained[oe.u] || res.is_contained[oe.v]) continue;
            uint32_t oa = 0, ob = 0;
            int32_t ex_f = 0, ovl_l = 0;
            if (orient_dov(oe, oa, ob, ex_f, ovl_l)) {
                has_out[oa] = 1u;
                has_out[ob ^ 1u] = 1u;
            }
        }
        std::fill(best_ex.begin(), best_ex.end(), 0);
        std::fill(best_cand.begin(), best_cand.end(), UINT32_MAX);
        auto consider = [&](uint32_t tip_o, uint32_t cont_u, int32_t ext, int32_t ovl_l) {
            if (has_out[tip_o] || ovl_l < 500 || ext <= 0) return;
            if (ext < best_ex[tip_o]) return;
            if (ext == best_ex[tip_o] && cont_u >= best_cand[tip_o]) return;
            if (!all_containers_conflict(cont_u, tip_o >> 1)) return;
            best_ex[tip_o] = ext;
            best_cand[tip_o] = cont_u;
        };
        for (const auto& oe : all_dov) {
            if (res.is_contained[oe.u] == res.is_contained[oe.v]) continue;
            uint32_t oa = 0, ob = 0;
            int32_t ex_f = 0, ovl_l = 0;
            if (!orient_dov(oe, oa, ob, ex_f, ovl_l)) continue;
            const uint32_t ra = oa >> 1, rb = ob >> 1;
            const int32_t sh_f = (int32_t)store.meta[ra].rle_len + ex_f - (int32_t)store.meta[rb].rle_len;
            if (!res.is_contained[ra] && res.is_contained[rb]) {
                consider(oa, rb, ex_f, ovl_l);
            } else if (res.is_contained[ra] && !res.is_contained[rb]) {
                consider(ob ^ 1u, ra, sh_f, ovl_l);
            }
        }
        uint64_t n_new = 0;
        for (size_t t = 0; t < (size_t)2u * N; ++t) {
            const uint32_t u = best_cand[t];
            if (u < N && !rescue_flag[u]) {
                rescue_flag[u] = 1u;
                res.is_contained[u] = 0u;
                res.cont_parent[u].parent = UINT32_MAX;
                ++n_new;
            }
        }
        for (uint32_t u = 0; u < N; ++u) rescue_flag[u] = 0u;
        res.n_cont_rescued += n_new;
        if (n_new == 0ULL) { cont_rescue_hit_guard = false; break; }
    }
    if (cont_rescue_hit_guard) {
        std::cerr << "[WARN] containment rescue hit diagnostic guard (" << kDiagMaxContRescuePasses << " passes)\n";
    }

    // Thinned-read 2-read spanning containment: when HpcIndex::soft_keep evicts >50% of a read u's
    // minimizers (read_thinned[u]: raw_post_cnt > 0, kept_post_cnt*2 < raw_post_cnt, and less than
    // 1/kLowCopyFracDen (1/16) solid occ>=4 low-copy flank seeds, so reads with >=1/16 low-copy flank seeds are never thinned),
    // u lacks symmetric U<->U edges and would otherwise form parallel v1 -> u_1..u_k -> v2 bubbles.
    // Mark u contained iff:
    //   (1) u is strictly interior to a >soft_keep high-copy locus (med_kmer_occ[u] > soft_keep,
    //       no active neighbor with med_kmer_occ <= soft_keep, and no live global_rej repulsive pair
    //       where both reads have med_kmer_occ > soft_keep),
    //   (2) two non-thinned active reads v1, v2 have oe.n_psv_dis == 0 on v1 -> u and u -> v2
    //       (tolerating a leftover private base error on u) and exact 0-diff (oe.n_diff == 0 &&
    //       oe.n_psv_dis == 0) on the direct bridge v1 -> v2,
    //   (3) geometric full-read span ovl(v1, u) + ovl(u, v2) >= rle_len(u), and
    //   (4) Myers transitive-triangle identity |ex(v1->u) + ex(u->v2) - ex(v1->v2)| <= kSpanTriFuzz (16)
    //       (algebraically RC-symmetric; prevents shifted tandem alpha-sat/monomer edges from collapsing u).
    {
        constexpr int32_t kSpanTriFuzz = 16; // RLE end-clip slack (<< 171 bp alpha-sat monomer ~128 RLE)
        size_t n_thin = 0;
        for (uint32_t u = 0; u < N; ++u) {
            if (!res.is_contained[u] && u < read_thinned.size() && read_thinned[u]) ++n_thin;
        }
        if (n_thin > 0) {
            struct IdxEdge {
                uint64_t key;
                int32_t ex_f;
                bool operator<(const IdxEdge& o) const noexcept {
                    return (key != o.key) ? (key < o.key) : (ex_f < o.ex_f);
                }
                bool operator==(const IdxEdge& o) const noexcept { return key == o.key && ex_f == o.ex_f; }
            };
            struct ThinNb { uint32_t node; int32_t ovl_l; int32_t ex_f; };
            std::vector<IdxEdge> idx_edges;
            std::vector<std::vector<ThinNb>> thin_in(N), thin_out(N);
            std::vector<uint8_t> touches_le_sk(N, 0u);
            for (const auto& oe : all_dov) {
                if (res.is_contained[oe.u] || res.is_contained[oe.v]) continue;
                if (res.med_kmer_occ[oe.v] <= (float)idx_soft_keep) touches_le_sk[oe.u] = 1u;
                if (res.med_kmer_occ[oe.u] <= (float)idx_soft_keep) touches_le_sk[oe.v] = 1u;
                if (oe.n_psv_dis != 0) continue;
                const bool tu = (oe.u < read_thinned.size() && read_thinned[oe.u]);
                const bool tv = (oe.v < read_thinned.size() && read_thinned[oe.v]);
                if (!tu && !tv && oe.n_diff != 0) continue;
                uint32_t oa = 0, ob = 0;
                int32_t ex_f = 0, ovl_l = 0;
                if (!orient_dov(oe, oa, ob, ex_f, ovl_l)) continue;
                const int32_t sh_f = (int32_t)store.meta[oa >> 1].rle_len + ex_f - (int32_t)store.meta[ob >> 1].rle_len;
                if (!tu && !tv) {
                    idx_edges.push_back({((uint64_t)oa << 32) | (uint64_t)ob, ex_f});
                    idx_edges.push_back({((uint64_t)(ob ^ 1u) << 32) | (uint64_t)(oa ^ 1u), sh_f});
                } else if (tu != tv) {
                    const uint32_t pairs[2][2] = {{oa, ob}, {ob ^ 1u, oa ^ 1u}};
                    const int32_t exs[2] = {ex_f, sh_f};
                    for (int p = 0; p < 2; ++p) {
                        const uint32_t a = pairs[p][0], b = pairs[p][1];
                        if ((a & 1u) == 0u && read_thinned[a >> 1] && !read_thinned[b >> 1]) {
                            thin_out[a >> 1].push_back({b, ovl_l, exs[p]});
                        }
                        if ((b & 1u) == 0u && read_thinned[b >> 1] && !read_thinned[a >> 1]) {
                            thin_in[b >> 1].push_back({a, ovl_l, exs[p]});
                        }
                    }
                }
            }
            std::sort(idx_edges.begin(), idx_edges.end());
            idx_edges.erase(std::unique(idx_edges.begin(), idx_edges.end()), idx_edges.end());
            std::vector<uint8_t> has_rep(N, 0u);
            for (const auto& rp : global_rej) {
                if (rp.lo < N && rp.hi < N &&
                    res.med_kmer_occ[rp.lo] > (float)idx_soft_keep &&
                    res.med_kmer_occ[rp.hi] > (float)idx_soft_keep) {
                    has_rep[rp.lo] = 1u;
                    has_rep[rp.hi] = 1u;
                }
            }
            uint64_t n_thin_cont = 0;
            for (uint32_t u = 0; u < N; ++u) {
                if (res.is_contained[u] || !read_thinned[u] || has_rep[u] ||
                    touches_le_sk[u] || res.med_kmer_occ[u] <= (float)idx_soft_keep) continue;
                const auto& ins = thin_in[u];
                const auto& outs = thin_out[u];
                if (ins.empty() || outs.empty()) continue;
                const int32_t Lu = (int32_t)store.meta[u].rle_len;
                bool bridged = false;
                for (const auto& nb_in : ins) {
                    for (const auto& nb_out : outs) {
                        if ((nb_in.node >> 1) == (nb_out.node >> 1)) continue;
                        if (nb_in.ovl_l + nb_out.ovl_l < Lu) continue;
                        const uint64_t key = ((uint64_t)nb_in.node << 32) | (uint64_t)nb_out.node;
                        const int64_t tri_ex = (int64_t)nb_in.ex_f + (int64_t)nb_out.ex_f;
                        auto it = std::lower_bound(idx_edges.begin(), idx_edges.end(), IdxEdge{key, INT32_MIN});
                        for (; it != idx_edges.end() && it->key == key; ++it) {
                            if (std::llabs(tri_ex - (int64_t)it->ex_f) <= (int64_t)kSpanTriFuzz) {
                                bridged = true;
                                break;
                            }
                        }
                        if (bridged) break;
                    }
                    if (bridged) break;
                }
                if (bridged) {
                    res.is_contained[u] = 1u;
                    ++n_thin_cont;
                }
            }
            if (n_thin_cont > 0) {
                std::cerr << "[CARINA-V10-OVL] Thinned-read 2-read containment: marked " << n_thin_cont
                          << "/" << n_thin << " index-thinned reads spanned by exact Myers triangles\n";
            }
        }
    }

    // Emit final active-active dovetails (already canonically sorted & deduplicated).
    res.dovetails.reserve(all_dov.size() / 2 + 1024);
    std::fill(has_out.begin(), has_out.end(), 0u);
    for (const auto& oe : all_dov) {
        if (!res.is_contained[oe.u] && !res.is_contained[oe.v]) {
            res.dovetails.push_back(oe);
            uint32_t oa = 0, ob = 0;
            int32_t ex_f = 0, ovl_l = 0;
            if (orient_dov(oe, oa, ob, ex_f, ovl_l)) {
                has_out[oa] = 1u;
                has_out[ob ^ 1u] = 1u;
            }
        }
    }
    std::vector<OvlEdge>().swap(all_dov);
    for (const auto& v : tl_listed) for (const ListedShare& x : v) if (!res.is_contained[x.end >> 1] && !res.is_chimeric[x.end >> 1]) res.listed.push_back(x);
    std::vector<std::vector<ListedShare>>().swap(tl_listed);
    std::sort(res.listed.begin(), res.listed.end(), [](const ListedShare& a, const ListedShare& b) { return std::tie(a.end, a.from) < std::tie(b.end, b.from); });

    // Step 3: Strictly dead-end-only, mutual-unique, exact 0-diff short-overlap bridge rescue
    // (150 <= ol < 300 RLE tokens, zero overhang, exact HPC identity, unique-anchor terminal
    // window, non-conflicting). Decodes and indexes ONLY the terminal kShortEndWin RLE tokens
    // of dead-end reads using a compact local canonical K-mer minimizer table so full-corpus
    // idx stays freed before vote/dovetail merging (< 50 MB on 3.1-Gb WGS).
    uint64_t n_short_resc = 0;
    const int k_dead = std::min(seed_k, 51);
    if (k_dead >= 15 && k_dead <= kShortMinOvl) {
        std::vector<uint32_t> dead_reads;
        for (uint32_t u = 0; u < N; ++u) {
            if (res.is_contained[u] || res.is_chimeric[u]) continue;
            if (store.meta[u].rle_len <= (uint32_t)kShortMaxOvl ||
                res.med_kmer_occ[u] > (float)(idx_med_occ * 2ULL) ||
                res.k_loc[u] > 1u) continue;
            const bool ds = (!has_out[2u * u] && tip_unique[2u * u]);
            const bool dp = (!has_out[2u * u + 1u] && tip_unique[2u * u + 1u]);
            if (ds || dp) dead_reads.push_back(u);
        }
        // Normalize each dead end so its outward-facing tip sits at the END of `tail` (len <= kShortEndWin).
        struct DeadEnd {
            uint32_t oa;
            uint32_t rle_len;
            uint8_t thap;
            std::string tail;
        };
        struct DeadSeed {
            Key128 key;
            uint64_t hash;
            uint32_t eidx;
            uint16_t pos;
            uint8_t ori;
        };
        std::vector<DeadEnd> dends;
        if (dead_reads.size() >= 2) {
            std::vector<std::vector<DeadEnd>> tl_de((size_t)nt);
            #pragma omp parallel num_threads(nt)
            {
                const int tid = omp_get_thread_num();
                auto& lde = tl_de[(size_t)tid];
                carina::RLESeq RU;
                #pragma omp for schedule(dynamic, 32)
                for (size_t di = 0; di < dead_reads.size(); ++di) {
                    const uint32_t u = dead_reads[di];
                    store.decode_rle(u, RU);
                    const uint32_t Lu = (uint32_t)RU.bases.size();
                    if (Lu <= (uint32_t)kShortMaxOvl) continue;
                    const uint32_t wlen = std::min<uint32_t>(Lu, (uint32_t)kShortEndWin);
                    const uint8_t ut = store.meta[u].trio_hap;
                    if (!has_out[2u * u] && tip_unique[2u * u]) {
                        lde.push_back({2u * u, Lu, ut, RU.bases.substr(Lu - wlen, wlen)});
                    }
                    if (!has_out[2u * u + 1u] && tip_unique[2u * u + 1u]) {
                        lde.push_back({2u * u + 1u, Lu, ut, carina::revcomp_keep_n(RU.bases.substr(0, wlen))});
                    }
                }
            }
            for (int t = 0; t < nt; ++t) {
                for (auto& de : tl_de[(size_t)t]) dends.push_back(std::move(de));
                std::vector<DeadEnd>().swap(tl_de[(size_t)t]);
            }
            std::sort(dends.begin(), dends.end(), [](const DeadEnd& a, const DeadEnd& b) {
                return a.oa < b.oa;
            });
        }

        if (dends.size() >= 2) {
            // Extract canonical k_dead-mer minimizers (W_dead = 19) strictly over the short tails.
            // Any >= 150-RLE exact overlap has >= 100 consecutive k_dead-mers (>= 5 shared minimizers).
            constexpr int kDeadW = 19; // local minimizer window for dead-end terminal slices
            std::vector<std::vector<DeadSeed>> tl_ds((size_t)nt);
            #pragma omp parallel num_threads(nt)
            {
                const int tid = omp_get_thread_num();
                auto& lds = tl_ds[(size_t)tid];
                struct Dq { uint64_t h; Key128 k; uint16_t p; uint8_t o; };
                Dq dq[kDeadW + 2];
                const int cap = kDeadW + 2;
                #pragma omp for schedule(dynamic, 32)
                for (size_t ei = 0; ei < dends.size(); ++ei) {
                    const std::string& s = dends[ei].tail;
                    const int n = (int)s.size();
                    if (n < k_dead) continue;
                    const int n_km = n - k_dead + 1;
                    const int eff_w = std::min(kDeadW, n_km);
                    int hd = 0, tl = 0;
                    uint16_t last_p = UINT16_MAX;
                    RollingKmer128 rk(k_dead);
                    for (int i = 0; i < n; ++i) {
                        rk.push((uint64_t)carina::base2code(s[(size_t)i]) & 3ULL);
                        if (i < k_dead - 1) continue;
                        const uint16_t p = (uint16_t)(i - k_dead + 1);
                        Key128 ck; uint8_t ori = 0;
                        rk.canonical(ck, ori);
                        const uint64_t h = mix_key128(ck);
                        while (hd != tl && (int)dq[hd].p + eff_w <= (int)p) {
                            hd = (hd + 1 == cap) ? 0 : (hd + 1);
                        }
                        while (hd != tl) {
                            const int bk = (tl == 0) ? (cap - 1) : (tl - 1);
                            if (h < dq[bk].h || (h == dq[bk].h && ck < dq[bk].k)) tl = bk;
                            else break;
                        }
                        dq[tl] = {h, ck, p, ori};
                        tl = (tl + 1 == cap) ? 0 : (tl + 1);
                        if ((int)p >= eff_w - 1 && dq[hd].p != last_p) {
                            lds.push_back({dq[hd].k, dq[hd].h, (uint32_t)ei, dq[hd].p, dq[hd].o});
                            last_p = dq[hd].p;
                        }
                    }
                }
            }
            size_t tot_ds = 0;
            for (int t = 0; t < nt; ++t) tot_ds += tl_ds[(size_t)t].size();
            std::vector<DeadSeed> dseeds;
            dseeds.reserve(tot_ds);
            for (int t = 0; t < nt; ++t) {
                dseeds.insert(dseeds.end(), tl_ds[(size_t)t].begin(), tl_ds[(size_t)t].end());
                std::vector<DeadSeed>().swap(tl_ds[(size_t)t]);
            }
            std::sort(dseeds.begin(), dseeds.end(), [](const DeadSeed& a, const DeadSeed& b) {
                if (a.key != b.key) return a.key < b.key;
                if (a.eidx != b.eidx) return a.eidx < b.eidx;
                if (a.pos != b.pos) return a.pos < b.pos;
                return a.ori < b.ori;
            });

            auto comp_base = [](char c) noexcept -> char {
                switch (c) {
                    case 'A': return 'T';
                    case 'C': return 'G';
                    case 'G': return 'C';
                    case 'T': return 'A';
                    default:  return 'N';
                }
            };
            constexpr size_t kMaxDeadKeyOcc = 8; // skip repetitive dead-end tips
            struct ShortCand { uint32_t oa, ob_rev; int32_t ol; OvlEdge oe; };
            std::vector<ShortCand> scands;
            for (size_t i = 0; i < dseeds.size(); ) {
                size_t j = i + 1;
                while (j < dseeds.size() && dseeds[j].key == dseeds[i].key) ++j;
                if (j - i >= 2 && j - i <= kMaxDeadKeyOcc) {
                    for (size_t p = i; p < j; ++p) {
                        for (size_t q = p + 1; q < j; ++q) {
                            const auto& sa = dseeds[p];
                            const auto& sb = dseeds[q];
                            // Outward tail_a suffix matches revcomp(tail_b) prefix iff ori differs.
                            if (sa.eidx == sb.eidx || sa.ori == sb.ori) continue;
                            const auto& da = dends[sa.eidx];
                            const auto& db = dends[sb.eidx];
                            const uint32_t ra = da.oa >> 1, rb = db.oa >> 1;
                            if (ra == rb) continue;
                            if (da.thap != 0u && db.thap != 0u && da.thap != db.thap) continue;
                            const int la = (int)da.tail.size();
                            const int lb = (int)db.tail.size();
                            const int pb_rc = lb - (int)sb.pos - k_dead;
                            const int shift = (int)sa.pos - pb_rc;
                            const int ol = la - shift;
                            if (ol < kShortMinOvl || ol >= kShortMaxOvl || ol > la || ol > lb) continue;
                            if (is_pair_globally_rejected(ra, rb)) continue;
                            bool eq = true;
                            const char* pa_s = da.tail.data() + (la - ol);
                            const char* pb_s = db.tail.data();
                            for (int k = 0; k < ol; ++k) {
                                if (pa_s[k] != comp_base(pb_s[lb - 1 - k])) { eq = false; break; }
                            }
                            if (!eq) continue;
                            uint32_t oa = da.oa, ob_rev = db.oa;
                            int32_t Lu = (int32_t)da.rle_len, Lv = (int32_t)db.rle_len;
                            if ((oa >> 1) > (ob_rev >> 1)) {
                                std::swap(oa, ob_rev);
                                std::swap(Lu, Lv);
                            }
                            const uint32_t u = oa >> 1, v = ob_rev >> 1;
                            const uint32_t u_rev = oa & 1u, v_drev = ob_rev & 1u;
                            OvlEdge oe{};
                            oe.u = u;
                            oe.v = v;
                            oe.score = (float)(kMatchLlr * (double)ol);
                            if (u_rev == 0u) {
                                oe.u_beg = Lu - ol; oe.u_end = Lu;
                                oe.v_beg = 0;       oe.v_end = ol;
                                oe.flags = (v_drev ^ 1u) | 2u;
                            } else {
                                oe.u_beg = 0;       oe.u_end = ol;
                                oe.v_beg = Lv - ol; oe.v_end = Lv;
                                oe.flags = v_drev;
                            }
                            scands.push_back({oa, ob_rev, (int32_t)ol, oe});
                        }
                    }
                }
                i = j;
            }
            std::vector<DeadSeed>().swap(dseeds);
            std::sort(scands.begin(), scands.end(), [](const ShortCand& a, const ShortCand& b) {
                if (a.oa != b.oa) return a.oa < b.oa;
                if (a.ob_rev != b.ob_rev) return a.ob_rev < b.ob_rev;
                if (a.ol != b.ol) return a.ol > b.ol;
                return a.oe.flags < b.oe.flags;
            });
            scands.erase(std::unique(scands.begin(), scands.end(), [](const ShortCand& a, const ShortCand& b) {
                return a.oa == b.oa && a.ob_rev == b.ob_rev;
            }), scands.end());
            std::vector<uint32_t> deg_end((size_t)2u * N, 0u);
            for (const auto& sc : scands) { deg_end[sc.oa]++; deg_end[sc.ob_rev]++; }
            for (const auto& sc : scands) {
                if (deg_end[sc.oa] == 1u && deg_end[sc.ob_rev] == 1u) {
                    res.dovetails.push_back(sc.oe);
                    ++n_short_resc;
                }
            }
            if (n_short_resc > 0ULL) {
                std::sort(res.dovetails.begin(), res.dovetails.end(), ovl_edge_less);
                res.dovetails.erase(std::unique(res.dovetails.begin(), res.dovetails.end(), ovl_edge_same_key),
                                    res.dovetails.end());
            }
        }
    }
    std::vector<uint8_t>().swap(tip_unique);
    res.dovetails.shrink_to_fit();

    // Retain repulsive couplings between final non-contained, non-chimeric reads
    // (only pairs with a rejected diagonal and NO accepted diagonal).
    res.repulsive_pairs.reserve(global_rej.size() / 4 + 256);
    for (const auto& gr : global_rej) {
        if (res.is_chimeric[gr.lo] || res.is_chimeric[gr.hi]) continue;
        if (res.is_contained[gr.lo] || res.is_contained[gr.hi]) continue;
        res.repulsive_pairs.push_back({gr.lo, gr.hi, (float)std::max(-30.0f, std::min(gr.worst_llr, -3.0f)), gr.place});
    }
    res.repulsive_pairs.shrink_to_fit();
    std::vector<MergedVote>().swap(mvotes);
    std::vector<PairRej>().swap(global_rej);

    uint64_t n_nc = 0;
    for (uint32_t u = 0; u < N; ++u) if (!res.is_contained[u] && !res.is_chimeric[u]) ++n_nc;
    res.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[CARINA-V10-OVL] Done in " << std::fixed << std::setprecision(2) << res.wall_s
              << "s | non_cont=" << n_nc << " cont_resc=" << res.n_cont_rescued
              << " dovetails=" << res.dovetails.size()
              << " repulsive=" << res.repulsive_pairs.size()
              << " cross_cut=" << res.n_cross_cut
              << " chim_cut=" << res.n_chim_cut << " short_resc=" << n_short_resc << "\n";
    return res;
}

} // namespace carina::v10
