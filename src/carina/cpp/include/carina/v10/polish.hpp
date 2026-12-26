#pragma once

#include "carina/v10/types.hpp"
#include "carina/carina_ec_poa.hpp"
#include "carina/v10/hpc_seed.hpp"
#include "carina/v10/hap_ec.hpp"
#include "carina/v10/polish_ranges.hpp"
#include "carina/v10/read_consensus.hpp"
#include "carina/v10/read_support.hpp"
#include "carina/v10/run_length.hpp"
#include "carina/carina_ext_graph.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <climits>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace carina::v10 {

// =============================================================================
// PSV-Aware, Layout-Anchored, Insertion-Complete Contig Polisher
// - Replaces legacy max_occ_contig = 64 blind spot with K <= 51 occurrence-aware
//   HpcIndex (1x PSVs win their window and rank candidates by inverse occurrence;
//   repeat seeds are retained up to a generous deterministic cap, never dropped).
// - Accepts optional ContigLayout + OvlGraph (with transitive cont_parent
//   propagation) to anchor backbone and contained reads onto their assembled
//   contig copy in Round 0 before softmax responsibility voting.
// - Reuses CARINA's 3-state run-length-aware Gotoh aligner and strand-concordant
//   run-length histogram median (with exact long-run >= 11 resolution and
//   uncorroborated terminal overhang trimming).
// - Where the votes leave sequence that no read confirms, the contig takes over the likeliest read
//   (read_consensus.hpp).
// - Deterministic disjoint column sweeps; intervals carry exact draft matches.
// =============================================================================
namespace detail {

struct ReadLayoutAnchor {
    uint32_t cid = 0;
    int32_t c_beg = 0;
    int32_t c_end = 0;
    uint8_t rc = 0;
    uint8_t _pad[3] = {0, 0, 0};
};

// Local exact k=19 seed-anchor fallback for a layout-anchored read landing in a
// pure-repeat contig window with too few global index hits.
static inline void collect_local_window_anchors(
    const std::string& c_bases,
    int64_t win_beg,
    int64_t win_end,
    const std::string& r_bases,
    std::vector<std::pair<int32_t, int32_t>>& out_anc
) {
    out_anc.clear();
    constexpr int kLocK = 19; // exact local seed length (38 bits)
    const int64_t Lc = (int64_t)c_bases.size();
    const int Lr = (int)r_bases.size();
    const int wb = (int)std::max<int64_t>(0, std::min<int64_t>(win_beg, Lc));
    const int we = (int)std::max<int64_t>(wb, std::min<int64_t>(win_end, Lc));
    if (we - wb < kLocK || Lr < kLocK) return;

    const uint64_t mask = (1ULL << (2 * kLocK)) - 1ULL;
    constexpr int kStep = 7; // sparse local sampling stride inside anchored window
    std::vector<std::pair<uint64_t, int32_t>> c_km;
    c_km.reserve((size_t)((we - wb) / kStep + 8));
    uint64_t kf = 0;
    for (int i = wb; i < we; ++i) {
        kf = ((kf << 2) | (uint64_t)(carina::base2code(c_bases[(size_t)i]) & 3u)) & mask;
        if (i - wb >= kLocK - 1 && ((i - wb) % kStep) == 0) {
            c_km.emplace_back(kf, i - kLocK + 1);
        }
    }
    std::sort(c_km.begin(), c_km.end());

    kf = 0;
    for (int i = 0; i < Lr; ++i) {
        kf = ((kf << 2) | (uint64_t)(carina::base2code(r_bases[(size_t)i]) & 3u)) & mask;
        if (i < kLocK - 1) continue;
        auto it = std::lower_bound(c_km.begin(), c_km.end(), kf,
            [](const std::pair<uint64_t, int32_t>& p, uint64_t key) { return p.first < key; });
        int hits = 0;
        while (it != c_km.end() && it->first == kf && hits < 4) {
            out_anc.emplace_back(it->second, i - kLocK + 1);
            ++it;
            ++hits;
        }
        if (hits >= 4) out_anc.resize(out_anc.size() - (size_t)hits);
    }
}

template <typename ContigT>
static inline uint64_t polish_contigs_impl(
    std::vector<ContigT>& contigs,
    const carina_ext::PackedReadStore& raw_store,
    int n_threads,
    double emp_eps_hpc,
    const std::vector<uint8_t>* contig_hap,
    const std::vector<ContigLayout>* layouts,
    const OvlGraph* ovl,
    uint64_t max_group_rle = 0ULL,
    std::vector<uint8_t>* contig_flipped = nullptr
) {
    (void)n_threads;
    if (contig_flipped) contig_flipped->assign(contigs.size(), 0u);
    if (contigs.empty() || raw_store.empty()) return 0ULL;
    const auto t_all0 = std::chrono::steady_clock::now();
    const int C = (int)contigs.size();
    // Rotate circular contigs by half their RLE length at an exact RLE-run boundary so the canonical
    // pos-0/L seam sits in the interior across both polishing stages without splitting a homopolymer.
    std::vector<int32_t> circ_rle_len((size_t)C, 0);
    std::vector<int32_t> circ_rle_half((size_t)C, 0);
    for (int cid = 0; cid < C; ++cid) {
        auto& c = contigs[(size_t)cid];
        if (!c.is_circular || c.seq.size() < 2) continue;
        size_t rlen_c = 0;
        char prev = 0;
        for (char ch : c.seq) {
            if (ch != prev) { ++rlen_c; prev = ch; }
        }
        if (rlen_c < 2) continue;
        const size_t rhalf = rlen_c / 2;
        size_t bp_half = 0, r_idx = 0;
        prev = 0;
        for (size_t i = 0; i < c.seq.size(); ++i) {
            if (c.seq[i] != prev) {
                if (r_idx == rhalf) { bp_half = i; break; }
                ++r_idx;
                prev = c.seq[i];
            }
        }
        if (bp_half > 0 && bp_half < c.seq.size()) {
            const bool seam_merge = (c.seq.front() == c.seq.back());
            c.seq = c.seq.substr(bp_half) + c.seq.substr(0, bp_half);
            circ_rle_len[(size_t)cid] = (int32_t)(seam_merge ? (rlen_c - 1) : rlen_c);
            circ_rle_half[(size_t)cid] = (int32_t)rhalf;
        }
    }
    const uint32_t N = (uint32_t)raw_store.size();
    const int nt = std::max(1, n_threads);

    // Optional Round-0 layout anchor table (backbone reads + transitive cont_parent).
    std::vector<size_t> anc_off;
    std::vector<ReadLayoutAnchor> anc_list;
    const bool has_layouts = (layouts != nullptr && (int)layouts->size() == C);
    if (has_layouts) {
        std::vector<std::pair<uint32_t, ReadLayoutAnchor>> raw_anc;
        for (int cid = 0; cid < C; ++cid) {
            const int32_t r_len = circ_rle_len[(size_t)cid];
            const int32_t r_half = circ_rle_half[(size_t)cid];
            for (const auto& lr : (*layouts)[(size_t)cid].reads) {
                if (lr.rid < N) {
                    int32_t cb = lr.c_beg, ce = lr.c_end;
                    if (r_len > 0) {
                        const int32_t span = std::max<int32_t>(1, ce - cb);
                        cb = (cb - r_half) % r_len;
                        if (cb < 0) cb += r_len;
                        ce = cb + span;
                    }
                    raw_anc.push_back({lr.rid, {(uint32_t)cid, cb, ce, (uint8_t)(lr.rc & 1u), {0, 0, 0}}});
                }
            }
        }
        // Build base backbone lookup for transitive propagation of contained reads.
        std::sort(raw_anc.begin(), raw_anc.end(), [](const auto& a, const auto& b) {
            if (a.first != b.first) return a.first < b.first;
            if (a.second.cid != b.second.cid) return a.second.cid < b.second.cid;
            if (a.second.c_beg != b.second.c_beg) return a.second.c_beg < b.second.c_beg;
            return a.second.rc < b.second.rc;
        });
        if (ovl != nullptr && ovl->cont_parent.size() == N && !raw_anc.empty()) {
            const size_t base_sz = raw_anc.size();
            std::vector<uint32_t> bb_off((size_t)N + 1, 0u);
            for (size_t i = 0; i < base_sz; ++i) bb_off[raw_anc[i].first + 1u]++;
            for (uint32_t u = 0; u < N; ++u) bb_off[u + 1u] += bb_off[u];
            std::vector<std::pair<uint32_t, ReadLayoutAnchor>> extra;
            for (uint32_t u = 0; u < N; ++u) {
                if (bb_off[u + 1u] > bb_off[u]) continue;
                uint32_t cur = u;
                int64_t off_beg = 0;
                int64_t off_end = (int64_t)raw_store.meta[u].rle_len;
                uint8_t acc_rc = 0u;
                for (int dep = 0; dep < 4; ++dep) {
                    const auto& cp = ovl->cont_parent[cur];
                    if (cp.parent >= N || cp.parent == cur || cp.parent == u) break;
                    const int64_t par_len = (int64_t)raw_store.meta[cp.parent].rle_len;
                    // [off_beg, off_end) is in cur's forward RLE coordinates, so projection into
                    // cp.parent depends strictly on the current step's cp.rc (not cumulative acc_rc).
                    int64_t nb = 0, ne = 0;
                    if ((cp.rc & 1u) == 0u) {
                        nb = (int64_t)cp.p_beg + off_beg;
                        ne = (int64_t)cp.p_beg + off_end;
                    } else {
                        nb = (int64_t)cp.p_end - off_end;
                        ne = (int64_t)cp.p_end - off_beg;
                    }
                    if (nb > ne) std::swap(nb, ne);
                    off_beg = std::max<int64_t>(0, std::min<int64_t>(nb, par_len));
                    off_end = std::max<int64_t>(off_beg, std::min<int64_t>(ne, par_len));
                    acc_rc ^= (cp.rc & 1u);
                    cur = cp.parent;
                    if (bb_off[cur + 1u] > bb_off[cur]) {
                        for (uint32_t k = bb_off[cur]; k < bb_off[cur + 1u]; ++k) {
                            const auto& pa = raw_anc[k].second;
                            const int64_t cb64 = pa.rc ? ((int64_t)pa.c_end - off_end) : ((int64_t)pa.c_beg + off_beg);
                            const int64_t ce64 = pa.rc ? ((int64_t)pa.c_end - off_beg) : ((int64_t)pa.c_beg + off_end);
                            const int32_t cb = (int32_t)std::max<int64_t>(0, std::min<int64_t>(cb64, (int64_t)INT32_MAX));
                            const int32_t ce = (int32_t)std::max<int64_t>(cb, std::min<int64_t>(ce64, (int64_t)INT32_MAX));
                            extra.push_back({u, {pa.cid, cb, ce, (uint8_t)(pa.rc ^ acc_rc), {0, 0, 0}}});
                        }
                        break;
                    }
                }
            }
            raw_anc.insert(raw_anc.end(), extra.begin(), extra.end());
            std::sort(raw_anc.begin(), raw_anc.end(), [](const auto& a, const auto& b) {
                if (a.first != b.first) return a.first < b.first;
                if (a.second.cid != b.second.cid) return a.second.cid < b.second.cid;
                if (a.second.c_beg != b.second.c_beg) return a.second.c_beg < b.second.c_beg;
                return a.second.rc < b.second.rc;
            });
        }
        anc_off.assign((size_t)N + 1, 0);
        anc_list.reserve(raw_anc.size());
        for (const auto& [rid, ra] : raw_anc) {
            anc_off[(size_t)rid + 1]++;
            anc_list.push_back(ra);
        }
        for (uint32_t u = 0; u < N; ++u) anc_off[(size_t)u + 1] += anc_off[u];
    }

    std::vector<carina::RLESeq> c_rle((size_t)C);
    std::vector<uint8_t> dirty((size_t)C, 1u);
    std::vector<uint8_t> need_rle_refresh((size_t)C, 0u);
    constexpr uint32_t kDbinShift = 12u; // 4096-bp spatial dirty-bin width
    constexpr int kDbinPad = 2;          // +/-16 kb re-alignment padding around edited bins
    std::vector<std::vector<uint8_t>> raw_dirty_bins((size_t)C);
    std::vector<uint8_t> rle_dirty_bins;
    std::vector<uint64_t> rle_dbin_off((size_t)C + 1, 0ULL);

    uint64_t grand_changed = 0, grand_ins = 0, grand_del = 0, grand_sub = 0, grand_hp = 0, grand_trim = 0;
    RunLengthModel run_lengths; // learned in the first round, from every column
    constexpr int kMaxRounds = 3; // maximum iterative polishing rounds
    constexpr uint64_t kChunkMaxRle = 450000000ULL; // legacy refinement group width
    const uint64_t group_cap = (max_group_rle > 0ULL) ? max_group_rle : kChunkMaxRle;
    constexpr uint32_t kWUnit = 16u;                // fixed-point softmax responsibility unit
    constexpr uint32_t kMaxInsRle = 128u;           // max inserted RLE token length

    auto strand_ok = [](uint32_t ap, uint32_t an, uint32_t np, uint32_t nn) noexcept -> bool {
        if (ap + an < 3u * kWUnit) return false;
        if (np >= 3u * kWUnit && ap * 4u < np) return false;
        if (nn >= 3u * kWUnit && an * 4u < nn) return false;
        if (np >= 2u * kWUnit && nn >= 2u * kWUnit && (ap < kWUnit || an < kWUnit)) return false;
        return true;
    };

    auto score_aln_ll = [](const carina::RLESeq& CU, const carina::RLESeq& RV, const carina_ext::FastAln& aln) -> double {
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
            if (op == 0u) {
                for (uint32_t k = 0; k < len; ++k) {
                    if (cu >= ib_u && cu < ie_u && cv >= ib_v && cv < ie_v) {
                        if (CU.bases[(size_t)cu] != RV.bases[(size_t)cv]) {
                            ll -= (cu - last_ev_u >= 50) ? 5.0 : 0.25;
                            last_ev_u = cu;
                        } else if (std::abs((int)CU.runs[(size_t)cu] - (int)RV.runs[(size_t)cv]) >= 2) {
                            ll -= 1.0;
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
                if (op == 1u) cv += (int)len; else cu += (int)len;
            }
        }
        return ll;
    };

    raw_store.release_page_cache();
    const carina_ext::ReadWindows pages(raw_store, 64);
    // Per-read unique placement hint from Round 0 (UINT32_MAX = unplaced/ambiguous/multi-copy).
    // In Round 1+, skip re-seeding reads anchored cleanly far from every dirty bin.
    std::vector<uint32_t> hint_cid(N, UINT32_MAX);
    std::vector<uint32_t> hint_beg(N, 0u), hint_end(N, 0u);
    std::vector<uint8_t> cid_hint_valid((size_t)C, 1u);

    for (int round = 0; round < kMaxRounds; ++round) {
        const auto tr0 = std::chrono::steady_clock::now();
        const bool is_r0 = (round == 0);
        uint64_t tot_c_rle = 0;
        #pragma omp parallel for num_threads(n_threads) reduction(+:tot_c_rle) schedule(dynamic, 4)
        for (int cid = 0; cid < C; ++cid) {
            if (is_r0 || dirty[(size_t)cid] || need_rle_refresh[(size_t)cid]) {
                c_rle[(size_t)cid] = {};
                c_rle[(size_t)cid] = carina::rle_encode(contigs[(size_t)cid].seq);
                need_rle_refresh[(size_t)cid] = 0u;
            }
            tot_c_rle += c_rle[(size_t)cid].bases.size();
        }
        if (tot_c_rle == 0ULL) break;

        if (!is_r0) {
            rle_dbin_off.assign((size_t)C + 1, 0ULL);
            for (int cid = 0; cid < C; ++cid) {
                const uint64_t nb = dirty[(size_t)cid] ? ((c_rle[(size_t)cid].bases.size() >> kDbinShift) + 1ULL) : 0ULL;
                rle_dbin_off[(size_t)cid + 1] = rle_dbin_off[(size_t)cid] + nb;
            }
            rle_dirty_bins.assign((size_t)rle_dbin_off[(size_t)C], 0u);
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 8)
            for (int cid = 0; cid < C; ++cid) {
                if (!dirty[(size_t)cid]) continue;
                const auto& rdb = raw_dirty_bins[(size_t)cid];
                const uint64_t bo = rle_dbin_off[(size_t)cid];
                const uint64_t nb = rle_dbin_off[(size_t)cid + 1] - bo;
                if (contigs[(size_t)cid].is_circular || rdb.empty()) {
                    std::memset(rle_dirty_bins.data() + bo, 1, (size_t)nb);
                    continue;
                }
                const auto& runs = c_rle[(size_t)cid].runs;
                size_t bp = 0;
                for (size_t p = 0; p < runs.size(); ++p) {
                    const size_t rb = bp >> kDbinShift;
                    if (rb < rdb.size() && rdb[rb]) rle_dirty_bins[(size_t)(bo + (p >> kDbinShift))] = 1u;
                    bp += runs[p];
                }
            }
        }

        auto is_rle_col_dirty = [&](int cid, uint32_t rle_p) noexcept -> bool {
            if (is_r0) return true;
            if (!dirty[(size_t)cid]) return false;
            const uint64_t bo = rle_dbin_off[(size_t)cid];
            const uint64_t b = (uint64_t)(rle_p >> kDbinShift);
            const uint64_t nb = rle_dbin_off[(size_t)cid + 1] - bo;
            return (b < nb) && (rle_dirty_bins[(size_t)(bo + b)] != 0u);
        };

        // Round 0 uses K<=51 for high PSV specificity in repeats/centromeres; Round 1+ uses
        // K<=31 strictly on dirty and low-coverage bins to recover noisy VNTR/STR windows.
        const int round_max_k = is_r0 ? 51 : 31;
        const HpcSeedParams sp = calibrate_hpc_seed(tot_c_rle * 20ULL, emp_eps_hpc, round_max_k);
        HpcIndex cidx;
        cidx.build_from_contigs(c_rle, sp.K, sp.W, n_threads);

        uint64_t round_changed = 0, round_ins = 0, round_del = 0, round_sub = 0, round_hp = 0, round_trim = 0;
        std::vector<uint8_t> next_dirty((size_t)C, 0u);
        std::vector<std::vector<uint8_t>> next_raw_dirty_bins((size_t)C);

        // Refinement consults each read's previous unique placement. Preserve
        // the original group order: a flip can invalidate that hint and make
        // the read eligible again in subsequent groups. Reads without a valid
        // hint can be routed to all remaining groups in one placement pass.
        std::vector<int> group(C);
        std::vector<int> bounds{0};
        std::vector<size_t> tile_base((size_t)C + 1);
        uint64_t group_size = 0;
        for (int cid = 0; cid < C; ++cid) {
            const size_t len = c_rle[(size_t)cid].bases.size();
            if (cid != bounds.back() && group_size + len > group_cap) {
                bounds.push_back(cid);
                group_size = 0;
            }
            group_size += len;
            group[(size_t)cid] = (int)bounds.size() - 1;
            tile_base[(size_t)cid + 1] = tile_base[(size_t)cid]
                + (dirty[(size_t)cid] ? (len + kVoteTile - 1) / kVoteTile : 0);
        }
        bounds.push_back(C);
        std::vector<VoteMap> streams((size_t)nt);
        std::vector<uint8_t> routed(N);
        for (int g = 0; g + 1 < (int)bounds.size(); ++g) {
            const int c_start = bounds[g], c_end = bounds[g + 1];
            const int Nc = c_end - c_start;
            const size_t first = tile_base[c_start], last = tile_base[c_end];
            if (first == last) continue;
            const double aln_tol = emp_eps_hpc * 4.0 + 0.025;

            #pragma omp parallel num_threads(n_threads)
            {
                const int tid = omp_get_thread_num();
                carina::RLESeq R_fwd, R_rc;
                std::vector<HpcMin> mins;
                HitAxes chits;
                struct CCand {
                    uint64_t score_w;
                    int nh;
                    uint32_t cid;
                    uint8_t rc;
                    uint8_t is_layout;
                    size_t beg, end;
                };
                std::vector<CCand> ccands;
                std::vector<int> touched;
                std::vector<std::pair<int32_t, int32_t>> anc;
                carina_ext::AlnScratch sc;
                carina_ext::PolGotohScratch gs;

                #pragma omp for schedule(dynamic)
                for (size_t batch = 0; batch < pages.size(); ++batch) for (uint32_t rid : pages[batch]) {
                    if (routed[rid] || raw_store.meta[rid].rle_len < 200u) continue;
                    const bool hinted = !is_r0 && hint_cid[rid] < (uint32_t)C && cid_hint_valid[hint_cid[rid]];
                    if (!hinted) routed[rid] = 1u;
                    if (hinted) {
                        const int hcid = (int)hint_cid[rid];
                        if (hcid < c_start || hcid >= c_end || !dirty[(size_t)hcid]) continue;
                        if (!contigs[(size_t)hcid].is_circular) {
                            const uint32_t pad_b = 2u; // +/-8 kb RLE margin
                            const uint32_t b0 = (hint_beg[rid] >> kDbinShift);
                            const uint32_t b1 = (hint_end[rid] >> kDbinShift);
                            const uint32_t lo_b = (b0 > pad_b) ? (b0 - pad_b) : 0u;
                            const uint32_t hi_b = b1 + pad_b;
                            const uint64_t bo_d = rle_dbin_off[(size_t)hcid];
                            const uint64_t nb_d = rle_dbin_off[(size_t)hcid + 1] - bo_d;
                            bool near_dirty = false;
                            for (uint32_t b = lo_b; b <= hi_b && (uint64_t)b < nb_d; ++b) {
                                if (rle_dirty_bins[(size_t)(bo_d + b)]) { near_dirty = true; break; }
                            }
                            if (!near_dirty) continue;
                        }
                    }
                    raw_store.decode_rle(rid, R_fwd);
                    const int Lr = (int)R_fwd.bases.size();
                    cidx.extract_minimizers(R_fwd.bases, mins);

                    chits.clear();
                    for (const auto& m : mins) {
                        const auto* ke = cidx.find_span(m.key, m.hash);
                        if (!ke) continue;
                        for (uint32_t j = 0; j < ke->len; ++j) {
                            const uint64_t val = cidx.postings[(size_t)(ke->beg + j)];
                            const uint32_t cid = HpcIndex::unpack_rid(val);
                            const uint8_t rc = (m.ori != HpcIndex::unpack_ori(val)) ? 1u : 0u;
                            const int32_t cp = (int32_t)HpcIndex::unpack_pos(val);
                            const int32_t rp = rc ? (Lr - (int32_t)m.pos - sp.K) : (int32_t)m.pos;
                            chits.push_back(WeightedHit::make(cid, rc, cp, rp, ke->raw_occ));
                        }
                    }
                    chits.sort();

                    ccands.clear();
                    const uint32_t max_dg = (uint32_t)std::max(128, std::min(1000, (int)std::ceil(4.0 * emp_eps_hpc * (double)Lr) + 128));
                    for (size_t gi = 0; gi < chits.size(); ) {
                        const uint32_t hcid = chits[gi].v();
                        const uint8_t hrc = chits[gi].rc();
                        CCand top2[2]{};
                        int n_top = 0;
                        while (gi < chits.size() && chits[gi].v() == hcid && chits[gi].rc() == hrc) {
                            const auto grp = chits.gather(gi, max_dg);
                            const size_t j = grp.end;
                            if (grp.count >= 3) {
                                CCand cc{grp.sum, (int)grp.count, hcid, hrc, 0u, gi, j};
                                auto better = [](const CCand& x, const CCand& y) noexcept {
                                    return (x.score_w != y.score_w) ? (x.score_w > y.score_w) : (x.nh > y.nh);
                                };
                                if (n_top == 0) { top2[0] = cc; n_top = 1; }
                                else if (better(cc, top2[0])) { top2[1] = top2[0]; top2[0] = cc; n_top = 2; }
                                else if (n_top == 1 || better(cc, top2[1])) { top2[1] = cc; n_top = 2; }
                            }
                            gi = j;
                        }
                        for (int ti = 0; ti < n_top; ++ti) ccands.push_back(top2[ti]);
                    }

                    // Tag candidates matching Round-0 layout anchors (and add direct window if absent).
                    const bool use_lay = (is_r0 && has_layouts && anc_off[rid + 1u] > anc_off[rid]);
                    if (use_lay) {
                        for (size_t ak = anc_off[rid]; ak < anc_off[rid + 1u]; ++ak) {
                            const auto& la = anc_list[ak];
                            bool found = false;
                            for (auto& cc : ccands) {
                                if (cc.cid == la.cid && cc.rc == la.rc) {
                                    cc.is_layout = 1u;
                                    found = true;
                                }
                            }
                            if (!found && (int)la.cid < C) {
                                ccands.push_back({WeightedHit::kWeightScale, 0, la.cid, la.rc, 1u, ak, ak});
                            }
                        }
                    }
                    if (ccands.empty()) continue;

                    std::sort(ccands.begin(), ccands.end(), [](const CCand& a, const CCand& b) {
                        if (a.is_layout != b.is_layout) return a.is_layout > b.is_layout;
                        if (a.score_w != b.score_w) return a.score_w > b.score_w;
                        if (a.nh != b.nh) return a.nh > b.nh;
                        if (a.cid != b.cid) return a.cid < b.cid;
                        if (a.rc != b.rc) return a.rc < b.rc;
                        return a.beg < b.beg;
                    });

                    const size_t top_k = std::min<size_t>(8, ccands.size());
                    // A candidate hitting a dirty column triggers scoring of
                    // every alternative, but votes only in the groups touched.
                    touched.clear();
                    for (size_t k = 0; k < top_k; ++k) {
                        const auto& cc = ccands[k];
                        const int target = group[cc.cid];
                        if (target < g || (hinted && target != g) || !dirty[cc.cid]) continue;
                        const bool hit = is_r0 || chits.any(cc.beg, cc.end, [&](int32_t p) {
                            return is_rle_col_dirty((int)cc.cid, (uint32_t)p);
                        });
                        if (hit) touched.push_back(target);
                    }
                    if (touched.empty()) continue;

                    struct ScoredAln { double ll; int32_t n_match; int k; carina_ext::FastAln aln; };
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
                        int use_k = sp.K;
                        if (cc.nh > 0) {
                            chits.expand(cc.beg, cc.end, anc);
                        } else if (cc.is_layout) {
                            // LayoutRead coordinates passed to polish_contigs are strictly RLE/HPC
                            // token offsets on the contig (0 <= c_beg <= c_end; rotated circular contigs clamp c_end to Lc below).
                            const auto& la = anc_list[cc.beg];
                            const int64_t Lc64 = (int64_t)c_rle[(size_t)cc.cid].bases.size();
                            const int64_t pad = (int64_t)std::max(2000, Lr / 4);
                            const int64_t cb = std::max<int64_t>(0, std::min<int64_t>((int64_t)la.c_beg, Lc64));
                            const int64_t ce = std::max<int64_t>(cb, std::min<int64_t>((int64_t)la.c_end, Lc64));
                            const int64_t wb = std::max<int64_t>(0, cb - pad);
                            const int64_t we = std::min<int64_t>(Lc64, ce + pad);
                            collect_local_window_anchors(c_rle[(size_t)cc.cid].bases, wb, we, RR.bases, anc);
                            use_k = 19;
                        }
                        if (anc.size() < 2) continue;
                        carina_ext::FastAln aln;
                        if (!carina_ext::pol_align_rle_pair(c_rle[(size_t)cc.cid], RR, anc, use_k, 300, aln_tol, aln, sc, gs)) continue;

                        double ll = score_aln_ll(c_rle[(size_t)cc.cid], RR, aln);
                        if (contig_hap && r_thap != 0u && cc.cid < contig_hap->size()) {
                            const uint8_t ch = (*contig_hap)[cc.cid];
                            if (ch == 1u || ch == 2u) ll += (ch == r_thap) ? 8.0 : -8.0;
                        }
                        if (aln.n_match > max_match) max_match = aln.n_match;
                        salns.push_back({ll, aln.n_match, (int)k, std::move(aln)});
                    }
                    if (salns.empty()) continue;

                    double max_ll = -1e300;
                    for (auto& sa : salns) {
                        sa.ll += 0.02 * (double)(sa.n_match - max_match);
                        if (sa.ll > max_ll) max_ll = sa.ll;
                    }
                    double sum_exp = 0.0;
                    for (const auto& sa : salns) {
                        const double d = sa.ll - max_ll;
                        if (d > -30.0) sum_exp += std::exp(d);
                    }
                    if (sum_exp <= 0.0) continue;

                    if (is_r0) {
                        for (const auto& sa : salns) {
                            const double d_h = sa.ll - max_ll;
                            if (d_h > -30.0 && std::exp(d_h) * 10.0 >= sum_exp * 9.0) {
                                hint_cid[rid] = ccands[(size_t)sa.k].cid;
                                hint_beg[rid] = (uint32_t)std::max(0, sa.aln.u_beg);
                                hint_end[rid] = (uint32_t)std::max(0, sa.aln.u_end);
                            }
                        }
                    }
                    for (const auto& sa : salns) {
                        const auto& cc = ccands[(size_t)sa.k];
                        if (!dirty[cc.cid] || std::find(touched.begin(), touched.end(), group[cc.cid]) == touched.end()) continue;
                        const double d = sa.ll - max_ll;
                        const double resp = d > -30.0 ? std::exp(d) / sum_exp : 0.0;
                        const uint8_t wq = (uint8_t)std::max(0, std::min((int)std::llround(resp * (double)kWUnit), (int)kWUnit));
                        if (wq == 0 && (!is_r0 || contigs[cc.cid].is_circular)) continue;
                        const uint8_t neg = (cc.rc != 0) ^ raw_store.is_flipped(rid);
                        route_votes(streams[(size_t)tid], tile_base[cc.cid], c_rle[cc.cid],
                                    cc.rc ? R_rc : R_fwd, sa.aln, neg, wq, kMaxInsRle);
                    }
                }
            }

            // Once the last nonempty group has placed its reads, neither the
            // read pages nor the index is consulted by the vote sweeps.
            if (last == tile_base.back()) {
                cidx.clear();
                raw_store.release_page_cache();
            }
            // Each owner calls the same per-column rule, with local draft and
            // raw coordinates. Rejoin edit positions in sequence order below.
            struct Piece {
                std::string bases;
                std::vector<size_t> edits, low_cov;
                size_t first_out = SIZE_MAX, last_out = 0;
                uint64_t changed = 0, n_cov_ge4 = 0;
            };
            std::vector<Piece> pieces(last - first);
            std::vector<VoteSweep> sweeps((size_t)nt);
            struct Tile { int cid; size_t start, stop; };
            auto sweep_tile = [&](size_t tile, VoteSweep& sweep) {
                const int cid = (int)(std::upper_bound(tile_base.begin(), tile_base.end(), tile) - tile_base.begin()) - 1;
                const auto& CR = c_rle[(size_t)cid];
                const size_t start = (tile - tile_base[cid]) * kVoteTile, stop = std::min(CR.bases.size(), start + kVoteTile);
                sweep.reset(stop - start, is_r0 && !contigs[(size_t)cid].is_circular);
                for (const auto& stream : streams) {
                    const auto it = stream.find(tile);
                    if (it != stream.end()) sweep.merge(it->second, CR, start);
                }
                sweep.sweep(CR, start);
                std::sort(sweep.long_runs.begin(), sweep.long_runs.end(), [](const LongRunObs& a, const LongRunObs& b) {
                    if (a.pos_key != b.pos_key) return a.pos_key < b.pos_key;
                    if (a.rl != b.rl) return a.rl < b.rl;
                    if (a.pneg != b.pneg) return a.pneg < b.pneg;
                    return a.wq < b.wq;
                });
                return Tile{cid, start, stop};
            };
            // The run lengths that reads show in one column, sorted; `lr` walks along the list of long ones.
            auto observed_runs = [](const VoteSweep& sweep, size_t start, size_t p, size_t& lr, std::vector<RunObservation>& o) {
                o.clear();
                const auto& v = sweep.votes[p - start];
                for (int r = 0; r < 10; ++r) if (v.rhp[r] > 0u || v.rhn[r] > 0u) o.push_back({r + 1, {v.rhp[r], v.rhn[r]}});
                if (v.rhp[10] == 0u && v.rhn[10] == 0u) return;
                const auto& longer = sweep.long_runs;
                while (lr < longer.size() && longer[lr].pos_key < p) ++lr;
                for (; lr < longer.size() && longer[lr].pos_key == p; ++lr) {
                    if (o.empty() || o.back().len != (int32_t)longer[lr].rl) o.push_back({(int32_t)longer[lr].rl, {0u, 0u}});
                    o.back().w[longer[lr].pneg] += longer[lr].wq;
                }
            };
            if (is_r0) {
                static_assert(kVoteTile == RunLengthModel::kBlock);
                run_lengths.learn(last - first, [&](uint64_t block, const auto& wanted, const auto& visit) {
                    auto& sweep = sweeps[(size_t)omp_get_thread_num()];
                    const auto [cid, start, stop] = sweep_tile(first + (size_t)block, sweep);
                    const auto& CR = c_rle[(size_t)cid];
                    size_t lr = 0;
                    std::vector<RunObservation> o;
                    for (size_t p = start; p < stop; ++p) {
                        const uint64_t i = block * kVoteTile + (p - start);
                        if (!wanted(i)) continue;
                        observed_runs(sweep, start, p, lr, o);
                        if (!o.empty()) visit(i, carina::base2code(CR.bases[p]), o, (int)CR.runs[p]);
                    }
                }, n_threads);
            }

            #pragma omp parallel for num_threads(n_threads) reduction(+:round_ins,round_del,round_sub,round_hp) schedule(dynamic)
            for (size_t tile = first; tile < last; ++tile) {
                auto& sweep = sweeps[(size_t)omp_get_thread_num()];
                const auto [cid, start, stop] = sweep_tile(tile, sweep);
                const auto& CR = c_rle[(size_t)cid];
                const bool have_cov = is_r0 && !contigs[(size_t)cid].is_circular;
                const auto& votes = sweep.votes;
                const auto& raw_cov = sweep.raw_cov;
                auto& all_ins = sweep.ins.obs;
                auto& all_ins_b = sweep.ins.bases;
                auto& all_ins_r = sweep.ins.runs;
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
                auto& part = pieces[tile - first];
                auto& pol = part.bases;
                pol.reserve(stop - start);
                auto& chg = part.changed;
                auto& edit_raw_pos = part.edits;
                auto& low_cov_pos = part.low_cov;
                auto& first_out = part.first_out;
                auto& last_out = part.last_out;
                auto& n_cov_ge4 = part.n_cov_ge4;
                size_t ins_ptr = 0, lr_ptr = 0;
                std::vector<RunObservation> r_obs;

                auto same_al = [&](const InsObs& x, const InsObs& y) noexcept -> bool {
                    return x.len == y.len &&
                           std::memcmp(all_ins_b.data() + x.tok_off, all_ins_b.data() + y.tok_off, x.len) == 0;
                };

                for (size_t p = start; p < stop; ++p) {
                    const size_t pol_before = pol.size();
                    const uint8_t rcv = have_cov ? raw_cov[(size_t)((p - start) >> kCovShift)] : 0u;
                    if (rcv >= 4u) ++n_cov_ge4;
                    else if (is_r0 && have_cov && (p & ((1u << kCovShift) - 1u)) == 0u) low_cov_pos.push_back(pol_before);
                    if (!is_r0 && !is_rle_col_dirty(cid, (uint32_t)p)) {
                        pol.append(CR.runs[p], CR.bases[p]);
                        continue;
                    }
                    const uint64_t pkey = p;
                    const auto& v = votes[p - start];
                    const uint8_t cur_b = carina::base2code(CR.bases[p]);
                    const uint32_t btot_p = (uint32_t)v.bp[0] + v.bp[1] + v.bp[2] + v.bp[3];
                    const uint32_t btot_n = (uint32_t)v.bn[0] + v.bn[1] + v.bn[2] + v.bn[3];
                    const uint32_t btot = btot_p + btot_n;
                    const uint32_t tot_p = btot_p + v.del_p;
                    const uint32_t tot_n = btot_n + v.del_n;
                    const uint32_t del_tot = (uint32_t)v.del_p + v.del_n;
                    const uint32_t tot = btot + del_tot;

                    while (ins_ptr < all_ins.size() && all_ins[ins_ptr].pos_key < pkey) ++ins_ptr;
                    size_t ins_end = ins_ptr;
                    while (ins_end < all_ins.size() && all_ins[ins_end].pos_key == pkey) ++ins_end;
                    if (ins_end > ins_ptr && tot >= 3u * kWUnit) {
                        size_t best_gb = ins_ptr, best_ge = ins_ptr;
                        uint32_t best_w = 0, best_wp = 0, best_wn = 0;
                        uint32_t ins_tot = 0, ins_wp = 0, ins_wn = 0;
                        struct InsGrp { uint16_t len; uint32_t w; size_t gb, ge; };
                        std::vector<InsGrp> igrps;
                        for (size_t gb = ins_ptr; gb < ins_end; ) {
                            size_t ge = gb + 1;
                            while (ge < ins_end && same_al(all_ins[gb], all_ins[ge])) ++ge;
                            uint32_t wp = 0, wn = 0;
                            for (size_t q = gb; q < ge; ++q) {
                                if (all_ins[q].pneg) wn += all_ins[q].wq; else wp += all_ins[q].wq;
                            }
                            const uint32_t gw = wp + wn;
                            ins_tot += gw; ins_wp += wp; ins_wn += wn;
                            igrps.push_back({all_ins[gb].len, gw, gb, ge});
                            if (gw > best_w) { best_w = gw; best_wp = wp; best_wn = wn; best_gb = gb; best_ge = ge; }
                            gb = ge;
                        }
                        bool emit_ins = (best_w * 2u > tot && strand_ok(best_wp, best_wn, tot_p, tot_n));
                        // Clustered variable-length STR insertion fallback: when strict majority
                        // of reads carry an insertion (e.g. 50/52/54-bp (CT)_n) but no single
                        // exact allele clears 50%, select the weighted median-length allele
                        // (tie-breaking by exact-sequence support, then lexicographically).
                        if (!emit_ins && igrps.size() >= 2 && ins_tot * 2u > tot && strand_ok(ins_wp, ins_wn, tot_p, tot_n)) {
                            std::sort(igrps.begin(), igrps.end(), [&](const InsGrp& a, const InsGrp& b) {
                                if (a.len != b.len) return a.len < b.len;
                                if (a.w != b.w) return a.w > b.w;
                                return std::memcmp(all_ins_b.data() + all_ins[a.gb].tok_off,
                                                   all_ins_b.data() + all_ins[b.gb].tok_off, a.len) < 0;
                            });
                            uint32_t acc = 0;
                            const uint32_t half = (ins_tot + 1u) / 2u;
                            uint16_t med_len = igrps.back().len;
                            for (const auto& g : igrps) {
                                acc += g.w;
                                if (acc >= half) { med_len = g.len; break; }
                            }
                            // First group with len == med_len has highest support & lowest lex order.
                            for (const auto& g : igrps) {
                                if (g.len == med_len) { best_gb = g.gb; best_ge = g.ge; emit_ins = true; break; }
                            }
                        }
                        if (emit_ins) {
                            const uint16_t ilen = all_ins[best_gb].len;
                            const uint64_t ref_off = all_ins[best_gb].tok_off;
                            edit_raw_pos.push_back(pol_before);
                            for (uint16_t k = 0; k < ilen; ++k) {
                                r_obs.clear();
                                for (size_t q = best_gb; q < best_ge; ++q) {
                                    r_obs.push_back({std::max<int32_t>(1, all_ins_r[all_ins[q].tok_off + k]), {0u, 0u}});
                                    r_obs.back().w[all_ins[q].pneg] = all_ins[q].wq;
                                }
                                std::sort(r_obs.begin(), r_obs.end(), [](const RunObservation& x, const RunObservation& y) { return x.len < y.len; });
                                const int rl_k = run_lengths.call(all_ins_b[ref_off + k], r_obs, 0);
                                pol.append((size_t)rl_k, carina::code2base(all_ins_b[ref_off + k]));
                                chg += (uint64_t)rl_k;
                                round_ins += (uint64_t)rl_k;
                            }
                        }
                    }
                    ins_ptr = ins_end;

                    if (tot >= 3u * kWUnit && del_tot * 2u > tot && strand_ok(v.del_p, v.del_n, tot_p, tot_n)) {
                        edit_raw_pos.push_back(pol_before);
                        chg += CR.runs[p];
                        round_del += CR.runs[p];
                        if (rcv >= 2u && pol.size() > pol_before) {
                            if (first_out == SIZE_MAX) first_out = pol_before;
                            last_out = pol.size();
                        }
                        continue;
                    }

                    uint8_t call_b = cur_b;
                    if (btot >= 4u * kWUnit) {
                        uint8_t best_a = cur_b;
                        uint32_t best_c = (uint32_t)v.bp[cur_b] + v.bn[cur_b];
                        const uint32_t cur_c = best_c;
                        for (uint8_t a = 0; a < 4u; ++a) {
                            const uint32_t ca = (uint32_t)v.bp[a] + v.bn[a];
                            if (ca > best_c) { best_c = ca; best_a = a; }
                        }
                        if (best_a != cur_b && best_c * 3u >= 2u * btot && cur_c * 4u <= btot &&
                            strand_ok(v.bp[best_a], v.bn[best_a], btot_p, btot_n)) {
                            edit_raw_pos.push_back(pol_before);
                            call_b = best_a;
                            ++chg;
                            ++round_sub;
                        }
                    }

                    uint16_t call_run = CR.runs[p];
                    if (call_b == cur_b) {
                        observed_runs(sweep, start, p, lr_ptr, r_obs);
                        if (!r_obs.empty()) {
                            const int len = run_lengths.call(cur_b, r_obs, (int)call_run), by = std::abs(len - (int)call_run);
                            if (is_r0 && by >= 2) edit_raw_pos.push_back(pol_before);
                            chg += (uint64_t)by;
                            round_hp += (uint64_t)by;
                            call_run = (uint16_t)len;
                        }
                    }
                    pol.append(call_run, carina::code2base(call_b));
                    if (rcv >= 2u) {
                        if (first_out == SIZE_MAX) first_out = pol_before;
                        last_out = pol.size();
                    }
                }
            }

            #pragma omp parallel for num_threads(n_threads) schedule(static)
            for (int t = 0; t < nt; ++t) {
                auto& stream = streams[(size_t)t];
                for (size_t tile = first; tile < last; ++tile) stream.erase(tile);
            }

            #pragma omp parallel for num_threads(n_threads) reduction(+:round_changed,round_trim) schedule(dynamic)
            for (int i = 0; i < Nc; ++i) {
                const int cid = c_start + i;
                if (!dirty[(size_t)cid]) continue;
                std::vector<size_t> edit_raw_pos, low_cov_pos;
                uint64_t chg = 0, n_cov_ge4 = 0;
                size_t first_out = SIZE_MAX, last_out = 0;
                const bool have_cov = is_r0 && !contigs[(size_t)cid].is_circular;
                size_t size = 0;
                for (size_t t = tile_base[cid]; t < tile_base[cid + 1]; ++t) {
                    const auto& part = pieces[t - first];
                    const size_t offset = size;
                    size += part.bases.size();
                    for (size_t p : part.edits) edit_raw_pos.push_back(offset + p);
                    for (size_t p : part.low_cov) low_cov_pos.push_back(offset + p);
                    if (part.first_out != SIZE_MAX) {
                        if (first_out == SIZE_MAX) first_out = offset + part.first_out;
                        last_out = offset + part.last_out;
                    }
                    chg += part.changed;
                    n_cov_ge4 += part.n_cov_ge4;
                }

                bool did_trim = false;
                size_t trim_shift = 0;
                if (is_r0 && have_cov && n_cov_ge4 >= 100ULL &&
                    first_out < last_out && last_out - first_out >= 250 &&
                    (first_out > 0 || last_out < size)) {
                    round_trim += (uint64_t)(size - (last_out - first_out));
                    size = last_out - first_out;
                    trim_shift = first_out;
                    did_trim = true;
                }
                if (is_r0 && !low_cov_pos.empty() && chg == 0ULL && !did_trim && size > 0 && !contigs[(size_t)cid].is_circular) {
                    const size_t cur_len = size;
                    const int nbins = (int)((cur_len >> kDbinShift) + 1ULL);
                    auto& rdb = next_raw_dirty_bins[(size_t)cid];
                    rdb.assign((size_t)nbins, 0u);
                    for (size_t lp : low_cov_pos) {
                        if (did_trim) {
                            if (lp < trim_shift || lp - trim_shift >= cur_len) continue;
                            lp -= trim_shift;
                        } else if (lp >= cur_len) continue;
                        const int b = (int)(lp >> kDbinShift);
                        const int lo = std::max(0, b - 1);
                        const int hi = std::min(nbins - 1, b + 1);
                        for (int q = lo; q <= hi; ++q) rdb[(size_t)q] = 1u;
                    }
                    next_dirty[(size_t)cid] = 1u;
                }
                if ((chg > 0ULL || did_trim) && size > 0) {
                    // The unchanged draft already owns its storage. Only join
                    // edited pieces, writing the retained interval exactly once.
                    auto& pol = contigs[(size_t)cid].seq;
                    pol.clear();
                    if (pol.capacity() < size) {
                        std::string().swap(pol);
                        pol.reserve(size);
                    }
                    size_t pos = 0;
                    for (size_t t = tile_base[cid]; t < tile_base[cid + 1]; ++t) {
                        const auto& bases = pieces[t - first].bases;
                        const size_t lo = std::max(pos, trim_shift);
                        const size_t hi = std::min(pos + bases.size(), trim_shift + size);
                        if (lo < hi) pol.append(bases, lo - pos, hi - lo);
                        pos += bases.size();
                    }
                    bool flipped = false;
                    if (!contigs[(size_t)cid].is_circular) {
                        std::string rc = carina::revcomp(pol);
                        flipped = rc < pol;
                        if (flipped) pol.swap(rc);
                    }
                    if (flipped && contig_flipped) (*contig_flipped)[(size_t)cid] ^= 1u;
                    if (flipped || did_trim) cid_hint_valid[(size_t)cid] = 0u;
                    const size_t new_len = pol.size();
                    round_changed += chg;
                    if (chg > 0ULL) {
                        need_rle_refresh[(size_t)cid] = 1u;
                        if (contigs[(size_t)cid].is_circular) {
                            next_dirty[(size_t)cid] = 1u;
                        } else if (new_len > 0) {
                            const int nbins = (int)((new_len >> kDbinShift) + 1ULL);
                            auto& rdb = next_raw_dirty_bins[(size_t)cid];
                            rdb.assign((size_t)nbins, 0u);
                            bool any_in = false;
                            for (size_t ep : edit_raw_pos) {
                                if (did_trim) {
                                    if (ep < trim_shift || ep - trim_shift >= new_len) continue;
                                    ep -= trim_shift;
                                } else if (ep >= new_len) {
                                    ep = new_len - 1;
                                }
                                if (flipped) ep = new_len - 1 - ep;
                                const int b = (int)(ep >> kDbinShift);
                                const int lo = std::max(0, b - kDbinPad);
                                const int hi = std::min(nbins - 1, b + kDbinPad);
                                for (int q = lo; q <= hi; ++q) rdb[(size_t)q] = 1u;
                                any_in = true;
                            }
                            if (is_r0) {
                                for (size_t lp : low_cov_pos) {
                                    if (did_trim) {
                                        if (lp < trim_shift || lp - trim_shift >= new_len) continue;
                                        lp -= trim_shift;
                                    } else if (lp >= new_len) continue;
                                    if (flipped) lp = new_len - 1 - lp;
                                    const int b = (int)(lp >> kDbinShift);
                                    const int lo = std::max(0, b - 1);
                                    const int hi = std::min(nbins - 1, b + 1);
                                    for (int q = lo; q <= hi; ++q) rdb[(size_t)q] = 1u;
                                    any_in = true;
                                }
                            }
                            if (any_in) next_dirty[(size_t)cid] = 1u;
                            else { rdb.clear(); rdb.shrink_to_fit(); }
                        }
                    } else if (did_trim) {
                        need_rle_refresh[(size_t)cid] = 1u;
                        if (is_r0 && !low_cov_pos.empty() && !contigs[(size_t)cid].is_circular && new_len > 0) {
                            const int nbins = (int)((new_len >> kDbinShift) + 1ULL);
                            auto& rdb = next_raw_dirty_bins[(size_t)cid];
                            rdb.assign((size_t)nbins, 0u);
                            bool any_l = false;
                            for (size_t lp : low_cov_pos) {
                                if (lp < trim_shift || lp - trim_shift >= new_len) continue;
                                lp -= trim_shift;
                                if (flipped) lp = new_len - 1 - lp;
                                const int b = (int)(lp >> kDbinShift);
                                for (int q = std::max(0, b - 1); q <= std::min(nbins - 1, b + 1); ++q) rdb[(size_t)q] = 1u;
                                any_l = true;
                            }
                            if (any_l) next_dirty[(size_t)cid] = 1u;
                        }
                    }
                }
            }
        }

        grand_changed += round_changed;
        grand_ins += round_ins;
        grand_del += round_del;
        grand_sub += round_sub;
        grand_hp += round_hp;
        grand_trim += round_trim;
        const double dtr = std::chrono::duration<double>(std::chrono::steady_clock::now() - tr0).count();
        std::cerr << "[CARINA-EXT-POL] Round " << (round + 1) << "/" << kMaxRounds
                  << " in " << std::fixed << std::setprecision(2) << dtr
                  << "s (K=" << sp.K << " W=" << sp.W << " keys=" << cidx.total_kept_keys
                  << ") | round_changed=" << round_changed
                  << " (ins=" << round_ins << " del=" << round_del
                  << " sub=" << round_sub << " hp=" << round_hp << ")\n";
        if (round_changed == 0ULL || (round >= 1 && round_changed * 200000ULL < tot_c_rle)) break;
        dirty.swap(next_dirty);
        raw_dirty_bins.swap(next_raw_dirty_bins);
    }

    std::vector<carina::RLESeq>().swap(c_rle);
    std::vector<std::vector<uint8_t>>().swap(raw_dirty_bins);
    std::vector<size_t>().swap(anc_off);
    std::vector<ReadLayoutAnchor>().swap(anc_list);

    std::vector<uint32_t>().swap(hint_cid);
    std::vector<uint32_t>().swap(hint_beg);
    std::vector<uint32_t>().swap(hint_end);
    std::vector<uint8_t>().swap(cid_hint_valid);
    uint64_t assembled_bp = 0;
    for (const auto& c : contigs) assembled_bp += c.seq.size();
    settle_on_likeliest_reads(contigs, raw_store, contig_hap, count_read_kmers(raw_store, assembled_bp, emp_eps_hpc, n_threads), emp_eps_hpc, n_threads, contig_flipped);

    const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all0).count();
    std::cerr << "[CARINA-EXT-POL] Chunked strand-concordant polish in " << std::fixed << std::setprecision(2)
              << dt << "s | bases_changed=" << grand_changed
              << " (ins=" << grand_ins << " del=" << grand_del
              << " sub=" << grand_sub << " hp=" << grand_hp << ") | trim_bp=" << grand_trim << "\n";
    for (size_t cid = 0; cid < contigs.size(); ++cid) {
        auto& c = contigs[cid];
        if (c.is_circular && !c.seq.empty()) {
            bool cflip = false;
            c.seq = carina::canonicalize_contig(c.seq, true, &cflip);
            if (cflip && contig_flipped) (*contig_flipped)[cid] ^= 1u;
        }
    }
    return grand_changed;
}

} // namespace detail

static inline uint64_t polish_contigs(
    std::vector<carina::ContigOut>& contigs,
    const carina_ext::PackedReadStore& raw_store,
    int n_threads,
    double emp_eps_hpc = 0.002,
    const std::vector<uint8_t>* contig_hap = nullptr,
    const std::vector<ContigLayout>* layouts = nullptr,
    const OvlGraph* ovl = nullptr,
    uint64_t max_group_rle = 0ULL,
    std::vector<uint8_t>* contig_flipped = nullptr
) {
    return detail::polish_contigs_impl(contigs, raw_store, n_threads, emp_eps_hpc, contig_hap, layouts, ovl, max_group_rle, contig_flipped);
}

static inline uint64_t polish_contigs(
    std::vector<ContigRecord>& contigs,
    const carina_ext::PackedReadStore& raw_store,
    int n_threads,
    double emp_eps_hpc = 0.002,
    const std::vector<uint8_t>* contig_hap = nullptr,
    const std::vector<ContigLayout>* layouts = nullptr,
    const OvlGraph* ovl = nullptr,
    uint64_t max_group_rle = 0ULL,
    std::vector<uint8_t>* contig_flipped = nullptr
) {
    return detail::polish_contigs_impl(contigs, raw_store, n_threads, emp_eps_hpc, contig_hap, layouts, ovl, max_group_rle, contig_flipped);
}

} // namespace carina::v10
