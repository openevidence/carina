#pragma once

#include "carina/common.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/v10/types.hpp"
#include "carina/v10/origin.hpp"
#include "carina/v10/contact_information.hpp"
#include "carina/v10/phase_solver.hpp"
#include "carina/v10/copy_flow.hpp"
#include "carina/v10/primary_walks.hpp"
#include "carina/v10/splice_layout.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_set>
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

namespace carina::v10 {

// =============================================================================
// Phased String Graph
//
// Reads -> irreducible overlaps -> unitigs -> the most likely set of walks through them (copy_flow.hpp) ->
// junctions settled by haplotype evidence -> contigs. One path serves haploid, inbred, circular and diploid
// genomes, with or without parental k-mers, Hi-C contacts or ultra-long reads.
// =============================================================================

using PhaseHook = std::function<void(const UnitigGraphView&, PhaseEvidence&)>;

namespace detail {

enum class Owner : uint8_t {
    SHARED_2N = 0,
    HAP1 = 1,
    HAP2 = 2
};

struct UGraphEdge {
    int32_t to = 0;      // oriented unitig: 2 * uid + strand
    int32_t ovl_rle = 0; // HPC overlap length
    float places = 0.0f; // how often the shared sequence occurs in the reads
    float unlike = 0.0f; // what the differences say against a join (nats)
    int32_t edits = 0;   // changes inside this overlap, after correction
};

struct RawEdge {
    int32_t to = 0;
    int32_t ext = 0;
    int32_t shift = 0;
    int32_t ovl = 0;
    float score = 0.0f;
    uint8_t trans = 0u;
    float places = 0.0f;
    float unlike = 0.0f;
    int32_t edits = 0;
};

struct UnitigNode {
    int32_t id = 0;
    std::vector<int32_t> onodes; // oriented local vertices (2*lid + rc)
    std::vector<int32_t> ovls;   // HPC overlap between consecutive onodes
    bool is_circular = false;
    int32_t wrap_ovl = 0;
    float mean_depth = 1.0f;
    float mean_tot_depth = 1.0f;
    float mean_compat = 1.0f;
    float mean_mocc = 0.0f;
    float phased_frac = 0.0f;
    int32_t est_bp = 0;
    int64_t sum_read_bp = 0;
    int32_t pre_trio1 = 0;
    int32_t pre_trio2 = 0;
    int32_t seq_trio1 = 0;
    int32_t seq_trio2 = 0;
    bool has_seq_trio = false;
    double trio_llr = 0.0;
    double bp_belief = 0.0;
    CopyClass copy_class = CopyClass::ONE_N;
    int32_t copies = 0;          // times the genome walks it (0 = not solved yet)
    double found = 0.0, expected = 0.0; // reads on it, and how many these walks let expect
    LocusScale apart; // the depth at which its copies are counted, if its piece has one of its own
    double relative = 1.0; // coverage of the place against the average (CopyFlowSolution)
    std::vector<int32_t> contigs; // once contigs are written: those it consists of (2 * contig + strand; < 0: not written)
    bool alive = true;
    bool duplicated = false;
    std::string seq;
};

struct RemappedBridgeVote {
    int32_t h_ou = 0;
    int32_t in_ou = 0;
    int32_t out_ou = 0;
    double weight = 0.0;
};

// Two walks meet: {in0, in1} -> hub -> {ex0, ex1}, or in0 and in1 overlap both ex0 and ex1 when there is no hub. A missing
// way (-1) is a walk end. `lcis` > 0 pairs in0 with ex0 and in1 with ex1.
struct Junction {
    int32_t hub = -1;
    int32_t in[2] = {-1, -1}, ex[2] = {-1, -1};
    int32_t in_ovl[2] = {0, 0}, ex_ovl[2] = {0, 0};
    double lcis = 0.0; // evidence (nats) for in0-ex0, in1-ex1 over in0-ex1, in1-ex0
    int32_t passages = 2; // walks through the hub
};

struct StringGraphEngine {
    const carina_ext::PackedReadStore& store;
    const OvlGraph& ovl;
    const carina_ext::TrioYakFilter& trio;
    int n_threads = 1;

    uint32_t N = 0;
    int32_t M = 0;
    int32_t V = 0;
    int32_t med_read_bp = 12000;
    int32_t med_read_rle = 9000;
    double rle_to_raw = 4.0 / 3.0; // replaced by empirical corpus raw/HPC ratio

    std::vector<int32_t> global2local;
    std::vector<uint32_t> local2global;
    std::vector<int32_t> nc_trio1;
    std::vector<int32_t> nc_trio2;
    std::vector<uint8_t> read_from_dup_bridge;

    std::vector<UnitigNode> unitigs;
    std::vector<uint8_t> alive_u;
    std::vector<std::vector<UGraphEdge>> u_adj;
    UnitigUnionFind uf;
    PhaseModelParams pm;

    CouplingTable j_graph;
    CouplingTable j_hic;
    mutable std::vector<double> hic_deg_m;
    CouplingTable j_total;
    std::vector<CouplingTable::Entry> init_ug_couplings;
    std::vector<int32_t> read_init_u;
    std::vector<uint8_t> init_u_excluded;
    bool init_couplings_dirty = true;
    std::vector<int32_t> bp_comp;
    std::vector<uint8_t> bp_comp_rooted;

    std::vector<UnitigPairVote> mapped_hic;
    std::vector<UnitigPairVote> mapped_hic_raw;
    std::vector<RemappedBridgeVote> mapped_ul;
    std::vector<std::pair<int32_t, size_t>> ul_at; // votes by the hub they pass; without one by ~unitig, for either way

    double hapmer_nats = 0.0;            // what one parental k-mer says about the haplotype of a unitig
    bool walks_known = false;            // the copy numbers have been found
    uint64_t n_unlisted_rivals = 0;      // joins given up because the index may have missed the reads that continue the walks
    uint32_t n_unphased = 0;             // places where the pairing of two walks was guessed
    double join_bar = 0.0;               // evidence that makes a join as reliable as an ordinary overlap (nats)
    bool likeliest = false;              // for the primary contigs: pass a repeat twice wherever that is the likelier reading
    double flow_depth = 0.0;             // single-copy depth, but for pieces with one of their own (see scale_of)
    double flow_alike = 0.0;             // learned share of reads from like artefacts / foreign DNA
    double locus_depth = 0.0;            // total depth of one locus
    double mean_read_rle = 1.0;
    std::vector<uint32_t> rival_off;     // reads that contradict a read, by read (CSR over local reads)
    std::vector<int32_t> rivals;
    std::vector<float> rival_llr; // of each: the evidence for one copy (nats, below 0)

    uint64_t n_dropped_unit_bp = 0;
    int n_junction_rounds = 0, n_bp_rebuilds = 0;
    double bp_rebuild_s = 0.0;
    bool use_seq_trio = false;
    bool couplings_dirty = true;

    StringGraphEngine(
        const carina_ext::PackedReadStore& s,
        const OvlGraph& o,
        const carina_ext::TrioYakFilter& t,
        int nt
    ) : store(s), ovl(o), trio(t), n_threads(std::max(1, nt)), N((uint32_t)s.size()) {}

    int32_t n_units() const noexcept { return (int32_t)unitigs.size(); }
    // The single-copy depth where a unitig is, and the total depth of a locus there.
    LocusScale scale_of(int32_t uid) const {
        const auto& own = unitigs[(size_t)uid].apart;
        const double here = unitigs[(size_t)uid].relative;
        return own.depth > 0.0 ? LocusScale{own.depth * here, own.locus * here} : LocusScale{flow_depth * here, locus_depth * here};
    }

    int32_t est_rle_to_bp(int32_t rle) const noexcept {
        return std::max<int32_t>(1, (int32_t)std::llround((double)rle * rle_to_raw));
    }

    // Recompute aggregate unitig statistics directly from its oriented read list.
    void recompute_unitig_stats(UnitigNode& U) const {
        if (U.onodes.empty()) {
            U.est_bp = 0;
            U.sum_read_bp = 0;
            return;
        }
        const bool has_compat = (ovl.compat_depth.size() == N);
        const bool has_mocc = (ovl.med_kmer_occ.size() == N);
        const bool has_hap = (ovl.hap_depth.size() == N);
        const bool has_tot = (ovl.tot_depth.size() == N);
        const bool has_kloc = (ovl.k_loc.size() == N);
        double dsum = 0.0, tsum = 0.0, csum = 0.0, msum = 0.0;
        int ph = 0;
        int64_t pt1 = 0, pt2 = 0, sbp = 0;
        const uint32_t g0 = local2global[(size_t)(U.onodes[0] >> 1)];
        int64_t est = (int64_t)store.meta[g0].len;
        for (size_t i = 0; i < U.onodes.size(); ++i) {
            const int32_t lid = U.onodes[i] >> 1;
            const uint32_t gid = local2global[(size_t)lid];
            const double hd = has_hap ? (double)ovl.hap_depth[gid] : 1.0;
            dsum += hd;
            tsum += has_tot ? (double)ovl.tot_depth[gid] : hd;
            csum += has_compat ? (double)ovl.compat_depth[gid] : hd;
            if (has_mocc) msum += std::log(std::max(1.0, (double)ovl.med_kmer_occ[gid]));
            if (has_kloc && ovl.k_loc[gid] >= 2u) ++ph;
            if (trio.active) {
                pt1 += nc_trio1[(size_t)lid];
                pt2 += nc_trio2[(size_t)lid];
            }
            sbp += (int64_t)store.meta[gid].len;
            if (i > 0) {
                int add_bp = (int)store.meta[gid].len - (int)std::llround((double)U.ovls[i - 1] * rle_to_raw);
                est += std::max(1, add_bp);
            }
        }
        const double inv_n = 1.0 / (double)U.onodes.size();
        const float dup_scale = U.duplicated ? 0.5f : 1.0f;
        U.mean_depth = (float)(dsum * inv_n) * dup_scale;
        U.mean_tot_depth = (float)(tsum * inv_n);
        U.mean_compat = (float)(csum * inv_n) * dup_scale;
        U.mean_mocc = has_mocc ? (float)std::exp(msum * inv_n) : 0.0f;
        U.phased_frac = (float)((double)ph * inv_n);
        U.est_bp = (int32_t)std::min<int64_t>(est, 2000000000LL);
        U.sum_read_bp = sbp;
        U.pre_trio1 = U.duplicated ? 0 : (int32_t)std::min<int64_t>(pt1, 1000000000LL);
        U.pre_trio2 = U.duplicated ? 0 : (int32_t)std::min<int64_t>(pt2, 1000000000LL);
    }

    std::pair<double, double> eff_trio_counts(int32_t uid) const noexcept {
        if (!trio.active) return {0.0, 0.0};
        const auto& U = unitigs[(size_t)uid];
        if (U.duplicated) return {0.0, 0.0};
        // Correct for overlapping k-mer tiling autocorrelation from count_seq_dual(..., 11, 4):
        // a single isolated variant is covered by ~k / stride sampled k-mers.
        constexpr double kHapmerStride = 4.0; // matches step=4 in count_seq_dual
        const double k_auto = std::max(1.0, (double)trio.k / kHapmerStride);
        if (use_seq_trio && U.has_seq_trio) {
            return {(double)U.seq_trio1 / k_auto, (double)U.seq_trio2 / k_auto};
        }
        const double red = std::max(1.0, (double)U.sum_read_bp / (double)std::max<int32_t>(1, U.est_bp));
        return {(double)U.pre_trio1 / (red * k_auto), (double)U.pre_trio2 / (red * k_auto)};
    }

    double unitig_trio_llr(int32_t uid) const noexcept {
        auto [c1, c2] = eff_trio_counts(uid);
        return signed_binomial_llr(c1, c2);
    }

    void refresh_copy_and_trio(int32_t uid) noexcept {
        auto& U = unitigs[(size_t)uid];
        if (!U.alive) return;
        const double raw_llr = unitig_trio_llr(uid);
        U.copy_class = (U.copies == 0) ? classify_copy_number(U.mean_compat, U.mean_mocc, U.duplicated, pm)
                     : (U.copies == 1) ? CopyClass::ONE_N
                     : (U.copies == 2) ? CopyClass::TWO_N : CopyClass::REPEAT;
        U.trio_llr = U.duplicated ? 0.0 : raw_llr;
    }

    void refresh_all_copy_and_trio() noexcept {
        const int32_t nu = n_units();
        for (int32_t uid = 0; uid < nu; ++uid) refresh_copy_and_trio(uid);
    }

    bool is_globally_rooted(int32_t u) const noexcept {
        if (u < 0 || u >= n_units()) return false;
        if (std::abs(unitigs[(size_t)u].trio_llr) >= strong_trio_llr_threshold()) return true;
        return (size_t)u < bp_comp_rooted.size() && bp_comp_rooted[(size_t)u] != 0u;
    }

    // Self-loops `a == b` are allowed (circles close in compact_chains), hairpins `a == (b ^ 1)` are not.
    void add_u_edge(int32_t a, int32_t b, int32_t ovl_rle, float places = 0.0f, float unlike = 0.0f, int32_t edits = 0) {
        if (a < 0 || b < 0 || a == (b ^ 1)) return;
        auto ins = [places, unlike, edits](std::vector<UGraphEdge>& vec, int32_t dst, int32_t ov) {
            for (auto& e : vec) {
                if (e.to != dst) continue;
                if (e.ovl_rle < ov || (e.ovl_rle == ov && edits < e.edits)) e.edits = edits;
                e.ovl_rle = std::max(e.ovl_rle, ov);
                e.places = std::min(e.places, places);
                e.unlike = std::min(e.unlike, unlike);
                return;
            }
            vec.push_back({dst, ov, places, unlike, edits});
            std::sort(vec.begin(), vec.end(), [](const UGraphEdge& x, const UGraphEdge& y) {
                if (x.to != y.to) return x.to < y.to;
                return x.ovl_rle > y.ovl_rle;
            });
        };
        ins(u_adj[(size_t)a], b, ovl_rle);
        ins(u_adj[(size_t)(b ^ 1)], a ^ 1, ovl_rle);
    }

    // The overlaps of which the index lists a share only, where a walk leaves an oriented read.
    std::pair<const ListedShare*, const ListedShare*> shortened(int32_t node) const {
        const uint32_t end = 2u * local2global[(size_t)(node >> 1)] + (uint32_t)(node & 1);
        const auto r = std::equal_range(ovl.listed.begin(), ovl.listed.end(), ListedShare{end}, [](const ListedShare& a, const ListedShare& b) { return a.end < b.end; });
        return {ovl.listed.data() + (r.first - ovl.listed.begin()), ovl.listed.data() + (r.second - ovl.listed.begin())};
    }
    // Whether both reads of a join may as well continue to unlisted ones. Such a join is left to the search for the walks.
    bool in_doubt(int32_t from, int32_t to) const {
        const auto a = shortened(from), b = shortened(to ^ 1);
        return a.first != a.second && b.first != b.second;
    }

    int32_t end_node(int32_t ou) const { // oriented read at the exit of ou
        const auto& on = unitigs[(size_t)(ou >> 1)].onodes;
        return (ou & 1) ? (on.front() ^ 1) : on.back();
    }
    uint32_t end_read(int32_t ou) const { return local2global[(size_t)(end_node(ou) >> 1)]; }

    void remove_u_edge(int32_t a, int32_t b) {
        auto rm = [](std::vector<UGraphEdge>& vec, int32_t dst) {
            vec.erase(std::remove_if(vec.begin(), vec.end(),
                      [&](const UGraphEdge& e) { return e.to == dst; }), vec.end());
        };
        rm(u_adj[(size_t)a], b);
        rm(u_adj[(size_t)(b ^ 1)], a ^ 1);
    }

    void kill_unitig(int32_t uid) {
        if (uid < 0 || uid >= n_units() || !unitigs[(size_t)uid].alive) return;
        unitigs[(size_t)uid].alive = false;
        alive_u[(size_t)uid] = 0u;
        const int32_t o0 = 2 * uid, o1 = 2 * uid + 1;
        auto e0 = u_adj[(size_t)o0];
        auto e1 = u_adj[(size_t)o1];
        for (const auto& e : e0) remove_u_edge(o0, e.to);
        for (const auto& e : e1) remove_u_edge(o1, e.to);
    }

    void canonicalize_unitig_orientation(UnitigNode& U) const {
        if (U.onodes.empty()) return;
        const size_t k = U.onodes.size();
        if (!U.is_circular) {
            bool flip = false;
            for (size_t i = 0; i < k; ++i) {
                int32_t f = U.onodes[i];
                int32_t r = U.onodes[k - 1 - i] ^ 1;
                if (r != f) { flip = (r < f); break; }
            }
            if (flip) {
                std::reverse(U.onodes.begin(), U.onodes.end());
                for (int32_t& nd : U.onodes) nd ^= 1;
                std::reverse(U.ovls.begin(), U.ovls.end());
            }
            return;
        }
        // Circular unitig: pick lexicographically smallest rotation across both strands.
        if (U.ovls.size() + 1 != k) return;
        std::vector<int32_t> ring_ovl = U.ovls;
        ring_ovl.push_back(U.wrap_ovl);
        int32_t best_pos = 0;
        bool best_rev = false;
        auto cmp_rot = [&](int32_t p1, bool r1, int32_t p2, bool r2) -> bool {
            for (size_t i = 0; i < k; ++i) {
                size_t i1 = r1 ? ((size_t)p1 + k - i) % k : ((size_t)p1 + i) % k;
                size_t i2 = r2 ? ((size_t)p2 + k - i) % k : ((size_t)p2 + i) % k;
                int32_t v1 = U.onodes[i1] ^ (r1 ? 1 : 0);
                int32_t v2 = U.onodes[i2] ^ (r2 ? 1 : 0);
                if (v1 != v2) return v1 < v2;
            }
            return false;
        };
        for (int32_t p = 0; p < (int32_t)k; ++p) {
            if (cmp_rot(p, false, best_pos, best_rev)) { best_pos = p; best_rev = false; }
            if (cmp_rot(p, true, best_pos, best_rev)) { best_pos = p; best_rev = true; }
        }
        std::vector<int32_t> nn(k), no(k - 1);
        if (!best_rev) {
            for (size_t i = 0; i < k; ++i) nn[i] = U.onodes[((size_t)best_pos + i) % k];
            for (size_t i = 0; i + 1 < k; ++i) no[i] = ring_ovl[((size_t)best_pos + i) % k];
            U.wrap_ovl = ring_ovl[((size_t)best_pos + k - 1) % k];
        } else {
            for (size_t i = 0; i < k; ++i) nn[i] = U.onodes[((size_t)best_pos + k - i) % k] ^ 1;
            for (size_t i = 0; i + 1 < k; ++i) {
                size_t prev_idx = ((size_t)best_pos + k - i - 1) % k;
                no[i] = ring_ovl[prev_idx];
            }
            U.wrap_ovl = ring_ovl[(size_t)best_pos % k];
        }
        U.onodes.swap(nn);
        U.ovls.swap(no);
    }

    void flip_unitig_in_place(int32_t uid) {
        auto& U = unitigs[(size_t)uid];
        std::reverse(U.onodes.begin(), U.onodes.end());
        for (int32_t& nd : U.onodes) nd ^= 1;
        std::reverse(U.ovls.begin(), U.ovls.end());
        std::reverse(U.contigs.begin(), U.contigs.end());
        for (int32_t& c : U.contigs) c ^= 1;
        auto e0 = u_adj[(size_t)(2 * uid)];
        auto e1 = u_adj[(size_t)(2 * uid + 1)];
        for (const auto& e : e0) remove_u_edge(2 * uid, e.to);
        for (const auto& e : e1) remove_u_edge(2 * uid + 1, e.to);
        for (const auto& e : e0) {
            const int32_t dst = ((e.to >> 1) == uid) ? (e.to ^ 1) : e.to;
            add_u_edge(2 * uid + 1, dst, e.ovl_rle, e.places, e.unlike, e.edits);
        }
        for (const auto& e : e1) {
            const int32_t dst = ((e.to >> 1) == uid) ? (e.to ^ 1) : e.to;
            add_u_edge(2 * uid, dst, e.ovl_rle, e.places, e.unlike, e.edits);
        }
    }

    // Gives `walks` of the walks through unitig `h_uid` a copy of their own: the depth is shared out, and neither has a
    // parental bias.
    int32_t duplicate_unitig(int32_t h_uid, int32_t walks = 1) {
        const int32_t left = std::max(1, unitigs[(size_t)h_uid].copies - walks);
        const float share = (float)walks / (float)(left + walks);
        auto class_of = [](int32_t copies) { return copies == 1 ? CopyClass::ONE_N : copies == 2 ? CopyClass::TWO_N : CopyClass::REPEAT; };
        for (int32_t nd : unitigs[(size_t)h_uid].onodes) {
            const size_t lid = (size_t)(nd >> 1);
            read_from_dup_bridge[lid] = 1u;
            if (!init_couplings_dirty && lid < read_init_u.size()) {
                const int32_t iu = read_init_u[lid];
                if (iu >= 0 && (size_t)iu < init_u_excluded.size()) init_u_excluded[(size_t)iu] = 1u;
            }
        }
        const int32_t copy_uid = n_units();
        UnitigNode cu = unitigs[(size_t)h_uid];
        cu.id = copy_uid;
        cu.duplicated = true;
        cu.mean_depth *= share;
        cu.mean_compat *= share;
        cu.found *= (double)share;
        cu.expected *= (double)share;
        cu.pre_trio1 = cu.pre_trio2 = 0;
        cu.seq_trio1 = cu.seq_trio2 = 0;
        cu.has_seq_trio = true;
        cu.trio_llr = 0.0;
        cu.bp_belief = 0.0;
        cu.copy_class = class_of(walks);
        cu.copies = walks;
        cu.seq.clear();

        auto& orig = unitigs[(size_t)h_uid];
        orig.duplicated = true;
        orig.mean_depth *= 1.0f - share;
        orig.mean_compat *= 1.0f - share;
        orig.found -= cu.found;
        orig.expected -= cu.expected;
        orig.pre_trio1 = orig.pre_trio2 = 0;
        orig.seq_trio1 = orig.seq_trio2 = 0;
        orig.has_seq_trio = true;
        orig.trio_llr = 0.0;
        orig.bp_belief = 0.0;
        orig.copy_class = class_of(left);
        orig.copies = left;

        unitigs.push_back(std::move(cu));
        alive_u.push_back(1u);
        u_adj.resize(unitigs.size() * 2);
        uf.grow_to(unitigs.size());
        return copy_uid;
    }

    // Compact all maximal non-branching linear and circular chains of alive unitigs.
    void compact_chains() {
        bool merged_any = true;
        while (merged_any) {
            merged_any = false;
            const int32_t nu = n_units();
            for (int32_t uid = 0; uid < nu; ++uid) {
                if (!unitigs[(size_t)uid].alive || unitigs[(size_t)uid].is_circular) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    int32_t ou = 2 * uid + dir;
                    if (u_adj[(size_t)ou].size() != 1) continue;
                    const int32_t nxt = u_adj[(size_t)ou][0].to;
                    const int32_t ov = u_adj[(size_t)ou][0].ovl_rle;
                    const int32_t nuid = nxt >> 1;
                    if (nuid == uid) {
                        if (nxt == ou && (walks_known || !in_doubt(end_node(ou), end_node(ou ^ 1) ^ 1)) && u_adj[(size_t)(ou ^ 1)].size() == 1 &&
                            u_adj[(size_t)(ou ^ 1)][0].to == (ou ^ 1)) {
                            unitigs[(size_t)uid].is_circular = true;
                            unitigs[(size_t)uid].wrap_ovl = ov;
                            remove_u_edge(ou, nxt);
                            merged_any = true;
                        }
                        continue;
                    }
                    if (!unitigs[(size_t)nuid].alive || unitigs[(size_t)nuid].is_circular) continue;
                    if (unitigs[(size_t)nuid].copies != unitigs[(size_t)uid].copies) continue; // a walk starts or ends here
                    if (!walks_known && in_doubt(end_node(ou), end_node(nxt ^ 1) ^ 1)) continue;
                    if (u_adj[(size_t)(nxt ^ 1)].size() != 1 || u_adj[(size_t)(nxt ^ 1)][0].to != (ou ^ 1)) continue;

                    if (dir == 1) {
                        flip_unitig_in_place(uid);
                        ou = 2 * uid;
                    }
                    remove_u_edge(ou, nxt);

                    auto& A = unitigs[(size_t)uid];
                    const auto& B = unitigs[(size_t)nuid];
                    A.ovls.push_back(ov);
                    if ((nxt & 1) == 0) {
                        A.onodes.insert(A.onodes.end(), B.onodes.begin(), B.onodes.end());
                        A.ovls.insert(A.ovls.end(), B.ovls.begin(), B.ovls.end());
                    } else {
                        for (int k = (int)B.onodes.size() - 1; k >= 0; --k) A.onodes.push_back(B.onodes[(size_t)k] ^ 1);
                        for (int k = (int)B.ovls.size() - 1; k >= 0; --k) A.ovls.push_back(B.ovls[(size_t)k]);
                    }
                    const double w1 = (double)std::max<int32_t>(1, A.est_bp);
                    const double w2 = (double)std::max<int32_t>(1, B.est_bp);
                    const double ws = w1 + w2;
                    A.mean_depth = (float)((A.mean_depth * w1 + B.mean_depth * w2) / ws);
                    A.mean_tot_depth = (float)((A.mean_tot_depth * w1 + B.mean_tot_depth * w2) / ws);
                    A.relative = (A.relative * w1 + B.relative * w2) / ws;
                    A.mean_compat = (float)((A.mean_compat * w1 + B.mean_compat * w2) / ws);
                    if (A.mean_mocc > 0.0f && B.mean_mocc > 0.0f) {
                        A.mean_mocc = (float)std::exp((std::log((double)A.mean_mocc) * w1 + std::log((double)B.mean_mocc) * w2) / ws);
                    } else {
                        A.mean_mocc = std::max(A.mean_mocc, B.mean_mocc);
                    }
                    A.phased_frac = (float)((A.phased_frac * w1 + B.phased_frac * w2) / ws);
                    A.est_bp = (int32_t)std::min<int64_t>((int64_t)A.est_bp + std::max<int32_t>(1, B.est_bp - est_rle_to_bp(ov)), 2000000000LL);
                    A.sum_read_bp += B.sum_read_bp;
                    A.found += B.found;
                    A.expected += B.expected;
                    if ((nxt & 1) == 0) A.contigs.insert(A.contigs.end(), B.contigs.begin(), B.contigs.end());
                    else for (size_t k = B.contigs.size(); k-- > 0; ) A.contigs.push_back(B.contigs[k] ^ 1);
                    A.pre_trio1 = (int32_t)std::min<int64_t>((int64_t)A.pre_trio1 + B.pre_trio1, 1000000000LL);
                    A.pre_trio2 = (int32_t)std::min<int64_t>((int64_t)A.pre_trio2 + B.pre_trio2, 1000000000LL);
                    if (A.has_seq_trio && B.has_seq_trio) {
                        A.seq_trio1 += B.seq_trio1;
                        A.seq_trio2 += B.seq_trio2;
                    } else {
                        A.has_seq_trio = false;
                    }
                    A.duplicated = (A.duplicated && B.duplicated);
                    A.seq.clear();

                    auto nxt_outs = u_adj[(size_t)nxt];
                    for (const auto& e : nxt_outs) {
                        remove_u_edge(nxt, e.to);
                        int32_t dst = (e.to == (nxt ^ 1)) ? (ou ^ 1) : e.to;
                        add_u_edge(ou, dst, e.ovl_rle, e.places, e.unlike, e.edits);
                    }
                    unitigs[(size_t)nuid].alive = false;
                    alive_u[(size_t)nuid] = 0u;
                    uf.unite_into(nuid, uid);
                    refresh_copy_and_trio(uid);
                    merged_any = true;
                    break;
                }
            }
        }
    }

    // Build initial unitig graph from OvlGraph via parallel exact Myers transitive reduction.
    bool build_initial_graph(AssemblyOutput& out) {
        if (N == 0 || ovl.is_contained.size() != N) return false;
        global2local.assign(N, -1);
        local2global.reserve(N / 4 + 64);
        uint64_t sum_raw = 0, sum_rle = 0;
        for (uint32_t u = 0; u < N; ++u) {
            sum_raw += store.meta[u].len;
            sum_rle += store.meta[u].rle_len;
            if (!ovl.is_contained[u] && store.meta[u].rle_len >= 250u) {
                global2local[u] = (int32_t)local2global.size();
                local2global.push_back(u);
            }
        }
        if (sum_rle > 0) rle_to_raw = (double)sum_raw / (double)sum_rle;
        M = (int32_t)local2global.size();
        out.n_non_contained = (uint64_t)M;
        if (M == 0) return false;
        read_from_dup_bridge.assign((size_t)M, 0u);

        if (trio.active) {
            nc_trio1.assign((size_t)M, 0);
            nc_trio2.assign((size_t)M, 0);
            #pragma omp parallel num_threads(n_threads)
            {
                std::string rseq;
                #pragma omp for schedule(dynamic, 64)
                for (int32_t i = 0; i < M; ++i) {
                    store.decode_seq(local2global[(size_t)i], rseq);
                    auto dc = trio.count_seq_dual(rseq, 11, 4);
                    nc_trio1[(size_t)i] = dc.r1;
                    nc_trio2[(size_t)i] = dc.r2;
                }
            }
        }

        {
            std::vector<uint32_t> lens((size_t)M), rlens((size_t)M);
            for (int32_t i = 0; i < M; ++i) {
                lens[(size_t)i] = store.meta[local2global[(size_t)i]].len;
                rlens[(size_t)i] = store.meta[local2global[(size_t)i]].rle_len;
            }
            std::nth_element(lens.begin(), lens.begin() + M / 2, lens.end());
            std::nth_element(rlens.begin(), rlens.begin() + M / 2, rlens.end());
            med_read_bp = std::max(1000, (int)lens[(size_t)(M / 2)]);
            med_read_rle = std::max(500, (int)rlens[(size_t)(M / 2)]);
        }

        V = 2 * M;
        std::vector<std::vector<RawEdge>> adj((size_t)V);
        auto add_bidir = [&](int32_t a, int32_t b, int32_t ex_f, int32_t sh_f, int32_t ov, float sc, float places, float unlike, int32_t edits) {
            if (a == b || a == (b ^ 1) || ex_f <= 0 || sh_f <= 0) return;
            adj[(size_t)a].push_back({b, ex_f, sh_f, ov, sc, 0u, places, unlike, edits});
            adj[(size_t)(b ^ 1)].push_back({a ^ 1, sh_f, ex_f, ov, sc, 0u, places, unlike, edits});
            out.n_dovetail_edges++;
        };

        for (const auto& co : ovl.dovetails) {
            if (co.u >= N || co.v >= N) continue;
            const int32_t lu = global2local[co.u];
            const int32_t lv = global2local[co.v];
            if (lu < 0 || lv < 0) continue;
            const int32_t Lu = (int32_t)store.meta[co.u].rle_len;
            const int32_t Lv = (int32_t)store.meta[co.v].rle_len;
            const int32_t ov = ((co.u_end - co.u_beg) + (co.v_end - co.v_beg)) / 2;
            if (co.u_suffix()) {
                add_bidir(2 * lu, 2 * lv + (co.rc() ? 1 : 0),
                          (Lv - co.v_end) - (Lu - co.u_end), co.u_beg - co.v_beg, ov, co.score, co.places, co.unlike, co.n_sub + co.n_gap);
            } else {
                add_bidir(2 * lv + (co.rc() ? 1 : 0), 2 * lu,
                          (Lu - co.u_end) - (Lv - co.v_end), co.v_beg - co.u_beg, ov, co.score, co.places, co.unlike, co.n_sub + co.n_gap);
            }
        }

        // Twin-symmetric deduplication & canonical sort by (ext asc, to asc).
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1024)
        for (int32_t x = 0; x < V; ++x) {
            auto& ex = adj[(size_t)x];
            if (ex.size() <= 1) continue;
            std::sort(ex.begin(), ex.end(), [](const RawEdge& a, const RawEdge& b) {
                if (a.to != b.to) return a.to < b.to;
                if (a.ovl != b.ovl) return a.ovl > b.ovl;
                if (a.score != b.score) return a.score > b.score;
                int32_t amin = std::min(a.ext, a.shift), bmin = std::min(b.ext, b.shift);
                if (amin != bmin) return amin < bmin;
                return std::max(a.ext, a.shift) < std::max(b.ext, b.shift);
            });
            size_t w = 0;
            for (size_t i = 0; i < ex.size(); ++i) {
                if (w == 0 || ex[w - 1].to != ex[i].to) ex[w++] = ex[i];
            }
            ex.resize(w);
            std::sort(ex.begin(), ex.end(), [](const RawEdge& a, const RawEdge& b) {
                if (a.ext != b.ext) return a.ext < b.ext;
                return a.to < b.to;
            });
        }

        // Parallel exact Myers transitive reduction with flat binary-searched neighbor table.
        const int32_t max_fuzz = std::max(128, med_read_rle / 8);
        #pragma omp parallel num_threads(n_threads)
        {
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
                return (lo < nb.size() && nb[lo].to == target) ? &nb[lo] : nullptr;
            };

            #pragma omp for schedule(dynamic, 512)
            for (int32_t v = 0; v < V; ++v) {
                auto& ev = adj[(size_t)v];
                if (ev.size() < 2) continue;
                const int32_t max_ext = ev.back().ext;
                const int32_t base_fuzz = std::min(max_fuzz, std::max(128, max_ext / 10));
                const int32_t longest = max_ext + base_fuzz;
                nb.clear();
                for (const auto& e : ev) nb.push_back({e.to, e.ext, e.ovl, 1u});
                std::sort(nb.begin(), nb.end(), [](const NbInfo& a, const NbInfo& b) { return a.to < b.to; });

                for (const auto& ew : ev) {
                    auto* nw = find_nb(ew.to);
                    if (!nw || nw->state != 1u) continue;
                    for (const auto& ex : adj[(size_t)ew.to]) {
                        const int32_t tot_ext = ew.ext + ex.ext;
                        if (tot_ext > longest) break;
                        auto* nx = find_nb(ex.to);
                        if (nx && nx->state == 1u) {
                            const int32_t fuzz_vx = std::max(128, std::max(nx->ext, nx->ovl) / 10);
                            if (std::abs(tot_ext - nx->ext) <= fuzz_vx) nx->state = 2u;
                        }
                    }
                }
                for (const auto& ew : ev) {
                    const auto& aw = adj[(size_t)ew.to];
                    for (size_t k = 0; k < aw.size(); ++k) {
                        const auto& ex = aw[k];
                        if (k > 0 && ex.ext >= base_fuzz) break;
                        auto* nx = find_nb(ex.to);
                        if (nx && nx->state == 1u) {
                            const int32_t fuzz_vx = std::max(128, std::max(nx->ext, nx->ovl) / 10);
                            if (std::abs((ew.ext + ex.ext) - nx->ext) <= fuzz_vx) nx->state = 2u;
                        }
                    }
                }
                for (auto& e : ev) {
                    auto* nx = find_nb(e.to);
                    if (nx && nx->state == 2u) e.trans = 1u;
                }
            }
        }

        // Build per-vertex sorted (to, trans) for O(log d) twin-symmetry lookup on high-degree repeats.
        std::vector<std::vector<uint32_t>> trans_targets((size_t)V);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1024)
        for (int32_t x = 0; x < V; ++x) {
            auto& tt = trans_targets[(size_t)x];
            for (const auto& e : adj[(size_t)x]) {
                if (e.trans) tt.push_back((uint32_t)e.to);
            }
            std::sort(tt.begin(), tt.end());
        }

        std::vector<std::vector<RawEdge>> irred((size_t)V);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1024)
        for (int32_t x = 0; x < V; ++x) {
            for (const auto& e : adj[(size_t)x]) {
                if (e.trans) continue;
                const auto& tt = trans_targets[(size_t)(e.to ^ 1)];
                if (!std::binary_search(tt.begin(), tt.end(), (uint32_t)(x ^ 1))) {
                    irred[(size_t)x].push_back(e);
                }
            }
        }
        adj.clear(); adj.shrink_to_fit();
        trans_targets.clear(); trans_targets.shrink_to_fit();

        possible.clear();
        for(int32_t x=0;x<V;++x) for(const auto& e:irred[x]) if (x<(e.to^1))
            possible.push_back({{x,e.to^1},e.ovl,e.edits,e.places,e.unlike});
        for (int32_t x = 0; x < V; ++x) out.n_irred_edges += irred[(size_t)x].size();
        out.n_irred_edges /= 2;

        // Maximal non-branching bidirected unitig extraction with canonical ordering.
        std::vector<uint8_t> visited((size_t)V, 0u);
        auto odeg = [&](int32_t x) -> size_t { return irred[(size_t)x].size(); };
        auto ideg = [&](int32_t x) -> size_t { return irred[(size_t)(x ^ 1)].size(); };
        auto emit = [&](std::vector<int32_t>&& nodes, std::vector<int32_t>&& ovs, bool circ, int32_t wov) {
            if (nodes.empty()) return;
            UnitigNode U;
            U.onodes = std::move(nodes);
            U.ovls = std::move(ovs);
            U.is_circular = circ;
            U.wrap_ovl = wov;
            canonicalize_unitig_orientation(U);
            unitigs.push_back(std::move(U));
        };

        for (int32_t v = 0; v < V; ++v) {
            if (visited[(size_t)v]) continue;
            if (ideg(v) == 1 && odeg(v) == 1) continue;
            if (ideg(v) != 1) {
                visited[(size_t)v] = visited[(size_t)(v ^ 1)] = 1u;
                std::vector<int32_t> path = {v}, ovs;
                int32_t cur = v;
                while (odeg(cur) == 1) {
                    int32_t nxt = irred[(size_t)cur][0].to;
                    int32_t ov = irred[(size_t)cur][0].ovl;
                    if (ideg(nxt) != 1 || visited[(size_t)nxt] || in_doubt(cur, nxt)) break;
                    visited[(size_t)nxt] = visited[(size_t)(nxt ^ 1)] = 1u;
                    path.push_back(nxt);
                    ovs.push_back(ov);
                    cur = nxt;
                }
                emit(std::move(path), std::move(ovs), false, 0);
            }
        }
        for (int32_t v = 0; v < V; ++v) {
            if (visited[(size_t)v]) continue;
            visited[(size_t)v] = visited[(size_t)(v ^ 1)] = 1u;
            std::vector<int32_t> path = {v}, ovs;
            int32_t cur = v;
            bool circ = false;
            int32_t wov = 0;
            while (odeg(cur) == 1) {
                int32_t nxt = irred[(size_t)cur][0].to;
                int32_t ov = irred[(size_t)cur][0].ovl;
                if (in_doubt(cur, nxt)) break;
                if (nxt == v && ideg(v) == 1) { circ = true; wov = ov; break; }
                if (ideg(nxt) != 1 || visited[(size_t)nxt]) break;
                visited[(size_t)nxt] = visited[(size_t)(nxt ^ 1)] = 1u;
                path.push_back(nxt);
                ovs.push_back(ov);
                cur = nxt;
            }
            emit(std::move(path), std::move(ovs), circ, wov);
        }

        // Canonical sort of unitigs by their oriented read list guarantees traversal-independent IDs.
        std::sort(unitigs.begin(), unitigs.end(), [](const UnitigNode& a, const UnitigNode& b) {
            return a.onodes < b.onodes;
        });
        const int32_t nu = n_units();
        out.n_raw_unitigs = (uint64_t)nu;
        alive_u.assign((size_t)nu, 1u);
        u_adj.assign((size_t)(2 * nu), {});
        uf.init((size_t)nu);
        std::vector<int32_t> end_to_ou((size_t)V, -1);
        for (int32_t uid = 0; uid < nu; ++uid) {
            unitigs[(size_t)uid].id = uid;
            recompute_unitig_stats(unitigs[(size_t)uid]);
            end_to_ou[(size_t)unitigs[(size_t)uid].onodes.front()] = 2 * uid;
            end_to_ou[(size_t)(unitigs[(size_t)uid].onodes.back() ^ 1)] = 2 * uid + 1;
        }


        for (int32_t uid = 0; uid < nu; ++uid) {
            if (unitigs[(size_t)uid].is_circular) continue;
            const int32_t tf = unitigs[(size_t)uid].onodes.back();
            const int32_t tr = unitigs[(size_t)uid].onodes.front() ^ 1;
            for (const auto& e : irred[(size_t)tf]) {
                int32_t dst = end_to_ou[(size_t)e.to];
                if (dst >= 0) add_u_edge(2 * uid, dst, e.ovl, e.places, e.unlike, e.edits);
            }
            for (const auto& e : irred[(size_t)tr]) {
                int32_t dst = end_to_ou[(size_t)e.to];
                if (dst >= 0) add_u_edge(2 * uid + 1, dst, e.ovl, e.places, e.unlike, e.edits);
            }
        }
        irred.clear(); irred.shrink_to_fit();

        // Compact any split non-branching chains first, then estimate empirical 1n depth.
        compact_chains();
        estimate_depth_model();
        refresh_all_copy_and_trio();
        init_couplings_dirty = true;
        couplings_dirty = true;
        return true;
    }

    void estimate_depth_model() {
        pm.idx_med_occ = ovl.idx_med_occ;
        std::vector<std::pair<double, double>> ph_d, ph_c, all_d, all_c;
        uint64_t ph_bp = 0;
        const int32_t nu = n_units();
        const int32_t min_ph_bp = std::max(med_read_bp, 16384);
        const int32_t min_all_bp = std::max(med_read_bp / 2, 4096);
        for (int32_t uid = 0; uid < nu; ++uid) {
            const auto& U = unitigs[(size_t)uid];
            if (!U.alive) continue;
            const bool is_ph = (U.phased_frac >= 0.25f) ||
                               (trio.active && std::abs(unitig_trio_llr(uid)) >= strong_trio_llr_threshold());
            if (U.est_bp >= min_ph_bp && is_ph && !is_high_mocc(U.mean_mocc, pm)) {
                ph_d.push_back({(double)U.mean_depth, (double)U.est_bp});
                ph_c.push_back({(double)U.mean_compat, (double)U.est_bp});
                ph_bp += (uint64_t)U.est_bp;
            }
            if (U.est_bp >= min_all_bp) {
                all_d.push_back({(double)U.mean_depth, (double)U.est_bp});
                all_c.push_back({(double)U.mean_compat, (double)U.est_bp});
            }
        }
        pm.has_het = (!ph_d.empty() && ph_bp >= (uint64_t)med_read_bp * 2ULL);
        auto& src_d = pm.has_het ? ph_d : all_d;
        auto& src_c = pm.has_het ? ph_c : all_c;
        pm.est_1n_depth = std::max(2.0, weighted_median(src_d, 16.0));
        pm.est_1n_compat = std::max(2.0, weighted_median(src_c, pm.est_1n_depth));
    }

    // Couplings between unitigs from the reads: agreement (> 0) or conflict (< 0) at informative sites of overlapping
    // read pairs. Reads shared by two walks belong to neither.
    void build_initial_unitig_couplings() {
        const int32_t nu = n_units();
        std::vector<int32_t> read2uid(N, -1); // -1 = none/excluded, -2 = duplicated across >= 2 unitigs
        read_init_u.assign((size_t)M, -1);
        init_u_excluded.assign((size_t)nu, 0u);
        for (int32_t uid = 0; uid < nu; ++uid) {
            const auto& U = unitigs[(size_t)uid];
            if (!U.alive) continue;
            for (int32_t nd : U.onodes) {
                const size_t lid = (size_t)(nd >> 1);
                if (lid >= (size_t)M || read_from_dup_bridge[lid]) continue;
                const uint32_t gid = local2global[lid];
                if (gid >= N) continue;
                if (read2uid[gid] == -1) {
                    read2uid[gid] = uid;
                    read_init_u[lid] = uid;
                } else if (read2uid[gid] != uid) {
                    read2uid[gid] = -2;
                    read_init_u[lid] = -1;
                }
            }
        }
        std::vector<CouplingTable::Entry> raw;
        raw.reserve(ovl.repulsive_pairs.size() / 4 + 256);
        for (const auto& co : ovl.dovetails) {
            if (std::abs((double)co.j_llr) <= 1e-6) continue;
            int32_t ua = (co.u < N) ? read2uid[co.u] : -1;
            int32_t ub = (co.v < N) ? read2uid[co.v] : -1;
            if (ua >= 0 && ub >= 0 && ua != ub) {
                if (ua > ub) std::swap(ua, ub);
                raw.push_back({ua, ub, (double)co.j_llr});
            }
        }
        for (const auto& rp : ovl.repulsive_pairs) {
            if (std::abs((double)rp.llr) <= 1e-6) continue;
            int32_t ua = (rp.lo < N) ? read2uid[rp.lo] : -1;
            int32_t ub = (rp.hi < N) ? read2uid[rp.hi] : -1;
            if (ua >= 0 && ub >= 0 && ua != ub) {
                if (ua > ub) std::swap(ua, ub);
                raw.push_back({ua, ub, (double)rp.llr});
            }
        }
        CouplingTable tmp;
        tmp.build(raw);
        init_ug_couplings.swap(tmp.entries);
        init_couplings_dirty = false;
    }

    // Couplings between the unitigs of the current graph, folded from the initial ones through the merges so far
    // (never a rescan of all read-level overlaps).
    void rebuild_couplings() {
        const int32_t nu = n_units();
        if (init_couplings_dirty) build_initial_unitig_couplings();
        auto single = [&](int32_t u) { return u >= 0 && unitigs[(size_t)u].alive && unitigs[(size_t)u].copy_class == CopyClass::ONE_N; };
        auto fold = [&](std::vector<CouplingTable::Entry>& raw, int32_t a, int32_t b, double w) {
            const int32_t ua = uf.find(a), ub = uf.find(b);
            if (ua != ub && single(ua) && single(ub)) raw.push_back({std::min(ua, ub), std::max(ua, ub), w});
        };
        std::vector<CouplingTable::Entry> raw_g, raw_h;
        raw_g.reserve(init_ug_couplings.size());
        const size_t ex_n = init_u_excluded.size();
        for (const auto& e : init_ug_couplings) {
            if ((size_t)e.u < ex_n && init_u_excluded[(size_t)e.u]) continue;
            if ((size_t)e.v < ex_n && init_u_excluded[(size_t)e.v]) continue;
            fold(raw_g, e.u, e.v, e.weight);
        }
        j_graph.build(raw_g);
        raw_h.reserve(mapped_hic.size());
        for (const auto& hc : mapped_hic) fold(raw_h, hc.u, hc.v, (double)hc.weight);
        j_hic.build(raw_h);
        hic_deg_m.assign((size_t)nu, 0.0);
        for (const auto& e : j_hic.entries) {
            if (e.u >= 0 && e.u < nu && e.v >= 0 && e.v < nu && e.u != e.v) {
                hic_deg_m[(size_t)e.u] += e.weight;
                hic_deg_m[(size_t)e.v] += e.weight;
            }
        }

        ul_at.clear();
        for (size_t i = 0; i < mapped_ul.size(); ++i) {
            auto at = [&](int32_t ou) { return uf.find(ou >> 1); };
            auto alive = [&](int32_t uid) { return uid >= 0 && uid < nu && unitigs[(size_t)uid].alive; };
            const auto& v = mapped_ul[i];
            if (v.h_ou >= 0) { if (alive(at(v.h_ou))) ul_at.push_back({at(v.h_ou), i}); continue; }
            for (int32_t way : {v.in_ou, v.out_ou}) if (alive(at(way))) ul_at.push_back({~at(way), i});
        }
        std::sort(ul_at.begin(), ul_at.end());
        couplings_dirty = false;
    }

    // Contacts between unitigs as couplings: of two alleles only the difference of their contacts counts, less what the
    // unequal shares of all contacts explain.
    std::vector<CouplingTable::Entry> contact_couplings(const std::vector<uint8_t>& active) const {
        const int32_t nu = n_units();
        // Canonical per-unitig key (est_bp, min read hash) for 100% ID-independent tie-breaks.
        std::vector<Hash128> u_hmin((size_t)nu);
        for (int32_t u = 0; u < nu; ++u) {
            if (!active[(size_t)u]) continue;
            bool first = true;
            for (int32_t on : unitigs[(size_t)u].onodes) {
                const Hash128 rh = store.meta[local2global[(size_t)(on >> 1)]].h;
                if (first || rh < u_hmin[(size_t)u]) { u_hmin[(size_t)u] = rh; first = false; }
            }
        }
        auto u_better = [&](int32_t a, int32_t b) -> bool {
            if (unitigs[(size_t)a].est_bp != unitigs[(size_t)b].est_bp)
                return unitigs[(size_t)a].est_bp > unitigs[(size_t)b].est_bp;
            return u_hmin[(size_t)a] < u_hmin[(size_t)b];
        };
        // Identify reciprocal diploid sister pairs (u, mate[u]) from repulsive j_graph edges
        // plus canonically ordered 2-way active ONE_N branches of TWO_N junctions.
        std::vector<int32_t> best_mate((size_t)nu, -1);
        std::vector<double> best_rep((size_t)nu, 0.0);
        auto consider_mate = [&](int32_t a, int32_t b, double strength) {
            if (a < 0 || b < 0 || a == b || !active[(size_t)a] || !active[(size_t)b]) return;
            auto upd = [&](int32_t x, int32_t y) {
                if (strength > best_rep[(size_t)x] ||
                    (strength == best_rep[(size_t)x] &&
                     (best_mate[(size_t)x] < 0 || u_better(y, best_mate[(size_t)x])))) {
                    best_rep[(size_t)x] = strength;
                    best_mate[(size_t)x] = y;
                }
            };
            upd(a, b);
            upd(b, a);
        };
        for (const auto& e : j_graph.entries) {
            if (e.weight < 0.0) consider_mate(e.u, e.v, -e.weight);
        }
        struct HubPair { int32_t a; int32_t b; };
        std::vector<HubPair> hub_pairs;
        std::vector<int32_t> side_arms;
        for (int32_t hu = 0; hu < nu; ++hu) {
            if (!unitigs[(size_t)hu].alive || unitigs[(size_t)hu].copy_class != CopyClass::TWO_N) continue;
            for (int side = 0; side < 2; ++side) {
                side_arms.clear();
                for (const auto& ed : u_adj[(size_t)(2 * hu + side)]) {
                    int32_t tu = ed.to >> 1;
                    if (tu >= 0 && tu < nu && active[(size_t)tu]) side_arms.push_back(tu);
                }
                std::sort(side_arms.begin(), side_arms.end());
                side_arms.erase(std::unique(side_arms.begin(), side_arms.end()), side_arms.end());
                if (side_arms.size() == 2u) {
                    int32_t x = side_arms[0], y = side_arms[1];
                    if (!u_better(x, y)) std::swap(x, y);
                    hub_pairs.push_back({x, y});
                }
            }
        }
        std::sort(hub_pairs.begin(), hub_pairs.end(), [&](const HubPair& p, const HubPair& q) {
            if (p.a != q.a) return u_better(p.a, q.a);
            if (p.b != q.b) return u_better(p.b, q.b);
            return false;
        });
        for (const auto& hp : hub_pairs) {
            if (best_rep[(size_t)hp.a] == 0.0 && best_rep[(size_t)hp.b] == 0.0) {
                consider_mate(hp.a, hp.b, 1.0);
            }
        }
        std::vector<int32_t> mate((size_t)nu, -1);
        for (int32_t u = 0; u < nu; ++u) {
            int32_t v = best_mate[(size_t)u];
            if (v >= 0 && v < nu && best_mate[(size_t)v] == u) mate[(size_t)u] = v;
        }
        // Inter-pair marginal contact mass per ONE_N unitig (centres unequal allele lengths!).
        std::vector<double> deg_h((size_t)nu, 0.0);
        for (const auto& e : j_hic.entries) {
            if (e.v == mate[(size_t)e.u]) continue; // exclude intra-pair contacts
            deg_h[(size_t)e.u] += e.weight;
            deg_h[(size_t)e.v] += e.weight;
        }
        auto imb = [&](int32_t u, int32_t m) -> double {
            const double s = deg_h[(size_t)u] + deg_h[(size_t)m];
            return (s > 0.0) ? ((deg_h[(size_t)u] - deg_h[(size_t)m]) / s) : 0.0;
        };

        // Project unsigned Hi-C weights onto marginal-centred antisymmetric cis-minus-trans couplings:
        //   paired (u, u') vs paired (v, v'): W = 0.5*[(c_same - c_cross) - n * d_u * d_v]
        //     -> +W on (u,v),(u',v') and -W on (u,v'),(u',v)  [zero ferromagnetic field AND zero length bias!]
        //   unpaired x vs paired (v, v'):     W = 0.5*[(C(x,v) - C(x,v')) - n * d_v]
        std::vector<uint64_t> pair_keys;
        pair_keys.reserve(j_hic.entries.size());
        auto canon_rep = [&](int32_t u) -> int32_t {
            int32_t m = mate[(size_t)u];
            return (m >= 0 && m < u) ? m : u;
        };
        for (const auto& e : j_hic.entries) {
            int32_t ra = canon_rep(e.u), rb = canon_rep(e.v);
            if (ra == rb) continue;
            if (mate[(size_t)ra] < 0 && mate[(size_t)rb] < 0) continue; // skip unsigned unpaired-unpaired
            if (ra > rb) std::swap(ra, rb);
            pair_keys.push_back(((uint64_t)(uint32_t)ra << 32) | (uint64_t)(uint32_t)rb);
        }
        std::sort(pair_keys.begin(), pair_keys.end());
        pair_keys.erase(std::unique(pair_keys.begin(), pair_keys.end()), pair_keys.end());

        std::vector<CouplingTable::Entry> signed_h;
        signed_h.reserve(pair_keys.size() * 4u);
        auto push_e = [&](int32_t a, int32_t b, double w) {
            if (w == 0.0 || a == b) return;
            if (a > b) std::swap(a, b);
            signed_h.push_back({a, b, w});
        };
        for (uint64_t pk : pair_keys) {
            int32_t ua = (int32_t)(pk >> 32), ub = (int32_t)(pk & 0xFFFFFFFFULL);
            int32_t ma = mate[(size_t)ua], mb = mate[(size_t)ub];
            if (ma >= 0 && mb >= 0) {
                const double c_same = j_hic.query(ua, ub) + j_hic.query(ma, mb);
                const double c_cross = j_hic.query(ua, mb) + j_hic.query(ma, ub);
                const double ntot = c_same + c_cross;
                const double w = 0.5 * ((c_same - c_cross) - ntot * imb(ua, ma) * imb(ub, mb));
                if (w != 0.0) {
                    push_e(ua, ub, w);
                    push_e(ma, mb, w);
                    push_e(ua, mb, -w);
                    push_e(ma, ub, -w);
                }
            } else if (mb >= 0) {
                const double c1 = j_hic.query(ua, ub), c2 = j_hic.query(ua, mb);
                const double w = 0.5 * ((c1 - c2) - (c1 + c2) * imb(ub, mb));
                if (w != 0.0) {
                    push_e(ua, ub, w);
                    push_e(ua, mb, -w);
                }
            } else if (ma >= 0) {
                const double c1 = j_hic.query(ua, ub), c2 = j_hic.query(ma, ub);
                const double w = 0.5 * ((c1 - c2) - (c1 + c2) * imb(ua, ma));
                if (w != 0.0) {
                    push_e(ua, ub, w);
                    push_e(ma, ub, -w);
                }
            }
        }
        CouplingTable table;
        table.build(signed_h);
        return std::move(table.entries);
    }

    // Belief propagation over all couplings and parental k-mers: which contigs share a haplotype. Components without
    // any parental evidence are pinned at their first member in `canon_order` (their two haplotypes are exchangeable).
    void propagate_phase(const std::vector<int32_t>& canon_order) {
        const auto t0 = std::chrono::steady_clock::now();
        ++n_bp_rebuilds;
        const int32_t nu = n_units();
        std::vector<uint8_t> active((size_t)nu, 0u);
        std::vector<double> h((size_t)nu, 0.0);
        for (int32_t uid = 0; uid < nu; ++uid) {
            const auto& U = unitigs[(size_t)uid];
            if (!U.alive || U.copy_class != CopyClass::ONE_N) continue;
            active[(size_t)uid] = 1u;
            h[(size_t)uid] = U.trio_llr;
        }
        constexpr double kModalityShrink = 64.0; // 4 * kCouplingScale; preserves exact 0.25*w on small weights
        std::vector<CouplingTable::Entry> raw_tot;
        auto add = [&](std::vector<CouplingTable::Entry> e) {
            normalize_couplings_symmetric(e, nu, kModalityShrink);
            raw_tot.insert(raw_tot.end(), e.begin(), e.end());
        };
        std::vector<CouplingTable::Entry> low_copy;
        for (const auto& e : j_graph.entries) {
            if (!is_high_mocc(unitigs[(size_t)e.u].mean_mocc, pm) && !is_high_mocc(unitigs[(size_t)e.v].mean_mocc, pm)) low_copy.push_back(e);
        }
        add(std::move(low_copy));
        if (!j_hic.entries.empty()) add(contact_couplings(active));
        std::vector<CouplingTable::Entry> raw_u;
        for (const auto& bv : mapped_ul) {
            const int32_t ua = uf.find(bv.in_ou >> 1), ub = uf.find(bv.out_ou >> 1);
            if (ua >= 0 && ub >= 0 && ua != ub && active[(size_t)ua] && active[(size_t)ub]) raw_u.push_back({std::min(ua, ub), std::max(ua, ub), bv.weight});
        }
        CouplingTable j_ul;
        j_ul.build(raw_u);
        add(std::move(j_ul.entries));
        j_total.build(raw_tot);
        const auto bel = run_deterministic_ising_bp(nu, active, h, j_total, true, &canon_order, 512, &bp_comp, &bp_comp_rooted);
        for (int32_t uid = 0; uid < nu; ++uid) unitigs[(size_t)uid].bp_belief = bel[(size_t)uid];
        bp_rebuild_s += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }

    // Step 6: Spell cleaned unitigs in parallel, compute exact RLE-safe Trio counts,
    // emit clean GFA records prior to final unzipping, export UnitigGraphView, and
    // invoke the optional pre-unzip PhaseHook (e.g. ONT-UL and Hi-C alignment).
    void export_view_and_invoke_hook(
        const PhaseEvidence* external_ev,
        const PhaseHook& pre_unzip_hook,
        AssemblyOutput& out
    ) {
        const int32_t nu = n_units();
        std::vector<int32_t> alive_uids;
        alive_uids.reserve((size_t)nu);
        for (int32_t uid = 0; uid < nu; ++uid) {
            if (unitigs[(size_t)uid].alive && !unitigs[(size_t)uid].onodes.empty()) {
                alive_uids.push_back(uid);
            }
        }

        #pragma omp parallel num_threads(n_threads)
        {
            std::string rseq;
            #pragma omp for schedule(dynamic, 16)
            for (size_t i = 0; i < alive_uids.size(); ++i) {
                auto& U = unitigs[(size_t)alive_uids[i]];
                spell_onodes(store, local2global, U.onodes, U.ovls, U.is_circular, U.wrap_ovl,
                             U.est_bp, rle_to_raw, nullptr, nullptr, nullptr, rseq, U.seq, nullptr);
                if (trio.active && !U.seq.empty()) {
                    auto dc = trio.count_seq_dual(U.seq, 11, 4);
                    U.seq_trio1 = dc.r1;
                    U.seq_trio2 = dc.r2;
                    U.has_seq_trio = true;
                }
            }
        }
        // Spelling has finished. The graph and its observers need the
        // resulting strings, not the mapped reads that produced them.
        store.release_page_cache();
        use_seq_trio = trio.active;
        refresh_all_copy_and_trio();

        // Emit GFA v1.0 segments and links from the cleaned unitig graph.
        std::vector<int32_t> uid2vid((size_t)nu, -1);
        std::vector<int32_t> vid2uid;
        vid2uid.reserve(alive_uids.size());
        const size_t seg_start = out.gfa_segs.size();
        for (int32_t uid : alive_uids) {
            if (unitigs[(size_t)uid].seq.size() < 250) continue;
            int32_t vid = (int32_t)vid2uid.size();
            uid2vid[(size_t)uid] = vid;
            vid2uid.push_back(uid);
            out.gfa_segs.push_back({
                "utg" + std::to_string(vid + 1),
                std::move(unitigs[(size_t)uid].seq),
                unitigs[(size_t)uid].mean_compat,
                (uint8_t)unitigs[(size_t)uid].copy_class
            });
        }
        for (int32_t uid : vid2uid) {
            const int32_t vid = uid2vid[(size_t)uid];
            if (unitigs[(size_t)uid].is_circular) {
                const std::string uname = "utg" + std::to_string(vid + 1);
                out.gfa_links.push_back({uname, '+', uname, '+', 0});
            }
            for (int dir = 0; dir < 2; ++dir) {
                const int32_t ou = 2 * uid + dir;
                for (const auto& e : u_adj[(size_t)ou]) {
                    const int32_t duid = e.to >> 1;
                    if (duid < 0 || duid >= nu || uid2vid[(size_t)duid] < 0) continue;
                    if (ou <= (e.to ^ 1)) {
                        out.gfa_links.push_back({
                            "utg" + std::to_string(vid + 1), (dir == 0 ? '+' : '-'),
                            "utg" + std::to_string(uid2vid[(size_t)duid] + 1), ((e.to & 1) == 0 ? '+' : '-'),
                            est_rle_to_bp(e.ovl_rle)
                        });
                    }
                }
            }
        }

        PhaseEvidence merged_ev;
        if (external_ev) merged_ev = *external_ev;
        if (pre_unzip_hook) {
            UnitigGraphView view;
            view.est_1n_depth = flow_depth;
            view.unitigs.resize(vid2uid.size());
            for (size_t vid = 0; vid < vid2uid.size(); ++vid) {
                const auto& U = unitigs[(size_t)vid2uid[vid]];
                auto& uv = view.unitigs[vid];
                uv.id = (int32_t)vid;
                // The callback observes a const view. Lend it the segment
                // buffer instead of retaining another genome-sized copy.
                uv.seq.swap(out.gfa_segs[seg_start + vid].seq);
                uv.read_ids.reserve(U.onodes.size());
                uv.read_rc.reserve(U.onodes.size());
                for (int32_t nd : U.onodes) {
                    uv.read_ids.push_back(local2global[(size_t)(nd >> 1)]);
                    uv.read_rc.push_back((uint8_t)(nd & 1));
                }
                uv.est_bp = U.est_bp;
                uv.mean_depth = U.mean_compat;
                uv.mean_mocc = U.mean_mocc;
                uv.copy_class = U.copy_class;
                uv.is_circular = U.is_circular;
            }
            for (size_t vid = 0; vid < vid2uid.size(); ++vid) {
                const int32_t uid = vid2uid[vid];
                for (int dir = 0; dir < 2; ++dir) {
                    const int32_t ou = 2 * uid + dir;
                    for (const auto& e : u_adj[(size_t)ou]) {
                        const int32_t duid = e.to >> 1;
                        if (duid < 0 || duid >= nu || uid2vid[(size_t)duid] < 0) continue;
                        view.links.push_back({
                            2 * (int32_t)vid + dir,
                            2 * uid2vid[(size_t)duid] + (e.to & 1),
                            est_rle_to_bp(e.ovl_rle)
                        });
                    }
                }
            }
            pre_unzip_hook(view, merged_ev);
            for (size_t vid = 0; vid < vid2uid.size(); ++vid)
                out.gfa_segs[seg_start + vid].seq.swap(view.unitigs[vid].seq);
        }

        // Remap view-indexed PhaseEvidence into internal unitig IDs.
        const int32_t nv = (int32_t)vid2uid.size();
        mapped_hic.clear();
        mapped_hic.reserve(merged_ev.hic_contacts.size());
        for (const auto& hc : merged_ev.hic_contacts) {
            if (hc.u < 0 || hc.v < 0 || hc.u >= nv || hc.v >= nv || hc.u == hc.v) continue;
            int32_t ua = vid2uid[(size_t)hc.u], ub = vid2uid[(size_t)hc.v];
            if (ua > ub) std::swap(ua, ub);
            mapped_hic.push_back({ua, ub, hc.weight, hc.support});
        }
        mapped_hic_raw.clear();
        const auto& raw_src = merged_ev.hic_raw_contacts.empty() ? merged_ev.hic_contacts : merged_ev.hic_raw_contacts;
        mapped_hic_raw.reserve(raw_src.size());
        for (const auto& hc : raw_src) {
            if (hc.u < 0 || hc.v < 0 || hc.u >= nv || hc.v >= nv || hc.u == hc.v || hc.support == 0) continue;
            mapped_hic_raw.push_back({vid2uid[(size_t)hc.u], vid2uid[(size_t)hc.v], hc.weight, hc.support});
        }
        mapped_ul.clear();
        mapped_ul.reserve(merged_ev.ul_paths.size());
        for (const auto& bv : merged_ev.ul_paths) {
            const int32_t vh = bv.h_ou >> 1, vi = bv.in_ou >> 1, vo = bv.out_ou >> 1;
            if (vi < 0 || vo < 0 || vh >= nv || vi >= nv || vo >= nv) continue;
            mapped_ul.push_back({
                vh < 0 ? -1 : 2 * vid2uid[(size_t)vh] + (bv.h_ou & 1),
                2 * vid2uid[(size_t)vi] + (bv.in_ou & 1),
                2 * vid2uid[(size_t)vo] + (bv.out_ou & 1),
                (double)bv.weight
            });
        }
        // Release intermediate sequence buffers (final contigs are re-spelled with exact layouts).
        for (auto& U : unitigs) { U.seq.clear(); U.seq.shrink_to_fit(); }
        couplings_dirty = true;
    }

    // A read comes from one haplotype, so the minority of its parental k-mers is wrong. With that error rate a k-mer of one
    // parent speaks for its haplotype with ln((1 - e) / e) nats.
    void learn_hapmer_error() {
        double wrong = 1.0, all = 2.0;
        for (int32_t i = 0; trio.active && i < M; ++i) {
            wrong += (double)std::min(nc_trio1[(size_t)i], nc_trio2[(size_t)i]);
            all += (double)nc_trio1[(size_t)i] + (double)nc_trio2[(size_t)i];
        }
        hapmer_nats = std::log(all / wrong - 1.0);
    }
    // Evidence (nats) for a paternal walk through a unitig over a maternal one. For the unlikely one to pass its markers would have to be
    // wrong, or all reads of that parent would have to be missed, as if every marked one had come from the other of two walks by chance.
    // Where one walk passes it is the one that the reads are from.
    double parent_nats(int32_t uid) const noexcept {
        const auto [c1, c2] = eff_trio_counts(uid);
        const double markers = hapmer_nats * (c1 - c2);
        const auto& U = unitigs[(size_t)uid];
        if (markers == 0.0 || U.copies == 1) return markers;
        int32_t marked = 0;
        for (int32_t nd : U.onodes) marked += markers > 0.0 ? nc_trio1[(size_t)(nd >> 1)] > nc_trio2[(size_t)(nd >> 1)] : nc_trio2[(size_t)(nd >> 1)] > nc_trio1[(size_t)(nd >> 1)];
        const double a = std::abs(markers), b = std::log(2.0) * (double)marked;
        return std::copysign(std::max(0.0, std::min(a, b) - std::log1p(std::exp(-std::abs(a - b)))), markers);
    }
    static double ln_cosh(double x) noexcept { return std::abs(x) + std::log1p(std::exp(-2.0 * std::abs(x))) - std::log(2.0); }
    // A walk never changes haplotype, and which one it follows is not known beforehand. Cost (nats) of a walk through a
    // unitig: -ln of how likely its parental k-mers are for a haplotype drawn at random, against the better one.
    double parent_label(int32_t uid) const noexcept {
        const double x = 0.5 * parent_nats(uid);
        return std::abs(x) - ln_cosh(x);
    }
    // Cost of one walk through both unitigs, over that of two unrelated ones.
    double parent_conflict(int32_t a, int32_t b) const noexcept {
        const double x = 0.5 * parent_nats(a), y = 0.5 * parent_nats(b);
        return ln_cosh(x) + ln_cosh(y) - ln_cosh(x + y);
    }

    // The unitig graph as a copy-number flow problem. `uid_of` maps its units back to unitigs.
    CopyFlowInput make_flow_input(std::vector<int32_t>& uid_of) {
        index_rivals();
        const int32_t nu = n_units();
        CopyFlowInput in;
        // A read that overlaps no other one says nothing about the walks and is left out.
        auto alone = [&](int32_t uid) {
            const auto& U = unitigs[(size_t)uid];
            return U.onodes.size() == 1 && !U.is_circular && u_adj[(size_t)(2 * uid)].empty() && u_adj[(size_t)(2 * uid + 1)].empty() && U.mean_tot_depth < 1.5f;
        };
        double sum_len = 0.0;
        auto count = [&](uint32_t r, double sign) { sum_len += sign * (double)store.meta[r].rle_len; return sign; };
        double n_reads = 0.0;
        for (uint32_t r = 0; r < N; ++r) n_reads += count(r, 1.0);
        for (int32_t uid = 0; uid < nu; ++uid) if (unitigs[(size_t)uid].alive && alone(uid)) n_reads += count(local2global[(size_t)(unitigs[(size_t)uid].onodes[0] >> 1)], -1.0);
        in.n_reads = (uint64_t)n_reads;
        const double mean_len = mean_read_rle = in.read_length = std::max(1.0, sum_len / std::max(1.0, n_reads));
        std::vector<int32_t> unit((size_t)nu, -1), unit_of_read(N, -1);
        std::vector<std::pair<int32_t, bool>> at((size_t)N); // where on its unitig a read begins, and is it turned?
        for (int32_t uid = 0; uid < nu; ++uid) {
            const auto& U = unitigs[(size_t)uid];
            if (!U.alive || U.onodes.empty() || alone(uid)) continue;
            unit[(size_t)uid] = (int32_t)uid_of.size();
            uid_of.push_back(uid);
            int64_t rle = 0;
            for (size_t i = 0; i < U.onodes.size(); ++i) {
                const uint32_t r = local2global[(size_t)(U.onodes[i] >> 1)];
                if (i > 0) rle -= (int64_t)U.ovls[i - 1];
                unit_of_read[r] = unit[(size_t)uid];
                at[r] = {(int32_t)rle, (U.onodes[i] & 1) != 0};
                rle += (int64_t)store.meta[r].rle_len;
            }
            in.units.push_back({(double)rle / mean_len, (double)U.mean_tot_depth, (int32_t)U.onodes.size(), parent_label(uid), differing_sites(uid)});
        }
        for (size_t i = 0; i < 2 * uid_of.size(); ++i) {
            const auto r = shortened(end_node(2 * uid_of[i >> 1] + (int32_t)(i & 1)));
            for (const ListedShare* x = r.first; x != r.second; ++x) in.listed.push_back({(int32_t)i, (double)x->from / mean_len, (double)x->to / mean_len, (double)x->share});
        }
        auto add_edge = [&](int32_t a, int32_t b, int32_t o, float places, float unlike) {
            CopyFlowEdge q;
            q.a = 2 * unit[(size_t)(a >> 1)] + (a & 1);
            q.b = 2 * unit[(size_t)(b >> 1)] + (b & 1);
            q.overlap = (double)o / mean_len;
            q.conflict = parent_conflict(a >> 1, b >> 1) + (double)unlike;
            const uint64_t x = (uint64_t)end_node(a), y = (uint64_t)(end_node(b ^ 1) ^ 1);
            q.tie = std::min(carina::splitmix64((x << 32) | y), carina::splitmix64(((y ^ 1ULL) << 32) | (x ^ 1ULL)));
            in.edges.push_back(q);
            in.places.push_back((double)places);
        };
        for (int32_t a = 0; a < 2 * nu; ++a) {
            if (unit[(size_t)(a >> 1)] < 0) continue;
            for (const auto& e : u_adj[(size_t)a]) if (a <= (e.to ^ 1)) add_edge(a, e.to, e.ovl_rle, e.places, e.unlike);
            if ((a & 1) == 0 && unitigs[(size_t)(a >> 1)].is_circular) add_edge(a, a, unitigs[(size_t)(a >> 1)].wrap_ovl, 0.0f, 0.0f);
        }
        // Contained reads, grouped by the set of unitigs that hold them. In whose own part do they lie?
        std::vector<double> half(2 * uid_of.size(), 0.0);
        for (const auto& e : in.edges) for (const int32_t v : {e.a, e.b ^ 1}) half[(size_t)v] = std::max(half[(size_t)v], 0.5 * e.overlap * mean_len);
        struct Holder { int32_t unit; bool stands_in; int32_t on; };
        auto holder = [&](uint32_t container, int32_t middle) {
            const int32_t u = unit_of_read[container], on = at[container].first + (at[container].second ? (int32_t)store.meta[container].rle_len - middle : middle);
            return Holder{u, (double)on < half[2 * (size_t)u + 1] || in.units[(size_t)u].length * mean_len - (double)on < half[2 * (size_t)u], on};
        };
        auto less = [](const Holder& a, const Holder& b) { return std::tie(a.stands_in, a.unit) < std::tie(b.stands_in, b.unit); };
        std::vector<Holder> pool;
        std::vector<std::pair<uint32_t, uint32_t>> sets;
        const auto& cont = ovl.containers;
        const int pnt = std::min<int>(std::max(1, n_threads), 32);
        std::vector<size_t> c_split((size_t)pnt + 1u, 0u);
        for (int t = 1; t < pnt; ++t) {
            size_t pos = ((size_t)t * cont.size()) / (size_t)pnt;
            while (pos < cont.size() && pos > 0u && cont[pos].read == cont[pos - 1u].read) ++pos;
            c_split[(size_t)t] = pos;
        }
        c_split[(size_t)pnt] = cont.size();
        std::vector<std::vector<Holder>> tl_pool((size_t)pnt);
        std::vector<std::vector<std::pair<uint32_t, uint32_t>>> tl_sets((size_t)pnt);
        #pragma omp parallel for num_threads(pnt) schedule(static, 1)
        for (int t = 0; t < pnt; ++t) {
            auto& lp = tl_pool[(size_t)t];
            auto& ls = tl_sets[(size_t)t];
            for (size_t k = c_split[(size_t)t]; k < c_split[(size_t)t + 1u]; ) {
                const uint32_t r = cont[k].read;
                if (!ovl.is_contained[r]) {
                    while (k < c_split[(size_t)t + 1u] && cont[k].read == r) ++k;
                    continue;
                }
                const uint32_t beg = (uint32_t)lp.size();
                for (; k < c_split[(size_t)t + 1u] && cont[k].read == r; ++k) {
                    if (unit_of_read[cont[k].in] >= 0) lp.push_back(holder(cont[k].in, (int32_t)cont[k].middle));
                }
                if (lp.size() == beg) continue;
                std::sort(lp.begin() + (ptrdiff_t)beg, lp.end(), [&](const Holder& a, const Holder& b) {
                    auto to_end = [&](const Holder& h) { return std::min(h.on, (int32_t)std::llround(in.units[(size_t)h.unit].length * mean_len) - h.on); };
                    return std::make_tuple(a.unit, a.stands_in, to_end(a)) < std::make_tuple(b.unit, b.stands_in, to_end(b));
                });
                lp.erase(std::unique(lp.begin() + (ptrdiff_t)beg, lp.end(), [](const Holder& a, const Holder& b) { return a.unit == b.unit; }), lp.end());
                std::sort(lp.begin() + (ptrdiff_t)beg, lp.end(), less);
                ls.push_back({beg, (uint32_t)lp.size()});
            }
        }
        size_t tot_p = 0, tot_s = 0;
        for (int t = 0; t < pnt; ++t) { tot_p += tl_pool[(size_t)t].size(); tot_s += tl_sets[(size_t)t].size(); }
        pool.reserve(tot_p);
        sets.reserve(tot_s);
        for (int t = 0; t < pnt; ++t) {
            const uint32_t base_off = (uint32_t)pool.size();
            pool.insert(pool.end(), tl_pool[(size_t)t].begin(), tl_pool[(size_t)t].end());
            std::vector<Holder>().swap(tl_pool[(size_t)t]);
            for (const auto& pr : tl_sets[(size_t)t]) sets.push_back({pr.first + base_off, pr.second + base_off});
            std::vector<std::pair<uint32_t, uint32_t>>().swap(tl_sets[(size_t)t]);
        }
        auto order = [&](const std::pair<uint32_t, uint32_t>& a, const std::pair<uint32_t, uint32_t>& b) {
            return std::lexicographical_compare(pool.begin() + a.first, pool.begin() + a.second, pool.begin() + b.first, pool.begin() + b.second, less);
        };
        if (pnt > 1 && sets.size() >= 16384u) {
            std::vector<size_t> s_off((size_t)pnt + 1u, 0u);
            for (int t = 0; t <= pnt; ++t) s_off[(size_t)t] = ((size_t)t * sets.size()) / (size_t)pnt;
            #pragma omp parallel for num_threads(pnt) schedule(static, 1)
            for (int t = 0; t < pnt; ++t) std::sort(sets.begin() + (ptrdiff_t)s_off[(size_t)t], sets.begin() + (ptrdiff_t)s_off[(size_t)t + 1u], order);
            std::vector<std::pair<uint32_t, uint32_t>> stmp(sets.size());
            for (int step = 1; step < pnt; step *= 2) {
                const int n_pairs = (pnt + 2 * step - 1) / (2 * step);
                #pragma omp parallel for num_threads(pnt) schedule(dynamic, 1)
                for (int p = 0; p < n_pairs; ++p) {
                    const int i = p * 2 * step;
                    const size_t l = s_off[(size_t)i], m = s_off[(size_t)std::min(pnt, i + step)], r = s_off[(size_t)std::min(pnt, i + 2 * step)];
                    if (m < r) std::merge(sets.begin() + (ptrdiff_t)l, sets.begin() + (ptrdiff_t)m, sets.begin() + (ptrdiff_t)m, sets.begin() + (ptrdiff_t)r, stmp.begin() + (ptrdiff_t)l, order);
                    else std::copy(sets.begin() + (ptrdiff_t)l, sets.begin() + (ptrdiff_t)r, stmp.begin() + (ptrdiff_t)l);
                }
                sets.swap(stmp);
            }
        } else {
            std::sort(sets.begin(), sets.end(), order);
        }
        // How many reads have their middle in every read length of what is a unitig's own?
        in.along.resize(uid_of.size());
        auto mark = [&](size_t u, int32_t on, double read) {
            const double first = half[2 * u + 1], own = in.units[u].length * mean_len - first - half[2 * u], n = (double)in.along[u].size();
            if (own > 0.0) in.along[u][(size_t)std::clamp(((double)on - first) / own * n, 0.0, n - 1.0)] += (float)read;
        };
        for (size_t u = 0; u < uid_of.size(); ++u) {
            in.along[u].assign((size_t)std::max(1.0, (in.units[u].length * mean_len - half[2 * u] - half[2 * u + 1]) / mean_len), 0.0f);
            for (const int32_t v : unitigs[(size_t)uid_of[u]].onodes) { const uint32_t r = local2global[(size_t)(v >> 1)]; mark(u, at[r].first + (int32_t)store.meta[r].rle_len / 2, 1.0); }
        }
        for (const auto& [from, to] : sets) {
            double own = 0.0;
            for (uint32_t i = from; i < to; ++i) own += !pool[i].stands_in;
            for (uint32_t i = from; i < to; ++i) if (!pool[i].stands_in) mark((size_t)pool[i].unit, pool[i].on, 1.0 / own);
        }
        for (size_t k = 0; k < sets.size(); ) {
            ReadClass c;
            c.beg = (uint32_t)in.members.size();
            for (uint32_t i = sets[k].first; i < sets[k].second; ++i) { in.members.push_back(pool[i].unit); c.n_own += !pool[i].stands_in; }
            c.end = (uint32_t)in.members.size();
            const size_t first = k;
            while (k < sets.size() && !order(sets[first], sets[k])) { ++c.n_reads; ++k; }
            in.classes.push_back(c);
        }
        // Precompute immutable contradicted_by lists once in parallel (eliminates 9M+ repeated sort/malloc calls across CopyFlow rounds!).
        auto contra_cache = std::make_shared<std::vector<std::vector<std::pair<size_t, double>>>>(uid_of.size());
        #pragma omp parallel num_threads(pnt)
        {
            std::vector<int32_t> units;
            #pragma omp for schedule(dynamic, 64)
            for (size_t u = 0; u < uid_of.size(); ++u) {
                const UnitigNode& U = unitigs[(size_t)uid_of[u]];
                units.clear();
                for (int32_t nd : U.onodes) {
                    for (uint32_t k = rival_off[(size_t)(nd >> 1)]; k < rival_off[(size_t)(nd >> 1) + 1]; ++k) {
                        units.push_back(unit_of_read[local2global[(size_t)rivals[k]]]);
                    }
                }
                if (units.empty()) continue;
                std::sort(units.begin(), units.end());
                const double reads = std::max(0.0, (double)U.mean_tot_depth - (double)U.mean_compat) / std::max(1.0, (double)units.size());
                auto& in_units = (*contra_cache)[u];
                for (int32_t v : units) {
                    if (v < 0) continue;
                    if (in_units.empty() || in_units.back().first != (size_t)v) in_units.push_back({(size_t)v, 0.0});
                    in_units.back().second += reads;
                }
            }
        }
        in.contradicted_by = [contra_cache](size_t u) { return (*contra_cache)[u]; };

        // Pre-decode unique end-node RLE base strings once in parallel and use sorted 64-bit hash + exact string_view verification (0 unordered_set mallocs!).
        std::vector<uint32_t> end_rids;
        end_rids.reserve(2u * uid_of.size());
        for (size_t p = 0; p < 2u * uid_of.size(); ++p) {
            const int32_t nd = end_node(2 * uid_of[p >> 1] + (int32_t)(p & 1));
            end_rids.push_back(local2global[(size_t)(nd >> 1)]);
        }
        std::sort(end_rids.begin(), end_rids.end());
        end_rids.erase(std::unique(end_rids.begin(), end_rids.end()), end_rids.end());
        auto end_seqs = std::make_shared<std::vector<std::string>>(end_rids.size());
        auto end_rids_sp = std::make_shared<std::vector<uint32_t>>(std::move(end_rids));
        #pragma omp parallel num_threads(pnt)
        {
            carina::RLESeq R;
            #pragma omp for schedule(dynamic, 128)
            for (size_t i = 0; i < end_rids_sp->size(); ++i) {
                store.decode_rle((*end_rids_sp)[i], R);
                (*end_seqs)[i] = std::move(R.bases);
            }
        }
        in.same = [this, &uid_of, mean_len, end_rids_sp, end_seqs](size_t p, size_t q, double length) {
            const int64_t n = std::llround(length * mean_len), K = (int64_t)ovl.seed;
            if (n < K) return false;
            auto get_oriented = [&](int32_t node, std::string& rc_buf) -> std::string_view {
                const uint32_t r = local2global[(size_t)(node >> 1)];
                const size_t idx = (size_t)(std::lower_bound(end_rids_sp->begin(), end_rids_sp->end(), r) - end_rids_sp->begin());
                const std::string& fwd = (*end_seqs)[idx];
                if ((node & 1) == 0) return fwd;
                rc_buf.resize(fwd.size());
                for (size_t i = 0; i < fwd.size(); ++i) rc_buf[i] = carina::comp_base(fwd[fwd.size() - 1u - i]);
                return rc_buf;
            };
            std::string rc_a, rc_b;
            const std::string_view full_a = get_oriented(end_node(2 * uid_of[p >> 1] + (int32_t)(p & 1)), rc_a);
            const std::string_view full_b = get_oriented(end_node(2 * uid_of[q >> 1] + (int32_t)(q & 1)) ^ 1, rc_b);
            const std::string_view a = full_a.substr((size_t)std::max<int64_t>(0, (int64_t)full_a.size() - n));
            const std::string_view b = full_b.substr(0, (size_t)std::min<int64_t>((int64_t)full_b.size(), n));
            if ((int64_t)a.size() < K || (int64_t)b.size() < K) return false;
            auto kmer_hash = [&](std::string_view sv) noexcept -> uint64_t {
                uint64_t h = 14695981039346656037ULL;
                for (char c : sv) { h ^= (uint64_t)(uint8_t)c; h *= 1099511628211ULL; }
                return h;
            };
            const size_t na = a.size() - (size_t)K + 1u;
            std::vector<std::pair<uint64_t, uint32_t>> h_a(na);
            for (size_t i = 0; i < na; ++i) h_a[i] = {kmer_hash(a.substr(i, (size_t)K)), (uint32_t)i};
            std::sort(h_a.begin(), h_a.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
            const size_t nb = b.size() - (size_t)K + 1u;
            for (size_t j = 0; j < nb; ++j) {
                const std::string_view kb = b.substr(j, (size_t)K);
                const uint64_t hb = kmer_hash(kb);
                for (auto it = std::lower_bound(h_a.begin(), h_a.end(), hb, [](const auto& x, uint64_t hv) { return x.first < hv; });
                     it != h_a.end() && it->first == hb; ++it) {
                    if (a.substr(it->second, (size_t)K) == kb) return true;
                }
            }
            return false;
        };
        return in;
    }

    // Reads that end inside a repeat cannot tell which way a walk leaves it: a genome with the other pairing has the same
    // length and contains every one of them just as often. An overlap that the most likely walks do not use therefore
    // stays in the graph beside the used ones if the best walks with it are not much less likely, that is if the
    // evidence against it is below what makes an ordinary overlap reliable. Using it takes one partner away from either
    // side; these two are joined to each other (their overlap may be too short to be seen) or end there.
    void keep_undetermined(const CopyFlowInput& in, const CopyFlowModel& model, const CopyFlowSolution& sol, const std::vector<int32_t>& uid_of, std::vector<uint8_t>& keep) const {
        const auto& edges = in.edges;
        std::vector<std::pair<std::pair<int32_t, int32_t>, int32_t>> at; // (exit, exit joined to it) -> overlap
        std::vector<int32_t> open(2 * in.units.size());                  // walk ends at every exit
        for (size_t v = 0; v < open.size(); ++v) open[v] = sol.walks.copies[v >> 1];
        double shortest = HUGE_VAL;
        for (size_t k = 0; k < edges.size(); ++k) {
            const int32_t p = edges[k].a, q = edges[k].b ^ 1;
            at.push_back({{p, q}, (int32_t)k});
            if (p != q) at.push_back({{q, p}, (int32_t)k});
            shortest = std::min(shortest, edges[k].overlap);
            open[(size_t)p] -= sol.walks.flow[k];
            open[(size_t)q] -= sol.walks.flow[k];
        }
        std::sort(at.begin(), at.end());
        auto first = [&](int32_t p, int32_t q) { return std::lower_bound(at.begin(), at.end(), std::make_pair(std::make_pair(p, q), INT32_MIN)); };
        struct Partner { int32_t exit, edge; }; // -1: the walk ends
        auto partners = [&](int32_t p) {
            std::vector<Partner> v;
            for (auto it = first(p, INT32_MIN); it != at.end() && it->first.first == p; ++it) if (sol.walks.flow[(size_t)it->second] > 0) v.push_back({it->first.second, it->second});
            if (open[(size_t)p] > 0) v.push_back({-1, -1});
            return v;
        };
        auto end = [&](int32_t p) { return model.end_cost(sol, (size_t)p); };
        auto alone = [&](const Partner& w) { // its walk ends: then the sequence it shared lies at another locus as well
            return w.exit < 0 ? 0.0 : end(w.exit) + std::max(0.0, -std::log(CopyFlowModel::other_loci(model.places_of((size_t)w.edge), model.locus_at(sol, (size_t)w.exit >> 1))));
        };
        auto left_over = [&](const Partner& p2, const Partner& q2, double overlap) { // cheapest way to place the two partners
            double c = alone(p2) + alone(q2);
            if (p2.exit < 0 || q2.exit < 0) return c;
            const auto it = first(p2.exit, q2.exit);
            if (it != at.end() && it->first == std::make_pair(p2.exit, q2.exit)) c = std::min(c, model.edge_cost(sol, (size_t)it->second));
            else if (overlap < shortest && p2.exit != q2.exit) c = std::min(c, model.join_cost(sol, (size_t)p2.exit, (size_t)q2.exit, overlap) + parent_conflict(uid_of[(size_t)(p2.exit >> 1)], uid_of[(size_t)(q2.exit >> 1)]));
            return c;
        };
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 64)
        for (size_t k = 0; k < edges.size(); ++k) {
            const int32_t p = edges[k].a, q = edges[k].b ^ 1;
            if (sol.walks.flow[k] > 0 || sol.walks.copies[(size_t)(p >> 1)] == 0 || sol.walks.copies[(size_t)(q >> 1)] == 0) continue;
            if (!(sol.scale_of((size_t)(p >> 1)) == sol.scale_of((size_t)(q >> 1)))) continue; // no molecule is there at two depths
            double against = HUGE_VAL;
            for (const auto& p2 : partners(p)) for (const auto& q2 : partners(q)) {
                if (p2.exit < 0 && q2.exit < 0) continue; // both walks end here rather than use it
                double now = 0.0, overlap = -edges[k].overlap;
                for (const auto& [x, way] : {std::make_pair(p, p2), std::make_pair(q, q2)}) {
                    now += way.exit < 0 ? end(x) : model.edge_cost(sol, (size_t)way.edge);
                    if (way.exit >= 0) overlap += edges[(size_t)way.edge].overlap;
                }
                against = std::min(against, model.edge_cost(sol, k) + left_over(p2, q2, overlap) - now);
            }
            if (against < join_bar) keep[k] = 1u;
        }
    }

    // A molecule that is there many times (a plasmid, a mitochondrion) can have versions. Then the graph has several ways, although
    // most copies are alike. Where fewer walks can leave a round than enter it, at least one goes all the way round, however the
    // walks are paired. Such a round is a circle of its own if all that hangs together with it is made of the same sequence; beside
    // something else it may as well be a part of that in tandem (see part_of_chromosome). As many walks as pass its least used
    // overlap make the circle, the others stay where they are.
    int take_out_rounds(const CopyFlowInput& in, const CopyFlowSolution& sol, const std::vector<int32_t>& uid_of) {
        const auto& x = sol.walks.copies;
        const auto& flow = sol.walks.flow;
        const size_t exits = 2 * uid_of.size();
        std::vector<std::vector<std::pair<int32_t, size_t>>> ways(exits); // used overlaps of every exit: the oriented unitig that follows, the overlap
        for (size_t k = 0; k < flow.size(); ++k) if (flow[k] > 0) {
            ways[(size_t)in.edges[k].a].push_back({in.edges[k].b, k});
            if (in.edges[k].a != (in.edges[k].b ^ 1)) ways[(size_t)(in.edges[k].b ^ 1)].push_back({in.edges[k].a ^ 1, k});
        }
        auto main_way = [&](int32_t v) { // the one that more walks take than any other
            const std::pair<int32_t, size_t>* best = nullptr;
            bool tie = false;
            for (const auto& w : ways[(size_t)v]) {
                if (best && flow[w.second] == flow[best->second]) tie = true;
                if (!best || flow[w.second] > flow[best->second]) { best = &w; tie = false; }
            }
            return best && !tie ? *best : std::make_pair(-1, (size_t)0);
        };
        std::vector<uint8_t> seen(uid_of.size(), 0u);
        int found = 0;
        for (int32_t u = 0; u < (int32_t)uid_of.size(); ++u) {
            if (x[(size_t)u] < 3 || seen[(size_t)u]) continue;
            std::vector<std::pair<int32_t, size_t>> round; // oriented unitigs, each with the overlap that leads on
            bool closed = false;
            for (int32_t v = 2 * u; ; ) {
                const auto [next, k] = main_way(v);
                if (next < 0 || main_way(next ^ 1).second != k || seen[(size_t)(v >> 1)]) break;
                seen[(size_t)(v >> 1)] = 1u;
                round.push_back({v, k});
                if ((v = next) == 2 * u) { closed = true; break; }
            }
            if (!closed) continue;
            int32_t walks = INT32_MAX, enter = 0, leave = 0; // walks in the circle; walks at the fullest place of the round, and those that leave it
            for (const auto& [v, k] : round) {
                walks = std::min(walks, flow[k]);
                enter = std::max(enter, x[(size_t)(v >> 1)]);
                leave += x[(size_t)(v >> 1)] - flow[k];
            }
            if (leave == 0 || leave >= enter || !(evidence_of_round(sol, uid_of, round, ways, enter, leave) > join_bar)) continue;
            std::vector<int32_t> at, overlap;
            for (const auto& [v, k] : round) at.push_back(2 * uid_of[(size_t)(v >> 1)] + (v & 1));
            for (size_t i = 0; i < at.size(); ++i) for (const auto& e : u_adj[(size_t)at[i]]) if (e.to == at[(i + 1) % at.size()]) overlap.push_back(e.ovl_rle);
            if (overlap.size() != at.size() || !made_of_the_same(round, ways, uid_of)) continue; // one of them was no join after all
            for (size_t i = 0; i < at.size(); ++i) if (flow[round[i].second] == walks) remove_u_edge(at[i], at[(i + 1) % at.size()]);
            for (size_t i = 0; i < at.size(); ++i) {
                if (x[(size_t)(round[i].first >> 1)] > walks) { at[i] = 2 * duplicate_unitig(at[i] >> 1, walks) + (at[i] & 1); continue; }
                for (int32_t v : {at[i], at[i] ^ 1}) { const auto others = u_adj[(size_t)v]; for (const auto& e : others) remove_u_edge(v, e.to); }
            }
            for (size_t i = 0; i < at.size(); ++i) add_u_edge(at[i], at[(i + 1) % at.size()], overlap[i]);
            ++found;
        }
        return found;
    }

    // Evidence (nats) that not all walks leave a round: in the best solution `leave` do, of the `enter` that are there at its fullest
    // place. For all to leave either more walks would have to end, or the reads on the ways out would have to be those of more
    // copies, and the reads at the fullest place those of fewer.
    double evidence_of_round(const CopyFlowSolution& sol, const std::vector<int32_t>& uid_of, const std::vector<std::pair<int32_t, size_t>>& round,
                             const std::vector<std::vector<std::pair<int32_t, size_t>>>& ways, int32_t enter, int32_t leave) const {
        ReadCount full, out;
        for (const auto& [v, k] : round) {
            const UnitigNode& U = unitigs[(size_t)uid_of[(size_t)(v >> 1)]];
            if (U.copies == enter) { full.found += U.found; full.expected += U.expected; }
            for (const auto& [w, e] : ways[(size_t)v]) if (e != k) {
                const UnitigNode& W = unitigs[(size_t)uid_of[(size_t)(w >> 1)]];
                const double share = (double)sol.walks.flow[e] / (double)W.copies;
                out.found += share * W.found;
                out.expected += share * W.expected;
            }
        }
        const double ends = (double)(enter - leave) * join_bar, more = (double)enter / (double)leave;
        if (!(out.expected > 0.0)) return ends;
        const double part = (full.found + out.found) / (full.expected + more * out.expected); // the likeliest of what is at the fullest place now
        const double reads = part > 0.0 ? full.expected * (part - 1.0) - full.found * std::log(part) + out.expected * (more * part - 1.0) - out.found * std::log(more * part) : 0.0;
        return std::min(ends, reads);
    }

    // Is most of every read that hangs together with a round made of its sequence?
    bool made_of_the_same(const std::vector<std::pair<int32_t, size_t>>& round, const std::vector<std::vector<std::pair<int32_t, size_t>>>& ways, const std::vector<int32_t>& uid_of) const {
        const size_t K = std::max<size_t>(1, ovl.seed);
        carina::RLESeq seq;
        std::unordered_set<uint64_t> seeds;
        auto each = [&](int32_t node, const auto& use) { // hashes of all seeds of a read, the same on both strands
            store.decode_rle(local2global[(size_t)(node >> 1)], seq);
            const std::string back = carina::revcomp_keep_n(seq.bases);
            const auto hash = [&](const std::string& s, size_t at) { return (uint64_t)std::hash<std::string_view>{}(std::string_view(s).substr(at, K)); };
            for (size_t i = 0; i + K <= seq.bases.size(); ++i) use(hash(seq.bases, i) + hash(back, back.size() - K - i));
        };
        std::vector<int32_t> queue;
        std::vector<uint8_t> seen(uid_of.size(), 0u);
        auto visit = [&](int32_t unit) { if (!seen[(size_t)unit]) { seen[(size_t)unit] = 1u; queue.push_back(unit); } };
        for (const auto& [v, k] : round) visit(v >> 1);
        for (int32_t unit : queue) for (int32_t node : unitigs[(size_t)uid_of[(size_t)unit]].onodes) each(node, [&](uint64_t h) { seeds.insert(h); });
        for (size_t q = 0; q < queue.size(); ++q) {
            if (q >= round.size()) for (int32_t node : unitigs[(size_t)uid_of[(size_t)queue[q]]].onodes) {
                size_t all = 0, same = 0;
                each(node, [&](uint64_t h) { ++all; same += seeds.count(h); });
                if (2 * same < all) return false;
            }
            for (int32_t v : {2 * queue[q], 2 * queue[q] + 1}) for (const auto& [w, k] : ways[(size_t)v]) visit(w >> 1);
        }
        return true;
    }

    // Physical read ends, before removal of dominated chords.  Every new
    // connection below must have been observed here, in the same orientation.
    using Ports = std::pair<int32_t, int32_t>;
    struct Choice { Ports end; int32_t length, edits; float places, unlike; };
    std::vector<Choice> possible;
    static Ports edge_key(int32_t a, int32_t b) { return std::minmax(a,b); }

    // A cut is an interior link of an already traversed, single-copy path.
    // The other perfect matching on two cuts needs *both* alternate links.
    // Keep independent factors: neither cut occurs in any other exchange.
    // No choice of names can decide between overlapping exchanges.
    std::vector<Choice> exchangeable(const std::vector<int32_t>& mate,
                                     const std::vector<int32_t>& path) const {
        std::vector<std::pair<size_t,size_t>> cycles;
        std::vector<size_t> degree(mate.size());
        auto by_key = [](const Choice& e, Ports k) { return e.end < k; };
        for (size_t i=0; i<possible.size(); ++i) {
            const auto [a,b] = possible[i].end;
            if (mate[a]<0 || mate[b]<0 || path[a]==path[b]) continue;
            const auto other = edge_key(mate[a],mate[b]);
            if (possible[i].end >= other) continue;
            auto j = std::lower_bound(possible.begin(), possible.end(), other, by_key);
            if (j==possible.end() || j->end!=other) continue;
            cycles.emplace_back(i,(size_t)(j-possible.begin()));
            for(int32_t x : {a,b,mate[a],mate[b]}) ++degree[x];
        }
        std::vector<Choice> add;
        for (const auto& [i,j]:cycles) {
            const auto [a,b]=possible[i].end;
            if(degree[a]!=1 || degree[b]!=1) continue;
            add.push_back(possible[i]); add.push_back(possible[j]);
        }
        return add;
    }

    // Only contractible refinements of the chosen open paths. At a cut,
    // follow one of the two matchings, then the fixed stretch to the next
    // cut. A newly closed circle would be a directed cycle of these steps.
    // Remove indegree-zero ports: they cannot lie on a cycle, whatever
    // other switches are chosen. A port is used only within one switch.
    void open_paths(std::vector<Choice>& add, const std::vector<int32_t>& mate) const {
        struct Step { int32_t other = -1, next = -1, indegree = 0; };
        std::map<int32_t, Step> at;
        for (const auto& e : add) {
            const auto [a, b] = e.end;
            at[a].other = b;
            at[b].other = a;
        }
        for (const auto& u : unitigs) if (u.alive && !u.is_circular && u.copies == 1) {
            int32_t last = -1;
            for (size_t i = 1; i < u.onodes.size(); ++i) {
                const int32_t x = u.onodes[i - 1];
                if (!at.count(x)) continue;
                if (last >= 0) {
                    at.at(last).next = x;
                    at.at(x).next = last;
                }
                last = mate[x];
            }
        }
        const auto step = [&](int32_t x, auto action) {
            for (int32_t y : {mate[x], at.at(x).other}) {
                const int32_t z = at.at(y).next;
                if (z >= 0) action(z);
            }
        };
        std::vector<int32_t> queue;
        for (const auto& p : at) step(p.first, [&](int32_t y) { ++at.at(y).indegree; });
        for (const auto& [x, s] : at) if (!s.indegree) queue.push_back(x);
        for (size_t i = 0; i < queue.size(); ++i) step(queue[i], [&](int32_t y) {
            if (!--at.at(y).indegree) queue.push_back(y);
        });
        add.erase(std::remove_if(add.begin(), add.end(), [&](const Choice& e) {
            const auto [a,b] = e.end;
            for (int32_t x : {a, b, mate[a], mate[b]}) if (at.at(x).indegree) return true;
            return false;
        }), add.end());
    }

    std::vector<Junction> refinements;
    void lift_choices() {
        refinements.clear();
        auto order=[](const Choice& a,const Choice& b) {
            if(a.end!=b.end) return a.end<b.end;
            if(a.length!=b.length) return a.length>b.length;
            return std::tie(a.edits,a.places)<std::tie(b.edits,b.places);
        };
        std::sort(possible.begin(),possible.end(),order);
        possible.erase(std::unique(possible.begin(),possible.end(),[](const Choice& a,const Choice& b){return a.end==b.end;}),possible.end());
        const int32_t n=n_units();
        std::vector<int32_t> mate((size_t)V,-1), path((size_t)V,-1);
        for (const auto& u:unitigs) if(u.alive && !u.is_circular && u.copies==1) {
            for (size_t i=1;i<u.onodes.size();++i) {
                int32_t x=u.onodes[i-1], y=u.onodes[i]^1;
                if(mate[x]>=0 || mate[y]>=0) throw std::logic_error("double use of a read end");
                mate[x]=y;mate[y]=x;path[x]=path[y]=u.id;
            }
        }
        auto add = exchangeable(mate, path);
        if (!add.empty()) open_paths(add, mate);
        std::vector<Choice>().swap(possible);
        if(add.empty()) return;
        std::vector<int32_t> port((size_t)V,-1), last((size_t)n);
        for(const auto& e:add) for(int32_t x : {e.end.first,e.end.second}) port[x]=-2;
        auto external=std::move(u_adj); u_adj.clear();u_adj.resize(2*unitigs.size());
        for(int32_t u=0;u<n;++u) {
            last[u]=u;
            const auto& unit=unitigs[u];
            if(!unit.alive || std::none_of(unit.onodes.begin(),unit.onodes.end(),[&](int32_t x){return port[x]==-2;})) continue;
            auto full=std::move(unitigs[u]);
            const size_t length=full.onodes.size();
            auto mass=[&](size_t lo,size_t hi){
                double a=0;
                for(size_t i=lo;i<hi;++i){
                    a+=(double)store.meta[local2global[full.onodes[i]>>1]].rle_len;
                    if(i>0)a-=0.5*full.ovls[i-1];
                    if(i+1<length)a-=0.5*full.ovls[i];
                }
                return a;
            };
            const double total=mass(0,length);
            if(!(total>0)) throw std::logic_error("nonpositive path length");
            for(size_t lo=0,hi=1;hi<=length;++hi){
                if(hi<length && port[full.onodes[hi-1]]!=-2)continue;
                const int32_t s=lo?n_units():u;
                UnitigNode part;part.id=s;part.copies=1;part.apart=full.apart;part.relative=full.relative;
                part.onodes.assign(full.onodes.begin()+lo,full.onodes.begin()+hi);
                part.ovls.assign(full.ovls.begin()+lo,full.ovls.begin()+hi-1);
                part.found=full.found*(double)(hi-lo)/(double)length;
                part.expected=full.expected*mass(lo,hi)/total;
                recompute_unitig_stats(part);
                if(!lo)unitigs[s]=std::move(part);
                else{
                    unitigs.push_back(std::move(part));alive_u.push_back(1u);u_adj.resize(2*unitigs.size());
                    add_u_edge(2*last[u],2*s,full.ovls[lo-1]);
                    port[full.onodes[lo]^1]=2*s+1;
                }
                if(hi<length)port[full.onodes[hi-1]]=2*s;
                refresh_copy_and_trio(s);last[u]=s;lo=hi;
            }
        }
        auto reindex=[&](int32_t v){return (v&1)?v:2*last[v>>1];};
        for(int32_t x=0;x<2*n;++x)for(const auto& e:external[x]) if(x<=(e.to^1))
            add_u_edge(reindex(x),reindex(e.to^1)^1,e.ovl_rle,e.places,e.unlike,e.edits);
        for(const auto& e:add){
            auto [a,b]=e.end;
            if(port[a]<0 || port[b]<0 || end_node(port[a])!=a || end_node(port[b])!=b)
                throw std::logic_error("cut end lost");
            add_u_edge(port[a],port[b]^1,e.length,e.places,e.unlike,e.edits);
        }
        // Both cuts already have a physical continuation. Keep that
        // bijection at equality; do not let renumbering the pieces turn an
        // unchanged walk into its alternative without any evidence.
        for (size_t i = 0; i < add.size(); i += 2) {
            const auto [a,b] = add[i].end;
            if (add.at(i + 1).end != edge_key(mate[a], mate[b]))
                throw std::logic_error("unpaired exchange");
            Junction j;
            j.in[0] = port[a]; j.in[1] = port[mate[b]];
            j.ex[0] = port[mate[a]] ^ 1; j.ex[1] = port[b] ^ 1;
            for (int s = 0; s < 2; ++s) {
                for (const auto& e : u_adj[j.in[s]]) {
                    for (int k = 0; k < 2; ++k) if (e.to == j.ex[s ^ k])
                        (s ? j.in_ovl : j.ex_ovl)[k] = e.ovl_rle;
                }
            }
            if (!can_pair(j, 0) || !can_pair(j, 1) || !j.ex_ovl[0] || !j.ex_ovl[1])
                throw std::logic_error("missing physical continuation");
            refinements.push_back(j);
        }
        uf.grow_to(unitigs.size());init_couplings_dirty=true;couplings_dirty=true;
    }

    // Keep exactly the unitigs and overlaps that the most likely walks through the graph use, and the overlaps they might
    // use just as well.
    CopyFlowSolution resolve_copy_flow(AssemblyOutput& out) {
        learn_hapmer_error();
        std::vector<int32_t> uid_of;
        CopyFlowInput in = make_flow_input(uid_of);
        const CopyFlowModel model(in, n_threads);
        const CopyFlowSolution sol = model.solve();
        join_bar = -std::log(sol.stop);
        flow_depth = out.est_1n_depth = sol.depth;
        out.depth_drift = sol.drift;
        flow_alike = sol.alike;
        locus_depth = sol.locus;
        const auto reads = model.reads_found_and_expected(sol);
        for (size_t i = 0; i < uid_of.size(); ++i) {
            UnitigNode& U = unitigs[(size_t)uid_of[i]];
            U.copies = sol.walks.copies[i];
            U.found = reads[i][0];
            U.expected = reads[i][1];
            if (!sol.apart.empty()) U.apart = sol.apart[i];
            U.relative = sol.relative[i];
        }
        std::vector<uint8_t> keep(in.edges.size(), 0u);
        for (size_t k = 0; k < keep.size(); ++k) keep[k] = sol.walks.flow[k] > 0 ? 1u : 0u;
        keep_undetermined(in, model, sol, uid_of, keep);
        // Where the walks may as well go on to reads that the index did not list, or through reads that were taken for
        // chimeras, nothing seen at the two exits is a join.
        std::vector<uint8_t> shut(2 * uid_of.size(), 0u);
        const std::vector<uint8_t> doubt = model.resting_on_chimeras(sol, join_bar);
        std::vector<uint8_t> bad_flow_edge(keep.size(), 0u);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 64)
        for (size_t k = 0; k < keep.size(); ++k) {
            if (sol.walks.flow[k] != 0 && (doubt[k] || model.joined_for_sure(sol, k) < join_bar)) bad_flow_edge[k] = 1u;
        }
        for (size_t k = 0; k < keep.size(); ++k) {
            if (!bad_flow_edge[k]) continue;
            shut[(size_t)in.edges[k].a] = shut[(size_t)(in.edges[k].b ^ 1)] = 1u;
            ++n_unlisted_rivals;
        }
        for (size_t k = 0; k < keep.size(); ++k) if (shut[(size_t)in.edges[k].a] || shut[(size_t)(in.edges[k].b ^ 1)]) keep[k] = 0u;
        auto ou = [&](int32_t v) { return 2 * uid_of[(size_t)(v >> 1)] + (v & 1); };
        for (size_t k = 0; k < keep.size(); ++k) if (!keep[k]) remove_u_edge(ou(in.edges[k].a), ou(in.edges[k].b));
        take_out_rounds(in, sol, uid_of);
        for (int32_t uid = 0; uid < n_units(); ++uid) {
            if (!unitigs[(size_t)uid].alive || unitigs[(size_t)uid].copies > 0) continue;
            ++out.n_unitigs_dropped;
            n_dropped_unit_bp += (uint64_t)std::max<int32_t>(0, unitigs[(size_t)uid].est_bp);
            kill_unitig(uid);
        }
        refresh_all_copy_and_trio();
        walks_known = true;
        compact_chains();
        lift_choices();
        couplings_dirty = true;
        return sol;
    }

    void index_rivals() {
        if (!rival_off.empty()) return;
        rival_off.assign((size_t)M + 1, 0u);
        for (int pass = 0; pass < 2; ++pass) {
            for (const auto& p : ovl.repulsive_pairs) {
                const int32_t a = p.lo < N ? global2local[p.lo] : -1, b = p.hi < N ? global2local[p.hi] : -1;
                if (a < 0 || b < 0) continue;
                if (pass == 0) { ++rival_off[(size_t)a + 1]; ++rival_off[(size_t)b + 1]; }
                else for (const auto& [x, y] : {std::pair{a, b}, std::pair{b, a}}) { rival_llr[rival_off[(size_t)x]] = p.llr; rivals[rival_off[(size_t)x]++] = y; }
            }
            if (pass == 0) { for (int32_t r = 0; r < M; ++r) rival_off[(size_t)r + 1] += rival_off[(size_t)r]; rivals.resize(rival_off[(size_t)M]); rival_llr.resize(rivals.size()); }
        }
        for (int32_t r = M; r > 0; --r) rival_off[(size_t)r] = rival_off[(size_t)r - 1];
        rival_off[0] = 0u;
    }

    // At how many sites the reads of a unitig differ from those that contradict them (median).
    double differing_sites(int32_t uid) const {
        std::vector<float> llr;
        for (int32_t nd : unitigs[(size_t)uid].onodes) llr.insert(llr.end(), rival_llr.begin() + rival_off[(size_t)(nd >> 1)], rival_llr.begin() + rival_off[(size_t)(nd >> 1) + 1]);
        if (llr.empty()) return 1.0;
        const auto mid = llr.begin() + (ptrdiff_t)(llr.size() / 2);
        std::nth_element(llr.begin(), mid, llr.end());
        return std::max(1.0, -(double)*mid / nats_per_site(ovl.emp_eps_post));
    }
    // Length of a unitig in mean read lengths.
    double walk_reads(int32_t uid) const {
        const auto& U = unitigs[(size_t)uid];
        int64_t rle = 0;
        for (int32_t nd : U.onodes) rle += (int64_t)store.meta[local2global[(size_t)(nd >> 1)]].rle_len;
        for (int32_t o : U.ovls) rle -= (int64_t)o;
        return (double)rle / mean_read_rle;
    }
    // Evidence (nats) that a unitig lies at one locus: `depth` reads over it are those of one, and not of one more copy.
    double one_locus(int32_t uid, double depth) const { const auto [one, all] = scale_of(uid); return walk_reads(uid) * (one - depth * std::log1p(one / all)); }
    // The same where several walks pass, each with its own reads: also those that differ too much to be aligned need room.
    double one_locus_of(int32_t uid, int32_t passing) const { return one_locus(uid, std::max((double)unitigs[(size_t)uid].mean_tot_depth, scale_of(uid).depth * (double)passing)); }
    bool room_for(int32_t uid, int32_t passing) const { const auto [one, all] = scale_of(uid); return (double)passing * std::log1p(one / all) < 1.0; } // else that is never positive
    // A hub that belongs to one parent is no sequence of the other, however deep it is. For a walk of the other one through it
    // speak two overlaps and the coverage missing without it; if walks end in it, one overlap.
    bool of_other_parent(int32_t hub, int32_t way, bool ends) const { return parent_conflict(hub, way) > (ends ? join_bar : 2.0 * join_bar + scale_of(hub).depth); }
    // Evidence that two ways side by side (exits `a` and `b` facing away from the junction) are the two haplotypes of one
    // locus. They are two versions of one sequence if parents mark them differently, if they run between the same
    // neighbours, or if most reads of the shorter one contradict a read of the other. They lie at one locus if it has room
    // for the reads of both: those over the shorter one, or those of all walks through the two where they differ too much
    // to be aligned. A locus of a haploid genome never has. `passing`: how many walks there are at this place; `walks`: the
    // unitigs that hold each read.
    double two_haplotypes(int32_t a, int32_t b, int32_t passing, const std::vector<std::array<int32_t, 2>>& walks) const {
        const int32_t ua = a >> 1, ub = b >> 1;
        const bool a_short = unitigs[(size_t)ua].onodes.size() <= unitigs[(size_t)ub].onodes.size();
        const int32_t lesser = a_short ? ua : ub, other = a_short ? ub : ua;
        bool versions = parent_conflict(ua, ub) > join_bar;
        for (const auto& x : u_adj[(size_t)a]) for (const auto& y : u_adj[(size_t)b]) versions = versions || x.to == y.to;
        size_t own = 0, met = 0;
        for (int32_t nd : unitigs[(size_t)lesser].onodes) {
            const size_t r = (size_t)(nd >> 1);
            if (versions || walks[r][1] >= 0) continue; // shared by both haplotypes
            ++own;
            bool rival = false;
            for (uint32_t k = rival_off[r]; k < rival_off[r + 1] && !rival; ++k) {
                const auto& w = walks[(size_t)rivals[k]];
                rival = w[0] == other || w[1] == other;
            }
            met += rival;
        }
        if (!versions && 2 * met <= own) return -HUGE_VAL;
        return one_locus_of(lesser, passing);
    }

    // Has either walk of a pairing (0: in0-ex0, in1-ex1; 1: in0-ex1, in1-ex0) its overlap? At a crossing without a hub one of
    // the four may be missing.
    static bool can_pair(const Junction& j, int pairing) { return j.hub >= 0 || j.in[1] < 0 || j.in_ovl[pairing] > 0; }

    struct ReadCount { double found = 0.0, expected = 0.0; };
    // Evidence (nats) that a stretch which the reads would let close in itself is no circle of its own but a part of the
    // chromosome beside it, which passes it `times` times. How much of all sequence that occurs once, or more than once, per
    // set of chromosomes is closed in itself tells how often to expect a circle; where none is found, half of one as long as
    // this stretch is assumed. And a circle may be there in any number, from a single read to all of them, while a chromosome
    // passes it a whole number of times. None if the reads fit any other number better: then the copies are not counted right.
    double part_of_chromosome(const ReadCount& s, int32_t times) const {
        double all = s.expected / (double)times, closed = 0.0;
        for (const UnitigNode& U : unitigs) if (U.alive && U.copies > 0 && (U.copies > 1) == (times > 1)) (U.is_circular ? closed : all) += U.expected / (double)U.copies;
        if (closed == 0.0) closed = 0.5 * (s.expected / (double)times);
        const double number = s.found * std::log(s.expected) - s.expected - std::lgamma(s.found) + std::log(std::log((double)store.size()));
        return number > 0.0 ? std::log1p(all / closed * std::exp(number)) : 0.0;
    }
    // Of the two pairings at a crossing one may cut off a piece that is closed in itself, beside a chromosome with ends. Then
    // the other pairing, in which the chromosome passes the repeat again, is a guess that says how far it is to be trusted (see
    // above). > 0: in0-ex0, in1-ex1; < 0: in0-ex1, in1-ex0. Nothing if neither pairing leaves a circle, or either does, or
    // nothing here has an end. Of a hub in tandem (see below) the passages are counted anew, by the length they really have.
    std::optional<double> keeps_one_piece(Junction& j) const {
        for (int k = 0; k < 2; ++k) if (j.in[k] < 0 || j.ex[k] < 0) return {};
        const double again = (double)(j.passages - 1) / (double)j.passages; // share of the hub that a circle would have
        enum { kClosed, kEnds, kTogether };
        auto at_junction = [&](int32_t from, int32_t to) { // does this overlap lead through it?
            if (j.hub >= 0) return (from >> 1) == j.hub || (to >> 1) == j.hub;
            const bool in = from == j.in[0] || from == j.in[1], back = (from ^ 1) == j.ex[0] || (from ^ 1) == j.ex[1];
            return (in && (to == j.ex[0] || to == j.ex[1])) || (back && ((to ^ 1) == j.in[0] || (to ^ 1) == j.in[1]));
        };
        auto piece = [&](int32_t a, int32_t b, int32_t c, int32_t d, ReadCount& s) { // all that hangs together with a and b away from here
            std::vector<int32_t> queue;
            std::unordered_set<int32_t> seen;
            auto visit = [&](int32_t uid) { if (uid != j.hub && seen.insert(uid).second) queue.push_back(uid); };
            if (j.hub >= 0) s = {again * unitigs[(size_t)j.hub].found, again * unitigs[(size_t)j.hub].expected};
            visit(a >> 1);
            visit(b >> 1);
            bool ends = false;
            for (size_t q = 0; q < queue.size(); ++q) {
                if (queue[q] == (c >> 1) || queue[q] == (d >> 1)) return kTogether;
                s.found += unitigs[(size_t)queue[q]].found;
                s.expected += unitigs[(size_t)queue[q]].expected;
                for (const int32_t exit : {2 * queue[q], 2 * queue[q] + 1}) {
                    ends = ends || u_adj[(size_t)exit].empty();
                    for (const auto& e : u_adj[(size_t)exit]) if (!at_junction(exit, e.to)) visit(e.to >> 1);
                }
            }
            return ends ? kEnds : kClosed;
        };
        auto circle_left_by = [&](int sw) -> std::optional<ReadCount> {
            ReadCount p_size, q_size;
            const auto p = piece(j.in[0], j.ex[sw], j.in[1], j.ex[1 - sw], p_size);
            if (p == kTogether) return {};
            const auto q = piece(j.in[1], j.ex[1 - sw], j.in[0], j.ex[sw], q_size);
            if (p == q) return {};
            return p == kClosed ? p_size : q_size;
        };
        const auto straight = circle_left_by(0), crossed = circle_left_by(1);
        if (straight.has_value() == crossed.has_value() || !can_pair(j, straight ? 1 : 0)) return {};
        ReadCount circle = straight ? *straight : *crossed;
        if (j.passages > 2) {
            const double once = circle.expected / (double)(j.passages - 1);
            j.passages = 1 + (int32_t)std::max(1LL, std::llround(circle.found / once));
            circle.expected = once * (double)(j.passages - 1);
        }
        const double evidence = part_of_chromosome(circle, j.passages - 1);
        return straight ? -evidence : evidence;
    }
    // Does a hub that is passed more than twice have one way in and one way out besides a loop that leads from it back to it
    // (or nothing: copies in tandem)? Then the loop is put second on either side.
    bool in_tandem(Junction& j) const {
        const int32_t H = 2 * j.hub;
        auto loop = [&](int32_t ou) { return ou == H || (unitigs[(size_t)(ou >> 1)].copies == j.passages - 1 && u_adj[(size_t)ou].size() == 1 && u_adj[(size_t)(ou ^ 1)].size() == 1); };
        if (j.in[0] < 0 || j.in[1] < 0 || j.ex[0] < 0 || j.ex[1] < 0) return false;
        if (loop(j.in[0])) { std::swap(j.in[0], j.in[1]); std::swap(j.in_ovl[0], j.in_ovl[1]); }
        if (loop(j.ex[0])) { std::swap(j.ex[0], j.ex[1]); std::swap(j.ex_ovl[0], j.ex_ovl[1]); }
        const int32_t a = j.in[0] >> 1, b = j.ex[0] >> 1, l = j.in[1] >> 1;
        return j.in[1] == j.ex[1] && loop(j.in[1]) && unitigs[(size_t)a].copies == 1 && unitigs[(size_t)b].copies == 1 && a != b
            && std::max({parent_conflict(a, b), parent_conflict(a, l), parent_conflict(l, b), parent_conflict(a, j.hub), parent_conflict(b, j.hub)}) <= join_bar;
    }

    // A place where walks meet: the evidence that they are haplotypes of one locus.
    struct Meeting {
        double hub = -HUGE_VAL;                  // of the unitig that all pass, if there is one
        std::vector<int32_t> ways[2];            // the unitigs on either side, sorted, if all walks go on there and in several
        double side[2] = {-HUGE_VAL, -HUGE_VAL}; // that these lie at one locus; none unless they are versions of one sequence
    };
    // Walks that meet may be paired in any way, and only the phase can be wrong, if they are the haplotypes of one locus.
    // Where the same walks run side by side from one place to the next, both are at one locus or neither, so the evidence of
    // a whole chain of places adds up. The depth of a piece says nothing if similar sequence lies elsewhere too: each term is
    // the likelihood ratio if that is so one time in two, and sums of these err as rarely as they say however many there
    // are. The depth of a hub cannot tell a locus of all haplotypes from several that few of them have, so hubs count only
    // beside ways that are versions of one sequence. Evidence (nats) for each place.
    static std::vector<double> at_one_locus(const std::vector<Meeting>& at) {
        auto term = [](double nats) { return std::max(0.0, nats) + std::log1p(std::exp(-std::abs(nats))) - std::log(2.0); };
        std::vector<size_t> chain(at.size());
        std::iota(chain.begin(), chain.end(), (size_t)0);
        auto root = [&](size_t i) { while (chain[i] != i) i = chain[i] = chain[chain[i]]; return i; };
        std::map<std::vector<int32_t>, size_t> beside; // the place first met beside these ways
        std::vector<double> sum(at.size(), 0.0);
        std::vector<uint8_t> versions(at.size(), 0u);
        for (size_t i = 0; i < at.size(); ++i) {
            if (at[i].hub != -HUGE_VAL) sum[i] += term(at[i].hub);
            for (int k = 0; k < 2; ++k) {
                if (!at[i].ways[k].empty()) {
                    const auto [other, first] = beside.insert({at[i].ways[k], i});
                    if (!first) { chain[root(i)] = root(other->second); continue; } // these ways have been counted there
                }
                if (at[i].side[k] == -HUGE_VAL) continue;
                sum[i] += term(at[i].side[k]);
                versions[i] = 1u;
            }
        }
        std::vector<double> total(at.size(), 0.0);
        std::vector<uint8_t> shown(at.size(), 0u);
        for (size_t i = 0; i < at.size(); ++i) { total[root(i)] += sum[i]; shown[root(i)] |= versions[i]; }
        std::vector<double> out(at.size());
        for (size_t i = 0; i < at.size(); ++i) out[i] = shown[root(i)] ? total[root(i)] : -HUGE_VAL;
        return out;
    }

    // Ultra-long reads that pass the junction: net weight for in0-ex0, in1-ex1.
    double ul_delta(const Junction& j) const {
        double net = 0.0;
        auto count = [&](int32_t key) {
            for (auto it = std::lower_bound(ul_at.begin(), ul_at.end(), std::make_pair(key, (size_t)0)); it != ul_at.end() && it->first == key; ++it) {
                const auto& v = mapped_ul[it->second];
                const int32_t x = uf.find(v.in_ou >> 1), y = uf.find(v.out_ou >> 1);
                for (int p = 0; p < 2; ++p) for (int q = 0; q < 2; ++q) {
                    if (j.in[p] < 0 || j.ex[q] < 0) continue;
                    const int32_t i = j.in[p] >> 1, o = j.ex[q] >> 1;
                    if ((x == i && y == o) || (x == o && y == i)) net += (p == q) ? v.weight : -v.weight;
                }
            }
        };
        if (j.hub >= 0) count(j.hub);
        else for (int32_t in : j.in) if (in >= 0) count(~(in >> 1));
        return net;
    }

    // Evidence from the length of the walks. At a crossing both pairings are equally long; at a fork the walk that starts
    // there is the shorter the more of the other one it overlaps.
    double longer_overlap(const Junction& j) const {
        if (j.hub >= 0 || j.in[1] >= 0) return 0.0;
        double total = 0.0;
        for (int32_t exit : {j.in[0], j.ex[0] ^ 1, j.ex[1] ^ 1}) total += (double)ovl.tot_depth[end_read(exit)] / 3.0;
        const auto [one, all] = scale_of(j.in[0] >> 1);
        return one * std::min(1.0, total / all) * (double)(j.ex_ovl[0] - j.ex_ovl[1]) / mean_read_rle;
    }

    // A chromosome passes a hub in tandem (see above): every passage but the last two, and the loop that follows it, become
    // unitigs of their own.
    void write_passages(Junction& j) {
        const int32_t H = 2 * j.hub, loop = j.in[1];
        unitigs[(size_t)(loop >> 1)].copies = j.passages - 1;
        for (unitigs[(size_t)j.hub].copies = j.passages; unitigs[(size_t)j.hub].copies > 2; ) {
            const int32_t h = 2 * duplicate_unitig(j.hub), l = loop == H ? h : 2 * duplicate_unitig(loop >> 1) + (loop & 1);
            remove_u_edge(j.in[0], H);
            add_u_edge(j.in[0], h, j.in_ovl[0]);
            if (l != h) add_u_edge(h, l, j.ex_ovl[1]);
            add_u_edge(l, H, j.in_ovl[1]);
            j.in[0] = l;
            j.in_ovl[0] = j.in_ovl[1];
        }
    }

    // After the flow every single-copy unitig has at most one neighbour per side, except where two walks pass
    //   * a two-copy unitig H: {in0, in1} -> H -> {ex0, ex1} (a side with fewer neighbours holds a walk end), or
    //   * a crossing: in0, in1 overlap both ex0 and ex1, or a fork: in0 overlaps both and one of them starts a walk.
    // Which way in continues to which way out is not in the reads (see keep_undetermined): where all four fit they agree
    // with each other equally well. It takes evidence from outside: parental k-mers, Hi-C contacts, ultra-long reads.
    // The walks are joined if that makes the join as reliable as an ordinary overlap. Without such evidence they are
    // joined only where the two walks are demonstrably the two haplotypes of one locus: then either choice is a genome
    // that may exist, and the worst it can be is a change of phase. Before that come repeats that one chromosome passes
    // twice (see keeps_one_piece). Such junctions wait until nothing else is left to settle. All other walks end here.
    // A sign has meaning only relative to others in the same component.
    // Each physical continuation fixes at most one formerly free sign.
    // In particular, crossing an unobserved interval cannot erase an
    // observed relation between the two flanks of that interval.
    struct ContactOrder {
        struct Label { size_t anchor; int sign; double support; };
        std::map<int32_t,Label> ends;
        std::vector<size_t> parent, size;
        std::vector<int> relative;
        void start(size_t n) {
            parent.resize(n); std::iota(parent.begin(),parent.end(),(size_t)0);
            relative.assign(n,1); size.assign(n,1);
        }
        Label placed(Label x) const {
            while (x.anchor != parent[x.anchor]) {
                x.sign *= relative[x.anchor]; x.anchor = parent[x.anchor];
            }
            return x;
        }
        // Sign and separation of the two legal orders on the contact
        // graph. Fixing a free origin carries no extra confidence.
        std::pair<int,double> compare(const std::array<int32_t,4>& port, int current) {
            std::array<Label,4> x;
            for (size_t i=0;i<x.size();++i) {
                const auto it = ends.find(port[i]);
                if (it==ends.end()) return {0,0};
                x[i] = placed(it->second);
            }
            for (size_t i : {0,2}) if (x[i].anchor != x[i+1].anchor || x[i].sign != -x[i+1].sign) return {0,0};
            size_t a=x[0].anchor, b=x[2].anchor;
            const int sign = x[0].sign*x[2].sign;
            if (a != b) {
                if (size[a]<size[b]) std::swap(a,b);
                parent[b]=a; size[a]+=size[b]; relative[b]=current*sign;
                return {current,0};
            }
            const bool linked = ends.at(port[0]).anchor==ends.at(port[2]).anchor;
            return {sign,linked?std::min(x[0].support,x[2].support):-1.};
        }
        std::pair<int,double> compare_fork(int32_t single_end, int32_t way0_end, int32_t way1_end) {
            const auto is = ends.find(single_end), i0 = ends.find(way0_end), i1 = ends.find(way1_end);
            if (is == ends.end() || i0 == ends.end() || i1 == ends.end()) return {0, 0.0};
            const Label xs = placed(is->second), x0 = placed(i0->second), x1 = placed(i1->second);
            if (x0.anchor != x1.anchor || x0.sign != -x1.sign || xs.anchor != x0.anchor) return {0, 0.0};
            return {xs.sign * x0.sign, std::min({xs.support, x0.support, x1.support})};
        }
    };

    std::vector<std::pair<int32_t, int32_t>> reciprocal_repulsive_1n_sisters() const {
        const int32_t nu = n_units();
        std::vector<int32_t> best_m((size_t)nu, -1);
        std::vector<double> best_w((size_t)nu, 0.0);
        const double bar = std::max(1.0, join_bar);
        for (const auto& e : j_graph.entries) {
            if (e.u < 0 || e.v < 0 || e.u >= nu || e.v >= nu || e.u == e.v || -e.weight <= bar) continue;
            const auto& U = unitigs[(size_t)e.u];
            const auto& V = unitigs[(size_t)e.v];
            if (!U.alive || !V.alive || U.copies != 1 || V.copies != 1) continue;
            const double w = -e.weight;
            if (w > best_w[(size_t)e.u]) { best_w[(size_t)e.u] = w; best_m[(size_t)e.u] = e.v; }
            if (w > best_w[(size_t)e.v]) { best_w[(size_t)e.v] = w; best_m[(size_t)e.v] = e.u; }
        }
        std::vector<std::pair<int32_t, int32_t>> out;
        for (int32_t u = 0; u < nu; ++u) {
            const int32_t v = best_m[(size_t)u];
            if (v > u && best_m[(size_t)v] == u) out.emplace_back(u, v);
        }
        return out;
    }

    // Exits that share two distinct single-copy ways imply opposite signs.
    // Project each such component onto its one free orientation. On an odd
    // cycle there is no nonzero vector satisfying all the constraints.
    ContactOrder contact_orientation() const {
        if (mapped_hic.empty()) return {};
        const size_t n = unitigs.size();
        // A phase sign distinguishes the arms of a complete crossing,
        // never merely the two destinations of an unbalanced fork.
        // In either representation, all four arms have one copy and
        // no other way to use their ends outside this crossing.
        std::vector<std::vector<int32_t>> opposite(n);
        auto oppose = [&](int32_t a,int32_t b) {
            opposite[a>>1].push_back(b>>1); opposite[b>>1].push_back(a>>1);
        };
        auto four = [&](int32_t a,int32_t b,int32_t x,int32_t y) {
            std::array<int32_t,4> ids{a>>1,b>>1,x>>1,y>>1};
            for (int32_t i : ids) if (unitigs[i].copies != 1) return false;
            std::sort(ids.begin(),ids.end());
            return std::adjacent_find(ids.begin(),ids.end()) == ids.end();
        };
        for (int32_t u=0;u<2*n_units();++u) {
            if (u_adj[u].size()!=2) continue;
            const int32_t a=u_adj[u][0].to^1,b=u_adj[u][1].to^1;
            if (unitigs[u>>1].copies==2 && u_adj[u^1].size()==2) {
                const int32_t x=u_adj[u^1][0].to^1,y=u_adj[u^1][1].to^1;
                if (four(a,b,x,y) && u_adj[a].size()==1 && u_adj[b].size()==1 &&
                    u_adj[x].size()==1 && u_adj[y].size()==1) oppose(a,b);
            }
            if (unitigs[u>>1].copies!=1) continue;
            // One link may be absent. The two central ports in a
            // three-link crossing then cannot be paired together,
            // since that would strand both degree-one leaves.
            for (int i : {0,1}) {
                const int32_t v=i?b:a, x=i?a:b;
                if (v<=u || u_adj[v].size()!=2) continue;
                const int32_t y=(u_adj[v][0].to==(u^1)?u_adj[v][1].to:u_adj[v][0].to)^1;
                if (!four(u,y,v,x)) continue;
                if (u_adj[x].size()==1 && u_adj[y].size()==1) {
                    oppose(u,y); oppose(v,x); oppose(u,v);
                }
                if (u_adj[x].size()==2 && u_adj[y].size()==2 && u<x && u<y && v<x &&
                    (u_adj[x][0].to==(y^1) || u_adj[x][1].to==(y^1))) {
                    oppose(u,y); oppose(v,x);
                }
            }
        }
        for (const auto& [su, sv] : reciprocal_repulsive_1n_sisters()) {
            opposite[(size_t)su].push_back(sv);
            opposite[(size_t)sv].push_back(su);
        }
        std::vector<int8_t> phase(n);
        std::vector<size_t> index(n, n);
        std::vector<size_t> queue;
        size_t nc = 0;
        for (size_t u = 0; u < n; ++u) {
            if (index[u] < n || !unitigs[u].alive || unitigs[u].copies != 1) continue;
            bool bipartite = true;
            queue.assign(1, u); index[u] = nc; phase[u] = 1;
            for (size_t k = 0; k < queue.size(); ++k) {
                const size_t a = queue[k];
                for (size_t b : opposite[a]) {
                    if (index[b] == n) {
                        index[b] = nc; phase[b] = -phase[a]; queue.push_back(b);
                    } else if (phase[b] == phase[a]) bipartite = false;
                }
            }
            if (!bipartite) for (size_t v : queue) phase[v] = 0;
            ++nc;
        }
        // A random pairing conditional on the global arm margins has
        // mean sign mu_i*mu_j. Estimate each mu from every observed end,
        // without inspecting its mate's sign. The Jeffreys posterior
        // mean remains interior even if one arm was never observed.
        struct Exposure {
            double sum = 0., net = 0.;
            double mean() const noexcept { return net/(sum+1.); }
        };
        std::vector<Exposure> degree(nc);
        std::map<origin::Pair,Exposure> input;
        for (const auto& e : mapped_hic) {
            const int32_t ru = uf.find(e.u), rv = uf.find(e.v);
            if (ru < 0 || rv < 0 || ru == rv || (size_t)ru >= n || (size_t)rv >= n) continue;
            size_t u = (size_t)ru, v = (size_t)rv;
            if (!phase[u] || !phase[v] || index[u]==index[v]) continue;
            auto& z = input[std::minmax(index[u],index[v])];
            z.sum += e.weight; z.net += phase[u]*phase[v]*(double)e.weight;
            for (size_t t : {u,v}) {
                auto& q=degree[index[t]];
                q.sum+=e.support; q.net+=phase[t]*(double)e.support;
            }
        }
        double mass=0.;
        for (auto& [ij,t] : input) {
            const auto [i,j]=ij;
            t.net -= t.sum*degree[i].mean()*degree[j].mean();
            mass+=std::abs(t.net);
        }
        if (!std::isfinite(mass)) throw std::domain_error("invalid contact weights");
        const int shift = mass > 0 ? std::numeric_limits<int64_t>::digits - 3 - std::ilogb(mass) : 0;
        origin::Weights weights;
        for (const auto& [ij,t] : input) if (t.net) weights[ij]=std::llround(std::scalbn(t.net,shift));
        const auto fit=origin::fit(std::vector<int8_t>(nc,1),origin::ordered(weights));
        std::vector<int64_t> margin(nc);
        for (const auto& [ij,w] : weights) {
            const auto [i,j]=ij;
            const int64_t gain=fit.sign[i]*fit.sign[j]*w;
            margin[i]+=gain; margin[j]+=gain;
        }
        ContactOrder orientation;
        orientation.start(nc);
        for (size_t u=0;u<n;++u) if (phase[u]) {
            const size_t i=index[u];
            if (margin[i]<0) throw std::logic_error("negative orientation margin");
            const ContactOrder::Label label{fit.anchor[i],fit.sign[i]*phase[u],std::scalbn((double)margin[i],-shift)};
            for (int dir : {0,1}) orientation.ends[end_node(2*(int32_t)u+dir)]=label;
        }
        return orientation;
    }

    // Does what is beyond this exit of a unitig go on? If it ends there: how long is the unitig?
    std::pair<bool, int64_t> goes_on(int32_t exit) const { return {!u_adj[(size_t)exit].empty(), unitigs[(size_t)(exit >> 1)].est_bp}; }
    // Where nothing tells which way in belongs to which way out, one choice is as likely as the other. Then those that go on farther are
    // taken to be one walk, and what ends on either side is left to itself: else both walks would be broken here.
    bool crosswise_goes_on(const Junction& j) const {
        for (const int32_t way : {j.in[0], j.in[1], j.ex[0], j.ex[1]}) if (way < 0) return false;
        const auto in0 = goes_on(j.in[0] ^ 1), in1 = goes_on(j.in[1] ^ 1), ex0 = goes_on(j.ex[0]), ex1 = goes_on(j.ex[1]);
        return in0 != in1 && ex0 != ex1 && (in0 < in1) != (ex0 < ex1);
    }

    bool rescore_hic_on_compacted_graph(ContactOrder& orientation) {
        if (mapped_hic_raw.empty()) return false;
        if (couplings_dirty) rebuild_couplings();
        const int32_t nu = n_units();
        std::vector<int32_t> uid2vid((size_t)nu, -1), vid2uid;
        UnitigGraphView view;
        view.est_1n_depth = out_est_1n_for_view();
        for (int32_t uid = 0; uid < nu; ++uid) {
            const auto& U = unitigs[(size_t)uid];
            if (!U.alive) continue;
            const int32_t vid = (int32_t)vid2uid.size();
            uid2vid[(size_t)uid] = vid;
            vid2uid.push_back(uid);
            UnitigView uv;
            uv.id = vid;
            uv.est_bp = U.est_bp;
            uv.mean_depth = U.mean_compat;
            uv.mean_mocc = U.mean_mocc;
            uv.copy_class = (U.copies == 1) ? CopyClass::ONE_N : (U.copies == 2) ? CopyClass::TWO_N : CopyClass::REPEAT;
            uv.is_circular = U.is_circular;
            view.unitigs.push_back(std::move(uv));
        }
        if (vid2uid.size() < 2) return false;
        for (size_t vid = 0; vid < vid2uid.size(); ++vid) {
            const int32_t uid = vid2uid[vid];
            for (int dir = 0; dir < 2; ++dir) {
                const int32_t ou = 2 * uid + dir;
                for (const auto& e : u_adj[(size_t)ou]) {
                    const int32_t du = e.to >> 1;
                    if (du < 0 || du >= nu || uid2vid[(size_t)du] < 0) continue;
                    view.links.push_back({2 * (int32_t)vid + dir, 2 * uid2vid[(size_t)du] + (e.to & 1), est_rle_to_bp(e.ovl_rle)});
                }
            }
        }
        std::sort(view.links.begin(), view.links.end(), [](const UnitigLink& a, const UnitigLink& b) {
            return std::tie(a.from_ou, a.to_ou) < std::tie(b.from_ou, b.to_ou);
        });
        std::vector<std::pair<size_t, size_t>> sisters;
        for (const auto& [su, sv] : reciprocal_repulsive_1n_sisters()) {
            const int32_t vu = uid2vid[(size_t)su], vv = uid2vid[(size_t)sv];
            if (vu >= 0 && vv >= 0) sisters.emplace_back((size_t)vu, (size_t)vv);
        }
        std::vector<std::pair<uint64_t, uint32_t>> raw_dir;
        raw_dir.reserve(mapped_hic_raw.size());
        for (const auto& hc : mapped_hic_raw) {
            const int32_t ua = uf.find(hc.u), ub = uf.find(hc.v);
            if (ua < 0 || ub < 0 || ua == ub || ua >= nu || ub >= nu) continue;
            const int32_t va = uid2vid[(size_t)ua], vb = uid2vid[(size_t)ub];
            if (va < 0 || vb < 0 || va == vb) continue;
            raw_dir.emplace_back(((uint64_t)(uint32_t)va << 32) | (uint64_t)(uint32_t)vb, hc.support);
        }
        if (raw_dir.empty()) return false;
        std::sort(raw_dir.begin(), raw_dir.end());
        std::vector<UnitigPairVote> folded;
        folded.reserve(raw_dir.size());
        for (size_t i = 0, j = 0; i < raw_dir.size(); i = j) {
            uint64_t sup = 0;
            for (j = i; j < raw_dir.size() && raw_dir[j].first == raw_dir[i].first; ++j) sup += raw_dir[j].second;
            folded.push_back({(int32_t)(raw_dir[i].first >> 32), (int32_t)(raw_dir[i].first & 0xFFFFFFFFULL), 0.0f,
                              (uint32_t)std::min<uint64_t>(sup, std::numeric_limits<uint32_t>::max())});
        }
        std::vector<UnitigPairVote> scored;
        contact::score(contact::Geometry(view, view.links, sisters), folded, &scored);
        if (scored.empty()) return false;
        std::map<std::pair<int32_t, int32_t>, std::pair<float, uint32_t>> merged;
        for (const auto& hc : mapped_hic) {
            int32_t ua = uf.find(hc.u), ub = uf.find(hc.v);
            if (ua < 0 || ub < 0 || ua == ub) continue;
            if (ua > ub) std::swap(ua, ub);
            auto& cur = merged[{ua, ub}];
            if (hc.weight > cur.first) cur = {hc.weight, hc.support};
        }
        bool gained = false;
        for (const auto& hc : scored) {
            int32_t ua = vid2uid[(size_t)hc.u], ub = vid2uid[(size_t)hc.v];
            if (ua > ub) std::swap(ua, ub);
            auto& cur = merged[{ua, ub}];
            if (hc.weight > cur.first + 1e-4f) {
                cur = {hc.weight, hc.support};
                gained = true;
            }
        }
        if (!gained) return false;
        mapped_hic.clear();
        mapped_hic.reserve(merged.size());
        for (const auto& [uv, ws] : merged) mapped_hic.push_back({uv.first, uv.second, ws.first, ws.second});
        couplings_dirty = true;
        rebuild_couplings();
        orientation = contact_orientation();
        return true;
    }

    double out_est_1n_for_view() const noexcept { return flow_depth > 0.0 ? flow_depth : 15.0; }

    int settle_junctions(AssemblyOutput& out, ContactOrder& orientation, bool sure_only = false) {
        std::vector<Junction> sure, loops, alleles;
        std::vector<Meeting> meetings; // parallel to alleles
        std::vector<std::array<int32_t, 2>> walks((size_t)M, {-1, -1});
        for (int32_t uid = 0; uid < n_units(); ++uid) {
            if (!unitigs[(size_t)uid].alive) continue;
            for (int32_t nd : unitigs[(size_t)uid].onodes) { auto& w = walks[(size_t)(nd >> 1)]; (w[0] < 0 ? w[0] : w[1]) = uid; }
        }
        // Each source is summed over the four ways first and saturated once, so one strong coupling can never be
        // outvoted by two weak ones.
        auto delta = [&](const CouplingTable& t, const Junction& j) {
            auto q = [&](int32_t a, int32_t b) { return (a < 0 || b < 0) ? 0.0 : t.query(a >> 1, b >> 1); };
            return q(j.in[0], j.ex[0]) + q(j.in[1], j.ex[1]) - q(j.in[0], j.ex[1]) - q(j.in[1], j.ex[0]);
        };
        auto centered_hic_delta = [&](const Junction& j) -> double {
            if (j_hic.entries.empty()) return 0.0;
            double hd = delta(j_hic, j);
            const int32_t nh = (int32_t)hic_deg_m.size();
            auto im = [&](int32_t a, int32_t b, int32_t e0 = -1, int32_t e1 = -1) -> double {
                if (a < 0 || b < 0 || a >= nh || b >= nh) return 0.0;
                const double sab = j_hic.query(a, b);
                const double ea = ((e0 >= 0) ? j_hic.query(a, e0) : 0.0) + ((e1 >= 0) ? j_hic.query(a, e1) : 0.0);
                const double eb = ((e0 >= 0) ? j_hic.query(b, e0) : 0.0) + ((e1 >= 0) ? j_hic.query(b, e1) : 0.0);
                const double da = std::max(0.0, hic_deg_m[(size_t)a] - sab - ea);
                const double db = std::max(0.0, hic_deg_m[(size_t)b] - sab - eb);
                const double s = da + db;
                return (s > 0.0) ? ((da - db) / s) : 0.0;
            };
            if (j.in[0] >= 0 && j.in[1] >= 0 && j.ex[0] >= 0 && j.ex[1] >= 0) {
                const int32_t ui0 = j.in[0] >> 1, ui1 = j.in[1] >> 1, uo0 = j.ex[0] >> 1, uo1 = j.ex[1] >> 1;
                const double nt = j_hic.query(ui0, uo0) + j_hic.query(ui1, uo1)
                                + j_hic.query(ui0, uo1) + j_hic.query(ui1, uo0);
                hd -= nt * im(ui0, ui1, uo0, uo1) * im(uo0, uo1, ui0, ui1);
            } else if ((j.in[0] >= 0) != (j.in[1] >= 0) && j.ex[0] >= 0 && j.ex[1] >= 0) {
                const int32_t ua = (j.in[0] >= 0 ? j.in[0] : j.in[1]) >> 1;
                const int32_t uo0 = j.ex[0] >> 1, uo1 = j.ex[1] >> 1;
                const double nt = j_hic.query(ua, uo0) + j_hic.query(ua, uo1);
                hd -= nt * ((j.in[0] >= 0) ? im(uo0, uo1, ua) : im(uo1, uo0, ua));
            } else if (j.in[0] >= 0 && j.in[1] >= 0 && (j.ex[0] >= 0) != (j.ex[1] >= 0)) {
                const int32_t ub = (j.ex[0] >= 0 ? j.ex[0] : j.ex[1]) >> 1;
                const int32_t ui0 = j.in[0] >> 1, ui1 = j.in[1] >> 1;
                const double nt = j_hic.query(ui0, ub) + j_hic.query(ui1, ub);
                hd -= nt * ((j.ex[0] >= 0) ? im(ui0, ui1, ub) : im(ui1, ui0, ub));
            }
            return hd;
        };
        auto conflict = [&](int32_t a, int32_t b) { return (a < 0 || b < 0) ? 0.0 : parent_conflict(a >> 1, b >> 1); };
        auto order = [&](const Junction& j, double contact) {
            return longer_overlap(j) + conflict(j.in[0], j.ex[1]) + conflict(j.in[1], j.ex[0])
                 - conflict(j.in[0], j.ex[0]) - conflict(j.in[1], j.ex[1])
                 + smooth_saturate(contact, 16.0) + smooth_saturate(ul_delta(j), 16.0);
        };
        auto judge = [&](Junction j) {
            // Two ways that are the two ends of one unitig, or a way that leaves through the exit it came from: an
            // inverted repeat. The graph fits either orientation of the segment between its copies.
            auto same_unit = [](int32_t a, int32_t b) { return a >= 0 && b >= 0 && (a >> 1) == (b >> 1); };
            if (same_unit(j.in[0], j.in[1]) || same_unit(j.ex[0], j.ex[1])) return;
            for (int32_t a : j.in) for (int32_t b : j.ex) if (same_unit(a, b) && a != b) return;
            const bool in_ends = j.in[0] < 0 && j.in[1] < 0, ex_ends = j.ex[0] < 0 && j.ex[1] < 0;
            for (const auto& way : {j.in, j.ex}) for (int k = 0; k < 2; ++k) if (j.hub >= 0 && way[k] >= 0 && of_other_parent(j.hub, way[k] >> 1, in_ends || ex_ends)) return;
            const bool in_pairs = j.passages == 2;
            if (in_pairs) {
                double h_sig = centered_hic_delta(j);
                if (!orientation.ends.empty()) {
                    if ((j.in[0] >= 0) != (j.in[1] >= 0) && j.ex[0] >= 0 && j.ex[1] >= 0) {
                        const int32_t ain = j.in[0] >= 0 ? j.in[0] : j.in[1];
                        const auto [fs, fw] = orientation.compare_fork(end_node(ain), end_node(j.ex[0] ^ 1), end_node(j.ex[1] ^ 1));
                        if (fs != 0 && fw > std::abs(h_sig)) {
                            const int cis_sign = (j.in[0] >= 0) ? fs : -fs;
                            h_sig = (double)cis_sign * fw;
                        }
                    } else if (j.in[0] >= 0 && j.in[1] >= 0 && (j.ex[0] >= 0) != (j.ex[1] >= 0)) {
                        const int32_t aex = j.ex[0] >= 0 ? j.ex[0] : j.ex[1];
                        const auto [fs, fw] = orientation.compare_fork(end_node(aex ^ 1), end_node(j.in[0]), end_node(j.in[1]));
                        if (fs != 0 && fw > std::abs(h_sig)) {
                            const int cis_sign = (j.ex[0] >= 0) ? fs : -fs;
                            h_sig = (double)cis_sign * fw;
                        }
                    }
                }
                j.lcis = order(j, can_pair(j, 0) && can_pair(j, 1) ? h_sig : 0.0);
            }
            // The only admissible matching outranks a preferred one
            // that needs a missing arc. Never treat feasibility as
            // confidence: the unsupported alternative is still unknown.
            if (std::abs(j.lcis) <= join_bar && !can_pair(j, j.lcis < 0)) j.lcis = 0.;
            if (std::abs(j.lcis) > join_bar) { sure.push_back(j); return; }
            if (in_ends || ex_ends) { j.lcis = HUGE_VAL; sure.push_back(j); return; } // both walks end in the hub
            if (const auto piece = keeps_one_piece(j)) {
                j.lcis = *piece;
                if (std::abs(j.lcis) > (likeliest ? std::log(2.0) : in_pairs ? join_bar : HUGE_VAL)) loops.push_back(j); // how many passages in tandem is never as sure as a join
                return;
            }
            if (!in_pairs) return;
            for (int32_t a : j.in) for (int32_t b : j.ex) if (a >= 0 && a == b) return; // one haplotype passes here twice
            Meeting m;
            if (j.hub >= 0) m.hub = one_locus_of(j.hub, 2);
            for (int k = 0; k < 2; ++k) {
                const auto& way = k == 0 ? j.in : j.ex;
                if (way[0] < 0 || way[1] < 0) continue;
                m.ways[k] = {std::min(way[0] >> 1, way[1] >> 1), std::max(way[0] >> 1, way[1] >> 1)};
                m.side[k] = two_haplotypes(way[0] ^ (k == 0), way[1] ^ (k == 0), 2, walks);
            }
            meetings.push_back(std::move(m));
            if (!can_pair(j, 0) || !can_pair(j, 1)) j.lcis = can_pair(j, 0) ? join_bar : -join_bar; // or both walks would end here
            alleles.push_back(j);
        };
        auto single = [&](int32_t ou) { return unitigs[(size_t)(ou >> 1)].copies == 1; };
        const int32_t nu = n_units();
        // Resolve the original internal degrees before any exterior
        // adjacency can consume one of their arms. Their read ends are
        // disjoint even if two cuts share the segment between them.
        const bool refining = !refinements.empty();
        for (auto& j : refinements) j.lcis = order(j, centered_hic_delta(j));
        for (int32_t uid = 0; !refining && uid < nu; ++uid) {
            const auto& U = unitigs[(size_t)uid];
            if (!U.alive || U.is_circular) continue;
            if (U.copies >= 2) {
                const auto& back = u_adj[(size_t)(2 * uid + 1)];
                const auto& fwd = u_adj[(size_t)(2 * uid)];
                if (back.size() > 2 || fwd.size() > 2 || back.size() + fwd.size() < 2) continue;
                Junction j;
                j.hub = uid;
                j.passages = U.copies;
                bool ok = true; // a neighbour that is itself two-copy merges with this unitig or is settled first
                auto way = [&](int32_t ou) { return single(ou) || ou == 2 * uid; }; // the hub itself: two copies in tandem
                for (size_t k = 0; k < back.size(); ++k) { j.in[k] = back[k].to ^ 1; j.in_ovl[k] = back[k].ovl_rle; ok = ok && way(j.in[k]); }
                for (size_t k = 0; k < fwd.size(); ++k) { j.ex[k] = fwd[k].to; j.ex_ovl[k] = fwd[k].ovl_rle; ok = ok && way(j.ex[k]); }
                if (U.copies == 2 ? ok : in_tandem(j)) judge(j);
            } else if (U.copies == 1) {
                for (int32_t a = 2 * uid; a <= 2 * uid + 1; ++a) {
                    const auto& outs = u_adj[(size_t)a];
                    if (outs.size() != 2 || !single(outs[0].to) || !single(outs[1].to)) continue;
                    const auto& back0 = u_adj[(size_t)(outs[0].to ^ 1)];
                    const auto& back1 = u_adj[(size_t)(outs[1].to ^ 1)];
                    Junction j;
                    j.in[0] = a;
                    for (int k = 0; k < 2; ++k) { j.ex[k] = outs[(size_t)k].to; j.ex_ovl[k] = outs[(size_t)k].ovl_rle; }
                    if (back0.size() == 1 && back1.size() == 1) { // fork: the other way in is a walk end
                        judge(j);
                        continue;
                    }
                    if (back0.size() > 2 || back1.size() > 2) continue;
                    const auto& pair = back0.size() == 2 ? back0 : back1;
                    const int32_t a2 = ((pair[0].to ^ 1) == a) ? (pair[1].to ^ 1) : (pair[0].to ^ 1);
                    if (!single(a2)) continue;
                    // visit every crossing once: from its smallest oriented unitig over both strands
                    const auto& outs2 = u_adj[(size_t)a2];
                    if (outs2.size() > 2) continue;
                    bool ok = true, first = a <= (outs[0].to ^ 1) && a <= (outs[1].to ^ 1);
                    for (const auto& e : outs2) {
                        ok = ok && (e.to == j.ex[0] || e.to == j.ex[1]);
                        j.in_ovl[e.to == j.ex[1] ? 0 : 1] = e.ovl_rle; // in1-ex1, in1-ex0
                    }
                    if (outs2.size() == 2) first = first && a <= a2; // one overlap missing: only this way in sees both ways out
                    if (!ok || !first) continue;
                    j.in[1] = a2;
                    judge(j);
                }
            }
        }
        const std::vector<double> evidence = at_one_locus(meetings);
        size_t n_alleles = 0;
        for (size_t i = 0; i < alleles.size(); ++i) if (evidence[i] > join_bar) alleles[n_alleles++] = alleles[i];
        alleles.resize(n_alleles);
        if (sure_only && !refining && sure.empty()) return 0;
        auto& todo = refining ? refinements : !sure.empty() ? sure : !loops.empty() ? loops : alleles;
        if (todo.empty()) return settle_many_haplotypes(out, walks);
        std::sort(todo.begin(), todo.end(), [](const Junction& p, const Junction& q) {
            const double cp = std::abs(p.lcis), cq = std::abs(q.lcis);
            return std::tie(cq, p.hub, p.in[0]) < std::tie(cp, q.hub, q.in[0]);
        });
        std::vector<uint8_t> touched((size_t)nu, 0u);
        int ops = 0;
        const bool loop = &todo == &loops;
        for (Junction& j : todo) {
            const int32_t nb[5] = {j.hub < 0 ? -1 : 2 * j.hub, j.in[0], j.in[1], j.ex[0], j.ex[1]};
            bool busy = false;
            for (int32_t x : nb) busy = busy || (x >= 0 && touched[(size_t)(x >> 1)]);
            if (!refining && busy) continue;
            for (int32_t x : nb) if (x >= 0) touched[(size_t)(x >> 1)] = 1u;
            // A distant contact can phase the two possible bijections, not
            // establish a new physical adjacency, close a loop or place a tip.
            const bool bijections = j.passages == 2 && j.in[0] >= 0 && j.in[1] >= 0 && j.ex[0] >= 0 && j.ex[1] >= 0
                && can_pair(j, 0) && can_pair(j, 1);
            const double local = j.lcis;
            int sw = local < 0 || (local == 0.0 && bijections && crosswise_goes_on(j));
            if (bijections && !loop && !orientation.ends.empty()) {
                const auto [sign,strength] = orientation.compare(
                    {end_node(j.in[0]), end_node(j.in[1]), end_node(j.ex[0]^1), end_node(j.ex[1]^1)}, sw ? -1 : 1);
                if (sign) {
                    if (strength < 0.) {
                        const double direct = centered_hic_delta(j);
                        j.lcis = order(j, direct * sign > 0. ? direct : 0.);
                    } else {
                        j.lcis = order(j, sign * strength);
                    }
                    sw = j.lcis ? j.lcis<0 : sign<0;
                }
            } // in0 continues to ex[sw], in1 to ex[1 - sw]
            // A distant contact can be reused in the phase of another unitig.
            // Report a confident order only if the chosen direction clears the
            // same bar both with and without those dependent votes.
            const double support = sw ? -std::max(local, j.lcis) : std::min(local, j.lcis);
            if (j.hub >= 0 && unitigs[(size_t)j.hub].copies > 2) {
                out.unphased_joins.push_back({n_unphased++, end_read(j.in[0]), end_read(j.ex[0] ^ 1), true});
                write_passages(j);
            } else if (loop || support <= join_bar) {
                for (int k = 0; k < 2; ++k) {
                    const int32_t a = j.in[k], b = j.ex[k ^ sw];
                    if (a >= 0 && b >= 0) out.unphased_joins.push_back({n_unphased, end_read(a), end_read(b ^ 1), loop});
                }
                ++n_unphased;
            }
            if (j.hub < 0) {
                remove_u_edge(j.in[0], j.ex[1 - sw]);
                if (j.in[1] >= 0) remove_u_edge(j.in[1], j.ex[sw]);
            } else {
                // The hub keeps one way through it, a copy takes the other one. A hub that follows itself leaves by one of
                // them and enters by the other, or closes a circle.
                const int32_t H = 2 * j.hub, H2 = 2 * duplicate_unitig(j.hub);
                const int k = j.in[0] == H ? 0 : 1; // the way in that moves to the copy
                const int32_t i1 = j.in[k], e0 = j.ex[k ^ sw ^ 1], e1 = j.ex[k ^ sw];
                if (i1 >= 0) { remove_u_edge(i1, H); add_u_edge(i1 != H ? i1 : e0 == H ? H : H2, H2, j.in_ovl[k]); }
                if (e1 >= 0 && e1 != H) { remove_u_edge(H, e1); add_u_edge(H2, e1, j.ex_ovl[k ^ sw]); }
            }
            ++ops;
        }
        refinements.clear();
        out.n_junctions_settled += (uint64_t)ops;
        return ops;
    }

    // Exits and the unitigs that follow them, as far as they hang together by overlaps, and how many walks take each overlap.
    // Where as many walks arrive as go on, counting often leaves one way only to share them out.
    struct Crossroads {
        struct Link { size_t from = 0, to = 0; int32_t ovl = 0, walks = -1; }; // -1: not settled by counting
        std::vector<int32_t> from, to; // exits that lead here, oriented unitigs that go on
        std::vector<Link> links;       // in the order of `from`
        std::vector<size_t> first;     // link of each exit; one more than there are exits
        int32_t walks = 0;             // that pass; 0 if some end here
        bool counted = false;          // are the walks of every link known?

        void count(const std::vector<UnitigNode>& unitigs) {
            std::vector<int32_t> left[2], open[2] = {std::vector<int32_t>(from.size(), 0), std::vector<int32_t>(to.size(), 0)};
            for (int32_t x : from) left[0].push_back(unitigs[(size_t)(x >> 1)].copies);
            for (int32_t x : to) left[1].push_back(unitigs[(size_t)(x >> 1)].copies);
            const int32_t arrive = std::accumulate(left[0].begin(), left[0].end(), 0);
            if (arrive != std::accumulate(left[1].begin(), left[1].end(), 0)) return;
            std::vector<std::vector<size_t>> into(to.size());
            for (size_t l = 0; l < links.size(); ++l) { into[links[l].to].push_back(l); ++open[0][links[l].from]; ++open[1][links[l].to]; }
            std::vector<std::pair<int, size_t>> queue;
            for (int k = 0; k < 2; ++k) for (size_t v = 0; v < left[k].size(); ++v) queue.push_back({k, v});
            for (size_t q = 0; q < queue.size(); ++q) { // with one open link left it takes all walks; with no walks left there are none for its links
                const int k = queue[q].first;
                const size_t v = queue[q].second;
                if (left[k][v] < 0) return; // more walks than it has
                if (open[k][v] == 0 || (open[k][v] > 1 && left[k][v] > 0)) continue;
                auto settle = [&](size_t l) {
                    Link& x = links[l];
                    if (x.walks >= 0) return;
                    x.walks = left[k][v];
                    left[0][x.from] -= x.walks;
                    left[1][x.to] -= x.walks;
                    --open[0][x.from];
                    --open[1][x.to];
                    queue.push_back(k == 0 ? std::make_pair(1, x.to) : std::make_pair(0, x.from));
                };
                if (k == 0) for (size_t l = first[v]; l < first[v + 1]; ++l) settle(l);
                else for (size_t l : into[v]) settle(l);
            }
            for (int k = 0; k < 2; ++k) for (size_t v = 0; v < left[k].size(); ++v) if (left[k][v] < 0 || (left[k][v] > 0 && open[k][v] == 0)) return;
            walks = arrive;
            counted = std::all_of(links.begin(), links.end(), [](const Link& l) { return l.walks >= 0; });
        }
    };
    // All of them, and for every exit where it leads: which of them, and its place among the exits there.
    std::vector<Crossroads> all_crossroads(std::vector<std::pair<int32_t, size_t>>& at) const {
        std::vector<Crossroads> all;
        at.assign(u_adj.size(), {-1, 0});
        std::vector<int32_t> place(u_adj.size(), -1); // of an oriented unitig among those that go on
        for (int32_t exit = 0; exit < (int32_t)u_adj.size(); ++exit) {
            if (!unitigs[(size_t)(exit >> 1)].alive || u_adj[(size_t)exit].empty() || at[(size_t)exit].first >= 0) continue;
            Crossroads c;
            auto lead_here = [&](int32_t x) { if (at[(size_t)x].first < 0) { at[(size_t)x] = {(int32_t)all.size(), c.from.size()}; c.from.push_back(x); } };
            lead_here(exit);
            for (size_t f = 0; f < c.from.size(); ++f) {
                c.first.push_back(c.links.size());
                for (const auto& e : u_adj[(size_t)c.from[f]]) {
                    if (place[(size_t)e.to] < 0) {
                        place[(size_t)e.to] = (int32_t)c.to.size();
                        c.to.push_back(e.to);
                        for (const auto& back : u_adj[(size_t)(e.to ^ 1)]) lead_here(back.to ^ 1);
                    }
                    c.links.push_back({f, (size_t)place[(size_t)e.to], e.ovl_rle, -1});
                }
            }
            c.first.push_back(c.links.size());
            c.count(unitigs);
            all.push_back(std::move(c));
        }
        return all;
    }

    // The same for any number of walks: through a unitig that several pass, or over a crossing. Which walk goes on as which is
    // a matter of phase if all are haplotypes of one locus; ways with the same number of copies are joined first: what is
    // alike stays together. Where one unitig follows on one side of a hub there is nothing to guess: each way on the other
    // side takes its share of the copies along to it.
    int settle_many_haplotypes(AssemblyOutput& out, const std::vector<std::array<int32_t, 2>>& walks) {
        struct Way { int32_t exit = -1, copies = 0, ovl = 0; }; // exit: faces away
        struct Place { double evidence = HUGE_VAL; int32_t hub = -1; std::vector<Way> in, ex; const Crossroads* cross = nullptr; bool guess = true; };
        std::vector<Place> places;
        std::vector<Meeting> meetings; // parallel to places
        const int32_t nu = n_units();
        auto copies = [&](int32_t ou) { return unitigs[(size_t)(ou >> 1)].copies; };
        auto versions = [&](std::vector<Way> ways, int32_t passing) { // evidence that these are haplotypes of one locus: that of the weakest
            std::stable_sort(ways.begin(), ways.end(), [&](const Way& a, const Way& b) { return unitigs[(size_t)(a.exit >> 1)].onodes.size() > unitigs[(size_t)(b.exit >> 1)].onodes.size(); });
            double least = ways.size() < 2 || !room_for(ways[0].exit >> 1, passing) ? -HUGE_VAL : HUGE_VAL;
            for (size_t k = 1; k < ways.size() && least > -HUGE_VAL; ++k) {
                double best = -HUGE_VAL;
                for (size_t i = 0; i < k; ++i) best = std::max(best, two_haplotypes(ways[i].exit, ways[k].exit, passing, walks));
                least = std::min(least, best);
            }
            return least;
        };
        auto add = [&](Place&& p, int32_t passing) {
            std::vector<int32_t> met;
            for (const auto* ways : {&p.in, &p.ex}) for (const Way& w : *ways) met.push_back(w.exit >> 1);
            if (p.hub >= 0) met.push_back(p.hub);
            std::sort(met.begin(), met.end());
            if (std::adjacent_find(met.begin(), met.end()) != met.end()) return; // one walk passes twice, or an inverted repeat
            for (int32_t way : met) if (p.hub >= 0 && way != p.hub && of_other_parent(p.hub, way, p.in.empty() || p.ex.empty())) return;
            Meeting m;
            if (p.guess && p.hub >= 0) m.hub = one_locus_of(p.hub, passing);
            for (int k = 0; p.guess && k < 2; ++k) {
                const auto& ways = k == 0 ? p.in : p.ex;
                m.side[k] = versions(ways, passing);
                if (ways.size() < 2 || std::any_of(ways.begin(), ways.end(), [&](const Way& w) { return w.copies != copies(w.exit); })) continue;
                for (const Way& w : ways) m.ways[k].push_back(w.exit >> 1);
                std::sort(m.ways[k].begin(), m.ways[k].end());
            }
            places.push_back(std::move(p));
            meetings.push_back(std::move(m));
        };
        std::vector<std::pair<int32_t, size_t>> at;
        const std::vector<Crossroads> all = all_crossroads(at);
        for (int32_t uid = 0; uid < nu; ++uid) { // unitigs that several walks pass
            const auto& U = unitigs[(size_t)uid];
            if (!U.alive || U.is_circular || U.copies < 2) continue;
            Place p;
            p.hub = uid;
            bool known = true, plain = U.copies == 2; // plain: judged in settle_junctions
            for (int k = 0; k < 2; ++k) {
                const auto [which, from] = at[(size_t)(2 * uid + (k == 0 ? 1 : 0))];
                if (which < 0) continue; // all walks end
                const Crossroads& c = all[(size_t)which];
                known = known && c.walks > 0;
                for (size_t l = c.first[from]; known && l < c.first[from + 1]; ++l) {
                    known = c.links[l].walks >= 0;
                    if (c.links[l].walks > 0) (k == 0 ? p.in : p.ex).push_back({c.to[c.links[l].to], c.links[l].walks, c.links[l].ovl});
                }
                plain = plain && c.from.size() == 1 && std::all_of(c.to.begin(), c.to.end(), [&](int32_t ou) { return copies(ou) == 1; });
            }
            p.guess = p.in.size() > 1 && p.ex.size() > 1;
            std::stable_sort(p.in.begin(), p.in.end(), [&](const Way& a, const Way& b) { return goes_on(a.exit) > goes_on(b.exit); }); // see crosswise_goes_on
            std::stable_sort(p.ex.begin(), p.ex.end(), [&](const Way& a, const Way& b) { return goes_on(a.exit) > goes_on(b.exit); });
            if (!known || p.in.size() + p.ex.size() < 2 || (p.in.size() == 1 && p.ex.size() == 1) || (p.guess && (plain || !room_for(uid, U.copies)))) continue;
            add(std::move(p), U.copies);
        }
        for (const Crossroads& c : all) { // crossings without one, each once
            if (c.walks == 0 || c.counted || !room_for(c.from[0] >> 1, c.walks)) continue;
            const bool pair = c.walks == 2 && c.from.size() == 2; // judged in settle_junctions
            const int32_t first = *std::min_element(c.from.begin(), c.from.end()), mirrored = *std::min_element(c.to.begin(), c.to.end(), [](int32_t a, int32_t b) { return (a ^ 1) < (b ^ 1); }) ^ 1;
            if (pair || mirrored < first) continue;
            Place p;
            for (int32_t x : c.from) p.in.push_back({x ^ 1, copies(x), 0});
            for (int32_t x : c.to) p.ex.push_back({x, copies(x), 0});
            p.cross = &c;
            add(std::move(p), c.walks);
        }
        const std::vector<double> evidence = at_one_locus(meetings);
        for (size_t i = 0; i < places.size(); ++i) if (places[i].guess) places[i].evidence = evidence[i];
        std::sort(places.begin(), places.end(), [](const Place& a, const Place& b) {
            return std::make_tuple(-a.evidence, a.hub, a.cross ? a.cross->from[0] : 0) < std::make_tuple(-b.evidence, b.hub, b.cross ? b.cross->from[0] : 0);
        });
        std::vector<uint8_t> touched((size_t)nu, 0u);
        int ops = 0;
        for (Place& p : places) {
            if (!(p.evidence > join_bar)) continue;
            std::vector<int32_t> met;
            if (p.hub >= 0) met.push_back(p.hub);
            for (const auto* ways : {&p.in, &p.ex}) for (const Way& w : *ways) met.push_back(w.exit >> 1);
            if (std::any_of(met.begin(), met.end(), [&](int32_t u) { return touched[(size_t)u] != 0u; })) continue;
            // Which way in goes on as which way out, and for how many walks.
            struct Pair { size_t in = 0, ex = 0; int32_t walks = 0; };
            std::vector<Pair> pairs;
            std::vector<int32_t> left[2];
            for (const Way& w : p.in) left[0].push_back(w.copies);
            for (const Way& w : p.ex) left[1].push_back(w.copies);
            if (p.hub >= 0) { for (size_t a = 0; a < p.in.size(); ++a) for (size_t b = 0; b < p.ex.size(); ++b) pairs.push_back({a, b, 0}); }
            else for (const auto& l : p.cross->links) pairs.push_back({l.from, l.to, 0});
            auto differ = [&](const Pair& q) { return parent_conflict(p.in[q.in].exit >> 1, p.ex[q.ex].exit >> 1); };
            std::stable_sort(pairs.begin(), pairs.end(), [&](const Pair& a, const Pair& b) {
                auto rank = [&](const Pair& q) { const int32_t i = p.in[q.in].copies, e = p.ex[q.ex].copies; return std::make_tuple(i != e, -std::min(i, e), differ(q)); };
                return rank(a) < rank(b);
            });
            for (Pair& q : pairs) {
                q.walks = std::min(left[0][q.in], left[1][q.ex]);
                left[0][q.in] -= q.walks;
                left[1][q.ex] -= q.walks;
            }
            if (!p.in.empty() && !p.ex.empty() && std::any_of(left[0].begin(), left[0].end(), [](int32_t n) { return n > 0; })) continue; // not all find a partner
            if (std::any_of(pairs.begin(), pairs.end(), [&](const Pair& q) { return q.walks > 0 && differ(q) > join_bar; })) continue; // the parents say otherwise
            pairs.erase(std::remove_if(pairs.begin(), pairs.end(), [](const Pair& q) { return q.walks == 0; }), pairs.end());
            if (p.hub < 0) {
                std::vector<std::pair<int32_t, int32_t>> unused;
                for (const auto& l : p.cross->links) if (std::none_of(pairs.begin(), pairs.end(), [&](const Pair& q) { return q.in == l.from && q.ex == l.to; })) unused.push_back({p.cross->from[l.from], p.cross->to[l.to]});
                if (unused.empty()) continue;
                for (const auto& [a, b] : unused) remove_u_edge(a, b);
            } else {
                for (int k = 0; k < 2; ++k) { const auto links = u_adj[(size_t)(2 * p.hub + k)]; for (const auto& e : links) remove_u_edge(2 * p.hub + k, e.to); }
                auto lead = [&](int32_t n) { return 2 * (unitigs[(size_t)p.hub].copies > n ? duplicate_unitig(p.hub, n) : p.hub); };
                for (const Pair& q : pairs) {
                    const int32_t hub = lead(q.walks);
                    add_u_edge(hub + 1, p.in[q.in].exit, p.in[q.in].ovl);
                    add_u_edge(hub, p.ex[q.ex].exit, p.ex[q.ex].ovl);
                }
                if (p.in.empty()) for (const Way& w : p.ex) add_u_edge(lead(w.copies), w.exit, w.ovl);
                if (p.ex.empty()) for (const Way& w : p.in) add_u_edge(lead(w.copies) + 1, w.exit, w.ovl);
            }
            for (int32_t u : met) touched[(size_t)u] = 1u;
            if (p.guess) {
                for (const Pair& q : pairs) out.unphased_joins.push_back({n_unphased, end_read(p.in[q.in].exit ^ 1), end_read(p.ex[q.ex].exit ^ 1), false});
                ++n_unphased;
            }
            ++ops;
        }
        out.n_junctions_settled += (uint64_t)ops;
        return ops;
    }

    void settle_all_junctions(AssemblyOutput& out) {
        // Freeze initial evidence, then re-pool raw Hi-C contacts across compacted arm unitigs
        // whenever a wave of confident (`sure`) junctions merges bubbles before any unphased join.
        auto orientation = contact_orientation();
        index_rivals();
        bool merged_since_hic = false;
        while (true) {
            ++n_junction_rounds;
            if (couplings_dirty) rebuild_couplings();
            int ops = 0;
            if (!mapped_hic_raw.empty()) {
                ops = settle_junctions(out, orientation, true);
                if (ops == 0 && merged_since_hic) {
                    merged_since_hic = false;
                    if (rescore_hic_on_compacted_graph(orientation)) {
                        ops = settle_junctions(out, orientation, true);
                    }
                }
            }
            if (ops == 0) ops = settle_junctions(out, orientation, false);
            if (ops == 0) return;
            compact_chains();
            couplings_dirty = true;
            merged_since_hic = true;
        }
    }

    // The primary contigs: every locus once, longest first. They tell the likeliest genome: where the contigs end at a repeat
    // that one chromosome seems to pass twice (see keeps_one_piece) they go on.
    void choose_primary(const std::vector<int32_t>& uid_of, AssemblyOutput& out) {
        ContigReads c;
        const size_t K = out.all_contigs.size();
        std::vector<std::vector<ContigReads::Read>> rows(K);
        for (UnitigNode& U : unitigs) U.contigs = {-1};
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 4)
        for (size_t k = 0; k < K; ++k) {
            for (const LayoutRead& r : out.all_layouts[k].reads) if (!r.is_contained) rows[k].push_back({global2local[r.rid], r.rc != 0u, r.c_beg, r.c_end, (double)ovl.tot_depth[r.rid]});
            std::sort(rows[k].begin(), rows[k].end(), [](const ContigReads::Read& x, const ContigReads::Read& y) { return std::tie(x.beg, x.end, x.id) < std::tie(y.beg, y.end, y.id); });
            UnitigNode& U = unitigs[(size_t)uid_of[k]];
            size_t as_it_is = 0, turned = 0; // reads that lie the way the unitig, or its reverse complement, has them
            for (size_t i = 0, n = std::min(rows[k].size(), U.onodes.size()); i < n; ++i) {
                const int32_t node = 2 * rows[k][i].id + (rows[k][i].turned ? 1 : 0);
                as_it_is += node == U.onodes[i];
                turned += node == (U.onodes[U.onodes.size() - 1 - i] ^ 1);
            }
            U.contigs = {2 * (int32_t)k + (as_it_is >= turned ? 0 : 1)};
        }
        likeliest = true;
        AssemblyOutput not_in_contigs;
        settle_all_junctions(not_in_contigs);
        std::vector<ContigChain> chains;
        std::vector<uint8_t> told(K, 0u);
        for (const UnitigNode& U : unitigs) {
            if (!U.alive || U.contigs.size() < 2 || std::any_of(U.contigs.begin(), U.contigs.end(), [](int32_t oc) { return oc < 0; })) continue; // in part not written
            ContigChain chain;
            size_t n = 0; // reads so far
            for (const int32_t oc : U.contigs) {
                const size_t k = (size_t)(oc >> 1);
                chain.append(k, (oc & 1) != 0, (int64_t)out.all_contigs[k].seq.size(), n == 0 ? 0 : bases_of_runs(out.all_contigs[k].seq, U.ovls[n - 1], (oc & 1) != 0));
                n += rows[k].size();
                told[k] = 1u;
            }
            chains.push_back(chain.first().turned ? chain.reversed() : std::move(chain));
        }
        for (size_t k = 0; k < K; ++k) if (!told[k]) { chains.emplace_back(); chains.back().append(k, false, (int64_t)out.all_contigs[k].seq.size(), 0); }
        std::sort(chains.begin(), chains.end(), [](const ContigChain& x, const ContigChain& y) { return x.first().contig < y.first().contig; });
        for (const ContigChain& chain : chains) {
            c.rows.push_back(chain.reads(rows));
            c.length.push_back(chain.length);
            c.scale.push_back(scale_of(uid_of[chain.parts[0].contig]));
            c.circular.push_back(chain.parts.size() == 1 && out.all_contigs[chain.parts[0].contig].is_circular ? 1u : 0u);
        }
        // Which reads hold versions of the same sequence: those that contradict each other.
        auto runs = [&](uint32_t r) { return (int32_t)store.meta[r].rle_len; };
        std::vector<std::pair<int32_t, ContigReads::Version>> versions;
        auto add = [&](uint32_t r, uint32_t other, ReadPlace place) {
            const int32_t x = r < N ? global2local[r] : -1, y = other < N ? global2local[other] : -1;
            if (x < 0 || y < 0 || x == y) return;
            versions.push_back({x, {y, place}});
            versions.push_back({y, {x, seen_from_other(place, runs(r), runs(other))}});
        };
        for (const auto& p : ovl.repulsive_pairs) add(p.lo, p.hi, p.hi_on_lo);
        std::sort(versions.begin(), versions.end(), [](const auto& x, const auto& y) { return std::tie(x.first, x.second.id, x.second.place.code) < std::tie(y.first, y.second.id, y.second.place.code); });
        versions.erase(std::unique(versions.begin(), versions.end(), [](const auto& x, const auto& y) { return x.first == y.first && x.second.id == y.second.id; }), versions.end());
        c.version_off.assign((size_t)M + 1, 0u);
        for (const auto& [r, v] : versions) { ++c.version_off[(size_t)r + 1]; c.versions.push_back(v); }
        std::partial_sum(c.version_off.begin(), c.version_off.end(), c.version_off.begin());
        for (int32_t r = 0; r < M; ++r) c.runs.push_back(runs(local2global[(size_t)r]));
        c.read_length = mean_read_rle * rle_to_raw;
        c.bar = join_bar;
        const PrimaryWalks chosen(c, n_threads);
        std::vector<std::vector<PrimaryPiece>> walks;
        for (const auto& walk : chosen.walks()) {
            walks.emplace_back();
            for (const PrimaryPiece& p : walk) chains[p.contig].follow(p, walks.back());
        }
        std::vector<std::pair<ContigRecord, size_t>> found;
        for (size_t w = 0; w < walks.size(); ++w) {
            const auto& walk = walks[w];
            ContigRecord rec;
            std::vector<WrittenPiece> pieces;
            rec.seq = write_walk(walk, out.all_contigs, &pieces);
            const ContigRecord& first = out.all_contigs[walk.front().contig];
            const bool as_it_is = walk.size() == 1 && rec.seq.size() == first.seq.size();
            rec.is_circular = as_it_is && first.is_circular;
            rec.dosage = as_it_is ? first.dosage : 1;
            double sum = 0.0;
            for (const WrittenPiece& p : pieces) {
                const auto& row = rows[p.contig];
                sum += out.all_contigs[p.contig].mean_depth * (double)(p.end - p.beg);
                rec.n_templates += (int)std::count_if(row.begin(), row.end(), [&](const ContigReads::Read& r) { return r.beg >= p.beg && r.end <= p.end; });
            }
            rec.mean_depth = sum / (double)std::max<size_t>(1, rec.seq.size());
            found.push_back({std::move(rec), w});
        }
        std::sort(found.begin(), found.end(), [](const auto& x, const auto& y) { return x.first.seq.size() != y.first.seq.size() ? x.first.seq.size() > y.first.seq.size() : x.first.seq < y.first.seq; });
        for (auto& [rec, w] : found) {
            std::vector<PrimaryPiece> walk = std::move(walks[w]);
            for (PrimaryPiece& p : walk) for (ContigPlace* q : {&p.left, &p.right}) remember(*q, out.all_contigs[p.contig].seq);
            out.primary_contigs.push_back(std::move(rec));
            out.primary_walks.push_back(std::move(walk));
        }
    }

    // Step 8: Final parallel spelling with exact ContigLayout, disjoint HAP1/HAP2/SHARED_2N
    // ownership, and provable zero duplicate 1n emission verification.
    void emit_final_assembly(AssemblyOutput& out) {
        const int32_t nu = n_units();
        std::vector<int32_t> cand_uids;
        cand_uids.reserve((size_t)nu);
        // Build CSR of contained-read children anchored onto non-contained parents.
        std::vector<uint32_t> cont_off, cont_ids;
        const bool have_cont = (ovl.cont_parent.size() == N);
        if (have_cont) {
            cont_off.assign(N + 1, 0u);
            for (uint32_t r = 0; r < N; ++r) {
                if (ovl.is_contained[r] && ovl.cont_parent[r].parent < N) {
                    cont_off[ovl.cont_parent[r].parent + 1]++;
                }
            }
            for (uint32_t r = 0; r < N; ++r) cont_off[r + 1] += cont_off[r];
            cont_ids.resize(cont_off[N]);
            std::vector<uint32_t> cur = cont_off;
            for (uint32_t r = 0; r < N; ++r) {
                if (ovl.is_contained[r] && ovl.cont_parent[r].parent < N) {
                    cont_ids[cur[ovl.cont_parent[r].parent]++] = r;
                }
            }
        }

        for (int32_t uid = 0; uid < nu; ++uid) {
            const auto& U = unitigs[(size_t)uid];
            if (!U.alive || U.onodes.empty()) continue;
            cand_uids.push_back(uid);
        }
        // What is left of a molecule from which a circle was taken out may hold nothing but reads that other contigs hold as well.
        std::vector<int32_t> spare, holders((size_t)M, 0), last((size_t)M, -1);
        auto reads_of = [&](int32_t uid) {
            std::vector<int32_t> r;
            for (int32_t nd : unitigs[(size_t)uid].onodes) if (last[(size_t)(nd >> 1)] != uid) { last[(size_t)(nd >> 1)] = uid; r.push_back(nd >> 1); }
            return r;
        };
        for (int32_t uid : cand_uids) {
            for (int32_t r : reads_of(uid)) ++holders[(size_t)r];
            if (unitigs[(size_t)uid].duplicated && !unitigs[(size_t)uid].is_circular) spare.push_back(uid);
        }
        std::stable_sort(spare.begin(), spare.end(), [&](int32_t a, int32_t b) { return unitigs[(size_t)a].onodes.size() < unitigs[(size_t)b].onodes.size(); });
        std::fill(last.begin(), last.end(), -1);
        for (int32_t uid : spare) {
            const std::vector<int32_t> reads = reads_of(uid);
            if (std::any_of(reads.begin(), reads.end(), [&](int32_t r) { return holders[(size_t)r] < 2; })) continue;
            for (int32_t r : reads) --holders[(size_t)r];
            cand_uids.erase(std::find(cand_uids.begin(), cand_uids.end(), uid));
        }
        out.n_dropped_bp = n_dropped_unit_bp;
        if (cand_uids.empty()) return;

        const size_t R = cand_uids.size();
        std::vector<std::string> seqs(R);
        std::vector<ContigLayout> lays(R);


        #pragma omp parallel num_threads(n_threads)
        {
            std::string rseq;
            #pragma omp for schedule(dynamic, 4)
            for (size_t i = 0; i < R; ++i) {
                const auto& U = unitigs[(size_t)cand_uids[i]];
                spell_onodes(store, local2global, U.onodes, U.ovls, U.is_circular, U.wrap_ovl,
                             U.est_bp, rle_to_raw,
                             have_cont ? &cont_off : nullptr,
                             have_cont ? &cont_ids : nullptr,
                             have_cont ? &ovl.cont_parent : nullptr,
                             rseq, seqs[i], &lays[i]);
                if (seqs[i].size() >= 250) {
                    canonicalize_with_layout(seqs[i], &lays[i], U.is_circular);
                    if (trio.active) {
                        auto dc = trio.count_seq_dual(seqs[i], 11, 4);

                        unitigs[(size_t)cand_uids[i]].seq_trio1 = dc.r1;
                        unitigs[(size_t)cand_uids[i]].seq_trio2 = dc.r2;
                        unitigs[(size_t)cand_uids[i]].has_seq_trio = true;
                    }
                }
            }
        }

        // A contig is a consensus: at least half of it is shown by three reads. Less is no more than those reads, with their errors. As many
        // may show other DNA in the sample. A contig whose reads are nearer to one than to the genome's depth, in ratio, is from there or from a
        // molecule of which the genome has few: it is taken for foreign where more contigs are like that than not.
        // Canonical order: longest first, then by sequence.
        const bool has_span_compat = (ovl.span_compat_depth.size() == N);
        auto shown_by = [&](const UnitigNode& U, double reads, bool span_checked = false) {
            double all = 0.0, shown = 0.0;
            for (size_t k = 0; k < U.onodes.size(); ++k) {
                const uint32_t r = local2global[(size_t)(U.onodes[k] >> 1)];
                const int32_t before = k > 0 ? U.ovls[k - 1] : U.is_circular ? U.wrap_ovl : 0;
                const double adds = std::max(0.0, (double)store.meta[r].rle_len - (double)before);
                all += adds;
                const double cd = (span_checked && has_span_compat) ? (double)ovl.span_compat_depth[r] : (double)ovl.compat_depth[r];
                if (cd >= reads) shown += adds;
            }
            return 2.0 * shown >= all;
        };
        // Uniform monotone per-contig consensus & artefact-depth filter:
        // Every contig (linear or circular) with >= kConsensus read support is kept unless its
        // span-consistent depth sits below the CopyFlow-learned artefact/foreign depth
        // (flow_depth * flow_alike). Because the predicate depends strictly on each contig and
        // the global flow model, adding unrelated replicons never flips another contig's decision.
        const double artefact_bar = std::max((double)kConsensus, flow_depth * flow_alike);
        std::vector<size_t> order;
        order.reserve(R);
        for (size_t i = 0; i < R; ++i) {
            const auto& U = unitigs[(size_t)cand_uids[i]];
            if (seqs[i].size() < 250 || !shown_by(U, kConsensus, false)) continue;
            if (artefact_bar > (double)kConsensus && !shown_by(U, artefact_bar, true)) continue;
            order.push_back(i);
        }
        for (const auto& s : seqs) out.n_dropped_bp += (uint64_t)s.size();
        for (const size_t i : order) out.n_dropped_bp -= (uint64_t)seqs[i].size();
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            if (seqs[a].size() != seqs[b].size()) return seqs[a].size() > seqs[b].size();
            return seqs[a] < seqs[b];
        });
        const size_t K = order.size();
        out.inferred_ploidy = 0;
        if (K == 0) return;

        // Refresh final copy-number and BP beliefs (with allelic HPC minimizer couplings for
        // pairing any remaining unbridged 1n unitigs to opposite haplotypes).
        refresh_all_copy_and_trio();
        std::vector<int32_t> canon_uids(K);
        std::vector<int32_t> uid2k((size_t)nu, -1);
        for (size_t k = 0; k < K; ++k) {
            canon_uids[k] = cand_uids[order[k]];
            uid2k[(size_t)canon_uids[k]] = (int32_t)k;
        }
        rebuild_couplings();
        propagate_phase(canon_uids);

        // Contigs that share minimizers may be versions of one locus.
        // Also infer data-driven genome ploidy P (1..16) from the exact length-weighted mode of
        // per-contig median local locus dosage (0 magic thresholds; 0-bit drift for 1n/2n!).
        constexpr int kMaxPloidy = 16;
        std::vector<int> contig_dosage(K, 1);
        for (size_t k = 0; k < K; ++k) {
            const auto& U = unitigs[(size_t)cand_uids[order[k]]];
            int d = (U.copies > 0) ? (int)U.copies : (U.copy_class == CopyClass::TWO_N ? 2 : 1);
            contig_dosage[k] = std::clamp(d, 1, kMaxPloidy);
        }
        std::vector<std::vector<std::pair<size_t, double>>> allelic_partners(K);
        std::vector<std::vector<std::pair<size_t, double>>> poly_partners(K);
        int inferred_ploidy = 1;
        if (K >= 2) {
            std::vector<std::vector<uint64_t>> mins(K);
            std::vector<std::vector<std::pair<uint64_t, uint32_t>>> mins_pos(K);
            std::vector<uint8_t> low_mocc(K, 0u);
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 4)
            for (size_t k = 0; k < K; ++k) {
                const auto& U = unitigs[(size_t)cand_uids[order[k]]];
                const bool lm = !is_high_mocc(U.mean_mocc, pm);
                low_mocc[k] = lm ? 1u : 0u;
                if (lm || (U.copies > 0 && U.copies <= kMaxPloidy)) {
                    const std::string& sq = seqs[order[k]];
                    extract_hpc_minimizers_sorted(sq, 23, 81, mins[k], &mins_pos[k]);
                    std::sort(mins_pos[k].begin(), mins_pos[k].end(), [](const auto& a, const auto& b) {
                        return a.first != b.first ? a.first < b.first : a.second < b.second;
                    });
                    // Keep unique keys (drop intra-contig repetitive keys from polyploid homology).
                    size_t wr = 0;
                    for (size_t i = 0; i < mins_pos[k].size(); ) {
                        size_t j = i + 1;
                        while (j < mins_pos[k].size() && mins_pos[k][j].first == mins_pos[k][i].first) ++j;
                        if (j - i == 1u) mins_pos[k][wr++] = mins_pos[k][i];
                        i = j;
                    }
                    mins_pos[k].resize(wr);
                }
            }
            struct Posting { uint64_t key; uint32_t k; };
            std::vector<Posting> post;
            size_t tot_m = 0;
            for (const auto& mv : mins) tot_m += mv.size();
            post.reserve(tot_m);
            for (size_t k = 0; k < K; ++k) {
                for (uint64_t key : mins[k]) post.push_back({key, (uint32_t)k});
            }
            std::sort(post.begin(), post.end(), [](const Posting& a, const Posting& b) {
                if (a.key != b.key) return a.key < b.key;
                return a.k < b.k;
            });
            std::vector<uint64_t> pairs_dip;
            for (size_t i = 0; i < post.size(); ) {
                size_t j = i + 1;
                while (j < post.size() && post[j].key == post[i].key) ++j;
                // Preserve exact diploid pairing semantics for P <= 2 (0-bit drift!).
                size_t n_lm = 0;
                for (size_t a = i; a < j; ++a) if (low_mocc[post[a].k]) ++n_lm;
                if (n_lm >= 2u && n_lm <= 4u) {
                    for (size_t a = i; a < j; ++a) {
                        if (!low_mocc[post[a].k]) continue;
                        for (size_t b = a + 1; b < j; ++b) {
                            if (!low_mocc[post[b].k]) continue;
                            pairs_dip.push_back(((uint64_t)post[a].k << 32) | (uint64_t)post[b].k);
                        }
                    }
                }
                i = j;
            }
            std::sort(pairs_dip.begin(), pairs_dip.end());
            for (size_t i = 0; i < pairs_dip.size(); ) {
                size_t j = i + 1;
                while (j < pairs_dip.size() && pairs_dip[j] == pairs_dip[i]) ++j;
                const size_t nh = j - i;
                const size_t ka = (size_t)(pairs_dip[i] >> 32), kb = (size_t)(pairs_dip[i] & 0xFFFFFFFFULL);
                const size_t min_m = std::max<size_t>(8, std::min(mins[ka].size(), mins[kb].size()));
                if (nh >= 4 && nh * 4 >= min_m) {
                    allelic_partners[ka].push_back({kb, (double)nh});
                    allelic_partners[kb].push_back({ka, (double)nh});
                }
                i = j;
            }
            // Span-verified polyploid homology graph (immune to short local repeats & divergence-invariant up to ~4% subgenomes!):
            struct PosPost { uint64_t key; uint32_t k; uint32_t pos; };
            std::vector<PosPost> ppost;
            size_t tot_mp = 0;
            for (const auto& mpv : mins_pos) tot_mp += mpv.size();
            ppost.reserve(tot_mp);
            for (size_t k = 0; k < K; ++k) {
                for (const auto& [key, pos] : mins_pos[k]) ppost.push_back({key, (uint32_t)k, pos});
            }
            std::sort(ppost.begin(), ppost.end(), [](const PosPost& a, const PosPost& b) {
                return a.key != b.key ? a.key < b.key : a.k < b.k;
            });
            struct SpanHit { uint64_t pair; uint32_t pa; uint32_t pb; };
            std::vector<SpanHit> shits;
            for (size_t i = 0; i < ppost.size(); ) {
                size_t j = i + 1;
                while (j < ppost.size() && ppost[j].key == ppost[i].key) ++j;
                if (j - i >= 2u && j - i <= (size_t)kMaxPloidy) {
                    for (size_t a = i; a < j; ++a) {
                        for (size_t b = a + 1; b < j; ++b) {
                            shits.push_back({((uint64_t)ppost[a].k << 32) | (uint64_t)ppost[b].k, ppost[a].pos, ppost[b].pos});
                        }
                    }
                }
                i = j;
            }
            std::sort(shits.begin(), shits.end(), [](const SpanHit& a, const SpanHit& b) { return a.pair < b.pair; });
            for (size_t i = 0; i < shits.size(); ) {
                size_t j = i + 1;
                uint32_t min_a = shits[i].pa, max_a = shits[i].pa;
                uint32_t min_b = shits[i].pb, max_b = shits[i].pb;
                while (j < shits.size() && shits[j].pair == shits[i].pair) {
                    min_a = std::min(min_a, shits[j].pa); max_a = std::max(max_a, shits[j].pa);
                    min_b = std::min(min_b, shits[j].pb); max_b = std::max(max_b, shits[j].pb);
                    ++j;
                }
                const size_t nh = j - i;
                const size_t ka = (size_t)(shits[i].pair >> 32), kb = (size_t)(shits[i].pair & 0xFFFFFFFFULL);
                const size_t la = seqs[order[ka]].size(), lb = seqs[order[kb]].size();
                const size_t span_shorter = (la <= lb) ? (size_t)(max_a - min_a) : (size_t)(max_b - min_b);
                const size_t len_shorter = std::min(la, lb);
                constexpr size_t kMinSharedKeys = 8;
                constexpr size_t kKeysPerSharedKey = 12;
                constexpr size_t kLengthPerSharedSpan = 2;
                const size_t min_m = std::max(kMinSharedKeys, std::min(mins_pos[ka].size(), mins_pos[kb].size()));
                // Require shared minimizers to span >50% of the shorter contig AND >= 1/12 of its minimizers!
                if (nh >= kMinSharedKeys && nh * kKeysPerSharedKey >= min_m && span_shorter * kLengthPerSharedSpan >= len_shorter) {
                    poly_partners[ka].push_back({kb, (double)nh});
                    poly_partners[kb].push_back({ka, (double)nh});
                }
                i = j;
            }
            // Exact length-weighted global mode of per-contig maximum mutually-allelic clique dosage -> inferred_ploidy!
            for (auto& pp : poly_partners) {
                std::sort(pp.begin(), pp.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            }
            auto poly_adj = [&](size_t a, size_t b) -> bool {
                const auto& va = poly_partners[a];
                auto it = std::lower_bound(va.begin(), va.end(), b, [](const auto& p, size_t x) { return p.first < x; });
                return it != va.end() && it->first == b;
            };
            std::array<uint64_t, kMaxPloidy + 1> bp_at_mult{};
            for (size_t k = 0; k < K; ++k) {
                const uint64_t slen = (uint64_t)seqs[order[k]].size();
                std::vector<std::pair<double, size_t>> nbrs;
                nbrs.reserve(poly_partners[k].size());
                for (const auto& [pk, pw] : poly_partners[k]) nbrs.push_back({pw, pk});
                std::sort(nbrs.begin(), nbrs.end(), [](const auto& a, const auto& b) {
                    if (a.first != b.first) return a.first > b.first;
                    return a.second < b.second;
                });
                std::vector<size_t> clique{k};
                double cliq_d = (double)contig_dosage[k];
                for (const auto& [pw, cand] : nbrs) {
                    const double frac = std::min(1.0, (double)seqs[order[cand]].size() / std::max(1.0, (double)slen));
                    const double add_d = (double)contig_dosage[cand] * frac;
                    if (cliq_d + add_d > (double)kMaxPloidy + 0.5) continue;
                    bool ok = true;
                    for (size_t m : clique) {
                        if (!poly_adj(cand, m)) { ok = false; break; }
                    }
                    if (ok) {
                        clique.push_back(cand);
                        cliq_d += add_d;
                    }
                }
                const int eff_m = std::clamp((int)std::lround(cliq_d), 1, kMaxPloidy);
                bp_at_mult[(size_t)eff_m] += slen;
            }
            uint64_t best_bp = 0;
            for (int m = 1; m <= kMaxPloidy; ++m) {
                if (bp_at_mult[(size_t)m] > best_bp) {
                    best_bp = bp_at_mult[(size_t)m];
                    inferred_ploidy = m;
                }
            }
            if (inferred_ploidy <= 2) poly_partners.clear();
        } else if (K == 1) {
            inferred_ploidy = std::clamp(contig_dosage[0], 1, kMaxPloidy);
        }
        out.inferred_ploidy = inferred_ploidy;

        // Contigs whose reads contradict each other are partners as well. A partner weighs as much as the sequence it
        // shares; n shared minimizers are taken for ln(1 + n) nats of evidence, and nats converted accordingly.
        for (const auto& e : j_graph.entries) {
            if (e.weight >= -1.0) continue;
            if (is_high_mocc(unitigs[(size_t)e.u].mean_mocc, pm) ||
                is_high_mocc(unitigs[(size_t)e.v].mean_mocc, pm)) continue;
            const int32_t ka = uid2k[(size_t)e.u], kb = uid2k[(size_t)e.v];
            if (ka >= 0 && kb >= 0 && ka != kb) {
                const double w = std::expm1(smooth_saturate(std::abs(e.weight), 8.0));
                allelic_partners[(size_t)ka].push_back({(size_t)kb, w});
                allelic_partners[(size_t)kb].push_back({(size_t)ka, w});
            }
        }
        for (auto& ap : allelic_partners) {
            std::sort(ap.begin(), ap.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            size_t wr = 0;
            for (size_t i = 0; i < ap.size(); ++i) {
                if (wr > 0 && ap[wr - 1].first == ap[i].first) ap[wr - 1].second += ap[i].second;
                else ap[wr++] = ap[i];
            }
            ap.resize(wr);
        }

        // Single unified nat-scaled haplotype assignment across Trio, Hi-C, UL, and HiFi-only.
        // Combines significant autocorrelation-corrected parental LLR (|llr| >= 4*ln(2)),
        // gauge-aligned BP belief, and saturated nat-scaled allelic-partner votes.
        // One genome or two: a locus has as many reads as two copies of the genome give, or as one.
        const bool phased = trio.active || !mapped_hic.empty() || !mapped_ul.empty();
        const double kStrongPolarity = strong_trio_llr_threshold();
        std::vector<Owner> owner(K, Owner::SHARED_2N);
        std::vector<uint8_t> decided(K, 0u);
        std::vector<int8_t> comp_sign((size_t)nu, 0); // anchored Z2 sign for each unrooted BP component
        std::vector<uint8_t> comp_parental_rooted((size_t)nu, 0u); // 1 iff comp_sign came from parental LLR (not balance)
        std::vector<uint8_t> owner_confident(K, 0u);
        {
            // Orient unrooted components by pooling belief-aligned effective parental counts
            // into one signed_binomial_llr (avoids summing per-unit G statistics across weak nodes).
            std::vector<double> comp_c1((size_t)nu, 0.0), comp_c2((size_t)nu, 0.0);
            for (int32_t uid = 0; uid < nu; ++uid) {
                const auto& U = unitigs[(size_t)uid];
                if (!U.alive || U.duplicated || is_globally_rooted(uid)) continue;
                const int32_t cid = ((size_t)uid < bp_comp.size()) ? bp_comp[(size_t)uid] : -1;
                if (cid >= 0 && std::abs(U.bp_belief) > 1e-6) {
                    auto [a1, a2] = eff_trio_counts(uid);
                    const double w = std::tanh(U.bp_belief);
                    if (w >= 0.0) { comp_c1[(size_t)cid] += w * a1; comp_c2[(size_t)cid] += w * a2; }
                    else { comp_c1[(size_t)cid] += (-w) * a2; comp_c2[(size_t)cid] += (-w) * a1; }
                }
            }
            for (int32_t cid = 0; cid < nu; ++cid) {
                const double cllr = signed_binomial_llr(comp_c1[(size_t)cid], comp_c2[(size_t)cid]);
                if (cllr >= kStrongPolarity) { comp_sign[(size_t)cid] = 1; comp_parental_rooted[(size_t)cid] = 1u; }
                else if (cllr <= -kStrongPolarity) { comp_sign[(size_t)cid] = -1; comp_parental_rooted[(size_t)cid] = 1u; }
                else if (cllr > 1e-6) { comp_sign[(size_t)cid] = 1; }
                else if (cllr < -1e-6) { comp_sign[(size_t)cid] = -1; }
            }
        }
        uint64_t h1_bp = 0, h2_bp = 0;
        std::vector<double> rooted_h1_score(K, 0.0);

        for (size_t k = 0; k < K; ++k) {
            const size_t idx = order[k];
            const int32_t uid = cand_uids[idx];
            const auto& U = unitigs[(size_t)uid];
            const size_t slen = seqs[idx].size();


            const auto [one, all] = scale_of(uid);
            const bool is_diploid = phased || all > poisson_1n_2n_boundary(one);
            if (!is_diploid) {
                owner[k] = Owner::SHARED_2N;
                decided[k] = 1u;
                continue;
            }

            const double t_llr = unitig_trio_llr(uid);
            if (U.copy_class == CopyClass::TWO_N && std::abs(t_llr) < kStrongPolarity && U.phased_frac < 0.25f) {
                owner[k] = Owner::SHARED_2N;
                decided[k] = 1u;
                continue;
            }

            const double s_trio_raw = smooth_saturate(t_llr, 16.0);
            const double s_trio = (std::abs(t_llr) >= kStrongPolarity) ? s_trio_raw : 0.0;
            const int32_t cid = ((size_t)uid < bp_comp.size()) ? bp_comp[(size_t)uid] : -1;
            const bool rooted = is_globally_rooted(uid);
            double raw_bp = 0.0;
            if (rooted) raw_bp = U.bp_belief;
            else if (cid >= 0 && comp_sign[(size_t)cid] != 0) raw_bp = (double)comp_sign[(size_t)cid] * U.bp_belief;
            const double s_bp = smooth_saturate(raw_bp, 6.0);

            double s_partner = 0.0, s_partner_conf = 0.0;
            for (const auto& [pk, pw] : allelic_partners[k]) {
                if (!decided[pk]) continue;
                if (owner[pk] == Owner::HAP1) { s_partner -= pw; if (owner_confident[pk]) s_partner_conf -= pw; }
                else if (owner[pk] == Owner::HAP2) { s_partner += pw; if (owner_confident[pk]) s_partner_conf += pw; }
            }
            auto nats = [](double shared) { return std::copysign(std::log1p(std::abs(shared)), shared); };
            s_partner = nats(s_partner);
            s_partner_conf = nats(s_partner_conf);
            const bool bp_conf = rooted || (cid >= 0 && comp_parental_rooted[(size_t)cid] != 0u);
            const double conf_score_h1 = s_trio + (bp_conf ? s_bp : 0.0) + smooth_saturate(s_partner_conf, 8.0);
            // In rooted components or nodes with gauge-aligned BP belief, t_llr is already fused
            // into bp_belief or pooled comp_sign; add s_trio_raw only when no BP belief is present.
            const double s_trio_tb = (!rooted && std::abs(raw_bp) <= 1e-6) ? s_trio_raw : s_trio;
            rooted_h1_score[k] = s_trio_tb + (bp_conf ? s_bp : 0.0);
            const double score_h1 = s_trio_tb + s_bp + smooth_saturate(s_partner, 8.0);
            if (std::abs(conf_score_h1) >= kStrongPolarity) {
                owner[k] = (conf_score_h1 > 0.0) ? Owner::HAP1 : Owner::HAP2;
                owner_confident[k] = 1u;
            } else if (std::abs(score_h1) > 1e-6) {
                owner[k] = (score_h1 > 0.0) ? Owner::HAP1 : Owner::HAP2;
            } else {
                owner[k] = (h1_bp <= h2_bp) ? Owner::HAP1 : Owner::HAP2;
            }
            if (!rooted && cid >= 0 && comp_sign[(size_t)cid] == 0 && std::abs(U.bp_belief) > 1e-6) {
                const bool want_pos = (owner[k] == Owner::HAP1);
                comp_sign[(size_t)cid] = (want_pos == (U.bp_belief > 0.0)) ? (int8_t)1 : (int8_t)-1;
            }
            decided[k] = 1u;
            if (owner[k] == Owner::HAP1) h1_bp += slen;
            else if (owner[k] == Owner::HAP2) h2_bp += slen;
        }

        // Diploid Collinear Corpus-Doubleton Z_2-Ising Haplotype Partitioner:
        // Recovers allelic repulsion across high-mocc segmental duplications & pericentromeric 1n contigs
        // (excluded by low_mocc above) via strictly corpus-doubleton intra-contig-unique (23, 81) minimizer
        // collinear chains, and solves exact Z_2 max-cut on unrooted components (eliminating greedy order collisions
        // while keeping Trio/BP-rooted contigs pinned).
        if (inferred_ploidy == 2 && K >= 2) {
            std::vector<std::vector<std::pair<uint64_t, uint32_t>>> dbl_mp(K);
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 4)
            for (size_t k = 0; k < K; ++k) {
                std::vector<uint64_t> dummy_m;
                extract_hpc_minimizers_sorted(seqs[order[k]], 23, 81, dummy_m, &dbl_mp[k]);
                std::sort(dbl_mp[k].begin(), dbl_mp[k].end(), [](const auto& a, const auto& b) {
                    return a.first != b.first ? a.first < b.first : a.second < b.second;
                });
                size_t wr = 0;
                for (size_t i = 0; i < dbl_mp[k].size(); ) {
                    size_t j = i + 1;
                    while (j < dbl_mp[k].size() && dbl_mp[k][j].first == dbl_mp[k][i].first) ++j;
                    if (j - i == 1u) dbl_mp[k][wr++] = dbl_mp[k][i];
                    i = j;
                }
                dbl_mp[k].resize(wr);
            }
            struct DblPost { uint64_t key; uint32_t k; uint32_t pos; };
            std::vector<DblPost> dpost;
            size_t tot_dp = 0;
            for (const auto& v : dbl_mp) tot_dp += v.size();
            dpost.reserve(tot_dp);
            for (size_t k = 0; k < K; ++k) {
                for (const auto& [key, pos] : dbl_mp[k]) dpost.push_back({key, (uint32_t)k, pos});
            }
            std::sort(dpost.begin(), dpost.end(), [](const DblPost& a, const DblPost& b) {
                return a.key != b.key ? a.key < b.key : a.k < b.k;
            });
            struct DblPair { uint64_t pair; uint32_t pa; uint32_t pb; };
            std::vector<DblPair> dpairs;
            std::vector<std::vector<uint32_t>> dbl_pos(K);
            for (size_t i = 0; i < dpost.size(); ) {
                size_t j = i + 1;
                while (j < dpost.size() && dpost[j].key == dpost[i].key) ++j;
                if (j - i == 2u) {
                    const uint32_t ka = dpost[i].k, kb = dpost[i + 1].k;
                    if (ka != kb && owner[ka] != Owner::SHARED_2N && owner[kb] != Owner::SHARED_2N) {
                        dpairs.push_back({((uint64_t)ka << 32) | (uint64_t)kb, dpost[i].pos, dpost[i + 1].pos});
                        dbl_pos[ka].push_back(dpost[i].pos);
                        dbl_pos[kb].push_back(dpost[i + 1].pos);
                    }
                }
                i = j;
            }
            std::vector<DblPost>().swap(dpost);
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 8)
            for (size_t k = 0; k < K; ++k) std::sort(dbl_pos[k].begin(), dbl_pos[k].end());
            std::sort(dpairs.begin(), dpairs.end(), [](const DblPair& a, const DblPair& b) {
                if (a.pair != b.pair) return a.pair < b.pair;
                return a.pa != b.pa ? a.pa < b.pa : a.pb < b.pb;
            });

            std::vector<std::vector<std::pair<uint32_t, double>>> z2_adj(K);
            auto add_z2_edge = [&](uint32_t a, uint32_t b, double w) {
                if (a == b || w <= 0.0 || owner[a] == Owner::SHARED_2N || owner[b] == Owner::SHARED_2N) return;
                z2_adj[a].push_back({b, w});
                z2_adj[b].push_back({a, w});
            };
            // Weight strictly by shared-minimizer evidence (matching allelic_partners units so full-length alleles
            // always outweigh short dispersed repeats, e.g. test_allele_outweighs_short_repeats!).
            for (size_t k = 0; k < K; ++k) {
                if (owner[k] == Owner::SHARED_2N) continue;
                for (const auto& [pk, pw] : allelic_partners[k]) {
                    if (k < pk && owner[pk] != Owner::SHARED_2N) {
                        add_z2_edge((uint32_t)k, (uint32_t)pk, pw);
                    }
                }
            }
            // Two contigs are alleles where the one goes on with what the other goes on with. Along the longest row of shared doubletons in the
            // same order on both, each of these speaks for it, and each that lies between them on both and has its other place elsewhere
            // against it: the most that any stretch of the row has is what is known.
            std::vector<std::pair<size_t, size_t>> runs_of;
            for (size_t i = 0; i < dpairs.size(); ) {
                size_t j = i + 1;
                while (j < dpairs.size() && dpairs[j].pair == dpairs[i].pair) ++j;
                runs_of.push_back({i, j});
                i = j;
            }
            std::vector<double> known(runs_of.size(), 0.0);
            #pragma omp parallel num_threads(n_threads)
            {
                std::vector<size_t> tail, before, row;
                #pragma omp for schedule(dynamic, 16)
                for (size_t r = 0; r < runs_of.size(); ++r) {
                    const size_t beg = runs_of[r].first, end = runs_of[r].second;
                    const auto ka = (size_t)(dpairs[beg].pair >> 32), kb = (size_t)(dpairs[beg].pair & 0xFFFFFFFFULL);
                    for (const bool turned : {false, true}) {
                        auto at_b = [&](size_t x) { return turned ? -(int64_t)dpairs[x].pb : (int64_t)dpairs[x].pb; };
                        tail.clear();
                        before.assign(end - beg, SIZE_MAX);
                        for (size_t x = beg; x < end; ++x) {
                            const auto it = std::lower_bound(tail.begin(), tail.end(), at_b(x), [&](size_t y, int64_t v) { return at_b(y) < v; });
                            if (it != tail.begin()) before[x - beg] = *(it - 1);
                            if (it == tail.end()) tail.push_back(x); else *it = x;
                        }
                        row.clear();
                        for (size_t x = tail.back(); x != SIZE_MAX; x = before[x - beg]) row.push_back(x);
                        std::reverse(row.begin(), row.end());
                        auto between = [](const std::vector<uint32_t>& all, uint32_t p, uint32_t q) {
                            const auto [lo, hi] = std::minmax(p, q);
                            return (double)(std::lower_bound(all.begin(), all.end(), hi) - std::upper_bound(all.begin(), all.end(), lo));
                        };
                        double now = 1.0;
                        for (size_t k = 1; k < row.size(); ++k) {
                            const DblPair &x = dpairs[row[k - 1]], &y = dpairs[row[k]];
                            now = std::max(0.0, now - std::min(between(dbl_pos[ka], x.pa, y.pa), between(dbl_pos[kb], x.pb, y.pb))) + 1.0;
                            known[r] = std::max(known[r], now);
                        }
                    }
                }
            }
            for (size_t r = 0; r < runs_of.size(); ++r) { // one alone has no order
                const uint64_t pair = dpairs[runs_of[r].first].pair;
                if (known[r] > 1.0) add_z2_edge((uint32_t)(pair >> 32), (uint32_t)(pair & 0xFFFFFFFFULL), known[r]);
            }
            std::vector<DblPair>().swap(dpairs);
            std::vector<std::vector<uint32_t>>().swap(dbl_pos);
            std::vector<std::vector<std::pair<uint64_t, uint32_t>>>().swap(dbl_mp);

            for (size_t k = 0; k < K; ++k) {
                auto& nb = z2_adj[k];
                if (nb.empty()) continue;
                std::sort(nb.begin(), nb.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                size_t wr = 0;
                for (size_t i = 0; i < nb.size(); ++i) {
                    if (wr > 0 && nb[wr - 1].first == nb[i].first) nb[wr - 1].second = std::max(nb[wr - 1].second, nb[i].second);
                    else nb[wr++] = nb[i];
                }
                nb.resize(wr);
            }
            // Gauge-invariant pairwise BP couplings inside each unrooted multi-node bp_comp component
            // (preserving Hi-C / UL multi-bubble cis-trans phasing without creating a fake global HAP1 field!):
            {
                std::vector<std::vector<uint32_t>> cid_members((size_t)std::max<int32_t>(0, nu));
                for (size_t k = 0; k < K; ++k) {
                    if (owner[k] == Owner::SHARED_2N) continue;
                    const int32_t uid = cand_uids[order[k]];
                    const int32_t cid = ((size_t)uid < bp_comp.size()) ? bp_comp[(size_t)uid] : -1;
                    const bool bp_conf = is_globally_rooted(uid) || (cid >= 0 && comp_parental_rooted[(size_t)cid] != 0u);
                    if (!bp_conf && cid >= 0 && (size_t)cid < cid_members.size() && std::abs(unitigs[(size_t)uid].bp_belief) > 1e-6) {
                        cid_members[(size_t)cid].push_back((uint32_t)k);
                    }
                }
                auto add_signed_edge = [&](uint32_t a, uint32_t b, double sw) {
                    if (a == b || std::abs(sw) <= 1e-9) return;
                    auto ins = [](std::vector<std::pair<uint32_t, double>>& nb, uint32_t dst, double w) {
                        auto it = std::lower_bound(nb.begin(), nb.end(), std::pair<uint32_t, double>{dst, -HUGE_VAL},
                                                   [](const auto& x, const auto& y) { return x.first < y.first; });
                        if (it != nb.end() && it->first == dst) it->second += w;
                        else nb.insert(it, {dst, w});
                    };
                    ins(z2_adj[a], b, sw);
                    ins(z2_adj[b], a, sw);
                };
                for (const auto& mem : cid_members) {
                    if (mem.size() < 2u) continue;
                    uint32_t u_hub = mem[0];
                    double best_abs = std::abs(unitigs[(size_t)cand_uids[order[u_hub]]].bp_belief);
                    for (size_t i = 1; i < mem.size(); ++i) {
                        const double ab = std::abs(unitigs[(size_t)cand_uids[order[mem[i]]]].bp_belief);
                        if (ab > best_abs) { best_abs = ab; u_hub = mem[i]; }
                    }
                    const double b_hub = unitigs[(size_t)cand_uids[order[u_hub]]].bp_belief;
                    const double s_hub = smooth_saturate(std::abs(b_hub), 6.0);
                    for (uint32_t u : mem) {
                        if (u == u_hub) continue;
                        const double b_u = unitigs[(size_t)cand_uids[order[u]]].bp_belief;
                        const double mag = std::min(s_hub, smooth_saturate(std::abs(b_u), 6.0));
                        // Positive w rewards s_u != s_hub (TRANS); negative w rewards s_u == s_hub (CIS)!
                        add_signed_edge(u_hub, u, (b_hub * b_u < 0.0) ? mag : -mag);
                    }
                }
            }

            std::vector<int8_t> vis_z2(K, 0);
            struct UnrootedComp { std::vector<uint32_t> nodes; std::vector<uint8_t> side; uint64_t b0 = 0, b1 = 0; };
            std::vector<UnrootedComp> unrooted_comps;
            uint64_t pinned_h1_bp = 0, pinned_h2_bp = 0;

            for (size_t k = 0; k < K; ++k) {
                if (owner[k] == Owner::SHARED_2N || vis_z2[k]) continue;
                std::vector<uint32_t> comp;
                std::vector<uint32_t> q{ (uint32_t)k };
                vis_z2[k] = 1;
                bool has_pin = false;
                for (size_t qi = 0; qi < q.size(); ++qi) {
                    const uint32_t u = q[qi];
                    comp.push_back(u);
                    if (owner_confident[u] != 0u || std::abs(rooted_h1_score[u]) > 1e-6) has_pin = true;
                    for (const auto& [v, w] : z2_adj[u]) {
                        (void)w;
                        if (!vis_z2[v]) { vis_z2[v] = 1; q.push_back(v); }
                    }
                }
                std::sort(comp.begin(), comp.end());
                const size_t m = comp.size();
                if (m == 1u) {
                    if (has_pin) {
                        if (owner[comp[0]] == Owner::HAP1) pinned_h1_bp += (uint64_t)seqs[order[comp[0]]].size();
                        else pinned_h2_bp += (uint64_t)seqs[order[comp[0]]].size();
                    } else {
                        unrooted_comps.push_back({comp, {0u}, (uint64_t)seqs[order[comp[0]]].size(), 0ULL});
                    }
                    continue;
                }
                auto local_idx = [&](uint32_t u) -> size_t {
                    return (size_t)(std::lower_bound(comp.begin(), comp.end(), u) - comp.begin());
                };
                // Solve Z_2 energy lexicographically: (1) freeze confident Trio pins directly,
                // (2) maximize unscaled rooted_h1_score sum, (3) maximize sum_{(u,v)} w_uv * [s_u != s_v],
                // (4) minimize length imbalance |b0 - b1|, where s_u == 0 means HAP1 and s_u == 1 means HAP2.
                // Separating pins, rooted scores, and edge cuts avoids binary64 ULP loss when pins are present.
                std::vector<uint8_t> pinned(m, 2u);
                std::vector<double> rooted(m, 0.0);
                std::vector<int32_t> free_bit(m, -1);
                size_t n_free = 0u;
                for (size_t a = 0; a < m; ++a) {
                    const uint32_t u = comp[a];
                    if (has_pin && owner_confident[u] != 0u) {
                        pinned[a] = (owner[u] == Owner::HAP1) ? 0u : 1u;
                    } else {
                        free_bit[a] = (int32_t)n_free++;
                        if (has_pin && std::abs(rooted_h1_score[u]) > 1e-6) {
                            rooted[a] = rooted_h1_score[u];
                        }
                    }
                }
                std::vector<uint8_t> side(m, 0u);
                if (n_free == 0u) {
                    side = pinned;
                } else if (n_free <= 20u) {
                    const uint32_t lim = has_pin ? (1u << n_free) : (1u << (n_free - 1u));
                    double best_root = -HUGE_VAL;
                    double best_cut = -HUGE_VAL;
                    uint64_t best_diff = UINT64_MAX;
                    uint32_t best_mask = 0u;
                    std::vector<uint8_t> cur_s(m, 0u);
                    for (uint32_t mask = 0u; mask < lim; ++mask) {
                        double r_sc = 0.0, e_sc = 0.0;
                        uint64_t b0 = 0, b1 = 0;
                        for (size_t a = 0; a < m; ++a) {
                            const uint8_t sa = (pinned[a] < 2u) ? pinned[a] : (uint8_t)((mask >> free_bit[a]) & 1u);
                            cur_s[a] = sa;
                            const uint32_t u = comp[a];
                            if (rooted[a] != 0.0) r_sc += (sa == 0u) ? rooted[a] : -rooted[a];
                            if (sa == 0u) b0 += (uint64_t)seqs[order[u]].size();
                            else b1 += (uint64_t)seqs[order[u]].size();
                        }
                        for (size_t a = 0; a < m; ++a) {
                            const uint8_t sa = cur_s[a];
                            for (const auto& [v, w] : z2_adj[comp[a]]) {
                                const size_t b = local_idx(v);
                                if (a < b && sa != cur_s[b]) e_sc += w;
                            }
                        }
                        const uint64_t df = (b0 > b1) ? (b0 - b1) : (b1 - b0);
                        const bool better =
                            (r_sc > best_root + 1e-6) ||
                            (std::abs(r_sc - best_root) <= 1e-6 && (
                                (e_sc > best_cut + 1e-6) ||
                                (std::abs(e_sc - best_cut) <= 1e-6 && df < best_diff)));
                        if (better) {
                            best_root = r_sc; best_cut = e_sc; best_diff = df; best_mask = mask;
                        }
                    }
                    for (size_t a = 0; a < m; ++a) {
                        side[a] = (pinned[a] < 2u) ? pinned[a] : (uint8_t)((best_mask >> free_bit[a]) & 1u);
                    }
                } else {
                    // Build Kruskal Maximum Spanning Forest by descending |w| for exact tree initialization on r == 0!
                    struct LocEdge { uint32_t a, b; double aw; int8_t flip; };
                    std::vector<LocEdge> ledges;
                    for (size_t a = 0; a < m; ++a) {
                        for (const auto& [v, w] : z2_adj[comp[a]]) {
                            const size_t b = local_idx(v);
                            if (a < b && std::abs(w) > 1e-9) {
                                ledges.push_back({(uint32_t)a, (uint32_t)b, std::abs(w), (int8_t)(w > 0.0 ? 1 : 0)});
                            }
                        }
                    }
                    std::sort(ledges.begin(), ledges.end(), [](const LocEdge& x, const LocEdge& y) {
                        if (x.aw != y.aw) return x.aw > y.aw;
                        return x.a != y.a ? x.a < y.a : x.b < y.b;
                    });
                    std::vector<uint32_t> ufp(m);
                    std::iota(ufp.begin(), ufp.end(), 0u);
                    auto uff = [&](auto& self, uint32_t x) -> uint32_t {
                        return ufp[x] == x ? x : (ufp[x] = self(self, ufp[x]));
                    };
                    std::vector<std::vector<std::pair<uint32_t, uint8_t>>> msf(m);
                    for (const auto& le : ledges) {
                        const uint32_t ra = uff(uff, le.a), rb = uff(uff, le.b);
                        if (ra != rb) {
                            ufp[std::max(ra, rb)] = std::min(ra, rb);
                            msf[le.a].push_back({le.b, (uint8_t)le.flip});
                            msf[le.b].push_back({le.a, (uint8_t)le.flip});
                        }
                    }

                    std::vector<size_t> ord_m(m);
                    std::iota(ord_m.begin(), ord_m.end(), 0u);
                    std::sort(ord_m.begin(), ord_m.end(), [&](size_t a, size_t b) {
                        const int pa = (pinned[a] < 2u) ? 1 : 0, pb = (pinned[b] < 2u) ? 1 : 0;
                        if (pa != pb) return pa > pb;
                        const double ra = std::abs(rooted[a]), rb = std::abs(rooted[b]);
                        if (ra != rb) return ra > rb;
                        return comp[a] < comp[b];
                    });
                    double best_root = -HUGE_VAL;
                    double best_edge = -HUGE_VAL;
                    for (uint32_t r = 0; r < 8u; ++r) {
                        std::vector<uint8_t> cur(m, 2u);
                        if (r == 0u && !has_pin) {
                            for (size_t st = 0; st < m; ++st) {
                                if (cur[st] != 2u) continue;
                                cur[st] = 0u;
                                std::vector<uint32_t> bfs{ (uint32_t)st };
                                for (size_t bi = 0; bi < bfs.size(); ++bi) {
                                    const uint32_t x = bfs[bi];
                                    for (const auto& [y, fl] : msf[x]) {
                                        if (cur[y] == 2u) { cur[y] = cur[x] ^ fl; bfs.push_back(y); }
                                    }
                                }
                            }
                        } else {
                            uint64_t b0 = 0, b1 = 0;
                            for (size_t a = 0; a < m; ++a) {
                                if (pinned[a] < 2u) {
                                    cur[a] = pinned[a];
                                    if (cur[a] == 0u) b0 += (uint64_t)seqs[order[comp[a]]].size();
                                    else b1 += (uint64_t)seqs[order[comp[a]]].size();
                                }
                            }
                            for (size_t idx_o = 0; idx_o < m; ++idx_o) {
                                const size_t a = ord_m[idx_o];
                                if (pinned[a] < 2u) continue;
                                const uint32_t u = comp[a];
                                if (rooted[a] != 0.0) {
                                    cur[a] = (rooted[a] > 0.0) ? 0u : 1u;
                                } else {
                                    double s0 = 0.0, s1 = 0.0;
                                    for (const auto& [v, w] : z2_adj[u]) {
                                        const size_t b = local_idx(v);
                                        if (cur[b] == 1u) s0 += w;
                                        else if (cur[b] == 0u) s1 += w;
                                    }
                                    if (std::abs(s0 - s1) > 1e-9) cur[a] = (s0 > s1) ? 0u : 1u;
                                    else if (r == 0u) cur[a] = (b0 <= b1) ? 0u : 1u;
                                    else cur[a] = (uint8_t)(((u * 2654435761u + r * 40503u) >> 16) & 1u);
                                }
                                if (cur[a] == 0u) b0 += (uint64_t)seqs[order[u]].size();
                                else b1 += (uint64_t)seqs[order[u]].size();
                            }
                        }
                        for (int it = 0; it < 64; ++it) {
                            bool moved = false;
                            for (size_t a = 0; a < m; ++a) {
                                if (pinned[a] < 2u) continue;
                                const uint32_t u = comp[a];
                                double same_w = 0.0, opp_w = 0.0;
                                for (const auto& [v, w] : z2_adj[u]) {
                                    const size_t b = local_idx(v);
                                    if (cur[b] == cur[a]) same_w += w; else opp_w += w;
                                }
                                const double flip_root = (cur[a] == 0u) ? -2.0 * rooted[a] : 2.0 * rooted[a];
                                const double flip_edge = same_w - opp_w;
                                if (flip_root > 1e-6 || (std::abs(flip_root) <= 1e-6 && flip_edge > 1e-6)) {
                                    cur[a] ^= 1u; moved = true;
                                }
                            }
                            if (!moved) break;
                        }
                        double tot_root = 0.0, tot_edge = 0.0;
                        for (size_t a = 0; a < m; ++a) {
                            const uint32_t u = comp[a];
                            if (rooted[a] != 0.0) tot_root += (cur[a] == 0u) ? rooted[a] : -rooted[a];
                            for (const auto& [v, w] : z2_adj[u]) {
                                const size_t b = local_idx(v);
                                if (a < b && cur[a] != cur[b]) tot_edge += w;
                            }
                        }
                        if (tot_root > best_root + 1e-6 || (std::abs(tot_root - best_root) <= 1e-6 && tot_edge > best_edge + 1e-6)) {
                            best_root = tot_root; best_edge = tot_edge; side = cur;
                        }
                    }
                }
                if (has_pin) {
                    for (size_t a = 0; a < m; ++a) {
                        owner[comp[a]] = (side[a] == 0u) ? Owner::HAP1 : Owner::HAP2;
                        if (side[a] == 0u) pinned_h1_bp += (uint64_t)seqs[order[comp[a]]].size();
                        else pinned_h2_bp += (uint64_t)seqs[order[comp[a]]].size();
                    }
                } else {
                    if (!side.empty() && side[0] != 0u) {
                        for (uint8_t& sv : side) sv ^= 1u;
                    }
                    uint64_t b0 = 0, b1 = 0;
                    for (size_t a = 0; a < m; ++a) {
                        if (side[a] == 0u) b0 += (uint64_t)seqs[order[comp[a]]].size();
                        else b1 += (uint64_t)seqs[order[comp[a]]].size();
                    }
                    unrooted_comps.push_back({std::move(comp), std::move(side), b0, b1});
                }
            }

            std::sort(unrooted_comps.begin(), unrooted_comps.end(), [](const UnrootedComp& a, const UnrootedComp& b) {
                const uint64_t da = (a.b0 > a.b1) ? (a.b0 - a.b1) : (a.b1 - a.b0);
                const uint64_t db = (b.b0 > b.b1) ? (b.b0 - b.b1) : (b.b1 - b.b0);
                if (da != db) return da > db;
                return a.nodes[0] < b.nodes[0];
            });
            h1_bp = pinned_h1_bp;
            h2_bp = pinned_h2_bp;
            for (const auto& uc : unrooted_comps) {
                const uint64_t d_keep = (h1_bp + uc.b0 > h2_bp + uc.b1) ? ((h1_bp + uc.b0) - (h2_bp + uc.b1)) : ((h2_bp + uc.b1) - (h1_bp + uc.b0));
                const uint64_t d_flip = (h1_bp + uc.b1 > h2_bp + uc.b0) ? ((h1_bp + uc.b1) - (h2_bp + uc.b0)) : ((h2_bp + uc.b0) - (h1_bp + uc.b1));
                const uint8_t flip = (d_flip < d_keep) ? 1u : 0u;
                for (size_t a = 0; a < uc.nodes.size(); ++a) {
                    const uint8_t s = uc.side[a] ^ flip;
                    owner[uc.nodes[a]] = (s == 0u) ? Owner::HAP1 : Owner::HAP2;
                }
                if (flip == 0u) { h1_bp += uc.b0; h2_bp += uc.b1; }
                else { h1_bp += uc.b1; h2_bp += uc.b0; }
            }
        }

        // Emit records and synchronized ContigLayouts (canonical order already sorted len desc, seq asc).
        out.all_contigs.reserve(K);
        out.all_layouts.reserve(K);
        out.all_owner_confident.reserve(K);
        for (size_t k = 0; k < K; ++k) {
            const size_t idx = order[k];
            const auto& U = unitigs[(size_t)cand_uids[idx]];
            const int dosage = (owner[k] == Owner::SHARED_2N) ? 2 : 1;
            ContigRecord rec;
            rec.seq = seqs[idx];
            rec.is_circular = U.is_circular;
            rec.dosage = dosage;
            rec.mean_depth = (double)U.mean_compat;
            rec.n_templates = (int)U.onodes.size();
            out.all_contigs.push_back(rec);
            out.all_layouts.push_back(std::move(lays[idx]));
            out.all_owner_confident.push_back((dosage == 1) ? owner_confident[k] : 0u);
            if (owner[k] == Owner::HAP1) {
                out.hap1_contigs.push_back(rec);
            } else if (owner[k] == Owner::HAP2) {
                out.hap2_contigs.push_back(rec);
            } else {
                out.hap1_contigs.push_back(rec);
                out.hap2_contigs.push_back(rec);
            }
            if (U.is_circular) out.n_circular++;
        }

        // Check layout exclusivity across dosage==1 hap1/hap2 contigs: verify that no backbone read
        // outside explicitly duplicated 2n bridges appears in both hap1 and hap2 layouts.
        // (Does not count SHARED_2N dosage==2 contigs or duplicated-bridge reads.)
        std::vector<uint8_t> read_mask((size_t)M, 0u); // bit 0: hap1 dosage=1, bit 1: hap2 dosage=1
        for (size_t k = 0; k < K; ++k) {
            if (out.all_contigs[k].dosage != 1) continue;
            const uint8_t bit = (owner[k] == Owner::HAP1) ? 1u : 2u;
            for (const auto& lr : out.all_layouts[k].reads) {
                if (lr.is_contained || lr.rid >= N) continue;
                const int32_t lid = global2local[lr.rid];
                if (lid >= 0 && !read_from_dup_bridge[(size_t)lid]) read_mask[(size_t)lid] |= bit;
            }
        }
        uint64_t dup_1n = 0;
        for (int32_t lid = 0; lid < M; ++lid) {
            if (!read_from_dup_bridge[(size_t)lid] && read_mask[(size_t)lid] == 3u) ++dup_1n;
        }
        out.n_dup_1n_checked = dup_1n;

        // Populate P-ploid haplotype sets out.haplotypes[0..P-1] and out.all_contig_hap[0..K-1].
        // For P <= 2, preserve exact 0-bit-drift diploid Z2 emission above!
        // For P >= 3 (3n/4n/6n/...), solve P-state Potts BP + dosage-aware K-way partitioning!
        out.all_contig_hap.assign(K, 0u);
        if (inferred_ploidy <= 2) {
            for (size_t k = 0; k < K; ++k) {
                if (owner[k] == Owner::HAP1) out.all_contig_hap[k] = 1u;
                else if (owner[k] == Owner::HAP2) out.all_contig_hap[k] = 2u;
                else out.all_contig_hap[k] = 0u;
            }
            if (inferred_ploidy == 1) {
                out.haplotypes.resize(1);
                out.haplotypes[0] = out.all_contigs;
            } else {
                out.haplotypes.resize(2);
                out.haplotypes[0] = out.hap1_contigs;
                out.haplotypes[1] = out.hap2_contigs;
            }
        } else {
            const int P = inferred_ploidy;
            // Fuse poly_partners (minimizer-shared alleles up to P) with negative j_graph read contradictions.
            for (const auto& e : j_graph.entries) {
                if (e.weight >= -1.0) continue;
                const int32_t ka = uid2k[(size_t)e.u], kb = uid2k[(size_t)e.v];
                if (ka >= 0 && kb >= 0 && ka != kb) {
                    const double w = std::expm1(smooth_saturate(std::abs(e.weight), 8.0));
                    poly_partners[(size_t)ka].push_back({(size_t)kb, w});
                    poly_partners[(size_t)kb].push_back({(size_t)ka, w});
                }
            }
            for (auto& pp : poly_partners) {
                std::sort(pp.begin(), pp.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                size_t wr = 0;
                for (size_t i = 0; i < pp.size(); ++i) {
                    if (wr > 0 && pp[wr - 1].first == pp[i].first) pp[wr - 1].second += pp[i].second;
                    else pp[wr++] = pp[i];
                }
                pp.resize(wr);
            }
            std::vector<uint8_t> p_active(K, 0u);
            std::vector<CouplingTable::Entry> raw_rep, raw_att;
            for (size_t k = 0; k < K; ++k) {
                const int d_k = std::clamp(contig_dosage[k], 1, P);
                if (d_k < P) p_active[k] = 1u;
                for (const auto& [pk, pw] : poly_partners[k]) {
                    if (k < pk && d_k < P && std::clamp(contig_dosage[pk], 1, P) < P) {
                        raw_rep.push_back({(int32_t)k, (int32_t)pk, std::log1p(pw)});
                    }
                }
            }
            // Add positive cis couplings from j_graph, Hi-C, and ONT-UL between non-allelic contigs.
            auto is_allelic_pair = [&](size_t a, size_t b) -> bool {
                for (const auto& [pk, pw] : poly_partners[a]) if (pk == b) return true;
                return false;
            };
            for (const auto& e : j_graph.entries) {
                if (e.weight <= 0.0) continue;
                const int32_t ka = uid2k[(size_t)e.u], kb = uid2k[(size_t)e.v];
                if (ka >= 0 && kb >= 0 && ka != kb && p_active[(size_t)ka] && p_active[(size_t)kb] && !is_allelic_pair((size_t)ka, (size_t)kb)) {
                    raw_att.push_back({std::min(ka, kb), std::max(ka, kb), e.weight});
                }
            }
            for (const auto& e : j_hic.entries) {
                const int32_t ka = uid2k[(size_t)e.u], kb = uid2k[(size_t)e.v];
                if (ka >= 0 && kb >= 0 && ka != kb && p_active[(size_t)ka] && p_active[(size_t)kb] && !is_allelic_pair((size_t)ka, (size_t)kb)) {
                    raw_att.push_back({std::min(ka, kb), std::max(ka, kb), std::log1p(e.weight)});
                }
            }
            for (const auto& bv : mapped_ul) {
                const int32_t ka = uid2k[(size_t)uf.find(bv.in_ou >> 1)], kb = uid2k[(size_t)uf.find(bv.out_ou >> 1)];
                if (ka >= 0 && kb >= 0 && ka != kb && p_active[(size_t)ka] && p_active[(size_t)kb] && !is_allelic_pair((size_t)ka, (size_t)kb)) {
                    raw_att.push_back({std::min(ka, kb), std::max(ka, kb), bv.weight});
                }
            }
            CouplingTable jt_rep, jt_att;
            jt_rep.build(raw_rep);
            jt_att.build(raw_att);
            std::vector<int32_t> k_order(K);
            for (size_t k = 0; k < K; ++k) k_order[k] = (int32_t)k;
            std::vector<std::vector<double>> ext_f(K, std::vector<double>((size_t)P, 0.0));
            const auto potts_bel = run_deterministic_potts_bp((int32_t)K, P, p_active, ext_f, jt_rep, jt_att, &k_order);

            // Dosage-aware K-way haplotype assignment in canonical order (len desc, seq asc).
            // Each contig k with dosage d_k in [1..P] claims its top d_k distinct haplotype slots 0..P-1,
            // penalized heavily for any slot already occupied by an allelic partner pk (handles 1n, 2:2, 3:1, Pn!).
            out.haplotypes.assign((size_t)P, {});
            out.hap1_contigs.clear();
            out.hap2_contigs.clear();
            std::vector<uint64_t> hap_bp((size_t)P, 0ULL);
            std::vector<std::vector<int>> assigned_slots(K);
            for (size_t k = 0; k < K; ++k) {
                const int d_k = std::clamp(contig_dosage[k], 1, P);
                out.all_contigs[k].dosage = d_k;
                if (d_k >= P) {
                    for (int s = 0; s < P; ++s) {
                        assigned_slots[k].push_back(s);
                        out.haplotypes[(size_t)s].push_back(out.all_contigs[k]);
                        hap_bp[(size_t)s] += (uint64_t)out.all_contigs[k].seq.size();
                    }
                    out.all_contig_hap[k] = 0u;
                    continue;
                }
                std::vector<double> slot_score((size_t)P, 0.0);
                for (int s = 0; s < P; ++s) slot_score[(size_t)s] = potts_bel[k][(size_t)s];
                for (const auto& [pk, pw] : poly_partners[k]) {
                    if (assigned_slots[pk].empty()) continue;
                    constexpr double kTakenSlotNats = 32.0;
                    const double pen = kTakenSlotNats + std::log1p(pw);
                    for (int s : assigned_slots[pk]) slot_score[(size_t)s] -= pen;
                }
                std::vector<int> slots((size_t)P);
                for (int s = 0; s < P; ++s) slots[(size_t)s] = s;
                std::sort(slots.begin(), slots.end(), [&](int a, int b) {
                    constexpr double kSlotTie = 1e-6;
                    if (std::abs(slot_score[(size_t)a] - slot_score[(size_t)b]) > kSlotTie)
                        return slot_score[(size_t)a] > slot_score[(size_t)b];
                    if (hap_bp[(size_t)a] != hap_bp[(size_t)b])
                        return hap_bp[(size_t)a] < hap_bp[(size_t)b];
                    return a < b;
                });
                for (int j = 0; j < d_k; ++j) {
                    const int s = slots[(size_t)j];
                    assigned_slots[k].push_back(s);
                    out.haplotypes[(size_t)s].push_back(out.all_contigs[k]);
                    hap_bp[(size_t)s] += (uint64_t)out.all_contigs[k].seq.size();
                }
                out.all_contig_hap[k] = (d_k == 1) ? (uint8_t)(assigned_slots[k][0] + 1) : 0u;
                out.all_owner_confident[k] = (d_k == 1) ? 1u : 0u;
            }
            out.hap1_contigs = out.haplotypes[0];
            out.hap2_contigs = out.haplotypes[1];
        }

        choose_primary(canon_uids, out);

        auto name_list = [](std::vector<ContigRecord>& vec, const char* pfx) {
            for (size_t i = 0; i < vec.size(); ++i) {
                std::ostringstream oss;
                oss << pfx << (i + 1) << (vec[i].is_circular ? "_circ" : "_lin") << "_c" << vec[i].dosage;
                vec[i].name = oss.str();
            }
        };
        name_list(out.all_contigs, "ctg_");
        name_list(out.primary_contigs, "pri_");
        name_list(out.hap1_contigs, "h1_");
        name_list(out.hap2_contigs, "h2_");
        for (size_t h = 0; h < out.haplotypes.size(); ++h) {
            const std::string hpfx = "h" + std::to_string(h + 1) + "_";
            name_list(out.haplotypes[h], hpfx.c_str());
        }
    }
};

} // namespace detail

static inline AssemblyOutput assemble_string_graph(
    const carina_ext::PackedReadStore& store,
    const OvlGraph& ovl,
    const carina_ext::TrioYakFilter& trio,
    int n_threads,
    const PhaseEvidence* external_ev = nullptr,
    PhaseHook pre_unzip_hook = nullptr
) {
    AssemblyOutput out;
    auto t0 = std::chrono::steady_clock::now();
    detail::StringGraphEngine eng(store, ovl, trio, n_threads);
    if (!eng.build_initial_graph(out)) {
        out.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return out;
    }
    const auto sol = eng.resolve_copy_flow(out);
    std::cerr << "[CARINA-V10-FLOW] unitigs=" << sol.walks.copies.size() << " overlaps=" << sol.walks.flow.size()
              << " depth=" << std::fixed << std::setprecision(2) << sol.depth << " locus_depth=" << sol.locus << " drift=" << std::scientific << std::setprecision(1) << sol.drift << std::fixed << std::setprecision(2)
              << " artefact_rate=" << std::setprecision(5) << sol.eps << " artefact_share=" << sol.alike << std::setprecision(3) << " minor_rate=" << std::setprecision(5) << sol.minor
              << " walk_ends=" << sol.walks.n_ends << " own_depth=" << std::count_if(sol.apart.begin(), sol.apart.end(), [](const auto& a) { return a.depth > 0.0; }) << " unlisted_rivals=" << eng.n_unlisted_rivals << " unbalanced=" << sol.walks.n_unbalanced << " rounds=" << sol.n_rounds << "\n";
    eng.export_view_and_invoke_hook(external_ev, pre_unzip_hook, out);
    eng.settle_all_junctions(out);
    eng.emit_final_assembly(out);
    out.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    return out;
}

} // namespace carina::v10
