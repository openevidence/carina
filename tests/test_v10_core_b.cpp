#include "carina/common.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/v10/types.hpp"
#include "carina/v10/string_graph.hpp"
#include "carina/v10/polish.hpp"
#include "carina/v10/ul_hic_hooks.hpp"

#include <cassert>
#include <memory>
#include <cstdlib>
static std::string test_tmp_dir() { const char* e = std::getenv("CARINA_TEST_TMP"); return (e && e[0]) ? std::string(e) : "."; }
#include <cmath>
#include <cstdio>
#include <iostream>
#include <random>
#include <string>
#include <vector>

static std::string rand_dna(std::mt19937_64& rng, size_t n) {
    static const char B[4] = {'A', 'C', 'G', 'T'};
    std::string s(n, 'A');
    for (size_t i = 0; i < n; ++i) s[i] = B[rng() & 3u];
    return s;
}

static std::string mutate_dna(std::mt19937_64& rng, std::string s, double rate) {
    static const char B[4] = {'A', 'C', 'G', 'T'};
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (size_t i = 0; i < s.size(); ++i) {
        if (u(rng) < rate) {
            char c = s[i];
            while (s[i] == c) s[i] = B[rng() & 3u];
        }
    }
    return s;
}

static bool build_store(const std::string& p, const std::vector<std::string>& seqs,
                        carina_ext::PackedReadStore& st, const std::vector<uint8_t>* th = nullptr) {
    if (!st.open_for_write(p, true)) return false;
    for (size_t i = 0; i < seqs.size(); ++i) {
        uint8_t hap = (th && i < th->size()) ? (*th)[i] : 0u;
        st.append_seq(seqs[i], 30.0f, 0, false, {i + 1, i + 100}, hap);
    }
    return st.finalize_and_mmap(false);
}

// Every sequence gets a second read inside it: half of it, contained. (A contig needs two reads.)
static std::vector<std::string> with_second_reads(std::vector<std::string> seqs) {
    const size_t n = seqs.size();
    for (size_t i = 0; i < n; ++i) seqs.push_back(seqs[i].substr(0, seqs[i].size() / 2));
    return seqs;
}
static void mark_second_reads(carina::v10::OvlGraph& ovl, const carina_ext::PackedReadStore& st) {
    const size_t n = st.size() / 2;
    auto twice = [&](auto& v) { v.resize(n); v.insert(v.end(), v.begin(), v.begin() + (std::ptrdiff_t)n); };
    ovl.n_reads = (uint32_t)(2 * n);
    twice(ovl.is_chimeric); twice(ovl.k_loc); twice(ovl.hap_depth); twice(ovl.tot_depth); twice(ovl.compat_depth); twice(ovl.med_kmer_occ);
    ovl.is_contained.assign(2 * n, 0u);
    ovl.cont_parent.assign(2 * n, {});
    for (size_t i = 0; i < n; ++i) {
        ovl.is_contained[n + i] = 1u;
        ovl.cont_parent[n + i].parent = (uint32_t)i;
        ovl.cont_parent[n + i].p_end = st.meta[n + i].rle_len;
        ovl.containers.push_back({(uint32_t)(n + i), (uint32_t)i});
    }
}

// Insert `count` non-overlapping canonical 31-mers sampled at stride 4 from `seq` into `trio.fbuckets`
// so `trio.count_seq_dual(seq, 11, 4)` returns exact `count` hits without needing an external .yak file.
static void add_trio_hapmers(
    carina_ext::TrioYakFilter& trio,
    const std::string& seq,
    size_t start_pos,
    int count,
    bool is_h2
) {
    if (trio.fbuckets.empty()) {
        trio.fbuckets.assign(1ULL << 16, {});
        trio.k = 31;
        trio.k_mask = (1ULL << 62) - 1ULL;
        trio.active = true;
    }
    const uint64_t k_mask = (1ULL << 62) - 1ULL;
    const int shift = 60;
    auto enc = [](char ch) -> int {
        switch (ch) {
            case 'A': case 'a': return 0;
            case 'C': case 'c': return 1;
            case 'G': case 'g': return 2;
            case 'T': case 't': return 3;
            default: return -1;
        }
    };
    // Insert `count * 4` consecutive 31-mers starting at `start_pos` so any stride-4 scan on
    // either forward or reverse-complement strand hits `count` distinct parental 31-mers.
    const int target = count * 4;
    int added = 0;
    for (size_t end_i = start_pos + 30; end_i < seq.size() && added < target; ++end_i) {
        uint64_t xf = 0, xr = 0;
        bool ok = true;
        for (size_t j = end_i - 30; j <= end_i; ++j) {
            int c = enc(seq[j]);
            if (c < 0) { ok = false; break; }
            xf = ((xf << 2) | (uint64_t)c) & k_mask;
            xr = (xr >> 2) | ((uint64_t)(3 - c) << shift);
        }
        if (!ok) continue;
        uint64_t y = (xf < xr) ? xf : xr;
        uint64_t x = carina_ext::TrioYakFilter::yak_hash64(y, k_mask);
        auto& bv = trio.fbuckets[(size_t)(x & 0xFFFFULL)];
        uint64_t entry = ((x >> 16) << 1) | (is_h2 ? 1ULL : 0ULL);
        auto it = std::lower_bound(bv.begin(), bv.end(), entry);
        if (it == bv.end() || (*it >> 1) != (entry >> 1)) {
            bv.insert(it, entry);
            ++added;
        }
    }
}

// Autocorrelation check: 8:0 raw stride-4 tiled k=31 hap-mers = ~1.03 independent SNPs -> |LLR| < 4*ln(2).
static bool test_trio_autocorr() {
    std::mt19937_64 rng(606);
    carina_ext::PackedReadStore st;
    { bool _ok = build_store(test_tmp_dir() + "/tmp_ac.2bit", {rand_dna(rng, 10000)}, st); if (!_ok) { std::cerr << "build_store failed\n"; return false; } }
    carina::v10::OvlGraph ovl;
    ovl.n_reads = 1; ovl.is_contained = {0}; ovl.is_chimeric = {0}; ovl.cont_parent = {{}};
    ovl.k_loc = {1}; ovl.hap_depth = {32.f}; ovl.tot_depth = {32.f}; ovl.compat_depth = {32.f};
    ovl.med_kmer_occ = {32.f}; ovl.idx_med_occ = 32.0;
    carina_ext::TrioYakFilter trio;
    trio.active = true; trio.k = 31;
    carina::v10::detail::StringGraphEngine eng(st, ovl, trio, 1);
    eng.unitigs.resize(1);
    eng.unitigs[0].id = 0; eng.unitigs[0].onodes = {0}; eng.unitigs[0].est_bp = 50000;
    eng.unitigs[0].seq_trio1 = 0; eng.unitigs[0].seq_trio2 = 9; eng.unitigs[0].has_seq_trio = true;
    eng.use_seq_trio = true;
    double llr = eng.unitig_trio_llr(0);
    double thr = carina::v10::strong_trio_llr_threshold();
    // 9 / 7.75 = 1.161 -> |llr| = 1.161 * ln(2) = 0.805 < 2.773 (vs 6.238 without autocorrelation!)
    bool ok = (std::abs(llr) < thr && std::abs(llr) > 0.5);
    std::cout << "[trio_autocorr] trio_autocorr(0:9, k=31, stride=4): llr=" << llr << " thr=" << thr
              << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// When all isolated 1-read unitigs are filtered, emit_final_assembly still reports n_dropped_bp > 0.
static bool test_empty_drop_accounting() {
    std::mt19937_64 rng(888);
    carina_ext::PackedReadStore st;
    { bool _ok = build_store(test_tmp_dir() + "/tmp_low1.2bit", {rand_dna(rng, 1000)}, st); if (!_ok) { std::cerr << "build_store failed\n"; return false; } }
    carina::v10::OvlGraph ovl;
    ovl.n_reads = 1;
    ovl.is_contained = {0u};
    ovl.is_chimeric = {0u};
    ovl.hap_depth = {1.0f};
    ovl.tot_depth = {1.0f}; // strictly isolated & < 1.5
    ovl.compat_depth = {0.5f};
    ovl.med_kmer_occ = {1.0f};
    ovl.idx_med_occ = 1.0;
    carina_ext::TrioYakFilter trio;
    auto out = carina::v10::assemble_string_graph(st, ovl, trio, 1);
    bool ok = (out.all_contigs.empty() && out.n_dropped_bp > 0);
    std::cout << "[empty_drop] empty_drop_accounting: n_ctg=" << out.all_contigs.size()
              << " n_dropped_bp=" << out.n_dropped_bp << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// Exact 4*ln(2) boundary unitig (e.g. 0:31 at k=31, stride 4) must be treated as rooted by BP,
// not pinned to +16 due to tanh saturation dropping |h| below 4*ln(2).
static bool test_bp_exact_threshold_rooting() {
    const double thr = carina::v10::strong_trio_llr_threshold(); // 4*ln(2)
    std::vector<uint8_t> active = {1u, 1u};
    std::vector<double> h_in = {-thr, 0.0}; // exact maternal threshold
    carina::v10::CouplingTable ct;
    std::vector<carina::v10::CouplingTable::Entry> raw = {{0, 1, 40.0}};
    ct.build(raw);
    std::vector<int32_t> comp;
    std::vector<uint8_t> rooted;
    auto bel = carina::v10::run_deterministic_ising_bp(2, active, h_in, ct, true, nullptr, 512, &comp, &rooted);
    bool ok = (rooted[0] == 1u && rooted[1] == 1u && bel[0] < 0.0 && bel[1] < 0.0);
    std::cout << "[bp_exact_thr] rooted=(" << (int)rooted[0] << "," << (int)rooted[1]
              << ") bel=(" << bel[0] << "," << bel[1] << ") -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// Weak-but-consistent unrooted component (-2.5, -2.5) gets pure relative phase in BP (unrooted)
// and sums its component-level parental LLR to anchor the correct maternal sign at emission.
static bool test_bp_weak_consistent_component() {
    std::vector<uint8_t> active = {1u, 1u};
    std::vector<double> h_in = {-2.5, -2.5};
    carina::v10::CouplingTable ct;
    std::vector<carina::v10::CouplingTable::Entry> raw = {{0, 1, 40.0}};
    ct.build(raw);
    std::vector<int32_t> comp;
    std::vector<uint8_t> rooted;
    auto bel = carina::v10::run_deterministic_ising_bp(2, active, h_in, ct, true, nullptr, 512, &comp, &rooted);
    double sum_llr = h_in[0] * std::tanh(bel[0]) + h_in[1] * std::tanh(bel[1]);
    bool ok = (rooted[0] == 0u && rooted[1] == 0u && bel[0] > 0.0 && bel[1] > 0.0 && sum_llr <= -carina::v10::strong_trio_llr_threshold());
    std::cout << "[bp_weak_comp] rooted=(" << (int)rooted[0] << "," << (int)rooted[1]
              << ") bel=(" << bel[0] << "," << bel[1] << ") sum_llr=" << sum_llr
              << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// Balance-assigned unrooted allelic pair (0:0 parental hap-mers) must not propagate
// owner_confident=1 to its sister contig via comp_sign or allelic-partner vote.
static bool test_balance_owner_not_confident() {
    std::mt19937_64 rng(902);
    std::string s0 = rand_dna(rng, 20000), s1 = rand_dna(rng, 20000);
    carina_ext::PackedReadStore st;
    if (!build_store(test_tmp_dir() + "/tmp_bal_conf.2bit", with_second_reads({s0, s1}), st)) return false;
    carina::v10::OvlGraph ovl;
    ovl.n_reads = 2; ovl.is_contained = {0, 0}; ovl.is_chimeric = {0, 0}; ovl.cont_parent.assign(2, {});
    ovl.hap_depth = {16.f, 16.f}; ovl.compat_depth = {16.f, 16.f}; ovl.tot_depth = {16.f, 16.f};
    ovl.med_kmer_occ = {32.f, 32.f}; ovl.k_loc = {2, 2}; ovl.idx_med_occ = 32.0;
    ovl.repulsive_pairs.push_back({0, 1, -30.0f});
    carina_ext::TrioYakFilter trio; trio.active = false; trio.k = 31;
    mark_second_reads(ovl, st);
    carina::v10::AssemblyOutput out;
    carina::v10::detail::StringGraphEngine eng(st, ovl, trio, 2);
    if (!eng.build_initial_graph(out)) return false;
    eng.emit_final_assembly(out);
    bool ok = (out.all_contigs.size() == 2 && out.all_owner_confident.size() == 2 &&
               out.all_owner_confident[0] == 0u && out.all_owner_confident[1] == 0u);
    std::cout << "[bal_not_conf] n=" << out.all_contigs.size() << " conf=("
              << (out.all_owner_confident.size() > 0 ? (int)out.all_owner_confident[0] : -1) << ","
              << (out.all_owner_confident.size() > 1 ? (int)out.all_owner_confident[1] : -1)
              << ") -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

static bool test_confident_owner_sign_match() {
    std::mt19937_64 rng(904);
    std::string base = rand_dna(rng, 25000);
    std::string s0 = base;                                  // 25 kb, strongly maternal (HAP2)
    std::string s1 = rand_dna(rng, 22000);                  // 22 kb, 0:0, balance-assigned -> HAP1
    std::string s2 = mutate_dna(rng, base.substr(0, 12000), 0.008) + rand_dna(rng, 8000); // 20 kb, shares ~100 minimizers with s0
    std::string s3 = rand_dna(rng, 18000);                  // 18 kb, weak paternal (15:0, unconfident)
    carina_ext::PackedReadStore st;
    if (!build_store(test_tmp_dir() + "/tmp_conf_sign.2bit", with_second_reads({s0, s1, s2, s3}), st)) return false;
    carina::v10::OvlGraph ovl;
    ovl.n_reads = 4; ovl.is_contained.assign(4, 0); ovl.is_chimeric.assign(4, 0); ovl.cont_parent.assign(4, {});
    ovl.hap_depth = {16.f, 16.f, 16.f, 16.f};
    ovl.compat_depth = {16.f, 16.f, 16.f, 16.f};
    ovl.tot_depth = {16.f, 16.f, 16.f, 16.f};
    ovl.med_kmer_occ = {32.f, 32.f, 32.f, 32.f};
    ovl.k_loc = {2, 2, 2, 2};
    ovl.idx_med_occ = 32.0;
    // Repulsive BP coupling s1 -- s2 puts s2 in s1's unrooted balance-anchored component;
    // since s1 -> HAP1, s1's component pushes s2 toward HAP2, while confident maternal sister s0
    // pushes s2 toward HAP1 via shared minimizers.
    ovl.repulsive_pairs.push_back({1, 2, -200.0f});
    carina_ext::TrioYakFilter trio;
    add_trio_hapmers(trio, s0, 20500, 200, true);  // maternal, outside s0[0..20000) shared with s2
    add_trio_hapmers(trio, s3, 1000, 15, false);   // weak paternal (llr ~ 1.34 < 4*ln(2))
    mark_second_reads(ovl, st);
    carina::v10::detail::StringGraphEngine eng(st, ovl, trio, 1);
    eng.global2local = {0, 1, 2, 3}; eng.local2global = {0, 1, 2, 3};
    eng.M = 4; eng.V = 8; eng.read_from_dup_bridge.assign(4, 0);
    eng.use_seq_trio = true;
    eng.pm = {16.0, 16.0, 32.0, true};
    eng.unitigs.resize(4);
    const std::string seqs[4] = {s0, s1, s2, s3};
    for (int i = 0; i < 4; ++i) {
        eng.unitigs[i].id = i; eng.unitigs[i].onodes = {2 * i};
        eng.unitigs[i].est_bp = (int32_t)seqs[i].size();
        eng.unitigs[i].sum_read_bp = (int64_t)seqs[i].size();
        eng.unitigs[i].mean_depth = eng.unitigs[i].mean_tot_depth = eng.unitigs[i].mean_compat = 16.f;
        eng.unitigs[i].mean_mocc = 32.f;
        eng.unitigs[i].copy_class = carina::v10::CopyClass::ONE_N;
        eng.unitigs[i].has_seq_trio = true;
    }
    eng.unitigs[0].seq_trio1 = 0; eng.unitigs[0].seq_trio2 = 200; // strongly maternal
    eng.unitigs[3].seq_trio1 = 15; eng.unitigs[3].seq_trio2 = 0;  // weak paternal (llr ~ 1.34 < 2.77)
    eng.alive_u.assign(4, 1);
    eng.u_adj.assign(8, {});
    eng.uf.init(4);
    eng.refresh_all_copy_and_trio();
    carina::v10::AssemblyOutput out;
    eng.emit_final_assembly(out);
    auto in_hap = [](const std::vector<carina::v10::ContigRecord>& v, const std::string& seq) {
        for (const auto& c : v) if (c.seq == seq) return true;
        return false;
    };
    const bool s0_h2 = in_hap(out.hap2_contigs, out.all_contigs[0].seq);
    const bool s2_h1 = in_hap(out.hap1_contigs, out.all_contigs[2].seq);
    const bool s2_conf = (out.all_owner_confident[2] == 1u);
    const bool s3_h1 = in_hap(out.hap1_contigs, out.all_contigs[3].seq);
    const bool s3_unconf = (out.all_owner_confident[3] == 0u);
    std::remove((test_tmp_dir() + "/tmp_conf_sign.2bit").c_str());
    bool ok = (out.all_contigs.size() == 4 && s0_h2 && s2_h1 && s2_conf && s3_h1 && s3_unconf);
    std::cout << "[conf_sign] s0_h2=" << s0_h2 << " s2_h1=" << s2_h1 << " s2_conf=" << s2_conf
              << " s3_h1=" << s3_h1 << " s3_unconf=" << s3_unconf << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// An unrooted two-node component whose nodes have opposite BP belief signs (repulsive) and
// opposite sub-threshold parental counts (20:0 and 0:20, each below 4*ln(2) individually) must
// pool aligned counts (40:0 -> llr > 4*ln(2)) and orient confidently into (HAP1, HAP2).
static bool test_unrooted_component_pooled_orientation() {
    std::mt19937_64 rng(906);
    std::string s0 = rand_dna(rng, 22000), s1 = rand_dna(rng, 20000);
    carina_ext::PackedReadStore st;
    if (!build_store(test_tmp_dir() + "/tmp_pool_ori.2bit", with_second_reads({s0, s1}), st)) return false;
    carina::v10::OvlGraph ovl;
    ovl.n_reads = 2; ovl.is_contained = {0, 0}; ovl.is_chimeric = {0, 0}; ovl.cont_parent.assign(2, {});
    ovl.repulsive_pairs.push_back({0, 1, -200.0f});
    carina_ext::TrioYakFilter trio; trio.active = true; trio.k = 31;
    mark_second_reads(ovl, st);
    carina::v10::detail::StringGraphEngine eng(st, ovl, trio, 1);
    eng.global2local = {0, 1}; eng.local2global = {0, 1};
    eng.M = 2; eng.V = 4; eng.read_from_dup_bridge.assign(2, 0);
    eng.use_seq_trio = true;
    eng.pm = {16.0, 16.0, 32.0, true};
    eng.unitigs.resize(2);
    for (int i = 0; i < 2; ++i) {
        eng.unitigs[i].id = i; eng.unitigs[i].onodes = {2 * i};
        eng.unitigs[i].est_bp = (i == 0) ? 22000 : 20000;
        eng.unitigs[i].sum_read_bp = eng.unitigs[i].est_bp;
        eng.unitigs[i].mean_depth = eng.unitigs[i].mean_tot_depth = eng.unitigs[i].mean_compat = 16.f;
        eng.unitigs[i].mean_mocc = 32.f;
        eng.unitigs[i].copy_class = carina::v10::CopyClass::ONE_N;
        eng.unitigs[i].has_seq_trio = true;
    }
    add_trio_hapmers(trio, s0, 1000, 20, true);
    add_trio_hapmers(trio, s1, 1000, 20, false);
    // Note: s0 is maternal (0:20, llr = -1.79 < thr), s1 is paternal (20:0, llr = +1.79 < thr).
    // Without belief-sign swapping on negative-belief s1, pooling would cancel 20:20 -> 0.
    // Even if s0 were pushed to HAP1 by balance (first contig), pooled maternal evidence puts s0 -> HAP2!
    eng.unitigs[0].seq_trio1 = 0; eng.unitigs[0].seq_trio2 = 20;
    eng.unitigs[1].seq_trio1 = 20; eng.unitigs[1].seq_trio2 = 0;
    eng.alive_u.assign(2, 1); eng.u_adj.assign(4, {}); eng.uf.init(2);
    eng.refresh_all_copy_and_trio();
    carina::v10::AssemblyOutput out;
    eng.emit_final_assembly(out);
    auto in_hap = [](const std::vector<carina::v10::ContigRecord>& v, const std::string& seq) {
        for (const auto& c : v) if (c.seq == seq) return true;
        return false;
    };
    const bool s0_h2 = in_hap(out.hap2_contigs, out.all_contigs[0].seq);
    const bool s1_h1 = in_hap(out.hap1_contigs, out.all_contigs[1].seq);
    const bool both_conf = (out.all_owner_confident[0] == 1u && out.all_owner_confident[1] == 1u);
    std::remove((test_tmp_dir() + "/tmp_pool_ori.2bit").c_str());
    bool ok = (out.all_contigs.size() == 2 && s0_h2 && s1_h1 && both_conf);
    std::cout << "[pool_ori] s0_h2=" << s0_h2 << " s1_h1=" << s1_h1 << " conf=("
              << (int)out.all_owner_confident[0] << "," << (int)out.all_owner_confident[1]
              << ") -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// In a rooted component, a contig's weak parental LLR is already fused into its BP belief and
// must not be added a second time in score_h1 to override the belief's own sign.
static bool test_owner_no_trio_double_count() {
    std::mt19937_64 rng(912);
    std::string s0 = rand_dna(rng, 25000); // strongly maternal anchor (HAP2)
    std::string s1 = rand_dna(rng, 20000); // weak paternal (6:0, llr ~ +0.54), weakly attracted to s0
    carina_ext::PackedReadStore st;
    if (!build_store(test_tmp_dir() + "/tmp_no_dbl.2bit", with_second_reads({s0, s1}), st)) return false;
    carina::v10::OvlGraph ovl;
    ovl.n_reads = 2; ovl.is_contained = {0, 0}; ovl.is_chimeric = {0, 0}; ovl.cont_parent.assign(2, {});
    carina_ext::TrioYakFilter trio;
    add_trio_hapmers(trio, s0, 1000, 200, true); // strongly maternal
    add_trio_hapmers(trio, s1, 1000, 6, false);  // weak paternal (llr ~ +0.537)
    mark_second_reads(ovl, st);
    carina::v10::detail::StringGraphEngine eng(st, ovl, trio, 1);
    eng.global2local = {0, 1}; eng.local2global = {0, 1};
    eng.M = 2; eng.V = 4; eng.read_from_dup_bridge.assign(2, 0);
    eng.use_seq_trio = true;
    eng.pm = {16.0, 16.0, 32.0, true};
    eng.unitigs.resize(2);
    for (int i = 0; i < 2; ++i) {
        eng.unitigs[i].id = i; eng.unitigs[i].onodes = {2 * i};
        eng.unitigs[i].est_bp = (i == 0) ? 25000 : 20000;
        eng.unitigs[i].sum_read_bp = eng.unitigs[i].est_bp;
        eng.unitigs[i].mean_depth = eng.unitigs[i].mean_tot_depth = eng.unitigs[i].mean_compat = 16.f;
        eng.unitigs[i].mean_mocc = 32.f;
        eng.unitigs[i].copy_class = carina::v10::CopyClass::ONE_N;
    }
    eng.alive_u.assign(2, 1); eng.u_adj.assign(4, {}); eng.uf.init(2);
    // Attractive UL coupling of +0.8 pulls s1's BP belief slightly negative (~-0.25) so
    // adding s_trio_raw (+0.537) on top would flip score_h1 positive (+0.29 -> HAP1).
    eng.mapped_ul.push_back({0, 0, 2, 3.2});
    carina::v10::AssemblyOutput out;
    eng.emit_final_assembly(out);
    auto in_hap = [](const std::vector<carina::v10::ContigRecord>& v, const std::string& seq) {
        for (const auto& c : v) if (c.seq == seq) return true;
        return false;
    };
    const bool s1_h2 = in_hap(out.hap2_contigs, out.all_contigs[1].seq);
    const bool bel_neg = (eng.unitigs[1].bp_belief < -1e-3 && eng.unitigs[1].bp_belief > -0.53);
    std::remove((test_tmp_dir() + "/tmp_no_dbl.2bit").c_str());
    bool ok = (bel_neg && s1_h2);
    std::cout << "[no_dbl_cnt] bel1=" << eng.unitigs[1].bp_belief << " tllr1=" << eng.unitigs[1].trio_llr
              << " s1_h2=" << s1_h2 << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// In an unrooted repulsive component whose pooled parental LLR is below kStrongPolarity, the
// unconfident Z2 tie-breaker must follow the pooled component LLR rather than whichever single
// contig is longest (both contigs remain owner_confident = 0).
static bool test_unrooted_weak_pooled_tiebreak() {
    std::mt19937_64 rng(913);
    std::string s0 = rand_dna(rng, 24000); // longer, 4 maternal markers
    std::string s1 = rand_dna(rng, 20000); // shorter, 16 maternal markers
    carina_ext::PackedReadStore st;
    if (!build_store(test_tmp_dir() + "/tmp_weak_pool.2bit", with_second_reads({s0, s1}), st)) return false;
    carina::v10::OvlGraph ovl;
    ovl.n_reads = 2; ovl.is_contained = {0, 0}; ovl.is_chimeric = {0, 0}; ovl.cont_parent.assign(2, {});
    ovl.repulsive_pairs.push_back({0, 1, -200.0f});
    carina_ext::TrioYakFilter trio;
    add_trio_hapmers(trio, s0, 1000, 4, true);
    add_trio_hapmers(trio, s1, 1000, 16, true);
    mark_second_reads(ovl, st);
    carina::v10::detail::StringGraphEngine eng(st, ovl, trio, 1);
    eng.global2local = {0, 1}; eng.local2global = {0, 1};
    eng.M = 2; eng.V = 4; eng.read_from_dup_bridge.assign(2, 0);
    eng.use_seq_trio = true;
    eng.pm = {16.0, 16.0, 32.0, true};
    eng.unitigs.resize(2);
    for (int i = 0; i < 2; ++i) {
        eng.unitigs[i].id = i; eng.unitigs[i].onodes = {2 * i};
        eng.unitigs[i].est_bp = (i == 0) ? 24000 : 20000;
        eng.unitigs[i].sum_read_bp = eng.unitigs[i].est_bp;
        eng.unitigs[i].mean_depth = eng.unitigs[i].mean_tot_depth = eng.unitigs[i].mean_compat = 16.f;
        eng.unitigs[i].mean_mocc = 32.f;
        eng.unitigs[i].copy_class = carina::v10::CopyClass::ONE_N;
    }
    eng.alive_u.assign(2, 1); eng.u_adj.assign(4, {}); eng.uf.init(2);
    carina::v10::AssemblyOutput out;
    eng.emit_final_assembly(out);
    auto in_hap = [](const std::vector<carina::v10::ContigRecord>& v, const std::string& seq) {
        for (const auto& c : v) if (c.seq == seq) return true;
        return false;
    };
    // Pooled counts align s1 (16 mat) vs s0 (4 mat) -> s1 must go to HAP2, s0 to HAP1, unconfident.
    const bool s0_h1 = in_hap(out.hap1_contigs, out.all_contigs[0].seq);
    const bool s1_h2 = in_hap(out.hap2_contigs, out.all_contigs[1].seq);
    const bool unconf = (out.all_owner_confident[0] == 0u && out.all_owner_confident[1] == 0u);
    std::remove((test_tmp_dir() + "/tmp_weak_pool.2bit").c_str());
    bool ok = (s0_h1 && s1_h2 && unconf);
    std::cout << "[weak_pool] s0_h1=" << s0_h1 << " s1_h2=" << s1_h2 << " conf=("
              << (int)out.all_owner_confident[0] << "," << (int)out.all_owner_confident[1]
              << ") -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// Regression guard: skewed parental hap-mer counts or strong unitig trio_llr must not demote
// a 2n-depth unitig to ONE_N (covering both classify_copy_number and refresh_copy_and_trio),
// while preserving its signed trio_llr for downstream emission.
static bool test_no_2n_demote_preserves_two_n_bridge() {
    std::mt19937_64 rng(9911);
    std::vector<std::string> seqs;
    for (int i = 0; i < 10; ++i) seqs.push_back(rand_dna(rng, 10000));
    carina_ext::PackedReadStore st;
    if (!build_store(test_tmp_dir() + "/tmp_no2n.2bit", seqs, st)) return false;
    // Skew interior reads strongly toward hap2 (0/8/0 on indices 1..8) as in asymmetric dropout.
    for (int i = 1; i <= 8; ++i) st.meta[(size_t)i].trio_hap = 2u;
    carina::v10::OvlGraph ovl;
    ovl.n_reads = 10; ovl.is_contained.assign(10, 0); ovl.is_chimeric.assign(10, 0);
    ovl.cont_parent.resize(10); ovl.k_loc.assign(10, 1);
    ovl.hap_depth.assign(10, 30.f); ovl.tot_depth.assign(10, 30.f);
    ovl.compat_depth.assign(10, 30.f); ovl.med_kmer_occ.assign(10, 30.f);
    ovl.idx_med_occ = 32.0;
    carina_ext::TrioYakFilter trio;
    trio.active = true; trio.k = 31;
    carina::v10::detail::StringGraphEngine eng(st, ovl, trio, 1);
    eng.pm.est_1n_compat = 16.0;
    eng.pm.idx_med_occ = 32.0;
    eng.local2global.resize(10);
    for (uint32_t i = 0; i < 10; ++i) eng.local2global[i] = i;
    eng.unitigs.resize(1);
    auto& U = eng.unitigs[0];
    U.id = 0; U.alive = true; U.duplicated = false; U.est_bp = 60000; U.sum_read_bp = 100000;
    U.mean_compat = 30.0f; U.mean_mocc = 30.0f;
    U.read_trio1 = 0; U.read_trio2 = 8;
    for (int32_t i = 0; i < 10; ++i) U.onodes.push_back(2 * i);

    // (a) Direct classify_copy_number check at 2n depth when trio is active.
    const bool ok_cc = (carina::v10::classify_copy_number(30.0f, 30.0f, false, eng.pm) == carina::v10::CopyClass::TWO_N);
    // (b) refresh_copy_and_trio with skewed interior reads and zero seq_trio (catches phase_solver path).
    eng.refresh_copy_and_trio(0);
    const bool ok_int = (U.copy_class == carina::v10::CopyClass::TWO_N);
    // (c) refresh_copy_and_trio with huge unitig seq_trio LLR (catches string_graph path) and
    //     verifies signed trio_llr is still populated.
    U.seq_trio1 = 0; U.seq_trio2 = 200; U.has_seq_trio = true; eng.use_seq_trio = true;
    eng.refresh_copy_and_trio(0);
    const bool ok_llr = (U.copy_class == carina::v10::CopyClass::TWO_N &&
                         U.trio_llr <= -carina::v10::strong_trio_llr_threshold());
    // (d) True 1n depth (15.0) and duplicated 2n-depth unitigs still classify as ONE_N.
    const bool ok_1n = (carina::v10::classify_copy_number(15.0f, 30.0f, false, eng.pm) == carina::v10::CopyClass::ONE_N &&
                        carina::v10::classify_copy_number(30.0f, 30.0f, true, eng.pm) == carina::v10::CopyClass::ONE_N);
    const bool ok = ok_cc && ok_int && ok_llr && ok_1n;
    std::cout << "[test_no_2n_demote_preserves_two_n_bridge] cc=" << ok_cc << " int=" << ok_int
              << " llr=" << ok_llr << " one_n=" << ok_1n << (ok ? " -> PASS" : " -> FAIL") << "\n";
    st.close_mapping();
    return ok;
}

// Emission canary: a strongly phased unitig whose coverage fluctuates to 2x remains TWO_N both
// before and after emit_final_assembly(), yet is emitted strictly on its own haplotype (not
// duplicated to both haplotypes), while an unphased 0:0 2n unitig is emitted as shared.
static bool test_no_2n_demote_1n_high_cov_phase_safe() {
    std::mt19937_64 rng(9922);
    const std::string s0 = rand_dna(rng, 25000);
    const std::string s1 = rand_dna(rng, 25000);
    carina_ext::PackedReadStore st;
    if (!build_store(test_tmp_dir() + "/tmp_no2n_em.2bit", with_second_reads({s0, s1}), st)) return false;
    carina::v10::OvlGraph ovl;
    ovl.n_reads = 2; ovl.is_contained = {0, 0}; ovl.is_chimeric = {0, 0}; ovl.cont_parent.assign(2, {});
    carina_ext::TrioYakFilter trio;
    // s0: strong paternal (HAP1) even at 2x depth fluctuation (mean_compat=30); s1: unphased (0:0) 2n.
    add_trio_hapmers(trio, s0, 1000, 160, false);
    mark_second_reads(ovl, st);
    carina::v10::detail::StringGraphEngine eng(st, ovl, trio, 1);
    eng.global2local = {0, 1}; eng.local2global = {0, 1};
    eng.M = 2; eng.V = 4; eng.read_from_dup_bridge.assign(2, 0);
    eng.use_seq_trio = true;
    eng.pm = {16.0, 16.0, 32.0, true};
    eng.unitigs.resize(2);
    for (int i = 0; i < 2; ++i) {
        auto& U = eng.unitigs[(size_t)i];
        U.id = i; U.alive = true; U.onodes = {2 * i};
        U.est_bp = 25000; U.sum_read_bp = 25000;
        U.mean_depth = U.mean_tot_depth = U.mean_compat = 30.f; U.mean_mocc = 32.f;
        U.seq = (i == 0) ? s0 : s1;
        eng.refresh_copy_and_trio(i);
    }
    eng.alive_u.assign(2, 1); eng.u_adj.assign(4, {}); eng.uf.init(2);
    const bool stayed_2n = (eng.unitigs[0].copy_class == carina::v10::CopyClass::TWO_N &&
                            eng.unitigs[1].copy_class == carina::v10::CopyClass::TWO_N);
    carina::v10::AssemblyOutput out;
    eng.emit_final_assembly(out);
    // s0 (phased 1n at 2x depth) emitted strictly on HAP1 (not duplicated to HAP2); s1 (unphased 2n) shared!
    const bool post_2n = (eng.unitigs[0].copy_class == carina::v10::CopyClass::TWO_N);
    const bool ok_h1 = (out.all_contigs.size() == 2 && out.hap1_contigs.size() == 2 && out.hap2_contigs.size() == 1);
    // Mirror check: s0 strongly maternal -> emitted strictly on HAP2 (not duplicated to HAP1); s1 shared!
    carina_ext::TrioYakFilter trio2;
    add_trio_hapmers(trio2, s0, 1000, 160, true);
    carina::v10::detail::StringGraphEngine eng2(st, ovl, trio2, 1);
    eng2.global2local = {0, 1}; eng2.local2global = {0, 1};
    eng2.M = 2; eng2.V = 4; eng2.read_from_dup_bridge.assign(2, 0);
    eng2.use_seq_trio = true;
    eng2.pm = {16.0, 16.0, 32.0, true};
    eng2.unitigs.resize(2);
    for (int i = 0; i < 2; ++i) {
        auto& U = eng2.unitigs[(size_t)i];
        U.id = i; U.alive = true; U.onodes = {2 * i};
        U.est_bp = 25000; U.sum_read_bp = 25000;
        U.mean_depth = U.mean_tot_depth = U.mean_compat = 30.f; U.mean_mocc = 32.f;
        U.seq = (i == 0) ? s0 : s1;
        eng2.refresh_copy_and_trio(i);
    }
    eng2.alive_u.assign(2, 1); eng2.u_adj.assign(4, {}); eng2.uf.init(2);
    carina::v10::AssemblyOutput out2;
    eng2.emit_final_assembly(out2);
    const bool ok_h2 = (out2.all_contigs.size() == 2 && out2.hap1_contigs.size() == 1 && out2.hap2_contigs.size() == 2);
    const bool ok = stayed_2n && post_2n && ok_h1 && ok_h2;
    std::cout << "[test_no_2n_demote_1n_high_cov_phase_safe] stayed_2n=" << stayed_2n
              << " ok_h1=" << ok_h1 << " ok_h2=" << ok_h2
              << " c1=" << out.hap1_contigs.size() << "/" << out.hap2_contigs.size()
              << " c2=" << out2.hap1_contigs.size() << "/" << out2.hap2_contigs.size()
              << (ok ? " -> PASS" : " -> FAIL") << "\n";
    st.close_mapping();
    return ok;
}

// Permanent test: strictly mirror-symmetric cumulative hap-mer changepoint LLR split.
static bool test_mirror_symmetric_changepoint() {
    using carina::v10::find_mirror_symmetric_trio_split;
    const double thr = carina::v10::strong_trio_llr_threshold();
    auto rev_check = [&](const std::vector<uint64_t>& p, const std::vector<uint64_t>& m,
                         const std::vector<carina::Hash128>& h) -> std::pair<carina::v10::TrioChangepointResult, bool> {
        auto rf = find_mirror_symmetric_trio_split(p, m, h, 1.0, thr);
        std::vector<uint64_t> rp(p.rbegin(), p.rend()), rm(m.rbegin(), m.rend());
        std::vector<carina::Hash128> rh(h.rbegin(), h.rend());
        auto rr = find_mirror_symmetric_trio_split(rp, rm, rh, 1.0, thr);
        bool sym = (rf.cut == 0) ? (rr.cut == 0) : (rr.cut == p.size() - rf.cut && rr.left_hap == rf.right_hap && rr.right_hap == rf.left_hap);
        return {rf, sym};
    };
    auto mk_h = [](size_t k, uint64_t seed = 0x1000ULL) {
        std::vector<carina::Hash128> h(k);
        for (size_t i = 0; i < k; ++i) h[i] = {seed + i * 7919ULL, (seed ^ 0x9e3779b9ULL) + i * 104729ULL};
        return h;
    };
    auto [r_pure, s_pure] = rev_check({50,50,50,50,50,50}, {0,0,0,0,0,0}, mk_h(6));
    const bool ok1 = (r_pure.cut == 0 && s_pure);
    auto [r_as, s_as] = rev_check({40,40,40,0,0,0,0,0,0,0}, {0,0,0,40,40,40,40,40,40,40}, mk_h(10));
    const bool ok2 = (r_as.cut == 3 && r_as.left_hap == 1 && r_as.right_hap == 2 && s_as);
    auto [r_odd, s_odd] = rev_check({40,0,0,0}, {0,0,0,40}, mk_h(4));
    const bool ok3 = (r_odd.cut == 2 && s_odd);
    auto [r_ev, s_ev] = rev_check({40,0,0}, {0,0,40}, mk_h(3));
    const bool ok4 = ((r_ev.cut == 1 || r_ev.cut == 2) && s_ev);
    std::vector<carina::Hash128> hp = {{7,7}, {9,9}, {7,7}};
    auto [r_pal, s_pal] = rev_check({40,0,0}, {0,0,40}, hp);
    const bool ok5 = (r_pal.cut == 0 && s_pal);
    // Randomized mirror-symmetry check across 40 synthetic chimeric & mixed vectors
    std::mt19937_64 rng(88421ULL);
    bool ok6 = true;
    for (int t = 0; t < 40; ++t) {
        const size_t k = 4 + (size_t)(rng() % 14);
        std::vector<uint64_t> p(k, 0), m(k, 0);
        const size_t cp = 1 + (size_t)(rng() % (k - 1));
        for (size_t i = 0; i < k; ++i) {
            if (i < cp) { p[i] = 10 + (rng() % 40); m[i] = rng() % 3; }
            else        { m[i] = 10 + (rng() % 40); p[i] = rng() % 3; }
        }
        auto [rr, sr] = rev_check(p, m, mk_h(k, 0x3000ULL + (uint64_t)t * 97ULL));
        (void)rr;
        if (!sr) ok6 = false;
    }
    const bool ok = ok1 && ok2 && ok3 && ok4 && ok5 && ok6;
    std::cout << "[test_mirror_symmetric_changepoint] pure=" << ok1 << " asym=" << ok2
              << " odd=" << ok3 << " even=" << ok4 << " pal=" << ok5 << " rand=" << ok6
              << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// Permanent test: iterative unitig-level Trio dovetail filter restores a same-phase edge hidden
// behind an opposite-phase overhang-SNP edge during Myers transitive reduction, leaves TWO_N
// homozygous desert bridge edges untouched even under skewed hap-mer counts, self-stops cleanly,
// and is invariant under dovetail-order permutation.
static bool test_iter_trio_filter_and_2n_bridge() {
    std::mt19937_64 rng(77412ULL);
    const char* bases = "ACGT";
    auto rand_seq = [&](size_t len) {
        std::string s(len, 'A');
        for (size_t i = 0; i < len; ++i) s[i] = bases[rng() & 3u];
        return s;
    };
    // 7-read diploid bubble between TWO_N left bridge (r6) and TWO_N right bridge (r3):
    //   r6[2n] -> r0[MAT], r6[2n] -> r4[PAT]
    //   r4[PAT] -> r1[PAT] -> r5[PAT] -> r3[2n]
    //   r0[MAT] -> r2[MAT] -> r3[2n]  (true same-phase edge r0->r2, shorter overlap)
    //   r0[MAT] -> r1[PAT] -> r2[MAT] (cross-phase overhang-SNP edges hiding r0->r2 under Myers TR!)
    // Even with skewed PAT hap-mers planted on TWO_N bridges r6 and r3, TWO_N edges must stay intact!
    std::vector<std::string> seqs(7);
    for (size_t i = 0; i < 7; ++i) seqs[i] = rand_seq(2400);
    carina_ext::TrioYakFilter tf;
    tf.k = 15;
    tf.k_mask = (1ULL << (2 * tf.k)) - 1ULL;
    tf.fbuckets.assign(carina_ext::TrioYakFilter::FAST_BKTS, {});
    tf.active = true;
    auto add_kmer = [&](const std::string& km, uint64_t hap_bit) {
        uint64_t xf = 0, xr = 0;
        const int sh = (tf.k - 1) * 2;
        for (int j = 0; j < tf.k; ++j) {
            uint64_t b = (km[j]=='A')?0:(km[j]=='C')?1:(km[j]=='G')?2:3;
            xf = ((xf << 2) | b) & tf.k_mask;
            xr = (xr >> 2) | ((3ULL - b) << sh);
        }
        uint64_t y = (xf < xr) ? xf : xr;
        uint64_t x = carina_ext::TrioYakFilter::yak_hash64(y, tf.k_mask);
        tf.fbuckets[(size_t)(x & carina_ext::TrioYakFilter::FAST_MASK)].push_back(((x >> carina_ext::TrioYakFilter::FAST_BITS) << 1) | hap_bit);
    };
    for (int r : {0, 2}) for (size_t p = 200; p <= 600; p += 1) add_kmer(seqs[(size_t)r].substr(p, 15), 1ULL); // MAT
    for (int r : {1, 4, 5, 3, 6}) for (size_t p = 200; p <= 600; p += 1) add_kmer(seqs[(size_t)r].substr(p, 15), 0ULL); // PAT (incl. skewed 2n!)
    for (auto& bv : tf.fbuckets) {
        std::sort(bv.begin(), bv.end());
        bv.erase(std::unique(bv.begin(), bv.end()), bv.end());
    }

    auto run_case = [&](bool reverse_edge_order) -> std::tuple<bool, bool, bool, size_t> {
        carina_ext::PackedReadStore st;
        const std::string p2 = test_tmp_dir() + (reverse_edge_order ? "/iter_rev.2bit" : "/iter_fwd.2bit");
        if (!build_store(p2, seqs, st)) return {false, false, false, 0};
        carina::v10::OvlGraph ovl;
        ovl.ok = true;
        ovl.is_contained.assign(7, 0u);
        ovl.is_chimeric.assign(7, 0u);
        ovl.tot_depth    = {16.f, 16.f, 16.f, 32.f, 16.f, 16.f, 32.f};
        ovl.compat_depth = {16.f, 16.f, 16.f, 32.f, 16.f, 16.f, 32.f};
        ovl.hap_depth    = {16.f, 16.f, 16.f, 32.f, 16.f, 16.f, 32.f};
        ovl.k_loc.assign(7, 1u);
        auto mk_e = [&](uint32_t u, uint32_t v, uint32_t ov_bp) {
            carina::v10::OvlEdge e{};
            e.u = u; e.v = v;
            e.u_beg = st.meta[u].rle_len - ov_bp; e.u_end = st.meta[u].rle_len;
            e.v_beg = 0; e.v_end = ov_bp;
            e.flags = 2u; // u_suffix=1, rc=0 -> u+ -> v+
            e.score = (float)ov_bp;
            return e;
        };
        auto ov_f = [&](uint32_t u, uint32_t v, int num, int den) {
            return std::min(st.meta[u].rle_len, st.meta[v].rle_len) * (uint32_t)num / (uint32_t)den;
        };
        ovl.dovetails = {
            mk_e(6, 0, ov_f(6, 0, 1, 2)), mk_e(6, 4, ov_f(6, 4, 1, 2)),
            mk_e(4, 1, ov_f(4, 1, 1, 2)), mk_e(1, 5, ov_f(1, 5, 1, 2)),
            mk_e(0, 1, ov_f(0, 1, 3, 5)), mk_e(1, 2, ov_f(1, 2, 3, 5)),
            mk_e(0, 2, ov_f(0, 2, 1, 5)),
            mk_e(2, 3, ov_f(2, 3, 1, 2)), mk_e(5, 3, ov_f(5, 3, 1, 2)),
            mk_e(3, 6, ov_f(3, 6, 1, 2)),
        };
        if (reverse_edge_order) std::reverse(ovl.dovetails.begin(), ovl.dovetails.end());
        const size_t dropped = carina::v10::filter_trio_dovetails_iterative(st, ovl, tf, 2);
        bool has02 = false, has60 = false, has23 = false, has_cross = false;
        for (const auto& e : ovl.dovetails) {
            if (e.u == 0 && e.v == 2) has02 = true;
            if (e.u == 6 && e.v == 0) has60 = true;
            if (e.u == 2 && e.v == 3) has23 = true;
            if ((e.u == 0 && e.v == 1) || (e.u == 1 && e.v == 2)) has_cross = true;
        }
        carina::v10::AssemblyOutput out;
        carina::v10::detail::StringGraphEngine eng(st, ovl, tf, 2);
        const bool built = eng.build_initial_graph(out);
        st.close_mapping();
        std::remove(p2.c_str());
        return {built && has02 && !has_cross, has60 && has23, ovl.dovetails.size() == 8, dropped};
    };

    auto [ok_r02_f, ok_2n_f, ok_sz_f, dr_f] = run_case(false);
    auto [ok_r02_r, ok_2n_r, ok_sz_r, dr_r] = run_case(true);
    const bool ok = ok_r02_f && ok_2n_f && ok_sz_f && ok_r02_r && ok_2n_r && ok_sz_r && (dr_f == 2) && (dr_r == 2);
    std::cout << "[test_iter_trio_filter_and_2n_bridge] r02=" << ok_r02_f << "/" << ok_r02_r
              << " keep2n=" << ok_2n_f << "/" << ok_2n_r << " drop=" << dr_f << "/" << dr_r
              << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// Permanent test: estimate_depth_model() excludes high-mocc repeat paralogs from ph_d/ph_c/ph_bp
// so collapsed repeat PSVs do not falsely trip pm.has_het or distort est_1n_compat on homozygous/haploid
// genomes, while genuine 1n phased diploid unitigs still set pm.has_het=true and est_1n_compat=1n.
static bool test_no_mocc_has_het() {
    std::mt19937_64 rng(99119ULL);
    const char* bases = "ACGT";
    auto rand_seq = [&](size_t len) {
        std::string s(len, 'A');
        for (size_t i = 0; i < len; ++i) s[i] = bases[rng() & 3u];
        return s;
    };
    std::vector<std::string> seqs = {rand_seq(25000), rand_seq(25000), rand_seq(25000)};
    carina_ext::PackedReadStore st;
    const std::string p2 = test_tmp_dir() + "/no_mocc.2bit";
    if (!build_store(p2, seqs, st)) return false;
    carina::v10::OvlGraph ovl;
    ovl.ok = true;
    ovl.idx_med_occ = 30.0;
    ovl.is_contained.assign(3, 0u);
    ovl.is_chimeric.assign(3, 0u);
    ovl.tot_depth = {30.0f, 30.0f, 90.0f};
    ovl.compat_depth = {30.0f, 30.0f, 15.0f};
    ovl.hap_depth = {30.0f, 30.0f, 15.0f};
    ovl.k_loc = {1u, 1u, 2u};
    carina_ext::TrioYakFilter tf;
    carina::v10::AssemblyOutput out;
    carina::v10::detail::StringGraphEngine eng(st, ovl, tf, 1);
    eng.build_initial_graph(out);
    // Case 1: Only high-mocc repeat paralog (mean_mocc=90 > sqrt(3)*30=51.96) has phased_frac >= 0.25 -> must NOT trip has_het!
    int uidx = 0;
    for (auto& U : eng.unitigs) {
        if (!U.alive) continue;
        U.est_bp = 60000;
        if (uidx == 2) { U.mean_mocc = 90.0f; U.phased_frac = 1.0f; U.mean_compat = 15.0f; U.mean_depth = 15.0f; }
        else { U.mean_mocc = 30.0f; U.phased_frac = 0.0f; U.mean_compat = 30.0f; U.mean_depth = 30.0f; }
        ++uidx;
    }
    eng.estimate_depth_model();
    const bool ok_hom = (!eng.pm.has_het && std::abs(eng.pm.est_1n_compat - 30.0) < 1e-6);

    // Case 2: Genuine non-high-mocc diploid unitigs (mocc=30 <= 51.96) phased at 1n=15 -> MUST trip has_het=true!
    for (auto& U : eng.unitigs) {
        if (!U.alive) continue;
        if (U.mean_mocc <= 60.0f) { U.phased_frac = 1.0f; U.mean_compat = 15.0f; U.mean_depth = 15.0f; }
    }
    eng.estimate_depth_model();
    const bool ok_dip = (eng.pm.has_het && std::abs(eng.pm.est_1n_compat - 15.0) < 1e-6);

    st.close_mapping();
    std::remove(p2.c_str());
    const bool ok = ok_hom && ok_dip;
    std::cout << "[test_no_mocc_has_het] hom=" << ok_hom << " dip=" << ok_dip
              << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// A contig needs a second read that confirms it. A lone read is dropped and accounted for; the same read with one more
// read inside it is a contig, and so is a short piece of the other haplotype that differs by a single base in a thousand.
static bool test_contig_needs_a_second_read() {
    auto rnd_seq = [](size_t len, uint64_t seed) {
        std::mt19937_64 g(seed);
        std::string s(len, 'A');
        for (char& c : s) c = "ACGT"[g() & 3u];
        return s;
    };
    auto run_case = [&](const std::vector<std::string>& seqs, const std::vector<int>& parent) {
        const std::string p2b = test_tmp_dir() + "/second_read.2bit";
        carina_ext::PackedReadStore st;
        build_store(p2b, seqs, st);
        const size_t N = seqs.size();
        carina::v10::OvlGraph ov;
        ov.ok = true;
        ov.n_reads = (uint32_t)N;
        ov.is_contained.assign(N, 0u); ov.is_chimeric.assign(N, 0u); ov.cont_parent.assign(N, {}); ov.k_loc.assign(N, 1u);
        ov.med_kmer_occ.assign(N, 20.0f); ov.tot_depth.assign(N, 16.0f); ov.hap_depth.assign(N, 16.0f); ov.compat_depth.assign(N, 16.0f);
        ov.idx_med_occ = 20.0;
        for (size_t i = 0; i < N; ++i) {
            if (parent[i] < 0) continue;
            ov.is_contained[i] = 1u;
            ov.cont_parent[i].parent = (uint32_t)parent[i];
            ov.cont_parent[i].p_end = st.meta[i].rle_len;
            ov.containers.push_back({(uint32_t)i, (uint32_t)parent[i]});
        }
        carina_ext::TrioYakFilter tf;
        carina::v10::AssemblyOutput out;
        carina::v10::detail::StringGraphEngine eng(st, ov, tf, 1);
        eng.build_initial_graph(out);
        eng.emit_final_assembly(out);
        st.close_mapping();
        std::remove(p2b.c_str());
        return out;
    };
    const std::string big = rnd_seq(60000, 6101), lone = rnd_seq(15000, 6103);
    const auto a = run_case({lone, big, big.substr(0, 9000)}, {-1, -1, 1});
    const auto ar = run_case({carina::revcomp_keep_n(lone), carina::revcomp_keep_n(big), carina::revcomp_keep_n(big.substr(51000))}, {-1, -1, 1});
    const bool ok_lone = a.all_contigs.size() == 1 && a.n_dropped_bp == 15000 && ar.all_contigs.size() == 1 && ar.n_dropped_bp == 15000;
    const auto b = run_case({lone, big, lone.substr(0, 9000), big.substr(0, 9000)}, {-1, -1, 0, 1});
    const bool ok_two = b.all_contigs.size() == 2 && b.n_dropped_bp == 0;
    std::mt19937_64 g(5);
    std::string h2 = big;
    for (char& c : h2) if ((g() % 1000000ULL) < 1330ULL) c = "ACGT"[g() & 3u];
    const std::string frag = h2.substr(20000, 15000);
    const auto d = run_case({big, frag, big.substr(0, 9000), frag.substr(0, 9000)}, {-1, -1, 0, 1});
    const bool ok_het = d.all_contigs.size() == 2 && d.n_dropped_bp == 0;
    const bool ok = ok_lone && ok_two && ok_het;
    std::cout << "[contig_needs_a_second_read] lone=" << ok_lone << " two=" << ok_two << " het=" << ok_het << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// Permanent test: mirror-symmetric phase-bounded [first_h .. last_h] uh stamping in
// filter_trio_dovetails_iterative():
//   (a) a 0/0 unphased terminal desert tail (r3) compacted onto a PAT unitig (r0->r1->r2->r3)
//       must NOT receive uh=1 and must keep its dovetail to MAT read r4 (FAILS without [lo..hi] trim!);
//   (b) a 0/0 interior read (r1) sandwiched between PAT reads r0 and r2 STILL receives uh=1
//       and drops its spurious cross-phase dovetail to MAT read r4;
//   (c) exact mirror symmetry when all reads & dovetails are reverse-complemented.
static bool test_phase_bounded_uh_span() {
    auto run_case = [&](bool do_rc) -> std::pair<bool, bool> {
        std::mt19937_64 rng(20261222ULL);
        const char* bases = "ACGT";
        auto rseq = [&](size_t L) {
            std::string s(L, 'A');
            for (size_t i = 0; i < L; ++i) s[i] = bases[rng() & 3u];
            return s;
        };
        // Build 4-read linear PAT chain r0->r1->r2->r3 (each 4000 bp, 1500 bp overlap):
        //   r0 (0..4000): PAT hap-mers in [100..900]
        //   r1 (2500..6500): 0/0 interior read sandwiched between r0 and r2!
        //   r2 (5000..9000): PAT hap-mers in [6800..7600]
        //   r3 (7500..11500): 0/0 terminal desert tail (0 hap-mers!)
        //   r4 (10000..14000): MAT read overlapping r3 by 1500 bp (MAT hap-mers in [12000..13000]) -> MUST BE KEPT!
        //   r5: MAT read with spurious 1500 bp cross-phase dovetail to interior r1 -> MUST BE DROPPED!
        // Realistic Y-junction + interior cross-phase spur:
        //   PAT chain: r0 (PAT) -> r1 (0/0 interior) -> r2 (PAT) -> r3 (0/0 terminal desert tail)
        //   r3 branches into r4..r6 (MAT arm) AND r7..r9 (PAT arm) so r3 stays the terminal node of unitig {r0..r3}!
        //   Interior r1 also has a spurious cross-phase edge to r5 (MAT arm r5->r6) that MUST be dropped,
        //   while terminal 0/0 desert tail r3 MUST keep its dovetail to MAT arm r4!
        //   Each branch has >= 3 reads so nothing is pruned as a tip!
        const std::string chr = rseq(20000);
        const std::string m_arm = rseq(15000);
        const std::string p_arm = rseq(15000);
        std::vector<std::string> seqs = {
            chr.substr(0, 4000),      // r0 (PAT)
            chr.substr(2500, 4000),   // r1 (0/0 interior between r0 and r2)
            chr.substr(5000, 4000),   // r2 (PAT)
            chr.substr(7500, 4000),   // r3 (0/0 terminal desert tail)
            m_arm.substr(0, 4000),    // r4 (MAT connected to r3)
            m_arm.substr(2500, 4000), // r5 (MAT spuriously connected to r1)
            m_arm.substr(5000, 4000), // r6 (MAT continuation -> r4->r5->r6 is non-tip!)
            p_arm.substr(0, 4000),    // r7 (PAT connected to r3)
            p_arm.substr(2500, 4000), // r8 (PAT continuation)
            p_arm.substr(5000, 4000), // r9 (PAT continuation -> r7->r8->r9 is non-tip!)
        };
        std::vector<std::string> orig_seqs = seqs;
        if (do_rc) {
            for (auto& s : seqs) s = carina::revcomp_keep_n(s);
        }

        carina_ext::TrioYakFilter tf;
        tf.k = 15;
        tf.k_mask = (1ULL << (2 * tf.k)) - 1ULL;
        tf.fbuckets.assign(carina_ext::TrioYakFilter::FAST_BKTS, {});
        tf.active = true;
        auto add_kmer = [&](const std::string& km, uint64_t hap_bit) {
            uint64_t xf = 0, xr = 0;
            const int sh = (tf.k - 1) * 2;
            for (int j = 0; j < tf.k; ++j) {
                uint64_t b = (uint64_t)carina::base2code(km[j]);
                xf = ((xf << 2) | b) & tf.k_mask;
                xr = (xr >> 2) | ((3ULL ^ b) << sh);
            }
            uint64_t y = (xf < xr) ? xf : xr;
            uint64_t x = carina_ext::TrioYakFilter::yak_hash64(y, tf.k_mask);
            tf.fbuckets[(size_t)(x & carina_ext::TrioYakFilter::FAST_MASK)].push_back(
                ((x >> carina_ext::TrioYakFilter::FAST_BITS) << 1) | hap_bit);
        };
        // Plant PAT (bit 0) strictly in r0 [100..900], r2 [6800..7400] (NOT in r1 or r3!), and r7..r9
        for (size_t p = 100; p + 15 <= 900; p += 1) add_kmer(chr.substr(p, 15), 0ULL);
        for (size_t p = 6800; p + 15 <= 7400; p += 1) add_kmer(chr.substr(p, 15), 0ULL);
        for (size_t p = 100; p + 15 <= 900; p += 1) add_kmer(orig_seqs[7].substr(p, 15), 0ULL);
        for (size_t p = 100; p + 15 <= 900; p += 1) add_kmer(orig_seqs[9].substr(p, 15), 0ULL);
        // Plant MAT (bit 1) strictly in r4..r6
        for (size_t p = 100; p + 15 <= 900; p += 1) add_kmer(orig_seqs[4].substr(p, 15), 1ULL);
        for (size_t p = 100; p + 15 <= 900; p += 1) add_kmer(orig_seqs[5].substr(p, 15), 1ULL);
        for (size_t p = 100; p + 15 <= 900; p += 1) add_kmer(orig_seqs[6].substr(p, 15), 1ULL);
        for (auto& bv : tf.fbuckets) {
            std::sort(bv.begin(), bv.end());
            bv.erase(std::unique(bv.begin(), bv.end()), bv.end());
        }

        std::string tmp_p = test_tmp_dir() + std::string(do_rc ? "/uh_span_rc.2bit" : "/uh_span_fw.2bit");
        carina_ext::PackedReadStore st;
        if (!st.open_for_write(tmp_p, true)) return {false, false};
        std::vector<bool> flipped(seqs.size(), false);
        for (size_t i = 0; i < seqs.size(); ++i) {
            std::string cs = seqs[i], rcs = carina::revcomp_keep_n(seqs[i]);
            bool fl = (rcs < cs);
            if (fl) cs = std::move(rcs);
            flipped[i] = fl;
            st.append_seq(cs, 30.0f, 0u, fl, carina_ext::fast_hash_seq128(cs), 0u);
        }
        if (!st.finalize_and_mmap(false)) return {false, false};

        carina::v10::OvlGraph ovl;
        ovl.n_reads = (uint32_t)seqs.size();
        ovl.is_contained.assign(seqs.size(), 0u);
        ovl.is_chimeric.assign(seqs.size(), 0u);
        ovl.tot_depth.assign(seqs.size(), 15.0f);
        ovl.compat_depth.assign(seqs.size(), 15.0f);
        ovl.hap_depth.assign(seqs.size(), 15.0f);
        ovl.k_loc.assign(seqs.size(), 2u);
        ovl.med_kmer_occ.assign(seqs.size(), 30.0f);

        auto mk_e = [&](uint32_t u, uint32_t v, int32_t ov) {
            // Canonicalize directed edge u(+) -> v(+) under flipped[u], flipped[v]
            bool fu = flipped[u] ^ do_rc;
            bool fv = flipped[v] ^ do_rc;
            int32_t lu = (int32_t)st.meta[u].rle_len;
            int32_t lv = (int32_t)st.meta[v].rle_len;
            // For do_rc: original chain r0->r1->r2->r3->r4 is reversed on rc reads (r4->r3->r2->r1->r0),
            // which is equivalent to u(-)->v(-) on do_rc! Using fu = flipped[u] ^ do_rc handles both!
            carina::v10::OvlEdge e{};
            e.u = u; e.v = v;
            bool rc_rel = (fu != fv);
            bool u_suf = !fu;
            e.flags = (rc_rel ? 1u : 0u) | (u_suf ? 2u : 0u);
            if (u_suf) { e.u_beg = lu - ov; e.u_end = lu; } else { e.u_beg = 0; e.u_end = ov; }
            if (u_suf) { e.v_beg = 0; e.v_end = ov; } else { e.v_beg = lv - ov; e.v_end = lv; }
            e.n_diff = 0;
            ovl.dovetails.push_back(e);
        };
        // Exact collinear overlaps for Myers TR on r1->r2->r3->r4 (each rle_len ~ 3000):
        //   r1->r2 (shift 400), r2->r3 (shift 400), r3->r4 (shift 400) => r1->r4 has shift 1200 (exact transitive!)
        auto ov_sh = [&](uint32_t u, int32_t sh) { return (int32_t)st.meta[u].rle_len - sh; };
        mk_e(0, 1, ov_sh(0, 400));
        mk_e(1, 2, ov_sh(1, 400));
        mk_e(2, 3, ov_sh(2, 400));
        mk_e(3, 4, ov_sh(3, 400)); // tail r3 (0/0) <-> r4 (MAT): MUST BE KEPT!
        mk_e(3, 7, ov_sh(3, 500)); // tail r3 (0/0) <-> r7 (PAT): makes r3 a Y-branch end of {r0..r3}!
        mk_e(4, 5, ov_sh(4, 400));
        mk_e(5, 6, ov_sh(5, 400));
        mk_e(7, 8, ov_sh(7, 400));
        mk_e(8, 9, ov_sh(8, 400));
        mk_e(1, 3, ov_sh(1, 800));  // 2-hop transitive via r1->r2->r3
        mk_e(1, 4, ov_sh(1, 1200)); // 2-hop transitive via r1->r3->r4 from interior 0/0 r1 to MAT r4: MUST BE DROPPED!

        carina::v10::filter_trio_dovetails_iterative(st, ovl, tf, 1);
        bool has_34 = false, has_14 = false;
        for (const auto& e : ovl.dovetails) {
            uint32_t a = std::min(e.u, e.v), b = std::max(e.u, e.v);
            if (a == 3 && b == 4) has_34 = true;
            if (a == 1 && b == 4) has_14 = true;
        }
        st.close_mapping();
        std::remove(tmp_p.c_str());
        return {has_34, !has_14};
    };
    auto [k34_f, d15_f] = run_case(false);
    auto [k34_r, d15_r] = run_case(true);
    const bool ok = k34_f && d15_f && k34_r && d15_r;
    std::cout << "[test_phase_bounded_uh_span] keep34=" << k34_f << "/" << k34_r
              << " drop14=" << d15_f << "/" << d15_r << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// Permanent test: chimera split across an internal 0/0 homozygous desert (PAT -> 0/0 -> 0/0 -> MAT).
// Verifies that outer-only trimming preserves the inner cut boundary cp.cut so the junction dovetail
// between the PAT and MAT halves is ALWAYS dropped (FAILS if inner cut boundary is trimmed!),
// while still leaving outer 0/0 desert tails un-stamped, and is strictly invariant to RC and read shuffle.
static bool test_chimera_desert_cut_splits() {
    auto run_case = [&](bool do_rc, bool do_shuf) -> bool {
        std::mt19937_64 rng(20261223ULL);
        const char* bases = "ACGT";
        auto rseq = [&](size_t L) {
            std::string s(L, 'A');
            for (size_t i = 0; i < L; ++i) s[i] = bases[rng() & 3u];
            return s;
        };
        // 8-read linear chain:
        //   r0 (0/0 outer left tail) -> r1 (PAT) -> r2 (PAT) -> r3 (0/0 inner desert)
        //   -> r4 (0/0 inner desert) -> r5 (MAT) -> r6 (MAT) -> r7 (0/0 outer right tail)
        // Plus branches on r0 and r7 so r0..r7 stays an unpruned unitig with 0/0 outer tails:
        //   r0 connects left to MAT branch r8..r10 (MUST BE KEPT since r0 is outer 0/0 tail!)
        //   and PAT branch r11..r13 (keeps r0 as a branch endpoint).
        // Give each branch >= 4 reads with ov=1000 (step=3000 -> 13 kb >> 2*4kb tip threshold) so 0 tips are pruned!
        const int N = 16;
        std::vector<std::string> orig(N);
        for (int i = 0; i < N; ++i) orig[i] = rseq(4000);
        std::vector<int> perm(N);
        std::iota(perm.begin(), perm.end(), 0);
        if (do_shuf) {
            std::mt19937_64 prng(777ULL);
            std::shuffle(perm.begin(), perm.end(), prng);
        }
        std::vector<int> inv(N);
        for (int i = 0; i < N; ++i) inv[perm[i]] = i;

        carina_ext::TrioYakFilter tf;
        tf.k = 15;
        tf.k_mask = (1ULL << (2 * tf.k)) - 1ULL;
        tf.fbuckets.assign(carina_ext::TrioYakFilter::FAST_BKTS, {});
        tf.active = true;
        auto add_kmer = [&](const std::string& km, uint64_t hap_bit) {
            uint64_t xf = 0, xr = 0;
            const int sh = (tf.k - 1) * 2;
            for (int j = 0; j < tf.k; ++j) {
                uint64_t b = (uint64_t)carina::base2code(km[j]);
                xf = ((xf << 2) | b) & tf.k_mask;
                xr = (xr >> 2) | ((3ULL ^ b) << sh);
            }
            uint64_t y = (xf < xr) ? xf : xr;
            uint64_t x = carina_ext::TrioYakFilter::yak_hash64(y, tf.k_mask);
            tf.fbuckets[(size_t)(x & carina_ext::TrioYakFilter::FAST_MASK)].push_back(
                ((x >> carina_ext::TrioYakFilter::FAST_BITS) << 1) | hap_bit);
        };
        // PAT (bit 0) on r1, r2, r11, r12, r13; MAT (bit 1) on r5, r6, r8, r9, r10;
        // r0 (outer left), r3 & r4 (inner desert!), r7 (outer right) stay 0/0!
        for (int r : {1, 2, 12, 13, 14, 15}) for (size_t p = 1500; p + 15 <= 2500; p += 1) add_kmer(orig[r].substr(p, 15), 0ULL);
        for (int r : {5, 6, 8, 9, 10, 11})   for (size_t p = 1500; p + 15 <= 2500; p += 1) add_kmer(orig[r].substr(p, 15), 1ULL);
        for (auto& bv : tf.fbuckets) {
            std::sort(bv.begin(), bv.end());
            bv.erase(std::unique(bv.begin(), bv.end()), bv.end());
        }

        std::string tmp_p = test_tmp_dir() + std::string("/chim_cut_") + (do_rc ? "rc_" : "fw_") + (do_shuf ? "sh.2bit" : "as.2bit");
        carina_ext::PackedReadStore st;
        if (!st.open_for_write(tmp_p, true)) return false;
        for (int i = 0; i < N; ++i) {
            std::string s = do_rc ? carina::revcomp_keep_n(orig[perm[i]]) : orig[perm[i]];
            st.append_seq(s, 30.0f, 0u, do_rc, carina_ext::fast_hash_seq128(s), 0u);
        }
        if (!st.finalize_and_mmap(false)) return false;

        carina::v10::OvlGraph ovl;
        ovl.n_reads = (uint32_t)N;
        ovl.is_contained.assign(N, 0u);
        ovl.is_chimeric.assign(N, 0u);
        ovl.tot_depth.assign(N, 15.0f);
        ovl.compat_depth.assign(N, 15.0f);
        ovl.hap_depth.assign(N, 15.0f);
        ovl.k_loc.assign(N, 2u);
        ovl.med_kmer_occ.assign(N, 30.0f);

        auto mk_e = [&](int ou, int ov_id) {
            uint32_t u = (uint32_t)(do_rc ? inv[ov_id] : inv[ou]);
            uint32_t v = (uint32_t)(do_rc ? inv[ou] : inv[ov_id]);
            int32_t lu = (int32_t)st.meta[u].rle_len;
            int32_t ov = 1000;
            carina::v10::OvlEdge e{};
            e.u = u; e.v = v;
            e.u_beg = lu - ov; e.u_end = lu;
            e.v_beg = 0; e.v_end = ov;
            e.flags = 2u; // u_suffix=1, rc=0 -> u+ -> v+
            e.score = (float)ov;
            ovl.dovetails.push_back(e);
        };
        // Main chimeric chain r0 -> r1 -> r2 -> r3(0/0) -> r4(0/0) -> r5 -> r6 -> r7
        for (int i = 0; i < 7; ++i) mk_e(i, i + 1);
        // Left branches into outer 0/0 tail r0: r8->r9->r10->r11->r0 (MAT, 13kb) and r12->r13->r14->r15->r0 (PAT, 13kb)
        mk_e(8, 9); mk_e(9, 10); mk_e(10, 11); mk_e(11, 0);
        mk_e(12, 13); mk_e(13, 14); mk_e(14, 15); mk_e(15, 0);

        const size_t dropped = carina::v10::filter_trio_dovetails_iterative(st, ovl, tf, 1);
        auto has_edge = [&](int a_orig, int b_orig) {
            uint32_t ua = (uint32_t)inv[a_orig], ub = (uint32_t)inv[b_orig];
            uint32_t lo = std::min(ua, ub), hi = std::max(ua, ub);
            for (const auto& e : ovl.dovetails) {
                if (std::min(e.u, e.v) == lo && std::max(e.u, e.v) == hi) return true;
            }
            return false;
        };
        // Exact desert junction (r2->r3, r3->r4, or r4->r5) MUST be severed so PAT and MAT split!
        const bool chain_severed = (!has_edge(2, 3) || !has_edge(3, 4) || !has_edge(4, 5));
        // Outer 0/0 tail r0 MUST keep its edge to MAT arm r11 (outer-only trim preserved!)
        const bool outer_kept = has_edge(11, 0);
        // Pure PAT/MAT internal edges r1->r2 and r5->r6 stay intact!
        const bool halves_intact = has_edge(1, 2) && has_edge(5, 6);
        st.close_mapping();
        std::remove(tmp_p.c_str());
        return (dropped >= 1 && chain_severed && outer_kept && halves_intact);
    };
    const bool ok_fw = run_case(false, false);
    const bool ok_rc = run_case(true, false);
    const bool ok_sh = run_case(false, true);
    const bool ok = ok_fw && ok_rc && ok_sh;
    std::cout << "[test_chimera_desert_cut_splits] fw=" << ok_fw << " rc=" << ok_rc << " shuf=" << ok_sh
              << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// Without parents a contig belongs to the haplotype opposite to its allele, however many other contigs hold short repeats
// of it: A is the allele of all of K; each of three contigs of the other haplotype holds a repeat of 28 % of it.
static bool test_allele_outweighs_short_repeats() {
    std::mt19937_64 rng(915);
    auto allele = [&](std::string s) { for (size_t i = 500; i < s.size(); i += 1000) s[i] = s[i] == 'A' ? 'C' : 'A'; return s; };
    const std::string k = rand_dna(rng, 50000);
    std::string a = allele(k);
    std::vector<std::string> seqs = {std::string(), k};
    for (int i = 0; i < 3; ++i) {
        const std::string x = rand_dna(rng, 20000);
        a += x;
        seqs.push_back(k.substr((size_t)i * 16000, 14000) + rand_dna(rng, 24000 + 100 * (size_t)i) + allele(x));
    }
    seqs[0] = a;
    const int n = (int)seqs.size();
    carina_ext::PackedReadStore st;
    if (!build_store(test_tmp_dir() + "/tmp_allele.2bit", with_second_reads(seqs), st)) return false;
    carina::v10::OvlGraph ovl;
    ovl.n_reads = (uint32_t)n; ovl.is_contained.assign((size_t)n, 0); ovl.is_chimeric.assign((size_t)n, 0); ovl.cont_parent.assign((size_t)n, {});
    mark_second_reads(ovl, st);
    carina_ext::TrioYakFilter none;
    carina::v10::detail::StringGraphEngine eng(st, ovl, none, 1);
    eng.M = n; eng.V = 2 * n; eng.read_from_dup_bridge.assign((size_t)n, 0);
    eng.flow_depth = 16.0; eng.locus_depth = 32.0; // diploid
    eng.unitigs.resize((size_t)n);
    for (int i = 0; i < n; ++i) {
        eng.global2local.push_back(i); eng.local2global.push_back((uint32_t)i);
        auto& U = eng.unitigs[(size_t)i];
        U.id = i; U.onodes = {2 * i}; U.est_bp = U.sum_read_bp = (int32_t)seqs[(size_t)i].size();
        U.mean_tot_depth = U.mean_compat = 16.f; U.mean_mocc = 32.f;
        U.copy_class = carina::v10::CopyClass::ONE_N;
    }
    eng.alive_u.assign((size_t)n, 1); eng.u_adj.assign((size_t)(2 * n), {}); eng.uf.init((size_t)n);
    carina::v10::AssemblyOutput out;
    eng.emit_final_assembly(out);
    std::remove((test_tmp_dir() + "/tmp_allele.2bit").c_str());
    auto in = [](const std::vector<carina::v10::ContigRecord>& v, size_t bp) { for (const auto& c : v) if (c.seq.size() == bp) return true; return false; };
    const bool ok = in(out.hap1_contigs, a.size()) && in(out.hap2_contigs, k.size()) && !in(out.hap1_contigs, k.size());
    std::cout << "[allele_outweighs_short_repeats] haplotype 1:";
    for (const auto& c : out.hap1_contigs) std::cout << " " << c.seq.size();
    std::cout << ", haplotype 2:";
    for (const auto& c : out.hap2_contigs) std::cout << " " << c.seq.size();
    std::cout << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// An engine on hand-made unitigs of one read each, as if the flow had just been solved at 16x per haplotype.
struct HandMade {
    std::string path;
    carina_ext::PackedReadStore st;
    carina::v10::OvlGraph ovl;
    carina_ext::TrioYakFilter trio;
    std::unique_ptr<carina::v10::detail::StringGraphEngine> eng;
    HandMade(const std::string& name, int n, bool parents) : path(test_tmp_dir() + "/hand_" + name + ".2bit") {
        std::mt19937_64 rng(4343);
        std::vector<std::string> seqs;
        for (int i = 0; i < n; ++i) seqs.push_back(rand_dna(rng, 10000));
        if (!build_store(path, seqs, st)) std::abort();
        const size_t N = (size_t)n;
        ovl.n_reads = (uint32_t)n;
        ovl.is_contained.assign(N, 0); ovl.is_chimeric.assign(N, 0); ovl.cont_parent.assign(N, {}); ovl.k_loc.assign(N, 2);
        ovl.hap_depth.assign(N, 16.f); ovl.tot_depth.assign(N, 32.f); ovl.compat_depth.assign(N, 16.f); ovl.med_kmer_occ.assign(N, 32.f);
        ovl.idx_med_occ = 32.0;
        trio.active = parents;
        trio.k = 31;
        eng = std::make_unique<carina::v10::detail::StringGraphEngine>(st, ovl, trio, 1);
        auto& e = *eng;
        e.med_read_bp = 10000; e.med_read_rle = 7500;
        e.M = n; e.V = 2 * n;
        e.read_from_dup_bridge.assign(N, 0);
        e.nc_trio1.assign(N, 0); e.nc_trio2.assign(N, 0);
        e.unitigs.resize(N);
        for (int i = 0; i < n; ++i) {
            e.global2local.push_back(i);
            e.local2global.push_back((uint32_t)i);
            auto& U = e.unitigs[(size_t)i];
            U.id = i; U.onodes = {2 * i}; U.est_bp = 10000; U.sum_read_bp = 10000;
            U.mean_compat = 16.f; U.mean_tot_depth = 32.f; U.mean_mocc = 32.f;
            U.copies = 1;
            U.copy_class = carina::v10::CopyClass::ONE_N;
        }
        e.alive_u.assign(N, 1); e.u_adj.assign(2 * N, {}); e.uf.init(N);
        e.pm = {16.0, 16.0, 32.0, true};
        e.flow_depth = 16.0; e.locus_depth = 32.0; e.join_bar = 9.0; e.mean_read_rle = 7500.0; e.hapmer_nats = 5.0;
    }
    ~HandMade() { st.close_mapping(); std::remove(path.c_str()); }
    void copies(int u, int x) {
        auto& U = eng->unitigs[(size_t)u];
        U.copies = x;
        U.mean_compat = 16.f * (float)x;
        U.copy_class = x == 2 ? carina::v10::CopyClass::TWO_N : carina::v10::CopyClass::REPEAT;
    }
    // Parental k-mers of a unitig, counted on its reads or on its spelled sequence.
    void parents(int u, int n1, int n2, bool on_sequence = false) {
        auto& U = eng->unitigs[(size_t)u];
        U.pre_trio1 = n1; U.pre_trio2 = n2;
        U.read_trio1 = n1 > n2; U.read_trio2 = n2 > n1;
        eng->nc_trio1[(size_t)u] = n1; eng->nc_trio2[(size_t)u] = n2;
        if (on_sequence) { U.seq_trio1 = n1; U.seq_trio2 = n2; U.has_seq_trio = true; eng->use_seq_trio = true; }
        eng->refresh_copy_and_trio(u);
    }
    int settle() { carina::v10::AssemblyOutput out; eng->settle_all_junctions(out); return (int)out.n_junctions_settled; }
};

// A deeply covered unitig that belongs to one parent is never written into the haplotype of the other one.
static bool test_one_parents_unitig_stays_in_its_haplotype() {
    double conflict = 0.0;
    auto settled = [&](bool on_sequence, int n1, int n2) {
        HandMade g("one_parent", 3, true); // H -> {paternal, maternal}
        g.copies(0, 2);
        g.parents(0, n1, n2, on_sequence); g.parents(1, 200, 0, on_sequence); g.parents(2, 0, 200, on_sequence);
        g.eng->add_u_edge(0, 2, 1500); g.eng->add_u_edge(0, 4, 1500);
        conflict = g.eng->parent_conflict(0, 2);
        return g.settle();
    };
    const int read = settled(false, 400, 0), seq = settled(true, 400, 0), shared = settled(true, 0, 0), fewer = settled(true, 40, 0);
    const bool ok = read == 0 && seq == 0 && shared == 1 && fewer == 0 && conflict > 9.0 && conflict < 34.0; // stronger than one join, weaker than a walk through it
    std::cout << "[one_parents_unitig_stays_in_its_haplotype] by reads " << read << ", by sequence " << seq << ", unmarked " << shared << ", fewer marks (" << conflict << " nats) " << fewer << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// Three walks: A (two of them) and B arrive, C (two) and D go on; A overlaps C and D, B overlaps C only. So one walk of A goes
// on as D and B goes on as C, without any guess. What is left are two places at one locus, where only the phase is open.
static bool test_counting_settles_a_crossing_of_three_walks() {
    auto contigs = [](double depth) {
        HandMade g("counted", 8, false); // 0 = A, 1 = B, 2 = C, 3 = D; 4, 5 lead to A; 6, 7 follow C
        auto& e = *g.eng;
        e.locus_depth = 48.0;
        g.copies(0, 2); g.copies(2, 2);
        for (auto& U : e.unitigs) U.mean_tot_depth = (float)depth;
        e.add_u_edge(8, 0, 3000); e.add_u_edge(10, 0, 3000);
        e.add_u_edge(0, 4, 3000); e.add_u_edge(0, 6, 3000); e.add_u_edge(2, 4, 3000);
        e.add_u_edge(4, 12, 3000); e.add_u_edge(4, 14, 3000);
        for (const auto& [a, b] : {std::pair<uint32_t, uint32_t>{4, 5}, {6, 7}, {1, 4}, {2, 3}, {1, 0}}) g.ovl.repulsive_pairs.push_back({std::min(a, b), std::max(a, b), -30.f, {}});
        g.settle();
        int n = 0;
        for (const auto& U : e.unitigs) n += U.alive;
        return n;
    };
    const int one_locus = contigs(32.0), many = contigs(200.0);
    const bool ok = one_locus == 3 && many > 3;
    std::cout << "[counting_settles_a_crossing_of_three_walks] contigs " << one_locus << ", in a repeat " << many << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// Two haplotypes meet over less than a read, and one of the four overlaps was not found. Which goes on as which is a guess of
// phase, but not one that needs the missing overlap: both walks would end there.
static bool test_guess_uses_the_overlaps_there_are() {
    auto contigs = [](int missing) {
        HandMade g("missing", 4, false); // {0, 1} -> {2, 3}
        auto& e = *g.eng;
        for (auto& U : e.unitigs) U.mean_tot_depth = 32.f;
        e.mean_read_rle = 1500.0; // each unitig is five reads long
        for (int i = 0; i < 2; ++i) for (int o = 0; o < 2; ++o) if (2 * i + o != missing) e.add_u_edge(2 * i, 4 + 2 * o, 3000);
        g.ovl.repulsive_pairs = {{0, 1, -30.f, {}}, {2, 3, -30.f, {}}};
        g.settle();
        int n = 0;
        for (const auto& U : e.unitigs) n += U.alive;
        return n;
    };
    int n[5];
    bool ok = true;
    for (int missing = 0; missing < 5; ++missing) { n[missing] = contigs(missing); ok = ok && n[missing] == 2; } // 4: none is missing
    std::cout << "[guess_uses_the_overlaps_there_are] contigs " << n[0] << " " << n[1] << " " << n[2] << " " << n[3] << ", none missing " << n[4] << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// {A, L} -> H -> {L reversed, B}: H folds back on L. No pairing makes a walk of it.
static bool test_palindrome_stays_open() {
    HandMade g("palindrome", 4, false); // 0 = A, 1 = H, 2 = L, 3 = B
    g.copies(1, 2);
    g.eng->add_u_edge(0, 2, 3000); g.eng->add_u_edge(4, 2, 3000);
    g.eng->add_u_edge(2, 5, 3000); g.eng->add_u_edge(2, 6, 3000);
    g.ovl.repulsive_pairs = {{0, 2, -30.f}, {2, 3, -30.f}};
    const int n = g.settle();
    std::cout << "[palindrome_stays_open] settled=" << n << (n == 0 ? " -> PASS" : " -> FAIL") << "\n";
    return n == 0;
}

// Four walks through one repeat are not taken for the two of a homozygous stretch.
static bool test_four_copy_repeat_is_not_bridged() {
    auto settled = [](int copies) {
        HandMade g("four_copies", 5, true); // {1, 2} -> 0 -> {3, 4}
        g.copies(0, copies);
        g.parents(1, 200, 0); g.parents(2, 0, 200); g.parents(3, 200, 0); g.parents(4, 0, 200);
        g.eng->add_u_edge(2, 0, 3000); g.eng->add_u_edge(4, 0, 3000); g.eng->add_u_edge(0, 6, 3000); g.eng->add_u_edge(0, 8, 3000);
        return g.settle();
    };
    const int two = settled(2), four = settled(4);
    const bool ok = two == 1 && four == 0;
    std::cout << "[four_copy_repeat_is_not_bridged] two copies " << two << ", four copies " << four << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// Parental k-mers are not outvoted by a stray contact, and a small stray coupling stays small after normalisation.
static bool test_parents_outweigh_a_stray_contact() {
    HandMade g("stray", 5, true); // {paternal 1, maternal 2} -> 0 -> {paternal 3, maternal 4}
    g.copies(0, 2);
    g.parents(1, 200, 0); g.parents(2, 0, 200); g.parents(3, 200, 0); g.parents(4, 0, 200);
    g.eng->add_u_edge(2, 0, 3000); g.eng->add_u_edge(4, 0, 3000); g.eng->add_u_edge(0, 6, 3000); g.eng->add_u_edge(0, 8, 3000);
    g.eng->mapped_hic.push_back({1, 4, 1000.f, 50u});
    g.eng->couplings_dirty = true;
    const int n = g.settle();
    const auto& e = *g.eng;
    const bool joined = e.uf.find(1) == e.uf.find(3) && e.uf.find(2) == e.uf.find(4) && e.uf.find(1) != e.uf.find(2);
    std::vector<carina::v10::CouplingTable::Entry> c = {{0, 1, -500.0}, {0, 3, -30.0}, {3, 4, -2000.0}};
    carina::v10::normalize_couplings_symmetric(c, 5, 64.0);
    const double sister = std::abs(c[0].weight), stray = std::abs(c[1].weight);
    const bool ok = n == 1 && joined && sister > 10.0 * stray;
    std::cout << "[parents_outweigh_a_stray_contact] settled=" << n << " joined=" << joined << " sister=" << sister << " stray=" << stray << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// {0, 1} overlap both {2, 3} and no unitig lies between: only a read that spans the crossing says who continues where.
static bool test_long_reads_settle_a_crossing_without_a_hub() {
    auto settled = [](std::vector<carina::v10::detail::RemappedBridgeVote> votes) {
        HandMade g("crossing", 4, false);
        for (int32_t a : {0, 2}) for (int32_t b : {4, 6}) g.eng->add_u_edge(a, b, 3000);
        g.eng->mapped_ul = std::move(votes);
        g.eng->couplings_dirty = true;
        const int n = g.settle();
        auto& uf = g.eng->uf;
        return std::make_pair(n, uf.find(0) == uf.find(3) && uf.find(1) == uf.find(2) && uf.find(0) != uf.find(1));
    };
    const auto none = settled({}), one = settled({{-1, 0, 6, 100.0}}), reversed = settled({{-1, 5, 3, 100.0}}), split = settled({{-1, 0, 6, 100.0}, {-1, 0, 4, 100.0}});
    const bool ok = none.first == 0 && one.first == 1 && one.second && reversed.first == 1 && reversed.second && split.first == 0;
    std::cout << "[long_reads_settle_a_crossing_without_a_hub] without " << none.first << ", one way " << one.first << one.second << ", other strand " << reversed.first << reversed.second << ", both ways " << split.first << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// Opposite votes of ultra-long reads on one pair cancel before the couplings are normalised.
static bool test_opposite_votes_cancel() {
    HandMade g("cancel", 3, false);
    auto& e = *g.eng;
    e.mapped_ul = {{0, 0, 2, 1000.0}, {0, 0, 4, 1000.0}, {0, 0, 4, -1000.0}, {0, 2, 4, 1000.0}, {0, 2, 4, -1000.0}};
    e.rebuild_couplings();
    e.propagate_phase({0, 1, 2});
    const double w01 = e.j_total.query(0, 1), w02 = e.j_total.query(0, 2);
    const bool ok = std::abs(w01 - 64.0) < 1e-3 && std::abs(w02) < 1e-6;
    std::cout << "[opposite_votes_cancel] w01=" << w01 << " w02=" << w02 << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

// Without parents, contradicting unitigs get opposite phases and a Hi-C contact links two pairs of them.
static bool test_phase_without_parents() {
    HandMade g("no_parents", 4, false);
    auto& e = *g.eng;
    g.ovl.repulsive_pairs = {{0, 1, -30.f}, {2, 3, -30.f}};
    e.init_couplings_dirty = true;
    e.mapped_hic.push_back({0, 2, 40.f, 5u});
    e.rebuild_couplings();
    e.propagate_phase({0, 1, 2, 3});
    const double b0 = e.unitigs[0].bp_belief, b1 = e.unitigs[1].bp_belief, b2 = e.unitigs[2].bp_belief, b3 = e.unitigs[3].bp_belief;
    const bool ok = std::abs(b0) > 1.0 && std::abs(b1) > 1.0 && b0 * b1 < 0.0 && b0 * b2 > 0.0 && b2 * b3 < 0.0;
    std::cout << "[phase_without_parents] " << b0 << " " << b1 << " " << b2 << " " << b3 << (ok ? " -> PASS" : " -> FAIL") << "\n";
    return ok;
}

static void add_e(carina::v10::OvlGraph& ovl, uint32_t u, uint32_t v,
                  int32_t ub, int32_t ue, int32_t vb, int32_t ve, uint16_t fl, float j = 0.0f) {
    carina::v10::OvlEdge e;
    e.u = u; e.v = v; e.u_beg = ub; e.u_end = ue; e.v_beg = vb; e.v_end = ve;
    e.flags = fl; e.score = ue - ub; e.j_llr = j;
    ovl.dovetails.push_back(e);
}

// Unbiased second-moment Hi-C null calibration and global diploid orientation phasing.
// Verifies (1) real cis Hi-C recovers 100% pure haplotypes across separated arms with 1t==2t,
// R1<->R2 swap, pair-order shuffle, and allrc invariance; (2) shuffled-mate Hi-C null sets
// e_hic == 0.5 and performs 0 flips (bit-identical to input); (3) haploid input performs 0 flips.
static bool test_hic_global_phasing_and_null() {
    std::mt19937_64 rng(20261223ULL);
    auto rseq = [&](size_t len) {
        static const char B[4] = {'A', 'C', 'G', 'T'};
        std::string s(len, 'A');
        for (size_t i = 0; i < len; ++i) s[i] = B[rng() & 3ULL];
        return s;
    };
    auto mutate_snps = [&](const std::string& src, size_t step) {
        std::string out = src;
        for (size_t i = step / 2; i < out.size(); i += step) {
            out[i] = (out[i] == 'A') ? 'C' : (out[i] == 'C' ? 'G' : (out[i] == 'G' ? 'T' : 'A'));
        }
        return out;
    };

    // Build 4 separated diploid blocks (each 20 kb, 1% SNP het) on one chromosome:
    // Blocks 0, 2 start in (PAT, MAT); blocks 1, 3 start SWAPPED in (MAT, PAT) -> 50% initial Hamming error!
    std::vector<std::string> pat(4), mat(4);
    for (int b = 0; b < 4; ++b) {
        pat[b] = rseq(20000);
        mat[b] = mutate_snps(pat[b], 100);
    }
    const std::string hom_ctg = rseq(15000); // shared dosage==2 homozygous contig

    auto make_contigs = [&](bool do_rc) {
        std::vector<carina::v10::ContigRecord> h1, h2;
        auto add = [&](std::vector<carina::v10::ContigRecord>& dst, const std::string& nm, const std::string& sq, int dos) {
            carina::v10::ContigRecord c;
            c.name = nm;
            c.seq = do_rc ? carina::revcomp(sq) : sq;
            c.dosage = dos;
            c.mean_depth = (dos == 2) ? 40.0f : 20.0f;
            dst.push_back(std::move(c));
        };
        add(h1, "h1_hom", hom_ctg, 2);
        add(h2, "h2_hom", hom_ctg, 2);
        for (int b = 0; b < 4; ++b) {
            bool swapped = (b == 1 || b == 3);
            add(h1, "h1_b" + std::to_string(b), swapped ? mat[b] : pat[b], 1);
            add(h2, "h2_b" + std::to_string(b), swapped ? pat[b] : mat[b], 1);
        }
        return std::make_pair(std::move(h1), std::move(h2));
    };

    // Generate 1,200 paired 150 bp cis Hi-C reads linking (pat[i], pat[j]) and (mat[i], mat[j]) + 5% trans noise
    struct Pair { std::string r1, r2; };
    std::vector<Pair> real_pairs;
    for (int p = 0; p < 1200; ++p) {
        int b1 = (int)(rng() % 4u);
        int b2 = (int)(rng() % 4u);
        if (b1 == b2) b2 = (b1 + 1) % 4;
        bool is_mat = (rng() & 1ULL) != 0ULL;
        bool is_trans = (rng() % 20u) == 0u; // 5% trans noise
        const std::string& s1 = is_mat ? mat[b1] : pat[b1];
        const std::string& s2 = (is_mat ^ is_trans) ? mat[b2] : pat[b2];
        size_t o1 = (size_t)(rng() % (s1.size() - 150u));
        size_t o2 = (size_t)(rng() % (s2.size() - 150u));
        real_pairs.push_back({s1.substr(o1, 150u), s2.substr(o2, 150u)});
    }

    // Build shuffled-mate null (same R1, uniformly permuted R2)
    std::vector<Pair> null_pairs = real_pairs;
    std::vector<std::string> r2_pool;
    for (const auto& pr : null_pairs) r2_pool.push_back(pr.r2);
    std::shuffle(r2_pool.begin(), r2_pool.end(), rng);
    for (size_t i = 0; i < null_pairs.size(); ++i) null_pairs[i].r2 = r2_pool[i];

    auto write_fq = [&](const std::string& p1, const std::string& p2, const std::vector<Pair>& ps, bool swap_m, bool rc_m) {
        std::ofstream f1(p1), f2(p2);
        std::string q(150, 'I');
        for (size_t i = 0; i < ps.size(); ++i) {
            std::string a = swap_m ? ps[i].r2 : ps[i].r1;
            std::string b = swap_m ? ps[i].r1 : ps[i].r2;
            if (rc_m) { a = carina::revcomp(a); b = carina::revcomp(b); }
            f1 << "@p" << i << "/1\n" << a << "\n+\n" << q << "\n";
            f2 << "@p" << i << "/2\n" << b << "\n+\n" << q << "\n";
        }
    };

    const std::string td = test_tmp_dir();
    const std::string f_r1 = td + "/hic_real_1.fq", f_r2 = td + "/hic_real_2.fq";
    const std::string f_sw1 = td + "/hic_swap_1.fq", f_sw2 = td + "/hic_swap_2.fq";
    const std::string f_rc1 = td + "/hic_rc_1.fq", f_rc2 = td + "/hic_rc_2.fq";
    const std::string f_nu1 = td + "/hic_null_1.fq", f_nu2 = td + "/hic_null_2.fq";
    write_fq(f_r1, f_r2, real_pairs, false, false);
    std::vector<Pair> shuf_pairs = real_pairs;
    std::shuffle(shuf_pairs.begin(), shuf_pairs.end(), rng);
    write_fq(f_sw1, f_sw2, shuf_pairs, true, false);
    write_fq(f_rc1, f_rc2, real_pairs, false, true);
    write_fq(f_nu1, f_nu2, null_pairs, false, false);

    auto canon_set = [&](const std::vector<carina::v10::ContigRecord>& v) {
        std::vector<std::string> out;
        for (const auto& c : v) {
            if (c.dosage != 1) continue;
            std::string rc = carina::revcomp(c.seq);
            out.push_back((rc < c.seq) ? rc : c.seq);
        }
        std::sort(out.begin(), out.end());
        return out;
    };

    // Case 1: Real Hi-C (1t, 2t, swap+shuffle, allrc) -> all 4 PAT blocks in one hap, all 4 MAT in the other!
    auto [h1_a, h2_a] = make_contigs(false);
    carina::v10::HicGlobalPhaseStats st_a;
    bool ok_a = carina::v10::phase_haplotypes_with_hic({f_r1}, {f_r2}, h1_a, h2_a, 1, &st_a);

    auto [h1_2t, h2_2t] = make_contigs(false);
    carina::v10::HicGlobalPhaseStats st_2t;
    bool ok_2t = carina::v10::phase_haplotypes_with_hic({f_r1}, {f_r2}, h1_2t, h2_2t, 2, &st_2t);

    auto [h1_sw, h2_sw] = make_contigs(false);
    carina::v10::HicGlobalPhaseStats st_sw;
    bool ok_sw = carina::v10::phase_haplotypes_with_hic({f_sw1}, {f_sw2}, h1_sw, h2_sw, 2, &st_sw);

    auto [h1_rc, h2_rc] = make_contigs(true);
    carina::v10::HicGlobalPhaseStats st_rc;
    bool ok_rc = carina::v10::phase_haplotypes_with_hic({f_rc1}, {f_rc2}, h1_rc, h2_rc, 2, &st_rc);

    std::vector<std::string> pat_can, mat_can;
    for (int b = 0; b < 4; ++b) {
        std::string rcp = carina::revcomp(pat[b]); pat_can.push_back((rcp < pat[b]) ? rcp : pat[b]);
        std::string rcm = carina::revcomp(mat[b]); mat_can.push_back((rcm < mat[b]) ? rcm : mat[b]);
    }
    std::sort(pat_can.begin(), pat_can.end());
    std::sort(mat_can.begin(), mat_can.end());

    auto s1a = canon_set(h1_a), s2a = canon_set(h2_a);
    bool pure = ((s1a == pat_can && s2a == mat_can) || (s1a == mat_can && s2a == pat_can));
    bool eq_2t = (canon_set(h1_2t) == s1a && canon_set(h2_2t) == s2a);
    bool eq_sw = (canon_set(h1_sw) == s1a && canon_set(h2_sw) == s2a);
    bool eq_rc = (canon_set(h1_rc) == s1a && canon_set(h2_rc) == s2a);

    // Case 2: Shuffled-mate Hi-C null -> e_hic == 0.5, signal_passed == false, 0 flips, 100% bit-identical!
    auto [h1_nu, h2_nu] = make_contigs(false);
    auto [h1_orig, h2_orig] = make_contigs(false);
    carina::v10::HicGlobalPhaseStats st_nu;
    bool ok_nu = carina::v10::phase_haplotypes_with_hic({f_nu1}, {f_nu2}, h1_nu, h2_nu, 2, &st_nu);
    bool null_clean = ok_nu && !st_nu.signal_passed && st_nu.e_hic_global == 0.5 && st_nu.n_contigs_flipped == 0u &&
                      h1_nu.size() == h1_orig.size() && h2_nu.size() == h2_orig.size();
    for (size_t i = 0; null_clean && i < h1_nu.size(); ++i) null_clean &= (h1_nu[i].seq == h1_orig[i].seq);
    for (size_t i = 0; null_clean && i < h2_nu.size(); ++i) null_clean &= (h2_nu[i].seq == h2_orig[i].seq);

    // Case 3: Haploid null (all dosage==2 shared contigs) -> 0 flips!
    std::vector<carina::v10::ContigRecord> hap_only1(1), hap_only2(1);
    hap_only1[0].name = "c1"; hap_only1[0].seq = hom_ctg; hap_only1[0].dosage = 2;
    hap_only2[0].name = "c1"; hap_only2[0].seq = hom_ctg; hap_only2[0].dosage = 2;
    carina::v10::HicGlobalPhaseStats st_hap;
    bool ok_hap = carina::v10::phase_haplotypes_with_hic({f_r1}, {f_r2}, hap_only1, hap_only2, 1, &st_hap);
    bool hap_clean = ok_hap && st_hap.n_1n_contigs == 0u && st_hap.n_contigs_flipped == 0u;

    // Case 4: Verify pre-unzip estimate_hic_trans_rate returns 0.5 on shuffled-mate, small-n (5/0), AND unequal-arm nulls!
    carina::v10::UnitigGraphView gview;
    for (int u = 0; u < 5; ++u) {
        carina::v10::UnitigView ur;
        ur.id = u;
        ur.copy_class = (u == 0) ? carina::v10::CopyClass::TWO_N : carina::v10::CopyClass::ONE_N;
        ur.seq = rseq(200);
        gview.unitigs.push_back(std::move(ur));
    }
    gview.links.push_back({2 * 1, 2 * 0, 50});
    gview.links.push_back({2 * 2, 2 * 0, 50});
    gview.links.push_back({2 * 0, 2 * 3, 50});
    gview.links.push_back({2 * 0, 2 * 4, 50});
    std::vector<carina::v10::UnitigPairVote> null_votes = {
        {1, 3, 0.0f, 1u}, {2, 4, 0.0f, 1u}, {1, 4, 0.0f, 1u}, {2, 3, 0.0f, 0u}
    };
    std::vector<carina::v10::UnitigPairVote> skew5_votes = { {1, 3, 0.0f, 5u} }; // single 5/0 bridge -> Laurent-Massart rejects!
    // Unequal 2:1 marginal arms (p1=2/3, p3=2/3 -> expected c13=400, c14=200, c23=200, c24=100 under independent null!)
    std::vector<carina::v10::UnitigPairVote> uneq_null_votes = {
        {1, 3, 0.0f, 400u}, {1, 4, 0.0f, 200u}, {2, 3, 0.0f, 200u}, {2, 4, 0.0f, 100u}
    };
    double e_null = carina::v10::hook_detail::estimate_hic_trans_rate(gview, null_votes);
    double e_skew5 = carina::v10::hook_detail::estimate_hic_trans_rate(gview, skew5_votes);
    double e_uneq_null = carina::v10::hook_detail::estimate_hic_trans_rate(gview, uneq_null_votes);
    std::vector<carina::v10::UnitigPairVote> real_votes = {
        {1, 3, 0.0f, 40u}, {2, 4, 0.0f, 40u}, {1, 4, 0.0f, 2u}, {2, 3, 0.0f, 2u}
    };
    double e_real = carina::v10::hook_detail::estimate_hic_trans_rate(gview, real_votes);
    bool est_ok = (e_null == 0.5) && (e_skew5 == 0.5) && (e_uneq_null == 0.5) && (e_real > 0.01 && e_real < 0.10);

    // Case 5: Antisymmetric signed BP Hi-C coupling check under heavy trans background (cis=40, trans=30):
    // Verify StringGraphEngine with pre_hook Hi-C emits strictly balanced 2-haplotype output (h1_bp == h2_bp)
    // rather than collapsing both sisters onto one haplotype via unsigned ferromagnetic pull!
    bool bp_bal_ok = true;
    {
        carina_ext::PackedReadStore st;
        // Build 2 diploid bubbles separated by a 2n homozygous bridge: (A1,A2) -> H -> (B1,B2), 18 reads total
        // Each unitig has 3 reads (6 kb, 1 kb exact overlap -> 16 kb per arm); H has 6 reads (2n depth).
        auto mk_chain = [&](const std::string& base) {
            std::vector<std::string> rds(5);
            for (int k = 0; k < 5; ++k) rds[k] = base.substr((size_t)k * 5000u, 6000u);
            return rds;
        };
        std::string s_a1 = rseq(26000), s_a2 = mutate_snps(s_a1, 80);
        std::string s_h  = rseq(26000);
        std::string s_b1 = rseq(26000), s_b2 = mutate_snps(s_b1, 80);
        s_h.replace(0, 1000, s_a1.substr(25000, 1000));
        s_a2.replace(25000, 1000, s_a1.substr(25000, 1000));
        s_b1.replace(0, 1000, s_h.substr(25000, 1000));
        s_b2.replace(0, 1000, s_h.substr(25000, 1000));
        std::vector<std::string> all_r;
        for (const auto& s : mk_chain(s_a1)) all_r.push_back(s); // 0..4 = A1
        for (const auto& s : mk_chain(s_a2)) all_r.push_back(s); // 5..9 = A2
        for (const auto& s : mk_chain(s_h))  all_r.push_back(s); // 10..14 = H
        for (const auto& s : mk_chain(s_b1)) all_r.push_back(s); // 15..19 = B1
        for (const auto& s : mk_chain(s_b2)) all_r.push_back(s); // 20..24 = B2
        const int NR = (int)all_r.size();
        if (!build_store(td + "/hic_bal.2b", all_r, st)) return false;
        carina::v10::OvlGraph ovl;
        ovl.n_reads = (uint32_t)NR;
        ovl.is_contained.assign((size_t)NR, 0u);
        ovl.is_chimeric.assign((size_t)NR, 0u);
        ovl.cont_parent.assign((size_t)NR, {});
        ovl.tot_depth.assign((size_t)NR, 40.0f);
        ovl.compat_depth.assign((size_t)NR, 20.0f);
        ovl.hap_depth.assign((size_t)NR, 20.0f);
        ovl.med_kmer_occ.assign((size_t)NR, 40.0f);
        ovl.idx_med_occ = 40.0;
        ovl.k_loc.assign((size_t)NR, 2u);
        for (int r = 10; r <= 14; ++r) { ovl.compat_depth[r] = 40.0f; ovl.hap_depth[r] = 40.0f; ovl.k_loc[r] = 1u; }
        auto add_e = [&](int u, int v) {
            int32_t lu = (int32_t)st.meta[(size_t)u].rle_len, lv = (int32_t)st.meta[(size_t)v].rle_len;
            int32_t ov = std::min(lu, lv) / 6;
            ::add_e(ovl, (uint32_t)u, (uint32_t)v, lu - ov, lu, 0, ov, 2u);
        };
        for (int k = 0; k < 4; ++k) { add_e(k, k + 1); add_e(5 + k, 6 + k); add_e(10 + k, 11 + k); add_e(15 + k, 16 + k); add_e(20 + k, 21 + k); }
        add_e(4, 10); add_e(9, 10); add_e(14, 15); add_e(14, 20);
        // Modest local repulsion (-2.0) vs strong unsigned Hi-C trans noise (cis=200, trans=190):
        // Without signed centring, the +390 ferromagnetic field overpowers -2.0 and collapses both
        // haplotypes onto one side (h1=2, h2=0 or h1=0, h2=2).
        // On marginal-centred antisymmetric BP, the ferromagnetic field is IDENTICALLY ZERO -> h1=1, h2=1!
        ovl.repulsive_pairs.push_back({0u, 5u, -2.0f});
        ovl.repulsive_pairs.push_back({15u, 20u, -2.0f});
        std::vector<std::string> seen_segments;
        carina::v10::PhaseHook hook = [&](const carina::v10::UnitigGraphView& view, carina::v10::PhaseEvidence& ev) {
            for (const auto& u : view.unitigs) seen_segments.push_back(u.seq);
            std::vector<int32_t> one_ids;
            for (const auto& ur : view.unitigs) if (ur.copy_class == carina::v10::CopyClass::ONE_N) one_ids.push_back(ur.id);
            if (one_ids.size() == 4u) {
                ev.hic_contacts.push_back({one_ids[0], one_ids[2], 200.0f, 200u});
                ev.hic_contacts.push_back({one_ids[1], one_ids[3], 200.0f, 200u});
                ev.hic_contacts.push_back({one_ids[0], one_ids[3], 190.0f, 190u});
                ev.hic_contacts.push_back({one_ids[1], one_ids[2], 190.0f, 190u});
                ev.n_hic_pairs_mapped = 780u;
            }
        };
        carina_ext::TrioYakFilter tf;
        auto ao = carina::v10::assemble_string_graph(st, ovl, tf, 1, nullptr, hook);
        // The const observer, serialized graph and unobserved graph must
        // contain the same complete segment strings in the same order.
        auto plain = carina::v10::assemble_string_graph(st, ovl, tf, 4);
        if (seen_segments.empty() || seen_segments.size() != ao.gfa_segs.size() ||
            seen_segments.size() != plain.gfa_segs.size())
            throw std::runtime_error("Graph segment count changed during observation");
        for (size_t i = 0; i < seen_segments.size(); ++i) {
            if (seen_segments[i].empty() || seen_segments[i] != ao.gfa_segs[i].seq ||
                seen_segments[i] != plain.gfa_segs[i].seq)
                throw std::runtime_error("Graph segment lost during observation");
        }
        std::cerr << "  [Case5] all=" << ao.all_contigs.size()
                  << " h1=" << ao.hap1_contigs.size() << " h2=" << ao.hap2_contigs.size()
                  << " junctions=" << ao.n_junctions_settled << "\n";
        bp_bal_ok = (ao.hap1_contigs.size() == 1u && ao.hap2_contigs.size() == 1u &&
                     std::abs((long long)ao.hap1_contigs[0].seq.size() - (long long)ao.hap2_contigs[0].seq.size()) <= 500);
    }

    // Case 6: Multi-seed unequal-allele (20 kb vs 10 kb) shuffled-mate null (10 seeds -> MUST be 0/10 passes & 0/10 flips!)
    //         AND 4:1 unequal-allele (20 kb vs 5 kb) real cis Hi-C phasing -> MUST recover 100% pure haplotypes!
    bool uneq_null_ok = true, uneq_real_ok = true;
    {
        std::vector<std::string> upat(4), umat(4);
        for (int b = 0; b < 4; ++b) {
            upat[b] = rseq(20000);
            umat[b] = mutate_snps(upat[b].substr(0, 10000), 80); // 2:1 unequal allele lengths!
        }
        std::vector<Pair> u_real;
        for (int p = 0; p < 4000; ++p) {
            int b1 = (int)(rng() % 4u), b2 = (int)(rng() % 4u);
            if (b1 == b2) b2 = (b1 + 1) % 4;
            bool is_mat = (rng() % 3u) == 0u; // 2:1 read sampling proportional to allele length!
            bool is_trans = (rng() % 5u) == 0u; // 20% trans noise
            const std::string& s1 = is_mat ? umat[b1] : upat[b1];
            const std::string& s2 = (is_mat ^ is_trans) ? umat[b2] : upat[b2];
            size_t o1 = (size_t)(rng() % (s1.size() - 150u));
            size_t o2 = (size_t)(rng() % (s2.size() - 150u));
            u_real.push_back({s1.substr(o1, 150u), s2.substr(o2, 150u)});
        }
        auto mk_uneq = [&]() {
            std::vector<carina::v10::ContigRecord> h1, h2;
            for (int b = 0; b < 4; ++b) {
                bool sw = (b == 1 || b == 3);
                carina::v10::ContigRecord c1, c2;
                c1.name = "u1_" + std::to_string(b); c1.seq = sw ? umat[b] : upat[b]; c1.dosage = 1;
                c2.name = "u2_" + std::to_string(b); c2.seq = sw ? upat[b] : umat[b]; c2.dosage = 1;
                h1.push_back(std::move(c1)); h2.push_back(std::move(c2));
            }
            return std::make_pair(std::move(h1), std::move(h2));
        };
        int n_false_pass = 0;
        for (int sd = 0; sd < 10; ++sd) {
            std::mt19937_64 pr(77700ULL + (uint64_t)sd);
            std::vector<Pair> un = u_real;
            std::vector<std::string> r2p;
            for (const auto& prx : un) r2p.push_back(prx.r2);
            std::shuffle(r2p.begin(), r2p.end(), pr);
            for (size_t i = 0; i < un.size(); ++i) un[i].r2 = r2p[i];
            std::string p1 = td + "/hic_un1.fq", p2 = td + "/hic_un2.fq";
            write_fq(p1, p2, un, false, false);
            auto [uh1, uh2] = mk_uneq();
            carina::v10::HicGlobalPhaseStats ust;
            if (!carina::v10::phase_haplotypes_with_hic({p1}, {p2}, uh1, uh2, 2, &ust)) uneq_null_ok = false;
            if (ust.signal_passed || ust.n_contigs_flipped != 0u || ust.e_hic_global != 0.5) ++n_false_pass;
        }
        uneq_null_ok &= (n_false_pass == 0);
        // Real unequal signal must phase 100% cleanly!
        std::string ur1 = td + "/hic_ur1.fq", ur2 = td + "/hic_ur2.fq";
        write_fq(ur1, ur2, u_real, false, false);
        auto [rh1, rh2] = mk_uneq();
        carina::v10::HicGlobalPhaseStats rst;
        bool rok = carina::v10::phase_haplotypes_with_hic({ur1}, {ur2}, rh1, rh2, 2, &rst);
        std::vector<std::string> up_c, um_c;
        for (int b = 0; b < 4; ++b) {
            std::string rp = carina::revcomp(upat[b]); up_c.push_back((rp < upat[b]) ? rp : upat[b]);
            std::string rm = carina::revcomp(umat[b]); um_c.push_back((rm < umat[b]) ? rm : umat[b]);
        }
        std::sort(up_c.begin(), up_c.end()); std::sort(um_c.begin(), um_c.end());
        auto s1r = canon_set(rh1), s2r = canon_set(rh2);
        uneq_real_ok = rok && rst.signal_passed && ((s1r == up_c && s2r == um_c) || (s1r == um_c && s2r == up_c));
        std::cerr << "  [Case6_unequal] false_pass=" << n_false_pass << "/10 uneq_real_ok=" << uneq_real_ok
                  << " (e_real=" << rst.e_hic_global << " z=" << rst.z_score << ")\n";
    }

    // Case 7: Disconnected 2-chromosome test (chrA real cis Hi-C, chrB pure shuffled-mate noise):
    // Per-component Laurent-Massart gate MUST phase chrA (comps == 1) while leaving chrB strictly untouched (0 flips)!
    bool disconn_ok = true;
    {
        std::vector<carina::v10::ContigRecord> dh1, dh2, b_orig1, b_orig2;
        std::vector<std::string> bp2(4), bm2(4);
        for (int b = 0; b < 4; ++b) { bp2[b] = rseq(20000); bm2[b] = mutate_snps(bp2[b], 100); }
        // chrA = pat/mat blocks 0..3 (blocks 1,3 swapped); chrB = bp2/bm2 blocks 0..3 (blocks 1,3 swapped)
        for (int b = 0; b < 4; ++b) {
            bool sw = (b == 1 || b == 3);
            carina::v10::ContigRecord a1, a2, b1, b2;
            a1.name = "a1_" + std::to_string(b); a1.seq = sw ? mat[b] : pat[b]; a1.dosage = 1;
            a2.name = "a2_" + std::to_string(b); a2.seq = sw ? pat[b] : mat[b]; a2.dosage = 1;
            b1.name = "b1_" + std::to_string(b); b1.seq = sw ? bm2[b] : bp2[b]; b1.dosage = 1;
            b2.name = "b2_" + std::to_string(b); b2.seq = sw ? bp2[b] : bm2[b]; b2.dosage = 1;
            dh1.push_back(a1); dh2.push_back(a2);
            dh1.push_back(b1); dh2.push_back(b2);
            b_orig1.push_back(b1); b_orig2.push_back(b2);
        }
        std::vector<Pair> mix_p = real_pairs; // chrA real cis
        // chrB pure random shuffled-mate noise (50% cis / 50% trans)
        for (int p = 0; p < 800; ++p) {
            int i1 = (int)(rng() % 4u), i2 = (int)(rng() % 4u);
            if (i1 == i2) i2 = (i1 + 1) % 4;
            const std::string& s1 = (rng() & 1ULL) ? bm2[i1] : bp2[i1];
            const std::string& s2 = (rng() & 1ULL) ? bm2[i2] : bp2[i2];
            size_t o1 = (size_t)(rng() % (s1.size() - 150u)), o2 = (size_t)(rng() % (s2.size() - 150u));
            mix_p.push_back({s1.substr(o1, 150u), s2.substr(o2, 150u)});
        }
        std::string m1 = td + "/hic_mix1.fq", m2 = td + "/hic_mix2.fq";
        write_fq(m1, m2, mix_p, false, false);
        carina::v10::HicGlobalPhaseStats dst;
        bool dok = carina::v10::phase_haplotypes_with_hic({m1}, {m2}, dh1, dh2, 2, &dst);
        // Exactly 1 component phased (chrA), exactly 4 contigs flipped (chrA blocks 1,3), chrB untouched!
        auto has_seq = [](const std::vector<carina::v10::ContigRecord>& v, const std::string& s) {
            for (const auto& c : v) if (c.seq == s) return true;
            return false;
        };
        bool chrb_untouched = true;
        for (int b = 0; b < 4; ++b) {
            chrb_untouched &= has_seq(dh1, b_orig1[(size_t)b].seq) && has_seq(dh2, b_orig2[(size_t)b].seq);
        }
        disconn_ok = dok && dst.signal_passed && dst.n_components_phased == 1u &&
                     dst.n_contigs_flipped == 4u && chrb_untouched;
        std::cerr << "  [Case7_disconn] comps=" << dst.n_components_phased
                  << " flipped=" << dst.n_contigs_flipped << " chrb_untouched=" << chrb_untouched << "\n";
    }

    // Case 8 (H1): Direct Hi-C bridge centring under 4:1 opposite-order unequal arm mass around a 2n bridge.
    bool bridge_center_ok = true;
    {
        carina_ext::PackedReadStore st;
        auto mk_chain = [&](const std::string& base) {
            std::vector<std::string> rds(5);
            for (int k = 0; k < 5; ++k) rds[k] = base.substr((size_t)k * 5000u, 6000u);
            return rds;
        };
        std::string s_a1 = rseq(26000), s_a2 = mutate_snps(s_a1, 80);
        std::string s_h  = rseq(26000);
        std::string s_b1 = rseq(26000), s_b2 = mutate_snps(s_b1, 80);
        s_h.replace(0, 1000, s_a1.substr(25000, 1000));
        s_a2.replace(25000, 1000, s_a1.substr(25000, 1000));
        s_b1.replace(0, 1000, s_h.substr(25000, 1000));
        s_b2.replace(0, 1000, s_h.substr(25000, 1000));
        std::vector<std::string> all_r;
        for (const auto& s : mk_chain(s_a1)) all_r.push_back(s);
        for (const auto& s : mk_chain(s_a2)) all_r.push_back(s);
        for (const auto& s : mk_chain(s_h))  all_r.push_back(s);
        for (const auto& s : mk_chain(s_b1)) all_r.push_back(s);
        for (const auto& s : mk_chain(s_b2)) all_r.push_back(s);
        std::string s_e1 = rseq(26000), s_e2 = mutate_snps(s_e1, 80);
        for (const auto& s : mk_chain(s_e1)) all_r.push_back(s);
        for (const auto& s : mk_chain(s_e2)) all_r.push_back(s);
        const int NR = (int)all_r.size();
        if (!build_store(td + "/hic_bridge.2b", all_r, st)) return false;
        carina::v10::OvlGraph ovl;
        ovl.n_reads = (uint32_t)NR;
        ovl.is_contained.assign((size_t)NR, 0u);
        ovl.is_chimeric.assign((size_t)NR, 0u);
        ovl.cont_parent.assign((size_t)NR, {});
        ovl.tot_depth.assign((size_t)NR, 40.0f);
        ovl.compat_depth.assign((size_t)NR, 20.0f);
        ovl.hap_depth.assign((size_t)NR, 20.0f);
        ovl.med_kmer_occ.assign((size_t)NR, 40.0f);
        ovl.idx_med_occ = 40.0;
        ovl.k_loc.assign((size_t)NR, 2u);
        for (int r = 10; r <= 14; ++r) { ovl.compat_depth[r] = 40.0f; ovl.hap_depth[r] = 40.0f; ovl.k_loc[r] = 1u; }
        auto add_d = [&](int u, int v) {
            int32_t lu = (int32_t)st.meta[(size_t)u].rle_len, lv = (int32_t)st.meta[(size_t)v].rle_len;
            int32_t ov = std::min(lu, lv) / 6;
            ::add_e(ovl, (uint32_t)u, (uint32_t)v, lu - ov, lu, 0, ov, 2u);
        };
        for (int k = 0; k < 4; ++k) {
            add_d(k, k + 1); add_d(5 + k, 6 + k); add_d(10 + k, 11 + k);
            add_d(15 + k, 16 + k); add_d(20 + k, 21 + k);
            add_d(25 + k, 26 + k); add_d(30 + k, 31 + k);
        }
        add_d(4, 10); add_d(9, 10); add_d(14, 15); add_d(14, 20);
        for (int a = 0; a < 5; ++a) for (int b = 5; b < 10; ++b) ovl.repulsive_pairs.push_back({(uint32_t)a, (uint32_t)b, -50.0f});
        for (int a = 15; a < 20; ++a) for (int b = 20; b < 25; ++b) ovl.repulsive_pairs.push_back({(uint32_t)a, (uint32_t)b, -50.0f});
        for (int a = 25; a < 30; ++a) for (int b = 30; b < 35; ++b) ovl.repulsive_pairs.push_back({(uint32_t)a, (uint32_t)b, -50.0f});
        carina::v10::PhaseHook hook = [&](const carina::v10::UnitigGraphView& view, carina::v10::PhaseEvidence& ev) {
            int32_t u_a1=-1, u_a2=-1, u_b1=-1, u_b2=-1, u_e1=-1, u_e2=-1;
            for (const auto& ur : view.unitigs) {
                if (ur.read_ids.empty()) continue;
                uint32_t r0 = ur.read_ids[0];
                if (r0 <= 4) u_a1 = ur.id; else if (r0 <= 9) u_a2 = ur.id;
                else if (r0 >= 15 && r0 <= 19) u_b1 = ur.id; else if (r0 >= 20 && r0 <= 24) u_b2 = ur.id;
                else if (r0 >= 25 && r0 <= 29) u_e1 = ur.id; else if (r0 >= 30 && r0 <= 34) u_e2 = ur.id;
            }
            if (u_a1 >= 0 && u_a2 >= 0 && u_b1 >= 0 && u_b2 >= 0 && u_e1 >= 0 && u_e2 >= 0) {
                ev.hic_contacts.push_back({u_a1, u_b1, 256.0f, 256u});
                ev.hic_contacts.push_back({u_a2, u_b2, 256.0f, 256u});
                ev.hic_contacts.push_back({u_a1, u_b2, 576.0f, 576u});
                ev.hic_contacts.push_back({u_a2, u_b1,  36.0f,  36u});
                ev.hic_contacts.push_back({u_a1, u_e1, 4000.0f, 4000u});
                ev.hic_contacts.push_back({u_a1, u_e2, 4000.0f, 4000u});
                ev.hic_contacts.push_back({u_a2, u_e1, 1000.0f, 1000u});
                ev.hic_contacts.push_back({u_a2, u_e2, 1000.0f, 1000u});
                ev.hic_contacts.push_back({u_b1, u_e1, 1000.0f, 1000u});
                ev.hic_contacts.push_back({u_b1, u_e2, 1000.0f, 1000u});
                ev.hic_contacts.push_back({u_b2, u_e1, 4000.0f, 4000u});
                ev.hic_contacts.push_back({u_b2, u_e2, 4000.0f, 4000u});
                ev.n_hic_pairs_mapped = 21124u;
            }
        };
        carina_ext::TrioYakFilter tf;
        auto ao = carina::v10::assemble_string_graph(st, ovl, tf, 1, nullptr, hook);
        bool cis_joined_a = false, cis_joined_b = false;
        for (const auto& lay : ao.all_layouts) {
            bool h0 = false, h5 = false, h15 = false, h20 = false;
            for (const auto& rp : lay.reads) {
                if (rp.rid == 0u) h0 = true;
                if (rp.rid == 5u) h5 = true;
                if (rp.rid == 15u) h15 = true;
                if (rp.rid == 20u) h20 = true;
            }
            if (h0 && h15 && !h20) cis_joined_a = true;
            if (h5 && h20 && !h15) cis_joined_b = true;
        }
        bridge_center_ok = (cis_joined_a && cis_joined_b && ao.all_contigs.size() == 4u);
        std::cerr << "  [Case8_H1_bridge_center] cis_a=" << cis_joined_a << " cis_b=" << cis_joined_b << " all=" << ao.all_contigs.size() << "\n";
    }

    // Case 9: Direct Hi-C centring inside resolve_bipartite_z_motifs (second centring site).
    bool z_motif_center_ok = true;
    {
        carina_ext::PackedReadStore st;
        auto mk_chain = [&](const std::string& base, int n_rds) {
            std::vector<std::string> rds((size_t)n_rds);
            for (int k = 0; k < n_rds; ++k) rds[(size_t)k] = base.substr((size_t)k * 5000u, 6000u);
            return rds;
        };
        std::string s_u = rseq(26000), s_z = mutate_snps(s_u, 80);
        std::string s_w = rseq(26000), s_v = mutate_snps(s_w, 80);
        std::string s_m = rseq(11000);
        std::string s_e1 = rseq(26000), s_e2 = mutate_snps(s_e1, 80);
        std::vector<std::string> all_r;
        for (const auto& s : mk_chain(s_u, 5)) all_r.push_back(s);
        for (const auto& s : mk_chain(s_z, 5)) all_r.push_back(s);
        for (const auto& s : mk_chain(s_w, 5)) all_r.push_back(s);
        for (const auto& s : mk_chain(s_v, 5)) all_r.push_back(s);
        for (const auto& s : mk_chain(s_m, 2)) all_r.push_back(s);
        for (const auto& s : mk_chain(s_e1, 5)) all_r.push_back(s);
        for (const auto& s : mk_chain(s_e2, 5)) all_r.push_back(s);
        const int NR = (int)all_r.size();
        if (!build_store(td + "/hic_zmotif.2b", all_r, st)) return false;
        carina::v10::OvlGraph ovl;
        ovl.n_reads = (uint32_t)NR;
        ovl.is_contained.assign((size_t)NR, 0u);
        ovl.is_chimeric.assign((size_t)NR, 0u);
        ovl.cont_parent.assign((size_t)NR, {});
        ovl.tot_depth.assign((size_t)NR, 40.0f);
        ovl.compat_depth.assign((size_t)NR, 20.0f);
        ovl.hap_depth.assign((size_t)NR, 20.0f);
        ovl.med_kmer_occ.assign((size_t)NR, 40.0f);
        ovl.idx_med_occ = 40.0;
        ovl.k_loc.assign((size_t)NR, 2u);
        auto add_d = [&](int a, int b, int ov_div = 5) {
            int32_t la = (int32_t)st.meta[(size_t)a].rle_len, lb = (int32_t)st.meta[(size_t)b].rle_len;
            int32_t ov = std::min(la, lb) / ov_div;
            ::add_e(ovl, (uint32_t)a, (uint32_t)b, la - ov, la, 0, ov, 2u);
        };
        for (int k = 0; k < 4; ++k) {
            add_d(k, k + 1); add_d(5 + k, 6 + k); add_d(10 + k, 11 + k);
            add_d(15 + k, 16 + k); add_d(22 + k, 23 + k); add_d(27 + k, 28 + k);
        }
        add_d(20, 21, 5);
        add_d(4, 10, 4);
        add_d(9, 15, 4);
        add_d(4, 20, 6);
        add_d(21, 15, 6);
        for (int a = 0; a < 5; ++a) for (int b = 5; b < 10; ++b) ovl.repulsive_pairs.push_back({(uint32_t)a, (uint32_t)b, -50.0f});
        for (int a = 22; a < 27; ++a) for (int b = 27; b < 32; ++b) ovl.repulsive_pairs.push_back({(uint32_t)a, (uint32_t)b, -50.0f});
        // Populate j_graph repulsion of diagonal mid m against trans anchors z (5..9) and w (10..14)
        // so chain_cis_raw(diag, u, v, z, w) = -j_graph(z,m) - j_graph(m,w) = +50 > 1e-3!
        // Put repulsive_pairs on diagonal mid m (l_diag_raw = +6.0) and moderate Hi-C contacts
        // so raw bridge_cis_delta = -6.25 (< l_diag_raw = +6.0) while centered = +19.0 (> l_diag_raw = +6.0)!
        // Give m a weak self-repulsion against z/w so l_diag_raw = +6.0 and keep E1/E2 balanced so BP stays
        // strictly unphased between (u,z) and (w,v) (trio_z == false, forcing line 2294 to decide!).
        ovl.repulsive_pairs.push_back({9u, 20u, -3.0f});
        ovl.repulsive_pairs.push_back({21u, 10u, -3.0f});
        carina::v10::PhaseHook hook = [&](const carina::v10::UnitigGraphView& view, carina::v10::PhaseEvidence& ev) {
            int32_t uu=-1, uz=-1, uw=-1, uv=-1, ue1=-1, ue2=-1;
            for (const auto& ur : view.unitigs) {
                if (ur.read_ids.empty()) continue;
                uint32_t r0 = ur.read_ids[0];
                if (r0 <= 4) uu = ur.id; else if (r0 <= 9) uz = ur.id;
                else if (r0 >= 10 && r0 <= 14) uw = ur.id; else if (r0 >= 15 && r0 <= 19) uv = ur.id;
                else if (r0 >= 22 && r0 <= 26) ue1 = ur.id; else if (r0 >= 27 && r0 <= 31) ue2 = ur.id;
            }
            if (uu >= 0 && uz >= 0 && uw >= 0 && uv >= 0 && ue1 >= 0 && ue2 >= 0) {
                ev.hic_contacts.push_back({uu, uw, 16.0f, 16u});
                ev.hic_contacts.push_back({uz, uv, 16.0f, 16u});
                ev.hic_contacts.push_back({uu, uv, 36.0f, 36u});
                ev.hic_contacts.push_back({uz, uw,  2.0f,  2u});
                ev.hic_contacts.push_back({uu, ue1, 400.0f, 400u});
                ev.hic_contacts.push_back({uu, ue2, 400.0f, 400u});
                ev.hic_contacts.push_back({uz, ue1, 100.0f, 100u});
                ev.hic_contacts.push_back({uz, ue2, 100.0f, 100u});
                ev.hic_contacts.push_back({uw, ue1, 100.0f, 100u});
                ev.hic_contacts.push_back({uw, ue2, 100.0f, 100u});
                ev.hic_contacts.push_back({uv, ue1, 400.0f, 400u});
                ev.hic_contacts.push_back({uv, ue2, 400.0f, 400u});
                ev.n_hic_pairs_mapped = 2070u;
            }
        };
        carina_ext::TrioYakFilter tf;
        auto ao = carina::v10::assemble_string_graph(st, ovl, tf, 1, nullptr, hook);
        bool cis_uw = false, cis_zv = false;
        for (const auto& lay : ao.all_layouts) {
            bool h0=false, h5=false, h10=false, h15=false;
            for (const auto& rp : lay.reads) {
                if (rp.rid == 0u) h0 = true; else if (rp.rid == 5u) h5 = true;
                else if (rp.rid == 10u) h10 = true; else if (rp.rid == 15u) h15 = true;
            }
            if (h0 && h10 && !h15) cis_uw = true;
            if (h5 && h15 && !h10) cis_zv = true;
        }
        z_motif_center_ok = (cis_uw && cis_zv && ao.all_contigs.size() <= 5u);
        std::cerr << "  [Case9_zmotif_center] cis_uw=" << cis_uw << " cis_zv=" << cis_zv << " all=" << ao.all_contigs.size() << "\n";
    }


    // Case 10: Exact Bernoulli 4th-cumulant null variance (+4*n*mu^2*(1-mu^2))
    // under small n (n=2) and large imbalance mu (~0.766): omitting +4*n*mu^2*(1-mu^2) shrinks the
    // Laurent-Massart variance term ~3.8x (lm_thr ~46.4 vs 78.1) and fires a false call (e_c4 < 0.5)
    // on this net-excess=+61.7 null!
    bool cumulant4_ok = true;
    {
        carina::v10::UnitigGraphView vv;
        constexpr int NB = 100;
        const int U_ANC = 4 * NB;
        const int H0 = U_ANC + 1;
        vv.unitigs.resize((size_t)(H0 + NB));
        for (int i = 0; i < H0 + NB; ++i) {
            vv.unitigs[(size_t)i].id = i;
            vv.unitigs[(size_t)i].copy_class = (i < U_ANC) ? carina::v10::CopyClass::ONE_N : carina::v10::CopyClass::TWO_N;
            vv.unitigs[(size_t)i].seq = "ACGT";
        }
        std::vector<carina::v10::UnitigPairVote> votes;
        votes.reserve((size_t)(5 * NB));
        for (int b = 0; b < NB; ++b) {
            int32_t u0 = 4 * b, u1 = 4 * b + 1, v0 = 4 * b + 2, v1 = 4 * b + 3, h = H0 + b;
            vv.links.push_back({2 * u0, 2 * h, 50});
            vv.links.push_back({2 * u1, 2 * h, 50});
            vv.links.push_back({2 * h, 2 * v0, 50});
            vv.links.push_back({2 * h, 2 * v1, 50});
            // Anchor contacts give pair_imb(u0,u1)=pair_imb(v0,v1)=(1500-100)/1600=0.875 -> mu=0.765625, v1=0.4138
            votes.push_back({u0, U_ANC, 0.0f, 1500u});
            votes.push_back({u1, U_ANC, 0.0f, 100u});
            votes.push_back({v0, U_ANC, 0.0f, 1500u});
            votes.push_back({v1, U_ANC, 0.0f, 100u});
            // 10 bridges with c_cross=2 (+116.4) + 90 with c_same=2 (-54.7) -> num_excess=+61.7 (46.4 < 61.7 < 78.1!)
            if (b < 10) votes.push_back({u0, v1, 0.0f, 2u});
            else        votes.push_back({u0, v0, 0.0f, 2u});
        }
        std::sort(votes.begin(), votes.end(), [](const auto& a, const auto& b) {
            return (a.u != b.u) ? (a.u < b.u) : (a.v < b.v);
        });
        const double e_c4 = carina::v10::hook_detail::estimate_hic_trans_rate(vv, votes);
        cumulant4_ok = (e_c4 == 0.5);
        std::cerr << "  [Case10_bernoulli_4th_cumulant] e_c4=" << e_c4 << " ok=" << cumulant4_ok << "\n";
    }

    // Case 11: 3-way fork marginal centring + root-contact exclusion in centered_hic_delta().
    // (a) 10:1 arm marginal null (100:10 vs 1000:100) must make 0 joins across all 4 fork shapes.
    // (b) 100:0 real signal with only 5 other contacts per arm (or 0) must still join arm 1 (no self-cancellation).
    bool fork3_center_ok = true;
    {
        auto run_fork3 = [&](double q1, double q2, double o1, double o2, int shape) -> int {
            HandMade g("f3_" + std::to_string(shape), 6, false);
            auto& e = *g.eng;
            if (shape == 0) { e.add_u_edge(0, 2, 3000); e.add_u_edge(0, 4, 3000); }
            if (shape == 1) { e.add_u_edge(2, 0, 3000); e.add_u_edge(4, 0, 3000); }
            if (shape == 2) { g.copies(5, 2); e.add_u_edge(0, 10, 3000); e.add_u_edge(10, 2, 3000); e.add_u_edge(10, 4, 3000); }
            if (shape == 3) { g.copies(5, 2); e.add_u_edge(2, 10, 3000); e.add_u_edge(4, 10, 3000); e.add_u_edge(10, 0, 3000); }
            auto add_h = [&](int a, int b, double w) { if (w > 0.0) e.mapped_hic.push_back({a, b, (float)w, (uint32_t)w}); };
            add_h(0, 1, q1); add_h(0, 2, q2); add_h(1, 3, o1); add_h(2, 3, o2);
            e.couplings_dirty = true;
            (void)g.settle();
            const bool j1 = (e.uf.find(0) == e.uf.find(1));
            const bool j2 = (e.uf.find(0) == e.uf.find(2));
            return (j1 && j2) ? 3 : (j1 ? 1 : (j2 ? 2 : 0));
        };
        for (int s = 0; s < 4; ++s) {
            if (run_fork3(100, 10, 1000, 100, s) != 0) fork3_center_ok = false;
            if (run_fork3(10, 100, 100, 1000, s) != 0) fork3_center_ok = false;
            if (run_fork3(100, 0, 5, 5, s) != 1)       fork3_center_ok = false;
            if (run_fork3(100, 0, 0, 0, s) != 1)       fork3_center_ok = false;
            if (run_fork3(60, 50, 1000, 100, s) != 2)  fork3_center_ok = false;
        }
        std::cerr << "  [Case11_fork3_center_and_root_excl] ok=" << fork3_center_ok << "\n";
    }

    // Case 12: End-to-end polish_contigs(..., &contig_flipped) reports exact flip parity when polishing turns a contig.
    bool polish_flip_parity_ok = true;
    {
        std::mt19937_64 rng_pf(2201);
        std::string flank(500, 'A'), mid(4000, 'A');
        for (char& c : flank) c = "ACGT"[rng_pf() & 3];
        for (char& c : mid)   c = "ACGT"[rng_pf() & 3];
        const std::string rc_flank = carina::revcomp(flank);
        const std::string ctg0 = flank + "A" + mid + "C" + rc_flank; // pos 500: 'A' < rc 'G' -> forward
        const std::string rseq = flank + "T" + mid + "C" + rc_flank; // interior SNP at pos 500 flips canonical strand!
        std::vector<std::string> rds;
        for (int r = 0; r < 16; ++r) rds.push_back((r & 1) ? carina::revcomp(rseq) : rseq);
        carina_ext::PackedReadStore st_pf;
        if (!build_store(td + "/pol_flip.2b", rds, st_pf)) {
            polish_flip_parity_ok = false;
        } else {
            std::vector<carina::v10::ContigRecord> cs(1);
            cs[0].name = "c0"; cs[0].seq = ctg0; cs[0].is_circular = false;
            std::vector<uint8_t> cflip;
            carina::v10::polish_contigs(cs, st_pf, 2, 0.002, nullptr, nullptr, nullptr, 0ULL, &cflip);
            st_pf.close_mapping();
            polish_flip_parity_ok = (cflip.size() == 1u && cflip[0] == 1u && cs[0].seq == carina::revcomp(rseq));
        }
        std::cerr << "  [Case12_polish_flip_parity] ok=" << polish_flip_parity_ok << "\n";
    }

    // Case 13: Unlinked contact-free middle block B in A-B-C with strong direct A<->C contacts (200 nats)
    // and tiny opposing UL votes (0.02, 0.01) must preserve A<->C co-phasing (both with and without 2n hubs).
    bool ul_hic_unlinked_ok = true;
    {
        auto run_abc = [&](bool with_hub) -> bool {
            const int nu = with_hub ? 8 : 6; // A=(0,1), B=(2,3), C=(4,5), hubs=(6,7)
            HandMade g(with_hub ? "abc_hub" : "abc_nohub", nu, false);
            auto& e = *g.eng;
            e.join_bar = 0.0;
            if (with_hub) {
                g.copies(6, 2); g.copies(7, 2);
                e.add_u_edge(0, 12, 3000); e.add_u_edge(2, 12, 3000);
                e.add_u_edge(12, 4, 3000); e.add_u_edge(12, 6, 3000);
                e.add_u_edge(4, 14, 3000); e.add_u_edge(6, 14, 3000);
                e.add_u_edge(14, 8, 3000); e.add_u_edge(14, 10, 3000);
                e.mapped_ul.push_back({12, 0, 6, 0.02});
                e.mapped_ul.push_back({12, 2, 4, 0.02});
                e.mapped_ul.push_back({14, 4, 8, 0.01});
                e.mapped_ul.push_back({14, 6, 10, 0.01});
            } else {
                e.add_u_edge(0, 4, 3000); e.add_u_edge(0, 6, 3000);
                e.add_u_edge(2, 4, 3000); e.add_u_edge(2, 6, 3000);
                e.add_u_edge(4, 8, 3000); e.add_u_edge(4, 10, 3000);
                e.add_u_edge(6, 8, 3000); e.add_u_edge(6, 10, 3000);
                e.mapped_ul.push_back({-1, 0, 6, 0.02});
                e.mapped_ul.push_back({-1, 2, 4, 0.02});
                e.mapped_ul.push_back({-1, 4, 8, 0.01});
                e.mapped_ul.push_back({-1, 6, 10, 0.01});
            }
            e.mapped_hic.push_back({0, 4, 200.0f, 200u});
            e.mapped_hic.push_back({1, 5, 200.0f, 200u});
            carina::v10::AssemblyOutput ao;
            e.settle_all_junctions(ao);
            bool ac_together = false;
            for (const auto& u : e.unitigs) {
                if (!u.alive) continue;
                bool h0 = false, h4 = false, h5 = false;
                for (int32_t on : u.onodes) {
                    const int32_t r = on >> 1;
                    if (r == 0) h0 = true;
                    if (r == 4) h4 = true;
                    if (r == 5) h5 = true;
                }
                if (h0 && h4 && !h5) ac_together = true;
            }
            return ac_together;
        };
        const bool ok_nohub = run_abc(false);
        const bool ok_hub = run_abc(true);
        ul_hic_unlinked_ok = ok_nohub && ok_hub;
        std::cerr << "  [Case13_ul_hic_unlinked_abc] nohub=" << ok_nohub << " hub=" << ok_hub << "\n";
    }

    bool ok = ok_a && ok_2t && ok_sw && ok_rc && st_a.signal_passed && st_a.n_contigs_flipped == 4u &&
              pure && eq_2t && eq_sw && eq_rc && null_clean && hap_clean && est_ok && bp_bal_ok &&
              uneq_null_ok && uneq_real_ok && disconn_ok && bridge_center_ok && z_motif_center_ok && cumulant4_ok && fork3_center_ok && polish_flip_parity_ok && ul_hic_unlinked_ok;
    std::cerr << "[test_hic_global_phasing_and_null] pure=" << pure
              << " eq(2t/sw/rc)=" << eq_2t << "/" << eq_sw << "/" << eq_rc
              << " e_real=" << st_a.e_hic_global << " z=" << st_a.z_score
              << " null_clean=" << null_clean << " (z=" << st_nu.z_score << ")"
              << " hap_clean=" << hap_clean
              << " est_ok=" << est_ok << " (e_null=" << e_null << ",e_real=" << e_real << ") bp_bal_ok=" << bp_bal_ok
              << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

#include "phase_paths.hpp"

int main(int argc, char** argv) {
    std::string only = (argc > 1) ? argv[1] : "all";
    bool ok = true;
    if (only == "all" || only == "paths") ok &= phase_contract::check_all();
    if (only == "all" || only == "ac") ok &= test_trio_autocorr();
    if (only == "all" || only == "empty_drop") ok &= test_empty_drop_accounting();
    if (only == "all" || only == "thr") ok &= test_bp_exact_threshold_rooting();
    if (only == "all" || only == "weak") ok &= test_bp_weak_consistent_component();
    if (only == "all" || only == "bal_conf") ok &= test_balance_owner_not_confident();
    if (only == "all" || only == "conf_sign") ok &= test_confident_owner_sign_match();
    if (only == "all" || only == "pool_ori") ok &= test_unrooted_component_pooled_orientation();
    if (only == "all" || only == "no_dbl") ok &= test_owner_no_trio_double_count();
    if (only == "all" || only == "weak_pool") ok &= test_unrooted_weak_pooled_tiebreak();
    if (only == "all" || only == "no2n") ok &= test_no_2n_demote_preserves_two_n_bridge();
    if (only == "all" || only == "no2n_em") ok &= test_no_2n_demote_1n_high_cov_phase_safe();
    if (only == "all" || only == "changepoint") ok &= test_mirror_symmetric_changepoint();
    if (only == "all" || only == "iter_trio") ok &= test_iter_trio_filter_and_2n_bridge();
    if (only == "all" || only == "no_mocc") ok &= test_no_mocc_has_het();
    if (only == "all" || only == "second_read") ok &= test_contig_needs_a_second_read();
    if (only == "all" || only == "uh_span") ok &= test_phase_bounded_uh_span();
    if (only == "all" || only == "chimera_cut") ok &= test_chimera_desert_cut_splits();
    if (only == "all" || only == "allele") ok &= test_allele_outweighs_short_repeats();
    if (only == "all" || only == "one_parent") ok &= test_one_parents_unitig_stays_in_its_haplotype();
    if (only == "all" || only == "palindrome") ok &= test_palindrome_stays_open();
    if (only == "all" || only == "counted") ok &= test_counting_settles_a_crossing_of_three_walks();
    if (only == "all" || only == "missing") ok &= test_guess_uses_the_overlaps_there_are();
    if (only == "all" || only == "four_copies") ok &= test_four_copy_repeat_is_not_bridged();
    if (only == "all" || only == "stray") ok &= test_parents_outweigh_a_stray_contact();
    if (only == "all" || only == "crossing") ok &= test_long_reads_settle_a_crossing_without_a_hub();
    if (only == "all" || only == "cancel") ok &= test_opposite_votes_cancel();
    if (only == "all" || only == "no_parents") ok &= test_phase_without_parents();
    if (only == "all" || only == "hic_global") ok &= test_hic_global_phasing_and_null();
    return ok ? 0 : 1;
}
