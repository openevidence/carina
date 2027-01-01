// CARINA v1.7.0 GIAB v5.0q Dual Root-Cause Diagnostic & Red-Before Reproducer:
//   Bug #1: One-way tandem-repeat (STR/VNTR) insertion-expansion ratchet in read_consensus.hpp:666-667
//           (unexpanded UnconfirmedPlace inside tandem repeat -> repeat-copy slip + dv >= 0 left-truncation
//           accepts expansions while rejecting 100% of contractions > place width!)
//   Bug #2: Full-1n chromosomal SegDup dropout in copy_flow.hpp:1298 (left_out kApart charges constant
//           minor ~ 13.7 nats < 2*end_cost regardless of full-1n total depth / sole unique reads!)
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include "carina/v10/copy_flow.hpp"
#include "carina/v10/read_consensus.hpp"

using namespace carina::v10;

struct SimpleCtg { std::string seq; bool is_circular = false; };

static std::string rand_dna(std::mt19937_64& rng, size_t n) {
    static const char* ACGT = "ACGT";
    std::string s(n, 'A');
    for (size_t i = 0; i < n; ++i) s[i] = ACGT[rng() & 3u];
    return s;
}

int main(int argc, char** argv) {
    const std::string tmp_dir = (argc > 1) ? std::string(argv[1]) : "/tmp";
    int failures = 0;

    // -------------------------------------------------------------------------
    // DIAGNOSTIC 1: VNTR 32bp x 55 copies across init_delta = {-20, -10, -5, 0, +5, +10}
    // Contract: settle_on_likeliest_reads MUST recover exact true_seq.size() (delta == 0)
    // symmetrically for BOTH contractions (+5, +10) and expansions (-20, -10, -5) and 0-delta!
    // -------------------------------------------------------------------------
    std::cout << "=== DIAGNOSTIC 1: Tandem-Repeat (VNTR 32bp x 55) Symmetry Contract ===\n";
    for (int init_delta_copies : {-20, -10, -5, 0, +5, +10}) {
        std::mt19937_64 rng(90900 + (uint64_t)(init_delta_copies + 100));
        const std::string flank_l = rand_dna(rng, 14000);
        const std::string flank_r = rand_dna(rng, 14000);
        const std::string motif = "ACGTAGTCATGCTAGCTGACGTAGTCATGCAT";
        const int TRUE_COPIES = 55;
        auto mk = [&](int n) { std::string s; for (int i = 0; i < n; ++i) s += motif; return s; };
        const std::string true_seq = flank_l + mk(TRUE_COPIES) + flank_r;

        std::string init_vntr = mk(TRUE_COPIES + init_delta_copies);
        const size_t mp = init_vntr.size() / 2;
        for (size_t k = 0; k < 4; ++k) init_vntr[mp + k * 2] = "ACGT"[(carina::base2code(init_vntr[mp + k * 2]) + 1) & 3];
        const std::string init_seq = flank_l + init_vntr + flank_r;

        carina_ext::PackedReadStore raw_store;
        const std::string p2b = tmp_dir + "/v17_diag_vntr_" + std::to_string(init_delta_copies + 100) + ".2bit";
        raw_store.open_for_write(p2b, true);
        for (int r = 0; r < 95; ++r) {
            const size_t rl = 15000 + (rng() % 5000);
            const size_t st = rng() % (true_seq.size() - rl + 1);
            std::string seq = true_seq.substr(st, rl);
            for (size_t i = 0; i < seq.size(); ++i) {
                if ((rng() % 500) == 0) seq[i] = "ACGT"[(carina::base2code(seq[i]) + 1) & 3];
            }
            carina::Hash128 h{};
            h.h1 = (uint64_t)(r + 1) * 0x9e3779b97f4a7c15ULL;
            raw_store.append_seq(seq, 30.0f, 0u, false, h, 0u);
        }
        raw_store.finalize_and_mmap(false);

        std::vector<SimpleCtg> ctgs(2);
        ctgs[0].seq = init_seq;
        ctgs[1].seq = rand_dna(rng, 1000000);
        std::vector<const carina_ext::PackedReadStore*> wit = {&raw_store};
        const ReadSupport sup = count_read_kmers(wit, true_seq.size(), 0.002, 4);
        settle_on_likeliest_reads(ctgs, raw_store, nullptr, sup, 0.002, 4, nullptr);

        const int64_t delta = (int64_t)ctgs[0].seq.size() - (int64_t)true_seq.size();
        const bool ok = (delta == 0);
        if (!ok) ++failures;
        std::cout << "  [" << (ok ? "PASS" : "FAIL") << "] init_delta=" << init_delta_copies
                  << " copies (" << init_delta_copies * 32 << "bp) -> final_delta=" << delta
                  << " bp (" << (double)delta / 32.0 << " copies)\n";
    }

    // -------------------------------------------------------------------------
    // DIAGNOSTIC 2: CopyFlow kApart Full-1n SegDup Retention vs True Chimera Rejection
    // Contract: Full-1n chromosomal segdup unitigs (1.5 RL = 25kb and 3.0 RL = 51kb,
    // depth 30/RL, 15 sole unique reads + paralog-shared reads) MUST get copies == 1,
    // while genuine 2-read chimera negative control u5 MUST stay copies == 0!
    // -------------------------------------------------------------------------
    std::cout << "\n=== DIAGNOSTIC 2: CopyFlow kApart Full-1n SegDup Retention Contract ===\n";
    for (double len4 : {1.5, 3.0}) {
        const int n_sole = 15;
        const int n_shared = (int)std::round(len4 * 30.0) - n_sole;
        CopyFlowInput in;
        in.read_length = 17000.0;
        in.same = [](size_t, size_t, double) { return false; };
        auto add_u = [&](double len, double tot, int32_t own) {
            CopyFlowUnit u;
            u.length = len; u.total = tot; u.n_own = own; u.label = 0.0; u.sites = 1.0;
            in.units.push_back(u);
        };
        add_u(100.0, 30.0, 3000); // 0
        add_u(100.0, 30.0, 3000); // 1 (paralog)
        add_u(100.0, 30.0, 3000); // 2
        add_u(100.0, 30.0, 3000); // 3
        add_u(len4, 30.0, n_sole); // 4: genuine full-1n segdup!
        ReadClass rc;
        rc.beg = (uint32_t)in.members.size();
        in.members.push_back(1);
        in.members.push_back(4);
        rc.end = (uint32_t)in.members.size();
        rc.n_reads = (uint32_t)n_shared;
        rc.n_own = 2;
        in.classes.push_back(rc);
        add_u(1.0, 30.0, 2); // 5: genuine 2-read chimera negative control!

        auto add_e = [&](int32_t u, int32_t v, double ovl, double places) {
            CopyFlowEdge e;
            e.a = 2 * u; e.b = 2 * v; e.overlap = ovl; e.tie = (uint64_t)(in.edges.size() + 1);
            in.edges.push_back(e);
            in.places.push_back(places);
        };
        add_e(0, 1, 0.6, 1.0);
        add_e(1, 2, 0.6, 1.0);
        add_e(2, 3, 0.6, 1.0);
        add_e(0, 4, 0.25, 3.0);
        add_e(4, 3, 0.25, 3.0);
        add_e(0, 5, 0.25, 3.0);
        add_e(5, 3, 0.25, 3.0);
        in.n_reads = 12000 + (uint64_t)(n_sole + n_shared) + 2;

        CopyFlowModel solver(in, 2);
        auto sol = solver.solve();
        const bool ok = (sol.walks.copies[4] == 1 && sol.walks.copies[5] == 0);
        if (!ok) ++failures;
        std::cout << "  [" << (ok ? "PASS" : "FAIL") << "] segdup len=" << len4
                  << "RL (" << (int)(len4 * 17) << "kb, n_sole=" << n_sole << ", n_shared=" << n_shared
                  << ") -> copies[4]=" << sol.walks.copies[4] << " (chimera=" << (int)sol.chimera[4]
                  << ") | chimera_u5(2r) copies=" << sol.walks.copies[5] << " (chimera=" << (int)sol.chimera[5] << ")\n";
    }

    std::cout << "\nTOTAL_FAILURES=" << failures << "\n";
    return failures == 0 ? 0 : 1;
}
