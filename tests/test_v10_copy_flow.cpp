#include "parent_rows.hpp"
// Contracts of the copy-number flow and of the string graph built on it.
//   A. The walk solver returns the exact optimum (exhaustive enumeration on small random graphs) and does not depend on
//      the order or the orientation in which unitigs and overlaps are listed.
//   B. Genomes with known structure, sampled as error-free reads, come back as exact pieces of the truth: no base is
//      invented, no two loci are joined, and everything the reads determine is in one piece.
//   C. The primary contigs hold every locus once and are broken only where all haplotypes are.
#include "carina/common.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/v10/copy_flow.hpp"
#include "carina/v10/ovl_graph.hpp"
#include "carina/v10/primary_walks.hpp"
#include "carina/v10/string_graph.hpp"
#include "carina/v10/ul_hic_hooks.hpp"
#include "carina/v10/unphased_joins.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <limits>
#include <random>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using namespace carina::v10;

static std::string tmp_dir() { const char* e = std::getenv("CARINA_TEST_TMP"); return (e && e[0]) ? std::string(e) : "."; }
static int g_failed = 0;
static void check(bool ok, const std::string& what) {
    std::cout << (ok ? "PASS " : "FAIL ") << what << "\n";
    if (!ok) ++g_failed;
}

// ---------------------------------------------------------------- A. solver and model
struct Problem {
    int n = 0;
    WalkCosts cost;
    std::vector<CopyFlowEdge> edges;
};
// The j-th traversal of a unitig, as MinCostCirculation prices it.
static double traversal(const WalkCosts& c, size_t u, int j) {
    return j == 1 ? c.first[u] : std::max(c.first[u], c.next[u] - c.reads[u] * std::log((double)j / (double)(j - 1)));
}
static double cost_of(const Problem& p, const std::vector<int32_t>& x, const std::vector<int32_t>& f, bool& feasible) {
    std::vector<int32_t> open((size_t)(2 * p.n));
    double c = 0.0;
    feasible = true;
    for (int u = 0; u < p.n; ++u) {
        open[(size_t)(2 * u)] = open[(size_t)(2 * u + 1)] = x[(size_t)u];
        for (int j = 1; j <= x[(size_t)u]; ++j) c += traversal(p.cost, (size_t)u, j);
    }
    for (size_t e = 0; e < p.edges.size(); ++e) {
        open[(size_t)p.edges[e].a] -= f[e];
        open[(size_t)(p.edges[e].b ^ 1)] -= f[e];
        c += f[e] * p.cost.edge[e];
    }
    for (size_t v = 0; v < open.size(); ++v) {
        if (open[v] < 0) feasible = false;
        c += open[v] * p.cost.end[v];
    }
    return c;
}
static double exhaustive_optimum(const Problem& p, int cap) {
    double best = std::numeric_limits<double>::infinity();
    std::vector<int32_t> x((size_t)p.n, 0), f(p.edges.size(), 0);
    std::function<void(size_t)> edges = [&](size_t e) {
        if (e == f.size()) {
            bool ok = false;
            const double c = cost_of(p, x, f, ok);
            if (ok) best = std::min(best, c);
            return;
        }
        // An end that overlaps itself joins nothing.
        const int most = p.edges[e].a == (p.edges[e].b ^ 1) ? 0 : std::min(x[(size_t)(p.edges[e].a >> 1)], x[(size_t)(p.edges[e].b >> 1)]);
        for (f[e] = 0; f[e] <= most; ++f[e]) edges(e + 1);
        f[e] = 0;
    };
    std::function<void(size_t)> units = [&](size_t u) {
        if (u == x.size()) { edges(0); return; }
        for (x[u] = 0; x[u] <= cap; ++x[u]) units(u + 1);
        x[u] = 0;
    };
    units(0);
    return best;
}
static Problem random_problem(std::mt19937_64& rng) {
    auto real = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); };
    auto pick = [&](int n) { return (int)(rng() % (uint64_t)n); };
    Problem p;
    p.n = 1 + pick(4);
    for (int u = 0; u < p.n; ++u) {
        p.cost.first.push_back(real(-9.0, 3.0));
        p.cost.next.push_back(real(0.0, 8.0));
        p.cost.reads.push_back(real(0.0, 3.0) * p.cost.next.back()); // alone it is walked up to three times
        p.cost.guess.push_back(1 + pick(2));
    }
    const int m = pick(6);
    for (int k = 0; k < m; ++k) {
        CopyFlowEdge e;
        e.a = pick(2 * p.n); e.b = pick(2 * p.n);
        bool twice = false;
        for (const auto& q : p.edges) twice = twice || (q.a == e.a && q.b == e.b) || (q.a == (e.b ^ 1) && q.b == (e.a ^ 1));
        if (twice) continue;
        e.tie = rng();
        p.edges.push_back(e);
        p.cost.edge.push_back(real(0.0, 6.0));
    }
    for (int v = 0; v < 2 * p.n; ++v) p.cost.end.push_back(real(1.0, 8.0));
    return p;
}

static void test_solver_is_exact() {
    std::mt19937_64 rng(4242);
    int n_bad = 0, n_exact = 0, n_half = 0, n_worse = 0, n_deep = 0;
    double worst = 0.0;
    for (int t = 0; t < 3000; ++t) {
        const Problem p = random_problem(rng);
        const auto s = WalkSolver(p.n, p.edges).solve(p.cost, 1);
        bool ok = false;
        const double got = cost_of(p, s.copies, s.flow, ok), best = exhaustive_optimum(p, 3);
        n_deep += *std::max_element(s.copies.begin(), s.copies.end()) > 2; // more than the first guess allows
        if (*std::max_element(s.copies.begin(), s.copies.end()) > 3) { n_exact += got < best + 1e-2; continue; }
        int64_t ends = 0;
        for (int32_t x : s.copies) ends += 2 * x;
        for (int32_t f : s.flow) ends -= 2 * f;
        if (!ok || got < best - 1e-2 || ends != s.n_ends) { ++n_bad; continue; }
        // On both strands together the problem is a network flow and its optimum integral. Only where the two strands of a
        // tangle without orientation disagree is the solution found by rounding, which may miss the best walks.
        const bool best_found = std::abs(got - best) < 1e-2;
        if (s.n_unbalanced == 0 && !best_found) ++n_bad;
        if (s.n_unbalanced > 0) ++n_half;
        if (best_found) ++n_exact; else { ++n_worse; worst = std::max(worst, got - best); }
    }
    check(n_bad == 0 && n_exact >= 2990, "solver_exact on " + std::to_string(n_exact) + " of 3000, " + std::to_string(n_half) + " of them by rounding; worse by up to " + std::to_string(worst) + " nats on " + std::to_string(n_worse) + "; wrong " + std::to_string(n_bad) + "; walked more often than first allowed " + std::to_string(n_deep));
}

// A solution at other costs that starts from the last one is as good as one from scratch; and so is one that has to pass a given unitig.
static void test_solver_starts_from_the_last_solution() {
    std::mt19937_64 rng(1717);
    auto real = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); };
    int n = 0, bad = 0, half = 0, passed = 0, bad_through = 0;
    for (int t = 0; t < 1500; ++t) {
        Problem p = random_problem(rng);
        const WalkSolver solver(p.n, p.edges);
        WalkSolver::Memory memory;
        solver.solve(p.cost, 1, &memory);
        for (int step = 0; step < 6; ++step) {
            const double by = step % 3 == 0 ? 6.0 : step % 3 == 1 ? 0.5 : 0.01; // much, or little
            auto change = [&](double& x, double least) { if (rng() % 3 != 0) x = std::max(least, x + real(-by, by)); };
            for (auto& x : p.cost.first) change(x, -20.0);
            for (auto& x : p.cost.next) change(x, 0.0);
            for (auto& x : p.cost.reads) change(x, 0.0);
            for (auto& x : p.cost.edge) change(x, 0.0);
            for (auto& x : p.cost.end) change(x, 0.5);
            const auto s = solver.solve(p.cost, 1, &memory), fresh = solver.solve(p.cost, 1);
            bool ok = false, ok_fresh = false;
            const double got = cost_of(p, s.copies, s.flow, ok), best = cost_of(p, fresh.copies, fresh.flow, ok_fresh);
            ++n;
            if (s.n_unbalanced + fresh.n_unbalanced > 0) ++half; else bad += !ok || !ok_fresh || std::abs(got - best) > 1e-2;
            // Through one of them: the same as if walking it were all but free of charge.
            const size_t u = (size_t)(rng() % (uint64_t)p.n);
            const auto through = solver.through(u, p.cost, memory);
            Problem q = p;
            q.cost.first[u] = -1e6;
            const auto forced = solver.solve(q.cost, 1);
            auto x = s.copies, f = s.flow;
            for (const auto& [w, walks] : through.units) x[(size_t)w] = walks;
            for (const auto& [e, uses] : through.edges) f[(size_t)e] = uses;
            std::vector<int32_t> used((size_t)(2 * p.n), 0);
            for (size_t e = 0; e < f.size(); ++e) { used[(size_t)p.edges[e].a] += f[e]; used[(size_t)(p.edges[e].b ^ 1)] += f[e]; }
            for (int w = 0; w < p.n; ++w) x[(size_t)w] = std::max({x[(size_t)w], used[(size_t)(2 * w)], used[(size_t)(2 * w + 1)]});
            if (forced.n_unbalanced > 0 || s.n_unbalanced > 0) continue;
            ++passed;
            const double a = cost_of(q, x, f, ok), b = cost_of(q, forced.copies, forced.flow, ok_fresh);
            bad_through += !ok || x[u] < 1 || std::abs(a - b) > 1e-2;
        }
    }
    check(bad == 0 && n > 8000, "solver_starts_from_the_last_solution: " + std::to_string(bad) + " of " + std::to_string(n) + " worse, " + std::to_string(half) + " by rounding");
    check(bad_through == 0 && passed > 8000, "solver_passes_a_given_unitig: " + std::to_string(bad_through) + " of " + std::to_string(passed) + " wrong");
}

static void test_solver_has_no_orientation() {
    std::mt19937_64 rng(77);
    int bad = 0;
    for (int t = 0; t < 400; ++t) {
        const Problem p = random_problem(rng);
        const auto s = WalkSolver(p.n, p.edges).solve(p.cost, 1);
        std::vector<int> perm((size_t)p.n), flip((size_t)p.n);
        for (int u = 0; u < p.n; ++u) { perm[(size_t)u] = u; flip[(size_t)u] = (int)(rng() & 1); }
        std::shuffle(perm.begin(), perm.end(), rng);
        auto map = [&](int32_t ou) { return 2 * perm[(size_t)(ou >> 1)] + ((ou & 1) ^ flip[(size_t)(ou >> 1)]); };
        Problem q = p;
        for (int u = 0; u < p.n; ++u) {
            const size_t to = (size_t)perm[(size_t)u], from = (size_t)u;
            q.cost.first[to] = p.cost.first[from]; q.cost.next[to] = p.cost.next[from]; q.cost.reads[to] = p.cost.reads[from]; q.cost.guess[to] = p.cost.guess[from];
        }
        for (size_t v = 0; v < p.cost.end.size(); ++v) q.cost.end[(size_t)map((int32_t)v)] = p.cost.end[v];
        std::vector<size_t> order(p.edges.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::shuffle(order.begin(), order.end(), rng);
        q.edges.clear(); q.cost.edge.clear();
        for (size_t i : order) {
            CopyFlowEdge e = p.edges[i];
            e.a = map(p.edges[i].a); e.b = map(p.edges[i].b);
            if (rng() & 1) { const int32_t a = e.a; e.a = e.b ^ 1; e.b = a ^ 1; } // the same overlap read on the other strand
            q.edges.push_back(e); q.cost.edge.push_back(p.cost.edge[i]);
        }
        const auto r = WalkSolver(q.n, q.edges).solve(q.cost, 1);
        bool same = s.n_ends == r.n_ends;
        for (int u = 0; u < p.n; ++u) same &= s.copies[(size_t)u] == r.copies[(size_t)perm[(size_t)u]];
        for (size_t k = 0; k < order.size(); ++k) same &= s.flow[order[k]] == r.flow[k];
        if (!same) ++bad;
    }
    check(bad == 0, "solver_orientation_free differing=" + std::to_string(bad));
}

// Chains of unitigs with known copy numbers. `add` appends one and returns its first unitig.
struct Model {
    CopyFlowInput in;
    int add(int n, double length, double copies, double depth) {
        const int first = (int)in.units.size();
        for (int i = 0; i < n; ++i) {
            CopyFlowUnit q;
            q.length = length + (n > 1 ? 0.8 : 0.0); q.total = copies * depth; q.n_own = (int32_t)std::llround(copies * depth * length);
            in.units.push_back(q);
            in.n_reads += (uint64_t)q.n_own;
            if (i > 0) join(first + i - 1, first + i, 0.8);
        }
        return first;
    }
    void join(int a, int b, double overlap) { CopyFlowEdge e; e.a = 2 * a; e.b = 2 * b; e.overlap = overlap; e.tie = carina::splitmix64((uint64_t)in.edges.size()); in.edges.push_back(e); }
    CopyFlowSolution solve() const { return CopyFlowModel(in).solve(); }
};

// The single-copy depth is found whether the typical stretch of sequence is walked once or several times (genomes of two,
// three and four haplotypes that share more or less of their sequence), with parental k-mers and beside a small deep circle.
static void test_depth_is_found() {
    std::string missed;
    auto expect = [&](const std::string& what, const Model& m, const std::vector<int>& copies) {
        const auto s = m.solve();
        bool ok = std::abs(s.depth - 30.0) < 2.0;
        for (size_t u = 0; u < copies.size(); ++u) ok &= std::abs(s.walks.copies[u] - copies[u]) <= copies[u] / 10;
        if (!ok) missed += " " + what + " (" + std::to_string(s.depth) + ")";
    };
    // Shared stretches of `shared` read lengths between versions of 8, which `dosages` haplotypes carry each.
    auto genome = [&](double shared, const std::vector<std::vector<int>>& dosages) {
        Model m;
        std::vector<int> copies, before;
        int ploidy = 0;
        for (int x : dosages[0]) ploidy += x;
        for (size_t k = 0; k < 20; ++k) {
            const int h = m.add(1, shared, ploidy, 30.0);
            copies.push_back(ploidy);
            for (int v : before) m.join(v, h, 0.8);
            before.clear();
            for (int x : dosages[k % dosages.size()]) {
                before.push_back(m.add(1, 8.0, x, 30.0));
                copies.push_back(x);
                m.in.units.back().total = 30.0 * ploidy;
                m.join(h, before.back(), 0.8);
            }
        }
        for (auto& u : m.in.units) u.length += 0.8; // what it shares with its neighbours
        expect(std::to_string(ploidy) + " haplotypes, " + std::to_string((int)(100.0 * shared / (shared + 8.0))) + " % shared", m, copies);
    };
    for (double shared : {2.0, 8.0, 12.0, 16.0, 18.0, 20.0, 24.0, 32.0, 72.0, 152.0}) {
        genome(shared, {{1, 1}});
        genome(shared, {{1, 2}, {2, 1}, {1, 1, 1}});
        genome(shared, {{1, 3}, {2, 2}, {1, 1, 2}, {3, 1}});
        genome(shared, {{2, 2}, {2, 2}, {2, 2}, {2, 2}, {1, 3}}); // mostly pairs
    }
    Model haploid;
    haploid.add(60, 10.0, 1.0, 30.0);
    expect("haploid", haploid, std::vector<int>(60, 1));

    Model marked; // every unitig carries k-mers of one parent: that they agree with each other is no reward for walking twice
    marked.add(400, 1.5, 1.0, 30.0);
    for (auto& q : marked.in.units) q.label = std::log(2.0);
    for (auto& e : marked.in.edges) e.conflict = -std::log(2.0);
    expect("with parental k-mers", marked, std::vector<int>(400, 1));

    Model organelle;
    organelle.add(500, 2.0, 1.0, 30.0);
    const int c = organelle.add(1, 10.0, 50.0, 30.0);
    organelle.join(c, c, 0.8);
    std::vector<int> copies(500, 1);
    copies.push_back(50);
    expect("beside an organelle", organelle, copies);
    check(missed.empty(), "single_copy_depth_found" + (missed.empty() ? "" : ", but not for" + missed));
}

// Of an error-free genome the complete assembly is likelier than any part of it, down to a few reads.
// 1 Mb of a yeast chromosome from reads with 27 errors per kb (tests/data/noisy_region.flow: units with what contradicts them, overlaps,
// classes of contained reads, members). Most unitigs are single reads, and most reads lie within several of them. The stretch is there
// once at a depth of 38, not twice at half of that.
static void test_noisy_reads_do_not_double_a_genome() {
    const char* const dir = std::getenv("CARINA_TEST_DATA");
    std::ifstream f(dir ? std::filesystem::path(dir) / "noisy_region.flow" : std::filesystem::path(__FILE__).parent_path() / "data" / "noisy_region.flow");
    CopyFlowInput in;
    size_t units = 0, edges = 0, classes = 0, members = 0;
    f >> units >> edges >> classes >> members >> in.n_reads >> in.read_length;
    std::vector<std::vector<std::pair<size_t, double>>> against(units);
    for (auto& a : against) {
        CopyFlowUnit u;
        size_t n = 0;
        f >> u.length >> u.total >> u.n_own >> u.label >> u.sites >> n;
        a.resize(n);
        for (auto& [v, reads] : a) f >> v >> reads;
        in.units.push_back(u);
    }
    for (size_t k = 0; k < edges; ++k) { CopyFlowEdge e; f >> e.a >> e.b >> e.overlap >> e.conflict >> e.tie; in.edges.push_back(e); }
    for (size_t k = 0; k < classes; ++k) { ReadClass c; f >> c.beg >> c.end >> c.n_reads; in.classes.push_back(c); }
    in.members.resize(members);
    for (auto& m : in.members) f >> m;
    in.contradicted_by = [&](size_t u) { return against[u]; };
    const auto s = CopyFlowModel(in).solve();
    check(f && units == 228 && std::abs(s.depth - 38.0) < 2.0, "noisy_reads_do_not_double_a_genome depth=" + std::to_string(s.depth));
}

// Foreign DNA in a sample: a few reads each that overlap each other but nothing else, at a small part of the depth. However many such
// islands there are, the genome is walked as without them, and so is a molecule that sixty reads show.
static void test_foreign_islands() {
    std::string wrong;
    for (const int islands : {1, 4, 12, 40}) {
        Model m; // a bacterium in 24 pieces, a quarter of them covered a little less than the rest, beside 190 reads with errors of their own
        m.add(24, 30.0, 1.0, 54.0);
        for (int u = 0; u < 24; u += 4) m.in.units[(size_t)u].n_own = m.in.units[(size_t)u].n_own * 9 / 10;
        for (int k = 0; k < 190; ++k) {
            m.in.units.push_back({1.2, 54.0, 1, 0.0});
            m.join(k % 24, 24 + k, 0.8);
        }
        const size_t first = m.in.units.size();
        for (int k = 0; k < islands; ++k) m.in.units.push_back({2.5, 5.0, 5, 0.0});
        m.in.units.push_back({12.0, 5.0, 60, 0.0});
        m.in.n_reads = 50000; // most lie within others
        const auto x = m.solve().walks.copies;
        const int genome = std::accumulate(x.begin(), x.begin() + 24, 0), noise = std::accumulate(x.begin() + 24, x.begin() + (std::ptrdiff_t)first, 0);
        if (genome != 24 || noise != 0 || x.back() != 1) wrong += " beside " + std::to_string(islands) + ": " + std::to_string(genome) + " of 24, " + std::to_string(noise) + " reads with errors, the molecule " + std::to_string(x.back()) + " times;";
    }
    check(wrong.empty(), "foreign_islands_change_nothing" + wrong);
}

static void test_nothing_real_is_an_artefact() {
    bool ok = true;
    for (int chromosomes : {1, 3, 6}) for (double length : {1.0, 4.0, 25.0, 400.0}) {
        Model m;
        for (int i = 0; i < chromosomes; ++i) m.add(1, length, 1.0, 25.0);
        const auto s = m.solve();
        for (int32_t x : s.walks.copies) ok &= x == 1;
    }
    Model beside; // one clear artefact does not make others cheaper
    beside.add(1, 25.0, 1.0, 25.0);
    const int a = beside.add(1, 1.2, 40.0 / 30.0, 25.0);
    beside.in.units[(size_t)a].total = 25.0;
    ok &= beside.solve().walks.copies[0] == 1;
    check(ok, "complete_genome_is_likeliest");
}

// Two short unitigs that form a circle at single-copy depth are walked once (their overlaps cover most of them).
static void test_short_circle_is_walked_once() {
    Model m;
    m.add(50, 2.0, 1.0, 20.0);
    const int a = m.add(1, 1.0, 0.6, 20.0), b = m.add(1, 1.0, 0.6, 20.0);
    m.join(a, b, 0.4); m.join(b, a, 0.4);
    const auto s = m.solve();
    check(s.walks.copies[(size_t)a] == 1 && s.walks.copies[(size_t)b] == 1, "short_circle_once copies=" + std::to_string(s.walks.copies[(size_t)a]) + "," + std::to_string(s.walks.copies[(size_t)b]));
}

// Without reads, without length or at extreme depth all numbers stay finite, and no sequence is made up.
static void test_degenerate_inputs() {
    auto solve = [](const std::vector<CopyFlowUnit>& units, const std::vector<CopyFlowEdge>& edges, uint64_t n_reads) {
        CopyFlowInput in;
        in.units = units;
        in.edges = edges;
        in.n_reads = n_reads;
        return CopyFlowModel(in).solve();
    };
    auto walked = [](const CopyFlowSolution& s, size_t units, size_t edges) { // -1 if a number is not finite or a rate no probability, or the walks are missing
        for (double x : {s.depth, s.locus, s.cost, s.stop}) if (!std::isfinite(x)) return -1;
        for (double p : {s.eps, s.low}) if (!(p > 0.0 && p < 1.0)) return -1;
        if (s.walks.copies.size() != units || s.walks.flow.size() != edges) return -1;
        int n = 0;
        for (int32_t x : s.walks.copies) n += x;
        return n;
    };
    const std::vector<CopyFlowUnit> silent(5, CopyFlowUnit{2.0, 0.0, 0, 0.0});
    const auto folded = solve({{3.0, 25.0, 75, 0.0}}, {{0, 1, 1.0, 0.0, 5}}, 75); // its end overlaps itself
    check(walked(solve({}, {}, 0), 0, 0) == 0 && walked(solve(silent, {}, 0), 5, 0) == 0 && walked(solve(silent, {}, 1000), 5, 0) == 0 && walked(solve({{1e-6, 5.0, 5, 0.0}}, {}, 5), 1, 0) >= 0
          && walked(solve({{20.0, 1e6, 20000000, 0.0}}, {}, 20000000), 1, 0) == 1 && walked(folded, 1, 1) == 1 && folded.walks.n_ends == 2, "degenerate_inputs_stay_finite");
}

// ---------------------------------------------------------------- B. genomes
static std::string rand_dna(std::mt19937_64& rng, size_t n) {
    std::string s(n, 'A');
    for (char& c : s) c = "ACGT"[rng() & 3u];
    return s;
}
static std::string mutate(std::mt19937_64& rng, std::string s, double rate) {
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (char& c : s) if (u(rng) < rate) c = "ACGT"[((size_t)carina::base2code(c) + 1 + rng() % 3u) & 3u];
    return s;
}

struct Molecule { std::string seq; double depth = 15.0; bool circular = false; int hap = 0; };
struct Sample { std::vector<std::string> reads; std::vector<int> from; };

static Sample sequence(std::mt19937_64& rng, const std::vector<Molecule>& genome, int lo = 9000, int hi = 15000) {
    Sample s;
    for (size_t m = 0; m < genome.size(); ++m) {
        const auto& g = genome[m];
        const size_t L = g.seq.size();
        const std::string ext = g.circular ? g.seq + g.seq.substr(0, (size_t)hi) : g.seq;
        for (double got = 0.0; got < g.depth * (double)L; ) {
            const size_t len = (size_t)lo + rng() % (uint64_t)(hi - lo + 1);
            // Linear molecules are sampled past their ends so that depth stays even up to the last base.
            const int64_t start = g.circular ? (int64_t)(rng() % L) : (int64_t)(rng() % (L + len)) - (int64_t)len;
            const int64_t a = std::max<int64_t>(0, start), b = std::min<int64_t>((int64_t)ext.size(), start + (int64_t)len);
            if (b - a < 2000) continue;
            std::string r = ext.substr((size_t)a, (size_t)(b - a));
            got += (double)r.size();
            s.reads.push_back((rng() & 1) ? carina::revcomp_keep_n(r) : r);
            s.from.push_back((int)m);
        }
    }
    return s;
}

static carina_ext::TrioYakFilter hapmers(const std::string& h1, const std::string& h2) {
    carina_ext::TrioYakFilter t;
    t.k = 31; t.k_mask = (1ULL << 62) - 1ULL;
    parent_rows::Rows parent_data(carina_ext::TrioYakFilter::FAST_BKTS);
    t.active = true;
    auto scan = [&](const std::string& s, auto f) {
        uint64_t xf = 0, xr = 0;
        for (size_t i = 0; i < s.size(); ++i) {
            const uint64_t b = (uint64_t)carina::base2code(s[i]) & 3ULL;
            xf = ((xf << 2) | b) & t.k_mask; xr = (xr >> 2) | ((3ULL - b) << 60);
            if (i + 1 >= 31) f(std::min(xf, xr));
        }
    };
    std::unordered_set<uint64_t> k1, k2;
    scan(h1, [&](uint64_t k) { k1.insert(k); });
    scan(h2, [&](uint64_t k) { k2.insert(k); });
    auto add = [&](uint64_t k, uint64_t hap) {
        const uint64_t x = carina_ext::TrioYakFilter::yak_hash64(k, t.k_mask);
        parent_data[(size_t)(x & carina_ext::TrioYakFilter::FAST_MASK)].push_back(((x >> carina_ext::TrioYakFilter::FAST_BITS) << 1) | hap);
    };
    for (uint64_t k : k1) if (!k2.count(k)) { add(k, 0ULL); ++t.n_hap1_kmers; }
    for (uint64_t k : k2) if (!k1.count(k)) { add(k, 1ULL); ++t.n_hap2_kmers; }
    parent_rows::freeze(parent_data, t);
    return t;
}

// `edit` may change the overlaps found; it is given the reads in the order of the store.
using OverlapEdit = std::function<void(const std::vector<std::string>&, OvlGraph&)>;
static AssemblyOutput assemble(const std::vector<std::string>& reads, carina_ext::TrioYakFilter& trio, const PhaseHook& hook = nullptr, const OverlapEdit& edit = nullptr) {
    static int serial = 0;
    const std::string base = tmp_dir() + "/flow_" + std::to_string(serial++), td = base + "_tmp";
    std::filesystem::create_directories(td);
    // Like the pipeline: every read on its lexicographically smaller strand, in an order that depends on content only.
    struct R { carina::Hash128 h; std::string s; };
    std::vector<R> v;
    for (const auto& r : reads) {
        const std::string rc = carina::revcomp_keep_n(r);
        const bool fl = rc < r;
        v.push_back({carina_ext::fast_hash_seq128(fl ? rc : r), fl ? rc : r});
    }
    std::sort(v.begin(), v.end(), [](const R& a, const R& b) { return a.s < b.s; });
    carina_ext::PackedReadStore st;
    st.open_for_write(base + ".2bit", true);
    for (const auto& r : v) st.append_seq(r.s, 30.0f, 0u, false, r.h, 0u);
    st.finalize_and_mmap(false);
    OvlGraph ovl = discover_overlaps(st, td, 2, 1e-5);
    if (edit) {
        std::vector<std::string> stored;
        for (const auto& r : v) stored.push_back(r.s);
        edit(stored, ovl);
    }
    AssemblyOutput out = assemble_string_graph(st, ovl, trio, 2, nullptr, hook);
    st.close_mapping();
    std::filesystem::remove(base + ".2bit");
    std::filesystem::remove_all(td);
    return out;
}

// Longest prefix rule: how many exact pieces of the truth a contig is made of (1 = it is one).
static int pieces(const std::string& contig, const std::vector<std::string>& truth) {
    std::vector<std::string> t;
    for (const auto& s : truth) { t.push_back(s); t.push_back(carina::revcomp_keep_n(s)); }
    int n = 0;
    for (size_t p = 0; p < contig.size(); ) {
        size_t best = 0;
        for (const auto& s : t) {
            size_t lo = 0, hi = contig.size() - p; // longest substring starting at p that occurs in s
            while (lo < hi) { const size_t mid = (lo + hi + 1) / 2; if (s.find(contig.substr(p, mid)) != std::string::npos) lo = mid; else hi = mid - 1; }
            best = std::max(best, lo);
        }
        if (best < 31) return 1000000;
        ++n;
        p += best;
    }
    return n;
}
static size_t total(const std::vector<ContigRecord>& v) { size_t n = 0; for (const auto& c : v) n += c.seq.size(); return n; }
static size_t longest(const std::vector<ContigRecord>& v) { size_t n = 0; for (const auto& c : v) n = std::max(n, c.seq.size()); return n; }
static int worst(const std::vector<ContigRecord>& v, const std::vector<std::string>& truth) { int w = 0; for (const auto& c : v) w = std::max(w, pieces(c.seq, truth)); return w; }
static std::string describe(const AssemblyOutput& o) {
    std::string s = " contigs:";
    for (const auto& c : o.all_contigs) s += " " + std::to_string(c.seq.size()) + (c.is_circular ? "o" : "");
    return s;
}

// What ultra-long reads of a given genome would say (circles are given twice in a row): for every passage of a molecule
// through a unitig with more than one neighbour, the way in and the way out.
static PhaseHook votes_along(const std::vector<std::string>& genome) {
    return [genome](const UnitigGraphView& g, PhaseEvidence& ev) {
        auto oriented = [&](int32_t ou) { const auto& s = g.unitigs[(size_t)(ou >> 1)].seq; return (ou & 1) ? carina::revcomp_keep_n(s) : s; };
        constexpr int64_t kProbe = 2000, kClear = 4000; // a probe of either way, clear of the overlap and of the repeat
        for (size_t h = 0; h < g.unitigs.size(); ++h) {
            std::vector<std::pair<int32_t, int64_t>> in, ex;
            for (const auto& l : g.links) {
                if (l.to_ou == (int32_t)(2 * h)) in.push_back({l.from_ou, l.ovl_bp});
                if (l.from_ou == (int32_t)(2 * h)) ex.push_back({l.to_ou, l.ovl_bp});
            }
            const std::string hub = g.unitigs[h].seq;
            if (in.size() + ex.size() < 3 || hub.size() < 2000) continue;
            for (const auto& molecule : genome) for (const auto& s : {molecule, carina::revcomp_keep_n(molecule)}) {
                const size_t mid = hub.size() / 2;
                for (size_t at = s.find(hub.substr(mid, 1000)); at != std::string::npos; at = s.find(hub.substr(mid, 1000), at + 1)) {
                    const int64_t beg = (int64_t)at - (int64_t)mid, end = beg + (int64_t)hub.size();
                    auto near = [&](const std::string& w, int64_t from, int64_t expected) { // is the probe of w found where it should be?
                        const int64_t lo = expected - kProbe;
                        return from >= 0 && from + kProbe <= (int64_t)w.size() && lo >= 0 && lo < (int64_t)s.size() && s.substr((size_t)lo, (size_t)(3 * kProbe)).find(w.substr((size_t)from, (size_t)kProbe)) != std::string::npos;
                    };
                    for (const auto& [a, o] : in) for (const auto& [b, p] : ex) {
                        const std::string wa = oriented(a), wb = oriented(b);
                        if (near(wa, (int64_t)wa.size() - o - kClear - kProbe, beg - kClear - kProbe) && near(wb, p + kClear, end + kClear)) ev.ul_paths.push_back({(int32_t)(2 * h), a, b, 30.0f, 3u});
                    }
                }
            }
        }
    };
}
static bool explains(const std::vector<ContigRecord>& v, const std::vector<std::string>& genome, size_t n_contigs) { return v.size() == n_contigs && worst(v, genome) == 1; }

// A circle shorter than its reads, which run around it more than once, comes back once, closed and at its length.
static void test_circle_inside_single_reads() {
    carina_ext::TrioYakFilter none;
    for (size_t length : {3000, 8000}) {
        std::mt19937_64 rng(50 + length);
        const std::string chromosome = rand_dna(rng, 200000), circle = rand_dna(rng, length);
        std::string around;
        while (around.size() < length + 15000) around += circle;
        Sample s = sequence(rng, {{chromosome, 25.0, false, 0}});
        for (size_t got = 0; got < 30 * length; ) {
            const size_t len = 9000 + rng() % 6001;
            const std::string r = around.substr(rng() % length, len);
            got += len;
            s.reads.push_back((rng() & 1) ? carina::revcomp_keep_n(r) : r);
        }
        const auto o = assemble(s.reads, none);
        bool closed = false;
        for (const auto& c : o.all_contigs) closed |= c.is_circular && c.seq.size() == length;
        check(o.all_contigs.size() == 2 && closed && explains(o.all_contigs, {chromosome, circle + circle}, 2), "circle_of_" + std::to_string(length) + "_inside_single_reads" + describe(o));
    }
}

static void test_haploid_genomes() {
    std::mt19937_64 rng(1);
    carina_ext::TrioYakFilter none;
    const std::string chr = rand_dna(rng, 300000), ring = rand_dna(rng, 60000);
    const auto o = assemble(sequence(rng, {{chr, 25.0, false, 0}, {ring, 25.0, true, 0}}).reads, none);
    bool circle = false;
    for (const auto& c : o.all_contigs) circle |= c.is_circular && c.seq.size() == ring.size() && pieces(c.seq, {ring + ring}) == 1;
    check(o.all_contigs.size() == 2 && circle && longest(o.all_contigs) > 298000 && worst(o.all_contigs, {chr, ring + ring}) == 1,
          "chromosome_and_circle" + describe(o));
}

// A haploid genome is complete in both haplotype files, even where its replicons resemble each other; the two haplotypes
// of a diploid genome get one file each. The number of reads over a locus tells the two apart, parents are not needed.
static void test_haplotype_files() {
    std::mt19937_64 rng(33);
    carina_ext::TrioYakFilter none;
    const std::string chr = rand_dna(rng, 300000), other = mutate(rng, chr, 0.005);
    const std::string cousin = mutate(rng, chr.substr(100000, 40000), 0.01) + rand_dna(rng, 20000);
    const auto o = assemble(sequence(rng, {{chr, 30.0, false, 0}, {cousin, 30.0, true, 0}}).reads, none);
    check(explains(o.all_contigs, {chr, cousin + cousin}, 2) && total(o.hap1_contigs) > 355000 && total(o.hap2_contigs) > 355000 && total(o.primary_contigs) > 355000,
          "haploid_genome_in_both_haplotype_files" + describe(o) + " haplotype files " + std::to_string(total(o.hap1_contigs)) + " " + std::to_string(total(o.hap2_contigs)) + " primary " + std::to_string(total(o.primary_contigs)));
    const auto d = assemble(sequence(rng, {{chr, 15.0, false, 1}, {other, 15.0, false, 2}}).reads, none);
    check(explains(d.all_contigs, {chr, other}, 2) && d.hap1_contigs.size() == 1 && d.hap2_contigs.size() == 1 && d.primary_contigs.size() == 1,
          "diploid_genome_one_haplotype_per_file" + describe(d) + " haplotype files " + std::to_string(total(d.hap1_contigs)) + " " + std::to_string(total(d.hap2_contigs)) + " primary " + std::to_string(total(d.primary_contigs)));
}

static void test_repeat_between_chromosomes_stays_open() {
    std::mt19937_64 rng(2);
    carina_ext::TrioYakFilter none;
    const std::string A = rand_dna(rng, 80000), B = rand_dna(rng, 80000), C = rand_dna(rng, 80000), D = rand_dna(rng, 80000), R = rand_dna(rng, 40000);
    const std::string g1 = A + R + B, g2 = C + R + D; // no read spans R: A-R-B, C-R-D and A-R-D, C-R-B explain the reads equally well
    const auto o = assemble(sequence(rng, {{g1, 25.0, false, 0}, {g2, 25.0, false, 0}}).reads, none);
    check(worst(o.all_contigs, {g1, g2}) == 1 && total(o.all_contigs) > 350000 && longest(o.all_contigs) < 130000, "repeat_between_chromosomes_not_guessed" + describe(o));
}

// Two genomes of equal length that contain every read equally often cannot be told apart by the reads: the graph stays
// open. Ultra-long reads decide, for either of the two.
static void check_two_readings(const std::string& name, uint64_t seed, const std::vector<Molecule>& genome, const std::vector<std::string>& one, size_t n_one, const std::vector<std::string>& other, size_t n_other) {
    carina_ext::TrioYakFilter none;
    std::mt19937_64 rng(seed);
    const auto reads = sequence(rng, genome).reads;
    const auto o = assemble(reads, none), a = assemble(reads, none, votes_along(one)), b = assemble(reads, none, votes_along(other));
    check(o.all_contigs.size() > std::max(n_one, n_other) && worst(o.all_contigs, one) == 1 && worst(o.all_contigs, other) == 1, name + "_stays_open" + describe(o));
    check(explains(a.all_contigs, one, n_one), name + "_follows_long_reads" + describe(a));
    check(explains(b.all_contigs, other, n_other), name + "_follows_long_reads_to_the_other_form" + describe(b));
}

static void test_repeats_that_no_read_spans() {
    std::mt19937_64 rng(2);
    const std::string A = rand_dna(rng, 80000), B = rand_dna(rng, 80000), C = rand_dna(rng, 80000), R = rand_dna(rng, 40000);
    check_two_readings("repeat_within_a_chromosome", 21, {{A + R + B + R + C, 25.0, false, 0}}, {A + R + B + R + C}, 1, {A + R + C, B + R + B + R}, 2);
    check_two_readings("tandem_duplication", 22, {{A + R + R + B, 25.0, false, 0}}, {A + R + R + B}, 1, {A + R + B, R + R + R}, 2);
    check_two_readings("plasmid_with_a_repeat_of_the_chromosome", 23, {{A + R + B, 25.0, false, 0}, {C + R, 25.0, true, 0}}, {A + R + B, C + R + C + R}, 2, {A + R + C + R + B}, 1);
    check_two_readings("two_circles_with_a_common_repeat", 24, {{A + B + R, 25.0, true, 0}, {C + R, 25.0, true, 0}}, {A + B + R + A + B + R, C + R + C + R}, 2, {A + B + R + C + R + A + B + R + C + R}, 1);
}

static double share_found(const std::vector<std::string>& truth, const std::vector<ContigRecord>& contigs);

// Three chromosomes share one element of 9.1 kb. In chromosome 1 no read spans it, and the overlaps between reads that
// enter and leave it there were lost. Its arms then end: they are not joined to those of the other chromosomes at the price
// of the reads that span the element there, and these chromosomes stay whole. (Where no read spans it, the joins that are
// left are as likely as the true ones; such genomes tell nothing.)
static void test_lost_overlaps_make_no_false_join() {
    enum Second { kNone, kWithoutElement, kWithElement }; // haplotype
    struct Setting { double depth; int shortest, longest; Second second; };
    int n = 0, joined = 0, whole = 0, chromosomes = 0;
    for (const Setting& w : {Setting{18.0, 11000, 14000, kNone}, Setting{30.0, 9000, 15000, kNone}, Setting{18.0, 11000, 14000, kWithoutElement}, Setting{18.0, 11000, 14000, kWithElement}}) for (uint64_t seed = 1; seed <= 4; ++seed) {
        std::mt19937_64 rng(seed * 977 + 5);
        constexpr size_t kArm = 120000, kElement = 9100, kSeen = 400; // unique bases that show on either side: fewer may hang over an overlap
        const std::string element = rand_dna(rng, kElement);
        std::vector<std::string> arm;
        for (int i = 0; i < 6; ++i) arm.push_back(rand_dna(rng, kArm));
        std::vector<Molecule> genome;
        for (size_t c = 0; c < 3; ++c) genome.push_back({arm[2 * c] + element + arm[2 * c + 1], w.depth, false, 0});
        const std::string version = mutate(rng, element, 0.005);
        if (w.second != kNone) for (size_t c = 0; c < 3; ++c) genome.push_back({mutate(rng, arm[2 * c], 0.005) + (w.second == kWithElement ? version : "") + mutate(rng, arm[2 * c + 1], 0.005), w.depth, false, 1});
        const size_t with_element = w.second == kWithElement ? 6 : 3;
        auto place = [&](const std::string& r, size_t c) { const size_t p = genome[c].seq.find(r); return p != std::string::npos ? p : genome[c].seq.find(carina::revcomp_keep_n(r)); };
        auto spans = [&](const std::string& r, size_t c, size_t margin) { const size_t p = place(r, c); return p != std::string::npos && p + margin < kArm && p + r.size() > kArm + kElement + margin; };
        std::vector<std::string> reads;
        std::vector<int> seen(6, 0);
        for (const std::string& r : sequence(rng, genome, w.shortest, w.longest).reads) {
            if (spans(r, 0, 0) || (with_element == 6 && spans(r, 3, 0))) continue;
            reads.push_back(r);
            for (size_t c = 0; c < with_element; ++c) seen[c] += spans(r, c, kSeen);
        }
        bool tells = true;
        for (size_t c = 0; c < with_element; ++c) tells = tells && (c % 3 == 0 || seen[c] > 0);
        if (!tells) continue;
        ++n;
        carina_ext::TrioYakFilter none;
        const auto o = assemble(reads, none, nullptr, [&](const std::vector<std::string>& stored, OvlGraph& ovl) {
            std::vector<int> side; // of the element in chromosome 1: the read enters it (1) or leaves it (2)
            for (const std::string& r : stored) {
                size_t p = place(r, 0);
                if (p == std::string::npos && with_element == 6) p = place(r, 3);
                side.push_back(p == std::string::npos || p >= kArm + kElement || p + r.size() <= kArm ? 0 : p < kArm ? 1 : 2);
            }
            auto& d = ovl.dovetails;
            d.erase(std::remove_if(d.begin(), d.end(), [&](const OvlEdge& x) { return side[x.u] && side[x.v] && side[x.u] != side[x.v]; }), d.end());
        });
        auto holds = [&](const ContigRecord& c, const std::string& s) { return c.seq.find(s) != std::string::npos || c.seq.find(carina::revcomp_keep_n(s)) != std::string::npos; };
        bool bad = false;
        for (const auto& contig : o.all_contigs) {
            std::vector<size_t> arms; // 2 kb in the middle of an arm: no two haplotypes have them in common
            for (size_t m = 0; m < genome.size(); ++m) for (const bool right : {false, true}) if (holds(contig, genome[m].seq.substr(right ? genome[m].seq.size() - kArm / 2 : kArm / 2, 2000))) arms.push_back(2 * m + (right ? 1 : 0));
            for (size_t a : arms) bad = bad || (a / 2) % 3 != (arms[0] / 2) % 3;
            for (size_t c = 0; c < with_element; ++c) if (c % 3 != 0) whole += std::count(arms.begin(), arms.end(), 2 * c) && std::count(arms.begin(), arms.end(), 2 * c + 1);
        }
        joined += bad;
        chromosomes += (int)with_element / 3 * 2;
    }
    check(joined == 0 && whole == chromosomes, "lost_overlaps_make_no_false_join " + std::to_string(joined) + " of " + std::to_string(n) + " genomes with one; " + std::to_string(whole) + " of " + std::to_string(chromosomes) + " other chromosomes whole");
}

// An element has left the chromosome in part of the cells: some reads cross the scar, some the joint of the free circle.
// They agree with each other and with no walk, and yet the chromosome is complete with the element in it once.
static void test_excised_elements_do_not_break_the_chromosome() {
    int whole = 0, n = 0;
    double least = 1.0;
    for (const double share : {0.05, 0.10, 0.15}) for (uint64_t seed = 0; seed < 3; ++seed, ++n) {
        std::mt19937_64 rng(5200 + 10 * seed + (uint64_t)(100.0 * share));
        const std::string a = rand_dna(rng, 90000), e = rand_dna(rng, 24000), b = rand_dna(rng, 110000), f = rand_dna(rng, 14000), c = rand_dna(rng, 60000);
        const std::string chromosome = a + e + b + f + c;
        const double most = 90.0 * (1.0 - 2.0 * share), few = 90.0 * share;
        const std::vector<Molecule> cells = {{chromosome, most, true, 0}, {a + b + f + c, few, true, 0}, {e, few, true, 0}, {a + e + b + c, few, true, 0}, {f, few, true, 0}};
        carina_ext::TrioYakFilter none;
        const auto o = assemble(sequence(rng, cells, 5000, 11000).reads, none);
        whole += longest(o.all_contigs) > chromosome.size() * 99 / 100 && worst(o.all_contigs, {chromosome + chromosome, a + b + f + c + a + b, e + e + e, a + e + b + c + a, f + f + f}) == 1;
        least = std::min(least, share_found({chromosome}, o.all_contigs));
    }
    check(whole == n && least > 0.99, "excised_elements_do_not_break_the_chromosome " + std::to_string(whole) + " of " + std::to_string(n) + " complete in one contig; least share found " + std::to_string(least));
}

// Haploid: two chromosomes run through the same three repeats with a stretch of their own between them. Nothing tells which
// stretch follows which, and none of them is a second version of another.
static void test_haploid_repeat_cascade_stays_open() {
    size_t settled = 0;
    int most = 0;
    for (uint64_t seed = 0; seed < 5; ++seed) {
        std::mt19937_64 rng(700 + seed);
        std::vector<std::string> r, own;
        for (int i = 0; i < 3; ++i) r.push_back(rand_dna(rng, 25000));
        for (int i = 0; i < 8; ++i) own.push_back(rand_dna(rng, 100000));
        const std::string one = own[0] + r[0] + own[1] + r[1] + own[2] + r[2] + own[3], two = own[4] + r[0] + own[5] + r[1] + own[6] + r[2] + own[7];
        carina_ext::TrioYakFilter none;
        const auto o = assemble(sequence(rng, {{one, 25.0, false, 0}, {two, 25.0, false, 0}}).reads, none);
        settled += o.n_junctions_settled;
        most = std::max(most, worst(o.all_contigs, {one, two}));
    }
    check(settled == 0 && most == 1, "haploid_repeat_cascade_stays_open, settled " + std::to_string(settled) + ", most pieces in a contig " + std::to_string(most));
}

// Reads of one length around a small circle of high abundance share it in pieces shorter than the distance between two of
// their starts. Each piece is passed far more often than it has reads.
static void test_chromosome_beside_a_circle_with_reads_of_one_length() {
    carina_ext::TrioYakFilter none;
    double least = 1.0;
    for (const auto& [size, depth] : {std::make_pair((size_t)12500, 1000.0), std::make_pair((size_t)16600, 600.0)}) {
        std::mt19937_64 rng(size);
        const std::string chromosome = rand_dna(rng, 150000), circle = rand_dna(rng, size);
        const auto o = assemble(sequence(rng, {{chromosome, 25.0, false, 0}, {circle, depth, true, 0}}, 12000, 12000).reads, none);
        least = std::min({least, share_found({chromosome}, o.all_contigs), share_found({circle}, o.all_contigs)});
    }
    check(least > 0.99, "chromosome_beside_a_circle_with_reads_of_one_length, least share found " + std::to_string(least));
}

// Ultra-long reads (0.5 % errors) through the real aligner: two copies in tandem, or one copy and a circle of the other.
static std::string write_long_reads(std::mt19937_64& rng, const std::string& molecule, bool circular, int n, size_t len) {
    static int serial = 0;
    const std::string path = tmp_dir() + "/ul_" + std::to_string(serial++) + ".fa";
    std::ofstream f(path);
    std::string s = molecule;
    while (circular && s.size() < molecule.size() + len) s += molecule;
    for (int i = 0; i < n; ++i) {
        const size_t room = circular ? molecule.size() : s.size() - std::min(len, s.size()) + 1;
        const std::string r = mutate(rng, s.substr(rng() % room, len), 0.005);
        f << ">r" << i << "\n" << ((i & 1) ? carina::revcomp_keep_n(r) : r) << "\n";
    }
    return path;
}
static void test_long_reads_through_a_tandem() {
    std::mt19937_64 rng(77);
    const std::string A = rand_dna(rng, 55000), H = rand_dna(rng, 35000), B = rand_dna(rng, 55000);
    UnitigGraphView g;
    for (const auto& [seq, copies] : {std::make_pair(A, CopyClass::ONE_N), std::make_pair(H, CopyClass::TWO_N), std::make_pair(B, CopyClass::ONE_N)}) {
        UnitigView u;
        u.id = (int32_t)g.unitigs.size();
        u.seq = seq;
        u.copy_class = copies;
        g.unitigs.push_back(u);
    }
    for (const auto& [a, b] : {std::make_pair(0, 2), std::make_pair(2, 2), std::make_pair(2, 4)}) { g.links.push_back({a, b, 0}); if (a != b) g.links.push_back({b ^ 1, a ^ 1, 0}); else g.links.push_back({b ^ 1, a ^ 1, 0}); }
    auto votes = [&](const std::vector<std::string>& files) {
        PhaseEvidence ev;
        align_ul_to_graph(files, g, ev, 2);
        std::set<std::tuple<int32_t, int32_t, int32_t>> v;
        for (const auto& x : ev.ul_paths) v.insert({x.h_ou, x.in_ou, x.out_ou});
        for (const auto& f : files) std::filesystem::remove(f);
        return v;
    };
    using V = std::set<std::tuple<int32_t, int32_t, int32_t>>;
    const V tandem = votes({write_long_reads(rng, A + H + H + B, false, 16, 110000)}), single = votes({write_long_reads(rng, A + H + B, false, 16, 80000)});
    auto text = [](const V& v) { std::string s; for (const auto& [h, a, b] : v) s += " " + std::to_string(h) + ":" + std::to_string(a) + ">" + std::to_string(b); return s; };
    check(tandem == V{{2, 0, 2}, {2, 2, 4}} && single == V{{2, 0, 4}}, "long_reads_through_a_tandem votes" + text(tandem) + " |" + text(single));
}

// A, H, L, H reversed, B: the segment L between two inverted copies of H fits in either orientation.
static void test_inverted_repeat_stays_open() {
    std::mt19937_64 rng(25);
    carina_ext::TrioYakFilter none;
    const std::string A = rand_dna(rng, 80000), L = rand_dna(rng, 60000), B = rand_dna(rng, 80000), H = rand_dna(rng, 40000);
    const std::string one = A + H + L + carina::revcomp_keep_n(H) + B, other = A + H + carina::revcomp_keep_n(L) + carina::revcomp_keep_n(H) + B;
    const auto o = assemble(sequence(rng, {{one, 25.0, false, 0}}).reads, none);
    check(worst(o.all_contigs, {one}) == 1 && worst(o.all_contigs, {other}) == 1 && total(o.all_contigs) > 250000, "inverted_repeat_stays_open" + describe(o));
}

// A plasmid that is there ten times, one molecule in ten another version of it: with a stretch of its own, or without one. The
// circle that most have comes back closed, and what the others have is not lost. The same units in tandem are no circle.
static void test_circle_with_versions() {
    carina_ext::TrioYakFilter none;
    std::string wrong;
    for (int kind : {0, 1, 2}) {
        std::mt19937_64 rng(77 + (uint64_t)kind);
        const std::string chromosome = rand_dna(rng, 150000), ring = rand_dna(rng, 60000), left = rand_dna(rng, 60000), right = rand_dna(rng, 60000);
        const std::string other = ring.substr(0, 30000) + (kind == 0 ? mutate(rng, ring.substr(30000, 3000), 0.03) + ring.substr(33000) : ring.substr(33000));
        std::string array = left;
        for (int k = 0; k < 10; ++k) array += k == 5 ? other : ring;
        array += right;
        std::vector<Molecule> input{{chromosome, 25.0, false, 0}};
        if (kind < 2) {
            input.push_back({ring, 225.0, true, 0});
            input.push_back({other, 25.0, true, 0});
        } else input.push_back({array, 25.0, false, 0});
        const auto sample = sequence(rng, input);
        const auto o = assemble(sample.reads, none);
        bool circle = false, version = false;
        for (const auto& c : o.all_contigs) {
            circle |= c.is_circular && c.seq.size() == ring.size() && pieces(c.seq, {ring + ring}) == 1;
            version |= pieces(c.seq, {ring + ring}) > 1 && pieces(c.seq, {other + other}) == 1;
        }
        const bool right_ones = worst(o.all_contigs, {chromosome, ring + ring, other + other, array}) == 1;
        if (!right_ones || (kind < 2 ? !circle || !version || o.all_contigs.size() > 4 : o.n_circular > 0)) wrong += " kind " + std::to_string(kind) + ":" + describe(o) + (right_ones ? "" : " (a wrong one)");
    }
    check(wrong.empty(), "circle_with_versions" + wrong);
}

static void test_circle_with_a_dead_end() {
    std::mt19937_64 rng(11);
    carina_ext::TrioYakFilter none;
    const std::string ring = rand_dna(rng, 90000);
    auto sm = sequence(rng, {{ring, 25.0, true, 0}});
    sm.reads.push_back(ring.substr(30000, 7000) + rand_dna(rng, 6000)); // one chimeric read hangs off the circle
    const auto o = assemble(sm.reads, none);
    check(o.all_contigs.size() == 1 && o.n_circular == 1 && o.all_contigs[0].seq.size() == ring.size() && pieces(o.all_contigs[0].seq, {ring + ring}) == 1, "circle_with_a_dead_end" + describe(o));
}

static void test_repeat_with_spanning_reads_is_crossed() {
    std::mt19937_64 rng(3);
    carina_ext::TrioYakFilter none;
    const std::string A = rand_dna(rng, 80000), B = rand_dna(rng, 80000), C = rand_dna(rng, 80000), R = rand_dna(rng, 6000);
    const std::string g = A + R + B + R + C;
    const auto o = assemble(sequence(rng, {{g, 25.0, false, 0}}).reads, none);
    check(o.all_contigs.size() == 1 && worst(o.all_contigs, {g}) == 1 && longest(o.all_contigs) > 250000, "spanned_repeat_crossed" + describe(o));
}

// A bacterium beside three times as much DNA of other organisms that is read twice: the contigs are the bacterium's. A plasmid that is
// read as seldom is one as well where there is no foreign DNA.
static void test_foreign_dna_is_no_contig() {
    std::mt19937_64 rng(77);
    carina_ext::TrioYakFilter none;
    const std::string chromosome = rand_dna(rng, 200000), plasmid = rand_dna(rng, 30000);
    std::vector<Molecule> sample{{chromosome, 40.0, true, 0}};
    for (int k = 0; k < 20; ++k) sample.push_back({rand_dna(rng, 30000), 2.0, false, 0});
    const auto dirty = assemble(sequence(rng, sample).reads, none), clean = assemble(sequence(rng, {{chromosome, 40.0, true, 0}, {plasmid, 5.0, true, 0}}).reads, none);
    check(explains(dirty.all_contigs, {chromosome + chromosome}, 1) && explains(clean.all_contigs, {chromosome + chromosome, plasmid + plasmid}, 2), "foreign_dna_is_no_contig" + describe(dirty) + " |" + describe(clean));
}

// Two haplotypes with 20 kb in common, of which one was read only around it: it ends on both sides. Nothing tells which of the walks into
// the common part goes on as which out of it. The chromosome that goes on is written in one piece, not in two that end in the other's ends.
static void test_dead_ends_are_one_walk() {
    carina_ext::TrioYakFilter none;
    int whole = 0, n = 0;
    std::string text;
    for (uint64_t seed = 0; seed < 10; ++seed, ++n) {
        std::mt19937_64 rng(5200 + seed);
        const std::string a = rand_dna(rng, 160000), part = mutate(rng, a.substr(45000, 25000), 0.005) + a.substr(70000, 20000) + mutate(rng, a.substr(90000, 25000), 0.005);
        const std::string b = rand_dna(rng, 300000), c = mutate(rng, b, 0.005); // the genome is diploid
        const auto o = assemble(sequence(rng, {{a, 20.0, false, 1}, {part, 20.0, false, 2}, {b.substr(0, 150000), 20.0, false, 1}, {c.substr(0, 150000), 20.0, false, 2}, {b.substr(150000), 20.0, false, 1}, {c.substr(150000), 20.0, false, 2}}).reads, none);
        whole += longest(o.all_contigs) > 155000 && longest(o.primary_contigs) > 155000;
        text += " " + std::to_string(longest(o.all_contigs) / 1000);
    }
    check(whole == n, "dead_ends_are_one_walk: longest contigs (kb)" + text);
}

// Two haplotypes that are alike but for one or two places. Nothing but the reads at these places tells that there are two:
// everything else has the coverage of one chromosome walked once. Half of the reads there are no artefact.
static void test_haplotypes_that_differ_in_one_place() {
    carina_ext::TrioYakFilter none;
    int n = 0, kept = 0, wrong = 0;
    std::string text;
    for (const size_t places : {size_t{1}, size_t{2}}) for (const double depth : {12.0, 20.0, 30.0}) for (uint64_t seed = 0; seed < 2; ++seed) {
        std::mt19937_64 rng(3100 + seed);
        const std::string a = rand_dna(rng, 600000);
        std::string b = a;
        std::vector<size_t> at;
        for (size_t k = 0; k < places; ++k) {
            at.push_back((2 * k + 1) * a.size() / (2 * places));
            b.replace(at.back() - 1000, 2000, mutate(rng, a.substr(at.back() - 1000, 2000), 0.02));
        }
        const auto o = assemble(sequence(rng, {{a, depth, false, 1}, {b, depth, false, 2}}).reads, none);
        auto has = [&](const std::string& w) { return std::any_of(o.all_contigs.begin(), o.all_contigs.end(), [&](const ContigRecord& c) { return c.seq.find(w) != std::string::npos || c.seq.find(carina::revcomp_keep_n(w)) != std::string::npos; }); };
        bool both = true;
        for (size_t p : at) for (const std::string* h : std::initializer_list<const std::string*>{&a, &b}) both = both && has(h->substr(p - 1000, 2000));
        ++n;
        kept += both;
        wrong += o.primary_contigs.size() != 1 || longest(o.primary_contigs) + 5000 < a.size();
        text += " " + std::to_string(o.all_contigs.size()) + (both ? "" : "(one lost)");
    }
    check(kept == n && wrong == 0, "haplotypes_that_differ_in_one_place: both versions kept in " + std::to_string(kept) + " of " + std::to_string(n) + ", primary not in one piece " + std::to_string(wrong) + "; contigs" + text);
}

// A repeat longer than the reads that one chromosome passes twice (a tandem duplication, with or without other sequence
// between the copies). The reads fit as well a chromosome that passes it once and a circle of the rest. In a genome with
// several chromosomes that have ends, and without circles in their number, the first is taken, and the place is listed.
static void test_repeat_passed_twice_by_one_chromosome() {
    carina_ext::TrioYakFilter none;
    int n = 0, whole = 0, listed = 0, primary = 0, wrong = 0;
    std::string text;
    for (const size_t between : {size_t{0}, size_t{25000}, size_t{60000}}) for (uint64_t seed = 0; seed < 3; ++seed) {
        std::mt19937_64 rng(400 + between + seed);
        const std::string a = rand_dna(rng, 90000), h = rand_dna(rng, 30000), l = rand_dna(rng, between), b = rand_dna(rng, 80000);
        const std::string chromosome = a + h + l + h + b;
        std::vector<Molecule> genome{{chromosome, 20.0, false, 0}};
        std::vector<std::string> all{chromosome};
        for (int i = 0; i < 8; ++i) { all.push_back(rand_dna(rng, 60000)); genome.push_back({all.back(), 20.0, false, 0}); }
        const auto o = assemble(sequence(rng, genome).reads, none);
        const auto places = locate_unphased_joins(o);
        ++n;
        wrong += worst(o.all_contigs, all) != 1 || worst(o.primary_contigs, all) != 1;
        const bool in_one = longest(o.all_contigs) > chromosome.size() - 1000;
        whole += in_one;
        listed += in_one ? !places.empty() && places[0].loop : std::any_of(o.primary_walks[0].begin(), o.primary_walks[0].end(), [](const PrimaryPiece& p) { return p.again; });
        primary += longest(o.primary_contigs) > chromosome.size() - 1000;
        text += " " + std::to_string(longest(o.all_contigs)) + "/" + std::to_string(longest(o.primary_contigs));
    }
    check(wrong == 0 && whole >= 5 && primary >= 8 && listed >= primary, "repeat_passed_twice_by_one_chromosome: wrong " + std::to_string(wrong) + ", in one contig " + std::to_string(whole) + ", in one primary contig " + std::to_string(primary) + ", listed " + std::to_string(listed) + " of " + std::to_string(n) + "; longest" + text);
    for (const size_t between : {size_t{0}, size_t{25000}, size_t{60000}}) {
        std::mt19937_64 rng(400 + between);
        const std::string a = rand_dna(rng, 90000), h = rand_dna(rng, 30000), l = rand_dna(rng, between), b = rand_dna(rng, 80000);
        const std::string chromosome = a + h + l + h + b, other = mutate(rng, a + h + b, 0.005); // the other haplotype has one copy only
        const auto d = assemble(sequence(rng, {{chromosome, 15.0, false, 1}, {other, 15.0, false, 2}}).reads, none);
        check(explains(d.all_contigs, {chromosome, other}, 2) && total(d.all_contigs) > chromosome.size() + other.size() - 2000, "tandem_in_one_haplotype, " + std::to_string(between) + " bases between" + describe(d));
    }
}

// A repeat that one chromosome passes more than twice: with the same sequence between the passages every time, or in tandem.
// How often is told by the number of reads only.
static void test_repeat_passed_many_times_by_one_chromosome() {
    carina_ext::TrioYakFilter none;
    struct Array { size_t repeat, between, passages; };
    for (const Array& t : {Array{30000, 25000, 3}, Array{30000, 25000, 4}, Array{4000, 0, 12}, Array{6000, 0, 20}}) {
        int n = 0, whole = 0, near = 0, wrong = 0, listed = 0;
        std::string text;
        for (uint64_t seed = 0; seed < 3; ++seed) {
            std::mt19937_64 rng(700 + seed);
            const std::string a = rand_dna(rng, 90000), h = rand_dna(rng, t.repeat), l = rand_dna(rng, t.between), b = rand_dna(rng, 80000);
            std::string chromosome = a + h, longer;
            for (size_t k = 1; k < t.passages; ++k) chromosome += l + h;
            longer = chromosome;
            for (size_t k = 0; k < t.passages; ++k) longer += l + h; // any number of passages up to twice as many is the right order
            chromosome += b;
            longer += b;
            std::vector<Molecule> genome{{chromosome, 25.0, false, 0}};
            std::vector<std::string> all{longer, a + h + l + h + b};
            for (int i = 0; i < 8; ++i) { all.push_back(rand_dna(rng, 60000)); genome.push_back({all.back(), 25.0, false, 0}); }
            const auto o = assemble(sequence(rng, genome).reads, none);
            ++n;
            const size_t length = longest(o.primary_contigs), unit = t.repeat + t.between;
            const double array = (double)(chromosome.size() - a.size() - b.size()), reads = 25.0 * (array - 12000.0) / 12000.0; // that lie within it
            const bool in_one = length > a.size() + b.size() + unit;
            whole += in_one;
            near += in_one && std::abs((double)length - (double)chromosome.size()) < (double)unit + 3.0 * array / std::sqrt(reads);
            wrong += worst(o.all_contigs, all) > (int)t.passages;
            listed += in_one && (!locate_unphased_joins(o).empty() || (o.primary_walks[0].size() > 1 && o.primary_walks[0][0].again));
            text += " " + std::to_string(longest(o.all_contigs)) + "/" + std::to_string(length) + " of " + std::to_string(chromosome.size());
        }
        check(wrong == 0 && whole == n && near == n && listed == n, "repeat_of_" + std::to_string(t.repeat) + "_passed_" + std::to_string(t.passages) + "_times: in one primary contig " + std::to_string(whole) + ", of them as long as the reads can tell " + std::to_string(near) + ", listed " + std::to_string(listed) + ", wrong " + std::to_string(wrong) + " of " + std::to_string(n) + "; longest" + text);
    }
}

// Where circles are at home, or come in other numbers, the same graph says nothing.
static void test_repeat_shared_with_a_circle_stays_open() {
    std::mt19937_64 rng(420);
    carina_ext::TrioYakFilter none;
    const std::string h = rand_dna(rng, 30000), ring = rand_dna(rng, 150000) + h, plasmid = rand_dna(rng, 50000) + h;
    const auto two = assemble(sequence(rng, {{ring, 25.0, true, 0}, {plasmid, 25.0, true, 0}}).reads, none);
    const std::string a = rand_dna(rng, 120000), b = rand_dna(rng, 90000), line = a + h + b, small = rand_dna(rng, 20000) + h;
    const auto many = assemble(sequence(rng, {{line, 20.0, false, 0}, {small, 100.0, true, 0}}).reads, none);
    const std::string c = rand_dna(rng, 100000), d = rand_dna(rng, 100000), p = rand_dna(rng, 60000), q = rand_dna(rng, 60000);
    const auto known = assemble(sequence(rng, {{line, 20.0, false, 0}, {c, 20.0, false, 0}, {d, 20.0, false, 0}, {plasmid, 20.0, true, 0}, {p, 20.0, true, 0}, {q, 20.0, true, 0}}).reads, none);
    check(worst(two.all_contigs, {ring + ring, plasmid + plasmid}) == 1 && worst(many.all_contigs, {line, small + small}) == 1 && worst(known.all_contigs, {line, c, d, plasmid + plasmid, p + p, q + q}) == 1,
          "repeat_shared_with_a_circle_stays_open" + describe(two) + " |" + describe(many) + " |" + describe(known));
}

// The place of a guessed join is found again to the base after bases were lost and gained before it, also in a contig that
// was turned round or starts elsewhere on its circle, and in a repeat of which only one copy is near.
static void test_joins_found_again_after_polishing() {
    std::mt19937_64 rng(61);
    const std::string unit = rand_dna(rng, 3000), a = rand_dna(rng, 40000), stretch = rand_dna(rng, 3000) + unit + unit + rand_dna(rng, 3000), b = rand_dna(rng, 40000);
    AssemblyOutput o;
    o.all_contigs.resize(1);
    o.all_contigs[0].seq = a + stretch + b;
    o.all_layouts.resize(1);
    const int32_t from = (int32_t)a.size(), to = (int32_t)(a.size() + stretch.size());
    o.all_layouts[0].reads = {{7, 0, from, 0, 0, {0, 0}}, {8, from - 5000, to + 4000, 0, 1, {0, 0}}, {9, to, to + 9000, 0, 0, {0, 0}}};
    o.unphased_joins = {{3, 9, 7}}; // the other way round than in the contig
    const auto places = locate_unphased_joins(o);
    bool ok = places.size() == 1 && places[0].beg == from && places[0].end == to && places[0].id == 3;
    std::string polished = a.substr(0, 9000) + a.substr(9040, 20000) + "ACGTTGCA" + a.substr(29040) + stretch + b.substr(0, 100) + b.substr(3100);
    const int64_t shifted = from - 40 + 8;
    auto found = [&](const std::string& seq, bool circular, int64_t beg) {
        ContigPlace p = places.at(0);
        ContigRecord c;
        c.seq = seq;
        c.is_circular = circular;
        relocate(p, c);
        return p.beg == beg && p.end == beg + (int64_t)stretch.size();
    };
    const int64_t n = (int64_t)polished.size();
    ok = ok && found(polished, false, shifted) && found(carina::revcomp_keep_n(polished), false, n - shifted - (int64_t)stretch.size());
    ok = ok && found(polished.substr(5000) + polished.substr(0, 5000), true, shifted - 5000);
    check(ok, "joins_found_again_after_polishing");
}

struct Diploid { std::string h1, h2; };
static Diploid diploid(std::mt19937_64& rng) { // 0.3 % heterozygous, with a 45-kb homozygous stretch no read spans
    const std::string a = rand_dna(rng, 110000), h = rand_dna(rng, 45000), b = rand_dna(rng, 110000);
    return {a + h + b, mutate(rng, a, 0.003) + h + mutate(rng, b, 0.003)};
}

static void test_diploid_with_parents() {
    std::mt19937_64 rng(5);
    const Diploid d = diploid(rng);
    auto trio = hapmers(d.h1, d.h2);
    const auto o = assemble(sequence(rng, {{d.h1, 15.0, false, 1}, {d.h2, 15.0, false, 2}}).reads, trio);
    check(o.hap1_contigs.size() == 1 && o.hap2_contigs.size() == 1 && worst(o.hap1_contigs, {d.h1}) == 1 && worst(o.hap2_contigs, {d.h2}) == 1
          && total(o.hap1_contigs) > 262000 && total(o.hap2_contigs) > 262000 && o.unphased_joins.empty(), "diploid_with_parents" + describe(o));
}

static void test_diploid_without_parents() {
    std::mt19937_64 rng(6);
    const Diploid d = diploid(rng);
    carina_ext::TrioYakFilter none;
    const auto o = assemble(sequence(rng, {{d.h1, 15.0, false, 1}, {d.h2, 15.0, false, 2}}).reads, none);
    // Nothing tells which way continues which across the homozygous stretch: one switch there is the only freedom.
    check(o.all_contigs.size() == 2 && worst(o.all_contigs, {d.h1, d.h2}) <= 2 && total(o.all_contigs) > 524000, "diploid_without_parents" + describe(o));
    // That switch is listed, once in either contig; cut there, both contigs are pieces of one haplotype each.
    const auto places = locate_unphased_joins(o);
    bool ok = places.size() == 2 && places[0].contig != places[1].contig && places[0].id == places[1].id;
    for (const auto& q : places) {
        const std::string& s = o.all_contigs[q.contig].seq;
        for (const int64_t cut : {q.beg, q.end}) ok = ok && pieces(s.substr(0, (size_t)cut), {d.h1, d.h2}) == 1 && pieces(s.substr((size_t)cut), {d.h1, d.h2}) == 1;
    }
    check(ok, "guessed_join_is_listed " + std::to_string(places.size()) + (places.empty() ? "" : " at " + std::to_string(places[0].beg) + "-" + std::to_string(places[0].end)));
}

// Ultra-long reads across the homozygous stretch decide the pairing, in either direction.
static void test_long_reads_phase_a_homozygous_stretch() {
    std::mt19937_64 rng(7);
    const std::string a = rand_dna(rng, 110000), h = rand_dna(rng, 45000), b = rand_dna(rng, 110000), a2 = mutate(rng, a, 0.003), b2 = mutate(rng, b, 0.003);
    const auto reads = sequence(rng, {{a + h + b, 15.0, false, 1}, {a2 + h + b2, 15.0, false, 2}}).reads;
    carina_ext::TrioYakFilter none;
    const std::vector<std::string> cis = {a + h + b, a2 + h + b2}, trans = {a + h + b2, a2 + h + b};
    const auto c = assemble(reads, none, votes_along(cis)), t = assemble(reads, none, votes_along(trans));
    check(explains(c.all_contigs, cis, 2) && explains(t.all_contigs, trans, 2) && c.n_dup_1n_checked == 0 && t.n_dup_1n_checked == 0 && c.unphased_joins.empty() && t.unphased_joins.empty(), "long_reads_phase_a_homozygous_stretch" + describe(c) + " |" + describe(t));
}

static double share_found(const std::vector<std::string>& truth, const std::vector<ContigRecord>& contigs) { // of the 31-mers of `truth`
    std::unordered_set<uint64_t> have;
    auto scan = [](const std::string& s, const auto& f) {
        constexpr uint64_t kMask = (1ULL << 62) - 1ULL;
        uint64_t xf = 0, xr = 0;
        for (size_t i = 0; i < s.size(); ++i) {
            const uint64_t c = (uint64_t)carina::base2code(s[i]) & 3ULL;
            xf = ((xf << 2) | c) & kMask; xr = (xr >> 2) | ((3ULL - c) << 60);
            if (i + 1 >= 31) f(std::min(xf, xr));
        }
    };
    for (const auto& c : contigs) scan(c.seq, [&](uint64_t k) { have.insert(k); });
    size_t n = 0, found = 0;
    for (const auto& s : truth) scan(s, [&](uint64_t k) { ++n; found += have.count(k); });
    return (double)found / (double)std::max<size_t>(1, n);
}

// Error-free linear genomes of any size and number of molecules are complete, with and without stray reads beside them.
static void test_small_linear_genomes_are_complete() {
    carina_ext::TrioYakFilter none;
    int bad = 0, n = 0;
    double least = 1.0;
    for (int stray : {0, 5}) for (uint64_t t = 0; t < 12; ++t, ++n) {
        std::mt19937_64 rng(9000 + t);
        std::vector<Molecule> genome;
        std::vector<std::string> truth;
        const double depth = 15.0 + (double)(rng() % 46);
        for (uint64_t m = 1 + rng() % 6; m > 0; --m) {
            truth.push_back(rand_dna(rng, 12000 + rng() % 100000));
            genome.push_back({truth.back(), depth, false, 0});
        }
        auto sm = sequence(rng, genome);
        for (int i = 0; i < stray; ++i) sm.reads.push_back(rand_dna(rng, 9000 + rng() % 6000));
        const double f = share_found(truth, assemble(sm.reads, none).all_contigs);
        least = std::min(least, f);
        bad += f < 0.99;
    }
    check(bad == 0, "small_linear_genomes_complete " + std::to_string(n - bad) + " of " + std::to_string(n) + ", least share found " + std::to_string(least));
}

// Two unrelated samples in one input give what each of them gives alone.
static void test_two_samples_do_not_disturb_each_other() {
    std::mt19937_64 rng(31);
    carina_ext::TrioYakFilter none;
    const auto a = sequence(rng, {{rand_dna(rng, 150000), 25.0, false, 0}, {rand_dna(rng, 14000), 25.0, false, 0}}).reads;
    const auto b = sequence(rng, {{rand_dna(rng, 90000), 25.0, false, 0}, {rand_dna(rng, 40000), 25.0, true, 0}}).reads;
    std::vector<std::string> both = a;
    both.insert(both.end(), b.begin(), b.end());
    auto lengths = [&](const std::vector<std::vector<std::string>>& runs) {
        std::multiset<size_t> v;
        for (const auto& r : runs) for (const auto& c : assemble(r, none).all_contigs) v.insert(c.seq.size());
        return v;
    };
    check(lengths({a, b}) == lengths({both}), "two_samples_do_not_disturb_each_other");
}

// Homozygous for most of its length, with and without parents.
static void test_mostly_homozygous_diploids_keep_both_haplotypes() {
    std::string found;
    bool ok = true;
    for (double homozygous : {0.0, 0.64, 0.9}) for (bool parents : {false, true}) {
        std::mt19937_64 rng(300);
        std::string h1, h2;
        while (h1.size() < 600000) {
            const std::string x = rand_dna(rng, (size_t)((1.0 - homozygous) * 200000.0)), h = rand_dna(rng, (size_t)(homozygous * 200000.0));
            h1 += x + h;
            h2 += mutate(rng, x, 0.004) + h;
        }
        auto trio = parents ? hapmers(h1, h2) : carina_ext::TrioYakFilter();
        const auto o = assemble(sequence(rng, {{h1, 15.0, false, 1}, {h2, 15.0, false, 2}}).reads, trio);
        const double f = share_found({h1, h2}, o.all_contigs);
        ok &= f > 0.995 && o.all_contigs.size() == 2 && (!parents || worst(o.all_contigs, {h1, h2}) == 1);
        found += " " + std::to_string(f) + " in " + std::to_string(o.all_contigs.size());
    }
    check(ok, "mostly_homozygous_diploids_keep_both_haplotypes" + found);
}

// A circle at fifty times the depth of the chromosome does not set the scale for it.
static void test_chromosome_beside_an_organelle() {
    std::mt19937_64 rng(41);
    carina_ext::TrioYakFilter none;
    const std::string chr = rand_dna(rng, 400000), ring = rand_dna(rng, 16600);
    const auto o = assemble(sequence(rng, {{chr, 30.0, false, 0}, {ring, 1500.0, true, 0}}).reads, none);
    check(share_found({chr, ring}, o.all_contigs) > 0.995 && longest(o.all_contigs) > 398000, "chromosome_beside_an_organelle" + describe(o));
}

// Hi-C contacts between haplotype-specific unitigs phase a genome that is homozygous for three quarters of its length.
static void test_contacts_phase_a_mostly_homozygous_diploid() {
    std::mt19937_64 rng(51);
    std::string h1, h2;
    for (int i = 0; i < 4; ++i) {
        const std::string x = rand_dna(rng, 40000), h = rand_dna(rng, i < 3 ? 120000 : 0);
        h1 += x + h;
        h2 += mutate(rng, x, 0.004) + h;
    }
    const PhaseHook contacts = [&](const UnitigGraphView& g, PhaseEvidence& ev) {
        std::vector<std::pair<int32_t, int>> own; // unitigs of one haplotype only
        for (const auto& u : g.unitigs) {
            auto in = [&](const std::string& h) { return h.find(u.seq) != std::string::npos || h.find(carina::revcomp_keep_n(u.seq)) != std::string::npos; };
            if (in(h1) != in(h2)) own.push_back({u.id, in(h1) ? 1 : 2});
        }
        for (size_t a = 0; a < own.size(); ++a) for (size_t b = a + 1; b < own.size(); ++b) ev.hic_contacts.push_back({own[a].first, own[b].first, own[a].second == own[b].second ? 30.0f : -30.0f, 20u});
    };
    carina_ext::TrioYakFilter none;
    const auto o = assemble(sequence(rng, {{h1, 15.0, false, 1}, {h2, 15.0, false, 2}}).reads, none, contacts);
    check(explains(o.all_contigs, {h1, h2}, 2) && total(o.all_contigs) > h1.size() + h2.size() - 4000, "contacts_phase_a_mostly_homozygous_diploid" + describe(o));
}

static void test_low_coverage_is_kept_and_noise_is_not() {
    std::mt19937_64 rng(8);
    carina_ext::TrioYakFilter none;
    const std::string big = rand_dna(rng, 600000), low = rand_dna(rng, 120000);
    auto sm = sequence(rng, {{big, 30.0, false, 0}, {low, 10.0, false, 0}});
    for (int i = 0; i < 6; ++i) { // chimeric reads and lone reads of foreign DNA
        const size_t a = rng() % 500000, b = rng() % 500000;
        sm.reads.push_back(big.substr(a, 6000) + carina::revcomp_keep_n(big.substr(b, 6000)));
        sm.reads.push_back(rand_dna(rng, 12000));
    }
    const auto o = assemble(sm.reads, none);
    size_t kept = 0;
    for (const auto& c : o.all_contigs) if (pieces(c.seq, {low}) == 1) kept += c.seq.size();
    check(worst(o.all_contigs, {big, low}) == 1 && longest(o.all_contigs) > 595000 && kept > 110000, "low_coverage_kept_noise_dropped" + describe(o));
}

static void test_input_order_and_strand_do_not_matter() {
    std::mt19937_64 rng(9);
    const Diploid d = diploid(rng);
    auto sm = sequence(rng, {{d.h1, 15.0, false, 1}, {d.h2, 15.0, false, 2}});
    carina_ext::TrioYakFilter none;
    auto canon = [](const AssemblyOutput& o) {
        std::vector<std::string> v;
        for (const auto* contigs : {&o.all_contigs, &o.primary_contigs}) for (const auto& c : *contigs) v.push_back(std::min(c.seq, carina::revcomp_keep_n(c.seq)));
        std::sort(v.begin(), v.end());
        return v;
    };
    const auto a = canon(assemble(sm.reads, none));
    std::shuffle(sm.reads.begin(), sm.reads.end(), rng);
    for (auto& r : sm.reads) r = carina::revcomp_keep_n(r);
    const auto b = canon(assemble(sm.reads, none));
    check(a == b && a.size() == 3, "order_and_strand_free");
}

static void test_structureless_input() {
    std::mt19937_64 rng(10);
    carina_ext::TrioYakFilter none;
    std::vector<std::string> reads;
    for (int i = 0; i < 400; ++i) reads.push_back(rand_dna(rng, 9000 + rng() % 6000));
    const auto o = assemble(reads, none);
    check(o.all_contigs.empty() && o.primary_contigs.empty(), "random_reads_give_no_contig" + describe(o));
}

// ---------------------------------------------------------------- C. primary contigs
// How many windows of a contig are not where they should be if it is one chromosome told in the words of any of its versions.
// These differ in single bases only, so the first window tells where the others lie. A window in which the contig changes
// from one version to another is in none.
static int astray(const std::string& contig, const std::vector<std::string>& versions) {
    constexpr size_t kWindow = 1000;
    int least = (int)(contig.size() / kWindow) + 1;
    for (const std::string& s : {contig, carina::revcomp_keep_n(contig)}) {
        for (size_t first = 0; first + kWindow <= s.size(); first += kWindow) {
            size_t at = std::string::npos;
            for (const auto& v : versions) if (at == std::string::npos) at = v.find(s.substr(first, kWindow));
            if (at == std::string::npos) continue;
            int n = 0;
            for (size_t k = 0; k + kWindow <= s.size(); k += kWindow) n += std::none_of(versions.begin(), versions.end(), [&](const std::string& v) { return at + k >= first && v.compare(at + k - first, kWindow, s, k, kWindow) == 0; });
            least = std::min(least, n);
            break;
        }
    }
    return least;
}
// The evidence of a chain of places errs as rarely as it says, however many short pieces it has: depth of two loci, drawn at
// random, is taken for one locus at most once in exp(bar) chains. And many short pieces of one locus are enough together.
static void test_evidence_of_a_chain_keeps_its_word() {
    using Engine = carina::v10::detail::StringGraphEngine;
    std::mt19937_64 rng(77);
    constexpr double d = 15.0, bar = 4.0;
    constexpr int kChains = 20000;
    std::string text;
    bool ok = true;
    for (const double haplotypes : {2.0, 3.0}) for (const int pieces : {1, 10, 60}) {
        const double locus = haplotypes * d;
        auto share = [&](double depth) { // of chains whose evidence passes
            std::poisson_distribution<int> reads(depth); // over a piece of one read length
            int passed = 0;
            for (int c = 0; c < kChains; ++c) {
                std::vector<Engine::Meeting> at((size_t)pieces);
                for (int i = 0; i < pieces; ++i) {
                    at[(size_t)i].hub = d - (double)reads(rng) * std::log1p(d / locus);
                    at[(size_t)i].side[1] = d - (double)reads(rng) * std::log1p(d / locus);
                    at[(size_t)i].ways[1] = {2 * i, 2 * i + 1};
                    if (i > 0) at[(size_t)i].ways[0] = {2 * i - 2, 2 * i - 1};
                }
                passed += Engine::at_one_locus(at)[(size_t)(pieces / 2)] > bar;
            }
            return (double)passed / kChains;
        };
        const double wrong = share(locus + d), right = share(locus);
        ok = ok && wrong <= std::exp(-bar) && (pieces < 60 || right > 0.99);
        text += "  " + std::to_string((int)haplotypes) + "x" + std::to_string(pieces) + ": " + std::to_string(wrong) + " / " + std::to_string(right);
    }
    check(ok, "evidence_of_a_chain_keeps_its_word, two loci / one locus taken for one:" + text);
}

// Genomes with more than two haplotypes. Where some or all of them are alike over more than a read nothing tells how they go
// on, and any way through is a genome that may exist: every haplotype is told from end to end, in the words of any of them.
static void test_many_haplotypes_are_told_to_the_end() {
    carina_ext::TrioYakFilter none;
    for (const size_t ploidy : {size_t{3}, size_t{4}}) {
        std::mt19937_64 rng(610 + ploidy);
        const std::string base = rand_dna(rng, 600000);
        std::vector<std::string> versions(ploidy);
        for (size_t at = 0; at < base.size(); at += 60000) { // 60 kb at a time: all differ, all are alike, two are alike
            const std::string piece = base.substr(at, 60000);
            const size_t kind = at / 60000 % 4;
            for (size_t h = 0; h < ploidy; ++h) versions[h] += kind == 1 ? piece : kind == 3 && h == 1 ? versions[0].substr(at, 60000) : mutate(rng, piece, 0.004);
        }
        std::vector<Molecule> genome;
        for (const auto& v : versions) genome.push_back({v, 18.0, false, 0});
        const auto o = assemble(sequence(rng, genome).reads, none);
        int whole = 0, wrong = 0;
        for (const auto& c : o.all_contigs) { whole += c.seq.size() > base.size() - 2000; wrong += astray(c.seq, versions); }
        check(whole == (int)ploidy && o.all_contigs.size() == ploidy && wrong == 0 && !o.unphased_joins.empty(), std::to_string(ploidy) + "_haplotypes_are_told_to_the_end" + describe(o));
    }
}

static std::string describe_primary(const AssemblyOutput& o) {
    std::string s = " primary:";
    for (size_t i = 0; i < o.primary_contigs.size(); ++i) s += " " + std::to_string(o.primary_contigs[i].seq.size()) + "(" + std::to_string(o.primary_walks[i].size()) + ")";
    return s + " of" + describe(o);
}
// Is every chromosome (given as its versions) one primary contig, complete but for `missing` bases, and nothing else there?
static bool once_each(const AssemblyOutput& o, const std::vector<std::vector<std::string>>& chromosomes, size_t missing = 1000) {
    bool ok = o.primary_contigs.size() == chromosomes.size();
    for (const auto& versions : chromosomes) {
        int n = 0;
        for (size_t i = 0; i < o.primary_contigs.size(); ++i) {
            const std::string& s = o.primary_contigs[i].seq;
            n += s.size() + missing >= versions[0].size() && s.size() <= versions[0].size() + 50 && astray(s, versions) < (int)o.primary_walks[i].size();
        }
        ok = ok && n == 1;
    }
    return ok;
}

static void test_primary_holds_every_locus_once() {
    carina_ext::TrioYakFilter none;
    for (const double divergence : {0.0005, 0.005, 0.03}) {
        std::mt19937_64 rng(300 + (uint64_t)(1e5 * divergence));
        const std::string a = rand_dna(rng, 250000), b = rand_dna(rng, 150000), a2 = mutate(rng, a, divergence), b2 = mutate(rng, b, divergence);
        const auto o = assemble(sequence(rng, {{a, 15.0, false, 1}, {a2, 15.0, false, 2}, {b, 15.0, false, 1}, {b2, 15.0, false, 2}}).reads, none);
        check(once_each(o, {{a, a2}, {b, b2}}) && total(o.all_contigs) > 790000, "primary_holds_every_locus_once at " + std::to_string(divergence) + describe_primary(o));
    }
}

// Every haplotype is broken somewhere, but nowhere all of them.
static void test_primary_walks_on_where_a_haplotype_ends() {
    carina_ext::TrioYakFilter none;
    for (const int haplotypes : {2, 3}) {
        std::mt19937_64 rng(310 + (uint64_t)haplotypes);
        const std::string first = rand_dna(rng, 400000);
        std::vector<std::string> versions{first}, reads;
        std::vector<Molecule> genome{{first, 15.0, false, 1}};
        for (int h = 1; h < haplotypes; ++h) { versions.push_back(mutate(rng, first, 0.005)); genome.push_back({versions.back(), 15.0, false, h + 1}); }
        const Sample all = sequence(rng, genome);
        for (size_t i = 0; i < all.reads.size(); ++i) {
            const std::string& v = versions[(size_t)all.from[i]];
            size_t p = v.find(all.reads[i]);
            if (p == std::string::npos) p = v.find(carina::revcomp_keep_n(all.reads[i]));
            const size_t gap = 400000 * ((size_t)all.from[i] + 1) / ((size_t)haplotypes + 1);
            if (p > gap || p + all.reads[i].size() <= gap) reads.push_back(all.reads[i]);
        }
        const auto o = assemble(reads, none);
        check(o.all_contigs.size() == 2 * (size_t)haplotypes && once_each(o, {versions}) && o.primary_walks[0].size() > 1, "primary_walks_on_where_a_haplotype_ends, " + std::to_string(haplotypes) + " haplotypes" + describe_primary(o));
    }
}

// One haplotype has 60 kb that the other lacks, and ends before it. The primary contig follows the first one past what only that one has
// and changes to the other then.
static void test_primary_leaves_nothing_out() {
    carina_ext::TrioYakFilter none;
    for (const bool behind : {true, false}) { // the middle of the chromosome, where contigs would be changed otherwise, or in front of it
        std::mt19937_64 rng(330 + (uint64_t)behind);
        const std::string a = rand_dna(rng, behind ? 260000 : 120000), only = rand_dna(rng, 60000), b = rand_dna(rng, behind ? 120000 : 260000), end = rand_dna(rng, 30000);
        const std::string one = a + only + b, two = mutate(rng, a + b, 0.004) + end;
        const auto o = assemble(sequence(rng, {{one, 16.0, false, 1}, {two, 16.0, false, 2}}).reads, none);
        const std::string& s = o.primary_contigs.empty() ? one : o.primary_contigs[0].seq;
        auto has = [&](const std::string& x) { return s.find(x) != std::string::npos || s.find(carina::revcomp_keep_n(x)) != std::string::npos; };
        check(o.all_contigs.size() == 2 && o.primary_contigs.size() == 1 && has(only) && has(end.substr(0, 20000)), std::string("primary_leaves_nothing_out, 60 kb that one haplotype lacks ") + (behind ? "behind" : "in front of") + " the middle" + describe_primary(o));
    }
}

// Two chromosomes have 40 kb in common, inside or at the end of one and the beginning of the other: two loci, not one.
static void test_primary_keeps_loci_apart() {
    carina_ext::TrioYakFilter none;
    for (const bool at_the_ends : {false, true}) {
        std::mt19937_64 rng(320 + (at_the_ends ? 1u : 0u));
        const std::string shared = rand_dna(rng, 40000), copy = mutate(rng, shared, 0.01);
        const std::string a = at_the_ends ? rand_dna(rng, 160000) + shared : rand_dna(rng, 90000) + shared + rand_dna(rng, 70000), b = at_the_ends ? copy + rand_dna(rng, 140000) : rand_dna(rng, 60000) + copy + rand_dna(rng, 80000);
        const std::string a2 = mutate(rng, a, 0.003), b2 = mutate(rng, b, 0.003);
        const auto o = assemble(sequence(rng, {{a, 15.0, false, 1}, {a2, 15.0, false, 2}, {b, 15.0, false, 1}, {b2, 15.0, false, 2}}).reads, none);
        check(once_each(o, {{a, a2}, {b, b2}}), std::string("primary_keeps_loci_apart, common sequence ") + (at_the_ends ? "at the ends" : "inside") + describe_primary(o));
    }
}

// A chromosome only one haplotype has is a locus as well, with parents or without.
static void test_primary_has_the_chromosomes_of_one_haplotype() {
    for (const bool parents : {false, true}) {
        std::mt19937_64 rng(330);
        const std::string a = rand_dna(rng, 200000), a2 = mutate(rng, a, 0.004), x = rand_dna(rng, 160000), y = rand_dna(rng, 90000);
        carina_ext::TrioYakFilter none, known = hapmers(a + y, a2 + x);
        const auto o = assemble(sequence(rng, {{a, 15.0, false, 1}, {a2, 15.0, false, 2}, {x, 15.0, false, 2}, {y, 15.0, false, 1}}).reads, parents ? known : none);
        check(once_each(o, {{a, a2}, {x}, {y}}), std::string("primary_has_the_chromosomes_of_one_haplotype ") + (parents ? "with" : "without") + " parents" + describe_primary(o));
    }
}

// Haploid, with a repeat no read spans: nothing is a second version of anything. The contigs end at the repeat; the primary
// contig passes it twice, which is likelier than a circle beside the chromosome, and still does so once the contigs have
// been polished and turned round.
static void test_haploid_primary() {
    std::mt19937_64 rng(340);
    carina_ext::TrioYakFilter none;
    const std::string r = rand_dna(rng, 30000), genome = rand_dna(rng, 90000) + r + rand_dna(rng, 70000) + r + rand_dna(rng, 80000), circle = rand_dna(rng, 50000);
    auto o = assemble(sequence(rng, {{genome, 25.0, false, 0}, {circle, 25.0, true, 0}}).reads, none);
    const bool open = o.all_contigs.size() > 2 && worst(o.all_contigs, {genome, circle + circle}) == 1;
    bool one = o.primary_contigs.size() == 2 && explains(o.primary_contigs, {genome, circle + circle}, 2) && longest(o.primary_contigs) > genome.size() - 1000 && o.primary_contigs[1].is_circular;
    one = one && o.primary_walks[0].size() == 5;
    const std::string text = describe_primary(o);
    size_t k = 0;
    for (ContigRecord& c : o.all_contigs) {
        c.seq = c.seq.substr(30, c.seq.size() - 60);
        if (k++ % 2) c.seq = carina::revcomp_keep_n(c.seq);
    }
    std::vector<WrittenPiece> pieces;
    if (one) for (PrimaryPiece& p : o.primary_walks[0]) relocate(p, o.all_contigs[p.contig]);
    const std::string again = one ? write_walk(o.primary_walks[0], o.all_contigs, &pieces) : std::string();
    std::vector<JoinRow> rows;
    uint32_t n = 0;
    list_joins({}, pieces, "pri_1", n, rows);
    const bool kept = one && again.size() > genome.size() - 1000 && (genome.find(again) != std::string::npos || genome.find(carina::revcomp_keep_n(again)) != std::string::npos) && rows.size() == 4 && std::all_of(rows.begin(), rows.end(), [](const JoinRow& x) { return std::string_view(x.kind) == "repeat"; });
    check(open && one && kept, "haploid_primary: contigs open " + std::to_string(open) + ", primary in one piece " + std::to_string(one) + ", also after polishing " + std::to_string(kept) + " " + std::to_string(again.size()) + text);
}

static void test_longest_common_sequence() {
    std::mt19937_64 rng(350);
    int bad = 0;
    for (int t = 0; t < 2000; ++t) {
        auto text = [&](size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGTN"[rng() % (t % 2 ? 2u : 5u)]; return s; };
        const std::string a = text(rng() % 24), b = text(rng() % 24);
        size_t longest_there = 0;
        for (size_t i = 0; i < a.size(); ++i) for (size_t n = longest_there + 1; i + n <= a.size() && b.find(a.substr(i, n)) != std::string::npos; ++n) longest_there = n;
        const auto [i, j, n] = longest_common(a, b);
        bad += n != longest_there || a.substr(i, n) != b.substr(j, n);
    }
    check(bad == 0, "longest_common_sequence differing=" + std::to_string(bad));
}

// A primary contig is written from the polished contigs: its pieces are found again after bases were lost and gained and one
// of the contigs was turned round, and the changes between them are listed.
static void test_primary_is_written_from_polished_contigs() {
    std::mt19937_64 rng(360);
    const std::string locus = rand_dna(rng, 90000), other = mutate(rng, locus, 0.01);
    auto part = [](const std::string& s, size_t beg, size_t end) { return s.substr(beg, end - beg); };
    // Contig 0 holds the first 50 kb, contig 1 the last 60 kb on the other strand; the walk changes within 38-44 kb.
    std::vector<ContigRecord> draft(2);
    draft[0].seq = part(locus, 0, 50000);
    draft[1].seq = carina::revcomp_keep_n(part(other, 30000, 90000));
    PrimaryPiece p, q;
    p.contig = 0;
    p.left.contig_len = p.right.contig_len = 50000;
    p.right.beg = 38000;
    p.right.end = 44000;
    q.contig = 1;
    q.turned = true;
    q.left.contig_len = q.right.contig_len = 60000;
    q.right.beg = 90000 - 44000;
    q.right.end = 90000 - 38000;
    std::vector<PrimaryPiece> walk{p, q};
    for (PrimaryPiece& w : walk) for (ContigPlace* x : {&w.left, &w.right}) remember(*x, draft[w.contig].seq);
    const std::string before = write_walk(walk, draft);
    std::vector<ContigRecord> polished = draft;
    polished[0].seq = part(locus, 0, 9000) + part(locus, 9030, 50000);                                      // lost 30 bases
    polished[1].seq = part(other, 30000, 60000) + "ACGTTGCAAT" + part(other, 60000, 90000);                 // gained 10, turned round
    for (PrimaryPiece& w : walk) relocate(w, polished[w.contig]);
    std::vector<WrittenPiece> pieces;
    const std::string after = write_walk(walk, polished, &pieces);
    const std::string expected = part(before, 0, 9000) + part(before, 9030, 60000) + "ACGTTGCAAT" + part(before, 60000, 90000);
    std::vector<JoinRow> rows;
    uint32_t n_changes = 0;
    ContigPlace guessed; // in contig 1, at 70-71 kb of the locus
    guessed.contig = 1;
    guessed.beg = 40010;
    guessed.end = 41010;
    list_joins({guessed}, pieces, "pri_1", n_changes, rows);
    const bool listed = rows.size() == 2 && n_changes == 1 && std::string(rows[0].kind) == "change" && std::string(rows[1].kind) == "join" && rows[0].end - rows[0].beg == pieces[0].common && after.substr((size_t)rows[0].beg, (size_t)pieces[0].common) == before.substr((size_t)rows[0].beg + 30, (size_t)pieces[0].common) && rows[1].beg == 70000 - 30 + 10;
    check(before.size() == 90000 && astray(before, {locus, other}) <= 1 && after == expected && !walk[1].turned && listed, "primary_is_written_from_polished_contigs");
}


static void test_walk_relocation_and_flow_bounds() {
    auto mk_place = [](size_t c, int64_t b, int64_t e, int64_t cl) {
        ContigPlace p;
        p.contig = c; p.beg = b; p.end = e; p.contig_len = cl;
        return p;
    };
    // 1. write_walk(): 3-piece walk with overlapping enter/leave and behind > i + n must stay in-bounds
    {
        std::mt19937_64 rng(2101);
        auto rseq = [&](size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() & 3]; return s; };
        std::vector<ContigRecord> ctgs(3);
        ctgs[0].seq = rseq(2000);
        ctgs[1].seq = rseq(1000);
        ctgs[2].seq = rseq(1000);
        std::vector<PrimaryPiece> w(3);
        w[0].contig = 0; w[0].left = mk_place(0, 0, 0, 2000);     w[0].right = mk_place(0, 1200, 1800, 2000);
        w[1].contig = 1; w[1].left = mk_place(1, 200, 900, 1000); w[1].right = mk_place(1, 0, 500, 1000);
        w[2].contig = 2; w[2].left = mk_place(2, 100, 600, 1000); w[2].right = mk_place(2, 1000, 1000, 1000);
        ctgs[0].seq.replace(1400, 400, ctgs[1].seq.substr(400, 400));
        ctgs[2].seq.replace(200, 200, ctgs[1].seq.substr(100, 200));
        std::vector<WrittenPiece> pc;
        const std::string seq = write_walk(w, ctgs, &pc);
        bool ok = !seq.empty() && pc.size() == 3u;
        for (const auto& wp : pc) {
            ok = ok && (wp.beg >= 0 && wp.beg <= wp.end && wp.end <= (int64_t)ctgs[wp.contig].seq.size());
        }
        check(ok, "walk_write_overlapping_span_no_throw");
    }
    // 2. list_joins(): clamp BED [beg, end) to [0, contig_len] in BOTH primary walk and haplotype contig paths
    {
        std::vector<ContigPlace> places{mk_place(0, 500, 1500, 2000)};
        std::vector<WrittenPiece> pc{{0, false, 0, 1000, 0, 0, false}, {1, false, 0, 100, 1000, 0, false}};
        std::vector<JoinRow> rows;
        uint32_t nc = 0;
        list_joins(places, pc, "pri_0", nc, rows);
        bool ok = !rows.empty();
        for (const auto& r : rows) ok = ok && (r.beg >= 0 && r.beg <= r.end && r.end <= 1100);
        check(ok, "list_joins_bed_clamped_to_contig_len");

        std::vector<JoinRow> hrows;
        list_joins(places, 0, "h1_0", false, 900u, hrows);
        list_joins(places, 0, "h1_0_rc", true, 900u, hrows);
        bool hok = (hrows.size() == 2u && hrows[0].beg == 500 && hrows[0].end == 900 &&
                    hrows[1].beg == 0 && hrows[1].end == 400);
        check(hok, "haplotype_list_joins_bed_clamped");
    }
    // 3. relocate() with known_turned parity + non-palindromic mirroring + inverted repeats + legacy anchors + negative-offset sentinel
    {
        std::mt19937_64 rng(2102);
        auto rseq = [&](size_t n) { std::string s(n, 'A'); for (char& c : s) c = "ACGT"[rng() & 3]; return s; };
        std::string unit_a = rseq(500), unit_b = rseq(500), arr_a, arr_b;
        for (int i = 0; i < 14; ++i) { arr_a += unit_a; arr_b += unit_b; }
        const std::string orig = rseq(6000) + arr_a + rseq(9000) + arr_b + rseq(6000);
        const int64_t L = (int64_t)orig.size(); // 35000
        ContigRecord pol;
        pol.seq = carina::revcomp_keep_n(orig);

        // 3a. Middle piece with BOTH ends in exact tandem arrays + non-palindromic asymmetric intervals [8000,11000) & [24000,27000)
        //     Using known_turned=1 must flip strand AND mirror BOTH unfound intervals accurately!
        PrimaryPiece mid;
        mid.contig = 0;
        mid.left  = mk_place(0, 8000, 11000, L);
        mid.right = mk_place(0, 24000, 27000, L);
        remember(mid.left, orig); remember(mid.right, orig);
        relocate(mid, pol, /*known_turned=*/1);
        check(mid.turned && mid.left.beg == L - 27000 && mid.left.end == L - 24000 &&
              mid.right.beg == L - 11000 && mid.right.end == L - 8000,
              "relocate_middle_tandem_known_parity_and_mirror");

        // 3b. Inverted repeat (9 kb arms): leaving inside one arm on a turned contig must NOT falsely match opposite arm forward
        const std::string arm = rseq(9000);
        const std::string ir_orig = rseq(3000) + arm + rseq(1500) + carina::revcomp_keep_n(arm) + rseq(3500);
        const int64_t Lir = (int64_t)ir_orig.size();
        ContigRecord ir_pol;
        ir_pol.seq = carina::revcomp_keep_n(ir_orig);
        PrimaryPiece ir_first;
        ir_first.contig = 0;
        ir_first.left  = mk_place(0, 0, 0, Lir);
        ir_first.right = mk_place(0, 15000, 19000, Lir);
        remember(ir_first.left, ir_orig); remember(ir_first.right, ir_orig);
        relocate(ir_first, ir_pol, /*known_turned=*/1);
        check(ir_first.turned && ir_first.left.beg == Lir - 19000 && ir_first.left.end == Lir - 15000 &&
              ir_first.right.beg == Lir && ir_first.right.end == Lir,
              "relocate_inverted_repeat_known_parity");

        // 3c. BED ContigPlace join inside an exact tandem repeat on a turned contig: known_turned=1 mirrors [8000,11000) -> [L-11000, L-8000)
        ContigPlace bed_j = mk_place(0, 8000, 11000, L);
        remember(bed_j, orig);
        bool found_j = true;
        const bool turned_j = relocate(bed_j, pol, &found_j, /*known_turned=*/1);
        check(turned_j && !found_j && bed_j.beg == L - 11000 && bed_j.end == L - 8000,
              "relocate_bed_join_tandem_known_parity");

        // 3d. Legacy unknown-strand fallback (known_turned=-1): right-hand contig-end anchor recovers flip & mirrors asymmetric left join!
        PrimaryPiece rtail;
        rtail.contig = 0;
        rtail.left  = mk_place(0, 8000, 11000, L);
        rtail.right = mk_place(0, L, L, L);
        remember(rtail.left, orig); remember(rtail.right, orig);
        relocate(rtail, pol);
        check(rtail.turned && rtail.left.beg == 0 && rtail.left.end == 0 &&
              rtail.right.beg == L - 11000 && rtail.right.end == L - 8000,
              "relocate_legacy_right_end_anchor_and_mirror");

        // 3e. Negative mapped offset near pos 0 after left trim must not collide with not-found sentinel
        const std::string trim_orig = rseq(12000);
        ContigPlace near0 = mk_place(0, 20, 420, 12000);
        remember(near0, trim_orig);
        ContigRecord trimmed;
        trimmed.seq = trim_orig.substr(150); // maps pos 20 -> -130 (negative, still valid hit via inward k-mers!)
        bool found_trim = false;
        const bool turned_trim = relocate(near0, trimmed, &found_trim);
        check(!turned_trim && found_trim && near0.beg == 0 && near0.end == 270,
              "relocate_negative_mapped_offset_not_sentinel");

        // 3f. Circular whole-contig canonicalize_contig flip parity + O(1) whole-contig relocate
        bool cflip = false;
        const std::string cseq = "TTTTTT" + rseq(400) + "GGGGGG";
        const std::string ccan = carina::canonicalize_contig(cseq, true, &cflip);
        const std::string crc = carina::revcomp(cseq);
        const std::string r1 = cseq.substr((size_t)carina::booth_min_rotation(cseq)) + cseq.substr(0, (size_t)carina::booth_min_rotation(cseq));
        const std::string r2 = crc.substr((size_t)carina::booth_min_rotation(crc)) + crc.substr(0, (size_t)carina::booth_min_rotation(crc));
        check(cflip == !(r1 <= r2) && ccan == (cflip ? r2 : r1), "canonicalize_contig_circular_flip_parity");

        PrimaryPiece whole;
        whole.contig = 0;
        whole.left = mk_place(0, 0, 0, (int64_t)cseq.size());
        whole.right = mk_place(0, (int64_t)cseq.size(), (int64_t)cseq.size(), (int64_t)cseq.size());
        ContigRecord crec; crec.seq = ccan; crec.is_circular = true;
        relocate(whole, crec, /*known_turned=*/1);
        check(whole.turned && whole.left.beg == 0 && whole.right.end == (int64_t)ccan.size(),
              "relocate_whole_contig_o1_known_parity");
    }
    // 4. CopyFlowModel::end_at(): low-depth thinned end must never return negative end.length
    {
        CopyFlowInput in;
        CopyFlowUnit u; u.length = 1.0;
        in.units.push_back(u);
        in.listed.push_back({0, 0.0, 1.0, 0.0});
        CopyFlowModel model(in, 1);
        CopyFlowSolution sol;
        sol.depth = 0.5; sol.locus = 0.5; sol.eps = 0.01; sol.alike = 1.0; sol.minor = 0.01; sol.low = 0.0; sol.stop = 0.01;
        sol.share = {1.0}; sol.relative = {1.0}; sol.chimera = {0u};
        sol.walks.copies = {1};
        const auto end = model.end_at(sol, 0);
        check(end.length >= 0.0 && std::isfinite(end.length), "copy_flow_end_length_nonnegative");
    }
}
static void test_overflow_underflow_and_limit_guards() {
    // 1. Wide (__int128) MinCostCirculation prevents signed int64 overflow on chromosome-scale components.
    {
        MinCostCirculation g(200000);
        const int64_t bigc = MinCostCirculation::fixed(100.0, 100.0);
        for (int i = 0; i < 8000; ++i) g.add_arc(i, i + 1, 1, bigc);
        g.add_arc(8000, 0, 1, -bigc * 8001);
        g.solve();
        check(g.flow(0) == 1, "128-bit MinCostCirculation solves 200k-node chain without int64 overflow");
    }
    // 2. Conflicting limit() bounds return false cleanly without std::clamp UB.
    {
        MinCostCirculation g(2);
        const int a = g.add_arc(0, 1, 5, -10);
        g.add_arc(1, 0, 5, 0);
        g.solve();
        check(!g.limit(a, 4, 2), "conflicting limit() bounds return false");
    }
    // 3. Log-space log_other_loci stays finite at high depth (no -log(0.0) = +inf underflow).
    {
        const double lol = CopyFlowModel::log_other_loci(1500.0, 3000.0);
        check(std::isfinite(lol) && lol < -1000.0, "log_other_loci finite at high depth");
        const double ol = CopyFlowModel::other_loci(30.0, 30.0);
        check(std::isfinite(ol) && ol > 0.0 && ol < 1.0, "other_loci finite at normal depth");
    }
    // 4. end_at skips x.share == 1.0 intervals without NaN wipeout of preceding intervals.
    {
        CopyFlowInput in1, in2;
        CopyFlowUnit u; u.length = 10.0; u.total = 30.0; u.n_own = 300;
        in1.units.push_back(u); in2.units.push_back(u);
        in1.listed.push_back({0u, 0.1f, 0.4f, 0.5f});
        in1.listed.push_back({0u, 0.8f, 1.0f, 1.0f});
        in2.listed.push_back({0u, 0.1f, 0.4f, 0.5f});
        CopyFlowModel m1(in1), m2(in2);
        CopyFlowSolution sol;
        sol.depth = 30.0; sol.locus = 30.0; sol.stop = 0.01;
        sol.share = {1.0}; sol.relative = {1.0}; sol.chimera = {0}; sol.walks.copies = {1};
        const double ec1 = m1.end_cost(sol, 0), ec2 = m2.end_cost(sol, 0);
        check(std::isfinite(ec1) && std::abs(ec1 - ec2) < 1e-12, "end_at ignores x.share==1.0 without NaN wipeout");
    }
}


static void test_high_depth_chromosome_beside_1x_fragmented_junk_terminates() {
    // Mutant-proved against v1.2.0 (533ed1b3): stalls indefinitely (>15s) in stand_still()
    // without monotone Lyapunov profile-cost stopping; finishes in <1s on v1.3.0.
    // Uses portable std::mt19937_64 integer modulo draws only (libstdc++ & libc++ identical).
    std::mt19937_64 rng(19);
    CopyFlowInput in;
    in.read_length = 10000.0;
    CopyFlowUnit chr;
    chr.length = 150.0;
    chr.total = 100.0;
    chr.n_own = 15000;
    in.units.push_back(chr);
    CopyFlowEdge loop;
    loop.a = 0; loop.b = 0; loop.overlap = 0.4;
    in.edges.push_back(loop);
    CopyFlowEdge loop_rc;
    loop_rc.a = 1; loop_rc.b = 1; loop_rc.overlap = 0.4;
    in.edges.push_back(loop_rc);

    const int nu = 180;
    uint64_t total_reads = 15000;
    for (int i = 0; i < nu; ++i) {
        CopyFlowUnit u;
        u.length = 1.5 + 0.05 * (double)(rng() % 50);
        u.total = 1.0 + 0.5 * (double)(rng() % 4);
        u.n_own = 1 + (int)(rng() % 3);
        in.units.push_back(u);
        total_reads += (uint64_t)u.n_own;
    }
    const int ne = 53;
    std::vector<std::pair<int, int>> seen_e;
    for (int e = 0; e < ne; ++e) {
        const int ua = 1 + (int)(rng() % nu);
        const int ub = 1 + (int)(rng() % nu);
        if (ua == ub) continue;
        const int sa = (int)(rng() & 1u), sb = (int)(rng() & 1u);
        const int a = 2 * ua + sa, b = 2 * ub + sb;
        const int ra = b ^ 1, rb = a ^ 1;
        auto has = [&](int x, int y) {
            return std::find(seen_e.begin(), seen_e.end(), std::make_pair(x, y)) != seen_e.end();
        };
        if (has(a, b) || has(ra, rb)) continue;
        const double ov = 0.2 + 0.05 * (double)(rng() % 8);
        CopyFlowEdge ed; ed.a = a; ed.b = b; ed.overlap = ov;
        in.edges.push_back(ed); seen_e.push_back({a, b});
        if (ra != a || rb != b) {
            CopyFlowEdge rc; rc.a = ra; rc.b = rb; rc.overlap = ov;
            in.edges.push_back(rc); seen_e.push_back({ra, rb});
        }
    }
    const int nc = 40;
    for (int c = 0; c < nc; ++c) {
        ReadClass rc;
        rc.beg = (uint32_t)in.members.size();
        rc.n_reads = 1u + (uint32_t)(rng() % 4);
        const int m = 2 + (int)(rng() % 3);
        for (int k = 0; k < m; ++k) {
            const int u = 1 + (int)(rng() % nu);
            bool seen = false;
            for (uint32_t p = rc.beg; p < in.members.size(); ++p) {
                if (in.members[p] == u) seen = true;
            }
            if (!seen) in.members.push_back(u);
        }
        rc.end = (uint32_t)in.members.size();
        rc.n_own = 1u;
        if (rc.end > rc.beg) {
            in.classes.push_back(rc);
            total_reads += rc.n_reads;
        }
    }
    in.n_reads = total_reads;
    const CopyFlowSolution sol = CopyFlowModel(in, 2).solve();
    check(sol.n_rounds > 0 && sol.n_rounds < 64, "100x chr + 1x junk terminates cleanly in finite rounds");
    check(sol.walks.copies[0] == 1, "100x chromosome kept at 1 copy beside 1x junk");
    check(sol.depth > 60.0 && sol.depth < 140.0, "100x chromosome depth preserved beside 1x junk");
}

// Where cells grow fast the origin of replication is there three times as often as the terminus. The drift is learned from walks, and none is
// where the coverage is uneven only from one read length to the next, or where a stretch is there half as often as the rest.
static void test_depth_drifts_only_where_it_does() {
    std::mt19937_64 rng(2026);
    std::normal_distribution<double> normal(0.0, 1.0);
    int seen = 0, made_up = 0, off = 0;
    for (int time = 0; time < 80; ++time) {
        const size_t n = 60 + rng() % 200;
        const int kind = time % 4; // 0: from the origin to the terminus and back; 1: even; 2: a third of it half as often; 3: so, but the walks do not know
        std::vector<DepthField::Place> places;
        std::vector<DepthField::Link> links;
        std::vector<double> truth;
        double at = 0.0, whole = 0.0;
        std::vector<double> length;
        std::vector<size_t> begin; // the end of each that comes first
        for (size_t i = 0; i < n; ++i) { begin.push_back(2 * i + rng() % 2); length.push_back(std::exp(normal(rng))); whole += length.back(); }
        for (size_t i = 0; i < n; ++i) {
            const double middle = (at + 0.5 * length[i]) / whole, by_place = kind == 0 ? std::log(3.0) * std::abs(1.0 - 2.0 * middle) : kind >= 2 && middle > 0.3 && middle < 0.6 ? std::log(0.5) : 0.0;
            at += length[i];
            const double mean = 60.0 * length[i] * std::exp(by_place + 0.2 * normal(rng) / std::sqrt(length[i])), reads = (double)std::poisson_distribution<int>(mean)(rng);
            truth.push_back(by_place);
            places.push_back({reads, 60.0 * length[i] * (kind == 2 && by_place < 0.0 ? 0.5 : 1.0), length[i]}); // the walks know how often it is there
            if (i > 0) links.push_back({begin[i - 1] ^ 1, begin[i], 0.5 * (length[i - 1] + length[i])});
        }
        const DepthField field(places, links, std::log(2.0 * 60.0 * whole + 2.0));
        if (kind != 0) { made_up += field.gain > 0.0; continue; }
        seen += field.gain > 0.0;
        for (size_t i = 0; i < n; ++i) off += std::abs(field.ln[i] - truth[i]) > std::log(1.5);
    }
    check(seen == 20 && made_up == 0 && off == 0, "drift_only_where_it_is: seen in " + std::to_string(seen) + " of 20, made up " + std::to_string(made_up) + ", places off by half " + std::to_string(off));
}

// A chromosome with six copies of a repeat that no read spans at its longest is one circle whatever its cells were doing; and where the origin
// is there three times as often its surroundings are not walked twice.
static void test_growing_cells_have_one_chromosome() {
    std::mt19937_64 rng(77);
    int wrong = 0, drifted = 0;
    std::string what;
    for (const double ratio : {1.0, 3.0}) for (int time = 0; time < 2; ++time) {
        const std::string repeat = rand_dna(rng, 5000);
        std::string g;
        for (int i = 0; i < 6; ++i) g += rand_dna(rng, 90000 + rng() % 30000) + mutate(rng, repeat, 0.002);
        const size_t L = g.size();
        const std::string ext = g + g.substr(0, 15000);
        std::vector<std::string> reads;
        std::uniform_real_distribution<double> u(0.0, 1.0);
        for (double got = 0.0; got < 60.0 * (double)L; ) {
            const size_t len = 7000 + rng() % 8001, a = rng() % L;
            const double x = (double)((a + len / 2) % L) / (double)L;
            if (u(rng) > std::pow(ratio, std::abs(1.0 - 2.0 * x)) / ratio) continue;
            got += (double)len;
            const std::string r = mutate(rng, ext.substr(a, len), 0.0005);
            reads.push_back((rng() & 1) ? carina::revcomp_keep_n(r) : r);
        }
        carina_ext::TrioYakFilter none;
        const auto o = assemble(reads, none);
        const bool good = o.all_contigs.size() == 1 && o.n_circular == 1 && o.all_contigs[0].seq.size() + 3000 > L && o.all_contigs[0].seq.size() < L + 3000;
        wrong += !good;
        drifted += o.depth_drift > 0.0 && ratio == 1.0;
        what += " " + std::to_string(o.all_contigs.size()) + "/" + std::to_string(o.n_circular);
    }
    check(wrong == 0 && drifted == 0, "growing_cells_have_one_chromosome: contigs/circles" + what + ", drift made up " + std::to_string(drifted));
}

// Three paralogs, each on both chromosomes of a pair, and no parent, contact or read ties one contig to another. Of each the two versions go
// to different haplotypes. That is known from the words that these two alone have, in the same order; most words are in all six.
static void test_alleles_of_paralogs_go_to_both_haplotypes() {
    int wrong = 0, whole = 0;
    std::string note;
    for (int time = 0; time < 6; ++time) {
        std::mt19937_64 rng(4100 + time);
        const std::string first = rand_dna(rng, 90000), rest = rand_dna(rng, 420000);
        std::vector<Molecule> g;
        for (size_t p = 0; p < 4; ++p) {
            // Who only balances the lengths of the haplotypes, the longest first, puts both versions of the second and the third together.
            constexpr size_t kLengths[4][2] = {{90000, 50000}, {80000, 75000}, {60000, 58000}, {420000, 420000}};
            const std::string one = p == 3 ? rest : mutate(rng, first, 0.006);
            for (int h = 0; h < 2; ++h) g.push_back({mutate(rng, one, 0.002).substr(0, kLengths[p][h]), 18.0, false, h});
        }
        carina_ext::TrioYakFilter none;
        const auto o = assemble(sequence(rng, g).reads, none);
        std::vector<std::unordered_set<std::string>> words(g.size());
        for (size_t m = 0; m < g.size(); ++m) for (size_t i = 0; i + 41 <= g[m].seq.size(); ++i) words[m].insert(g[m].seq.substr(i, 41));
        std::array<std::array<size_t, 4>, 2> in{};
        for (int f = 0; f < 2; ++f) for (const auto& c : f == 0 ? o.hap1_contigs : o.hap2_contigs) {
            size_t best = 0, most = 0;
            for (size_t m = 0; m < g.size(); ++m) {
                size_t n = 0;
                for (const std::string& s : {c.seq, carina::revcomp_keep_n(c.seq)}) for (size_t i = 0; i + 41 <= s.size(); i += 41) n += words[m].contains(s.substr(i, 41));
                if (n > most) { most = n; best = m; }
            }
            in[(size_t)f][best / 2] += c.seq.size();
        }
        note += " " + std::to_string(o.all_contigs.size()) + ":";
        for (size_t p = 0; p < 4; ++p) {
            ++whole;
            wrong += 2 * std::min(in[0][p], in[1][p]) < g[2 * p + 1].seq.size();
            note += (p ? "," : "") + std::to_string(in[0][p]) + "/" + std::to_string(in[1][p]);
        }
    }
    check(wrong == 0, "alleles_of_paralogs_go_to_both_haplotypes: both versions in one file " + std::to_string(wrong) + " of " + std::to_string(whole) + ";" + note);
}

int main() {
    test_depth_drifts_only_where_it_does();
    test_growing_cells_have_one_chromosome();
    test_alleles_of_paralogs_go_to_both_haplotypes();
    test_solver_is_exact();
    test_solver_starts_from_the_last_solution();
    test_solver_has_no_orientation();
    test_depth_is_found();
    test_noisy_reads_do_not_double_a_genome();
    test_foreign_islands();
    test_foreign_dna_is_no_contig();
    test_nothing_real_is_an_artefact();
    test_short_circle_is_walked_once();
    test_degenerate_inputs();
    test_circle_inside_single_reads();
    test_haploid_genomes();
    test_haplotype_files();
    test_small_linear_genomes_are_complete();
    test_two_samples_do_not_disturb_each_other();
    test_chromosome_beside_an_organelle();
    test_repeat_between_chromosomes_stays_open();
    test_repeats_that_no_read_spans();
    test_lost_overlaps_make_no_false_join();
    test_haploid_repeat_cascade_stays_open();
    test_excised_elements_do_not_break_the_chromosome();
    test_chromosome_beside_a_circle_with_reads_of_one_length();
    test_long_reads_through_a_tandem();
    test_inverted_repeat_stays_open();
    test_circle_with_versions();
    test_circle_with_a_dead_end();
    test_repeat_with_spanning_reads_is_crossed();
    test_dead_ends_are_one_walk();
    test_haplotypes_that_differ_in_one_place();
    test_repeat_passed_twice_by_one_chromosome();
    test_repeat_passed_many_times_by_one_chromosome();
    test_repeat_shared_with_a_circle_stays_open();
    test_evidence_of_a_chain_keeps_its_word();
    test_many_haplotypes_are_told_to_the_end();
    test_joins_found_again_after_polishing();
    test_diploid_with_parents();
    test_diploid_without_parents();
    test_mostly_homozygous_diploids_keep_both_haplotypes();
    test_long_reads_phase_a_homozygous_stretch();
    test_contacts_phase_a_mostly_homozygous_diploid();
    test_low_coverage_is_kept_and_noise_is_not();
    test_input_order_and_strand_do_not_matter();
    test_structureless_input();
    test_longest_common_sequence();
    test_primary_is_written_from_polished_contigs();
    test_primary_holds_every_locus_once();
    test_primary_walks_on_where_a_haplotype_ends();
    test_primary_leaves_nothing_out();
    test_primary_keeps_loci_apart();
    test_primary_has_the_chromosomes_of_one_haplotype();
    test_haploid_primary();
    test_walk_relocation_and_flow_bounds();
    test_overflow_underflow_and_limit_guards();
    test_high_depth_chromosome_beside_1x_fragmented_junk_terminates();
    std::cout << (g_failed ? "FAILED " + std::to_string(g_failed) : std::string("ALL PASS")) << "\n";
    return g_failed ? 1 : 0;
}
