#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <numeric>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace carina::v10 {

// =============================================================================
// Copy-Number Flow: the most likely set of walks through a unitig graph
//
// A genome is a set of walks. If x_u is the number of times all walks together traverse unitig u, f_e the number of
// times they use overlap e and s the number of walk ends at a unitig end, then at BOTH ends of every unitig
//     sum_e f_e + s = x_u.
// Among all such flows the one of maximum likelihood is taken. Reads start evenly along the walks (a Poisson process), so
//     -log P(reads | walks) = depth * W - sum_u N_u ln x_u + const,
// with W the total length of all walks in mean read lengths and N_u the reads on unitig u, each of which can come from
// any of its x_u traversals. A contained read is shared by all unitigs that can explain it, in proportion to their
// copies. Overlap lengths enter through W alone. The rest are rare events with rates learned from the solution:
//   * walk ends: a molecule ends at one in so many read ends, or no read continues the walk (e^-depth);
//   * artefacts: an unused unitig is one artefact event (rate eps per read) that explains all k reads left without
//                another explanation, the further ones with probability rho each. Of two versions of a place the
//                artefact is by definition the one that fewer reads show, so rho is at most 1/2. Reads that connect what
//                no walk connects and that no more others contradict are no version of a place. Either each is a chimera,
//                an event of its own that joins two places at random. That a second one joins the same two, or that one
//                joins two copies of a repeat exactly in step, is a coincidence: one in the number of all places. Or they
//                stem from a molecule of which there are few copies (a subclone, an excised circle): a single event,
//                after which any share of the coverage is as likely as any other;
//   * places of reduced coverage (see CopyFlowModel::once).
// For given rates every term is convex in the flow, so the optimum is a minimum-cost circulation on the network in which
// every unitig can be read on both strands.
// =============================================================================

// Minimum-cost circulation with integral capacities and costs (cost-scaling push-relabel; exact). An arc costs the same
// for every unit, or `first` for the first one and `linear - gain * ln(j / (j - 1))` for the j-th (never less than the
// one before), which stands for any number of parallel arcs.
class MinCostCirculation {
public:
    struct Convex {
        int64_t first = 0;
        double linear = 0.0, gain = 0.0, cap = 0.0; // nats; the cost of a unit is cut off at +-cap
    };
    static int64_t fixed(double nats, double cap) { return (int64_t)std::llround(std::clamp(nats, -cap, cap) * kNat); }

    __extension__ using Wide = __int128;
    static Wide wide_abs(Wide x) noexcept { return x < 0 ? -x : x; }

    explicit MinCostCirculation(int32_t n_nodes) : n_(n_nodes), scale_((Wide)n_nodes + 1) {}

    int32_t add_arc(int32_t from, int32_t to, int32_t most, int64_t cost) {
        arcs_.push_back({from, to, 0, most, cost, -1});
        return (int32_t)arcs_.size() - 1;
    }
    int32_t add_arc(int32_t from, int32_t to, int32_t most, const Convex& cost) {
        arcs_.push_back({from, to, 0, most, cost.first, (int32_t)convex_.size()});
        convex_.push_back(cost);
        return (int32_t)arcs_.size() - 1;
    }

    void solve() {
        build_residual();
        Wide eps = 1; // below 1 / n on the original costs the flow is optimal: costs are scaled by n + 1
        for (const auto& a : arcs_) {
            eps = std::max(eps, wide_abs((Wide)a.cost) * scale_);
            if (a.convex >= 0) for (int32_t j : {2, a.most}) if (j <= a.most) eps = std::max(eps, wide_abs(marginal(convex_[(size_t)a.convex], j)));
        }
        constexpr int64_t kScaleStep = 8; // runtime only: epsilon divisor per phase
        do {
            eps = std::max<Wide>(1, eps / kScaleStep);
            refine(eps);
            const Wide base = price_.back(); // only differences matter: keep the numbers small
            for (auto& p : price_) p -= base;
        } while (eps > 1);
    }

    // Narrows the flow a linear arc may carry after solve() and restores the optimum: what has to move takes the cheapest
    // way through the residual network. False if there is none.
    bool limit(int32_t arc, int32_t least, int32_t most) {
        auto& a = arcs_[(size_t)arc];
        const size_t p = (size_t)pos_[(size_t)arc], q = (size_t)rev_[p];
        const int32_t f = flow(arc);
        const int32_t nl = std::max(a.least, least), nm = std::min(a.most, most);
        if (nl > nm) return false;
        a.least = nl; a.most = nm;
        const int32_t now = std::clamp(f, a.least, a.most); // a linear arc: its unit cost stays
        res_[p] = a.most - now;
        res_[q] = now - a.least;
        for (int32_t k = now; k < f; ++k) if (!reroute(a.from, a.to)) return false;
        for (int32_t k = f; k < now; ++k) if (!reroute(a.to, a.from)) return false;
        return true;
    }

    int32_t flow(int32_t arc) const { return arcs_[(size_t)arc].most - res_[(size_t)pos_[(size_t)arc]]; }
    int64_t cost() const { // of the flow found, in fixed-point nats
        Wide sum = 0;
        for (size_t i = 0; i < arcs_.size(); ++i) {
            const auto& a = arcs_[i];
            const int32_t f = flow((int32_t)i);
            if (a.convex < 0) sum += (Wide)f * (Wide)a.cost;
            else for (int32_t j = 1; j <= f; ++j) sum += marginal(convex_[(size_t)a.convex], j) / scale_;
        }
        return (int64_t)sum;
    }

private:
    static constexpr double kNat = 67108864.0; // fixed-point resolution of one nat (2^26)
    struct Arc { int32_t from, to, least, most; int64_t cost; int32_t convex; };
    int32_t n_ = 0;
    Wide scale_ = 1;
    std::vector<Arc> arcs_;
    std::vector<Convex> convex_;
    // Residual network: res_ units may still pass; law_ is -1 for a linear arc, else 2 * convex arc + (1 if backwards).
    std::vector<int64_t> off_, pos_, rev_, cur_, excess_;
    std::vector<Wide> cost_, price_;
    std::vector<int32_t> to_, res_, law_;

    Wide marginal(const Convex& c, int32_t j) const {
        if (j <= 1) return (Wide)c.first * scale_;
        return (Wide)std::max(c.first, fixed(c.linear - c.gain * std::log((double)j / (double)(j - 1)), c.cap)) * scale_;
    }
    // Units of a convex arc that cost less than `limit` each.
    int32_t below(int32_t arc_law, int32_t most, Wide limit) const {
        const Convex& c = convex_[(size_t)(arc_law >> 1)];
        int32_t lo = 0, hi = most;
        while (lo < hi) {
            const int32_t mid = lo + (hi - lo + 1) / 2;
            if (marginal(c, mid) < limit) lo = mid; else hi = mid - 1;
        }
        return lo;
    }
    // Moves `amount` units along a residual arc; cost_ always holds the cost of the next unit in either direction.
    void move(int64_t a, int64_t amount) {
        const int64_t b = rev_[(size_t)a];
        res_[(size_t)a] -= (int32_t)amount;
        res_[(size_t)b] += (int32_t)amount;
        const int32_t law = law_[(size_t)a];
        if (law >= 0) price_convex(convex_[(size_t)(law >> 1)], (law & 1) ? b : a);
    }
    void price_convex(const Convex& c, int64_t forward) {
        const int64_t backward = rev_[(size_t)forward];
        const int32_t f = res_[(size_t)backward]; // its flow
        cost_[(size_t)forward] = marginal(c, f + 1);
        cost_[(size_t)backward] = -marginal(c, f);
    }
    int64_t room(int64_t a, Wide limit) const { // units that cost less than `limit` each
        const int32_t law = law_[(size_t)a], left = res_[(size_t)a], back = res_[(size_t)rev_[(size_t)a]];
        if (law < 0) return left;
        return (law & 1) ? left - below(law, left + back, 1 - limit) : below(law, left + back, limit) - back;
    }

    void build_residual() {
        const size_t m = arcs_.size();
        off_.assign((size_t)n_ + 1, 0);
        for (const auto& a : arcs_) { ++off_[(size_t)a.from + 1]; ++off_[(size_t)a.to + 1]; }
        for (int32_t v = 0; v < n_; ++v) off_[(size_t)v + 1] += off_[(size_t)v];
        to_.resize(2 * m); res_.resize(2 * m); law_.resize(2 * m); rev_.resize(2 * m); cost_.resize(2 * m); pos_.resize(m);
        std::vector<int64_t> fill(off_.begin(), off_.end() - 1);
        for (size_t i = 0; i < m; ++i) {
            const auto& a = arcs_[i];
            const int64_t p = fill[(size_t)a.from]++, q = fill[(size_t)a.to]++;
            pos_[i] = p;
            to_[(size_t)p] = a.to;   res_[(size_t)p] = a.most; cost_[(size_t)p] = (Wide)a.cost * scale_;  rev_[(size_t)p] = q;
            to_[(size_t)q] = a.from; res_[(size_t)q] = 0;      cost_[(size_t)q] = -(Wide)a.cost * scale_; rev_[(size_t)q] = p;
            law_[(size_t)p] = a.convex < 0 ? -1 : 2 * a.convex;
            law_[(size_t)q] = a.convex < 0 ? -1 : 2 * a.convex + 1;
        }
        price_.assign((size_t)n_, 0);
        excess_.assign((size_t)n_, 0);
        cur_.assign((size_t)n_, 0);
    }

    // Sends one more unit from `source` to `sink` at the least cost. No reduced cost is below -1, true costs are multiples
    // of n + 1 and no path has more than n arcs, so with one added to every arc the shortest path is the cheapest one.
    bool reroute(int32_t source, int32_t sink) {
        constexpr Wide kFar = (Wide(1) << 120);
        std::vector<Wide> dist((size_t)n_, kFar);
        std::vector<int64_t> via((size_t)n_, -1);
        std::vector<int32_t> reached;
        std::priority_queue<std::pair<Wide, int32_t>, std::vector<std::pair<Wide, int32_t>>, std::greater<>> queue;
        dist[(size_t)source] = 0;
        queue.push({0, source});
        while (!queue.empty() && queue.top().second != sink) {
            const auto [d, v] = queue.top();
            queue.pop();
            if (d > dist[(size_t)v]) continue;
            reached.push_back(v);
            for (int64_t a = off_[(size_t)v]; a < off_[(size_t)v + 1]; ++a) {
                if (res_[(size_t)a] <= 0) continue;
                const int32_t w = to_[(size_t)a];
                const Wide dw = d + cost_[(size_t)a] + price_[(size_t)v] - price_[(size_t)w] + 1;
                if (dw < dist[(size_t)w]) { dist[(size_t)w] = dw; via[(size_t)w] = a; queue.push({dw, w}); }
            }
        }
        if (dist[(size_t)sink] == kFar) return false;
        for (int32_t v : reached) price_[(size_t)v] += dist[(size_t)v] - dist[(size_t)sink];
        for (int32_t v = sink; v != source; v = to_[(size_t)rev_[(size_t)via[(size_t)v]]]) move(via[(size_t)v], 1);
        return true;
    }

    // Lowers all prices at once so that a chain of paying arcs leads from every node with excess to one that lacks flow
    // (runtime only): searches backwards from those, where an arc of reduced cost c is floor(c / eps) + 1 >= 0 long. Nodes
    // beyond the last one with excess move together with it.
    void lower_prices(Wide eps) {
        constexpr Wide kFar = (Wide(1) << 120);
        std::vector<Wide> dist((size_t)n_, kFar);
        std::priority_queue<std::pair<Wide, int32_t>, std::vector<std::pair<Wide, int32_t>>, std::greater<>> queue;
        size_t waiting = 0;
        for (int32_t v = 0; v < n_; ++v) {
            if (excess_[(size_t)v] < 0) { dist[(size_t)v] = 0; queue.push({0, v}); }
            waiting += excess_[(size_t)v] > 0;
        }
        Wide last = 0;
        while (waiting > 0 && !queue.empty()) {
            const auto [d, w] = queue.top();
            queue.pop();
            if (d > dist[(size_t)w]) continue;
            last = d;
            waiting -= excess_[(size_t)w] > 0;
            for (int64_t b = off_[(size_t)w]; b < off_[(size_t)w + 1]; ++b) {
                const int64_t a = rev_[(size_t)b]; // from v to w
                if (res_[(size_t)a] <= 0) continue;
                const int32_t v = to_[(size_t)b];
                const Wide c = cost_[(size_t)a] + price_[(size_t)v] - price_[(size_t)w], dv = d + (c < 0 ? Wide(0) : c / eps + 1);
                if (dv < dist[(size_t)v]) { dist[(size_t)v] = dv; queue.push({dv, v}); }
            }
        }
        for (int32_t v = 0; v < n_; ++v) price_[(size_t)v] -= eps * std::min(dist[(size_t)v], last);
    }

    void refine(Wide eps) {
        std::vector<int32_t> queue;
        size_t head = 0;
        auto push = [&](int32_t v, int64_t a, int64_t amount) {
            const int32_t w = to_[(size_t)a];
            move(a, amount);
            excess_[(size_t)v] -= amount;
            const bool was_idle = excess_[(size_t)w] <= 0;
            excess_[(size_t)w] += amount;
            return was_idle && excess_[(size_t)w] > 0;
        };
        auto pays = [&](int32_t v, int64_t a) { return res_[(size_t)a] > 0 && cost_[(size_t)a] < price_[(size_t)to_[(size_t)a]] - price_[(size_t)v]; };
        for (int32_t v = 0; v < n_; ++v) {
            cur_[(size_t)v] = off_[(size_t)v];
            for (int64_t a = off_[(size_t)v]; a < off_[(size_t)v + 1]; ++a) {
                if (pays(v, a)) push(v, a, room(a, price_[(size_t)to_[(size_t)a]] - price_[(size_t)v]));
            }
        }
        for (int32_t v = 0; v < n_; ++v) if (excess_[(size_t)v] > 0) queue.push_back(v);
        int64_t relabels = 0; // since the last time all prices were lowered
        while (head < queue.size()) {
            if (relabels >= n_) {
                lower_prices(eps);
                std::copy(off_.begin(), off_.end() - 1, cur_.begin());
                relabels = 0;
            }
            const int32_t v = queue[head++];
            if (head > (size_t)1 << 20 && head * 2 > queue.size()) {
                queue.erase(queue.begin(), queue.begin() + (ptrdiff_t)head);
                head = 0;
            }
            while (excess_[(size_t)v] > 0) {
                if (cur_[(size_t)v] == off_[(size_t)v + 1]) {
                    Wide best = -(Wide(1) << 120);
                    for (int64_t a = off_[(size_t)v]; a < off_[(size_t)v + 1]; ++a) {
                        if (res_[(size_t)a] > 0) best = std::max(best, price_[(size_t)to_[(size_t)a]] - cost_[(size_t)a]);
                    }
                    price_[(size_t)v] = best - eps;
                    cur_[(size_t)v] = off_[(size_t)v];
                    ++relabels;
                    continue;
                }
                const int64_t a = cur_[(size_t)v];
                if (pays(v, a)) {
                    const int64_t e = excess_[(size_t)v], amount = e == 1 ? 1 : std::min<int64_t>(e, room(a, price_[(size_t)to_[(size_t)a]] - price_[(size_t)v]));
                    if (push(v, a, amount)) queue.push_back(to_[(size_t)a]);
                } else {
                    ++cur_[(size_t)v];
                }
            }
        }
    }
};

struct CopyFlowUnit {
    double length = 0.0;    // in mean read lengths: reads expected on it at depth 1 if it were a molecule of its own
    double total = 0.0;     // total depth: all reads over it, whether they agree with it or not
    int32_t n_own = 0;      // its own (non-contained) reads: nothing else explains them
    double label = 0.0;     // cost of naming the haplotype of a walk through it (nats, at most ln 2)
    double sites = 1.0;     // at which its reads differ from those that contradict them
};
struct CopyFlowEdge {
    int32_t a = 0, b = 0;   // oriented unitigs (2 * unit + strand): a is followed by b
    double overlap = 0.0;   // sequence they share, in mean read lengths
    double conflict = 0.0;  // parental k-mers: cost of one haplotype for both unitigs instead of one for each (nats)
    uint64_t tie = 0;       // strand-symmetric identity used only to break exact ties
};
// Contained reads grouped by the set of unitigs that can explain them.
struct ReadClass {
    uint32_t beg = 0, end = 0; // slice of CopyFlowInput::members
    uint32_t n_reads = 0;
};
struct CopyFlowInput {
    std::vector<CopyFlowUnit> units;
    std::vector<CopyFlowEdge> edges;
    std::vector<ReadClass> classes;
    std::vector<int32_t> members;
    uint64_t n_reads = 0;   // all reads offered to the graph
    double read_length = 1.0; // of a mean read, in bases
    // Two exits lie on top of each other by this length. Do both unitigs have the same sequence there? If not, one of them
    // is the end of a read that the overlaps let hang over.
    std::function<bool(size_t, size_t, double)> same = [](size_t, size_t, double length) { return length > 0.0; };
    // The unitigs that hold reads which contradict a unitig, and how many reads over it these stand for.
    std::function<std::vector<std::pair<size_t, double>>(size_t)> contradicted_by = [](size_t) { return std::vector<std::pair<size_t, double>>(); };
    // Overlaps (in mean read lengths) at an exit of which the index lists a share only, sorted; none given: it lists all.
    struct Listed { int32_t exit = 0; double from = 0.0, to = 0.0, share = 0.0; };
    std::vector<Listed> listed;
    std::vector<double> residuals;
    std::vector<double> places; // per overlap: how often its sequence occurs in the reads (0 or none given: not known)
};
struct WalkCosts {              // in nats
    std::vector<double> first;   // first traversal of every unitig, against leaving it out
    std::vector<double> next;    // any further one, before the reads it explains
    std::vector<double> reads;   // reads seen: the j-th traversal costs next - reads * ln(j / (j - 1))
    std::vector<int32_t> guess;  // how many traversals to look at first (runtime only)
    double traversal(size_t u, int32_t j) const { return j <= 1 ? first[u] : std::max(first[u], next[u] - reads[u] * std::log((double)j / (double)(j - 1))); }
    std::vector<double> edge;    // one use of every overlap
    std::vector<double> end;     // one walk end at every oriented unitig exit
    std::vector<int32_t> copies; // when given, condition on these exact traversal counts
};
struct WalkSolution {
    std::vector<int32_t> copies; // per unitig
    std::vector<int32_t> flow;   // per edge
    int64_t n_ends = 0;
    int32_t n_unbalanced = 0;    // overlaps whose number of uses had to be rounded
};
struct CopyFlowSolution {
    WalkSolution walks;
    double depth = 0.0;          // single-copy depth
    double locus = 0.0;          // total depth of one locus: median over the sequence walked
    double eps = 0.5, rho = 0.5; // artefact events per read; chance that one more read shares an artefact
    double minor = 0.0;          // molecules of few copies per read
    double low = 0.5;            // chance that a unitig received less than the average coverage
    double stop = 0.0;           // chance that a molecule ends at a given read end
    double length = 0.0;         // of all walks, in mean read lengths
    std::vector<double> share;   // coverage of every unitig relative to the average
    std::vector<uint8_t> chimera; // unitigs that are chimeras unless they are walked (see CopyFlowModel::find_chimeras)
    double cost = 0.0;           // negative log-likelihood (nats)
    int n_rounds = 0;
};

// The cheapest set of walks for given costs.
class WalkSolver {
public:
    WalkSolver(int32_t n_units, const std::vector<CopyFlowEdge>& edges) : U_(n_units), edges_(edges) {
        // Connected components are independent problems (the end node conserves flow automatically).
        std::vector<int32_t> comp((size_t)U_);
        for (int32_t u = 0; u < U_; ++u) comp[(size_t)u] = u;
        auto find = [&](int32_t x) {
            while (comp[(size_t)x] != x) { comp[(size_t)x] = comp[(size_t)comp[(size_t)x]]; x = comp[(size_t)x]; }
            return x;
        };
        for (const auto& e : edges_) {
            const int32_t p = find(e.a >> 1), q = find(e.b >> 1);
            if (p != q) comp[(size_t)std::max(p, q)] = std::min(p, q);
        }
        uorder_.resize((size_t)U_);
        eorder_.resize(edges_.size());
        local_.assign((size_t)U_, 0);
        for (int32_t u = 0; u < U_; ++u) { comp[(size_t)u] = find(u); uorder_[(size_t)u] = u; }
        for (size_t i = 0; i < edges_.size(); ++i) eorder_[i] = (int32_t)i;
        auto comp_of_edge = [&](int32_t e) { return comp[(size_t)(edges_[(size_t)e].a >> 1)]; };
        std::stable_sort(uorder_.begin(), uorder_.end(), [&](int32_t a, int32_t b) { return comp[(size_t)a] < comp[(size_t)b]; });
        std::stable_sort(eorder_.begin(), eorder_.end(), [&](int32_t a, int32_t b) { return comp_of_edge(a) < comp_of_edge(b); });
        for (size_t u = 0, e = 0; u < uorder_.size(); ) {
            const int32_t c = comp[(size_t)uorder_[u]];
            Span s{u, u, e, e};
            while (s.u1 < uorder_.size() && comp[(size_t)uorder_[s.u1]] == c) { local_[(size_t)uorder_[s.u1]] = (int32_t)(s.u1 - u); ++s.u1; }
            while (s.e1 < eorder_.size() && comp_of_edge(eorder_[s.e1]) == c) ++s.e1;
            spans_.push_back(s);
            u = s.u1; e = s.e1;
        }
    }
    WalkSolver(int32_t, std::vector<CopyFlowEdge>&&) = delete; // the edges are kept by reference

    WalkSolution solve(const WalkCosts& cost, [[maybe_unused]] int n_threads) const {
        WalkSolution sol;
        sol.copies.assign((size_t)U_, 0);
        sol.flow.assign(edges_.size(), 0);
        int64_t ends = 0;
        int32_t unbalanced = 0;
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 16) reduction(+:ends, unbalanced)
        for (size_t si = 0; si < spans_.size(); ++si) solve_span(spans_[si], cost, sol, ends, unbalanced);
        sol.n_ends = ends;
        sol.n_unbalanced = unbalanced;
        return sol;
    }

    // The same where unitig `u` lies only: replaces that part of `sol`.
    void solve_around(size_t u, const WalkCosts& cost, WalkSolution& sol) const {
        int64_t ends = 0;
        int32_t unbalanced = 0;
        for (const Span& s : spans_) if (std::find(uorder_.begin() + (ptrdiff_t)s.u0, uorder_.begin() + (ptrdiff_t)s.u1, (int32_t)u) != uorder_.begin() + (ptrdiff_t)s.u1) solve_span(s, cost, sol, ends, unbalanced);
    }

private:
    struct Span { size_t u0, u1, e0, e1; };
    int32_t U_;
    const std::vector<CopyFlowEdge>& edges_;
    std::vector<int32_t> uorder_, eorder_, local_;
    std::vector<Span> spans_;

    void solve_span(const Span& s, const WalkCosts& cost, WalkSolution& sol, int64_t& ends, int32_t& unbalanced) const {
        constexpr int64_t kTieMask = 65535; // ties are broken below 0.001 nat
        const int32_t nu = (int32_t)(s.u1 - s.u0);
        auto unit = [&](int32_t i) { return (size_t)uorder_[s.u0 + (size_t)i]; };
        auto edge = [&](size_t k) { return (size_t)eorder_[k]; };
        // A unitig can always be walked on its own at the price of two walk ends, and a walk can always be cut in two at
        // that price. A traversal that gains more is certain and one that costs more is excluded, however large the
        // number: cutting costs off just beyond two ends changes no optimum and keeps the arithmetic far from overflow.
        double cap = 0.0;
        for (int32_t i = 0; i < nu; ++i) cap = std::max({cap, cost.end[2 * unit(i)], cost.end[2 * unit(i) + 1]});
        cap = 2.0 * cap + 1.0;
        auto fixed = [&](double nats) { return MinCostCirculation::fixed(nats, cap); };
        // Nodes: entry and exit of each oriented unitig, plus one hub where walks start and end.
        const int32_t hub = 4 * nu;
        auto node = [&](int32_t ou) { return 2 * local_[(size_t)(ou >> 1)] + (ou & 1); };
        std::vector<int32_t> most; // traversals allowed
        for (int32_t i = 0; i < nu; ++i) most.push_back(cost.copies.empty() ? cost.guess[unit(i)] : std::max(1, cost.copies[unit(i)]));
        constexpr int32_t kNoLimit = 1 << 24; // more than any genome repeats a sequence; keeps sums in range
        auto network = [&] {
            MinCostCirculation net(4 * nu + 1);
            int64_t all = 1;
            for (int32_t v = 0; v < 2 * nu; ++v) { // arcs 0 .. 2 nu - 1: every unitig on both strands
                const size_t u = unit(v >> 1);
                // A fixed traversal can always start and end at this unitig
                // for less than cap. Charging -cap makes every one present.
                if (!cost.copies.empty()) {
                    net.add_arc(2 * v, 2 * v + 1, most[(size_t)(v >> 1)], fixed(cost.copies[u] > 1 ? -cap : cost.first[u]));
                    all += most[(size_t)(v >> 1)];
                    continue;
                }
                MinCostCirculation::Convex c;
                c.first = fixed(cost.first[u]); c.linear = cost.next[u]; c.gain = cost.reads[u]; c.cap = cap;
                net.add_arc(2 * v, 2 * v + 1, most[(size_t)(v >> 1)], c);
                all += most[(size_t)(v >> 1)];
            }
            const int32_t any = (int32_t)std::min<int64_t>(all, 1 << 30);
            for (int32_t v = 0; v < 2 * nu; ++v) { // arcs 2 nu .. 6 nu - 1: starts and ends
                const size_t ou = 2 * unit(v >> 1) + (size_t)(v & 1);
                net.add_arc(hub, 2 * v, any, fixed(cost.end[ou ^ 1]));
                net.add_arc(2 * v + 1, hub, any, fixed(cost.end[ou]));
            }
            for (size_t k = s.e0; k < s.e1; ++k) { // arcs from 6 nu on: every overlap on both strands
                const auto& e = edges_[edge(k)];
                const int64_t c = fixed(cost.edge[edge(k)]) + (int64_t)(e.tie & (uint64_t)kTieMask);
                const int32_t uses = e.a == (e.b ^ 1) ? 0 : any; // an end that overlaps itself joins nothing
                net.add_arc(2 * node(e.a) + 1, 2 * node(e.b), uses, c);
                net.add_arc(2 * node(e.b ^ 1) + 1, 2 * node(e.a ^ 1), uses, c);
            }
            net.solve();
            return net;
        };
        // The number of traversals has no limit, but small ones make the search fast. All costs are convex: an optimum in
        // which no unitig is at its limit is the optimum without any. Otherwise those that are get more room.
        MinCostCirculation net = network();
        while (cost.copies.empty()) {
            bool more = false;
            for (int32_t i = 0; i < nu; ++i) {
                if (std::max(net.flow(2 * i), net.flow(2 * i + 1)) < most[(size_t)i] || most[(size_t)i] == kNoLimit) continue;
                most[(size_t)i] = most[(size_t)i] < kNoLimit / 8 ? 8 * most[(size_t)i] : kNoLimit;
                more = true;
            }
            if (!more) break;
            net = network();
        }
        const int32_t any = (int32_t)std::min<int64_t>(std::accumulate(most.begin(), most.end(), (int64_t)1), 1 << 30);

        // On both strands together the optimum is integral, and the mean of the two strands is an optimum as well. Only
        // in a tangle without orientation it may use an overlap half a time more. Such an overlap is held to either
        // whole number, the better of the two is kept, and so on until no half is left.
        auto uses = [&](size_t k) { const int32_t id = 6 * nu + 2 * (int32_t)(k - s.e0); return net.flow(id) + net.flow(id + 1); };
        while (true) {
            size_t odd = s.e1;
            for (size_t k = s.e0; k < s.e1; ++k) if ((uses(k) & 1) && (odd == s.e1 || edges_[edge(k)].tie < edges_[edge(odd)].tie)) odd = k;
            if (odd == s.e1) break;
            ++unbalanced;
            const int32_t id = 6 * nu + 2 * (int32_t)(odd - s.e0), fewer = uses(odd) / 2;
            MinCostCirculation more = net;
            const bool can_more = more.limit(id, fewer + 1, any) && more.limit(id + 1, fewer + 1, any);
            const bool can_fewer = net.limit(id, 0, fewer) && net.limit(id + 1, 0, fewer);
            if (!can_more && !can_fewer) break;
            if (can_more && (!can_fewer || more.cost() < net.cost())) net = std::move(more);
        }

        std::vector<int32_t> open(2 * (size_t)nu, 0);
        for (size_t k = s.e0; k < s.e1; ++k) {
            const auto& e = edges_[edge(k)];
            const int32_t f = sol.flow[edge(k)] = uses(k) / 2;
            open[(size_t)node(e.a)] -= f;
            open[(size_t)node(e.b ^ 1)] -= f;
        }
        for (int32_t i = 0; i < nu; ++i) {
            const int32_t x = std::max({(net.flow(2 * i) + net.flow(2 * i + 1)) / 2, -open[2 * (size_t)i], -open[2 * (size_t)i + 1]});
            sol.copies[unit(i)] = x;
            ends += 2 * (int64_t)x + open[2 * (size_t)i] + open[2 * (size_t)i + 1];
        }
    }
};

// Alternates between the most likely walks and what they imply for as long as the likelihood improves:
//   reads:  a contained read is shared by the unitigs that can explain it in proportion to their copies;
//   rates:  their maximum-likelihood values for the present walks (one pseudo-event each).
class CopyFlowModel {
public:
    explicit CopyFlowModel(const CopyFlowInput& in, int n_threads = 1)
        : in_(in), solver_((int32_t)in.units.size(), in.edges), n_threads_(n_threads) {
        // The walk length is the length of all unitigs used minus the overlaps between them. Every unitig is given half
        // of its best overlap at either end; a worse overlap, or a walk end, returns the difference.
        const size_t U = in_.units.size();
        half_.assign(2 * U, 0.0);
        for (const auto& e : in_.edges) for (const size_t v : {(size_t)e.a, (size_t)(e.b ^ 1)}) half_[v] = std::max(half_[v], 0.5 * e.overlap);
        listed_at_.assign(2 * U + 1, 0);
        for (const auto& x : in_.listed) ++listed_at_[(size_t)x.exit + 1];
        for (size_t v = 0; v < 2 * U; ++v) listed_at_[v + 1] += listed_at_[v];
        for (size_t u = 0; u < U; ++u) advance_.push_back(std::max(in_.units[u].length - half_[2 * u] - half_[2 * u + 1], kShortest));
    }

    // The scale is a matter of parsimony: walking everything twice at half the depth explains the reads just as well. Of
    // two scales the one that leaves less sequence unexplained is taken. Each is searched from the depth at which the
    // typical stretch of sequence is walked once, or twice, and so on, until merely stating the copy numbers leaves more
    // unexplained than the best solution does in all. The likelihood alone always gains from a finer scale, so that a
    // search ends as soon as it reaches the next one. A finer scale says that the whole genome is there more often: it is
    // taken only if that is as certain as an ordinary join, by which a walk goes on where it could end.
    CopyFlowSolution solve() const {
        const double density = typical_density();
        CopyFlowSolution best = descend(density);
        auto take_if_better = [&](CopyFlowSolution s, bool finer) {
            if (!(s.depth > 0.0)) return false;
            const auto [now, then] = unexplained(best, s);
            if (!((now - then) * s.depth > (finer ? -std::log(s.stop) : 0.0))) return false;
            best = std::move(s);
            return true;
        };
        if (!(best.depth > 0.0)) return best;
        while (take_if_better(descend(2.0 * best.depth, best.depth), false)) {} // the typical stretch is less abundant than the genome
        auto worth_it = [&](double k) { // thinner than one read, nothing is contiguous
            return density / k >= 1.0 && statement(best, density / k) < best.cost / best.depth + statement(best, best.depth);
        };
        std::vector<CopyFlowSolution> finer;
        for (double k = 2.0; worth_it(k); k += 1.0) finer.emplace_back();
        #pragma omp parallel for num_threads(n_threads_) schedule(dynamic, 1)
        for (size_t i = 0; i < finer.size(); ++i) finer[i] = descend(density / ((double)i + 2.0), density / ((double)i + 3.0));
        for (size_t i = 0; i < finer.size() && worth_it((double)i + 2.0); ++i) take_if_better(std::move(finer[i]), true);
        return best;
    }

    // Condition on the fitted count of extra traversals, not on which
    // overlapping reads carry each first traversal. Hold the fitted rates
    // fixed: the disagreement probabilities concern paths, not depth.
    WalkSolution conditional_walks(const CopyFlowSolution& sol) const {
        auto at = sol;
        WalkCosts c = prices(at, share_reads(sol.walks.copies));
        c.copies = sol.walks.copies;
        return solver_.solve(c, n_threads_);
    }
    // One join of two exits by an overlap, without parental evidence.
    double join_cost(const CopyFlowSolution& sol, size_t p, size_t q, double overlap) const { return sol.depth * detour(sol, p, q, overlap); }
    double edge_cost(const CopyFlowSolution& sol, size_t e) const { return sol.depth * detour(sol, e) + in_.edges[e].conflict; }
    // One walk end at an exit: its price (nats), how likely the molecule ends there, and the walk length it adds.
    struct End { double cost = 0.0, stops = 0.0, length = 0.0; };
    // The molecule ends here, or no read happened to continue it; no overlap shortens the walk. Or the walk goes on to a
    // read that the index did not list. That read overlaps by t, no other one does by more, and of those that do by less
    // none was listed; with depth d and listed share f that has the probability
    //     integral of d (1 - f(t)) exp(-d (1 - t) - d F(t)) dt,   F(t) = integral of f up to t,
    // where each t saves the walk length t / 2 at this end, though no more than the end is charged for.
    End end_at(const CopyFlowSolution& sol, size_t side) const {
        const double share = sol.share[side >> 1], local = sol.depth * share, half = half_[side];
        const double stops = sol.stop / (1.0 - sol.stop), seen = stops + std::exp(-local);
        const End plain{-std::log(seen) + local * half, stops / seen, half * share};
        double unseen = 0.0, slope = 0.0, missed = 0.0; // the integral over exp(d half), its derivative by d, integral of 1 - f
        for (size_t k = listed_at_[side]; k < listed_at_[side + 1]; ++k) {
            const auto& x = in_.listed[k];
            const double last = std::min(1.0, x.to), gain = 1.0 - x.share;
            if (!(gain > 0.0)) continue;
            for (double t = x.from; t < last; ) {
                const bool saves = t < 2.0 * half;
                const double next = saves ? std::min(last, 2.0 * half) : last, weight = gain / (gain + (saves ? 0.5 : 0.0));
                const double a = std::min(0.5 * t - half, 0.0) - 1.0 + missed;
                missed += gain * (next - t);
                const double b = std::min(0.5 * next - half, 0.0) - 1.0 + missed, ea = std::exp(local * a), eb = std::exp(local * b);
                unseen += weight * (eb - ea);
                slope += weight * (b * eb - a * ea);
                t = next;
            }
        }
        if (!(unseen > 0.0)) return plain;
        const double x = -plain.cost, y = std::log(unseen), most = std::max(x, y), all = most + std::log(std::exp(x - most) + std::exp(y - most));
        const double ours = std::exp(y - all);
        return {-all, plain.stops * (1.0 - ours), std::max(0.0, share * (half * (1.0 - ours) - ours * slope / unseen))};
    }
    double end_cost(const CopyFlowSolution& sol, size_t side) const { return end_at(sol, side).cost; }
    // Evidence (nats) that two exits joined by overlap `e` belong together. Otherwise both walks end or go on unseen, and
    // the sequence they share lies at another locus as well.
    double joined_for_sure(const CopyFlowSolution& sol, size_t e) const {
        return end_cost(sol, (size_t)in_.edges[e].a) + end_cost(sol, (size_t)(in_.edges[e].b ^ 1)) - edge_cost(sol, e) - log_other_loci(places_of(e), sol.locus);
    }
    // Overlaps used only because reads were taken for chimeras: the best walks through such a unitig use them less often and
    // are not even `bar` nats less likely.
    std::vector<uint8_t> resting_on_chimeras(const CopyFlowSolution& sol, double bar) const {
        std::vector<uint8_t> doubt(in_.edges.size(), 0u);
        std::vector<size_t> out;
        for (size_t u = 0; u < in_.units.size(); ++u) if (sol.chimera[u] && sol.walks.copies[u] == 0) out.push_back(u);
        if (out.empty()) return doubt;
        CopyFlowSolution at = sol;
        const WalkCosts cost = prices(at, share_reads(sol.walks.copies));
        const WalkSolution best = solver_.solve(cost, n_threads_); // at the same rates
        const double least = total(cost, best);
        #pragma omp parallel for num_threads(n_threads_) schedule(dynamic, 1)
        for (size_t i = 0; i < out.size(); ++i) {
            WalkCosts through = cost;
            through.first[out[i]] = -HUGE_VAL;
            WalkSolution other = best;
            solver_.solve_around(out[i], through, other);
            double evidence = total(cost, other) - least; // against these walks (see joined_for_sure)
            for (size_t e = 0; e < doubt.size(); ++e) if (other.flow[e] < best.flow[e]) evidence -= log_other_loci(places_of(e), sol.locus);
            if (!(evidence < bar)) continue;
            #pragma omp critical(carina_doubt)
            for (size_t e = 0; e < doubt.size(); ++e) if (other.flow[e] < best.flow[e]) doubt[e] = 1u;
        }
        return doubt;
    }
    // For every unitig the reads that it explains, and how many its walks let expect: as many as their length calls for, which
    // is more where they do not follow the best overlaps.
    std::vector<std::array<double, 2>> reads_found_and_expected(const CopyFlowSolution& sol) const {
        std::vector<double> length;
        for (size_t u = 0; u < advance_.size(); ++u) length.push_back(advance_[u] * (double)sol.walks.copies[u]);
        for (size_t e = 0; e < in_.edges.size(); ++e) {
            const size_t p = (size_t)in_.edges[e].a, q = (size_t)(in_.edges[e].b ^ 1);
            for (const size_t exit : {p, q}) length[exit >> 1] += 0.5 * (double)sol.walks.flow[e] * (half_[p] + half_[q] - in_.edges[e].overlap);
        }
        const Reads s = share_reads(sol.walks.copies);
        std::vector<std::array<double, 2>> out;
        for (size_t u = 0; u < length.size(); ++u) out.push_back({s.got[u], sol.depth * length[u]});
        return out;
    }
    double places_of(size_t e) const { return in_.places.empty() ? 0.0 : in_.places[e]; }
    // Expected number of further loci with a sequence that occurs `places` times in the reads, any number being as likely
    // as any other beforehand. Where the count is not known the sequence is taken for an ordinary one.
    static double log_other_loci(double places, double locus) {
        if (!(places > 0.0)) places = locus;
        const double likeliest = std::max(1.0, places / locus), width = 10.0 * (std::sqrt(places) / locus + 1.0); // ten standard deviations
        const double m_lo = std::max(1.0, std::floor(likeliest - width));
        const double m_hi = std::max(2.0, likeliest + width);
        double max_all = -HUGE_VAL, max_more = -HUGE_VAL;
        for (double m = m_lo; m <= m_hi; m += 1.0) {
            const double lp = places * std::log(m / likeliest) - (m - likeliest) * locus;
            if (lp > max_all) max_all = lp;
            if (m > 1.0) {
                const double lm = lp + std::log(m - 1.0);
                if (lm > max_more) max_more = lm;
            }
        }
        double sum_all = 0.0, sum_more = 0.0;
        for (double m = m_lo; m <= m_hi; m += 1.0) {
            const double lp = places * std::log(m / likeliest) - (m - likeliest) * locus;
            sum_all += std::exp(lp - max_all);
            if (m > 1.0) sum_more += std::exp(lp + std::log(m - 1.0) - max_more);
        }
        return (max_more + std::log(sum_more)) - (max_all + std::log(sum_all));
    }
    static double other_loci(double places, double locus) {
        return std::exp(log_other_loci(places, locus));
    }

private:
    static constexpr double kShortest = 1e-6; // a unitig is longer than its overlaps; guards the logarithm only
    static constexpr uint8_t kApart = 1, kInStep = 2; // chimeras: do the two unitigs they connect share sequence at that place?
    const CopyFlowInput& in_;
    const WalkSolver solver_;
    int n_threads_ = 1;
    std::vector<double> half_;    // per exit: half of the best overlap there
    std::vector<size_t> listed_at_; // per exit: its first entry in CopyFlowInput::listed
    std::vector<double> advance_; // walk length a unitig adds between two neighbours

    // Walk length (at full coverage) that a join adds over the best overlaps at either exit.
    double detour(const CopyFlowSolution& sol, size_t p, size_t q, double overlap) const {
        return 0.5 * (sol.share[p >> 1] + sol.share[q >> 1]) * (half_[p] + half_[q] - overlap);
    }
    double detour(const CopyFlowSolution& sol, size_t e) const { return detour(sol, (size_t)in_.edges[e].a, (size_t)(in_.edges[e].b ^ 1), in_.edges[e].overlap); }

    struct Reads {
        std::vector<double> got;  // reads each unitig explains (an unused one: how many it would get)
        std::vector<double> sole; // reads nothing else in use explains
    };
    Reads share_reads(const std::vector<int32_t>& x) const {
        Reads s;
        s.got.reserve(in_.units.size());
        for (const auto& u : in_.units) s.got.push_back((double)u.n_own);
        s.sole = s.got;
        for (const auto& c : in_.classes) {
            int64_t all = 0;
            for (uint32_t k = c.beg; k < c.end; ++k) all += x[(size_t)in_.members[k]];
            for (uint32_t k = c.beg; k < c.end; ++k) {
                const size_t u = (size_t)in_.members[k];
                const int64_t mine = std::max<int32_t>(1, x[u]), others = all - x[u];
                s.got[u] += (double)c.n_reads * (double)mine / (double)(others + mine);
                if (others == 0) s.sole[u] += (double)c.n_reads;
            }
        }
        return s;
    }

    static double deviance(double n, double mean) { return mean - n + (n > 0.0 ? n * std::log(n / mean) : 0.0); }
    // Where the reads of a unitig left out come from: the cost (nats), and the events it takes.
    struct Origin { double cost = 0.0, artefacts = 1.0, minor = 0.0; };
    Origin left_out(const CopyFlowSolution& sol, size_t u, double reads) const {
        const double event = -std::log(sol.eps / (1.0 - sol.eps)), n = std::max(1.0, reads);
        // One read starts an artefact, others share it, the next one does not; it replaces ordinary reads.
        if (!sol.chimera[u]) return {event - std::log(1.0 - sol.rho) - std::log(sol.rho) * (reads - 1.0)};
        const double places = std::max(1.0, 2.0 * sol.length * in_.read_length), coincidences = n - (sol.chimera[u] == kInStep ? 0.0 : 1.0);
        const double chimeras = n * event + coincidences * std::log(places);
        if (sol.chimera[u] == kInStep) return {chimeras, n}; // this is what reads that span a repeat look like
        const double minor = -std::log(sol.minor / (1.0 - sol.minor)) + range_of_share(0.0, sol.depth * advance_[u], n);
        const double less = std::min(chimeras, minor), all = std::exp(less - chimeras) + std::exp(less - minor), p = std::exp(less - minor) / all;
        return {less - std::log(all), (1.0 - p) * n, p};
    }
    // Cost of reading a share of the coverage off the reads themselves: its range over the width to which they determine it.
    static double range_of_share(double least, double mean, double reads) {
        return std::max(0.0, std::log((1.0 - least) * mean / std::sqrt(2.0 * M_PI * std::max(1.0, reads))));
    }
    // Marks the unitigs left out that are no version of a place: they connect two unitigs in use although no walk gets from
    // the one to the other over the same distance, give or take a read length, and on a walk that leaves these two beside
    // them fewer reads contradict them than show them. (Those of the other haplotypes say nothing: they contradict every
    // read of this one.) False if there is no new one.
    bool find_chimeras(const Reads& s, CopyFlowSolution& sol) const {
        const size_t U = in_.units.size();
        const auto& x = sol.walks.copies;
        struct Next { size_t exit; double overlap; bool used; };
        std::vector<size_t> off(2 * U + 1, 0);
        for (const auto& e : in_.edges) { ++off[(size_t)e.a + 1]; ++off[(size_t)(e.b ^ 1) + 1]; }
        for (size_t v = 0; v < 2 * U; ++v) off[v + 1] += off[v];
        std::vector<Next> next(off[2 * U]); // the exits that overlap each exit
        std::vector<size_t> fill = off;
        for (size_t e = 0; e < in_.edges.size(); ++e) {
            const size_t p = (size_t)in_.edges[e].a, q = (size_t)(in_.edges[e].b ^ 1);
            next[fill[p]++] = {q, in_.edges[e].overlap, sol.walks.flow[e] > 0};
            next[fill[q]++] = {p, in_.edges[e].overlap, sol.walks.flow[e] > 0};
        }
        std::vector<uint8_t> found(U, 0u);
        #pragma omp parallel for num_threads(n_threads_) schedule(dynamic, 16)
        for (size_t u = 0; u < U; ++u) {
            if (x[u] > 0 || sol.chimera[u]) continue;
            using Stop = std::pair<double, size_t>; // an exit met, and how far its unitig begins behind the start
            auto over_unused = [&](size_t start) {  // the unitigs in use on this side
                std::vector<Stop> met{{0.0, start ^ 1}}, in_use;
                std::unordered_set<size_t> seen_exit{start ^ 1};
                for (size_t i = 0; i < met.size(); ++i) {
                    const auto [d, w] = met[i];
                    if (i > 0 && x[w >> 1] > 0) { in_use.push_back(met[i]); continue; }
                    for (size_t k = off[w ^ 1]; k < off[(w ^ 1) + 1]; ++k) {
                        const size_t z = next[k].exit;
                        if (seen_exit.insert(z).second) met.push_back({d + (i > 0 ? in_.units[w >> 1].length : 0.0) - next[k].overlap, z});
                    }
                }
                return in_use;
            };
            const std::vector<Stop> left = over_unused(2 * u), right = over_unused(2 * u + 1);
            auto beside = [&](const Stop& from, const Stop& to) { // does a walk get from the one to the other over that distance?
                const double distance = from.first + in_.units[u].length + to.first;
                std::priority_queue<Stop, std::vector<Stop>, std::greater<>> queue;
                std::unordered_map<size_t, int32_t> passed; // a unitig is passed no more often than it is walked
                queue.push({0.0, from.second ^ 1});
                while (!queue.empty()) {
                    const auto [d, w] = queue.top(); // the unitig ends there
                    queue.pop();
                    for (size_t k = off[w ^ 1]; k < off[(w ^ 1) + 1]; ++k) {
                        const size_t z = next[k].exit;
                        const double start = d - next[k].overlap;
                        if (!next[k].used || start > distance + 1.0) continue;
                        if (z == to.second && start >= distance - 1.0) return true;
                        if (passed[z]++ < x[z >> 1]) queue.push({start + in_.units[z >> 1].length, z});
                    }
                }
                return false;
            };
            bool version = left.empty() || right.empty(), in_step = false;
            for (const Stop& a : left) for (const Stop& b : right) {
                version = version || a.second == b.second || beside(a, b);
                in_step = in_step || in_.same(a.second, b.second, -(a.first + in_.units[u].length + b.first));
            }
            if (version) continue;
            const auto rivals = in_.contradicted_by(u);
            auto contradict = [&](size_t v) { return std::accumulate(rivals.begin(), rivals.end(), 0.0, [&](double n, const auto& r) { return r.first == v ? n + r.second : n; }); };
            auto fewest = [&](const std::vector<Stop>& side) { // reads that contradict it on a walk beside it from there
                double least = HUGE_VAL;
                for (const Stop& from : side) {
                    using Way = std::tuple<double, double, size_t>; // reads so far, where the last unitig ends, its near exit
                    std::priority_queue<Way, std::vector<Way>, std::greater<>> queue;
                    std::unordered_map<size_t, int32_t> passed;
                    queue.push({contradict(from.second >> 1), 0.0, from.second ^ 1});
                    while (!queue.empty() && std::get<0>(queue.top()) < least) {
                        const auto [n, d, w] = queue.top();
                        queue.pop();
                        bool goes_on = false;
                        for (size_t k = off[w ^ 1]; k < off[(w ^ 1) + 1] && d < from.first + in_.units[u].length; ++k) {
                            const size_t z = next[k].exit;
                            if (!next[k].used || passed[z]++ >= x[z >> 1]) continue;
                            goes_on = true;
                            queue.push({n + contradict(z >> 1), d - next[k].overlap + in_.units[z >> 1].length, z});
                        }
                        if (!goes_on) least = n;
                    }
                }
                return least;
            };
            if (s.sole[u] > fewest(left) + fewest(right)) found[u] = in_step ? kInStep : kApart;
        }
        bool any = false;
        for (size_t u = 0; u < U; ++u) if (found[u]) { sol.chimera[u] = found[u]; any = true; }
        return any;
    }
    double mean_reads(const CopyFlowSolution& sol, size_t u) const { return sol.depth * sol.share[u] * advance_[u]; }

    // Some places receive less coverage than the average: under-replicated heterochromatin, sequences the polymerase
    // dislikes, a second molecule of lower abundance. How much less is unknown, but the number of reads over the place,
    // whether they agree with each other or not, bounds it from below: it is what one locus usually has, times the
    // share, times the haplotypes present. A unitig takes the likeliest share within the bounds if that explains its
    // reads better than average coverage does, although such places are rare (`low`, estimated from the solution) and
    // the share has to be read off the same reads (its range over the width to which they determine it).
    // Returned is the cost of the first of its walks: with the further ones it makes that of all there are now.
    double once(CopyFlowSolution& sol, size_t u, double reads) const {
        const double mean = sol.depth * advance_[u], walks = (double)std::max(1, sol.walks.copies[u]);
        const double least = std::min(1.0, in_.units[u].total / sol.locus);
        double& share = sol.share[u];
        share = std::max(least, std::min(1.0, reads / (walks * mean)));
        const double plain = -std::log(1.0 - sol.low), reduced = range_of_share(least, walks * mean, reads) - std::log(sol.low);
        if (share < 1.0 && deviance(reads, walks * share * mean) + reduced < deviance(reads, walks * mean) + plain) return deviance(reads, share * mean) + reduced;
        share = 1.0;
        return deviance(reads, mean) + plain;
    }
    // Cost of leaving a unitig out. One so deeply covered that two traversals explain it better than one does is no
    // artefact (this also keeps the costs convex).
    double never(const CopyFlowSolution& sol, size_t u, double once, const Reads& s) const {
        return std::max(left_out(sol, u, s.sole[u]).cost, once - (mean_reads(sol, u) - s.got[u] * std::log(2.0)));
    }

    WalkCosts prices(CopyFlowSolution& sol, const Reads& s) const {
        const size_t U = in_.units.size();
        WalkCosts c;
        for (size_t u = 0; u < U; ++u) {
            const double n = s.got[u], one = once(sol, u, n), mean = mean_reads(sol, u);
            c.first.push_back(in_.units[u].label + one - never(sol, u, one, s));
            c.next.push_back(in_.units[u].label + mean);
            c.reads.push_back(n);
            c.guess.push_back(std::max(2 + (int32_t)std::ceil(std::min(n, n / mean)), 2 * sol.walks.copies[u]));
        }
        for (size_t e = 0; e < in_.edges.size(); ++e) c.edge.push_back(edge_cost(sol, e));
        for (size_t v = 0; v < 2 * U; ++v) c.end.push_back(end_cost(sol, v));
        return c;
    }

    // Nothing if the depth falls to `least`.
    CopyFlowSolution descend(double depth, double least = 0.0) const {
        const size_t U = in_.units.size();
        CopyFlowSolution cur, best;
        if (!(depth > 0.0)) return best;
        cur.depth = depth;
        cur.stop = 1.0 / (2.0 * (double)in_.n_reads + 2.0); // no end seen yet
        cur.minor = 1.0 / ((double)in_.n_reads + 2.0);
        cur.walks.copies.assign(U, 1);
        cur.share.assign(U, 1.0);
        cur.chimera.assign(U, 0u);
        cur.locus = typical_total(cur);
        Reads s = share_reads(cur.walks.copies);
        bool first = true;
        for (int round = 1; ; ++round) {
            WalkSolution walks = solver_.solve(prices(cur, s), n_threads_);
            if (first || walks.copies != cur.walks.copies || walks.flow != cur.walks.flow) {
                cur.walks = std::move(walks);
                cur.n_rounds = round;
                s = share_reads(cur.walks.copies);
                fit(s, cur);
                if (least > 0.0 && cur.depth <= least) return {};
                if (first || cur.cost < best.cost) {
                    best = cur;
                    first = false;
                    if (!(cur.depth > 0.0)) return best; // nothing is walked
                    continue;
                }
            }
            // The likelihood stands still. What it left out may be more than versions of places.
            s = share_reads(best.walks.copies);
            if (!find_chimeras(s, best)) return best;
            fit(s, best);
            cur = best;
        }
    }

    // Maximum-likelihood rates of a set of walks and its negative log-likelihood (nats) at them. Which places have
    // reduced coverage depends on the rates in turn, so the two are repeated until the likelihood stands still.
    void fit(const Reads& s, CopyFlowSolution& sol) const {
        const size_t U = in_.units.size(), E = in_.edges.size();
        const auto& x = sol.walks.copies;
        const auto& f = sol.walks.flow;
        const std::vector<int32_t> open = open_ends(sol.walks);
        sol.locus = typical_total(sol);
        const double reads = (double)std::max<uint64_t>(in_.n_reads, U);
        sol.cost = HUGE_VAL;
        while (true) {
            const double before = sol.cost;
            double events = 1.0, event_reads = 2.0, minor = 1.0, explained = 0.0, length = 0.0, used = 2.0, reduced = 1.0, ends = 1.0;
            for (size_t e = 0; e < E; ++e) if (f[e] > 0) length += (double)f[e] * detour(sol, e);
            for (size_t v = 0; v < open.size(); ++v) {
                if (open[v] == 0) continue;
                const End end = end_at(sol, v);
                length += (double)open[v] * end.length;
                ends += (double)open[v] * end.stops;
            }
            for (size_t u = 0; u < U; ++u) {
                if (x[u] == 0) {
                    const Origin from = left_out(sol, u, s.sole[u]);
                    events += from.artefacts;
                    event_reads += sol.chimera[u] ? from.artefacts : std::max(1.0, s.sole[u]);
                    minor += from.minor;
                    continue;
                }
                explained += s.got[u];
                length += (double)x[u] * advance_[u] * sol.share[u];
                used += 1.0;
                if (sol.share[u] < 1.0) reduced += 1.0;
            }
            sol.length = std::max(0.0, length);
            sol.depth = (explained > 0.0 && sol.length > 0.0) ? explained / sol.length : 0.0; // mean read lengths of walk are the unit of length
            sol.eps = events / (reads + 2.0);
            sol.rho = std::min(0.5, 1.0 - events / event_reads);
            sol.minor = minor / (reads + 2.0);
            sol.low = reduced / used;
            sol.stop = std::min(0.5, ends / (2.0 * reads + 2.0));
            sol.cost = no_events(sol);
            if (!(sol.depth > 0.0)) {
                for (size_t u = 0; u < U; ++u) sol.cost += left_out(sol, u, s.sole[u]).cost;
                return;
            }
            for (size_t u = 0; u < U; ++u) {
                const double one = once(sol, u, s.got[u]);
                sol.cost += x[u] == 0 ? never(sol, u, one, s) : one + (double)(x[u] - 1) * mean_reads(sol, u) - s.got[u] * std::log((double)x[u]) + (double)x[u] * in_.units[u].label;
            }
            for (size_t v = 0; v < open.size(); ++v) if (open[v] > 0) sol.cost += (double)open[v] * end_cost(sol, v);
            for (size_t e = 0; e < E; ++e) if (f[e] > 0) sol.cost += (double)f[e] * edge_cost(sol, e);
            if (!(sol.cost < before - 1e-6)) return;
        }
    }

    double total(const WalkCosts& cost, const WalkSolution& walks) const {
        double nats = 0.0;
        for (size_t u = 0; u < walks.copies.size(); ++u) for (int32_t j = 1; j <= walks.copies[u]; ++j) nats += cost.traversal(u, j);
        for (size_t e = 0; e < walks.flow.size(); ++e) if (walks.flow[e] > 0) nats += (double)walks.flow[e] * cost.edge[e];
        const std::vector<int32_t> open = open_ends(walks);
        for (size_t v = 0; v < open.size(); ++v) if (open[v] > 0) nats += (double)open[v] * cost.end[v];
        return nats;
    }
    // Walk ends at every oriented unitig exit.
    std::vector<int32_t> open_ends(const WalkSolution& walks) const {
        std::vector<int32_t> open(2 * in_.units.size());
        for (size_t v = 0; v < open.size(); ++v) open[v] = walks.copies[v >> 1];
        for (size_t e = 0; e < in_.edges.size(); ++e) { open[(size_t)in_.edges[e].a] -= walks.flow[e]; open[(size_t)(in_.edges[e].b ^ 1)] -= walks.flow[e]; }
        return open;
    }

    // Nothing happens to most reads. An event of rate p costs -ln p, and all others together that they are none; with p
    // estimated from the events that is one nat for each of them.
    double no_events(const CopyFlowSolution& sol) const {
        const double reads = (double)std::max<uint64_t>(in_.n_reads, in_.units.size());
        return -reads * (std::log(1.0 - sol.eps) + std::log(1.0 - sol.minor) + 2.0 * std::log(1.0 - sol.stop));
    }

    // Reads that share an artefact share it at every site at which they differ from the reads in use. Walks are priced as if
    // there were one, because reads in which correction mixed two copies share several sites at once; what is left to pay
    // where one scale has a place for these reads and the other has none.
    double more_sites(const CopyFlowSolution& sol, size_t u, double reads) const { return sol.chimera[u] ? 0.0 : -std::log(sol.rho) * (in_.units[u].sites - 1.0) * std::max(0.0, reads - 1.0); }

    // What two solutions leave unexplained, each measured in sequence (cost over depth). Copy numbers have to be stated:
    // one of unknown size x costs ln x. Unitigs that neither solution uses, and exits at which every walk ends in both,
    // are the same at any scale and left out.
    std::pair<double, double> unexplained(const CopyFlowSolution& a, const CopyFlowSolution& b) const {
        double ca = a.cost - no_events(a), cb = b.cost - no_events(b);
        const Reads ra = share_reads(a.walks.copies), rb = share_reads(b.walks.copies);
        const std::vector<int32_t> oa = open_ends(a.walks), ob = open_ends(b.walks);
        for (size_t u = 0; u < in_.units.size(); ++u) {
            const int32_t xa = a.walks.copies[u], xb = b.walks.copies[u];
            if (xa > 0) ca += std::log((double)xa);
            if (xb > 0) cb += std::log((double)xb);
            const Origin fa = left_out(a, u, ra.sole[u]), fb = left_out(b, u, rb.sole[u]);
            if (xa == 0) ca += xb == 0 ? -fa.cost : fa.artefacts + fa.minor + more_sites(a, u, ra.sole[u]);
            if (xb == 0) cb += xa == 0 ? -fb.cost : fb.artefacts + fb.minor + more_sites(b, u, rb.sole[u]);
            for (size_t v = 2 * u; v < 2 * u + 2; ++v) {
                const bool common = xa > 0 && xb > 0 && oa[v] == xa && ob[v] == xb;
                if (oa[v] > 0) { const End end = end_at(a, v); ca += (double)oa[v] * (common ? -end.cost : end.stops); }
                if (ob[v] > 0) { const End end = end_at(b, v); cb += (double)ob[v] * (common ? -end.cost : end.stops); }
            }
        }
        return {ca / a.depth, cb / b.depth};
    }

    // What stating the copy numbers of the sequence in use costs at least at some depth, in sequence: x copies cost ln x,
    // fewer than the reads ask for cost their deviance, and both together are least where reads - 1 are expected.
    double statement(const CopyFlowSolution& sol, double depth) const {
        const Reads s = share_reads(sol.walks.copies);
        double nats = 0.0;
        for (size_t u = 0; u < in_.units.size(); ++u) if (sol.walks.copies[u] > 0) nats += std::log(std::max(1.0, (s.got[u] - 1.0) / (depth * advance_[u])));
        return nats / depth;
    }

    static double weighted_median(std::vector<std::pair<double, double>> v) { // (value, weight)
        double total = 0.0, acc = 0.0;
        for (const auto& x : v) total += x.second;
        std::sort(v.begin(), v.end());
        for (const auto& [value, w] : v) { acc += w; if (2.0 * acc >= total) return value; }
        return 0.0;
    }
    // Reads per mean read length over the typical stretch of sequence, every unitig counted once.
    double typical_density() const {
        const Reads s = share_reads(std::vector<int32_t>(in_.units.size(), 1));
        std::vector<std::pair<double, double>> v;
        for (size_t u = 0; u < in_.units.size(); ++u) v.push_back({s.got[u] / advance_[u], advance_[u]});
        return weighted_median(std::move(v));
    }
    // Total depth over the typical stretch of the sequence in use, every unitig counted once.
    double typical_total(const CopyFlowSolution& sol) const {
        std::vector<std::pair<double, double>> v;
        for (size_t u = 0; u < in_.units.size(); ++u) if (sol.walks.copies[u] > 0) v.push_back({in_.units[u].total, advance_[u]});
        return std::max(1.0, weighted_median(std::move(v)));
    }
};

} // namespace carina::v10
