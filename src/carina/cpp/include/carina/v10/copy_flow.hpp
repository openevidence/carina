#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "carina/v10/depth_field.hpp"
#include "carina/v10/types.hpp"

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
//   * artefacts: an unused unitig is one artefact event (rate eps per read) in every read length, and these explain all
//                reads left without another explanation. How many of the n reads at a place have the same one differs from
//                place to place: errors are frequent in some sequence. Their share is exponentially distributed with mean
//                t, so that every further read has it with probability n t / (1 + n t). Reads that connect what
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
// one before), which stands for any number of parallel arcs. Up to `at` units each costs `less` less, and beyond them `more` more.
class MinCostCirculation {
public:
    struct Convex {
        int64_t first = 0;
        double linear = 0.0, gain = 0.0, cap = 0.0; // nats; the cost of a unit is cut off at +-cap
        int32_t at = 0;
        int64_t less = 0, more = 0;
        bool operator==(const Convex&) const = default;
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
        if (off_.empty()) build_residual();
        else reset_residual();
        work_ = 0;
        Wide eps = 1; // below 1 / n on the original costs the flow is optimal: costs are scaled by n + 1
        for (const auto& a : arcs_) {
            eps = std::max(eps, wide_abs((Wide)a.cost) * scale_);
            if (a.convex >= 0) for (int32_t j : {1, 2, a.most}) if (j <= a.most) eps = std::max(eps, wide_abs(marginal(convex_[(size_t)a.convex], j)));
        }
        constexpr int64_t kScaleStep = 8; // runtime only: epsilon divisor per phase
        do {
            eps = std::max<Wide>(1, eps / kScaleStep);
            refine(eps);
            const Wide base = price_.back(); // only differences matter: keep the numbers small
            for (auto& p : price_) p -= base;
        } while (eps > 1);
        solve_work_ = work_;
    }

    // After solve() costs may change and arcs be allowed to carry more; settle() then finds the optimum again.
    void set_cost(int32_t arc, int64_t cost) {
        auto& a = arcs_[(size_t)arc];
        if (a.cost == cost) return;
        a.cost = cost;
        const int64_t p = pos_[(size_t)arc];
        note(p);
        cost_[(size_t)p] = (Wide)cost * scale_;
        cost_[(size_t)rev_[(size_t)p]] = -cost_[(size_t)p];
    }
    void set_cost(int32_t arc, const Convex& cost) {
        auto& a = arcs_[(size_t)arc];
        const int64_t p = pos_[(size_t)arc];
        if (a.convex < 0) { // so far every unit cost the same
            a.convex = (int32_t)convex_.size();
            convex_.push_back({});
            law_[(size_t)p] = 2 * a.convex;
            law_[(size_t)rev_[(size_t)p]] = 2 * a.convex + 1;
        }
        Convex& c = convex_[(size_t)a.convex];
        if (c == cost) return;
        if (keep_) laws_were_.push_back({a.convex, c});
        c = cost;
        a.cost = cost.first;
        note(p);
        price_convex(c, p);
    }
    bool is_convex(int32_t arc) const { return arcs_[(size_t)arc].convex >= 0; }
    void allow(int32_t arc, int32_t most) {
        auto& a = arcs_[(size_t)arc];
        note(pos_[(size_t)arc]);
        if (keep_) limits_were_.push_back({arc, a.least, a.most});
        res_[(size_t)pos_[(size_t)arc]] += most - a.most;
        a.most = most;
    }
    // The flow and the prices found before are right wherever nothing has changed. Arcs that would pay now are closed at first, and
    // then opened one after the other: each gets units for as long as the cheapest way back costs less than it saves. False if that
    // takes longer than solve() did, and is given up.
    bool settle() {
        work_ = 0;
        paying_.clear();
        auto& paying = paying_;
        for (int32_t v = 0; v < n_; ++v) for (int64_t a = off_[(size_t)v]; a < off_[(size_t)v + 1]; ++a) if (res_[(size_t)a] > 0 && reduced(a) < -1) paying.push_back(a);
        for (const int64_t a : paying) closed_[(size_t)a] = 1u;
        for (size_t i = 0; i < paying.size(); ++i) {
            const int64_t a = paying[i];
            closed_[(size_t)a] = 0u;
            while (res_[(size_t)a] > 0 && work_ <= solve_work_) {
                const Wide saves = -reduced(a);
                if (saves <= 1 || !search(to_[(size_t)a], to_[(size_t)rev_[(size_t)a]], saves)) break;
                pass(a);
                for (const int64_t b : way_) pass(b);
            }
            if (work_ > solve_work_) {
                for (; i < paying.size(); ++i) closed_[(size_t)paying[i]] = 0u;
                return false;
            }
        }
        return true;
    }

    // From here on every change can be taken back, back to any state in between.
    struct State { size_t arcs = 0, prices = 0, limits = 0, laws = 0; Wide spent = 0; };
    void keep() { keep_ = true; spent_ = 0; }
    State state() const { return {arcs_were_.size(), prices_were_.size(), limits_were_.size(), laws_were_.size(), spent_}; }
    int64_t spent_since(const State& s) const { return (int64_t)(spent_ - s.spent); } // in fixed-point nats, by flow that has moved
    void take_back(const State& s) {
        for (; arcs_were_.size() > s.arcs; arcs_were_.pop_back()) {
            const auto& w = arcs_were_.back();
            const auto a = (size_t)w.at, b = (size_t)rev_[a];
            res_[a] = w.res[0]; res_[b] = w.res[1]; cost_[a] = w.cost[0]; cost_[b] = w.cost[1];
        }
        for (; prices_were_.size() > s.prices; prices_were_.pop_back()) price_[(size_t)prices_were_.back().first] = prices_were_.back().second;
        for (; limits_were_.size() > s.limits; limits_were_.pop_back()) { const auto& w = limits_were_.back(); arcs_[(size_t)w.arc].least = w.least; arcs_[(size_t)w.arc].most = w.most; }
        for (; laws_were_.size() > s.laws; laws_were_.pop_back()) convex_[(size_t)laws_were_.back().first] = laws_were_.back().second;
        spent_ = s.spent;
    }
    void forget() { take_back({}); keep_ = false; }
    template <class Visit>
    void each_changed(const Visit& visit) const { for (const auto& w : arcs_were_) visit(arc_of_[(size_t)w.at]); } // arcs, some of them more than once

    // Narrows the flow an arc may carry after solve() and restores the optimum: what has to move takes the cheapest
    // way through the residual network. False if there is none.
    bool limit(int32_t arc, int32_t least, int32_t most) {
        auto& a = arcs_[(size_t)arc];
        const auto p = pos_[(size_t)arc], q = rev_[(size_t)p];
        const int32_t f = flow(arc);
        note(p);
        const int32_t nl = std::max(a.least, least), nm = std::min(a.most, most);
        if (nl > nm) return false;
        if (keep_) limits_were_.push_back({arc, a.least, a.most});
        a.least = nl;
        a.most = nm;
        const int32_t now = std::clamp(f, a.least, a.most);
        res_[(size_t)p] = a.most - now;
        res_[(size_t)q] = now - a.least;
        if (a.convex < 0) spent_ += (Wide)(now - f) * a.cost;
        else {
            const Convex& c = convex_[(size_t)a.convex];
            for (int32_t j = f; j < now; ++j) spent_ += marginal(c, j + 1) / scale_;
            for (int32_t j = f; j > now; --j) spent_ -= marginal(c, j) / scale_;
            price_convex(c, p);
        }
        const auto [from, to] = now < f ? std::pair{a.from, a.to} : std::pair{a.to, a.from};
        for (int32_t k = std::abs(now - f); k > 0; --k) {
            if (!search(from, to, kFar)) return false;
            for (const int64_t b : way_) pass(b);
        }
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
    static constexpr Wide kFar = Wide(1) << 120;
    struct Arc { int32_t from, to, least, most; int64_t cost; int32_t convex; };
    int32_t n_ = 0;
    Wide scale_ = 1;
    std::vector<Arc> arcs_;
    std::vector<Convex> convex_;
    // Residual network: res_ units may still pass; law_ is -1 for a linear arc, else 2 * convex arc + (1 if backwards).
    std::vector<int64_t> off_, pos_, rev_, cur_, excess_;
    std::vector<Wide> cost_, price_;
    std::vector<int32_t> to_, res_, law_, arc_of_;
    std::vector<uint8_t> closed_;
    uint64_t work_ = 0, solve_work_ = 0; // arcs looked at
    // What was there before every change, if that may be taken back.
    struct ArcWas { int64_t at; std::array<int32_t, 2> res; std::array<Wide, 2> cost; };
    struct LimitWas { int32_t arc, least, most; };
    bool keep_ = false;
    Wide spent_ = 0;
    std::vector<ArcWas> arcs_were_;
    std::vector<std::pair<int32_t, Wide>> prices_were_;
    std::vector<LimitWas> limits_were_;
    std::vector<std::pair<int32_t, Convex>> laws_were_;
    void note(int64_t a) { if (keep_) { const auto x = (size_t)a, y = (size_t)rev_[x]; arcs_were_.push_back({a, {res_[x], res_[y]}, {cost_[x], cost_[y]}}); } }
    void set_price(int32_t v, Wide price) { if (keep_) prices_were_.push_back({v, price_[(size_t)v]}); price_[(size_t)v] = price; }
    Wide reduced(int64_t a) const { return cost_[(size_t)a] + price_[(size_t)to_[(size_t)rev_[(size_t)a]]] - price_[(size_t)to_[(size_t)a]]; }
    void pass(int64_t a) { // one unit
        note(a);
        spent_ += cost_[(size_t)a] / scale_;
        move(a, 1);
    }

    static double log_step(int32_t j) noexcept {
        static const auto tbl = [] {
            std::array<double, 4097> a{};
            for (int32_t k = 2; k <= 4096; ++k) a[(size_t)k] = std::log((double)k / (double)(k - 1));
            return a;
        }();
        return j <= 4096 ? tbl[(size_t)j] : std::log((double)j / (double)(j - 1));
    }

    Wide marginal(const Convex& c, int32_t j) const {
        const int64_t kink = j > c.at ? c.more : -c.less;
        if (j <= 1) return (Wide)(c.first + kink) * scale_;
        return (Wide)(std::max(c.first, fixed(c.linear - c.gain * log_step(j), c.cap)) + kink) * scale_;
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
        const int32_t f = res_[(size_t)backward] + arcs_[(size_t)arc_of_[(size_t)forward]].least; // its flow
        cost_[(size_t)forward] = marginal(c, f + 1);
        cost_[(size_t)backward] = -marginal(c, f);
    }
    int64_t room(int64_t a, Wide limit) const { // units that cost less than `limit` each
        const int32_t law = law_[(size_t)a], left = res_[(size_t)a], back = res_[(size_t)rev_[(size_t)a]];
        if (law < 0) return left;
        const Convex& c = convex_[(size_t)(law >> 1)];
        const int32_t base_f = arcs_[(size_t)arc_of_[(size_t)((law & 1) ? rev_[(size_t)a] : a)]].least;
        if (!(law & 1)) {
            if (left > 0 && marginal(c, base_f + back + 1) < limit && (left == 1 || marginal(c, base_f + back + 2) >= limit)) return 1;
            return below(law, base_f + left + back, limit) - (base_f + back);
        }
        if (left > 0 && marginal(c, base_f + left) >= 1 - limit && (left == 1 || marginal(c, base_f + left - 1) < 1 - limit)) return 1;
        return (base_f + left) - below(law, base_f + left + back, 1 - limit);
    }

    void build_residual() {
        const size_t m = arcs_.size();
        off_.assign((size_t)n_ + 1, 0);
        for (const auto& a : arcs_) { ++off_[(size_t)a.from + 1]; ++off_[(size_t)a.to + 1]; }
        for (int32_t v = 0; v < n_; ++v) off_[(size_t)v + 1] += off_[(size_t)v];
        to_.resize(2 * m); res_.resize(2 * m); law_.resize(2 * m); rev_.resize(2 * m); cost_.resize(2 * m); arc_of_.resize(2 * m); pos_.resize(m);
        std::vector<int64_t> fill(off_.begin(), off_.end() - 1);
        for (size_t i = 0; i < m; ++i) {
            const auto& a = arcs_[i];
            const int64_t p = fill[(size_t)a.from]++, q = fill[(size_t)a.to]++;
            pos_[i] = p;
            arc_of_[(size_t)p] = arc_of_[(size_t)q] = (int32_t)i;
            const Wide one = a.convex < 0 ? (Wide)a.cost * scale_ : marginal(convex_[(size_t)a.convex], 1);
            to_[(size_t)p] = a.to;   res_[(size_t)p] = a.most; cost_[(size_t)p] = one;  rev_[(size_t)p] = q;
            to_[(size_t)q] = a.from; res_[(size_t)q] = 0;      cost_[(size_t)q] = -one; rev_[(size_t)q] = p;
            law_[(size_t)p] = a.convex < 0 ? -1 : 2 * a.convex;
            law_[(size_t)q] = a.convex < 0 ? -1 : 2 * a.convex + 1;
        }
        closed_.assign(2 * m, 0u);
        price_.assign((size_t)n_, 0);
        excess_.assign((size_t)n_, 0);
        cur_.assign((size_t)n_, 0);
    }

    void reset_residual() {
        for (size_t i = 0; i < arcs_.size(); ++i) {
            const auto& a = arcs_[i];
            const int64_t p = pos_[i], q = rev_[(size_t)p];
            const Wide one = a.convex < 0 ? (Wide)a.cost * scale_ : marginal(convex_[(size_t)a.convex], 1);
            res_[(size_t)p] = a.most; cost_[(size_t)p] = one;
            res_[(size_t)q] = 0;      cost_[(size_t)q] = -one;
        }
        std::fill(closed_.begin(), closed_.end(), 0u);
        std::fill(price_.begin(), price_.end(), 0);
        std::fill(excess_.begin(), excess_.end(), 0);
        std::fill(cur_.begin(), cur_.end(), 0);
    }

    // The cheapest way for one more unit from `source` to `sink`, if it costs less than `limit`: into way_. No reduced cost is below
    // -1, true costs are multiples of n + 1 and no way has more than n arcs, so with one added to every arc the shortest way is the
    // cheapest one. It is looked for from both ends, always from the one that has cost less so far, until both together have gone as
    // far. Then prices change by how far that was, so that still no reduced cost is below -1 when a unit takes this way.
    struct Reach {
        std::vector<Wide> dist;
        std::vector<int64_t> via;   // the arc to it from this end
        std::vector<uint32_t> seen; // in which search
        std::vector<int32_t> reached;
        std::vector<std::pair<Wide, int32_t>> queue;
        uint64_t work = 0;
    };
    std::array<Reach, 2> reach_;
    std::vector<uint32_t> on_way_;
    std::vector<int64_t> way_, paying_;
    std::vector<int32_t> refine_queue_;
    static constexpr size_t kDialCap = 2048u;
    std::array<int32_t, kDialCap> dial_head_{};
    std::vector<int32_t> dial_prev_, dial_next_, dial_bkt_;
    size_t max_dial_b_ = 0u;
    std::vector<Wide> lp_dist_;
    std::vector<std::pair<Wide, int32_t>> lp_heap_;
    uint32_t n_searches_ = 0;
    bool search(int32_t source, int32_t sink, Wide limit) {
        const uint32_t now = ++n_searches_;
        for (auto& r : reach_) {
            if (r.seen.size() != (size_t)n_) { r.dist.assign((size_t)n_, 0); r.via.assign((size_t)n_, -1); r.seen.assign((size_t)n_, 0u); }
            r.reached.clear();
            r.queue.clear();
            r.work = 0;
        }
        Wide best = limit;
        int32_t meet = -1;
        auto label = [&](size_t end, int32_t v, Wide d, int64_t via) {
            Reach& r = reach_[end];
            const bool known = r.seen[(size_t)v] == now;
            if (known && r.dist[(size_t)v] <= d) return;
            if (!known) r.reached.push_back(v);
            r.seen[(size_t)v] = now;
            r.dist[(size_t)v] = d;
            r.via[(size_t)v] = via;
            r.queue.push_back({d, v});
            std::push_heap(r.queue.begin(), r.queue.end(), std::greater<>());
            const Reach& o = reach_[1 - end];
            if (o.seen[(size_t)v] == now && d + o.dist[(size_t)v] < best) { best = d + o.dist[(size_t)v]; meet = v; }
        };
        label(0, source, 0, -1);
        label(1, sink, 0, -1);
        auto next = [&](size_t end) { // how far this end has come
            Reach& r = reach_[end];
            while (!r.queue.empty() && r.queue.front().first > r.dist[(size_t)r.queue.front().second]) { std::pop_heap(r.queue.begin(), r.queue.end(), std::greater<>()); r.queue.pop_back(); }
            return r.queue.empty() ? kFar : r.queue.front().first;
        };
        std::array<Wide, 2> far{next(0), next(1)};
        while (far[0] + far[1] < best) {
            auto work = [&](size_t end) { const auto v = (size_t)reach_[end].queue.front().second; return reach_[end].work + (uint64_t)(off_[v + 1] - off_[v]); };
            const size_t end = work(0) <= work(1) ? 0 : 1;
            Reach& r = reach_[end];
            const int32_t v = r.queue.front().second;
            std::pop_heap(r.queue.begin(), r.queue.end(), std::greater<>());
            r.queue.pop_back();
            r.work = work_of(r.work, v);
            const Wide d = far[end];
            for (int64_t k = off_[(size_t)v]; k < off_[(size_t)v + 1]; ++k) {
                const int64_t a = end == 0 ? k : rev_[(size_t)k]; // from this end: v's arcs out; from the other: those into v
                if (res_[(size_t)a] <= 0 || closed_[(size_t)a]) continue;
                const int32_t w = to_[(size_t)k];
                const Wide reduced_cost = end == 0 ? cost_[(size_t)a] + price_[(size_t)v] - price_[(size_t)w] : cost_[(size_t)a] + price_[(size_t)w] - price_[(size_t)v];
                if (const Wide dw = d + reduced_cost + 1; dw < best) label(end, w, dw, a);
            }
            far[end] = next(end);
        }
        work_ += reach_[0].work + reach_[1].work;
        way_.clear();
        if (meet < 0 && limit == kFar) return false;
        const Wide at_source = std::min(far[0], best), at_sink = best - at_source;
        for (int32_t v : reach_[0].reached) if (const Wide d = reach_[0].dist[(size_t)v]; d < at_source) set_price(v, price_[(size_t)v] + d - at_source);
        for (int32_t v : reach_[1].reached) if (const Wide d = reach_[1].dist[(size_t)v]; d < at_sink) set_price(v, price_[(size_t)v] + at_sink - d);
        if (meet < 0) return false;
        for (int32_t v = meet; v != source; v = to_[(size_t)rev_[(size_t)way_.back()]]) way_.push_back(reach_[0].via[(size_t)v]);
        std::reverse(way_.begin(), way_.end());
        for (int32_t v = meet; v != sink; v = to_[(size_t)way_.back()]) way_.push_back(reach_[1].via[(size_t)v]);
        // A loop costs nothing: it is left out.
        on_way_.resize((size_t)n_, 0u);
        on_way_[(size_t)source] = 0u;
        size_t kept = 0;
        for (size_t i = 0; i < way_.size(); ++i) {
            const int32_t w = to_[(size_t)way_[i]];
            if (const size_t before = on_way_[(size_t)w]; w == source || (before > 0 && before <= kept && to_[(size_t)way_[before - 1]] == w)) { kept = w == source ? 0 : before; continue; }
            way_[kept++] = way_[i];
            on_way_[(size_t)w] = (uint32_t)kept;
        }
        way_.resize(kept);
        return true;
    }
    uint64_t work_of(uint64_t so_far, int32_t v) const { return so_far + 1u + (uint64_t)(off_[(size_t)v + 1] - off_[(size_t)v]); }

    // Lowers all prices at once so that a chain of paying arcs leads from every node with excess to one that lacks flow
    // (runtime only): searches backwards from those, where an arc of reduced cost c is floor(c / eps) + 1 >= 0 long. Nodes
    // beyond the last one with excess move together with it.
    void lower_prices(Wide eps) {
        lp_dist_.assign((size_t)n_, kFar);
        lp_heap_.clear();
        if (dial_prev_.size() < (size_t)n_) {
            dial_head_.fill(-1);
            dial_prev_.assign((size_t)n_, -1);
            dial_next_.assign((size_t)n_, -1);
            dial_bkt_.assign((size_t)n_, -1);
        } else {
            for (size_t bi = 0; bi <= max_dial_b_; ++bi) {
                for (int32_t u = dial_head_[bi]; u >= 0; ) {
                    const int32_t nx = dial_next_[(size_t)u];
                    dial_bkt_[(size_t)u] = -1;
                    u = nx;
                }
                dial_head_[bi] = -1;
            }
        }
        max_dial_b_ = 0u;
        size_t waiting = 0, dial_rem = 0;
        auto dial_unlink = [&](int32_t u) {
            const int32_t bi = dial_bkt_[(size_t)u];
            if (bi < 0) return;
            const int32_t pr = dial_prev_[(size_t)u], nx = dial_next_[(size_t)u];
            if (pr >= 0) dial_next_[(size_t)pr] = nx; else dial_head_[(size_t)bi] = nx;
            if (nx >= 0) dial_prev_[(size_t)nx] = pr;
            dial_bkt_[(size_t)u] = -1;
            --dial_rem;
        };
        auto dial_push = [&](int32_t u, size_t bi) {
            const int32_t hd = dial_head_[bi];
            dial_prev_[(size_t)u] = -1;
            dial_next_[(size_t)u] = hd;
            if (hd >= 0) dial_prev_[(size_t)hd] = u;
            dial_head_[bi] = u;
            dial_bkt_[(size_t)u] = (int32_t)bi;
            if (bi > max_dial_b_) max_dial_b_ = bi;
            ++dial_rem;
        };
        auto& dist = lp_dist_;
        for (int32_t v = 0; v < n_; ++v) {
            if (excess_[(size_t)v] < 0) { dist[(size_t)v] = 0; dial_push(v, 0u); }
            waiting += excess_[(size_t)v] > 0;
        }
        size_t cur_b = 0;
        Wide last = 0;
        while (waiting > 0 && (dial_rem > 0 || !lp_heap_.empty())) {
            Wide d = 0;
            int32_t w = -1;
            if (dial_rem > 0) {
                while (cur_b < kDialCap && dial_head_[cur_b] < 0) ++cur_b;
                if (cur_b < kDialCap) {
                    w = dial_head_[cur_b];
                    dial_unlink(w);
                    d = (Wide)cur_b;
                }
            }
            if (w < 0) {
                const auto top = lp_heap_.front();
                std::pop_heap(lp_heap_.begin(), lp_heap_.end(), std::greater<>());
                lp_heap_.pop_back();
                d = top.first;
                w = top.second;
                if (d > dist[(size_t)w]) continue;
            }
            last = d;
            waiting -= excess_[(size_t)w] > 0;
            for (int64_t b = off_[(size_t)w]; b < off_[(size_t)w + 1]; ++b) {
                const int64_t a = rev_[(size_t)b]; // from v to w
                if (res_[(size_t)a] <= 0) continue;
                const int32_t v = to_[(size_t)b];
                const Wide c = cost_[(size_t)a] + price_[(size_t)v] - price_[(size_t)w], dv = d + (c < 0 ? Wide(0) : c / eps + 1);
                if (dv < dist[(size_t)v]) {
                    dist[(size_t)v] = dv;
                    dial_unlink(v);
                    if (dv < (Wide)kDialCap) {
                        dial_push(v, (size_t)dv);
                    } else {
                        lp_heap_.push_back({dv, v});
                        std::push_heap(lp_heap_.begin(), lp_heap_.end(), std::greater<>());
                    }
                }
            }
        }
        for (int32_t v = 0; v < n_; ++v) price_[(size_t)v] -= eps * std::min(dist[(size_t)v], last);
    }

    void refine(Wide eps) {
        refine_queue_.clear();
        auto& queue = refine_queue_;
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
                ++work_;
                if (cur_[(size_t)v] == off_[(size_t)v + 1]) {
                    Wide best = -kFar;
                    work_ += (uint64_t)(off_[(size_t)v + 1] - off_[(size_t)v]);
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
    double conflict = 0.0;  // what speaks against one walk through both: k-mers of either parent, differences in the overlap (nats)
    uint64_t tie = 0;       // strand-symmetric identity used only to break exact ties
};
// Contained reads grouped by the set of unitigs that can explain them. Where several of a walk do, one does so for the walk: that in whose
// own part the middle of the read lies, up to the middle of the best overlap at either end. The others only stand in for it.
struct ReadClass {
    uint32_t beg = 0, end = 0; // slice of CopyFlowInput::members
    uint32_t n_reads = 0;
    uint32_t n_own = 0;        // the first so many have it in their own part; if none has, it is any of them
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
    std::vector<std::vector<float>> along; // per unitig: its reads by where their middle lies, from its beginning on, in equal parts of what is its own; none given: evenly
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
    // Where walks are known, a change can cost more than these prices: every traversal or use of an overlap beyond those of `now`, and
    // every one fewer than that. None given: nothing does.
    struct Beyond { double more = 0.0, less = 0.0; };
    std::vector<Beyond> units, edges;
    const struct WalkSolution* now = nullptr;
    std::vector<uint8_t> dirty_comp;
    const struct WalkSolution* prev_sol = nullptr;
};
struct WalkSolution {
    std::vector<int32_t> copies; // per unitig
    std::vector<int32_t> flow;   // per edge
    int64_t n_ends = 0;
    int32_t n_unbalanced = 0;    // overlaps whose number of uses had to be rounded
    std::vector<int64_t> span_ends;
    std::vector<int32_t> span_unbalanced;
};
struct CopyFlowSolution {
    WalkSolution walks;
    double depth = 0.0;          // single-copy depth
    double locus = 0.0;          // total depth of one locus: median over the sequence walked
    double eps = 0.5;            // artefact events per read
    double alike = 1.0;          // share of the reads at a place that have the same one, on average
    double minor = 0.0;          // molecules of few copies per read
    double low = 0.5;            // chance that a unitig received less than the average coverage
    double stop = 0.0;           // chance that a molecule ends at a given read end
    double length = 0.0;         // of all walks, in mean read lengths
    std::vector<double> share;   // coverage of every unitig relative to what its place has
    std::vector<double> relative; // coverage of its place relative to the average: along the genome it may change evenly (see CopyFlowModel::find_gradient)
    double gradient = 0.0;       // what stating that costs (nats)
    double drift = 0.0;          // the logarithm of the deepest against the shallowest
    std::vector<uint8_t> chimera; // unitigs that are chimeras unless they are walked (see CopyFlowModel::find_chimeras)
    double cost = 0.0;           // negative log-likelihood (nats)
    int n_rounds = 0;
    // A piece that shows haplotypes of its own at another depth is counted at that one (see CopyFlowModel::solve_apart): the depth
    // and the locus of every unitig, where it is not that of the rest (0). Empty: there is no such piece.
    std::vector<LocusScale> apart;
    LocusScale scale_of(size_t u) const { return apart.empty() || !(apart[u].depth > 0.0) ? LocusScale{depth, locus} : apart[u]; }
    double depth_of(size_t u) const { return scale_of(u).depth; }
    double locus_of(size_t u) const { return scale_of(u).locus; }
};

// The cheapest set of walks for given costs.
class WalkSolver {
public:
    // The networks behind a solution, one for every connected component. A solution at other costs starts from them.
    struct Network {
        std::unique_ptr<MinCostCirculation> net;
        std::vector<int32_t> most, rounded;
        Network clone() const {
            Network c;
            if (net) c.net = std::make_unique<MinCostCirculation>(*net);
            c.most = most;
            c.rounded = rounded;
            return c;
        }
    };
    using Memory = std::vector<Network>;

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
        span_of_.assign((size_t)U_, 0);
        for (int32_t u = 0; u < U_; ++u) { comp[(size_t)u] = find(u); uorder_[(size_t)u] = u; }
        for (size_t i = 0; i < edges_.size(); ++i) eorder_[i] = (int32_t)i;
        auto comp_of_edge = [&](int32_t e) { return comp[(size_t)(edges_[(size_t)e].a >> 1)]; };
        std::stable_sort(uorder_.begin(), uorder_.end(), [&](int32_t a, int32_t b) { return comp[(size_t)a] < comp[(size_t)b]; });
        std::stable_sort(eorder_.begin(), eorder_.end(), [&](int32_t a, int32_t b) { return comp_of_edge(a) < comp_of_edge(b); });
        for (size_t u = 0, e = 0; u < uorder_.size(); ) {
            const int32_t c = comp[(size_t)uorder_[u]];
            Span s{u, u, e, e};
            while (s.u1 < uorder_.size() && comp[(size_t)uorder_[s.u1]] == c) { local_[(size_t)uorder_[s.u1]] = (int32_t)(s.u1 - u); span_of_[(size_t)uorder_[s.u1]] = (int32_t)spans_.size(); ++s.u1; }
            while (s.e1 < eorder_.size() && comp_of_edge(eorder_[s.e1]) == c) ++s.e1;
            spans_.push_back(s);
            u = s.u1; e = s.e1;
        }
        span_sched_.resize(spans_.size());
        for (size_t si = 0; si < spans_.size(); ++si) span_sched_[si] = si;
        std::stable_sort(span_sched_.begin(), span_sched_.end(), [&](size_t a, size_t b) {
            const size_t wa = 2 * (spans_[a].e1 - spans_[a].e0) + (spans_[a].u1 - spans_[a].u0);
            const size_t wb = 2 * (spans_[b].e1 - spans_[b].e0) + (spans_[b].u1 - spans_[b].u0);
            return wa > wb;
        });
    }
    WalkSolver(int32_t, std::vector<CopyFlowEdge>&&) = delete; // the edges are kept by reference

    size_t num_spans() const noexcept { return spans_.size(); }
    int32_t span_of(int32_t u) const noexcept { return span_of_[(size_t)u]; }

    WalkSolution solve(const WalkCosts& cost, [[maybe_unused]] int n_threads, Memory* memory = nullptr) const {
        WalkSolution sol;
        sol.copies.assign((size_t)U_, 0);
        sol.flow.assign(edges_.size(), 0);
        sol.span_ends.assign(spans_.size(), 0);
        sol.span_unbalanced.assign(spans_.size(), 0);
        if (memory) memory->resize(spans_.size());
        int64_t ends = 0;
        int32_t unbalanced = 0;
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1) reduction(+:ends, unbalanced)
        for (size_t qi = 0; qi < span_sched_.size(); ++qi) {
            const size_t si = span_sched_[qi];
            const Span& s = spans_[si];
            if (cost.prev_sol && si < cost.dirty_comp.size() && !cost.dirty_comp[si] &&
                cost.prev_sol->span_ends.size() == spans_.size()) {
                for (size_t u = s.u0; u < s.u1; ++u) {
                    const size_t gu = (size_t)uorder_[u];
                    sol.copies[gu] = cost.prev_sol->copies[gu];
                }
                for (size_t e = s.e0; e < s.e1; ++e) {
                    const size_t ge = (size_t)eorder_[e];
                    sol.flow[ge] = cost.prev_sol->flow[ge];
                }
                sol.span_ends[si] = cost.prev_sol->span_ends[si];
                sol.span_unbalanced[si] = cost.prev_sol->span_unbalanced[si];
                ends += sol.span_ends[si];
                unbalanced += sol.span_unbalanced[si];
                continue;
            }
            Network own, &k = memory ? (*memory)[si] : own;
            settle(s, cost, k);
            MinCostCirculation& net = *k.net;
            net.keep();
            const int32_t sp_unb = round(s, k);
            k.rounded.clear();
            net.each_changed([&](int32_t arc) { k.rounded.push_back(arc); });
            const auto nu = (int32_t)(s.u1 - s.u0);
            std::vector<int32_t> open(2 * (size_t)nu, 0);
            for (size_t e = s.e0; e < s.e1; ++e) {
                const auto& o = edges_[(size_t)eorder_[e]];
                const int32_t f = sol.flow[(size_t)eorder_[e]] = uses(s, net, e) / 2;
                open[(size_t)node(o.a)] -= f;
                open[(size_t)node(o.b ^ 1)] -= f;
            }
            int64_t sp_ends = 0;
            for (int32_t i = 0; i < nu; ++i) {
                const int32_t x = std::max({(net.flow(2 * i) + net.flow(2 * i + 1)) / 2, -open[2 * (size_t)i], -open[2 * (size_t)i + 1]});
                sol.copies[(size_t)uorder_[s.u0 + (size_t)i]] = x;
                sp_ends += 2 * (int64_t)x + open[2 * (size_t)i] + open[2 * (size_t)i + 1];
            }
            sol.span_ends[si] = sp_ends;
            sol.span_unbalanced[si] = sp_unb;
            ends += sp_ends;
            unbalanced += sp_unb;
            net.forget();
        }
        sol.n_ends = ends;
        sol.n_unbalanced = unbalanced;
        return sol;
    }

    // The best walks that pass unitig `u`, after solve() at the same costs and with this memory: the unitigs that may be walked more or
    // less often than before, and all overlaps that may be used more or less often, with how often.
    size_t component_of(size_t u) const noexcept { return (size_t)span_of_[u]; }
    struct Through { std::vector<std::pair<int32_t, int32_t>> units, edges; };
    Through through(size_t u, const WalkCosts& cost, Memory& memory) const {
        const Span& s = spans_[(size_t)span_of_[u]];
        Network& k = memory[(size_t)span_of_[u]];
        const int32_t nu = (int32_t)(s.u1 - s.u0), i = local_[u];
        Through t;
        auto tell = [&](MinCostCirculation& net, std::vector<int32_t> arcs) { // both strands together
            for (int32_t& arc : arcs) arc = arc < 2 * nu ? arc / 2 : arc < 6 * nu ? -1 : nu + (arc - 6 * nu) / 2;
            std::sort(arcs.begin(), arcs.end());
            arcs.erase(std::unique(arcs.begin(), arcs.end()), arcs.end());
            for (const int32_t a : arcs) {
                if (a < 0) continue;
                if (a < nu) t.units.push_back({uorder_[s.u0 + (size_t)a], (net.flow(2 * a) + net.flow(2 * a + 1)) / 2});
                else t.edges.push_back({eorder_[s.e0 + (size_t)(a - nu)], uses(s, net, s.e0 + (size_t)(a - nu)) / 2});
            }
        };
        MinCostCirculation& net = *k.net;
        std::vector<std::pair<int32_t, int32_t>> were;
        net.keep();
        MinCostCirculation::Convex c = law(cost, u, cap_of(s, cost));
        c.first = MinCostCirculation::fixed(-c.cap, c.cap);
        for (int32_t arc : {2 * i, 2 * i + 1}) net.set_cost(arc, c);
        bool found = net.settle();
        while (found && give_room(k, were, [&](const auto& visit) { net.each_changed([&](int32_t arc) { if (arc < 2 * nu) visit(arc / 2); }); })) found = net.settle();
        if (found) {
            round(s, k);
            std::vector<int32_t> arcs = k.rounded;
            net.each_changed([&](int32_t arc) { arcs.push_back(arc); });
            tell(net, std::move(arcs));
        }
        net.forget();
        while (!were.empty()) { k.most[(size_t)were.back().first] = were.back().second; were.pop_back(); }
        if (!found) { // so much changes that it is faster to begin anew
            WalkCosts all = cost;
            all.first[u] = -HUGE_VAL;
            Network own;
            settle(s, all, own);
            own.net->keep();
            round(s, own);
            std::vector<int32_t> arcs((size_t)(6 * nu) + 2 * (s.e1 - s.e0));
            std::iota(arcs.begin(), arcs.end(), 0);
            tell(*own.net, std::move(arcs));
        }
        return t;
    }

private:
    static constexpr int32_t kAny = 1 << 30; // walks that may use an overlap, or start or end somewhere
    struct Span { size_t u0, u1, e0, e1; };
    int32_t U_;
    const std::vector<CopyFlowEdge>& edges_;
    std::vector<int32_t> uorder_, eorder_, local_, span_of_;
    std::vector<Span> spans_;
    std::vector<size_t> span_sched_;

    int32_t node(int32_t ou) const { return 2 * local_[(size_t)(ou >> 1)] + (ou & 1); }
    static int32_t uses(const Span& s, const MinCostCirculation& net, size_t k) { // of an overlap on both strands
        const auto id = (int32_t)(6 * (s.u1 - s.u0) + 2 * (k - s.e0));
        return net.flow(id) + net.flow(id + 1);
    }
    // A unitig can always be walked on its own at the price of two walk ends, and a walk can always be cut in two at
    // that price. A traversal that gains more is certain and one that costs more is excluded, however large the
    // number: cutting costs off beyond two ends changes no optimum and keeps the arithmetic far from overflow.
    double cap_of(const Span& s, const WalkCosts& cost) const {
        double cap = 1.0;
        for (size_t i = s.u0; i < s.u1; ++i) for (const size_t v : {2 * (size_t)uorder_[i], 2 * (size_t)uorder_[i] + 1}) while (cap < 2.0 * cost.end[v] + 1.0) cap *= 2.0;
        return cap;
    }
    static MinCostCirculation::Convex law(const WalkCosts& cost, size_t u, double cap) {
        return beyond({MinCostCirculation::fixed(cost.first[u], cap), cost.next[u], cost.reads[u], cap}, cost.now ? cost.units[u] : WalkCosts::Beyond(), cost.now ? cost.now->copies[u] : 0);
    }
    static MinCostCirculation::Convex beyond(MinCostCirculation::Convex c, const WalkCosts::Beyond& b, int32_t now) {
        c.at = now;
        c.more = MinCostCirculation::fixed(b.more, c.cap);
        c.less = MinCostCirculation::fixed(b.less, c.cap);
        return c;
    }

    // The optimum on both strands. Nodes: entry and exit of each oriented unitig, plus one hub where walks start and end. Arcs: every
    // unitig, all starts and ends, every overlap, each on both strands.
    void settle(const Span& s, const WalkCosts& cost, Network& k) const {
        constexpr uint64_t kTieMask = 65535; // ties are broken below 0.001 nat
        const auto nu = (int32_t)(s.u1 - s.u0);
        const int32_t hub = 4 * nu;
        auto unit = [&](int32_t i) { return (size_t)uorder_[s.u0 + (size_t)i]; };
        const double cap = cap_of(s, cost);
        auto fixed = [&](double nats) { return MinCostCirculation::fixed(nats, cap); };
        auto start = [&](int32_t v) { return fixed(cost.end[2 * unit(v >> 1) + (size_t)((v & 1) ^ 1)]); };
        auto stop = [&](int32_t v) { return fixed(cost.end[2 * unit(v >> 1) + (size_t)(v & 1)]); };
        auto join = [&](size_t e) { return fixed(cost.edge[(size_t)eorder_[e]]) + (int64_t)(edges_[(size_t)eorder_[e]].tie & kTieMask); };
        const bool given = !cost.copies.empty();
        if (!k.net) {
            for (int32_t i = 0; i < nu; ++i) k.most.push_back(given ? std::max(1, cost.copies[unit(i)]) : cost.guess[unit(i)]); // traversals allowed
            k.net = std::make_unique<MinCostCirculation>(4 * nu + 1);
            for (int32_t v = 0; v < 2 * nu; ++v) {
                const size_t u = unit(v >> 1);
                // A fixed traversal can always start and end at this unitig
                // for less than cap. Charging -cap makes every one present.
                if (given) k.net->add_arc(2 * v, 2 * v + 1, k.most[(size_t)(v >> 1)], fixed(cost.copies[u] > 1 ? -cap : cost.first[u]));
                else k.net->add_arc(2 * v, 2 * v + 1, k.most[(size_t)(v >> 1)], law(cost, u, cap));
            }
            for (int32_t v = 0; v < 2 * nu; ++v) { k.net->add_arc(hub, 2 * v, kAny, start(v)); k.net->add_arc(2 * v + 1, hub, kAny, stop(v)); }
            for (size_t e = s.e0; e < s.e1; ++e) {
                const auto& o = edges_[(size_t)eorder_[e]];
                const int32_t most = o.a == (o.b ^ 1) ? 0 : kAny; // an end that overlaps itself joins nothing
                k.net->add_arc(2 * node(o.a) + 1, 2 * node(o.b), most, join(e));
                k.net->add_arc(2 * node(o.b ^ 1) + 1, 2 * node(o.a ^ 1), most, join(e));
            }
            k.net->solve();
        } else {
            for (int32_t v = 0; v < 2 * nu; ++v) { k.net->set_cost(v, law(cost, unit(v >> 1), cap)); k.net->set_cost(2 * nu + 2 * v, start(v)); k.net->set_cost(2 * nu + 2 * v + 1, stop(v)); }
            for (size_t e = s.e0; e < s.e1; ++e) {
                const auto d = (size_t)eorder_[e], arc = 6 * (size_t)nu + 2 * (e - s.e0);
                const bool convex = k.net->is_convex((int32_t)arc) || (cost.now && (cost.edges[d].more > 0.0 || cost.edges[d].less > 0.0));
                for (int32_t strand : {0, 1}) {
                    if (convex) k.net->set_cost((int32_t)arc + strand, beyond({join(e), -HUGE_VAL, 0.0, cap}, cost.now ? cost.edges[d] : WalkCosts::Beyond(), cost.now ? cost.now->flow[d] : 0));
                    else k.net->set_cost((int32_t)arc + strand, join(e));
                }
            }
            if (!k.net->settle()) k.net->solve();
        }
        std::vector<std::pair<int32_t, int32_t>> were;
        while (!given && give_room(k, were, [&](const auto& visit) { for (int32_t i = 0; i < nu; ++i) visit(i); })) if (!k.net->settle()) k.net->solve();
    }
    // The number of traversals has no limit, but small ones make the search fast. All costs are convex: an optimum in
    // which no unitig is at its limit is the optimum without any. Otherwise those that are get more room.
    static constexpr int32_t kNoLimit = 1 << 24; // more than any genome repeats a sequence; keeps sums in range
    template <class Each> // visits the unitigs that may be at their limit
    static bool give_room(Network& k, std::vector<std::pair<int32_t, int32_t>>& were, const Each& each) {
        std::vector<int32_t> full;
        each([&](int32_t i) { if (const int32_t most = k.most[(size_t)i]; most < kNoLimit && std::max(k.net->flow(2 * i), k.net->flow(2 * i + 1)) >= most) full.push_back(i); });
        std::sort(full.begin(), full.end());
        full.erase(std::unique(full.begin(), full.end()), full.end());
        for (const int32_t i : full) {
            int32_t& most = k.most[(size_t)i];
            were.push_back({i, most});
            most = most < kNoLimit / 8 ? 8 * most : kNoLimit;
            for (int32_t arc : {2 * i, 2 * i + 1}) k.net->allow(arc, most);
        }
        return !full.empty();
    }

    // On both strands together the optimum is integral, and the mean of the two strands is an optimum as well. Only
    // in a tangle without orientation it may use an overlap half a time more. Such an overlap is held to either
    // whole number, the better of the two is kept, and so on until no half is left. Returns how many there were.
    int32_t round(const Span& s, Network& k) const {
        MinCostCirculation& net = *k.net;
        for (int32_t n = 0; ; ++n) {
            size_t odd = s.e1;
            for (size_t e = s.e0; e < s.e1; ++e) if ((uses(s, net, e) & 1) && (odd == s.e1 || edges_[(size_t)eorder_[e]].tie < edges_[(size_t)eorder_[odd]].tie)) odd = e;
            if (odd == s.e1) return n;
            const auto id = (int32_t)(6 * (s.u1 - s.u0) + 2 * (odd - s.e0));
            const int32_t fewer = uses(s, net, odd) / 2;
            const auto before = net.state();
            auto hold = [&](bool more) { return more ? net.limit(id, fewer + 1, kAny) && net.limit(id + 1, fewer + 1, kAny) : net.limit(id, 0, fewer) && net.limit(id + 1, 0, fewer); };
            const bool can_more = hold(true);
            const int64_t cost_more = net.spent_since(before);
            net.take_back(before);
            const bool can_fewer = hold(false);
            if (can_more && (!can_fewer || cost_more < net.spent_since(before))) { net.take_back(before); hold(true); }
            else if (!can_fewer) { net.take_back(before); return n + 1; }
        }
    }
};

// Alternates between the most likely walks and what they imply for as long as the likelihood improves:
//   reads:  a contained read is shared by the unitigs that can explain it in proportion to their copies;
//   rates:  their maximum-likelihood values for the present walks (one pseudo-event each).
class CopyFlowModel {
public:
    // `even`: a gradient is not looked for.
    explicit CopyFlowModel(const CopyFlowInput& in, int n_threads = 1, bool even = false)
        : in_(in), solver_((int32_t)in.units.size(), in.edges), n_threads_(n_threads), even_(even) {
        // The walk length is the length of all unitigs used minus the overlaps between them. Every unitig is given half
        // of its best overlap at either end; a worse overlap, or a walk end, returns the difference.
        const size_t U = in_.units.size();
        half_.assign(2 * U, 0.0);
        for (const auto& e : in_.edges) for (const size_t v : {(size_t)e.a, (size_t)(e.b ^ 1)}) half_[v] = std::max(half_[v], 0.5 * e.overlap);
        listed_at_.assign(2 * U + 1, 0);
        for (const auto& x : in_.listed) ++listed_at_[(size_t)x.exit + 1];
        for (size_t v = 0; v < 2 * U; ++v) listed_at_[v + 1] += listed_at_[v];
        for (size_t u = 0; u < U; ++u) advance_.push_back(std::max(in_.units[u].length - half_[2 * u] - half_[2 * u + 1], kShortest));
        agreeing_.resize(U, 0.0);
        for (size_t u = 0; u < U; ++u) agreeing_[u] = (double)in_.units[u].n_own;
        for (const auto& c : in_.classes) for (uint32_t k = c.beg; k < c.end; ++k) agreeing_[(size_t)in_.members[k]] += (double)c.n_reads;
        alone_.assign(U, 1u);
        for (const auto& e : in_.edges) if (e.a >> 1 != e.b >> 1) alone_[(size_t)(e.a >> 1)] = alone_[(size_t)(e.b >> 1)] = 0u;
        auto index = [](size_t n, std::vector<size_t>& from, std::vector<int32_t>& at, const auto& each) { // each(add): calls add(where, what)
            from.assign(n + 1, 0);
            each([&](size_t where, size_t) { ++from[where + 1]; });
            for (size_t i = 0; i < n; ++i) from[i + 1] += from[i];
            at.resize(from[n]);
            std::vector<size_t> next(from.begin(), from.end() - 1);
            each([&](size_t where, size_t what) { at[next[where]++] = (int32_t)what; });
        };
        index(2 * U, edges_from_, edges_at_, [&](const auto& add) { for (size_t e = 0; e < in_.edges.size(); ++e) { add((size_t)in_.edges[e].a, e); add((size_t)(in_.edges[e].b ^ 1), e); } });
        index(U, classes_from_, classes_of_, [&](const auto& add) { for (size_t r = 0; r < in_.classes.size(); ++r) for (uint32_t k = in_.classes[r].beg; k < in_.classes[r].end; ++k) add((size_t)in_.members[k], 2 * r + (k >= first_of_second(in_.classes[r]) ? 1 : 0)); });
    }

    // The scale is a matter of parsimony: walking everything twice at half the depth explains the reads just as well. Of
    // two scales the one that leaves less sequence unexplained is taken; at one scale, the likelier walks. The search starts
    // where the typical stretch of sequence is walked once, or the one that the typical read is from: most sequence may be
    // foreign DNA that few reads show, most reads may be from a plasmid. The genome is what the walks found first are typically
    // through: at another depth its places must have their full share of the reads as well. From there the search goes on to twice the
    // depth and so on; and to where that stretch is walked twice, three times and so on, until merely stating the copy numbers
    // leaves more unexplained than the best solution does in all. The likelihood alone always gains from a finer scale, so that a
    // search ends as soon as it reaches the next one. A finer scale says that the whole genome is there more often: it is taken only
    // if that is as certain as an ordinary join, by which a walk goes on where it could end. A search can get stuck, so every one is
    // made from several guesses of how reads are shared: evenly, by density, and not at all, as if every unitig had all that it
    // holds. Evenly shared, a place over which reads with errors of their own lie looks as if it were less deep, and where many do
    // as if nothing were there; the depths above are tried first.
    CopyFlowSolution solve() const {
        CopyFlowSolution best = at_one_depth(nothing_walked());
        if (best.depth > 0.0) solve_apart(best);
        const std::vector<int32_t> open = open_ends(best.walks);
        best.walks.n_ends = std::accumulate(open.begin(), open.end(), int64_t{0});
        carina::trim_heap();
        return best;
    }
    // Is anything known already, then at the finest scale that there can be.
    CopyFlowSolution at_one_depth(CopyFlowSolution best) const {
        const std::array<Reads, 3> guess{share_reads(std::vector<int32_t>(in_.units.size(), 1)), shared_by_density(), shared_by_none()};
        const double all_held = typical_densities(guess[2])[0];
        std::vector<CopyFlowSolution> others;
        double from = 0.0; // where the search began that led to the best
        auto one_scale = [](double a, double b) { return std::round(std::max(a, b) / std::min(a, b)) == 1.0; };
        auto at_one_scale = [&](const CopyFlowSolution& a, const CopyFlowSolution& b) { return times_walked(a) == times_walked(b) && one_scale(a.depth, b.depth); };
        auto at_full_share = [&](const CopyFlowSolution& s) { return s.depth > 0.0 && typical_share(s, s) >= std::sqrt(0.5); }; // else that is another scale
        auto take_if_better = [&](CopyFlowSolution s) {
            if (best.depth > 0.0 && typical_share(best, s) < std::sqrt(0.5)) return false; // that would be another scale
            bool better = !(best.depth > 0.0);
            if (!better && at_one_scale(s, best)) better = s.cost < best.cost;
            else if (!better) {
                const auto [now, then] = unexplained(best, s);
                better = (now - then) * s.depth > (s.depth < best.depth ? -std::log(s.stop) : 0.0);
            }
            if (better) std::swap(best, s);
            if (s.depth > 0.0) others.push_back(std::move(s));
            return better;
        };
        struct Start { double depth, least; const Reads* guess; };
        auto search = [&](const std::vector<Start>& starts, bool upwards, const auto& goes_on) {
            std::vector<std::vector<std::pair<double, CopyFlowSolution>>> found(starts.size()); // from where, and what
            const int ns = (int)starts.size();
            const int outer_nt = (n_threads_ > 1 && ns > 1) ? std::min(n_threads_, ns) : 1;
            const int inner_nt = std::max(1, n_threads_ / std::max(1, outer_nt));
            #pragma omp parallel for if(outer_nt > 1) num_threads(outer_nt) schedule(dynamic, 1)
            for (size_t i = 0; i < starts.size(); ++i) {
                double depth = starts[i].depth;
                CopyFlowSolution s = descend(depth, *starts[i].guess, starts[i].least, !upwards, inner_nt); // chimeras can be told only once the scale is known
                for (bool go_on = true; go_on && at_full_share(s); ) {
                    found[i].push_back({depth, s});
                    if (!upwards) break;
                    const double now = s.depth;
                    depth = 2.0 * now;
                    s = coarser(std::move(s), inner_nt);
                    go_on = !(s.depth > 0.0 && one_scale(s.depth, now));
                    if (!go_on && at_full_share(s)) found[i].push_back({depth, std::move(s)});
                }
            }
            bool better = false;
            for (size_t i = 0; i < starts.size() && goes_on(starts[i].depth); ++i) for (auto& [depth, s] : found[i]) if (take_if_better(std::move(s))) { better = true; from = depth; }
            return better;
        };
        auto always = [](double) { return true; };
        auto add = [&](std::vector<Start>& starts, double depth, double least) { // shared by none there would be too many walks where it is less deep
            for (const Reads& g : guess) if (&g != &guess[2] || depth >= all_held || one_scale(depth, all_held)) starts.push_back({depth, least, &g});
        };
        const double finest = best.depth;
        std::vector<Start> starts;
        for (const Reads& g : guess) for (const double depth : typical_densities(g)) if (depth > finest && std::none_of(starts.begin(), starts.end(), [&](const Start& s) { return one_scale(s.depth, depth); })) add(starts, depth, finest);
        search(starts, true, always);
        if (!(best.depth > 0.0)) return best;
        WalkSolver::Memory memory;
        best = stand_still(std::move(best), memory, 0.0, true);
        if (!(finest > 0.0)) {
            const double begun = from;
            auto worth_it = [&](double depth) { return depth >= 1.0 && statement(best, depth) < best.cost / best.depth + statement(best, best.depth); }; // thinner than one read, nothing is contiguous
            starts.clear();
            for (double k = 2.0; worth_it(begun / k); k += 1.0) add(starts, begun / k, begun / (k + 1.0));
            search(starts, false, worth_it);
        }
        starts.clear(); // now that the scale is known the first walks can be chosen at it
        add(starts, best.depth, 0.5 * best.depth);
        search(starts, false, always);
        for (const auto& s : others) if (at_one_scale(s, best)) improve(s.walks, best); // the best parts of all that were found there
        return refine(std::move(best));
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
    double join_cost(const CopyFlowSolution& sol, size_t p, size_t q, double overlap) const { return sol.depth_of(p >> 1) * detour(sol, p, q, overlap); }
    // Reads over one locus, where a unitig lies or where two of them overlap.
    double locus_at(const CopyFlowSolution& sol, size_t u) const { return sol.locus_of(u) * sol.relative[u]; }
    double locus_at_join(const CopyFlowSolution& sol, size_t e) const {
        const size_t u = (size_t)in_.edges[e].a >> 1, v = (size_t)in_.edges[e].b >> 1;
        return sol.locus_of(u) * (0.5 * (sol.relative[u] + sol.relative[v]));
    }
    double edge_cost(const CopyFlowSolution& sol, size_t e) const { return sol.depth_of((size_t)in_.edges[e].a >> 1) * detour(sol, e) + in_.edges[e].conflict; }
    // One walk end at an exit: its price (nats), how likely the molecule ends there, and the walk length it adds.
    struct End { double cost = 0.0, stops = 0.0, length = 0.0; };
    // The molecule ends here, or no read happened to continue it; no overlap shortens the walk. Or the walk goes on to a
    // read that the index did not list. That read overlaps by t, no other one does by more, and of those that do by less
    // none was listed; with depth d and listed share f that has the probability
    //     integral of d (1 - f(t)) exp(-d (1 - t) - d F(t)) dt,   F(t) = integral of f up to t,
    // where each t saves the walk length t / 2 at this end, though no more than the end is charged for.
    End end_at(const CopyFlowSolution& sol, size_t side) const {
        const double share = level(sol, side >> 1), local = sol.depth_of(side >> 1) * share, half = half_[side];
        const double stops = std::log(sol.stop / (1.0 - sol.stop)) - local * half, chance = -local * (1.0 + half), seen = std::min(0.0, either(stops, chance)); // an end is never worth anything
        const End plain{-seen, std::exp(stops - seen), half * share};
        double unseen = 0.0, slope = 0.0, missed = 0.0; // the integral, its derivative by d, integral of 1 - f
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
        const double all = std::min(0.0, either(seen, std::log(unseen))), ours = std::exp(std::log(unseen) - all);
        return {-all, plain.stops * (1.0 - ours), std::max(0.0, share * (half * (1.0 - ours) - ours * slope / unseen))};
    }
    double end_cost(const CopyFlowSolution& sol, size_t side) const { return end_at(sol, side).cost; }
    // Evidence (nats) that two exits joined by overlap `e` belong together. Otherwise both walks end or go on unseen, and
    // the sequence they share lies at another locus as well.
    double joined_for_sure(const CopyFlowSolution& sol, size_t e) const {
        return end_cost(sol, (size_t)in_.edges[e].a) + end_cost(sol, (size_t)(in_.edges[e].b ^ 1)) - edge_cost(sol, e) - log_other_loci(places_of(e), locus_at_join(sol, e));
    }
    // Overlaps used only because reads were taken for chimeras: the best walks through such a unitig use them less often and
    // are not even `bar` nats less likely.
    std::vector<uint8_t> resting_on_chimeras(const CopyFlowSolution& sol, double bar) const {
        std::vector<uint8_t> doubt(in_.edges.size(), 0u);
        std::vector<uint8_t> has_edge(in_.units.size(), 0u);
        for (const auto& e : in_.edges) { has_edge[(size_t)(e.a >> 1)] = 1u; has_edge[(size_t)(e.b >> 1)] = 1u; }
        std::vector<size_t> out;
        for (size_t u = 0; u < in_.units.size(); ++u) if (sol.chimera[u] && sol.walks.copies[u] == 0 && has_edge[u]) out.push_back(u);
        if (out.empty()) return doubt;
        CopyFlowSolution at = sol;
        const WalkCosts cost = prices(at, share_reads(sol.walks.copies));
        WalkSolver::Memory memory;
        const WalkSolution best = solver_.solve(cost, n_threads_, &memory); // at the same rates
        const std::vector<int32_t> open = open_ends(best);
        // What a unitig costs with so many walks, of which so many go on by an overlap at either exit.
        auto price = [&](size_t w, int32_t walks, const std::array<int32_t, 2>& go_on) {
            double nats = 0.0;
            for (int32_t j = 1; j <= walks; ++j) nats += cost.traversal(w, j);
            for (size_t side : {0, 1}) nats += (double)(walks - go_on[side]) * cost.end[2 * w + side];
            return nats;
        };
        #pragma omp parallel num_threads(n_threads_)
        {
            WalkSolver::Memory tl_mem(memory.size());
            #pragma omp for schedule(dynamic, 8)
            for (size_t oi = 0; oi < out.size(); ++oi) {
                const size_t u = out[oi];
                const size_t si = solver_.component_of(u);
                if (!tl_mem[si].net && memory[si].net) tl_mem[si] = memory[si].clone();
                const WalkSolver::Through through = solver_.through(u, cost, tl_mem);
                std::map<size_t, std::array<int32_t, 3>> changed;
                double evidence = 0.0;
                for (const auto& [w, x] : through.units) changed[(size_t)w][2] = x - best.copies[(size_t)w];
                for (const auto& [e, f] : through.edges) {
                    const int32_t more = f - best.flow[(size_t)e];
                    if (more == 0) continue;
                    evidence += (double)more * cost.edge[(size_t)e] - (more < 0 ? log_other_loci(places_of((size_t)e), locus_at_join(sol, (size_t)e)) : 0.0);
                    for (const int32_t v : {in_.edges[(size_t)e].a, in_.edges[(size_t)e].b ^ 1}) changed[(size_t)(v >> 1)][(size_t)(v & 1)] += more;
                }
                for (const auto& [w, more] : changed) {
                    const int32_t x = best.copies[w];
                    const std::array<int32_t, 2> before{x - open[2 * w], x - open[2 * w + 1]}, now{before[0] + more[0], before[1] + more[1]};
                    evidence += price(w, std::max({x + more[2], now[0], now[1]}), now) - price(w, x, before);
                }
                if (evidence < bar) {
                    for (const auto& [e, f] : through.edges) {
                        if (f < best.flow[(size_t)e]) __atomic_store_n(&doubt[(size_t)e], 1u, __ATOMIC_RELAXED);
                    }
                }
            }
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
        for (size_t u = 0; u < length.size(); ++u) out.push_back({s.got[u], depth_at(sol, u) * length[u]});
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
    bool even_ = false;
    std::vector<double> half_;    // per exit: half of the best overlap there
    std::vector<size_t> listed_at_; // per exit: its first entry in CopyFlowInput::listed
    std::vector<double> advance_; // walk length a unitig adds between two neighbours
    std::vector<double> agreeing_; // all reads (own + paralog-shared) that agree with a unitig
    std::vector<uint8_t> alone_;  // unitigs that overlap no other one
    std::vector<size_t> edges_from_, classes_from_; // where in the next two the overlaps of every exit start, and the classes of reads of every unitig
    std::vector<int32_t> edges_at_, classes_of_;    // twice the class, and one more if the unitig only stands in

    // Coverage of a unitig against that which every place would have on average, and the reads per read length of one of its walks.
    double level(const CopyFlowSolution& sol, size_t u) const { return sol.share[u] * sol.relative[u]; }
    double depth_at(const CopyFlowSolution& sol, size_t u) const { return sol.depth_of(u) * sol.relative[u]; }

    // Walk length (at full coverage) that a join adds over the best overlaps at either exit.
    double detour(const CopyFlowSolution& sol, size_t p, size_t q, double overlap) const {
        return 0.5 * (level(sol, p >> 1) + level(sol, q >> 1)) * (half_[p] + half_[q] - overlap);
    }
    double detour(const CopyFlowSolution& sol, size_t e) const { return detour(sol, (size_t)in_.edges[e].a, (size_t)(in_.edges[e].b ^ 1), in_.edges[e].overlap); }

    struct Reads {
        std::vector<double> got;  // reads each unitig explains (an unused one: how many it would get)
        std::vector<double> sole; // reads nothing else in use explains
    };
    static uint32_t first_of_second(const ReadClass& c) { return c.n_own > 0 ? c.beg + c.n_own : c.end; }
    // Which part of a class is from a unitig walked so often (or if it were walked), and is it the only one? `all`: walks over those that
    // have these reads in their own part, and over those that stand in for them.
    static std::pair<double, bool> part_of(int32_t walks, const std::array<int64_t, 2>& all, bool stands_in) {
        const int64_t mine = std::max<int32_t>(1, walks), others = all[stands_in] - walks;
        if (stands_in && all[0] > 0) return {0.0, false};
        return {(double)mine / (double)(others + mine), others == 0 && (stands_in || all[1] == 0)};
    }
    Reads share_reads(const std::vector<int32_t>& x) const {
        Reads s;
        s.got.reserve(in_.units.size());
        for (const auto& u : in_.units) s.got.push_back((double)u.n_own);
        s.sole = s.got;
        for (const auto& c : in_.classes) {
            const uint32_t second = first_of_second(c);
            std::array<int64_t, 2> all{};
            for (uint32_t k = c.beg; k < c.end; ++k) all[k >= second] += x[(size_t)in_.members[k]];
            for (uint32_t k = c.beg; k < c.end; ++k) {
                const size_t u = (size_t)in_.members[k];
                const auto [part, only] = part_of(x[u], all, k >= second);
                s.got[u] += (double)c.n_reads * part;
                if (only) s.sole[u] += (double)c.n_reads;
            }
        }
        return s;
    }

    static double either(double x, double y) { const double m = std::max(x, y); return m == -HUGE_VAL ? m : m + std::log(std::exp(x - m) + std::exp(y - m)); }
    static double deviance(double n, double mean) { return mean - n + (n > 0.0 ? n * std::log(n / mean) : 0.0); }
    // Of the reads left out with a unitig, how many show an artefact of their own and how many one that another read shows. Reads can share
    // one only at a place where both are: there is a first one in every read length. And of two versions of a place the artefact is by
    // definition the one that fewer reads show: of more than half of all that are there, each has its own.
    std::array<double, 2> own_and_shared(size_t u, double reads) const {
        const double n = std::max(1.0, reads), places = std::clamp(in_.units[u].length, 1.0, n), shared = std::min(n - places, 0.5 * places * reads_over(u));
        return {n - shared, shared};
    }
    double reads_over(size_t u) const { return std::max(1.0, in_.units[u].total); } // a place of it
    double expected_alike(const CopyFlowSolution& sol, size_t u) const { return sol.alike * reads_over(u); } // further reads with the same artefact, on average
    // Where the reads of a unitig left out come from: the cost (nats), and the events it takes.
    struct Origin { double cost = 0.0, artefacts = 1.0, minor = 0.0; };
    Origin left_out(const CopyFlowSolution& sol, size_t u, double reads, double got = -1.0) const {
        const double event = -std::log(sol.eps / (1.0 - sol.eps)), n = std::max(1.0, reads);
        // One read starts an artefact, others share it, the next one does not; it replaces ordinary reads.
        if (!sol.chimera[u]) {
            const auto [own, shared] = own_and_shared(u, n);
            const double more = expected_alike(sol, u);
            return {own * (event + std::log1p(more)) + shared * std::log1p(1.0 / more), own};
        }
        const double places = std::max(1.0, 2.0 * sol.length * in_.read_length), coincidences = n - (sol.chimera[u] == kInStep ? 0.0 : 1.0);
        const double chimeras = n * event + coincidences * std::log(places);
        if (sol.chimera[u] == kInStep) return {chimeras, n}; // this is what reads that span a repeat look like
        // A unitig whose agreeing reads (sole + paralog-shared) fit full 1n chromosomal depth by exact
        // Poisson MDL is a chromosomal segment (e.g. a segdup), not a low-abundance foreign/somatic minor fraction.
        const double mean = depth_at(sol, u) * advance_[u];
        const double mean_full = depth_at(sol, u) * std::max(in_.units[u].length, advance_[u]);
        const double g = std::max(1.0, std::max(agreeing_[u], (got >= 0.0) ? got : n));
        if (mean_full > 0.0 && (g >= mean_full || deviance(g, mean_full) <= range_of_share(0.0, mean_full, g))) return {chimeras, n};
        const double minor = -std::log(sol.minor / (1.0 - sol.minor)) + range_of_share(0.0, mean, n);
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
    bool find_chimeras(const Reads& s, CopyFlowSolution& sol, int nt_use = -1) const {
        const int eff_nt = nt_use > 0 ? nt_use : n_threads_;
        (void)eff_nt;
        const size_t U = in_.units.size();
        const auto& x = sol.walks.copies;
        struct Next { size_t exit, edge; double overlap; bool used; };
        std::vector<size_t> off(2 * U + 1, 0);
        for (const auto& e : in_.edges) { ++off[(size_t)e.a + 1]; ++off[(size_t)(e.b ^ 1) + 1]; }
        for (size_t v = 0; v < 2 * U; ++v) off[v + 1] += off[v];
        std::vector<Next> next(off[2 * U]); // the exits that overlap each exit
        std::vector<size_t> fill = off;
        for (size_t e = 0; e < in_.edges.size(); ++e) {
            const size_t p = (size_t)in_.edges[e].a, q = (size_t)(in_.edges[e].b ^ 1);
            next[fill[p]++] = {q, e, in_.edges[e].overlap, sol.walks.flow[e] > 0};
            next[fill[q]++] = {p, e, in_.edges[e].overlap, sol.walks.flow[e] > 0};
        }
        std::vector<uint8_t> found(U, 0u);
        using Stop = std::pair<double, size_t>; // an exit met, and how far its unitig begins behind the start
        struct Side { std::vector<Stop> met, in_use; std::vector<uint32_t> seen; size_t done = 0; };
        #pragma omp parallel num_threads(eff_nt)
        {
        std::array<Side, 2> sides;
        for (auto& side : sides) side.seen.assign(2 * U, 0u);
        std::vector<double> contradict(U, 0.0); // by the reads that each unitig stands for
        struct Pass { uint32_t search = 0; int32_t times = 0; double start = 0.0; };
        std::vector<Pass> passes(2 * U); // of every exit
        uint32_t stamp = 0, searches = 0;
        #pragma omp for schedule(dynamic, 16)
        for (size_t u = 0; u < U; ++u) {
            if (x[u] > 0 || sol.chimera[u]) continue;
            auto beside = [&](const Stop& from, const Stop& to) { // does a walk get from the one to the other over that distance?
                const double distance = from.first + in_.units[u].length + to.first;
                std::priority_queue<Stop, std::vector<Stop>, std::greater<>> queue;
                constexpr double kSame = 1.0 / 64.0; // of a read length: ways that arrive so close to each other are one
                ++searches;
                queue.push({0.0, from.second ^ 1});
                while (!queue.empty()) {
                    const auto [d, w] = queue.top(); // the unitig ends there
                    queue.pop();
                    for (size_t k = off[w ^ 1]; k < off[(w ^ 1) + 1]; ++k) {
                        const size_t z = next[k].exit;
                        const double start = d - next[k].overlap;
                        if (!next[k].used || start > distance + 1.0) continue;
                        if (z == to.second && start >= distance - 1.0) return true;
                        Pass& p = passes[z];
                        if (p.search != searches) p = {searches, 0, -HUGE_VAL};
                        if (std::abs(start - p.start) < kSame || p.times >= x[z >> 1]) continue; // a unitig is passed no more often than it is walked
                        ++p.times;
                        p.start = start;
                        queue.push({start + in_.units[z >> 1].length, z});
                    }
                }
                return false;
            };
            // The unitigs in use on either side, over others that are not; until two of them show a version of a place.
            ++stamp;
            for (size_t end : {0, 1}) {
                Side& side = sides[end];
                side.met.assign(1, {0.0, (2 * u + end) ^ 1});
                side.in_use.clear();
                side.done = 0;
                side.seen[(2 * u + end) ^ 1] = stamp;
            }
            const auto &left = sides[0].in_use, &right = sides[1].in_use;
            bool version = false;
            while (!version) {
                const bool more[2] = {sides[0].done < sides[0].met.size(), sides[1].done < sides[1].met.size()};
                version = (!more[0] && left.empty()) || (!more[1] && right.empty());
                if (version || !(more[0] || more[1])) break;
                const size_t end = more[0] && (!more[1] || sides[0].done <= sides[1].done) ? 0 : 1;
                Side& side = sides[end];
                const size_t i = side.done++;
                const auto [d, w] = side.met[i];
                if (i > 0 && x[w >> 1] > 0) {
                    side.in_use.push_back({d, w});
                    for (const Stop& other : sides[1 - end].in_use) if (!version) version = other.second == w || (end == 0 ? beside({d, w}, other) : beside(other, {d, w}));
                    continue;
                }
                for (size_t k = off[w ^ 1]; k < off[(w ^ 1) + 1]; ++k) {
                    const size_t z = next[k].exit;
                    if (side.seen[z] == stamp) continue;
                    side.seen[z] = stamp;
                    side.met.push_back({d + (i > 0 ? in_.units[w >> 1].length : 0.0) - next[k].overlap, z});
                }
            }
            if (version) continue;
            const auto rivals = in_.contradicted_by(u);
            for (const auto& [v, reads] : rivals) contradict[v] += reads;
            // Reads that contradict it on a walk beside it from there. Those behind a join count for less if the sequence shared there has
            // other loci as well: they are from here only if the join is right, and it is one of so many.
            auto fewest = [&](const std::vector<Stop>& side) {
                double least = HUGE_VAL;
                for (const Stop& from : side) {
                    using Way = std::tuple<double, double, size_t, double>; // reads so far, where the last unitig ends, its near exit, how likely it is from here
                    std::priority_queue<Way, std::vector<Way>, std::greater<>> queue;
                    std::unordered_map<size_t, int32_t> passed;
                    queue.push({contradict[from.second >> 1], 0.0, from.second ^ 1, 1.0});
                    while (!queue.empty() && std::get<0>(queue.top()) < least) {
                        const auto [n, d, w, here] = queue.top();
                        queue.pop();
                        bool goes_on = false;
                        for (size_t k = off[w ^ 1]; k < off[(w ^ 1) + 1] && d < from.first + in_.units[u].length; ++k) {
                            const size_t z = next[k].exit;
                            if (!next[k].used || passed[z]++ >= x[z >> 1]) continue;
                            goes_on = true;
                            const double there = here / (1.0 + other_loci(places_of(next[k].edge), locus_at(sol, z >> 1)));
                            queue.push({n + there * contradict[z >> 1], d - next[k].overlap + in_.units[z >> 1].length, z, there});
                        }
                        if (!goes_on) least = n;
                    }
                }
                return least;
            };
            const bool shown = s.sole[u] > fewest(left) + fewest(right);
            for (const auto& r : rivals) contradict[r.first] = 0.0;
            if (!shown) continue;
            bool in_step = false;
            for (size_t i = 0; i < left.size() && !in_step; ++i) for (size_t j = 0; j < right.size() && !in_step; ++j) in_step = in_.same(left[i].second, right[j].second, -(left[i].first + in_.units[u].length + right[j].first));
            found[u] = in_step ? kInStep : kApart;
        }
        }
        bool any = false;
        for (size_t u = 0; u < U; ++u) if (found[u]) { sol.chimera[u] = found[u]; any = true; }
        return any;
    }
    double mean_reads(const CopyFlowSolution& sol, size_t u) const { return sol.depth_of(u) * level(sol, u) * advance_[u]; }
    // Reads over a unitig, whatever they show. Where reads are very deep not all have been counted; but those that it explains are there.
    double total(size_t u, double reads) const { return std::max(in_.units[u].total, reads / advance_[u]); }

    // Some places receive less coverage than the average: under-replicated heterochromatin, sequences the polymerase
    // dislikes, a second molecule of lower abundance. How much less is unknown, but the number of reads over the place,
    // whether they agree with each other or not, bounds it from below: it is what one locus usually has, times the
    // share, times the haplotypes present. A unitig takes the likeliest share within the bounds if that explains its
    // reads better than average coverage does, although such places are rare (`low`, estimated from the solution) and
    // the share has to be read off the same reads (its range over the width to which they determine it). A unitig that
    // overlaps no other one is no place in a genome but a molecule of its own (`minor`), such as foreign DNA in the sample.
    // Returned is the cost of the first of its walks: with the further ones it makes that of all there are now.
    double once(CopyFlowSolution& sol, size_t u, double reads) const {
        const double mean = depth_at(sol, u) * advance_[u], walks = (double)std::max(1, sol.walks.copies[u]);
        const double least = std::min(1.0, total(u, reads) / locus_at(sol, u));
        double& share = sol.share[u];
        share = std::max(least, std::min(1.0, reads / (walks * mean)));
        const double plain = -std::log(1.0 - sol.low);
        const double reduced = range_of_share(least, walks * mean, reads) - (alone_[u] ? std::log(sol.minor / (1.0 - sol.minor)) : std::log(sol.low));
        if (share < 1.0 && deviance(reads, walks * share * mean) + reduced < deviance(reads, walks * mean) + plain) return deviance(reads, share * mean) + reduced;
        share = 1.0;
        return deviance(reads, mean) + plain;
    }
    // What it costs (nats) that reads are from so many walks rather than from one.
    static double further(double reads, double mean, double walks) { return (walks - 1.0) * mean - reads * std::log(walks); }
    // Cost of leaving a unitig out. One so deeply covered that two traversals explain it better than one does is no
    // artefact (this also keeps the costs convex).
    double never(const CopyFlowSolution& sol, size_t u, double once, const Reads& s, double given = 0.0) const {
        return std::max(left_out(sol, u, s.sole[u], s.got[u]).cost + given, once - further(s.got[u], mean_reads(sol, u), 2.0));
    }
    // Walk length (at full coverage) that the joins and ends of these walks add to every unitig.
    std::vector<double> added_length(const CopyFlowSolution& sol, const std::vector<int32_t>& open) const {
        std::vector<double> more(in_.units.size(), 0.0);
        for (size_t e = 0; e < in_.edges.size(); ++e) {
            if (sol.walks.flow[e] == 0) continue;
            const size_t p = (size_t)in_.edges[e].a, q = (size_t)(in_.edges[e].b ^ 1);
            const double uses = 0.5 * (double)sol.walks.flow[e] * (level(sol, p >> 1) + level(sol, q >> 1));
            for (const size_t v : {p, q}) more[v >> 1] += uses * (half_[v] - 0.5 * in_.edges[e].overlap);
        }
        for (size_t v = 0; v < open.size(); ++v) if (open[v] > 0) more[v >> 1] += (double)open[v] * end_at(sol, v).length;
        return more;
    }
    // Reads that a unitig has beyond what its length calls for may lie where a join or an end makes the walk longer than the best
    // overlaps would: how much of its cost (nats) is not due. All in reads: seen, called for by its length, and by what is added.
    static double not_due(double n, double mean, double added) {
        const double there = std::min(n - mean, added);
        return there > 0.0 ? deviance(n, mean) - deviance(n - there, mean) + there : 0.0;
    }
    double not_due(const CopyFlowSolution& sol, const Reads& s, const std::vector<int32_t>& open) const {
        const std::vector<double> more = added_length(sol, open);
        double nats = 0.0;
        for (size_t u = 0; u < in_.units.size(); ++u) if (sol.walks.copies[u] > 0) nats += not_due(s.got[u], (double)sol.walks.copies[u] * mean_reads(sol, u), sol.depth_of(u) * more[u]);
        return nats;
    }
    // The reads that a unitig shares with others are theirs if it is left out. What that costs (nats): where these have more
    // reads than their length calls for it is worse, where they have too few it is better.
    std::vector<double> taken_from_others(const CopyFlowSolution& sol, const Reads& s) const {
        const auto& x = sol.walks.copies;
        const std::vector<double> more = sol.walks.flow.empty() ? std::vector<double>(x.size(), 0.0) : added_length(sol, open_ends(sol.walks)); // no walk yet
        std::vector<double> each(x.size(), 0.0), cost(x.size(), 0.0); // per read
        for (size_t u = 0; u < x.size(); ++u) {
            if (x[u] == 0 || !(sol.depth > 0.0)) continue;
            each[u] = std::log(std::max(1.0, s.got[u]) / std::max(1.0, (double)x[u] * mean_reads(sol, u) + sol.depth_of(u) * more[u]));
        }
        for (const auto& c : in_.classes) {
            const uint32_t second = first_of_second(c);
            std::array<double, 2> all{}, nats{};
            for (uint32_t k = c.beg; k < c.end; ++k) { const size_t u = (size_t)in_.members[k]; all[k >= second] += (double)x[u]; nats[k >= second] += (double)x[u] * each[u]; }
            for (uint32_t k = c.beg; k < c.end; ++k) {
                const size_t u = (size_t)in_.members[k], tier = k >= second;
                if (tier == 1 && all[0] > 0.0) continue;
                const double mine = (double)std::max<int32_t>(1, x[u]), others = all[tier] - (double)x[u];
                if (others > 0.0) cost[u] += (double)c.n_reads * mine / (others + mine) * (nats[tier] - (double)x[u] * each[u]) / others;
                else if (tier == 0 && all[1] > 0.0) cost[u] += (double)c.n_reads * nats[1] / all[1];
            }
        }
        return cost;
    }

    WalkCosts prices(CopyFlowSolution& sol, const Reads& s) const {
        [[maybe_unused]] const int eff_nt = n_threads_;
        const size_t U = in_.units.size(), E = in_.edges.size();
        WalkCosts c;
        std::vector<double> once_each(U);
        #pragma omp parallel for num_threads(eff_nt) schedule(static) if (eff_nt > 1 && U >= 4096u)
        for (size_t u = 0; u < U; ++u) once_each[u] = once(sol, u, s.got[u]);
        const std::vector<double> given = taken_from_others(sol, s);
        c.first.resize(U); c.next.resize(U); c.reads.resize(U); c.guess.resize(U);
        #pragma omp parallel for num_threads(eff_nt) schedule(static) if (eff_nt > 1 && U >= 4096u)
        for (size_t u = 0; u < U; ++u) {
            const double n = s.got[u], one = once_each[u], mean = mean_reads(sol, u);
            c.first[u] = in_.units[u].label + one - never(sol, u, one, s, given[u]);
            c.next[u] = in_.units[u].label + mean;
            c.reads[u] = n;
            c.guess[u] = std::max(2 + (int32_t)std::ceil(std::min(n, n / mean)), 2 * sol.walks.copies[u]);
        }
        c.edge.resize(E);
        #pragma omp parallel for num_threads(eff_nt) schedule(static) if (eff_nt > 1 && E >= 4096u)
        for (size_t e = 0; e < E; ++e) c.edge[e] = edge_cost(sol, e);
        c.end.resize(2 * U);
        #pragma omp parallel for num_threads(eff_nt) schedule(static) if (eff_nt > 1 && U >= 4096u)
        for (size_t v = 0; v < 2 * U; ++v) c.end[v] = end_cost(sol, v);
        return c;
    }

    // Copies of unitigs and uses of overlaps more, or fewer.
    struct Change { std::vector<std::pair<int32_t, int32_t>> units, edges; };
    // What two sets of walks do differently, one walk at a time. At the exits of unitigs an overlap used once more goes with another
    // one used once less, or with the unitig being walked once more, or with one walk end fewer. So the difference consists of
    // strings that begin and end with walk ends, or are closed; each can be taken alone. Strings that meet at an exit form a group.
    struct Difference { std::vector<Change> strings, groups; };
    Difference difference(const WalkSolution& from, const WalkSolution& to) const {
        struct Token { int32_t what, sign; bool is_edge; std::array<int32_t, 2> exit, next; }; // next: the token it goes with at either end
        std::vector<Token> tokens;
        std::vector<std::pair<int32_t, int32_t>> ends; // exit, 2 token + end
        auto add = [&](size_t what, bool is_edge, int32_t times, int32_t p, int32_t q) {
            for (int32_t k = std::abs(times); k > 0; --k) {
                for (int32_t end : {0, 1}) ends.push_back({end == 0 ? p : q, 2 * (int32_t)tokens.size() + end});
                tokens.push_back({(int32_t)what, times > 0 ? 1 : -1, is_edge, {p, q}, {-1, -1}});
            }
        };
        for (size_t e = 0; e < in_.edges.size(); ++e) if (from.flow[e] != to.flow[e]) add(e, true, to.flow[e] - from.flow[e], in_.edges[e].a, in_.edges[e].b ^ 1);
        for (size_t u = 0; u < in_.units.size(); ++u) if (from.copies[u] != to.copies[u]) add(u, false, to.copies[u] - from.copies[u], (int32_t)(2 * u), (int32_t)(2 * u + 1));
        std::sort(ends.begin(), ends.end());
        std::vector<int32_t> group(tokens.size());
        std::iota(group.begin(), group.end(), 0);
        auto find = [&](int32_t t) { while (group[(size_t)t] != t) t = group[(size_t)t] = group[(size_t)group[(size_t)t]]; return t; };
        std::array<std::vector<int32_t>, 3> at; // overlaps used more, overlaps used less, the unitig
        for (size_t i = 0, j = 0; i < ends.size(); i = j) {
            for (auto& a : at) a.clear();
            for (; j < ends.size() && ends[j].first == ends[i].first; ++j) {
                const Token& t = tokens[(size_t)(ends[j].second >> 1)];
                at[!t.is_edge ? 2 : t.sign > 0 ? 0 : 1].push_back(ends[j].second);
                const int32_t g = find(ends[i].second >> 1), h = find(ends[j].second >> 1);
                group[(size_t)std::max(g, h)] = std::min(g, h);
            }
            auto pair = [&](std::vector<int32_t>& a, std::vector<int32_t>& b) {
                for (; !a.empty() && !b.empty(); a.pop_back(), b.pop_back()) {
                    tokens[(size_t)(a.back() >> 1)].next[(size_t)(a.back() & 1)] = b.back();
                    tokens[(size_t)(b.back() >> 1)].next[(size_t)(b.back() & 1)] = a.back();
                }
            };
            pair(at[0], at[1]);
            if (!at[2].empty()) pair(at[tokens[(size_t)(at[2][0] >> 1)].sign > 0 ? 0 : 1], at[2]);
        }
        Difference d;
        std::vector<int32_t> of_group(tokens.size(), -1);
        std::vector<uint8_t> done(tokens.size(), 0u);
        auto put = [&](Change& c, size_t t) { (tokens[t].is_edge ? c.edges : c.units).push_back({tokens[t].what, tokens[t].sign}); };
        for (size_t t = 0; t < tokens.size(); ++t) {
            int32_t& g = of_group[(size_t)find((int32_t)t)];
            if (g < 0) { g = (int32_t)d.groups.size(); d.groups.emplace_back(); }
            put(d.groups[(size_t)g], t);
            if (done[t]) continue;
            d.strings.emplace_back();
            for (int32_t way : {0, 1}) for (int32_t at_end = 2 * (int32_t)t + way; at_end >= 0;) { // leave token by token, first at one end
                const size_t now = (size_t)(at_end >> 1);
                if (now != t || way == 0) {
                    if (done[now]) break;
                    done[now] = 1u;
                    put(d.strings.back(), now);
                }
                const int32_t met = tokens[now].next[(size_t)(at_end & 1)];
                at_end = met < 0 ? -1 : met ^ 1;
            }
        }
        return d;
    }

    // The cost of a set of walks at given rates, term by term, so that a change of a few walks costs no more than the terms it touches.
    class Ledger {
    public:
        Ledger(const CopyFlowModel& model, const CopyFlowSolution& sol) : m_(model), sol_(sol), reads_(model.share_reads(sol.walks.copies)), open_(model.open_ends(sol.walks)) {
            const size_t U = m_.in_.units.size(), E = m_.in_.edges.size();
            for (const auto& c : m_.in_.classes) {
                all_.push_back({});
                for (uint32_t k = c.beg; k < c.end; ++k) all_.back()[k >= first_of_second(c)] += sol_.walks.copies[(size_t)m_.in_.members[k]];
            }
            for (size_t u = 0; u < U; ++u) walked_.push_back(of_unit(u));
            for (size_t v = 0; v < 2 * U; ++v) { ends_.push_back(of_end(v)); }
            for (size_t e = 0; e < E; ++e) joins_.push_back(of_edge(e));
            for (size_t u = 0; u < U; ++u) extra_.push_back(of_extra(u));
            cost_ = m_.no_events(sol_) + std::accumulate(walked_.begin(), walked_.end(), 0.0) + std::accumulate(joins_.begin(), joins_.end(), 0.0) + std::accumulate(extra_.begin(), extra_.end(), 0.0);
            for (const auto& e : ends_) cost_ += e[0];
            unit_seen_.assign(U, 0u);
            class_seen_.assign(all_.size(), 0u);
            edge_seen_.assign(E, 0u);
        }
        double cost() const { return cost_; }
        const CopyFlowSolution& solution() const { return sol_; }

        // Of other walks the changes that make these likelier: groups first, then single strings, the best ones first.
        bool take(const WalkSolution& walks) {
            const double before = cost_;
            for (bool groups : {true, false}) for (bool better = true; better; ) {
                const Difference d = m_.difference(sol_.walks, walks);
                const auto& changes = groups ? d.groups : d.strings;
                std::vector<std::pair<double, size_t>> worth;
                for (size_t k = 0; k < changes.size(); ++k) if (const double cost = with(changes[k], cost_); cost < cost_) worth.push_back({cost, k});
                std::sort(worth.begin(), worth.end());
                better = false;
                for (const auto& [cost, k] : worth) {
                    const double now = cost_;
                    if (with(changes[k], cost_, true) < now) better = true;
                }
            }
            return cost_ < before - 1e-6;
        }

        // These walks were the best at these prices, and yet none of their changes is worth it. A price holds if everything else stays as it is,
        // but where several unitigs explain the same reads, or a rival takes them, more changes than that. What each string cost more than it was
        // priced at is put on all that it changes, evenly, so that the next best comes up. No string comes up twice, since what its changes cost
        // only ever grows. False if none was expected to be better.
        bool correct(const WalkSolution& walks, WalkCosts& cost) {
            cost.dirty_comp.assign(m_.solver_.num_spans(), 0u);
            bool expected = false;
            for (const Change& c : m_.difference(sol_.walks, walks).strings) {
                const double priced = at_prices(c, cost);
                if (!(priced < -1e-6) || !std::isfinite(priced)) continue;
                expected = true;
                const double each = (with(c, cost_) - cost_ - priced) / (double)(c.units.size() + c.edges.size());
                for (const auto& [u, d] : c.units) {
                    (d > 0 ? cost.units[(size_t)u].more : cost.units[(size_t)u].less) += each;
                    cost.dirty_comp[(size_t)m_.solver_.span_of(u)] = 1u;
                }
                for (const auto& [e, d] : c.edges) {
                    (d > 0 ? cost.edges[(size_t)e].more : cost.edges[(size_t)e].less) += each;
                    cost.dirty_comp[(size_t)m_.solver_.span_of(m_.in_.edges[(size_t)e].a >> 1)] = 1u;
                }
            }
            return expected;
        }

    private:
        const CopyFlowModel& m_;
        CopyFlowSolution sol_;
        Reads reads_;
        std::vector<int32_t> open_;
        std::vector<std::array<int64_t, 2>> all_;  // of every class of reads, the walks over the unitigs that explain it (see part_of)
        std::vector<double> walked_, joins_, extra_; // per unitig, per overlap; and per unitig what is not due (negative)
        std::vector<std::array<double, 2>> ends_;  // per exit: cost of the walk ends there, and the walk length they add
        double cost_ = 0.0;

        double of_unit(size_t u) {
            const int32_t x = sol_.walks.copies[u];
            const double n = reads_.got[u], one = m_.once(sol_, u, n);
            return x == 0 ? m_.never(sol_, u, one, reads_) : one + m_.further(n, m_.mean_reads(sol_, u), (double)x) + (double)x * m_.in_.units[u].label;
        }
        std::array<double, 2> of_end(size_t v) const {
            if (open_[v] <= 0) return {0.0, 0.0};
            const End end = m_.end_at(sol_, v);
            return {(double)open_[v] * end.cost, (double)open_[v] * end.length};
        }
        double of_edge(size_t e) const { return sol_.walks.flow[e] > 0 ? (double)sol_.walks.flow[e] * m_.edge_cost(sol_, e) : 0.0; }
        double of_extra(size_t u) const {
            const int32_t x = sol_.walks.copies[u];
            if (x == 0) return 0.0;
            double more = ends_[2 * u][1] + ends_[2 * u + 1][1];
            for (size_t v : {2 * u, 2 * u + 1}) for (size_t k = m_.edges_from_[v]; k < m_.edges_from_[v + 1]; ++k) {
                const size_t e = (size_t)m_.edges_at_[k];
                if (sol_.walks.flow[e] == 0) continue;
                const auto& d = m_.in_.edges[e];
                more += 0.5 * (double)sol_.walks.flow[e] * (m_.level(sol_, (size_t)(d.a >> 1)) + m_.level(sol_, (size_t)(d.b >> 1))) * (m_.half_[v] - 0.5 * d.overlap);
            }
            return -m_.not_due(reads_.got[u], (double)x * m_.mean_reads(sol_, u), sol_.depth_of(u) * more);
        }

        double at_prices(const Change& c, const WalkCosts& cost) const {
            double nats = 0.0;
            std::vector<std::pair<int32_t, int32_t>> units = c.units, ends;
            for (const auto& [e, d] : c.edges) { // no string takes an overlap once more and once less
                nats += (double)d * cost.edge[(size_t)e] + (d > 0 ? cost.edges[(size_t)e].more : cost.edges[(size_t)e].less);
                for (int32_t v : {m_.in_.edges[(size_t)e].a, m_.in_.edges[(size_t)e].b ^ 1}) ends.push_back({v, -d});
            }
            std::sort(units.begin(), units.end()); // one walk fewer and one more of the same unitig are none
            for (size_t i = 0, j = 0; i < units.size(); i = j) {
                const auto u = (size_t)units[i].first;
                int32_t x = sol_.walks.copies[u], to = x;
                for (; j < units.size() && units[j].first == units[i].first; ++j) to += units[j].second;
                for (int32_t v : {2 * (int32_t)u, 2 * (int32_t)u + 1}) ends.push_back({v, to - x});
                for (; x < to; ++x) nats += cost.traversal(u, x + 1) + cost.units[u].more;
                for (; x > to; --x) nats -= cost.traversal(u, x) - cost.units[u].less;
            }
            for (const auto& [v, d] : ends) nats += (double)d * cost.end[(size_t)v];
            return nats;
        }

        std::vector<uint8_t> unit_seen_, class_seen_, edge_seen_;
        std::vector<std::pair<double*, double>> undo_;
        void set(double& x, double value) { undo_.push_back({&x, x}); x = value; }
        void apply(const Change& c, int32_t sign) {
            for (const auto& [u, d] : c.units) {
                sol_.walks.copies[(size_t)u] += sign * d;
                for (int32_t v : {2 * u, 2 * u + 1}) open_[(size_t)v] += sign * d;
                for (size_t k = m_.classes_from_[(size_t)u]; k < m_.classes_from_[(size_t)u + 1]; ++k) all_[(size_t)(m_.classes_of_[k] >> 1)][(size_t)(m_.classes_of_[k] & 1)] += sign * d;
            }
            for (const auto& [e, d] : c.edges) {
                sol_.walks.flow[(size_t)e] += sign * d;
                for (int32_t v : {m_.in_.edges[(size_t)e].a, m_.in_.edges[(size_t)e].b ^ 1}) open_[(size_t)v] -= sign * d;
            }
        }
        // The cost with this change. It stays if that is less than `limit` and it is wanted.
        double with(const Change& c, double limit, bool keep = false) {
            apply(c, 1);
            undo_.clear();
            std::vector<int32_t> sharing, near, edges; // units whose reads change; whose joins, ends or neighbours do
            auto mark = [](std::vector<uint8_t>& seen, uint8_t bit, std::vector<int32_t>& list, int32_t i) { if (!(seen[(size_t)i] & bit)) { seen[(size_t)i] |= bit; list.push_back(i); } };
            std::vector<int32_t> classes;
            for (const auto& [u, d] : c.units) {
                mark(unit_seen_, 1u, sharing, u);
                for (size_t k = m_.classes_from_[(size_t)u]; k < m_.classes_from_[(size_t)u + 1]; ++k) mark(class_seen_, 1u, classes, m_.classes_of_[k] >> 1);
            }
            for (int32_t k : classes) for (uint32_t i = m_.in_.classes[(size_t)k].beg; i < m_.in_.classes[(size_t)k].end; ++i) mark(unit_seen_, 1u, sharing, m_.in_.members[i]);
            double cost = cost_;
            auto renew = [&](double& term, double value) { cost += value - term; set(term, value); };
            for (int32_t w : sharing) {
                const size_t u = (size_t)w;
                double got = (double)m_.in_.units[u].n_own, sole = got;
                for (size_t k = m_.classes_from_[u]; k < m_.classes_from_[u + 1]; ++k) {
                    const auto r = (size_t)(m_.classes_of_[k] >> 1);
                    const auto [part, only] = part_of(sol_.walks.copies[u], all_[r], (m_.classes_of_[k] & 1) != 0);
                    got += (double)m_.in_.classes[r].n_reads * part;
                    if (only) sole += (double)m_.in_.classes[r].n_reads;
                }
                set(reads_.got[u], got);
                set(reads_.sole[u], sole);
                const double share = sol_.share[u];
                renew(walked_[u], of_unit(u));
                mark(unit_seen_, 2u, near, w);
                if (sol_.share[u] == share) continue;
                undo_.push_back({&sol_.share[u], share});
                for (size_t k = m_.edges_from_[2 * u]; k < m_.edges_from_[2 * u + 2]; ++k) {
                    const int32_t e = m_.edges_at_[k];
                    if (sol_.walks.flow[(size_t)e] == 0) continue;
                    mark(edge_seen_, 1u, edges, e);
                    for (int32_t v : {m_.in_.edges[(size_t)e].a, m_.in_.edges[(size_t)e].b}) mark(unit_seen_, 2u, near, v >> 1);
                }
            }
            for (const auto& [e, d] : c.edges) {
                mark(edge_seen_, 1u, edges, e);
                for (int32_t v : {m_.in_.edges[(size_t)e].a, m_.in_.edges[(size_t)e].b}) mark(unit_seen_, 2u, near, v >> 1);
            }
            for (int32_t e : edges) renew(joins_[(size_t)e], of_edge((size_t)e));
            for (int32_t u : near) for (size_t v : {2 * (size_t)u, 2 * (size_t)u + 1}) {
                const auto end = of_end(v);
                renew(ends_[v][0], end[0]);
                set(ends_[v][1], end[1]);
            }
            for (int32_t u : near) renew(extra_[(size_t)u], of_extra((size_t)u));
            for (int32_t u : sharing) unit_seen_[(size_t)u] = 0u;
            for (int32_t u : near) unit_seen_[(size_t)u] = 0u;
            for (int32_t k : classes) class_seen_[(size_t)k] = 0u;
            for (int32_t e : edges) edge_seen_[(size_t)e] = 0u;
            if (keep && cost < limit) { cost_ = cost; return cost; }
            for (size_t k = undo_.size(); k-- > 0;) *undo_[k].first = undo_[k].second;
            apply(c, -1);
            return cost;
        }
    };

    CopyFlowSolution nothing_walked() const {
        CopyFlowSolution s;
        s.walks.copies.assign(in_.units.size(), 0);
        s.walks.flow.assign(in_.edges.size(), 0);
        s.share.assign(in_.units.size(), 1.0);
        s.relative.assign(in_.units.size(), 1.0);
        s.chimera.assign(in_.units.size(), 0u);
        return s;
    }
    // Takes of other walks what makes these likelier, and finds the rates at this depth anew.
    bool improve(const WalkSolution& walks, CopyFlowSolution& best) const {
        Ledger ledger(*this, best);
        return ledger.take(walks) && take(ledger, best);
    }
    bool take(const Ledger& ledger, CopyFlowSolution& best) const {
        CopyFlowSolution next = ledger.solution();
        fit(share_reads(next.walks.copies), next, kAllButDepth);
        if (!(next.cost < best.cost - 1e-6)) return false;
        best = std::move(next);
        return true;
    }
    // What of a join or an end is not due at an exit is taken off its price, as things are at the other one.
    void take_off_what_is_not_due(WalkCosts& c, const CopyFlowSolution& sol, const Reads& s) const {
        const std::vector<int32_t> open = open_ends(sol.walks);
        std::vector<double> added(c.end.size(), 0.0), ends;
        auto longer = [&](size_t e, size_t v) { return 0.5 * (level(sol, (size_t)(in_.edges[e].a >> 1)) + level(sol, (size_t)(in_.edges[e].b >> 1))) * (half_[v] - 0.5 * in_.edges[e].overlap); };
        auto exits = [&](size_t e) { return std::array<size_t, 2>{(size_t)in_.edges[e].a, (size_t)(in_.edges[e].b ^ 1)}; };
        for (size_t e = 0; e < c.edge.size(); ++e) for (const size_t v : exits(e)) added[v] += (double)sol.walks.flow[e] * longer(e, v);
        for (size_t v = 0; v < c.end.size(); ++v) { ends.push_back(end_at(sol, v).length); added[v] += (double)open[v] * ends[v]; }
        auto off = [&](size_t v, double length) {
            const double mean = (double)std::max(1, sol.walks.copies[v >> 1]) * mean_reads(sol, v >> 1), n = s.got[v >> 1];
            const double depth = sol.depth_of(v >> 1);
            return not_due(n, mean, depth * (added[v ^ 1] + length)) - not_due(n, mean, depth * added[v ^ 1]);
        };
        for (size_t e = 0; e < c.edge.size(); ++e) for (const size_t v : exits(e)) c.edge[e] = std::max(0.0, c.edge[e] - off(v, longer(e, v)));
        for (size_t v = 0; v < c.end.size(); ++v) c.end[v] = std::max(0.0, c.end[v] - off(v, ends[v]));
    }

    // Every unitig is priced as if all others stayed as they are. Changes that turn out not to be worth it make way for the next best.
    bool improve(CopyFlowSolution& best, WalkSolver::Memory& memory, bool less_not_due = false, int nt_use = -1) const {
        const int eff_nt = nt_use > 0 ? nt_use : n_threads_;
        CopyFlowSolution at = best; // the shares found with the prices are not those of the walks
        const Reads reads = share_reads(best.walks.copies);
        WalkCosts cost = prices(at, reads);
        if (less_not_due) take_off_what_is_not_due(cost, at, reads);
        cost.units.resize(in_.units.size());
        cost.edges.resize(in_.edges.size());
        cost.now = &best.walks;
        Ledger ledger(*this, best);
        WalkSolution prev_walks;
        while (true) {
            WalkSolution walks = solver_.solve(cost, eff_nt, &memory);
            if (ledger.take(walks)) return take(ledger, best);
            if (!ledger.correct(walks, cost)) return false;
            prev_walks = std::move(walks);
            cost.prev_sol = &prev_walks;
        }
    }
    // Where the walks stand still: do the reads of the places that they pass, for each time that they do, change evenly along them? Then these
    // places are not as deep as each other. What was seen like this is likelier by the gain of DepthField than at even coverage, and the walks by
    // so much; what the reads of every place gain beyond that is what it costs to state the coverage of each. True if this is likelier than what
    // was assumed so far, or if `anew`.
    bool find_gradient(CopyFlowSolution& sol, bool anew = false) const {
        if (even_) return false;
        const size_t U = in_.units.size(), E = in_.edges.size();
        const auto& x = sol.walks.copies;
        const auto& f = sol.walks.flow;
        const Reads s = share_reads(x);
        CopyFlowSolution even = sol;
        even.relative.assign(U, 1.0);
        even.gradient = even.drift = 0.0;
        fit(s, even);
        if (!(even.depth > 0.0)) return false;
        std::vector<double> length(U, 0.0);
        for (size_t u = 0; u < U; ++u) length[u] = advance_[u] * (double)x[u];
        std::vector<std::vector<size_t>> beside(2 * U); // the exits that walks go on to
        std::vector<size_t> used;
        for (size_t e = 0; e < E; ++e) {
            if (f[e] == 0) continue;
            const size_t p = (size_t)in_.edges[e].a, q = (size_t)(in_.edges[e].b ^ 1);
            for (const size_t v : {p, q}) length[v >> 1] += 0.5 * (double)f[e] * (half_[p] + half_[q] - in_.edges[e].overlap);
            if (p >> 1 == q >> 1) continue;
            used.push_back(e);
            beside[p].push_back(q);
            beside[q].push_back(p);
        }
        std::vector<double> shared(U, 0.0); // reads that other unitigs in use explain as well as this one
        for (const auto& c : in_.classes) {
            int64_t all = 0;
            for (uint32_t k = c.beg; k < first_of_second(c); ++k) all += x[(size_t)in_.members[k]];
            for (uint32_t k = c.beg; k < first_of_second(c); ++k) if (const size_t u = (size_t)in_.members[k]; x[u] > 0 && all > x[u]) shared[u] += (double)c.n_reads * (double)x[u] / (double)all;
        }
        // Nothing is told if most of the sequence is walked more than once: then any coverage goes with some number of walks.
        double once = 0.0, all_of_it = 0.0;
        for (size_t u = 0; u < U; ++u) if (x[u] > 0) { all_of_it += advance_[u]; once += x[u] == 1 ? advance_[u] : 0.0; }
        const bool telling = 2.0 * once > all_of_it;
        // Long ones are as many places as they are read lengths long, from the beginning on. `first`: of every unitig.
        std::vector<DepthField::Place> places;
        std::vector<DepthField::Link> links;
        std::vector<size_t> first(U + 1, 0);
        for (size_t u = 0; u < U; ++u) {
            first[u] = places.size();
            const double all = in_.along.empty() ? 0.0 : std::accumulate(in_.along[u].begin(), in_.along[u].end(), 0.0);
            const size_t n = x[u] == 1 && all > 0.0 ? in_.along[u].size() : 1;
            const double expected = length[u], part = 1.0 / (double)n;
            for (size_t k = 0; k < n; ++k) {
                if (x[u] == 0) places.push_back({});
                else places.push_back({x[u] > 1 ? 0.0 : s.got[u] * (n > 1 ? (double)in_.along[u][k] / all : 1.0), expected * part, advance_[u] * part, shared[u] / std::max(1.0, s.got[u])});
                if (k > 0) links.push_back({2 * (first[u] + k - 1), 2 * (first[u] + k) + 1, advance_[u] * part});
            }
        }
        first[U] = places.size();
        auto place_at = [&](size_t exit) { return exit & 1 ? 2 * first[exit >> 1] + 1 : 2 * (first[(exit >> 1) + 1] - 1); };
        auto long_at = [&](size_t exit) { return places[place_at(exit) >> 1].length; };
        // Where several walks meet and part again they may be from far away of each other: the deepest go on with the deepest.
        std::vector<uint8_t> meet(U, 0u);
        for (size_t u = 0; u < U; ++u) meet[u] = beside[2 * u].size() > 1 && beside[2 * u + 1].size() > 1;
        std::sort(used.begin(), used.end(), [&](size_t d, size_t e) { return in_.edges[d].overlap != in_.edges[e].overlap ? in_.edges[d].overlap > in_.edges[e].overlap : in_.edges[d].tie < in_.edges[e].tie; });
        for (const size_t e : used) {
            const size_t u = (size_t)in_.edges[e].a >> 1, v = (size_t)in_.edges[e].b >> 1;
            if (!meet[u] && !meet[v]) { const size_t p = (size_t)in_.edges[e].a, q = (size_t)(in_.edges[e].b ^ 1); links.push_back({place_at(p), place_at(q), 0.5 * (long_at(p) + long_at(q))}); }
        }
        auto deeper = [&](size_t v, size_t w) { const double a = s.got[v >> 1] * length[w >> 1], b = s.got[w >> 1] * length[v >> 1]; return a != b ? a > b : in_.units[v >> 1].length > in_.units[w >> 1].length; };
        for (size_t u = 0; u < U; ++u) {
            if (!meet[u]) continue;
            std::array<std::vector<size_t>, 2> ways;
            for (size_t end : {0, 1}) {
                for (const size_t v : beside[2 * u + end]) if (!meet[v >> 1]) ways[end].push_back(v);
                std::sort(ways[end].begin(), ways[end].end(), deeper);
            }
            for (size_t i = 0; i < std::min(ways[0].size(), ways[1].size()); ++i) links.push_back({place_at(ways[0][i]), place_at(ways[1][i]), advance_[u] + 0.5 * (long_at(ways[0][i]) + long_at(ways[1][i]))});
        }
        if (!telling) { places.clear(); links.clear(); }
        const DepthField field(places, links, -std::log(even.stop), n_threads_); // as sure as an ordinary join, by which a walk goes on where it could end
        CopyFlowSolution best = even;
        if (field.gain > 0.0) {
            CopyFlowSolution graded = even;
            // Against the average of all that hangs together: how deep that is as a whole is no matter of place.
            const std::vector<size_t> piece = pieces(sol.walks);
            std::vector<double> reads(U, 0.0), expected(U, 0.0);
            std::vector<double> told(U, 0.0); // so many reads, for as many as at even coverage
            for (size_t u = 0; u < U; ++u) for (size_t k = first[u]; k < first[u + 1]; ++k) if (field.told[k]) told[u] += std::exp(field.ln[k]) * places[k].expected;
            for (size_t u = 0; u < U; ++u) if (told[u] > 0.0) { reads[piece[u]] += told[u]; expected[piece[u]] += length[u]; }
            std::vector<uint8_t> known(U, 0u);
            for (size_t u = 0; u < U; ++u) if (told[u] > 0.0) { graded.relative[u] = told[u] / length[u] * expected[piece[u]] / reads[piece[u]]; known[u] = 1u; }
            for (bool more = true; more; ) { // elsewhere as beside
                more = false;
                std::vector<std::pair<size_t, double>> next;
                for (size_t u = 0; u < U; ++u) {
                    if (known[u]) continue;
                    double sum = 0.0, n = 0.0;
                    for (size_t k = edges_from_[2 * u]; k < edges_from_[2 * u + 2]; ++k) for (const int32_t v : {in_.edges[(size_t)edges_at_[k]].a >> 1, in_.edges[(size_t)edges_at_[k]].b >> 1}) if (known[(size_t)v]) { sum += graded.relative[(size_t)v]; n += 1.0; }
                    if (n > 0.0) next.push_back({u, sum / n});
                }
                for (const auto& [u, r] : next) { graded.relative[u] = r; known[u] = 1u; more = true; }
            }
            const auto [least, most] = std::minmax_element(graded.relative.begin(), graded.relative.end());
            graded.drift = std::log(*most / *least);
            fit(s, graded);
            graded.gradient = std::max(0.0, even.cost - field.gain - graded.cost);
            graded.cost += graded.gradient;
            if (graded.cost < best.cost) best = std::move(graded);
        }
        if (!anew && !(best.cost < sol.cost - 1e-6)) return false;
        sol = std::move(best);
        return true;
    }
    // Where the walks stand still: what was left out may be more than versions of places.
    bool look_for_chimeras(CopyFlowSolution& best, int nt_use = -1) const {
        const Reads s = share_reads(best.walks.copies);
        if (!find_chimeras(s, best, nt_use)) return false;
        fit(s, best, kAllButDepth);
        return true;
    }
    // Some of the unitigs as a problem of their own, with all reads that these explain.
    struct Part { CopyFlowInput in; std::vector<size_t> units, edges; CopyFlowSolution found; };
    // `part_of`: by the unitig that stands for a piece (see `pieces`), which part its walks are in, or -1.
    std::vector<Part> take_out(const CopyFlowSolution& sol, const std::vector<size_t>& piece, const std::vector<int32_t>& part_of, size_t n_parts) const {
        const size_t U = in_.units.size();
        const auto& x = sol.walks.copies;
        std::vector<int32_t> owner(U, -1), id(U, -1); // of every unitig, the part that it is in and which one there
        // A unitig that is not walked lies over the part that explains most of its reads, or that it overlaps most.
        for (size_t u = 0; u < U; ++u) if (x[u] > 0) owner[u] = part_of[piece[u]];
        auto most = [](std::vector<std::pair<int32_t, double>>& votes) { // the part with most of them, or none
            std::sort(votes.begin(), votes.end());
            std::pair<double, int32_t> best{0.0, -1};
            for (size_t i = 0, j = 0; i < votes.size(); i = j) {
                double sum = 0.0;
                for (; j < votes.size() && votes[j].first == votes[i].first; ++j) sum += votes[j].second;
                if (sum > best.first) best = {sum, votes[i].first};
            }
            return best.second;
        };
        std::vector<int32_t> of_class(in_.classes.size(), -1);
        std::vector<std::vector<std::pair<int32_t, double>>> votes(U);
        std::vector<std::pair<int32_t, double>> here;
        for (size_t r = 0; r < in_.classes.size(); ++r) {
            const ReadClass& c = in_.classes[r];
            here.clear();
            for (const auto& [from, to] : {std::pair(c.beg, first_of_second(c)), std::pair(first_of_second(c), c.end)}) if (here.empty()) for (uint32_t k = from; k < to; ++k) if (const size_t u = (size_t)in_.members[k]; x[u] > 0) here.push_back({owner[u], (double)x[u]});
            if (here.empty()) continue;
            of_class[r] = most(here);
            for (uint32_t k = c.beg; k < c.end; ++k) if (const size_t u = (size_t)in_.members[k]; x[u] == 0) votes[u].push_back({of_class[r], (double)c.n_reads});
        }
        for (const auto& e : in_.edges) for (const auto& [v, w] : {std::pair(e.a >> 1, e.b >> 1), std::pair(e.b >> 1, e.a >> 1)}) if (x[(size_t)v] == 0 && x[(size_t)w] > 0 && (votes[(size_t)v].empty() || votes[(size_t)v][0].second < 1.0)) votes[(size_t)v].push_back({owner[(size_t)w], e.overlap * 1e-6});
        for (size_t u = 0; u < U; ++u) if (x[u] == 0) owner[u] = most(votes[u]);
        std::vector<Part> parts(n_parts);
        for (size_t u = 0; u < U; ++u) {
            if (owner[u] < 0) continue;
            Part& p = parts[(size_t)owner[u]];
            id[u] = (int32_t)p.units.size();
            p.units.push_back(u);
            p.in.units.push_back(in_.units[u]);
            if (!in_.along.empty()) p.in.along.push_back(in_.along[u]);
            p.in.n_reads += (uint64_t)in_.units[u].n_own;
        }
        for (size_t e = 0; e < in_.edges.size(); ++e) {
            CopyFlowEdge d = in_.edges[e];
            const int32_t o = owner[(size_t)(d.a >> 1)];
            if (o < 0 || o != owner[(size_t)(d.b >> 1)]) continue;
            for (int32_t* v : {&d.a, &d.b}) *v = 2 * id[(size_t)(*v >> 1)] + (*v & 1);
            parts[(size_t)o].edges.push_back(e);
            parts[(size_t)o].in.edges.push_back(d);
            if (!in_.places.empty()) parts[(size_t)o].in.places.push_back(in_.places[e]);
        }
        for (size_t r = 0; r < in_.classes.size(); ++r) {
            const ReadClass& c = in_.classes[r];
            if (of_class[r] < 0) { // nothing in use explains these reads
                here.clear();
                for (uint32_t k = c.beg; k < c.end; ++k) here.push_back({owner[(size_t)in_.members[k]], 1.0});
                of_class[r] = most(here);
                if (of_class[r] < 0) continue;
            }
            CopyFlowInput& in = parts[(size_t)of_class[r]].in;
            ReadClass d{(uint32_t)in.members.size(), 0, c.n_reads, 0};
            for (uint32_t k = c.beg; k < c.end; ++k) if (const size_t u = (size_t)in_.members[k]; owner[u] == of_class[r]) { in.members.push_back(id[u]); d.n_own += c.n_own > 0 && k < first_of_second(c); }
            d.end = (uint32_t)in.members.size();
            if (d.beg == d.end) continue;
            in.classes.push_back(d);
            in.n_reads += c.n_reads;
        }
        for (const auto& l : in_.listed) if (const size_t u = (size_t)(l.exit >> 1); owner[u] >= 0) { auto d = l; d.exit = 2 * id[u] + (l.exit & 1); parts[(size_t)owner[u]].in.listed.push_back(d); }
        const auto place = std::make_shared<const std::array<std::vector<int32_t>, 2>>(std::array{std::move(owner), std::move(id)});
        for (size_t k = 0; k < parts.size(); ++k) {
            const auto units = std::make_shared<const std::vector<size_t>>(parts[k].units);
            CopyFlowInput& in = parts[k].in;
            in.read_length = in_.read_length;
            in.same = [this, units](size_t v, size_t w, double length) { return in_.same(2 * (*units)[v >> 1] + (v & 1), 2 * (*units)[w >> 1] + (w & 1), length); };
            in.contradicted_by = [this, units, place, k](size_t u) {
                std::vector<std::pair<size_t, double>> rivals;
                for (const auto& [v, reads] : in_.contradicted_by((*units)[u])) if ((*place)[0][v] == (int32_t)k) rivals.push_back({(size_t)(*place)[1][v], reads});
                return rivals;
            };
        }
        return parts;
    }
    // The walks of a part as they are in a solution of the whole.
    CopyFlowSolution walks_in(const Part& p, const CopyFlowModel& model, const CopyFlowSolution& sol) const {
        CopyFlowSolution known = model.nothing_walked();
        known.depth = sol.depth;
        for (size_t i = 0; i < p.units.size(); ++i) { known.walks.copies[i] = sol.walks.copies[p.units[i]]; known.share[i] = sol.share[p.units[i]]; known.relative[i] = sol.relative[p.units[i]]; known.chimera[i] = sol.chimera[p.units[i]]; }
        for (size_t i = 0; i < p.edges.size(); ++i) known.walks.flow[i] = sol.walks.flow[p.edges[i]];
        return known;
    }
    static void put_back(const Part& p, int32_t times, CopyFlowSolution& sol) {
        for (size_t k = 0; k < p.units.size(); ++k) { sol.walks.copies[p.units[k]] = times * p.found.walks.copies[k]; sol.chimera[p.units[k]] = p.found.chimera[k]; sol.relative[p.units[k]] = p.found.relative[k]; }
        for (size_t k = 0; k < p.edges.size(); ++k) sol.walks.flow[p.edges[k]] = times * p.found.walks.flow[k];
    }
    // Are so many reads per read length, over `length` of these, not `other` ones? Two Poisson rates, as certain as an ordinary join is right.
    static bool unlike(double depth, double other, double length, double stop) {
        return depth > 0.0 && length * (depth * std::log(depth / other) - depth + other) > -std::log(stop);
    }
    // Does a part have two haplotypes or more at each locus, by itself? Of the reads over a stretch as long as a read, `locus` are
    // there and one walk has `depth`: evidence (nats) that they are those of two walks and not of one. It has to be as certain as an
    // ordinary join.
    bool shows_haplotypes(const CopyFlowSolution& s) const {
        double length = 0.0;
        for (size_t u = 0; u < in_.units.size(); ++u) if (s.walks.copies[u] > 0) length += advance_[u];
        return s.depth > 0.0 && length * (s.locus * std::log(2.0) - s.depth) > -std::log(s.stop);
    }
    // An organelle or a plasmid has a depth of its own. At that of the genome it would be walked many times, and a tenth more coverage would
    // be a walk more. So for a piece whose typical stretch is walked several times a depth is looked for that explains it better, with all
    // that lies over it. Then each of its walks stands for as many as the genome's depth goes into its own.
    // A chromosome that is there more often than others, or the genome of another organism, may have haplotypes of its own at each of its
    // loci. Then what is there once and what is there twice can be told in the piece itself, whatever the depth of the rest: its walks
    // are counted at its own depth. A piece may differ by less than a walk, or be the less deep one: if the reads over its loci are not those
    // of the usual one it is looked at by itself, too. But a plasmid may look like a part of the chromosome, or a haplotype may be read in
    // part only: then the loci have more reads or fewer, and one walk has as many as elsewhere. Nothing of that is another depth.
    void solve_apart(CopyFlowSolution& sol) const {
        const size_t U = in_.units.size();
        auto& x = sol.walks.copies;
        std::vector<LocusScale> apart(U);
        bool any = false;
        for (const bool by_locus : {false, true}) {
            const std::vector<size_t> piece = pieces(sol.walks);
            const Reads reads = by_locus ? share_reads(x) : Reads{};
            std::vector<std::vector<std::pair<double, double>>> typical(U);
            for (size_t u = 0; u < U; ++u) if (x[u] > 0 && !(apart[u].depth > 0.0)) typical[piece[u]].push_back({by_locus ? total(u, reads.got[u]) / sol.relative[u] : (double)x[u], sequence(sol, u)});
            std::vector<int32_t> part_of(U, -1);
            size_t n_parts = 0;
            for (size_t p = 0; p < U; ++p) {
                if (typical[p].empty()) continue;
                double length = 0.0; // each locus once
                for (const auto& t : typical[p]) length += t.second;
                const double value = weighted_median(std::move(typical[p]));
                if (by_locus ? unlike(value, sol.locus, length, sol.stop) : value > 1.0) part_of[p] = (int32_t)n_parts++;
            }
            if (n_parts == 0) continue;
            std::vector<Part> parts = take_out(sol, piece, part_of, n_parts);
            std::vector<uint8_t> own(n_parts, 0u);
            auto solve_one = [&](size_t k, int part_nt) {
                Part& p = parts[k];
                const CopyFlowModel model(p.in, part_nt, true); // it may be anything that there is another number of: too little to tell a gradient by
                if (by_locus) p.found = model.at_one_depth(model.nothing_walked());
                else {
                    CopyFlowSolution known = walks_in(p, model, sol);
                    model.fit(model.share_reads(known.walks.copies), known, kAllButDepth);
                    p.found = model.at_one_depth(std::move(known));
                }
                own[k] = model.shows_haplotypes(p.found) && unlike(p.found.depth, sol.depth, p.found.length, sol.stop);
            };
            std::vector<size_t> big_parts, small_parts;
            for (size_t k = 0; k < parts.size(); ++k) {
                if (n_threads_ > 1 && (parts.size() == 1u || parts[k].units.size() >= 1024u)) big_parts.push_back(k);
                else small_parts.push_back(k);
            }
            for (const size_t k : big_parts) solve_one(k, n_threads_);
            if (!small_parts.empty()) {
                #pragma omp parallel for num_threads(n_threads_) schedule(dynamic, 1)
                for (size_t si = 0; si < small_parts.size(); ++si) solve_one(small_parts[si], 1);
            }
            for (size_t k = 0; k < parts.size(); ++k) {
                const Part& p = parts[k];
                if (!(p.found.depth > 0.0)) continue;
                const int32_t times = std::max(1, (int32_t)std::lround(p.found.depth / sol.depth));
                if (own[k]) {
                    any = true;
                    for (const size_t u : p.units) apart[u] = {p.found.depth, p.found.locus};
                    put_back(p, 1, sol);
                } else if (!by_locus) put_back(p, times, sol);
            }
        }
        if (any) {
            sol.apart = std::move(apart);
            settle_rest(sol);

        }
        fit(share_reads(x), sol, kKept);
    }
    // The depth of all was that of a mixture if a part has one of its own. What is left goes on from its walks to those at its own depth.
    void settle_rest(CopyFlowSolution& sol) const {
        const size_t U = in_.units.size();
        const std::vector<size_t> piece = pieces(sol.walks);
        std::vector<int32_t> part_of(U, -1);
        size_t left = 0, longest = 0;
        for (size_t u = 0; u < U; ++u) {
            if (sol.walks.copies[u] == 0) continue;
            if (!(sol.apart[u].depth > 0.0)) { part_of[piece[u]] = 0; ++left; }
            else if (!(sol.apart[longest].depth > 0.0) || advance_[u] > advance_[longest]) longest = u;
        }
        if (left == 0) { std::tie(sol.depth, sol.locus) = std::make_pair(sol.apart[longest].depth, sol.apart[longest].locus); return; }
        Part rest = std::move(take_out(sol, piece, part_of, 1).front());
        const CopyFlowModel model(rest.in, n_threads_, !(sol.drift > 0.0));
        CopyFlowSolution known = walks_in(rest, model, sol);
        model.fit(model.share_reads(known.walks.copies), known, kAll);
        model.find_gradient(known, true);
        WalkSolver::Memory memory;
        rest.found = model.stand_still(std::move(known), memory, 0.0, true);
        if (!(rest.found.depth > 0.0)) return;
        put_back(rest, 1, sol);
        std::tie(sol.depth, sol.locus, sol.eps, sol.alike) = std::make_tuple(rest.found.depth, rest.found.locus, rest.found.eps, rest.found.alike);
        std::tie(sol.minor, sol.low, sol.stop, sol.length) = std::make_tuple(rest.found.minor, rest.found.low, rest.found.stop, rest.found.length);
    }
    // The likeliest walks from a depth and a first guess of the reads of every unitig. The depth is found anew only where the walks
    // stand still at the one before: as long as many of them are not real it would come out too low, and the lower it is the less
    // do such walks cost. Nothing if the depth falls to `least`.
    CopyFlowSolution descend(double depth, const Reads& guess, double least = 0.0, bool tell_chimeras = false, int nt_use = -1) const {
        const int eff_nt = nt_use > 0 ? nt_use : n_threads_;
        CopyFlowSolution best = nothing_walked();
        if (!(depth > 0.0)) return best;
        best.depth = depth;
        best.stop = 1.0 / (2.0 * (double)in_.n_reads + 2.0); // no end seen yet
        best.minor = 1.0 / ((double)in_.n_reads + 2.0);
        best.walks.copies.assign(in_.units.size(), 1);
        best.locus = std::max(depth, typical_total(best, guess));
        best.alike = 1.0 / best.locus; // one more, as likely as not
        WalkSolver::Memory memory;
        best.walks = solver_.solve(prices(best, guess), eff_nt, &memory);
        fit(share_reads(best.walks.copies), best, kAllButDepth);
        return stand_still(std::move(best), memory, least, tell_chimeras, eff_nt);
    }
    // From walks that stand still to those at twice the depth, with all that is known by then: how reads are shared, and the rates. Nothing if
    // the depth falls back to where it was.
    CopyFlowSolution coarser(CopyFlowSolution s, int nt_use = -1) const {
        const double least = s.depth;
        s.depth *= 2.0;
        fit(share_reads(s.walks.copies), s, kKept);
        WalkSolver::Memory memory;
        return stand_still(std::move(s), memory, least, false, nt_use);
    }
    // Chimeras can be told only once the depth is right.
    CopyFlowSolution stand_still(CopyFlowSolution best, WalkSolver::Memory& memory, double least, bool tell_chimeras, int nt_use = -1) const {
        const int eff_nt = nt_use > 0 ? nt_use : n_threads_;
        double reached = HUGE_VAL, graded = HUGE_VAL;
        CopyFlowSolution before = best;
        for (bool found = false; best.depth > 0.0; ) {
            ++best.n_rounds;
            if (improve(best, memory, false, eff_nt)) found = false;
            else if (!found) {
                fit(share_reads(best.walks.copies), best);
                if (!(best.depth > least)) return nothing_walked();
                if (!(best.cost < reached - 1e-6)) return before;
                reached = best.cost;
                before = best;
                found = true;
                if (best.cost < graded - 1e-6 && find_gradient(best)) {
                    found = false;
                    graded = best.cost;
                    reached = HUGE_VAL;
                }
            } else if (tell_chimeras && look_for_chimeras(best, eff_nt)) {
                found = false;
                reached = HUGE_VAL;
            } else return best;
        }
        return best;
    }
    // Reads that a walk has beyond what its length calls for make up for a weaker overlap beside it, or for an end; but which one that will
    // be is not known while the walks are looked for. So they are tried as well with all of it taken off the prices.
    CopyFlowSolution refine(CopyFlowSolution best) const {
        WalkSolver::Memory memory;
        double reached = HUGE_VAL;
        CopyFlowSolution before = best;
        for (bool found = false; best.depth > 0.0; ) {
            bool better = improve(best, memory, true);
            better |= improve(best, memory);
            if (better) { found = false; continue; }
            if (look_for_chimeras(best)) { found = false; reached = HUGE_VAL; continue; }
            if (found) break;
            fit(share_reads(best.walks.copies), best);
            if (!(best.cost < reached - 1e-6)) return before;
            reached = best.cost;
            before = best;
            found = true;
        }
        return best;
    }

    // Maximum-likelihood rates of a set of walks and its negative log-likelihood (nats) at them. Which places have
    // reduced coverage depends on the rates in turn, so the two are repeated until the likelihood stands still.
    enum Rates { kKept, kAllButDepth, kAll }; // which of them are found anew
    void fit(const Reads& s, CopyFlowSolution& sol, Rates rates = kAll) const {
        const size_t U = in_.units.size(), E = in_.edges.size();
        const auto& x = sol.walks.copies;
        const auto& f = sol.walks.flow;
        const std::vector<int32_t> open = open_ends(sol.walks);
        if (rates != kKept) sol.locus = typical_total(sol, s);
        const double reads = (double)std::max<uint64_t>(in_.n_reads, U);
        sol.cost = HUGE_VAL;
        while (true) {
            const double before = sol.cost;
            if (rates != kKept) {
                double events = 1.0, minor = 1.0, explained = 0.0, length = 0.0, used = 2.0, reduced = 1.0, ends = 1.0;
                double shared = 1.0, could = 2.0 / (1.0 / sol.locus + sol.alike); // further reads with an artefact, and what the mean share divides them by to be the likeliest
                for (size_t e = 0; e < E; ++e) if (f[e] > 0) length += (double)f[e] * detour(sol, e);
                for (size_t v = 0; v < open.size(); ++v) {
                    if (open[v] == 0) continue;
                    const End end = end_at(sol, v);
                    length += (double)open[v] * end.length;
                    ends += (double)open[v] * end.stops;
                }
                for (size_t u = 0; u < U; ++u) {
                    if (x[u] == 0) {
                        const Origin from = left_out(sol, u, s.sole[u], s.got[u]);
                        events += from.artefacts;
                        if (!sol.chimera[u]) { const auto n = own_and_shared(u, s.sole[u]); shared += n[1]; could += (n[0] + n[1]) / (1.0 / reads_over(u) + sol.alike); }
                        minor += from.minor;
                        continue;
                    }
                    explained += s.got[u];
                    length += (double)x[u] * advance_[u] * level(sol, u);
                    if (alone_[u] && sol.share[u] < 1.0) { minor += 1.0; continue; }
                    used += 1.0;
                    if (sol.share[u] < 1.0) reduced += 1.0;
                }
                sol.length = std::max(0.0, length);
                if (rates == kAll || !(explained > 0.0) || !(sol.length > 0.0)) sol.depth = explained > 0.0 && sol.length > 0.0 ? explained / sol.length : 0.0; // mean read lengths of walk are the unit of length
                sol.eps = std::min(0.5, events / (reads + 2.0));
                sol.alike = shared / could;
                sol.minor = minor / (reads + 2.0);
                sol.low = reduced / used;
                sol.stop = std::min(0.5, ends / (2.0 * reads + 2.0));
            }
            sol.cost = no_events(sol) + sol.gradient;
            if (!(sol.depth > 0.0)) {
                for (size_t u = 0; u < U; ++u) sol.cost += left_out(sol, u, s.sole[u], s.got[u]).cost;
                return;
            }
            for (size_t u = 0; u < U; ++u) {
                const double one = once(sol, u, s.got[u]);
                sol.cost += x[u] == 0 ? never(sol, u, one, s) : one + further(s.got[u], mean_reads(sol, u), (double)x[u]) + (double)x[u] * in_.units[u].label;
            }
            sol.cost -= not_due(sol, s, open);
            for (size_t v = 0; v < open.size(); ++v) if (open[v] > 0) sol.cost += (double)open[v] * end_cost(sol, v);
            for (size_t e = 0; e < E; ++e) if (f[e] > 0) sol.cost += (double)f[e] * edge_cost(sol, e);
            if (!(sol.cost < before - 1e-6)) return;
        }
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
    // The reads that share an artefact differ from the reads in use at several sites. That there are more is no surprise in the read that
    // has it first, but at each of them the others would have to be the same ones again. Walks are priced as if there were one site,
    // because reads in which correction mixed two copies share several at once; this is what is left to pay where one scale has
    // a place for these reads and the other has none.
    double more_sites(const CopyFlowSolution& sol, size_t u, double reads) const {
        if (sol.chimera[u]) return 0.0;
        const double all = reads_over(u);
        const auto [own, shared] = own_and_shared(u, reads);
        auto which = [&](double k) { k = std::min(k, 0.5 * all); return k > 0.0 ? -k * std::log(k / all) - (all - k) * std::log1p(-k / all) : 0.0; };
        return (in_.units[u].sites - 1.0) * (which(own + shared) - which(own));
    }

    // What two solutions leave unexplained, each measured in sequence (cost over depth). Copy numbers have to be stated:
    // one of unknown size x costs ln x. Unitigs that neither solution uses, and exits at which every walk ends in both,
    // are the same at any scale and left out.
    std::pair<double, double> unexplained(const CopyFlowSolution& a, const CopyFlowSolution& b) const {
        double ca = a.cost - no_events(a), cb = b.cost - no_events(b);
        const Reads ra = share_reads(a.walks.copies), rb = share_reads(b.walks.copies);
        const std::vector<int32_t> oa = open_ends(a.walks), ob = open_ends(b.walks);
        std::vector<int32_t> ka = oa, kb = ob; // without the exits in common
        for (size_t u = 0; u < in_.units.size(); ++u) {
            const int32_t xa = a.walks.copies[u], xb = b.walks.copies[u];
            if (xa > 0) ca += std::log((double)xa);
            if (xb > 0) cb += std::log((double)xb);
            const Origin fa = left_out(a, u, ra.sole[u], ra.got[u]), fb = left_out(b, u, rb.sole[u], rb.got[u]);
            if (xa == 0) ca += xb == 0 ? -fa.cost : fa.artefacts + fa.minor + more_sites(a, u, ra.sole[u]);
            if (xb == 0) cb += xa == 0 ? -fb.cost : fb.artefacts + fb.minor + more_sites(b, u, rb.sole[u]);
            for (size_t v = 2 * u; v < 2 * u + 2; ++v) {
                const bool common = xa > 0 && xb > 0 && oa[v] == xa && ob[v] == xb;
                if (common) ka[v] = kb[v] = 0;
                if (oa[v] > 0) { const End end = end_at(a, v); ca += (double)oa[v] * (common ? -end.cost : end.stops); }
                if (ob[v] > 0) { const End end = end_at(b, v); cb += (double)ob[v] * (common ? -end.cost : end.stops); }
            }
        }
        ca += not_due(a, ra, oa) - not_due(a, ra, ka);
        cb += not_due(b, rb, ob) - not_due(b, rb, kb);
        return {ca / a.depth, cb / b.depth};
    }

    // What stating the copy numbers of the sequence in use costs at least at some depth, in sequence: x copies cost ln x,
    // fewer than the reads ask for cost their deviance, and both together are least where reads - 1 are expected.
    double statement(const CopyFlowSolution& sol, double depth) const {
        const Reads s = share_reads(sol.walks.copies);
        double nats = 0.0;
        for (size_t u = 0; u < in_.units.size(); ++u) if (sol.walks.copies[u] > 0) nats += std::log(std::max(1.0, (s.got[u] - 1.0) / (depth * sol.relative[u] * advance_[u])));
        return nats / depth;
    }

    static double weighted_median(std::vector<std::pair<double, double>> v) { // (value, weight)
        double total = 0.0, acc = 0.0;
        for (const auto& x : v) total += x.second;
        std::sort(v.begin(), v.end());
        for (const auto& [value, w] : v) { acc += w; if (2.0 * acc >= total) return value; }
        return 0.0;
    }
    // Before any walk is known: every unitig has all the reads in its own part, as if there were no other.
    Reads shared_by_none() const {
        Reads s;
        for (const auto& u : in_.units) s.got.push_back((double)u.n_own);
        for (const auto& c : in_.classes) for (uint32_t k = c.beg; k < first_of_second(c); ++k) s.got[(size_t)in_.members[k]] += (double)c.n_reads;
        s.sole = s.got;
        return s;
    }
    // Before any walk is known: the reads of every unitig if those that several can explain are shared in proportion to how
    // densely each of these is covered (expectation maximisation, for as long as the reads become likelier by a nat). Shared
    // evenly, most reads of a long unitig would go to the many reads with errors of their own that lie over it. What a unitig
    // gets like this nothing else explains.
    Reads shared_by_density() const {
        const size_t U = in_.units.size();
        Reads s = share_reads(std::vector<int32_t>(U, 1));
        std::vector<double> dense(U);
        for (double before = -HUGE_VAL; ; ) {
            for (size_t u = 0; u < U; ++u) dense[u] = s.got[u] / std::max(in_.units[u].length, kShortest);
            double now = 0.0;
            for (size_t u = 0; u < U; ++u) { s.got[u] = (double)in_.units[u].n_own; if (in_.units[u].n_own > 0) now += (double)in_.units[u].n_own * std::log(dense[u]); }
            for (const auto& c : in_.classes) {
                double all = 0.0;
                for (uint32_t k = c.beg; k < first_of_second(c); ++k) all += dense[(size_t)in_.members[k]];
                if (!(all > 0.0)) continue;
                now += (double)c.n_reads * std::log(all);
                for (uint32_t k = c.beg; k < first_of_second(c); ++k) s.got[(size_t)in_.members[k]] += (double)c.n_reads * dense[(size_t)in_.members[k]] / all;
            }
            if (!(now > before + 1.0)) { s.sole = s.got; return s; }
            before = now;
        }
    }
    // Reads per mean read length over the typical stretch of sequence, every unitig counted once and for as much as it is long (see below);
    // and where the typical read lies.
    std::array<double, 2> typical_densities(const Reads& s) const {
        std::vector<std::pair<double, double>> by_sequence, by_reads;
        for (size_t u = 0; u < in_.units.size(); ++u) {
            const double density = s.got[u] / advance_[u];
            by_sequence.push_back({density, advance_[u] * advance_[u]});
            by_reads.push_back({density, s.got[u]});
        }
        return {weighted_median(std::move(by_sequence)), weighted_median(std::move(by_reads))};
    }
    // For every unitig one of those that it is joined to by walks, the same for all of them.
    std::vector<size_t> pieces(const WalkSolution& walks) const {
        std::vector<size_t> piece(in_.units.size());
        std::iota(piece.begin(), piece.end(), size_t{0});
        auto find = [&](size_t u) { while (piece[u] != u) u = piece[u] = piece[piece[u]]; return u; };
        for (size_t e = 0; e < walks.flow.size(); ++e) if (walks.flow[e] > 0) piece[find((size_t)in_.edges[e].a >> 1)] = find((size_t)in_.edges[e].b >> 1);
        for (size_t u = 0; u < piece.size(); ++u) piece[u] = find(u);
        return piece;
    }
    // Sequence in use, counted once however often it is walked, and once for all versions of a place: by how much of the coverage there
    // is theirs.
    double sequence(const CopyFlowSolution& s, size_t u) const { return advance_[u] * std::min(1.0, s.depth * level(s, u) * s.walks.copies[u] / std::max(1.0, in_.units[u].total)); }
    // What the typical stretch of some walks is like, if each has so much sequence. A sample may hold more foreign DNA than its genome is
    // long, in pieces that few reads show: so a stretch counts for as much as the sequence is long that it is joined to.
    template <class Value, class Length> double typical(const WalkSolution& walks, const Value& value, const Length& length_of) const {
        const size_t U = in_.units.size();
        const std::vector<size_t> piece = pieces(walks);
        std::vector<double> length(U, 0.0);
        for (size_t u = 0; u < U; ++u) if (walks.copies[u] > 0) length[piece[u]] += length_of(u);
        std::vector<std::pair<double, double>> v;
        for (size_t u = 0; u < U; ++u) if (walks.copies[u] > 0) v.push_back({value(u), length_of(u) * length[piece[u]]});
        return weighted_median(std::move(v));
    }
    // Here every version of a place counts: a genome of which most is there in one haplotype only has two where it has them.
    template <class Value> double typical(const WalkSolution& walks, const Value& value) const { return typical(walks, value, [&](size_t u) { return advance_[u]; }); }
    double times_walked(const CopyFlowSolution& s) const { return typical(s.walks, [&](size_t u) { return (double)s.walks.copies[u]; }, [&](size_t u) { return sequence(s, u); }); }
    // What share of the coverage the typical stretch of some walks has according to a solution. If that does not walk it, then the walks have
    // it that hold some of the same reads or that contradict them: these are at the same place. There may be none.
    double typical_share(const CopyFlowSolution& of, const CopyFlowSolution& s) const {
        return typical(of.walks, [&](size_t u) {
            if (s.walks.copies[u] > 0) return s.share[u];
            double most = 0.0;
            auto beside = [&](size_t v) { if (s.walks.copies[v] > 0) most = std::max(most, s.share[v]); };
            for (const auto& rival : in_.contradicted_by(u)) beside((size_t)rival.first);
            for (size_t k = classes_from_[u]; k < classes_from_[u + 1]; ++k) {
                const auto& c = in_.classes[(size_t)classes_of_[k] >> 1];
                for (uint32_t m = c.beg; m < c.end; ++m) beside((size_t)in_.members[m]);
            }
            return most;
        }, [&](size_t u) { return sequence(of, u); });
    }
    double typical_total(const CopyFlowSolution& sol, const Reads& s) const { return std::max(1.0, typical(sol.walks, [&](size_t u) { return total(u, s.got[u]) / sol.relative[u]; })); }
};

} // namespace carina::v10
