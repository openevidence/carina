#pragma once

#include "carina/v10/origin.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <queue>
#include <utility>
#include <vector>

namespace carina::v10::contact {

using origin::Pair;
using origin::Table;

// Turn the net number of nats saved per contact into the equivalent
// binary channel. The information in a sign of reliability r is
// log(2) - H((1-r)/2). Bisect up to adjacent floating-point numbers.
inline double reliability(long double information) {
    if (information <= 0) return 0;
    double lo = 0, hi = 1;
    for (;;) {
        const double r = (lo + hi) / 2;
        if (r == lo || r == hi) return lo;
        const double x = ((1+r)*std::log1p(r) + (1-r)*std::log1p(-r)) / 2;
        if (x < information) lo = r;
        else hi = r;
    }
}

struct Comparison {
    Table table;
    uint64_t count = 0;
    uint64_t distance = std::numeric_limits<uint64_t>::max();
    long double gain = 0;
    double odds = 0;
};

// At fixed margins an arm table has R possible cell counts. Under
// exchangeable matching, exp(gain)=1/(R*p) has expectation one. Condition
// separately on both sequencing directions: they can have different biases.
// In a domain ordered by geometry, the product up to any distance is a
// nonnegative martingale under that null. If we charge log(N) once, a
// wholly null domain has probability at most 1/N of ever crossing it. N
// counts all pairs, so at most one is implicated in expectation across
// wholly null domains. This is not a guarantee within a signal domain.
inline long double calibrate(std::vector<Comparison*>& domain, uint64_t n) {
    for (auto p : domain) p->gain = p->table.gain();
    std::sort(domain.begin(), domain.end(), [](auto a, auto b) {
        return std::tie(a->distance, a->gain, a->count) < std::tie(b->distance, b->gain, b->count);
    });
    struct Level { size_t end; long double gain; uint64_t count; };
    std::vector<Level> levels;
    // Fit non-increasing information per molecule to all the observations
    // by weighted least squares. A positive level exists precisely when
    // some distance prefix pays the code, including all intervening losses.
    for (size_t i = 0; i < domain.size();) {
        const auto d = domain[i]->distance;
        Level t{i, i ? 0.L : -std::log((long double)n), 0};
        do {
            t.gain += domain[i]->gain; t.count += domain[i]->count;
        } while (++i < domain.size() && domain[i]->distance == d);
        t.end = i;
        while (!levels.empty()) {
            const auto& p = levels.back();
            if (p.gain*t.count >= t.gain*p.count) break;
            t.gain += p.gain; t.count += p.count;
            levels.pop_back();
        }
        levels.push_back(t);
    }
    long double strength = 0;
    size_t i = 0;
    for (const auto& t : levels) {
        const double r = reliability(t.gain / t.count);
        strength += t.count * (long double)r;
        const double odds = std::log1p(r) - std::log1p(-r);
        while (i < t.end) domain[i++]->odds = odds;
    }
    return strength;
}

// A pair of alternatives off one end must have opposite signs to
// distinguish the two walks. Collapse such partners for geometry only.
// An odd cycle has no consistent signs and supplies no arm comparisons.
struct Geometry {
    size_t n;
    std::vector<size_t> block, region;
    std::vector<int8_t> sign;
    using Edge = std::pair<uint64_t, size_t>;
    std::vector<std::vector<Edge>> path;

    template<class Adjacency>
    Geometry(const UnitigGraphView& view, const Adjacency& ordered)
        : n(view.unitigs.size()), block(n,n), region(n,n), sign(n), path(n) {
        std::vector<uint8_t> single(n);
        std::vector<uint64_t> length(n);
        for (const auto& u : view.unitigs) {
            single.at(u.id) = u.copy_class == CopyClass::ONE_N;
            length.at(u.id) = u.seq.size();
        }
        std::vector<std::vector<size_t>> other(n);
        for (size_t i = 0, j; i < ordered.size(); i = j) {
            j = i+1;
            while (j < ordered.size() && ordered[j].from_ou == ordered[i].from_ou) ++j;
            if (j-i != 2) continue;
            const size_t u = ordered[i].to_ou >> 1, v = ordered[i+1].to_ou >> 1;
            if (u != v && single[u] && single[v]) {
                other[u].push_back(v); other[v].push_back(u);
            }
        }
        std::vector<size_t> queue;
        for (size_t i = 0; i < n; ++i) if (block[i] == n) {
            block[i] = i; sign[i] = single[i];
            queue.assign(1, i);
            bool consistent = true;
            for (size_t j = 0; j < queue.size(); ++j) {
                const auto u = queue[j];
                for (auto v : other[u]) {
                    if (block[v] == n) {
                        block[v] = i; sign[v] = -sign[u]; queue.push_back(v);
                    } else if (sign[v] == sign[u]) consistent = false;
                }
            }
            if (!consistent) for (auto u : queue) sign[u] = 0;
        }
        // Distance in half bases between midpoints, never negative if the
        // estimated overlap extends beyond a short spelled segment.
        for (const auto& e : ordered) {
            const size_t a = e.from_ou >> 1, b = e.to_ou >> 1;
            const uint64_t span = std::min<uint64_t>({length[a],length[b],(uint64_t)e.ovl_bp});
            if (block[a] != block[b]) path[block[a]].emplace_back(length[a]+length[b]-2*span, block[b]);
        }
        for (size_t i = 0; i < n; ++i) if (block[i] == i && region[i] == n) {
            queue.assign(1,i); region[i] = i;
            for (size_t j = 0; j < queue.size(); ++j)
                for (const auto& e : path[queue[j]]) if (region[e.second] == n) {
                    region[e.second] = i; queue.push_back(e.second);
                }
        }
    }

    // Only one row of distances at once. Do not expand a whole component
    // once all the measured neighbours in that component have been reached.
    void distances(std::map<Pair, Comparison>& pairs) const {
        constexpr auto inf = std::numeric_limits<uint64_t>::max();
        std::vector<uint64_t> dist(n,inf);
        std::vector<Comparison*> wanted(n);
        std::vector<size_t> seen;
        for (auto i = pairs.begin(); i != pairs.end();) {
            const size_t src = i->first.first;
            size_t left = 0;
            do {
                const size_t dst = i->first.second;
                if (region[src] == region[dst]) { wanted[dst] = &i->second; ++left; }
            } while (++i != pairs.end() && i->first.first == src);
            if (!left) continue;
            std::priority_queue<Edge,std::vector<Edge>,std::greater<Edge>> heap;
            heap.emplace(0,src); dist[src]=0; seen.assign(1,src);
            while (left) {
                if (heap.empty()) throw std::logic_error("disconnected overlap component");
                const auto [d,u] = heap.top(); heap.pop();
                if (dist[u] != d) continue;
                if (wanted[u]) { wanted[u]->distance = d; wanted[u] = nullptr; --left; }
                for (const auto& [w,v] : path[u]) if (dist[v] > d+w) {
                    if (dist[v] == inf) seen.push_back(v);
                    dist[v] = d+w; heap.emplace(d+w,v);
                }
            }
            for (const auto u : seen) dist[u] = inf;
        }
    }
};

// Domain: an unordered pair of overlap components. A disconnected
// chromosome cannot activate the contacts inside a different chromosome.
inline double score(const Geometry& g, const std::vector<UnitigPairVote>& pairs,
                    std::vector<UnitigPairVote>* out) {
    std::map<Pair,Comparison> measurements;
    uint64_t n = 0;
    for (const auto& e : pairs) {
        if (!e.support || !g.sign.at(e.u) || !g.sign.at(e.v)) continue;
        size_t u = e.u, v = e.v;
        const bool reverse = g.block[u] > g.block[v];
        if (reverse) std::swap(u,v);
        if (g.block[u] == g.block[v]) continue;
        auto& m = measurements[{g.block[u],g.block[v]}];
        m.table.direction[reverse].cell[g.sign[u]<0][g.sign[v]<0] += e.support;
        m.count += e.support; n += e.support;
    }
    g.distances(measurements);
    std::map<Pair,std::vector<Comparison*>> regions;
    for (auto& [uv,m] : measurements)
        regions[std::minmax(g.region[uv.first],g.region[uv.second])].push_back(&m);
    long double strength = 0;
    for (auto& kv : regions) strength += calibrate(kv.second,n);
    if (out) {
        std::map<Pair,uint64_t> counts;
        for (const auto& e : pairs) if (e.support && g.sign[e.u] && g.sign[e.v] && g.block[e.u] != g.block[e.v])
            counts[std::minmax(e.u,e.v)] += e.support;
        out->clear();
        for (const auto& [uv,c] : counts) {
            const auto [u,v] = uv;
            const auto w = measurements.at(std::minmax(g.block[u],g.block[v])).odds;
            if (w > 0) out->push_back({(int32_t)u,(int32_t)v,(float)(c*w),
                (uint32_t)std::min<uint64_t>(c,std::numeric_limits<uint32_t>::max())});
        }
    }
    return n ? (double)((n-strength)/(2*n)) : 0.5;
}

} // namespace carina::v10::contact
