#pragma once

#include "carina/v10/types.hpp"
#include "carina/v10/exit_paths.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace carina::v10::origin {

using Pair = std::pair<size_t, size_t>;
using Weights = std::map<Pair, int64_t>;

struct Link {
    size_t u, v;
    int64_t weight;
};

inline uint64_t magnitude(int64_t w) { return w < 0 ? 0u - (uint64_t)w : (uint64_t)w; }

inline std::vector<Link> ordered(const Weights& net) {
    std::vector<Link> edges;
    for (const auto& [uv, w] : net) {
        if (w && uv.first != uv.second) edges.push_back({uv.first, uv.second, w});
    }
    std::sort(edges.begin(), edges.end(), [](const Link& a, const Link& b) {
        if (magnitude(a.weight) != magnitude(b.weight)) return magnitude(a.weight) > magnitude(b.weight);
        return Pair{a.u, a.v} < Pair{b.u, b.v};
    });
    return edges;
}

// A relative phase within each connected component. The earliest member
// (longest sequence, then canonical sequence key) fixes only its overall sign.
struct Assignment {
    std::vector<int8_t> sign;
    std::vector<size_t> anchor;
};

// Start with a maximum-weight forest by absolute support. Revisit the
// orientation of every branch of the merge tree, including every individual
// contig, against *all* the evidence. This is a local, not a global optimum.
inline Assignment fit(const std::vector<int8_t>& original, const std::vector<Link>& edges) {
    const size_t n = original.size();
    Assignment result{original, std::vector<size_t>(n)};
    auto& side = result.sign;
    std::vector<std::vector<size_t>> part(n), incident(n);
    std::vector<size_t> component(n), root(n), join(edges.size());
    std::vector<Pair> children(n);
    for (size_t i = 0; i < n; ++i) {
        part[i].push_back(i);
        component[i] = root[i] = i;
    }
    uint64_t mass = 0;
    for (size_t i = 0; i < edges.size(); ++i) {
        const auto& e = edges[i];
        if (e.u >= n || e.v >= n || e.u == e.v || !e.weight) throw std::logic_error("invalid phase link");
        const uint64_t mag = magnitude(e.weight);
        if (mag > (uint64_t)INT64_MAX / 2 - mass) throw std::overflow_error("phase evidence out of range");
        mass += mag;
        incident[e.u].push_back(i);
        incident[e.v].push_back(i);
    }
    for (const auto& e : edges) {
        size_t a = component[e.u], b = component[e.v];
        if (a == b) continue;
        if (part[b].size() > part[a].size()) std::swap(a, b);
        const int flip = side[e.u] * side[e.v] * (e.weight > 0 ? 1 : -1);
        const size_t node = children.size();
        children.emplace_back(root[a], root[b]);
        root[a] = node;
        // At its first common ancestor each link becomes internal. Only
        // scan the smaller component: a vertex moves at most log2(n) times.
        for (size_t u : part[b]) {
            for (size_t j : incident[u]) {
                const auto& x = edges[j];
                if (component[x.u == u ? x.v : x.u] == a) join[j] = node;
            }
        }
        for (size_t u : part[b]) {
            component[u] = a;
            side[u] = (int8_t)(side[u] * flip);
            part[a].push_back(u);
        }
        std::vector<size_t>().swap(part[b]);
    }
    std::vector<int64_t> cut(children.size());
    std::vector<size_t> visit;
    for (;;) {
        std::fill(cut.begin(), cut.end(), 0);
        for (size_t i = 0; i < edges.size(); ++i) {
            const auto& e = edges[i];
            const int64_t w = e.weight * side[e.u] * side[e.v];
            cut[e.u] += w;
            cut[e.v] += w;
            cut[join[i]] -= 2 * w;
        }
        for (size_t i = n; i < cut.size(); ++i) {
            const auto [a, b] = children[i];
            cut[i] += cut[a] + cut[b];
        }
        const auto best = std::min_element(cut.begin(), cut.end());
        if (best == cut.end() || *best >= 0) break;
        // The objective increases by -2 * cut on a finite set of signs.
        visit.push_back((size_t)(best - cut.begin()));
        while (!visit.empty()) {
            const size_t u = visit.back(); visit.pop_back();
            if (u < n) side[u] = (int8_t)-side[u];
            else {
                visit.push_back(children[u].first);
                visit.push_back(children[u].second);
            }
        }
    }
    for (const auto& p : part) {
        if (p.empty()) continue;
        const size_t first = *std::min_element(p.begin(), p.end());
        const int flip = side[first] * original[first];
        for (size_t u : p) {
            result.anchor[u] = first;
            side[u] = (int8_t)(side[u] * flip);
        }
    }
    return result;
}

// The graph is in draft coordinates. Record how polishing turned the
// sequences so comparisons between final words use those same coordinates.
struct Terminals {
    Weights span;
    std::vector<uint8_t> flipped;
};

using StrandCounts = std::map<Pair, std::array<int64_t, 2>>;

// A doubleton in different one-copy contigs has two possible explanations:
// competing alleles or two visits along the same chromosome. Count a word
// for co-placement exactly when a non-repeating end walk spells both copies
// on that strand. Otherwise it votes for opposing copies. Even if several
// paths work, a word contributes only once. Terminal spans are in bases too.
inline Weights sequence_links(size_t n, const Terminals& ends,
                              const std::map<size_t, size_t>& first_port,
                              const StrandCounts& counts) {
    Weights graph;
    ExitPaths path(n);
    for (const auto& [term, span] : ends.span) {
        const auto a = first_port.find(term.first / 2), b = first_port.find(term.second / 2);
        if (a == first_port.end() || b == first_port.end()) continue;
        const auto u = a->second ^ (term.first & 1), v = b->second ^ (term.second & 1);
        const Pair edge = std::minmax(u / 2, v / 2);
        if (edge.first == edge.second) continue;
        auto& w = graph[edge];
        w = std::max(w, span);
        path.connect(u, v);
    }
    std::vector<std::array<bool, 2>> along;
    for (auto begin = counts.begin(); begin != counts.end();) {
        const auto source = begin->first.first;
        auto end = begin;
        along.clear();
        while (end != counts.end() && end->first.first == source) {
            ++end;
            along.push_back({});
        }
        for (size_t side = 0; side != 2; ++side) {
            path.from(2 * source + side);
            size_t i = 0;
            for (auto j = begin; j != end; ++j, ++i) {
                const auto v = 2 * j->first.second;
                along[i][0] |= path.reaches(v + side);
                along[i][1] |= path.reaches(v + (side ^ 1));
            }
        }
        size_t i = 0;
        for (; begin != end; ++begin, ++i) {
            auto& w = graph[begin->first];
            for (size_t d = 0; d != 2; ++d) {
                const auto count = begin->second[d];
                w += along[i][d] ? count : -count;
            }
        }
    }
    return graph;
}

// An end-to-end dovetail can join two fragments of one chromosome. Both
// ends must face out, with each supporting backbone read placed only once.
// Use the physical span on both reads, not their length after run compression.
template<class Store>
Terminals terminals(const AssemblyOutput& output, const OvlGraph& graph, const Store& store) {
    std::vector<uint8_t> placed(store.size());
    std::map<std::pair<uint32_t, bool>, size_t> port;
    for (size_t i = 0; i < output.all_layouts.size(); ++i) {
        const LayoutRead *a = nullptr, *b = nullptr;
        for (const auto& r : output.all_layouts[i].reads) {
            if (r.is_contained) continue;
            if (r.rid >= placed.size()) throw std::logic_error("invalid layout read");
            if (!a) a = &r;
            b = &r;
            placed[r.rid] = placed[r.rid] ? 2 : 1;
        }
        const auto& contig = output.all_contigs.at(i);
        if (!a || contig.is_circular || contig.dosage != 1) continue;
        port[{a->rid, a->rc != 0}] = 2 * i;
        port[{b->rid, b->rc == 0}] = 2 * i + 1;
    }
    Terminals close;
    carina::RLESeq read;
    auto span = [&](uint32_t r, bool reverse, int32_t beg, int32_t end) {
        if (reverse) store.decode_rle_rc(r, read);
        else store.decode_rle(r, read);
        if (beg < 0 || end < beg || (size_t)end > read.runs.size()) throw std::logic_error("invalid overlap interval");
        int64_t len = 0;
        for (int32_t i = beg; i < end; ++i) len += read.runs[(size_t)i];
        return len;
    };
    for (const auto& e : graph.dovetails) {
        if (placed.at(e.u) != 1 || placed.at(e.v) != 1) continue;
        const auto a = port.find({e.u, e.u_suffix()});
        const auto b = port.find({e.v, e.u_suffix() == e.rc()});
        if (a == port.end() || b == port.end() || a->second / 2 == b->second / 2) continue;
        const auto key = std::minmax(a->second, b->second);
        const auto u = span(e.u, false, e.u_beg, e.u_end), v = span(e.v, e.rc(), e.v_beg, e.v_end);
        int64_t& w = close.span[key];
        w = std::max(w, (u + v + 1) / 2);
    }
    return close;
}

// Use only the strongest incident sequence comparison at each contig to
// define the local arms of a contact table. They set neither hard anchors nor
// a final partition: the full graph below can overturn any such comparison.
inline Assignment arms(size_t n, const Weights& sequence) {
    std::vector<uint8_t> seen(n);
    std::vector<Link> nearest;
    for (const auto& e : ordered(sequence)) {
        if (!seen[e.u] || !seen[e.v]) nearest.push_back(e);
        seen[e.u] = seen[e.v] = 1;
    }
    return fit(std::vector<int8_t>(n, 1), nearest);
}

struct Evidence {
    size_t components = 0;
    double max_z = 0, trans = 0.5;
};

// Conditional on both arm margins, the free cell count has a
// hypergeometric distribution. Mates in the two sequencing directions
// can have different margins. Under a common association their sum is
// sufficient. Compute its exact conditional mass by convolution.
struct Stratum {
    uint64_t cell[2][2] = {};
    uint64_t left() const { return std::min(cell[0][0],cell[1][1]); }
    uint64_t right() const { return std::min(cell[0][1],cell[1][0]); }
    uint64_t size() const { return cell[0][0]+cell[0][1]+cell[1][0]+cell[1][1]; }
    long double log_mass(uint64_t plus, uint64_t minus) const {
        if (left()+right() == 0) return 0;
        const auto [a,b] = cell[0]; const auto [c,d] = cell[1];
        std::array<uint64_t,4> x{a+plus-minus,b+minus-plus,c+minus-plus,d+plus-minus};
        std::array<uint64_t,4> m{a+b,c+d,a+c,b+d};
        std::sort(x.begin(),x.end()); std::sort(m.begin(),m.end());
        long double p = -std::lgamma(1.L + size());
        for (size_t i = 0; i < 4; ++i) p += std::lgamma(1.L+m[i]) - std::lgamma(1.L+x[i]);
        return p;
    }
};

struct Table {
    Stratum direction[2];
    uint64_t size() const { return direction[0].size()+direction[1].size(); }
    uint64_t possibilities() const {
        return direction[0].left()+direction[0].right()+direction[1].left()+direction[1].right()+1;
    }
    // Rank the sum among all R possible totals. E=1/(R * probability)
    // has conditional expectation one. Include every negative log gain.
    long double gain() const {
        const auto r = possibilities();
        if (r == 1) return 0;
        const auto& [a,b] = direction;
        const auto lo = std::min(a.left(), b.right()), hi = std::min(a.right(), b.left());
        auto add = [](long double x,long double y) {
            return std::max(x,y) + std::log1p(std::exp(-std::abs(x-y)));
        };
        long double p = a.log_mass(0,0) + b.log_mass(0,0);
        // Symmetric summation makes exchanging either arm or mate order exact.
        for (uint64_t i=1; i<=std::max(lo,hi); ++i) {
            long double x = -HUGE_VALL, y = -HUGE_VALL;
            if (i <= lo) x = a.log_mass(0,i) + b.log_mass(i,0);
            if (i <= hi) y = a.log_mass(i,0) + b.log_mass(0,i);
            p = add(p,add(x,y));
        }
        return -p - std::log((long double)r);
    }
    // A false link implicates every observation in its table. With N
    // records overall, the sum of n * Pr(E > N) is at most one under
    // conditional random matching. Charge that description length once.
    int64_t weight(uint64_t total, int word, long double& phi, double& z) const {
        if (possibilities() == 1) return 0;
        long double contrast=0, scale=0, variance=0;
        for (const auto& t : direction) {
            const auto [a,b] = t.cell[0]; const auto [c,d] = t.cell[1];
            if (!t.left() && !t.right()) continue;
            const long double n=t.size();
            const long double sd = std::sqrt(((long double)(a+b)*(c+d))*((long double)(a+c)*(b+d)))/n;
            scale += sd; variance += sd * sd / (n-1);
            contrast += ((long double)a*d - (long double)b*c) / n;
        }
        phi = contrast / scale;
        z = (double)(contrast / std::sqrt(variance));
        // One disjoint word gives a binary comparison: express that
        // evidence in the same base resolution as the terminal spans.
        const long double bits = (gain() - std::log((long double)total))/std::log(2.L);
        const int64_t bases = std::llround(word*std::max(0.L, bits));
        return contrast < 0 ? -bases : contrast > 0 ? bases : 0;
    }
};

inline Evidence contacts(Weights& graph, size_t n, int word,
                         const std::vector<std::pair<uint64_t,uint32_t>>& counts) {
    Evidence result;
    if (counts.empty()) return result;
    const auto blocks = arms(n, graph);
    std::map<Pair, Table> tables;
    for (const auto& [key, count] : counts) {
        size_t i = key >> 32, j = (uint32_t)key;
        if (blocks.anchor[i] == blocks.anchor[j]) continue;
        const bool reverse = blocks.anchor[i] > blocks.anchor[j];
        if (reverse) std::swap(i,j);
        auto& t = tables[{blocks.anchor[i], blocks.anchor[j]}];
        t.direction[reverse].cell[blocks.sign[i]<0][blocks.sign[j]<0] += count;
    }
    uint64_t total = 0;
    for (const auto& kv : tables) {
        total += kv.second.size();
    }
    std::vector<Link> useful;
    long double sum = 0, support = 0;
    for (const auto& [pair,t] : tables) {
        long double phi = 0;
        double z = 0;
        const int64_t w = t.weight(total, word, phi, z);
        result.max_z = std::max(result.max_z, std::abs(z));
        if (!w) continue;
        graph[pair] += w;
        useful.push_back({pair.first, pair.second, w});
        support += std::abs(w);
        sum += std::abs(w * phi);
    }
    if (!useful.empty()) {
        result.trans = (double)((support - sum) / (2 * support));
        const auto cc = fit(std::vector<int8_t>(n, 1), useful);
        std::vector<uint8_t> used(n);
        for (const auto& link : useful) used[cc.anchor[link.u]] = 1;
        result.components = (size_t)std::count(used.begin(), used.end(), 1);
    }
    return result;
}

} // namespace carina::v10::origin
