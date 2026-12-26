#pragma once

#include "carina/common.hpp"
#include "carina/v10/types.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

namespace carina::v10 {

// =============================================================================
// Principled Copy-Number Model, Exact Binomial Trio G-Test LLR, and Unified
// Global Damped Ising Belief Propagation for Trio, Hi-C, ONT-UL, and HiFi-Only.
// =============================================================================

struct PhaseModelParams {
    double est_1n_depth = 16.0;
    double est_1n_compat = 16.0;
    double idx_med_occ = 0.0;
    bool has_het = false;
};

// Smooth, strictly monotone analytic saturation mapping (-inf, +inf) -> (-scale, +scale)
// with unit slope at the origin (avoids hard non-canonical clamps).
inline double smooth_saturate(double x, double scale) noexcept {
    if (scale <= 0.0) return 0.0;
    return scale * std::tanh(x / scale);
}

// Exact signed Binomial G-test log-likelihood ratio (G / 2, in nats) comparing
// hemizygous allele dominance against the symmetric homozygous null p = 1/2.
// Positive favors haplotype 1 (paternal); negative favors haplotype 2 (maternal).
inline double signed_binomial_llr(double c1, double c2) noexcept {
    const double n = c1 + c2;
    if (n <= 0.0 || c1 == c2) return 0.0;
    const double mid = 0.5 * n;
    double llr = 0.0;
    if (c1 > 0.0) llr += c1 * std::log(c1 / mid);
    if (c2 > 0.0) llr += c2 * std::log(c2 / mid);
    return (c1 > c2) ? llr : -llr;
}

// Critical log-likelihood ratio threshold for calling confident 1n parental polarity.
// 4 * ln(2) = 2.7726 nats (G = 8 * ln(2) = 5.545, exact 4:0 vs 2:2 Binomial p = 0.125/2).
inline double strong_trio_llr_threshold() noexcept {
    return 4.0 * std::log(2.0);
}

// Exact Poisson Bayes-optimal decision boundary between rate c and rate 2*c: c / ln(2).
inline double poisson_1n_2n_boundary(double c1n) noexcept {
    return c1n / std::log(2.0);
}

// Exact Poisson Bayes-optimal decision boundary between rate 2*c and rate 4*c: 2*c / ln(2).
inline double poisson_2n_repeat_boundary(double c1n) noexcept {
    return 2.0 * c1n / std::log(2.0);
}

// Local-coverage-adjusted 1n compatible depth using logarithmic shrinkage around
// the corpus median k-mer multiplicity, applied up to the is_high_mocc boundary
// sqrt(3) * idx_med_occ (above which mean_mocc reflects repeat copy number rather
// than local coverage depth, so baseline est_1n_compat is returned).
inline double local_1n_compat(float mean_mocc, const PhaseModelParams& pm) noexcept {
    const double base = std::max(2.0, pm.est_1n_compat);
    if (pm.idx_med_occ >= 4.0 && mean_mocc >= 1.0f && (double)mean_mocc <= std::sqrt(3.0) * pm.idx_med_occ) {
        const double log_rel = std::log((double)mean_mocc / pm.idx_med_occ);
        const double shrink = std::exp(0.5 * std::tanh(log_rel));
        return std::max(2.0, base * shrink);
    }
    return base;
}

// Identify high-copy (> 1 diploid locus copy) repeat unitigs.
// In a diploid corpus idx_med_occ corresponds to 1 diploid locus (2n). The cutoff sqrt(3) ~ 1.732
// is the geometric mean of 1 and 3 (above the 1-vs-2 geometric mean sqrt(2) ~ 1.414, leaving a
// margin for mild local GC/coverage variance while flagging 2+-copy repeats).
inline bool is_high_mocc(float geom_mocc, const PhaseModelParams& pm) noexcept {
    return (pm.idx_med_occ >= 4.0 && (double)geom_mocc > std::sqrt(3.0) * pm.idx_med_occ);
}

// A unitig is a collapsed multi-copy REPEAT when its compatible overlap depth exceeds the
// 2n-vs-4n Poisson boundary 2*c/ln(2), OR when it has elevated k-mer multiplicity (> sqrt(3)*idx)
// AND is NOT resolved down to 1n compatible depth (a PSV-resolved 1n repeat copy sits near
// mean_compat ~ c < c/ln(2) and can be simplified safely, whereas a collapsed 2n+ repeat sits >= c/ln(2)).
inline bool is_repeat_unitig(float mean_compat, float geom_mocc, const PhaseModelParams& pm) noexcept {
    const double c1 = std::max(2.0, pm.est_1n_compat);
    if ((double)mean_compat > poisson_2n_repeat_boundary(c1)) return true;
    if (is_high_mocc(geom_mocc, pm) && (double)mean_compat >= poisson_1n_2n_boundary(c1)) return true;
    return false;
}

// Classify a unitig into ONE_N, TWO_N, or REPEAT strictly from compatible depth and median
// k-mer multiplicity. Parental hap-mer skew never demotes a 2n-depth unitig to ONE_N so
// homozygous diploid bridges carrying asymmetric parental dropout remain eligible for
// 2x2 unzipping; at emission, strongly phased 2n-depth unitigs still receive 1n ownership.
inline CopyClass classify_copy_number(
    float mean_compat,
    float mean_mocc,
    bool duplicated,
    const PhaseModelParams& pm
) noexcept {
    if (duplicated) return CopyClass::ONE_N;
    if (is_repeat_unitig(mean_compat, mean_mocc, pm)) return CopyClass::REPEAT;
    const double l1n = local_1n_compat(mean_mocc, pm);
    if ((double)mean_compat < poisson_1n_2n_boundary(l1n)) return CopyClass::ONE_N;
    return CopyClass::TWO_N;
}

// Exact Ising magnetization pairing log-odds for 2x2 bridge {i0, i1} -> H -> {o0, o1}:
// log [ P(s_i0 == s_o0) * P(s_i1 == s_o1) / (P(s_i0 == s_o1) * P(s_i1 == s_o0)) ].
// Returns > 0 for cis (i0->o0, i1->o1), < 0 for trans (i0->o1, i1->o0), 0 when unphased.
inline double ising_bridge_log_odds(double bi0, double bi1, double bo0, double bo1) noexcept {
    constexpr double kOneMinusEps = 1.0 - 1e-6; // numerical guard preventing log(0)
    const double mi0 = kOneMinusEps * std::tanh(bi0);
    const double mi1 = kOneMinusEps * std::tanh(bi1);
    const double mo0 = kOneMinusEps * std::tanh(bo0);
    const double mo1 = kOneMinusEps * std::tanh(bo1);
    const double num = (1.0 + mi0 * mo0) * (1.0 + mi1 * mo1);
    const double den = (1.0 + mi0 * mo1) * (1.0 + mi1 * mo0);
    if (num <= 0.0 || den <= 0.0) return 0.0;
    return std::log(num) - std::log(den);
}

// Canonical aggregated coupling matrix stored as a sorted flat array of (u < v, J) pairs.
struct CouplingTable {
    struct Entry {
        int32_t u = 0;
        int32_t v = 0;
        double weight = 0.0;
    };
    std::vector<Entry> entries;

    void build(std::vector<Entry>& raw) {
        entries.clear();
        if (raw.empty()) return;
        std::sort(raw.begin(), raw.end(), [](const Entry& a, const Entry& b) {
            if (a.u != b.u) return a.u < b.u;
            if (a.v != b.v) return a.v < b.v;
            return a.weight < b.weight; // deterministic floating-point summation order
        });
        for (size_t i = 0; i < raw.size(); ) {
            size_t j = i + 1;
            double s = raw[i].weight;
            while (j < raw.size() && raw[j].u == raw[i].u && raw[j].v == raw[i].v) {
                s += raw[j].weight;
                ++j;
            }
            if (std::abs(s) > 1e-6) {
                entries.push_back({raw[i].u, raw[i].v, s});
            }
            i = j;
        }
    }

    double query(int32_t a, int32_t b) const noexcept {
        if (a == b || entries.empty()) return 0.0;
        if (a > b) std::swap(a, b);
        size_t lo = 0, hi = entries.size();
        while (lo < hi) {
            size_t mid = lo + ((hi - lo) >> 1);
            if (entries[mid].u < a || (entries[mid].u == a && entries[mid].v < b)) lo = mid + 1;
            else hi = mid;
        }
        if (lo < entries.size() && entries[lo].u == a && entries[lo].v == b) {
            return entries[lo].weight;
        }
        return 0.0;
    }

    double bridge_cis_delta(int32_t ui0, int32_t ui1, int32_t uo0, int32_t uo1) const noexcept {
        return (query(ui0, uo0) + query(ui1, uo1)) - (query(ui0, uo1) + query(ui1, uo0));
    }
};

// Symmetrically normalize a single coupling modality's edge weights by containment overlap
// w / min(deg_u, deg_v) with degree floor `shrink`. Unlike D^{-1/2} J D^{-1/2}, a short 1n
// bubble arm whose coupling weight is ~100% against a much longer allelic sister retains full
// coupling strength, while weak spurious dispersed-repeat edges between two large contigs
// (a tiny fraction of both contigs' degree) are attenuated proportionally.
inline void normalize_couplings_symmetric(
    std::vector<CouplingTable::Entry>& entries,
    int32_t n_units,
    double shrink
) {
    if (entries.empty() || n_units <= 0 || shrink <= 0.0) return;
    std::vector<double> deg((size_t)n_units, 0.0);
    for (const auto& e : entries) {
        if (e.u >= 0 && e.u < n_units && e.v >= 0 && e.v < n_units && e.u != e.v) {
            const double aw = std::abs(e.weight);
            deg[(size_t)e.u] += aw;
            deg[(size_t)e.v] += aw;
        }
    }
    for (auto& e : entries) {
        if (e.u >= 0 && e.u < n_units && e.v >= 0 && e.v < n_units && e.u != e.v) {
            const double dmin = std::max(shrink, std::min(deg[(size_t)e.u], deg[(size_t)e.v]));
            e.weight = shrink * e.weight / dmin;
        }
    }
}

// Lightweight disjoint-set union tracking unitig merges across cleaning/unzipping rounds
// so pre-unzip PhaseEvidence IDs remain valid as unitigs compact into longer chains.
struct UnitigUnionFind {
    mutable std::vector<int32_t> parent;
    void init(size_t n) {
        parent.resize(n);
        for (size_t i = 0; i < n; ++i) parent[i] = (int32_t)i;
    }
    void grow_to(size_t n) {
        size_t old = parent.size();
        if (n <= old) return;
        parent.resize(n);
        for (size_t i = old; i < n; ++i) parent[i] = (int32_t)i;
    }
    int32_t find(int32_t x) const {
        if (x < 0 || (size_t)x >= parent.size()) return -1;
        int32_t r = x;
        while (parent[(size_t)r] != r) r = parent[(size_t)r];
        while (parent[(size_t)x] != r) {
            int32_t nx = parent[(size_t)x];
            parent[(size_t)x] = r;
            x = nx;
        }
        return r;
    }
    void unite_into(int32_t child, int32_t root) {
        int32_t rc = find(child);
        int32_t rr = find(root);
        if (rc >= 0 && rr >= 0 && rc != rr) parent[(size_t)rc] = rr;
    }
};

// Run deterministic damped synchronous Ising BP on `n_units` nodes.
// Only nodes with `active[u] != 0` participate (typically alive ONE_N unitigs).
// Combines external field `h` (Trio parental LLR) with pairwise couplings `j_total`.
// When `pin_unrooted_components` is true (used for final HiFi-only 1n partitioning),
// each connected component with zero external field pins its first entry in `canon_order`
// to +1 (or alternating sign via `comp_signs` if supplied) to break Z2 symmetry cleanly.
inline std::vector<double> run_deterministic_ising_bp(
    int32_t n_units,
    const std::vector<uint8_t>& active,
    const std::vector<double>& h_in,
    const CouplingTable& j_total,
    bool pin_unrooted_components = false,
    const std::vector<int32_t>* canon_order = nullptr,
    int max_iters = 512,
    std::vector<int32_t>* out_comp = nullptr,
    std::vector<uint8_t>* out_rooted = nullptr
) {
    constexpr double kFieldScale = 16.0;    // smooth saturation in nats (e^16 ~ 8.9e6 odds)
    constexpr double kCouplingScale = 16.0; // matches kFieldScale (~19-hop BP reach at |b| >= 8*ln(2))
    std::vector<double> h((size_t)n_units, 0.0);
    for (int32_t u = 0; u < n_units; ++u) {
        if (active[(size_t)u] && u < (int32_t)h_in.size()) {
            h[(size_t)u] = smooth_saturate(h_in[(size_t)u], kFieldScale);
        }
    }

    std::vector<carina::IsingEdge> iedges;
    iedges.reserve(j_total.entries.size());
    for (const auto& e : j_total.entries) {
        if (e.u < 0 || e.v < 0 || e.u >= n_units || e.v >= n_units || e.u == e.v) continue;
        if (!active[(size_t)e.u] || !active[(size_t)e.v]) continue;
        const double jw = smooth_saturate(0.25 * e.weight, kCouplingScale);
        if (std::abs(jw) > 1e-6) {
            iedges.push_back({e.u, e.v, (float)jw});
        }
    }

    if ((pin_unrooted_components && !iedges.empty()) || out_comp || out_rooted) {
        std::vector<int32_t> uf((size_t)n_units);
        std::vector<uint8_t> has_edge((size_t)n_units, 0u);
        for (int32_t i = 0; i < n_units; ++i) uf[(size_t)i] = i;
        auto find_r = [&](int32_t x) {
            while (uf[(size_t)x] != x) { uf[(size_t)x] = uf[(size_t)uf[(size_t)x]]; x = uf[(size_t)x]; }
            return x;
        };
        for (const auto& e : iedges) {
            has_edge[(size_t)e.u] = 1u;
            has_edge[(size_t)e.v] = 1u;
            int32_t ra = find_r(e.u), rb = find_r(e.v);
            if (ra != rb) {
                if (ra < rb) uf[(size_t)rb] = ra;
                else uf[(size_t)ra] = rb;
            }
        }
        std::vector<uint8_t> comp_rooted((size_t)n_units, 0u);
        for (int32_t u = 0; u < n_units; ++u) {
            if (active[(size_t)u] && u < (int32_t)h_in.size() && std::abs(h_in[(size_t)u]) >= strong_trio_llr_threshold()) {
                comp_rooted[(size_t)find_r(u)] = 1u;
            }
        }
        if (out_comp || out_rooted) {
            if (out_comp) out_comp->assign((size_t)n_units, -1);
            if (out_rooted) out_rooted->assign((size_t)n_units, 0u);
            for (int32_t u = 0; u < n_units; ++u) {
                if (!active[(size_t)u]) continue;
                int32_t r = find_r(u);
                if (out_rooted) (*out_rooted)[(size_t)u] = comp_rooted[(size_t)r];
                if (out_comp) (*out_comp)[(size_t)u] = (has_edge[(size_t)u] || comp_rooted[(size_t)r]) ? r : -1;
            }
        }
        if (pin_unrooted_components && !iedges.empty()) {
            // Strip sub-threshold global fields from unrooted components so the pinned solve
            // recovers pure relative phase without mixing global and arbitrary Z2 frames.
            for (int32_t u = 0; u < n_units; ++u) {
                if (active[(size_t)u] && !comp_rooted[(size_t)find_r(u)]) h[(size_t)u] = 0.0;
            }
            std::vector<uint8_t> comp_pinned = comp_rooted;
            auto try_pin = [&](int32_t u) {
                if (u < 0 || u >= n_units || !active[(size_t)u] || !has_edge[(size_t)u]) return;
                int32_t r = find_r(u);
                if (!comp_pinned[(size_t)r]) {
                    h[(size_t)u] = kFieldScale;
                    comp_pinned[(size_t)r] = 1u;
                }
            };
            if (canon_order) {
                for (int32_t u : *canon_order) try_pin(u);
            } else {
                for (int32_t u = 0; u < n_units; ++u) try_pin(u);
            }
        }
    }

    auto bel = carina::solve_ising_bp(n_units, h, iedges, max_iters, 0.5, 1e-4);
    for (double& x : bel) x = smooth_saturate(x, kFieldScale);
    return bel;
}

// Compute length-weighted deterministic median of a vector of (value, weight) pairs.
inline double weighted_median(std::vector<std::pair<double, double>>& items, double fallback) {
    if (items.empty()) return fallback;
    std::sort(items.begin(), items.end(), [](const auto& a, const auto& b) {
        if (a.first != b.first) return a.first < b.first;
        return a.second < b.second;
    });
    double tot = 0.0;
    for (const auto& it : items) tot += std::max(0.0, it.second);
    if (tot <= 0.0) return items[items.size() / 2].first;
    const double half = 0.5 * tot;
    double acc = 0.0;
    for (const auto& it : items) {
        acc += std::max(0.0, it.second);
        if (acc >= half) return it.first;
    }
    return items.back().first;
}

} // namespace carina::v10
