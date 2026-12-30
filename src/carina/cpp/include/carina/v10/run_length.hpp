#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <vector>

namespace carina::v10 {

// One length at which reads show a homopolymer, with the weight of the reads that show it.
struct RunObservation {
    int32_t len = 0;
    uint32_t weight = 0u;
};

// How often a homopolymer of one length is taken for one of another length, by base pair: which of the two strands was read is not
// asked. Rare lengths borrow from the next shorter
// one, with the strength that makes the counts of all lengths most likely.
class RunLengthTable {
public:
    static constexpr int kPairs = 2;     // A or T, C or G
    static constexpr int kRows = 256;    // lengths from here on share their frequencies
    static constexpr int kShift = 63;    // larger differences count as this one
    static constexpr int kCols = 2 * kShift + 1;
    static constexpr uint32_t kRead = 16u; // votes come in sixteenths of a read
    using Counts = std::vector<int64_t>;

    Counts n = Counts((size_t)kPairs * kRows * kCols, 0); // weight by pair, true length and difference shown

    static size_t at(uint8_t base, int len, int shown) {
        const size_t pair = std::min<size_t>(base, 3u - base);
        return (pair * kRows + (size_t)std::min(len, kRows - 1)) * kCols + (size_t)(std::clamp(shown - len, -kShift, kShift) + kShift);
    }
    int64_t cost(uint8_t base, int len, int shown) const { return cost_[at(base, len, shown)]; } // -ln of the frequency
    int64_t total(const Counts& c) const {
        int64_t sum = 0;
        for (size_t i = 0; i < c.size(); ++i) sum += c[i] * cost_[i];
        return sum;
    }
    void estimate() {
        double strength = 1.0, best = rows(strength, false);
        for (const double step : {2.0, 0.5}) {
            for (double e; (e = rows(strength * step, false)) > best; best = e) strength *= step;
        }
        rows(strength, true);
    }

private:
    static constexpr double kUnit = 1048576.0; // one nat in fixed point: sums do not depend on their order
    Counts cost_ = Counts(n.size(), 0);

    static double anything(int d) { return std::ldexp(1.0, -std::abs(d)); }

    // Frequencies of the differences at length `len`: those counted, `strength` further reads that behave as at the next
    // shorter length, and one read that may show anything. Returns the log-evidence of the counts.
    double row(uint8_t base, int len, double strength, std::vector<double>& p, bool keep) {
        const int64_t* c = n.data() + at(base, len, len - kShift);
        const int lo = std::max(-kShift, 1 - len); // a run has at least one base
        double before = 0.0, any = 0.0, all = 0.0, evidence = 0.0;
        for (int d = lo; d <= kShift; ++d) { before += p[(size_t)(d + kShift)]; any += anything(d); all += (double)c[d + kShift]; }
        all /= kRead;
        for (int d = lo; d <= kShift; ++d) {
            double& q = p[(size_t)(d + kShift)];
            const double prior = strength * q / before + anything(d) / any, k = (double)c[d + kShift] / kRead;
            if (k > 0.0 && !keep) evidence += std::lgamma(k + prior) - std::lgamma(prior);
            q = (k + prior) / (all + strength + 1.0);
            if (keep) cost_[at(base, len, len + d)] = (int64_t)std::llround(-std::log(q) * kUnit);
        }
        return keep || all == 0.0 ? 0.0 : evidence + std::lgamma(strength + 1.0) - std::lgamma(all + strength + 1.0);
    }
    double rows(double strength, bool keep) {
        std::vector<double> p((size_t)kCols);
        double sum = 0.0;
        for (uint8_t base = 0; base < kPairs; ++base) {
            for (int d = -kShift; d <= kShift; ++d) p[(size_t)(d + kShift)] = anything(d);
            for (int len = 1; len < kRows; ++len) sum += row(base, len, strength, p, keep);
        }
        return sum;
    }
};

// =============================================================================
// Lengths of homopolymers
//
// Reads lose bases of a long run more often than they gain some, so the mean or median of the observed lengths is too
// short. How often a run of L bases is read as one of l bases is learned here from the reads themselves: all runs of the
// assembly are called, the differences between observed and called lengths are counted, and the runs are called again
// with these frequencies for as long as that makes the observations more likely. The called length is, among those
// observed, the one under which all observations are most likely. The length that the contig has already, from the
// correction of its reads, is one more observation: how often it is wrong is learned in the same way, against the calls
// that the reads make without it.
// =============================================================================
class RunLengthModel {
public:
    // `o` is sorted by length; `now` is the present length of the contig (0: none).
    int call(uint8_t base, const std::vector<RunObservation>& o, int now, int64_t* cost = nullptr) const {
        int best = 0;
        int64_t best_cost = INT64_MAX;
        auto consider = [&](int len) {
            int64_t c = now > 0 ? (int64_t)RunLengthTable::kRead * contig_.cost(base, len, now) : 0;
            for (const auto& y : o) c += (int64_t)y.weight * reads_.cost(base, len, y.len);
            if (c < best_cost || (c == best_cost && len > best)) { best_cost = c; best = len; } // of two equally likely ones the longer: losses are commoner
        };
        for (const auto& x : o) consider(x.len);
        if (now > 0) consider(now);
        if (cost) *cost = best_cost;
        return best;
    }

    // Learns from all runs in `n_blocks` blocks, in addition to those seen before. each(k, wanted, visit) calls
    // visit(i, base, o, now) for every run i of block k that has observations and for which wanted(i) holds.
    static constexpr uint64_t kBlock = 1ULL << 16; // runs that one thread takes at a time
    template <typename Each>
    void learn(uint64_t n_blocks, const Each& each, [[maybe_unused]] int n_threads) {
        using Counts = RunLengthTable::Counts;
        const size_t size = reads_.n.size();
        std::vector<uint64_t> open((size_t)(n_blocks * (kBlock / 64ULL)), 0ULL); // runs on whose length the reads disagree
        auto all = [](uint64_t) { return true; };
        auto is_open = [&](uint64_t i) { return ((open[(size_t)(i >> 6)] >> (i & 63ULL)) & 1ULL) != 0ULL; };
        Counts agreed = reads_.n, now(size, 0);
        #pragma omp parallel num_threads(n_threads)
        {
            Counts a(size, 0), b(size, 0);
            #pragma omp for schedule(dynamic, 4) nowait
            for (uint64_t k = 0; k < n_blocks; ++k) {
                each(k, all, [&](uint64_t i, uint8_t base, const std::vector<RunObservation>& o, int) {
                    if (o.size() == 1) { count(a, base, o[0].len, o); return; }
                    open[(size_t)(i >> 6)] |= 1ULL << (i & 63ULL);
                    count(b, base, median(o), o);
                });
            }
            #pragma omp critical
            for (size_t i = 0; i < size; ++i) { agreed[i] += a[i]; now[i] += b[i]; }
        }
        for (int64_t cost = INT64_MAX; ; ) {
            reads_.n = agreed;
            for (size_t i = 0; i < size; ++i) reads_.n[i] += now[i];
            reads_.estimate();
            Counts next(size, 0);
            int64_t c = reads_.total(agreed);
            #pragma omp parallel num_threads(n_threads) reduction(+:c)
            {
                Counts b(size, 0);
                #pragma omp for schedule(dynamic, 4) nowait
                for (uint64_t k = 0; k < n_blocks; ++k) {
                    each(k, is_open, [&](uint64_t, uint8_t base, const std::vector<RunObservation>& o, int) {
                        int64_t x = 0;
                        count(b, base, call(base, o, 0, &x), o);
                        c += x;
                    });
                }
                #pragma omp critical
                for (size_t i = 0; i < size; ++i) next[i] += b[i];
            }
            if (c >= cost) break;
            cost = c;
            now.swap(next);
        }
        #pragma omp parallel num_threads(n_threads)
        {
            Counts b(contig_.n.size(), 0);
            #pragma omp for schedule(dynamic, 4) nowait
            for (uint64_t k = 0; k < n_blocks; ++k) {
                each(k, all, [&](uint64_t, uint8_t base, const std::vector<RunObservation>& o, int is) {
                    b[RunLengthTable::at(base, o.size() == 1 ? o[0].len : call(base, o, 0), is)] += RunLengthTable::kRead;
                });
            }
            #pragma omp critical
            for (size_t i = 0; i < b.size(); ++i) contig_.n[i] += b[i];
        }
        contig_.estimate();
    }

    // Exact shard-windowed variant of learn() (100% bit-exact parity; visits 2 shards at a time for >=4 GiB WGS).
    template <class ShardOf, class LoadWindow, class Each>
    void learn_sharded(uint64_t n_blocks, size_t n_shards, const ShardOf& shard_of, const LoadWindow& load_window, const Each& each, [[maybe_unused]] int n_threads) {
        using Counts = RunLengthTable::Counts;
        const size_t size = reads_.n.size();
        std::vector<uint64_t> open((size_t)(n_blocks * (kBlock / 64ULL)), 0ULL);
        auto all = [](uint64_t) { return true; };
        auto is_open = [&](uint64_t i) { return ((open[(size_t)(i >> 6)] >> (i & 63ULL)) & 1ULL) != 0ULL; };
        Counts agreed = reads_.n, now(size, 0);
        for (size_t sb = 0; sb < n_shards; sb += 2) {
            const size_t sb_hi = std::min(n_shards, sb + 2);
            load_window(sb, sb_hi);
            #pragma omp parallel num_threads(n_threads)
            {
                Counts a(size, 0), b(size, 0);
                #pragma omp for schedule(dynamic, 4) nowait
                for (uint64_t k = 0; k < n_blocks; ++k) {
                    const size_t sh = shard_of((size_t)k);
                    if (sh < sb || sh >= sb_hi) continue;
                    each(k, all, [&](uint64_t i, uint8_t base, const std::vector<RunObservation>& o, int) {
                        if (o.size() == 1) { count(a, base, o[0].len, o); return; }
                        open[(size_t)(i >> 6)] |= 1ULL << (i & 63ULL);
                        count(b, base, median(o), o);
                    });
                }
                #pragma omp critical
                for (size_t i = 0; i < size; ++i) { agreed[i] += a[i]; now[i] += b[i]; }
            }
        }
        for (int64_t cost = INT64_MAX; ; ) {
            for (size_t i = 0; i < size; ++i) reads_.n[i] = agreed[i] + now[i];
            reads_.estimate();
            Counts next(size, 0);
            int64_t c = reads_.total(agreed);
            for (size_t sb = 0; sb < n_shards; sb += 2) {
                const size_t sb_hi = std::min(n_shards, sb + 2);
                load_window(sb, sb_hi);
                #pragma omp parallel num_threads(n_threads) reduction(+:c)
                {
                    Counts b(size, 0);
                    #pragma omp for schedule(dynamic, 4) nowait
                    for (uint64_t k = 0; k < n_blocks; ++k) {
                        const size_t sh = shard_of((size_t)k);
                        if (sh < sb || sh >= sb_hi) continue;
                        each(k, is_open, [&](uint64_t, uint8_t base, const std::vector<RunObservation>& o, int) {
                            int64_t x = 0;
                            count(b, base, call(base, o, 0, &x), o);
                            c += x;
                        });
                    }
                    #pragma omp critical
                    for (size_t i = 0; i < size; ++i) next[i] += b[i];
                }
            }
            if (c >= cost) break;
            cost = c;
            now.swap(next);
        }
        for (size_t sb = 0; sb < n_shards; sb += 2) {
            const size_t sb_hi = std::min(n_shards, sb + 2);
            load_window(sb, sb_hi);
            #pragma omp parallel num_threads(n_threads)
            {
                Counts b(contig_.n.size(), 0);
                #pragma omp for schedule(dynamic, 4) nowait
                for (uint64_t k = 0; k < n_blocks; ++k) {
                    const size_t sh = shard_of((size_t)k);
                    if (sh < sb || sh >= sb_hi) continue;
                    each(k, all, [&](uint64_t, uint8_t base, const std::vector<RunObservation>& o, int is) {
                        b[RunLengthTable::at(base, o.size() == 1 ? o[0].len : call(base, o, 0), is)] += RunLengthTable::kRead;
                    });
                }
                #pragma omp critical
                for (size_t i = 0; i < b.size(); ++i) contig_.n[i] += b[i];
            }
        }
        contig_.estimate();
    }

private:
    RunLengthTable reads_, contig_;

    static void count(RunLengthTable::Counts& n, uint8_t base, int len, const std::vector<RunObservation>& o) {
        for (const auto& x : o) n[RunLengthTable::at(base, len, x.len)] += x.weight;
    }
    static int median(const std::vector<RunObservation>& o) {
        uint64_t all = 0, acc = 0;
        for (const auto& x : o) all += x.weight;
        for (const auto& x : o) if ((acc += x.weight) * 2ULL >= all) return x.len;
        return o.back().len;
    }
};

} // namespace carina::v10
