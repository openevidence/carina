#pragma once
// What reads show of a sequence
//
// A sequencer errs at some sequences far more often than at others, and there in the same few ways each time: nanopores at methylated
// motifs, every sequencer at long runs of one base. What the reads of one place show is therefore understood from what they show at
// all places of its kind. A read is taken to be made base by base. A base is right, changed or lost with probabilities that depend on
// it and the three bases on either side; others are added between two bases, one or more, as depends on the three on either side. Where one is
// lost the next is lost as well with a probability of its own: a stretch of k bases by sqrt(p) of the first, (k - 1) times that, and sqrt(p) of
// the last, so that it is as likely from either side.
// Both strands count together, so that a sequence and its reverse complement have one law. The probabilities are learned by
// expectation maximisation from the reads of the sample; nothing is known of any sequencer beforehand.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "carina/common.hpp"
#if defined(__x86_64__) && defined(__GNUC__)
#include <immintrin.h>
#endif

namespace carina::v10 {

class ReadErrors {
public:
    static constexpr int kBeside = 3;                                                                     // bases on either side that matter
    static constexpr uint32_t kBases = 1u << (2 * (2 * kBeside + 1)), kGaps = 1u << (2 * 2 * kBeside);    // contexts of a base, and of a gap
    static constexpr size_t kLost = 4;                                                                    // after the four bases it is read as
    using Events = std::array<double, 5>;

    // How often each error is expected to have happened, and how many reads lie where it could have. Whole numbers, so that sums do not
    // depend on the order in which reads are looked at.
    struct Counts {
        static constexpr double kUnit = 1048576.0;
        std::vector<std::array<int64_t, 5>> base = std::vector<std::array<int64_t, 5>>(kBases), gap = std::vector<std::array<int64_t, 5>>(kGaps);
        std::vector<int64_t> bases = std::vector<int64_t>(kBases), gaps = std::vector<int64_t>(kGaps);
        int64_t longer = 0, ended = 0; // added stretches that go on after a base, and that do not
        int64_t lost_longer = 0, lost_ended = 0; // and lost ones
        static int64_t whole(double x) { return (int64_t)std::llround(x * kUnit); }
        void operator+=(const Counts& o) {
            for (size_t c = 0; c < kBases; ++c) { bases[c] += o.bases[c]; for (size_t e = 0; e < 5; ++e) base[c][e] += o.base[c][e]; }
            for (size_t c = 0; c < kGaps; ++c) { gaps[c] += o.gaps[c]; for (size_t e = 0; e < 5; ++e) gap[c][e] += o.gap[c][e]; }
            longer += o.longer;
            ended += o.ended;
            lost_longer += o.lost_longer;
            lost_ended += o.lost_ended;
        }
        void add_scaled(const Counts& o, int64_t mult) {
            for (size_t c = 0; c < kBases; ++c) { bases[c] += mult * o.bases[c]; for (size_t e = 0; e < 5; ++e) base[c][e] += mult * o.base[c][e]; }
            for (size_t c = 0; c < kGaps; ++c) { gaps[c] += mult * o.gaps[c]; for (size_t e = 0; e < 5; ++e) gap[c][e] += mult * o.gap[c][e]; }
            longer += mult * o.longer;
            ended += mult * o.ended;
            lost_longer += mult * o.lost_longer;
            lost_ended += mult * o.lost_ended;
        }
        // So many reads lie over a base and the gap behind it.
        void see(uint32_t around, double reads) { bases[around] += whole(reads); gaps[around & (kGaps - 1u)] += whole(reads); }
    };
    struct Scratch {
        std::vector<double> before, in_gap, after_gap, in_loss, lose, rest_before, rest_in_gap, rest_after, rest_in_loss;
        std::vector<double> row_b0, row_b1, row_ig, row_ag, row_l0, row_l1;
        std::vector<uint32_t> base, gap;
        std::vector<uint8_t> scode;
        std::vector<double> lanes; // for several reads side by side
    };

    ReadErrors() { refresh_derived(); }

    static uint32_t extend(uint32_t around, char next) { return ((around << 2) | carina::base2code(next)) & (kBases - 1u); }

    // ln probability that a read shows `s` where the sequence is t[at, at + n), by errors, or because it is from elsewhere, for which
    // e^`stray` stands. kBeside more bases of t on either side, of which the read has those next to it. `counts`: the events expected in
    // `reads` such reads are added.
    static void prepare_contexts(std::string_view t, size_t at, size_t n, Scratch& w) { contexts(t, at, n, w); }

    double show(std::string_view t, size_t at, size_t n, std::string_view s, Scratch& w, double stray = -HUGE_VAL, Counts* counts = nullptr, double reads = 1.0, bool ctx_ready = false, int64_t mult = 1) const {
        const Band b(n, s.size());
        const double least = std::max(1e-290, std::exp(stray - 40.0)); // less than that adds nothing
        if (!ctx_ready) contexts(t, at, n, w);
        const size_t m = s.size();
        w.scode.resize(m);
        for (size_t j = 0; j < m; ++j) w.scode[j] = (uint8_t)code(s[j]);
        const uint8_t* __restrict sc = w.scode.data();
        const double one_minus_longer = 1.0 - longer_;

        if (!counts) {
            // L1-resident 2-row ping-pong forward pass (zero O(n * width) memset, 100% IEEE-754 bit-exact!).
            const size_t need = m + 3u;
            if (w.row_b0.size() < need) {
                w.row_b0.resize(need); w.row_b1.resize(need);
                w.row_ig.resize(need); w.row_ag.resize(need);
                w.row_l0.resize(need); w.row_l1.resize(need);
            }
            double* __restrict bcur = w.row_b0.data() + 1;
            double* __restrict bnxt = w.row_b1.data() + 1;
            double* __restrict ig   = w.row_ig.data() + 1;
            double* __restrict ag   = w.row_ag.data() + 1;
            double* __restrict lcur = w.row_l0.data() + 1; // the base before is lost, and this one may be as well
            double* __restrict lnxt = w.row_l1.data() + 1;
            const size_t f0 = b.first(0), l0 = b.last(0);
            for (size_t j = f0; j <= l0; ++j) bcur[j] = lcur[j] = 0.0;
            bcur[0] = 1.0;

            for (size_t i = 0; i <= n; ++i) {
                const uint32_t gctx = w.gap[i];
                const Events& a = gap_[gctx];
                const bool open = i > 0 && i < n;
                const double next = next_gap_[gctx];
                const double stay = stay_gap_[gctx];
                const size_t fi = b.first(i), li = b.last(i);
                double row_sum = 0.0;
                if (open) {
                    if (fi > 0) { bcur[fi - 1] = 0.0; ig[fi - 1] = 0.0; }
                    for (size_t j = fi; j <= li; ++j) {
                        const double ig_j = (j > 0) ? (bcur[j - 1] + ig[j - 1] * next) * a[sc[j - 1]] : 0.0;
                        ig[j] = ig_j;
                        const double ag_j = bcur[j] * stay + ig_j * one_minus_longer;
                        ag[j] = ag_j;
                        row_sum += ag_j + lcur[j];
                    }
                } else {
                    for (size_t j = fi; j <= li; ++j) {
                        const double ag_j = bcur[j];
                        ag[j] = ag_j;
                        row_sum += ag_j + lcur[j];
                    }
                }
                if (!(row_sum > least)) return stray;
                if (i == n) break;

                if (fi > 0) ag[fi - 1] = lcur[fi - 1] = 0.0;
                ag[li + 1] = lcur[li + 1] = 0.0;
                const uint32_t bctx = w.base[i];
                const Events& e = base_[bctx];
                const uint8_t own = (uint8_t)code(t[at + i]);
                const double right = none_base_[bctx];
                const double lost = side_[bctx], on = i + 1 < n ? 1.0 : 0.0;
                const size_t fn = b.first(i + 1), ln = b.last(i + 1);
                for (size_t j = fn; j <= ln; ++j) {
                    const double lose = ag[j] * lost + lcur[j] * lost_longer_;
                    bnxt[j] = lose * lost + (j > 0 ? ag[j - 1] * (sc[j - 1] == own ? right : e[sc[j - 1]]) : 0.0);
                    lnxt[j] = lose * on;
                }
                std::swap(bcur, bnxt);
                std::swap(lcur, lnxt);
            }
            const double all = ag[m];
            if (!(all > least)) return stray;
            const double odds = std::exp(stray - std::log(all));
            return std::log(all) + std::log1p(odds);
        }

        const size_t tot_cells = (n + 1u) * b.width;
        if (w.before.size() < tot_cells) {
            w.before.resize(tot_cells); w.in_gap.resize(tot_cells); w.after_gap.resize(tot_cells);
            w.in_loss.resize(tot_cells); w.lose.resize(tot_cells);
        }
        // Row i: zero strictly the active band + 1 sentinel on either side (avoids O(n * width) full memset).
        {
            const size_t r0 = b.row(0), f0 = b.first(0), l0 = b.last(0);
            if (f0 > 0) w.before[r0 + f0 - 1] = w.in_loss[r0 + f0 - 1] = 0.0;
            for (size_t j = f0; j <= l0 + 1; ++j) w.before[r0 + j] = w.in_loss[r0 + j] = 0.0;
            w.before[r0] = 1.0;
        }
        for (size_t i = 0; i <= n; ++i) {
            const uint32_t gctx = w.gap[i];
            const Events& a = gap_[gctx];
            const bool open = i > 0 && i < n; // nothing is added where the stretch begins or ends
            const double next = next_gap_[gctx];
            const double stay = stay_gap_[gctx];
            const size_t row = b.row(i), below = b.row(i + 1);
            const size_t fi = b.first(i), li = b.last(i);
            if (fi > 0) { w.before[row + fi - 1] = 0.0; w.in_gap[row + fi - 1] = 0.0; w.after_gap[row + fi - 1] = 0.0; w.in_loss[row + fi - 1] = 0.0; }
            w.after_gap[row + li + 1] = 0.0;
            w.in_loss[row + li + 1] = 0.0;
            double row_sum = 0.0;
            if (open) {
                for (size_t j = fi; j <= li; ++j) {
                    const double ig_j = (j > 0) ? (w.before[row + j - 1] + w.in_gap[row + j - 1] * next) * a[sc[j - 1]] : 0.0;
                    w.in_gap[row + j] = ig_j;
                    row_sum += (w.after_gap[row + j] = w.before[row + j] * stay + ig_j * one_minus_longer) + w.in_loss[row + j];
                }
            } else {
                for (size_t j = fi; j <= li; ++j) {
                    w.in_gap[row + j] = 0.0;
                    row_sum += (w.after_gap[row + j] = w.before[row + j]) + w.in_loss[row + j];
                }
            }
            if (!(row_sum > least)) return stray;
            if (i == n) break;
            const uint32_t bctx = w.base[i];
            const Events& e = base_[bctx];
            const uint8_t own = (uint8_t)code(t[at + i]);
            const double right = none_base_[bctx];
            const size_t fn = b.first(i + 1), ln = b.last(i + 1);
            const double lost = side_[bctx], on = i + 1 < n ? 1.0 : 0.0;
            if (fn > 0) w.before[below + fn - 1] = w.in_loss[below + fn - 1] = 0.0;
            w.before[below + ln + 1] = w.in_loss[below + ln + 1] = 0.0;
            for (size_t j = fn; j <= ln; ++j) {
                const double lose = w.lose[below + j] = w.after_gap[row + j] * lost + w.in_loss[row + j] * lost_longer_;
                w.before[below + j] = lose * lost + (j > 0 ? w.after_gap[row + j - 1] * (sc[j - 1] == own ? right : e[sc[j - 1]]) : 0.0);
                w.in_loss[below + j] = lose * on;
            }
        }
        const double all = w.after_gap[b.row(n) + m];
        if (!(all > least)) return stray;
        const double odds = std::exp(stray - std::log(all)); // that it is from elsewhere
        expect(t, at, n, s, b, w, all, *counts, reads / (1.0 + odds), mult);
        return std::log(all) + std::log1p(odds);
    }

    // The same for up to kAtOnce reads of one place, for which `contexts` are known. `strays`: of each.
    static constexpr size_t kAtOnce = 8;
    void show_all(std::string_view t, size_t at, size_t n, const std::string* const* s, size_t reads, Scratch& w, const double* strays, double* shown) const {
#if defined(__x86_64__) && defined(__GNUC__)
        static const bool modern = __builtin_cpu_supports("avx2");
        if (modern && reads > 2) { show_lanes(t, at, n, s, reads, w, strays, shown); return; }
#endif
        for (size_t r = 0; r < reads; ++r) shown[r] = show(t, at, n, *s[r], w, strays[r], nullptr, 1.0, true);
    }

    // The probabilities under which these counts are most likely. A context leans on the shorter one within it as if that had been seen
    // at one more place, over which `depth` reads lie. `by_context`: or one law for all.
    void learn(const Counts& n, double depth, bool by_context, bool strand_specific = false) {
        fit(base_, n.base, n.bases, 2 * kBeside + 1, 5, depth, by_context, strand_specific, [](size_t e) { return e == kLost ? e : 3 - e; });
        fit(gap_, n.gap, n.gaps, 2 * kBeside, 4, depth, by_context, strand_specific, [](size_t e) { return 3 - e; });
        longer_ = ((double)n.longer / Counts::kUnit + 0.25) / ((double)(n.longer + n.ended) / Counts::kUnit + 1.0);
        lost_longer_ = ((double)n.lost_longer / Counts::kUnit + 0.25) / ((double)(n.lost_longer + n.lost_ended) / Counts::kUnit + 1.0);
        for (Events& a : gap_) for (double& x : a) x *= 1.0 - longer_; // the first base of a stretch
        refresh_derived();
    }
    static uint32_t revcomp_context(uint32_t c, int length = 2 * kBeside + 1) { return turned(c, length); }
    uint32_t worst_code() const {
        uint32_t w = 0;
        for (uint32_t c = 1; c < kBases; ++c) if (none(base_[c]) < none(base_[w])) w = c;
        return w;
    }
    // The base that reads show wrong most often, with those beside it; and by what share of the reads.
    std::pair<std::string, double> worst() const {
        const uint32_t w = worst_code();
        std::string s;
        for (int i = 2 * kBeside; i >= 0; --i) s += "ACGT"[(w >> (2 * i)) & 3u];
        return {s, 1.0 - none(base_[w])};
    }

private:
    std::vector<Events> base_ = std::vector<Events>(kBases, Events{0.002, 0.002, 0.002, 0.002, 0.004}), gap_ = std::vector<Events>(kGaps, Events{0.001, 0.001, 0.001, 0.001, 0.0});
    std::vector<double> none_base_ = std::vector<double>(kBases, 0.0);
    std::vector<double> next_gap_ = std::vector<double>(kGaps, 0.0);
    std::vector<double> stay_gap_ = std::vector<double>(kGaps, 0.0);
    double longer_ = 0.25, lost_longer_ = 0.25;
    std::vector<double> side_ = std::vector<double>(kBases, 0.0); // what either end of a lost stretch counts for

    void refresh_derived() {
        for (uint32_t c = 0; c < kBases; ++c) {
            none_base_[c] = none(base_[c]);
            side_[c] = std::sqrt((1.0 - lost_longer_) * base_[c][kLost]);
        }
        for (uint32_t g = 0; g < kGaps; ++g) {
            const double add_g = added(gap_[g]);
            next_gap_[g] = (add_g > 0.0) ? (longer_ / add_g) : 0.0;
            stay_gap_[g] = 1.0 - add_g;
        }
    }

    static size_t code(char c) { return (size_t)carina::base2code(c); }
    static double none(const Events& e) { return 1.0 - e[0] - e[1] - e[2] - e[3] - e[kLost]; }
    static double added(const Events& a) { return a[0] + a[1] + a[2] + a[3]; }
    static uint32_t turned(uint32_t c, int length) { uint32_t r = 0; for (int i = 0; i < length; ++i, c >>= 2) r = (r << 2) | (3u - (c & 3u)); return r; }

    static void contexts(std::string_view t, size_t at, size_t n, Scratch& w) {
        w.base.clear();
        w.gap.clear();
        uint32_t c = 0;
        for (size_t i = at - kBeside; i < at + n + kBeside; ++i) {
            c = extend(c, t[i]);
            if (i + 1 >= at + kBeside) w.gap.push_back(c & (kGaps - 1u));  // the gap in front of base i + 1 - kBeside
            if (i >= at + kBeside) w.base.push_back(c);                    // base i - kBeside
        }
    }

    // The cells that count: those near the diagonals between the two corners. A way that strays further has so many errors that others
    // are far likelier. Cell (i, j) is at row(i) + j, and there is an empty one on either side of every row.
    struct Band {
        static constexpr int64_t kWide = 32;
        int64_t low, high, m;
        size_t width = 0;
        Band(size_t n, size_t of_read) : low(-(int64_t)n), high((int64_t)of_read), m((int64_t)of_read) {
            const int64_t longer = m + low;
            low = std::max(low, std::min<int64_t>(0, longer) - kWide);
            high = std::min(high, std::max<int64_t>(0, longer) + kWide);
            width = (size_t)(high - low + 3);
        }
        size_t row(size_t i) const { return i * width + 1 - (size_t)((int64_t)i + low); } // wraps around, as the sum with j does
        size_t first(size_t i) const { return (size_t)std::max<int64_t>(0, (int64_t)i + low); }
        size_t last(size_t i) const { return (size_t)std::min<int64_t>(m, (int64_t)i + high); }
    };

#if defined(__x86_64__) && defined(__GNUC__)
    // The forward sums of show() for several reads side by side, step by step the same. Every read has its own band; `d` counts from the low
    // end of it, so that a cell is reached from its neighbour (d - 1), from (d + 1) of the row before and from the same d there.
    __attribute__((target("avx2"))) void show_lanes(std::string_view t, size_t at, size_t n, const std::string* const* s, size_t reads, Scratch& w, const double* strays, double* shown) const {
        constexpr size_t kLanes = kAtOnce, kVec = 4;
        std::array<size_t, kLanes> last{};
        std::array<int64_t, kLanes> low{}, widths{};
        size_t width = 0;
        for (size_t r = 0; r < reads; ++r) {
            const Band b(n, s[r]->size());
            low[r] = b.low;
            widths[r] = b.high - b.low + 1;
            last[r] = (size_t)(b.m - (int64_t)n - b.low);
            width = std::max(width, (size_t)widths[r]);
        }
        // What each read has at i + d; then, per d, whether that is within its band; and the row.
        const size_t steps = n + width + 1;
        w.lanes.resize((steps + 3 * width + 3) * kLanes + 4);
        double* const base = reinterpret_cast<double*>((reinterpret_cast<uintptr_t>(w.lanes.data()) + 31u) & ~(uintptr_t)31u);
        double *const code_at = base, *const within = base + steps * kLanes, *const row = within + width * kLanes, *const in_loss = row + (width + 1) * kLanes;
        for (size_t r = 0; r < kLanes; ++r) {
            for (size_t x = 0; x < steps; ++x) {
                const int64_t j = r < reads ? (int64_t)x + low[r] - 1 : -1;
                const uint32_t c = j >= 0 && j < (int64_t)s[r]->size() ? 2u * (uint32_t)code((*s[r])[(size_t)j]) : 0u;
                const std::array<uint32_t, 2> both{c, c + 1u};
                std::memcpy(&code_at[x * kLanes + r], both.data(), 8);
            }
            for (size_t d = 0; d < width; ++d) {
                const uint64_t mask = r < reads && (int64_t)d < widths[r] ? ~0ULL : 0ULL;
                std::memcpy(&within[d * kLanes + r], &mask, 8);
            }
        }
        std::fill(row, row + 2 * (width + 1) * kLanes, 0.0);
        for (size_t r = 0; r < reads; ++r) row[(size_t)(-low[r]) * kLanes + r] = 1.0;
        const __m256d zero = _mm256_setzero_pd(), rest_ends = _mm256_set1_pd(1.0 - longer_), goes_on = _mm256_set1_pd(lost_longer_);
        const auto which = reinterpret_cast<const __m256i*>(code_at);
        for (size_t i = 0; i < n; ++i) {
            const uint32_t gctx = w.gap[i], bctx = w.base[i];
            const bool open = i > 0; // and i < n
            const __m256d added = _mm256_loadu_pd(gap_[gctx].data()), next = _mm256_set1_pd(next_gap_[gctx]), stay = _mm256_set1_pd(stay_gap_[gctx]), lost = _mm256_set1_pd(side_[bctx]), on = _mm256_set1_pd(i + 1 < n ? 1.0 : 0.0);
            std::array<double, 4> read_as{base_[bctx][0], base_[bctx][1], base_[bctx][2], base_[bctx][3]};
            read_as[code(t[at + i])] = none_base_[bctx];
            const __m256d as = _mm256_loadu_pd(read_as.data());
            __m256d before[2] = {zero, zero}, in_gap[2] = {zero, zero}, after[2] = {zero, zero};
            for (size_t d = 0; d <= width; ++d) for (size_t v = 0; v < 2; ++v) {
                const __m256i one_of = _mm256_load_si256(which + (i + d) * (kLanes / kVec) + v); // of four numbers, each lane its own
                double *const cell = row + d * kLanes + v * kVec, *const loss = in_loss + d * kLanes + v * kVec;
                __m256d now = zero, losing = zero;
                if (d < width) {
                    const __m256d here = _mm256_load_pd(cell);
                    if (open) {
                        in_gap[v] = _mm256_mul_pd(_mm256_add_pd(before[v], _mm256_mul_pd(in_gap[v], next)), _mm256_castps_pd(_mm256_permutevar8x32_ps(_mm256_castpd_ps(added), one_of)));
                        now = _mm256_add_pd(_mm256_mul_pd(here, stay), _mm256_mul_pd(in_gap[v], rest_ends));
                    } else {
                        now = here;
                    }
                    const __m256d in = _mm256_load_pd(within + d * kLanes + v * kVec);
                    now = _mm256_and_pd(now, in);
                    losing = _mm256_and_pd(_mm256_load_pd(loss), in);
                    before[v] = here;
                }
                losing = _mm256_add_pd(_mm256_mul_pd(now, lost), _mm256_mul_pd(losing, goes_on));
                if (d > 0) _mm256_store_pd(loss - kLanes, _mm256_mul_pd(losing, on));
                if (d > 0) _mm256_store_pd(cell - kLanes, _mm256_add_pd(_mm256_mul_pd(losing, lost), _mm256_mul_pd(after[v], _mm256_castps_pd(_mm256_permutevar8x32_ps(_mm256_castpd_ps(as), one_of)))));
                after[v] = now;
            }
        }
        for (size_t r = 0; r < reads; ++r) {
            const double all = row[last[r] * kLanes + r], least = std::max(1e-290, std::exp(strays[r] - 40.0));
            shown[r] = all > least ? std::log(all) + std::log1p(std::exp(strays[r] - std::log(all))) : strays[r];
        }
    }
#endif

    // Adds what is expected to have happened, given the read: forward and backward sums over all ways.
    void expect(std::string_view t, size_t at, size_t n, std::string_view s, const Band& b, Scratch& w, double all, Counts& counts, double reads, int64_t mult = 1) const {
        const size_t m = s.size();
        const size_t tot_cells = (n + 1u) * b.width;
        if (w.rest_before.size() < tot_cells) {
            w.rest_before.resize(tot_cells); w.rest_in_gap.resize(tot_cells); w.rest_after.resize(tot_cells); w.rest_in_loss.resize(tot_cells);
        }
        const uint8_t* __restrict sc = w.scode.data();
        const double each = reads / all;
        const double one_minus_longer = 1.0 - longer_;
        for (size_t i = n + 1; i-- > 0; ) {
            const uint32_t gctx = w.gap[i];
            const Events& a = gap_[gctx];
            const double stay_g = stay_gap_[gctx], next_g = next_gap_[gctx];
            const bool open = i > 0 && i < n;
            const size_t row = b.row(i), below = b.row(i + 1);
            const size_t fi = b.first(i), li = b.last(i);
            if (fi > 0) w.rest_before[row + fi - 1] = w.rest_in_loss[row + fi - 1] = 0.0;
            w.rest_before[row + li + 1] = w.rest_in_loss[row + li + 1] = 0.0;
            w.rest_in_gap[row + li + 1] = 0.0;
            std::array<double, 5> base{}, gap{};
            double longer = 0.0, ended = 0.0, lost_longer = 0.0, lost_ended = 0.0;
            const uint32_t bctx = i < n ? w.base[i] : 0u;
            const Events& e = base_[bctx];
            const uint8_t own = i < n ? (uint8_t)code(t[at + i]) : 0u;
            const double right_b = none_base_[bctx], side = side_[bctx], on = i + 1 < n ? 1.0 : 0.0;
            for (size_t j = li + 1; j-- > fi; ) {
                const size_t x = j < m ? (size_t)sc[j] : 0u, cell = row + j;
                double rest;
                if (i == n) {
                    rest = j == m ? 1.0 : 0.0;
                    w.rest_in_loss[cell] = 0.0;
                } else {
                    const bool is_right = j < m && x == own;
                    const double ends = side * w.rest_before[below + j], losing = ends + on * w.rest_in_loss[below + j], lost = side * losing, read = j < m ? (is_right ? right_b : e[x]) * w.rest_before[below + j + 1] : 0.0;
                    rest = lost + read;
                    w.rest_in_loss[cell] = lost_longer_ * losing;
                    // How many stretches there are is counted at both of their ends, by half.
                    base[kLost] += 0.5 * (w.after_gap[cell] * lost + w.lose[below + j] * ends);
                    lost_longer += w.in_loss[cell] * lost_longer_ * losing;
                    lost_ended += w.lose[below + j] * ends;
                    if (j < m && !is_right) base[x] += w.after_gap[cell] * read;
                }
                w.rest_after[cell] = rest;
                if (!open) { w.rest_before[cell] = rest; w.rest_in_gap[cell] = 0.0; continue; }
                const double more = j < m ? a[x] * w.rest_in_gap[cell + 1] : 0.0, goes_on = more * next_g;
                w.rest_in_gap[cell] = one_minus_longer * rest + goes_on;
                w.rest_before[cell] = stay_g * rest + more;
                if (j < m) gap[x] += w.before[cell] * more + w.in_gap[cell] * goes_on;
                longer += w.in_gap[cell] * goes_on;
                ended += w.in_gap[cell] * one_minus_longer * rest;
            }
            if (i < n) for (size_t ev = 0; ev < 5; ++ev) if (base[ev] > 0.0) counts.base[bctx][ev] += mult * Counts::whole(base[ev] * each);
            counts.lost_longer += mult * Counts::whole(lost_longer * each);
            counts.lost_ended += mult * Counts::whole(lost_ended * each);
            if (!open) continue;
            for (size_t ev = 0; ev < 4; ++ev) if (gap[ev] > 0.0) counts.gap[gctx][ev] += mult * Counts::whole(gap[ev] * each);
            counts.longer += mult * Counts::whole(longer * each);
            counts.ended += mult * Counts::whole(ended * each);
        }
    }

    // From the shortest context, the base alone or the gap, to the whole one.
    template <class Turned>
    static void fit(std::vector<Events>& rate, const std::vector<std::array<int64_t, 5>>& events, const std::vector<int64_t>& chances, int length, size_t kinds, double depth, bool by_context, bool strand_specific, const Turned& other) {
        const auto all = (uint32_t)rate.size();
        std::vector<Events> shorter{Events{}}, n, now;
        std::vector<double> seen;
        for (int width = length & 1; width <= length; width += 2) {
            const uint32_t size = 1u << (2 * width), shift = (uint32_t)(length - width);
            n.assign(size, Events{});
            seen.assign(size, 0.0);
            for (uint32_t c = 0; c < all; ++c) {
                const uint32_t x = (c >> shift) & (size - 1u), y = turned(x, width);
                seen[x] += (double)chances[c] / Counts::kUnit;
                if (!strand_specific) seen[y] += (double)chances[c] / Counts::kUnit;
                for (size_t e = 0; e < kinds; ++e) {
                    n[x][e] += (double)events[c][e] / Counts::kUnit;
                    if (!strand_specific) n[y][other(e)] += (double)events[c][e] / Counts::kUnit;
                }
            }
            now.assign(size, Events{});
            for (uint32_t x = 0; x < size; ++x) {
                const Events& within = shorter[width >= 2 && shorter.size() > 1 ? (x >> 2) & ((uint32_t)shorter.size() - 1u) : 0u];
                const double denom = seen[x] + depth;
                for (size_t e = 0; e < kinds; ++e) now[x][e] = denom > 0.0 ? (n[x][e] + depth * within[e]) / denom : 0.0;
            }
            shorter.swap(now);
            if (!by_context) break;
        }
        const uint32_t size = (uint32_t)shorter.size();
        int width = 0;
        while ((1u << (2 * width)) < size) ++width;
        for (uint32_t c = 0; c < all; ++c) {
            rate[c] = shorter[(c >> (uint32_t)(length - width)) & (size - 1u)];
            if (length & 1) rate[c][(c >> (uint32_t)(length - 1)) & 3u] = 0.0; // the base itself
            double sum = 0.0;
            for (size_t e = 0; e < kinds; ++e) sum += rate[c][e] = (std::isfinite(rate[c][e]) ? std::max(rate[c][e], 1e-6) : 1e-6);
            if (length & 1) { double& own = rate[c][(c >> (uint32_t)(length - 1)) & 3u]; sum -= own; own = 0.0; }
            if (sum > 0.95) for (double& x : rate[c]) x *= 0.95 / sum; // nothing is wrong always
        }
    }
};

} // namespace carina::v10
