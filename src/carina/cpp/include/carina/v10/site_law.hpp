#pragma once
// What tells a variant from an error that several reads repeat.
//
// At most places a sequencer hardly ever calls a wrong base, at some it does so on many reads. By the number of reads that show it
// such an error looks like a variant. But copies of a sequence differ at many places, and there the reads always split in the same
// way, or in a way that fits: a further copy is on one side. Errors, however often repeated, fall on reads nearly independently of
// each other, on each in proportion to its own error rate. How many places are variants, what shares of the reads show them, how often
// errors of every rate are met, and how often they fit another place by chance is learned from all places that a sample of the reads
// covers, so one rule serves reads of any kind.
//
// On which strand of its molecule a read was sequenced is not asked. That is known from the file only, and a file in which some reads
// are turned around holds the same reads.
//
// Variants are of any kind, but errors mostly of a few: two runs of one base each, side by side, of which one is read longer and the
// other shorter look like another base at their border. How common errors of every kind are is learned as well.
//
// Last, the qualities that the sequencer states for the bases count (base_quality.hpp).

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

#include "base_quality.hpp"
#include "share_law.hpp"

namespace carina::v10 {

// How many of the reads over a place show an allele; and how much likelier (nats) the stated qualities of these bases are if they
// are errors than if they are right.
struct AlleleCounts {
    uint16_t shown = 0, reads = 0;
    float doubt = 0.0f;
    uint8_t kind = 0; // SiteCounts::kind of the place and its two alleles
};

// The reads over a place (bits of `over`) and those of them that show an allele (bits of `with`).
struct AlleleReads {
    const uint64_t* with = nullptr;
    const uint64_t* over = nullptr;
    double mean = 0.0; // ln of the mean error rate of the reads over the place, against that of all reads
    float doubt = 0.0f;
    double rare = 0.0; // the most evidence that these reads, or some of them, could be (SiteLaw::rarity)
    uint8_t kind = 0;  // see AlleleCounts
};

// What the reads show at the places of a sample.
class SiteCounts {
public:
    // An allele that is not the most frequent one of its place; or places at which every read shows that one.
    void see(int shown, int reads, uint64_t times = 1) { seen[repeated][{shown, reads}] += times; }
    // One that several reads show: at how many other places of a read the reads split in a way that fits, and the evidence of these
    // (nats).
    void see_company(const AlleleCounts& c, int others, double company) { ++shared[repeated][{c.shown, c.reads, std::min(others, 3), (int)std::clamp(company, 0.0, (double)kMostNats), (int)c.kind}]; }
    static constexpr size_t kMostNats = 99; // more evidence tells no more
    // As many reads of the same place, drawn at random: how many others fit them?
    void see_chance(int shown, int others) { ++drawn[repeated][shown][(size_t)std::min(others, 3)]; }
    // Errors in some reads that no other read has, and the runs in which they were looked for.
    void see_reads(double errors, double runs) { lone_errors += errors; compared += runs; }
    // Kinds of differences: whether only the border between two runs is moved, and how long the longest run of equal bases there is.
    static constexpr int kRuns = 32; // longer ones count as these
    static constexpr size_t kKinds = 2 * (size_t)kRuns;
    static uint8_t kind(int longest_run, bool border_moved) { return (uint8_t)(std::clamp(longest_run, 1, kRuns - 1) + (border_moved ? kRuns : 0)); }
    // In how many ways could errors of a kind have changed the sample?
    void see_chances(uint8_t kind, uint64_t times) { if (!repeated) chances[kind] += times; }
    void add(const SiteCounts& o) {
        for (size_t r = 0; r < 2; ++r) {
            for (const auto& [c, times] : o.seen[r]) seen[r][c] += times;
            for (const auto& [c, times] : o.shared[r]) shared[r][c] += times;
            for (const auto& [k, n] : o.drawn[r]) for (size_t i = 0; i < 4; ++i) drawn[r][k][i] += n[i];
        }
        for (size_t k = 0; k < kKinds; ++k) chances[k] += o.chances[k];
        see_reads(o.lone_errors, o.compared);
        qualities.add(o.qualities);
    }
    SeenQualities qualities;
    // Is what is seen now at a place of which the genome has copies elsewhere? What errors look like is learned from the others alone:
    // there reads differ by errors, and by the few places at which two haplotypes do.
    bool repeated = false;

private:
    friend class SiteLaw;
    std::array<std::map<std::pair<int, int>, uint64_t>, 2> seen;  // reads that show the allele, and reads; the second: at repeated places
    std::array<std::map<std::array<int, 5>, uint64_t>, 2> shared; // the same, others, their evidence, kind
    std::array<std::map<int, std::array<uint64_t, 4>>, 2> drawn;  // by the number of reads: how often they had so many others, or more than two
    std::array<uint64_t, kKinds> chances{};
    double lone_errors = 0.0, compared = 0.0;
};

class SiteLaw {
public:
    friend struct CkptIO;
    QualityLaw quality;
    // Before anything is learned: errors fall on reads independently, at one rate.
    explicit SiteLaw(double rate = 1e-3) : errors_({rate}, false, kFewReads), variants_({0.5}, false, kFewReads), paired_(variants_) {
        errors_.seen = 1.0 / rate / rate;
        tabulate();
    }

    // How often errors of every rate are met. The greater a rate, the fewer places have it. What variants there are is still among them.
    void learn(const SiteCounts& counts) {
        double places = 0.0;
        int most = kFewReads;
        const auto& seen = counts.seen[counts.seen[0].empty()];
        for (const auto& [c, n] : seen) { places += (double)n; most = std::max(most, c.second); }
        if (!(places > 0.0)) return;
        errors_ = ShareLaw(ShareLaw::down_to(places + 1.0), true, most);
        std::vector<double> times(ShareLaw::at(0, most + 1), 0.0);
        for (const auto& [c, n] : seen) times[ShareLaw::at(c.first, c.second)] += (double)n;
        for (double before = -HUGE_VAL, now = 0.0; ; before = now) {
            now = errors_.fit(times);
            if (now - before < 0.1) break; // nats, over all places
        }
        variants_ = paired_ = ShareLaw(ShareLaw::down_to(4.0 * (double)most), false, most);
        rarer_ = 1.0;
        places_ = places + 1.0;
        some_ = 0.5 / places_;
        alone_ = 0.0;
        kind_ = {};
        tabulate();
    }

    // Which of the alleles that several reads show are variants? Expectation maximisation over all places. By chance a likelihood
    // ratio of e^x is met once in e^x times, so every other place that an error fits by chance is worth one nat on average; how many
    // it fits is known from as many reads drawn at random (the more reads show it, the more there is to fit). The evidence that variants
    // have is of any order of magnitude. How many variants of every share have no other one in reach follows from those that have one: there are more of them in the same ratio
    // as those with one are more than those with two, as it is where variants are dense in some parts of a genome and rare in others.
    // What shares of the reads show variants, how often errors of every rate are met, and how common the kinds of errors are is
    // learned with it.
    void learn_company(const SiteCounts& counts) {
        quality.learn(counts.qualities);
        errors_per_run_ = counts.lone_errors / std::max(1.0, counts.compared);
        struct Place { double times; size_t cell; int others; int company; size_t kind; double real, lone, unlike_chance; bool teaches; }; // the last: errors
        double all = 0.0, several = 0.0; // places; those at which several reads show another allele
        int most = errors_.most();
        const size_t once = counts.seen[0].empty(); // none but repeated ones? Then these have to do
        for (size_t r = 0; r < 2; ++r) {
            for (const auto& [c, n] : counts.seen[r]) { all += (double)n; most = std::max(most, c.second); }
            for (const auto& [c, n] : counts.shared[r]) { several += (double)n; most = std::max(most, c[1]); }
        }
        if (!(several > 0.0)) return;
        all = std::max(all, several);
        errors_.widen(most);
        variants_ = paired_ = ShareLaw(ShareLaw::down_to(4.0 * (double)most), false, most);
        std::vector<double> single(ShareLaw::at(0, most + 1), 0.0); // the other places, by how many reads show the allele
        for (const auto& [c, n] : counts.seen[once]) if (c.first <= 1) single[ShareLaw::at(c.first, c.second)] += (double)n;
        learn_chance(counts.drawn[once]);
        std::vector<Place> places; // to begin with, what one of them could not have by chance tells a variant
        for (size_t r = 0; r < 2; ++r) for (const auto& [c, n] : counts.shared[r]) places.push_back({(double)n, ShareLaw::at(c[0], c[1]), c[2], c[3], (size_t)c[4], c[2] > 0 && (double)c[3] > std::log(several) ? 1.0 : 0.0, 0.0, std::exp(-chance_of(c[0], c[2])), r == once});
        double some = 0.0, lonely = 0.0; // variants with others, and without
        for (double moved = several; moved > 1e-3 * (1.0 + some + lonely); ) { // places that change sides: until variants are counted to one in a thousand
            std::vector<double> right(single.size(), 0.0), paired(single.size(), 0.0), wrong = single;
            std::array<double, SiteCounts::kKinds> errors{}, common{};
            std::array<double, 4> have{0.0, 1.0, 1.0, 1.0}; // variants with 1, 2, or more others, as if there were one more of each
            some = lonely = 0.0;
            for (const Place& p : places) {
                const double real = p.times * p.real, lone = p.times * p.lone, error = p.times - real - lone;
                some += real;
                lonely += lone;
                have[(size_t)p.others] += real;
                right[p.cell] += real;
                if (p.others == 1) paired[p.cell] += real;
                if (!p.teaches) continue;
                wrong[p.cell] += error;
                errors[p.kind] += error;
            }
            variants_.fit(right);
            paired_.fit(paired);
            rarer_ = have[1] / have[2];
            for (size_t m = 1; m < 4; ++m) have_[m] = have[m] / (some + 3.0);
            errors_.fit(wrong);
            learn_kinds(errors, counts.chances);

            const std::vector<double> error = errors_.table(most), variant = variants_.table(most), alone = without_others(most);
            std::array<std::array<double, SiteCounts::kMostNats + 1>, 4> linked{};
            for (int m = 1; m < 4; ++m) for (size_t x = 0; x <= SiteCounts::kMostNats; ++x) linked[(size_t)m][x] = (some + 0.5) * std::exp(worth(m, (double)x + 0.5));
            for (size_t k = 0; k < common.size(); ++k) common[k] = (all - some - lonely + 0.5) * std::exp(kind_[k]);
            moved = 0.0;
            for (Place& p : places) {
                const double real = linked[(size_t)p.others][(size_t)p.company] * p.unlike_chance * variant[p.cell], lone = alone[p.cell], sum = real + lone + common[p.kind] * error[p.cell];
                moved += p.times * (std::abs(real / sum - p.real) + std::abs(lone / sum - p.lone));
                p.real = real / sum;
                p.lone = lone / sum;
            }
        }
        places_ = all + 1.5;
        some_ = (some + 0.5) / places_;
        alone_ = lonely / places_;
        tabulate();
    }
    // What counts as company depends on the law, and of few reads that err alike twice it says that it does or that it does not by a hair.
    // So how often errors have company by chance is measured once more, with the law as it is used, and nothing else of it changes.
    void learn_chance(const SiteCounts& counts) { learn_chance(counts.drawn[counts.drawn[0].empty()]); }
    // Prepares for places with so many reads.
    void widen(int reads) {
        if (reads <= reads_) return;
        reads_ = reads;
        tabulate();
    }
    // The law for reads that agree at all places where copies differ: what is left has no company.
    void without_company(const SiteLaw& o) {
        some_ = 0.0;
        alone_ = o.alone_;
        places_ = o.places_;
        variants_ = o.variants_;
        paired_ = o.paired_;
        rarer_ = o.rarer_;
        by_chance_ = o.by_chance_;
        kind_ = o.kind_;
        tabulate();
    }

    // ln probability that errors make these reads show the allele, against any one set of as many reads.
    double error(const AlleleCounts& c) const { return of(error_, c.shown, c.reads, [&] { return errors_(c.shown, c.reads); }) + (double)c.doubt; }
    // Evidence (nats) that the allele is a variant of the place: more likely than not if above 0. `others`: at how many other places
    // the reads split in a way that fits, and `company`, the evidence of these. `bad`: how much more than the others over the place these
    // reads err, as the sum of ln(rate / mean rate); `mean`: how much more all reads there err than reads do on average (ln).
    double evidence(const AlleleCounts& c, int others = 0, double company = 0.0, double bad = 0.0, double mean = 0.0) const {
        const double lone = alone(c.shown, c.reads);
        return (others > 0 ? either(linked(c.shown, c.reads) + worth(others, company) - chance_of(c.shown, others), lone) : lone) - by_errors(c, bad, mean);
    }
    // Nothing that is known of other places can make the reads that show an allele, or some of them, more surprising than this
    // (nats): what fits() compares with is at least as likely for fewer reads.
    double rarity(const AlleleCounts& c) const { return -either(by_errors(c, -HUGE_VAL, 0.0) + on_one_strand(0), any_variant(c.shown, c.reads)); }
    // The same for the case that most of the reads which lie over the other place as well show the allele, so that it is the others that are
    // few there: these are k - 1 at most.
    double rarity_turned(const AlleleCounts& c) const { return rarity({(uint16_t)(c.shown - 1), (uint16_t)(2 * c.shown - 1), 0.0f, c.kind}); }
    // At least so many nats are lost by any two places, however well they fit: which side of one is which of the other is not known.
    static constexpr double kLn2 = 0.69314718055994530942, kLn8 = 3.0 * kLn2;
    // And so many if the second place would split the reads as the first does, or one side of it only, but for `m` reads or more.
    double strays_cost(int m) const noexcept { return (double)m * (right_ - wrong_) + kLn2; }
    // The other way for a second place to fit is that it splits the side of the first on which it is not shown, anew. The first place tells
    // little of that where few reads are on its other side. How many have to be, for a fit of more than `needed` of a place with these reads,
    // or with those of them that lie over the first place as well? More than kFewest if it is not known.
    static constexpr int kFewest = 16;
    int fewest_beside(const AlleleCounts& c, double needed) const {
        if (c.reads > (int)beside_reads_) return 0;
        const Beside* const most = &beside_[ShareLaw::at(c.shown, c.reads) * (size_t)(kFewest + 1)];
        const double errors = needed + kind_[c.kind] + (double)std::min(c.doubt, 0.0f);
        int q = 0;
        while (q <= kFewest && !((double)most[q].errors > errors && (double)most[q].variant > needed)) ++q;
        return q;
    }
    // How much more likely (nats) are the reads b at one place if those at another place, a, tell copies apart? `rate`: of
    // every read, ln of its error rate against the mean. Not worked out where it cannot be more than `needed`.
    double fits(const AlleleReads& a, const AlleleReads& b, const std::vector<double>& rate, double needed) const {
        const size_t words = (rate.size() + 63u) >> 6;
        const Split s = split<false>(a, b, words);
        double related = 0.0;
        if (!could_fit(s, b.rare, needed, related)) return -HUGE_VAL;
        const auto [n, k, in, both] = s;
        const bool turned = s.turned();
        const AlleleCounts c{(uint16_t)(turned ? n - k : k), (uint16_t)n, turned ? 0.0f : b.doubt, b.kind};
        const double av = any_variant(c.shown, c.reads);
        const double oos = on_one_strand(turned ? in - both : both);
        // Exact mathematical upper bound (`by_errors >= log1p(-some_) + kind_ + error(c) - ln(2)`):
        const double err_floor = log1p_neg_some_ + kind_[c.kind] + error(c) - kLn2 + oos;
        if (!(related - err_floor > needed)) return -HUGE_VAL;
        double bad = -b.mean * (double)c.shown;
        if (words == 1u) {
            for (uint64_t left = (turned ? ~b.with[0] : b.with[0]) & a.over[0] & b.over[0]; left; left &= left - 1)
                bad += rate[(size_t)std::countr_zero(left)];
        } else {
            for (size_t w = 0; w < words; ++w)
                for (uint64_t left = (turned ? ~b.with[w] : b.with[w]) & a.over[w] & b.over[w]; left; left &= left - 1)
                    bad += rate[w * 64 + (size_t)std::countr_zero(left)];
        }
        return related - either(by_errors(c, bad, b.mean) + oos, av);
    }
    // Reads over two places; of these with allele b of the second, with a of the first, and with both.
    struct Split {
        int n = 0, k = 0, in = 0, both = 0;
        bool turned() const noexcept { return 2 * k > n; } // here most reads show what fewer do elsewhere
    };
    template <bool kCounts> [[gnu::always_inline]] static Split split(const AlleleReads& a, const AlleleReads& b, size_t words) noexcept {
        Split s;
        for (size_t w = 0; w < words; ++w) {
            const uint64_t over = a.over[w] & b.over[w], with = b.with[w] & over;
            s.n += ones<kCounts>(over);
            s.k += ones<kCounts>(with);
            s.in += ones<kCounts>(a.with[w] & over);
            s.both += ones<kCounts>(a.with[w] & with);
        }
        return s;
    }
    // The first half of fits(), which few pairs of places get beyond: false where it cannot be more than `needed`, and else how likely the
    // reads are if both places tell the same copies apart.
    [[gnu::always_inline]] bool could_fit(const Split& s, double rare, double needed, double& related) const noexcept {
        const auto [n, k, in, both] = s;
        const int out = n - in, rest = k - both;
        if (k == 0 || k == n || in == 0 || out == 0) return false;
        auto wrong = [&](int m, int all) { return (double)m * wrong_ + (double)(all - m) * right_; };
        const double same = std::max(wrong(in - both + rest, n), wrong(both + out - rest, n)) - kLn2;
        // or b splits one side of a further: allele b, or the other one, is found on that side only
        const double inside = std::max(wrong(rest, out), wrong(out - rest, out)) + share(both, in), outside = std::max(wrong(both, in), wrong(in - both, in)) + share(rest, out);
        related = std::max(same, std::max(inside, outside) - kLn8);
        const bool turned = s.turned();
        if (!turned && !(related + rare > needed)) return false;
        return related - any_variant(turned ? n - k : k, n) > needed; // `either(X, any variant)` is at least the latter
    }
    // Of two alleles of a place that the reads of one copy show: does a read keep its own? If errors explain the other one
    // better, or if its own is a variant.
    bool keeps(const AlleleCounts& own, const AlleleCounts& other) const { return error(own) <= error(other) || evidence(own) > 0.0; }

    // Shares of the places: variants, those without company, and errors that more than this share of the reads show.
    double variants() const noexcept { return some_ + alone_; }
    // How often do just these k of n reads err alike at a place, for every time that they would be told apart by a variant if every place
    // were one? The more copies there are, the more variants that few of them have: as many for every order of magnitude of the share, as
    // of neutral ones in a population.
    double alike(int k, int n) const {
        if (n > reads_) { k = std::max(1, (int)std::lround((double)k * reads_ / n)); n = reads_; }
        return std::exp(error({(uint16_t)k, (uint16_t)n, 0.0f, 0}) - share(k, n) - std::log((double)(n + 1) / (double)k));
    }
    double variants_alone() const noexcept { return alone_; }
    // How many errors that no other read shares does a read have per run?
    double errors_per_run() const noexcept { return errors_per_run_; }
    // ln of how often a read errs at a place of a kind.
    double errs(uint8_t kind) const { return wrong_ + kind_[kind]; }
    double repeated(double share) const { return errors_.above(share); }

private:
    static constexpr int kFewReads = 64;
    int reads_ = kFewReads;                    // up to so many are tabulated
    ShareLaw errors_, variants_, paired_;      // the last: of variants with one other in reach
    double places_ = 1e3, some_ = 1e-3;        // places of the sample; share of them that are variants with others in reach
    double alone_ = 0.0, rarer_ = 1.0;         // share that are variants without; how many times more there are of these than with one
    using Others = std::array<double, 4>;      // chance that there is a first other place, a second one if there is one, and a third (from 1 on)
    std::vector<Others> by_chance_{{1.0, 0.25, 0.25, 0.25}}; // for errors of so many reads, or more
    std::array<double, 4> have_{0.0, 0.25, 0.25, 0.5}; // shares of the variants with others that have 1, 2, or more
    std::array<double, SiteCounts::kKinds> kind_{};    // ln of how much commoner than others errors of a kind are
    double wrong_ = 0.0, right_ = 0.0, log1p_neg_some_ = 0.0; // ln of the mean rate of errors, and of the rest
    double errors_per_run_ = 0.0;                      // that no other read shares
    // For every k of n reads, ln of the chance that a given set of these shows an allele: an error; a variant with others in reach;
    // one without; any variant. And if any share at all is as likely as any other.
    std::vector<double> error_, linked_, lone_, any_variant_, share_;

    // How much likelier (nats) are so many other places, and so much evidence of them, if there is a variant than if as many are met by
    // chance? By chance every one is worth an exponentially distributed number of nats; variants have up to one nat, or any order of
    // magnitude up to e^kOrders, as likely as any other.
    static constexpr double kOrders = 5.0;
    double worth(int others, double company) const {
        const int m = std::min(others, 3);
        const double met = (double)(m - 1) * std::log(company) - std::lgamma((double)m) - company;
        return std::log(have_[(size_t)m]) - std::log(std::max(1.0, company)) - std::log(1.0 + kOrders) - met;
    }
    // ln of the chance that an error of so many reads fits so many other places.
    double chance_of(int shown, int others) const {
        const Others& more = by_chance_[std::min((size_t)shown, by_chance_.size() - 1)];
        const size_t m = (size_t)std::min(others, 3);
        double p = m < 3 ? std::log1p(-more[m + 1]) : 0.0;
        for (size_t k = 1; k <= m; ++k) p += std::log(more[k]);
        return p;
    }
    // Either every further place is met as often as the first, whichever reads are drawn; or some reads fit many places and others none
    // (two that have many errors err alike at several, by chance), and then any chance of a further one is as likely as any other.
    // Numbers of reads that were drawn seldom borrow from the next smaller one, as much as one draw weighs.
    void learn_chance(const std::map<int, std::array<uint64_t, 4>>& drawn) {
        auto at_least = [](const std::array<uint64_t, 4>& n) { return Others{(double)(n[0] + n[1] + n[2] + n[3]), (double)(n[1] + n[2] + n[3]), (double)(n[2] + n[3]), (double)n[3]}; };
        Others all{}, more{};
        for (const auto& [k, n] : drawn) for (size_t m = 0; m < 4; ++m) all[m] += at_least(n)[m];
        more = {1.0, (all[1] + 0.25) / (all[0] + 1.0), 0.0, 0.0};
        for (size_t m = 2; m < 4; ++m) {
            const double met = all[m], missed = all[m - 1] - met;
            const double same = met * std::log(more[1]) + missed * std::log1p(-more[1]), other = std::lgamma(met + 1.0) + std::lgamma(missed + 1.0) - std::lgamma(met + missed + 2.0);
            const double differ = 1.0 / (1.0 + std::exp(same - other));
            more[m] = (1.0 - differ) * more[1] + differ * (met + 1.0) / (met + missed + 2.0);
        }
        by_chance_.assign(1, more);
        for (const auto& [k, n] : drawn) {
            by_chance_.resize((size_t)k, more);
            const Others of = at_least(n);
            for (size_t m = 1; m < 4; ++m) more[m] = (of[m] + more[m]) / (of[m - 1] + 1.0);
            by_chance_.push_back(more);
        }
    }
    // Kinds with longer runs, or greater steps, borrow from those with the next shorter ones, as much as one error weighs.
    void learn_kinds(const std::array<double, SiteCounts::kKinds>& errors, const std::array<uint64_t, SiteCounts::kKinds>& chances) {
        const double all = std::accumulate(errors.begin(), errors.end(), 0.0), ways = (double)std::accumulate(chances.begin(), chances.end(), uint64_t{0});
        if (!(all > 0.0) || !(ways > 0.0)) return;
        for (size_t first = 0; first < SiteCounts::kKinds; first += (size_t)SiteCounts::kRuns) {
            double n = 1.0, over = ways / all;
            for (size_t k = first; k < first + (size_t)SiteCounts::kRuns; ++k) { n += errors[k]; over += (double)chances[k]; }
            double rate = n / over;
            for (size_t k = first + 1; k < first + (size_t)SiteCounts::kRuns; ++k) { rate = (errors[k] + 1.0) / ((double)chances[k] + 1.0 / rate); kind_[k] = std::log(rate * ways / all); }
        }
    }

    // Either the place is one where reads err alike as often as the law has it; or each of these reads has an error of its own there, as
    // it has anywhere at its rate. Where nearly all reads are accurate, only that tells how often two noisy ones show the same.
    double by_errors(const AlleleCounts& c, double bad, double mean) const { return log1p_neg_some_ + kind_[c.kind] + either(error(c) + on(bad), (double)c.doubt + bad + (double)c.shown * (mean + wrong_)); }
    double linked(int k, int n) const { return of(linked_, k, n, [&] { return some_ * variants_(k, n); }); }
    double alone(int k, int n) const { return of(lone_, k, n, [&] { return without_others(paired_(k, n)) / places_; }); }
    double any_variant(int k, int n) const { return of(any_variant_, k, n, [&] { return some_ * variants_(k, n) + without_others(paired_(k, n)) / places_; }); }
    double share(int k, int n) const { return n <= reads_ ? share_[ShareLaw::at(k, n)] : any(k, n); }
    // How many variants without others are shown by a given set of reads, where one with one other is with this chance?
    double without_others(double chance) const { return rarer_ * (paired_.seen + 1.0) * chance; }
    std::vector<double> without_others(int most) const {
        std::vector<double> of = paired_.table(most);
        for (double& x : of) x = without_others(x);
        return of;
    }
    // `kCounts`: the caller is compiled for processors that can count ones.
    template <bool kCounts> [[gnu::always_inline]] static int ones(uint64_t x) noexcept {
        if constexpr (kCounts) return __builtin_popcountll(x);
#if defined(__x86_64__) && !defined(__POPCNT__)
        x -= x >> 1 & 0x5555555555555555ULL; // processors from before 2008 have no instruction for it, and a call takes longer than this
        x = (x & 0x3333333333333333ULL) + (x >> 2 & 0x3333333333333333ULL);
        return (int)(((x + (x >> 4)) & 0x0f0f0f0f0f0f0f0fULL) * 0x0101010101010101ULL >> 56);
#else
        return std::popcount(x);
#endif
    }
    // From a table, or for more reads than it was made for.
    template <class Chance> static double of(const std::vector<double>& table, int k, int n, const Chance& chance) {
        const size_t c = ShareLaw::at(k, n);
        return c < table.size() ? table[c] : ln(chance());
    }
    static double ln(double p) { return std::log(std::max(p, 1e-300)); }
    static double either(double x, double y) { const double m = std::max(x, y); return m + std::log(std::exp(x - m) + std::exp(y - m)); }
    // Errors that these reads share: at some places all reads err alike, at others each in proportion to its own rate.
    static double on(double bad) { return either(bad, 0.0) - std::log(2.0); }
    // Errors at two places, of which `both` reads show both. Many errors are made on one strand only, so that half of the reads cannot
    // show them; if both are, and on the same one, every read that shows the first is twice as likely to show the other.
    static double on_one_strand(int both) {
        static const auto tbl = [] {
            std::array<double, 256> a{};
            for (int i = 0; i < 256; ++i) a[(size_t)i] = either(std::log(2.0) * (double)i - std::log(2.0), 0.0) - std::log(2.0);
            return a;
        }();
        return (both >= 0 && both < 256) ? tbl[(size_t)both] : (either(std::log(2.0) * (double)both - std::log(2.0), 0.0) - std::log(2.0));
    }
    void tabulate() {
        wrong_ = std::log(errors_.mean());
        right_ = std::log1p(-errors_.mean());
        log1p_neg_some_ = std::log1p(-some_);
        error_ = errors_.table(reads_);
        linked_ = variants_.table(reads_);
        lone_ = without_others(reads_);
        any_variant_.resize(lone_.size());
        for (size_t c = 0; c < lone_.size(); ++c) any_variant_[c] = (linked_[c] *= some_) + (lone_[c] /= places_);
        for (auto* table : {&error_, &linked_, &lone_, &any_variant_}) for (double& x : *table) x = ln(x);
        share_.clear();
        for (int n = 0; n <= reads_; ++n) for (int k = 0; k <= n; ++k) share_.push_back(any(k, n));
        tabulate_beside();
    }
    // For k of n reads or fewer, and up to so many reads that show the first place: how much likelier it is at most that a second one splits
    // the others anew, than that errors of the commonest kind do, and than that a variant does which nothing is known of.
    static constexpr int kMostBeside = 128;
    struct Beside {
        float errors = -HUGE_VALF, variant = -HUGE_VALF;
        void at_least(const Beside& o) { errors = std::max(errors, o.errors); variant = std::max(variant, o.variant); }
    };
    int beside_reads_ = 0;
    std::vector<Beside> beside_;
    void tabulate_beside() {
        constexpr size_t kEach = (size_t)kFewest + 1;
        beside_reads_ = std::min(reads_, kMostBeside);
        beside_.assign(ShareLaw::at(0, beside_reads_ + 1) * kEach, Beside());
        for (int n = 2; n <= beside_reads_; ++n) for (int k = 0; k <= n; ++k) {
            Beside* const most = &beside_[ShareLaw::at(k, n) * kEach];
            if (k > 0 && k < n) {
                const int few = 2 * k > n ? n - k : k;
                const double errors = log1p_neg_some_ + error({(uint16_t)few, (uint16_t)n, 0.0f, 0}) - kLn2 + on_one_strand(0), variant = any_variant(few, n);
                for (int in = 1; in <= kFewest && in < n; ++in) for (int both = std::max(0, k - (n - in)); both <= std::min(in, k); ++both) {
                    const double related = share(k - both, n - in) + (double)in * right_ - (double)std::min(both, in - both) * (right_ - wrong_) - kLn8;
                    auto up = [](double x) { return std::nextafter((float)x, HUGE_VALF); };
                    most[in].at_least({up(related - errors), up(related - variant)});
                }
            }
            // fewer of either
            if (n > 2) for (size_t q = 0; q < kEach; ++q) {
                if (k > 0) most[q].at_least(beside_[ShareLaw::at(k - 1, n - 1) * kEach + q]);
                if (k < n) most[q].at_least(beside_[ShareLaw::at(k, n - 1) * kEach + q]);
            }
            for (size_t q = 1; q < kEach; ++q) most[q].at_least(most[q - 1]);
        }
    }
    // ln chance of a given set of k of n reads if any share is as likely as any other
    static double any(int k, int n) { return std::lgamma((double)k + 1.0) + std::lgamma((double)(n - k) + 1.0) - std::lgamma((double)n + 2.0); }
};

} // namespace carina::v10
