#pragma once
// Are two reads from the same place, or from copies of it? What the seeds that they share, or that one of them lacks, say of this.
//
// Of the N reads over a place, those of all its copies and haplotypes together, n have a seed. If a seed is read without an error with
// probability p, any of these reads has it with probability p n / N. A read from the same place and haplotype has it with probability p,
// or, where fewer reads have it than lie over one place of one haplotype, with p n / own: not even all of these have it. So a seed that
// both reads have is worth ln(N / max(n, own)), and one that the other one lacks ln((1 - p min(1, n / own)) / (1 - p n / N)). N is the
// number of reads that have the most frequent seed nearby: so close that no seed between the two could be left out by a difference that
// changes one but not the other. Where reads err alike, those that show the same error are no more from the same place than others: r is the
// probability that n of N reads have the seed because copies differ, by one of three other bases at one of its runs or in length there, and
// not because reads err (SiteLaw). Both ratios become r x + 1 - r. Seeds overlap, and one
// difference changes all those over it: what they say is divided by the number of seeds over a base, as if averaged over all choices of
// seeds side by side. Of seeds so frequent that not all reads that have them are looked up nothing is said.

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "length_law.hpp"
#include "site_law.hpp"

namespace carina::v10 {

class SamePlace {
public:
    // The laws of places where reads show different bases, or differ in length, tell r. `read_right`: p. `own`: reads over a place of one
    // haplotype. `seed`: runs of a seed. `around`: runs within which seeds tell how many reads there are.
    void begin(const SiteLaw& bases, const SiteLaw& lengths, double read_right, double own, int seed, int around) {
        bases_ = &bases;
        lengths_ = &lengths;
        p_ = read_right;
        own_ = own;
        seed_ = seed;
        around_ = around;
        seeds_.clear();
    }
    // The seeds of a read from its beginning to its end: where, how many reads have it, and are all of them looked up?
    void add(int32_t at, uint32_t reads, bool all) { seeds_.push_back({at, reads, all, 0}); }
    void finish(int length) {
        const size_t n = seeds_.size();
        before_.assign(n + 1, 0);
        absent_.assign(n + 1, 0);
        fewest_.resize((size_t)std::bit_width(std::max<size_t>(1, n)));
        for (auto& f : fewest_) f.assign(n, HUGE_VALF);
        over_ = std::max(1.0, (double)n * (double)seed_ / (double)std::max(1, length));
        for (size_t i = 0; i < n; ++i) {
            before_[i + 1] = before_[i];
            absent_[i + 1] = absent_[i];
            if (!seeds_[i].all) continue;
            uint32_t most = seeds_[i].reads;
            for (size_t j = i; j-- > 0 && seeds_[i].at - seeds_[j].at <= around_; ) most = std::max(most, seeds_[j].reads);
            for (size_t j = i + 1; j < n && seeds_[j].at - seeds_[i].at <= around_; ++j) most = std::max(most, seeds_[j].reads);
            const double have = (double)seeds_[i].reads, all = std::max(own_, (double)most);
            const int others = (int)std::lround(std::min(have, all - have));
            const double r = others > 0 ? copies_differ(others, (int)std::lround(all)) : 0.0;
            const int64_t missing = units(std::log(r * (1.0 - p_ * std::min(1.0, have / own_)) / (1.0 - p_ * have / all) + 1.0 - r));
            seeds_[i].weight = (uint32_t)(units(std::log(r * all / std::max(have, own_) + 1.0 - r)) - missing);
            before_[i + 1] += missing;
            absent_[i + 1] -= units(std::log(1.0 - p_ * have / all));
            fewest_[0][i] = (float)all;
        }
        for (size_t k = 1; k < fewest_.size(); ++k) for (size_t i = 0; i < n; ++i) fewest_[k][i] = std::min(fewest_[k - 1][i], fewest_[k - 1][std::min(n - 1, i + ((size_t)1 << (k - 1)))]);
    }
    // What the i-th seed adds if the other read has it too.
    uint32_t weight(size_t i) const { return seeds_[i].weight; }
    // What it means if the other read, which lies over [from, to) of this one, has none of the seeds there.
    int64_t none(int32_t from, int32_t to) const { return sum(before_, from, to); }
    // How likely is it (nats) that a read is from here at all, if it has seeds of this one from `first` to `last` only although it would lie
    // over [from, to)? With a transposon in the middle a read looks like hundreds of others, and most of these part from it where that ends.
    // As many reads as lie over the least covered part of all this are from here, of those that lie over the least covered part of what is
    // shared; and if this one is, on whichever haplotype, then errors have to explain what it lacks. Where there are no others nothing has to be.
    double from_here(int32_t from, int32_t first, int32_t last, int32_t to) const {
        const double lacks = nats(sum(absent_, from, first) + sum(absent_, last, to));
        if (!(lacks > 0.0)) return 0.0;
        const double shared = fewest(first, last), here = std::min({shared, fewest(from, first), fewest(last, to)});
        const double elsewhere = shared - here; // to `here`
        return elsewhere > 0.0 ? -std::log1p(elsewhere / here * std::exp(std::min(lacks, 700.0))) : 0.0;
    }
    // Of every run of the read: is there a seed nearby that more than `once` reads have?
    void repeated(double once, int length, std::vector<uint8_t>& at) const {
        at.assign((size_t)length, 0u);
        for (const Seed& s : seeds_) if ((double)s.reads > once)
            std::fill(at.begin() + std::max(0, s.at - around_), at.begin() + std::min(length, s.at + seed_ + around_), 1u);
    }
    // Such sums in nats.
    double nats(int64_t sum) const { return (double)sum / kUnits / over_; }

private:
    size_t seed_from(int32_t at) const { return (size_t)(std::lower_bound(seeds_.begin(), seeds_.end(), at, [](const Seed& s, int32_t x) { return s.at < x; }) - seeds_.begin()); }
    int64_t sum(const std::vector<int64_t>& up_to, int32_t from, int32_t to) const {
        const size_t i = seed_from(from), j = seed_from(to - seed_ + 1);
        return i < j ? up_to[j] - up_to[i] : 0;
    }
    // Reads over the least covered place there.
    double fewest(int32_t from, int32_t to) const {
        const size_t i = seed_from(from), j = seed_from(to - seed_ + 1);
        if (i >= j) return HUGE_VAL;
        const size_t k = (size_t)std::bit_width(j - i) - 1;
        return (double)std::min(fewest_[k][i], fewest_[k][j - ((size_t)1 << k)]);
    }
    struct Seed { int32_t at; uint32_t reads; bool all; uint32_t weight; };
    static constexpr double kUnits = 4096.0; // of one nat: sums of whole numbers do not depend on their order
    static int64_t units(double nats) { return (int64_t)std::llround(kUnits * nats); }
    double copies_differ(int k, int n) const {
        const double variant = 3.0 * bases_->variants() + LengthLaws::kSteps * lengths_->variants();
        return variant / (variant + 3.0 * bases_->alike(k, n) + LengthLaws::kSteps * lengths_->alike(k, n));
    }
    const SiteLaw* bases_ = nullptr;
    const SiteLaw* lengths_ = nullptr;
    double p_ = 1.0, own_ = 1.0, over_ = 1.0;
    int seed_ = 1, around_ = 0;
    std::vector<Seed> seeds_;
    std::vector<int64_t> before_; // sums of what missing seeds mean,
    std::vector<int64_t> absent_; // and of how unlikely it is that they are missing
    std::vector<std::vector<float>> fewest_; // reads over the least covered of 2^k seeds from each on
};

} // namespace carina::v10
