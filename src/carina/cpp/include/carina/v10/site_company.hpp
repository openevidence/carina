#pragma once
// Which places of a read could split the reads over it in a way that fits another place?
//
// Every place of a read is compared with every other. Where reads err at one base in ten, several of them make the same error at
// thousands of places by chance, and nearly no pair of these fits. So what is asked first is asked of all places at once, one bit for
// each: do two of the reads that show an allele here show the one there; and are there so many on either side of the one place that show
// this, and that show that, at the other, that they alone cost more than it has to give? Only what is left is judged (SiteLaw::fits). The outcome is the same as
// if all were.

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

#include "site_law.hpp"

namespace carina::v10 {

class SiteCompany {
public:
    void begin(size_t reads) {
        reads_ = reads;
        words_ = (reads + 63) / 64;
        places_.clear(); laws_.clear(); rare_.clear(); seldom_.clear(); strays_.clear(); beside_.clear();
    }
    // A place, in ascending order; of those that are `seldom` shown only the ones count that have two reads or more in common with a seldom
    // one. `needed`: what fits by no more than this does not count. Places that never can are left out.
    void add(uint32_t place, bool seldom, const SiteLaw* law, const AlleleCounts& c, double rare, double needed) {
        const double most = std::max(rare, law->rarity_turned(c)) - needed;
        if (!(most > SiteLaw::kLn2)) return;
        int m = 1;
        while (m <= kMany && !(law->strays_cost(m) > most)) ++m;
        places_.push_back(place);
        laws_.push_back(law);
        rare_.push_back(rare);
        seldom_.push_back(seldom);
        strays_.push_back((uint8_t)m);
        beside_.push_back((uint8_t)law->fewest_beside(c, needed));
    }
    // `sets`: of place y, the reads that show its allele (2 y) and those over it (2 y + 1).
    void end(const std::vector<uint64_t>& sets) {
        wide_ = (places_.size() + kLane - 1) / kLane * (kLane / 64);
        with_.assign(reads_ * wide_, 0ULL);
        without_.assign(reads_ * wide_, 0ULL);
        always_.assign(wide_, 0ULL);
        for (auto& m : if_strays_) m.assign(wide_, 0ULL);
        for (auto& m : not_beside_) m.assign(wide_, 0ULL);
        for (size_t i = 0; i < places_.size(); ++i) {
            const size_t at = i / 64;
            const uint64_t bit = 1ULL << (i % 64);
            if (!seldom_[i]) always_[at] |= bit;
            if (strays_[i] <= kMany) if_strays_[strays_[i] - 1u][at] |= bit;
            for (size_t q = 0; q < beside_[i] && q < not_beside_.size(); ++q) not_beside_[q][at] |= bit;
            const uint64_t *const with = &sets[2 * places_[i] * words_], *const over = with + words_;
            for (size_t w = 0; w < words_; ++w) for (uint64_t left = over[w]; left; left &= left - 1) {
                const size_t r = w * 64 + (size_t)std::countr_zero(left);
                ((with[w] >> (r % 64) & 1ULL) != 0ULL ? with_ : without_)[r * wide_ + at] |= bit;
            }
        }
    }
    size_t judged = 0; // pairs so far
    // The places that count for the reads `a` and could fit by more than `needed`, ascending.
    const std::vector<uint32_t>& of(const AlleleReads& a, bool seldom, const std::vector<uint64_t>& sets, double needed) {
        out_.clear();
        on_.clear();
        off_.clear();
        for (size_t w = 0; w < words_; ++w) {
            for (uint64_t left = a.with[w]; left; left &= left - 1) on_.push_back((uint32_t)(w * 64 + (size_t)std::countr_zero(left)));
            for (uint64_t left = a.over[w] & ~a.with[w]; left; left &= left - 1) off_.push_back((uint32_t)(w * 64 + (size_t)std::countr_zero(left)));
        }
#if defined(__x86_64__) && defined(__GNUC__)
        static const bool modern = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("popcnt");
        if (modern) { modern_find(a, seldom, sets, needed); return out_; }
#endif
        find<false>(a, seldom, sets, needed);
        return out_;
    }

private:
    static constexpr size_t kLane = 256; // places at a time
    using Lane = uint64_t __attribute__((vector_size(kLane / 8)));
    size_t reads_ = 0, words_ = 1, wide_ = 0;
    std::vector<uint32_t> places_, out_, on_, off_;
    std::vector<const SiteLaw*> laws_;
    std::vector<double> rare_;
    std::vector<uint8_t> seldom_, strays_, beside_;
    std::vector<uint64_t> with_, without_, always_;            // a bit for every place: of each read, whether it shows the allele, or another; whether seldom ones count
    static constexpr int kMany = 8;                              // reads are counted up to this
    std::array<std::vector<uint64_t>, kMany> if_strays_;         // places that do not fit where so many reads or more are on the wrong side
    std::array<std::vector<uint64_t>, SiteLaw::kFewest + 1> not_beside_; // that do not split one side of a place that so many reads show, or fewer

#if defined(__x86_64__) && defined(__GNUC__)
    __attribute__((target("avx2,popcnt"))) void modern_find(const AlleleReads& a, bool seldom, const std::vector<uint64_t>& sets, double needed) { find<true>(a, seldom, sets, needed); }
#endif
    template <bool kCounts> [[gnu::always_inline]] void find(const AlleleReads& a, bool seldom, const std::vector<uint64_t>& sets, double needed) {
        const Lane none = {};
        for (size_t at = 0; at < wide_; at += kLane / 64) {
            Lane left = ~none, x;
            if (seldom) {
                Lane once = none;
                std::memcpy(&left, &always_[at], sizeof left);
                for (const uint32_t r : on_) { std::memcpy(&x, &with_[r * wide_ + at], sizeof x); left |= once & x; once |= x; }
            }
            // Do the others split as this does, or on one side of it?
            Lane gone, more, other = none;
            many(with_, off_, at, left, gone);
            many(without_, off_, at, gone, more);
            gone &= more;
            if (on_.size() < not_beside_.size()) std::memcpy(&other, &not_beside_[on_.size()][at], sizeof other);
            const Lane open = gone & ~other;
            if ((open[0] | open[1] | open[2] | open[3]) != 0ULL && on_.size() > 1) {
                Lane with;
                many(with_, on_, at, open, with);
                many(without_, on_, at, with, more);
                other |= with & more;
            }
            left &= ~(gone & other);
            for (size_t w = 0; w < kLane / 64; ++w) for (uint64_t some = left[w]; some; some &= some - 1) {
                const size_t i = (at + w) * 64 + (size_t)std::countr_zero(some);
                if (i >= places_.size()) break;
                const uint32_t y = places_[i];
                const AlleleReads b{&sets[2 * y * words_], &sets[(2 * y + 1) * words_], 0.0, 0.0f, 0.0, 0};
                double related = 0.0;
                ++judged;
                if (laws_[i]->could_fit(SiteLaw::split<kCounts>(a, b, words_), rare_[i], needed, related)) out_.push_back(y);
            }
        }
    }
    // The places, of the `asked` ones, at which so many of these reads are marked that it cannot be by errors.
    [[gnu::always_inline]] void many(const std::vector<uint64_t>& marked, const std::vector<uint32_t>& reads, size_t at, const Lane& asked, Lane& enough) const {
        Lane c0 = {}, c1 = {}, c2 = {}, c3 = {}, x; // binary counters; once it is eight it stays
        enough = Lane{};
        for (size_t i = 0; i < reads.size(); ) {
            for (const size_t end = std::min(reads.size(), i + 8); i < end; ++i) {
                std::memcpy(&x, &marked[reads[i] * wide_ + at], sizeof x);
                const Lane y = c0 & x, z = c1 & y;
                c0 ^= x;
                c1 ^= y;
                c3 |= c2 & z;
                c2 ^= z;
            }
            const std::array<Lane, kMany> least{c0 | c1 | c2 | c3, c1 | c2 | c3, (c0 & c1) | c2 | c3, c2 | c3, ((c0 | c1) & c2) | c3, (c1 & c2) | c3, (c0 & c1 & c2) | c3, c3};
            enough = Lane{};
            for (size_t m = 0; m < least.size(); ++m) { std::memcpy(&x, &if_strays_[m][at], sizeof x); enough |= x & least[m]; }
            const Lane open = asked & ~enough;
            if ((open[0] | open[1] | open[2] | open[3]) == 0ULL) break;
        }
        enough &= asked;
    }
    static_assert(kMany == 8 && kLane == 256);
};

} // namespace carina::v10
