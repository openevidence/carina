#pragma once
// What shares of the reads over a place show an allele, and how frequent each share is.
//
// Shares from one half down stand on a grid that is finer than the reads of one place can resolve. How frequent each is is fitted by
// expectation maximisation towards the nonparametric maximum likelihood. Beside them stands any share up to one half, as if it had been
// seen once, so that nothing is impossible.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <utility>
#include <vector>

namespace carina::v10 {

class ShareLaw {
public:
    friend struct CkptIO;
    double seen = 0.0; // places

    // `falling`: greater shares are never more frequent than smaller ones; every one of the grid then stands for any share up to it.
    // For places with up to `most` reads.
    ShareLaw(std::vector<double> grid, bool falling, int most) : grid_(std::move(grid)), falling_(falling), weight_(grid_.size(), 1.0 / (double)grid_.size()) { widen(most); }
    // From one half down to one in so many.
    static std::vector<double> down_to(double odds) {
        std::vector<double> grid;
        for (double x = 0.0; x > -std::log(odds); x -= 0.25) grid.push_back(1.0 / (1.0 + std::exp(-x)));
        return grid;
    }
    // Where a table keeps what is known of k of n reads.
    static size_t at(int k, int n) { return (size_t)n * (size_t)(n + 1) / 2 + (size_t)k; }
    int most() const { return most_; }
    void widen(int most) {
        if (most <= most_) return;
        most_ = most;
        given_.assign(at(0, most + 1) * width(), 0.0);
        for (int n = 0; n <= most; ++n) sets(n, &given_[at(0, n) * width()]);
    }

    // The chance that a given set of k of n reads shows the allele.
    double operator()(int k, int n) const {
        std::vector<double> room;
        return chance(row(n, room) + (size_t)k * width());
    }
    // The same for every k and n up to this many reads.
    std::vector<double> table(int most) const {
        std::vector<double> of, room;
        of.reserve(at(0, most + 1));
        for (int n = 0; n <= most; ++n) {
            const double* const given = row(n, room);
            for (int k = 0; k <= n; ++k) of.push_back(chance(given + (size_t)k * width()));
        }
        return of;
    }
    // Some way towards the likeliest frequencies, for so many places of every k and n. Returns their log-likelihood before.
    double fit(const std::vector<double>& places) {
        // Two steps of expectation maximisation tell where it is heading (Varadhan and Roland, Scand. J. Stat. 2008): a leap there is
        // taken if it is no worse than the first step.
        const std::vector<double> start = weight_;
        const double before = step(places);
        const std::vector<double> one = weight_;
        const double then = step(places);
        const std::vector<double> two = weight_;
        double first = 0.0, change = 0.0;
        for (size_t j = 0; j < start.size(); ++j) { first += squared(one[j] - start[j]); change += squared(two[j] - 2.0 * one[j] + start[j]); }
        if (!(change > 0.0)) return before;
        const double far = std::max(1.0, std::sqrt(first / change));
        double sum = 0.0;
        for (size_t j = 0; j < start.size(); ++j) sum += weight_[j] = std::max(start[j] + 2.0 * far * (one[j] - start[j]) + far * far * (two[j] - 2.0 * one[j] + start[j]), 0.01 * two[j]);
        for (double& w : weight_) w /= sum;
        if (step(places) < then) weight_ = two;
        return before;
    }

    double mean() const { return std::inner_product(grid_.begin(), grid_.end(), weight_.begin(), 0.0) * (falling_ ? 0.5 : 1.0); }
    // How frequent are shares above this one?
    double above(double share) const {
        double sum = 0.0;
        for (size_t j = 0; j < grid_.size(); ++j) if (grid_[j] > share) sum += weight_[j] * (falling_ ? 1.0 - share / grid_[j] : 1.0);
        return sum;
    }

private:
    static double squared(double x) { return x * x; }
    double step(const std::vector<double>& places) {
        std::vector<double> next(grid_.size(), 0.0);
        double nats = 0.0;
        seen = 0.0;
        for (size_t c = 0; c < places.size(); ++c) {
            if (!(places[c] > 0.0)) continue;
            const double* const p = &given_[c * width()];
            const double all = std::inner_product(weight_.begin(), weight_.end(), p, 0.0);
            seen += places[c];
            if (!(all > 0.0)) continue;
            nats += places[c] * std::log(all);
            for (size_t j = 0; j < next.size(); ++j) next[j] += places[c] / all * weight_[j] * p[j];
        }
        const double sum = std::accumulate(next.begin(), next.end(), 0.0);
        if (sum > 0.0) for (size_t j = 0; j < next.size(); ++j) weight_[j] = next[j] / sum;
        return nats;
    }

    std::vector<double> grid_;
    bool falling_;
    std::vector<double> weight_; // how frequent is each
    int most_ = -1;
    std::vector<double> given_; // for every k and n: the chance under each share of the grid, and under any up to one half
    size_t width() const { return grid_.size() + 1; }
    const double* row(int n, std::vector<double>& room) const {
        if (n <= most_) return &given_[at(0, n) * width()];
        room.resize((size_t)(n + 1) * width());
        sets(n, room.data());
        return room.data();
    }
    double chance(const double* p) const { return (seen * std::inner_product(weight_.begin(), weight_.end(), p, 0.0) + p[grid_.size()]) / (seen + 1.0); }
    // For given sets of 0 to n of n reads: the chance under a share f, f^k (1 - f)^(n - k); or under any up to f, which is the integral
    // of that from 0 to f, over f. Integration by parts leads from that for k to that for k - 1.
    void sets(int n, double* p) const {
        for (size_t j = 0; j <= grid_.size(); ++j) {
            const double f = j < grid_.size() ? grid_[j] : 0.5;
            const bool any = falling_ || j == grid_.size();
            double power = 1.0, others = 1.0, x = any ? 1.0 / (double)(n + 1) : 1.0; // f^k, (1 - f)^(n - k), and what f^k is multiplied with
            for (int k = 0; k <= n; ++k, power *= f) p[(size_t)k * width() + j] = power;
            for (int k = n; ; --k) {
                p[(size_t)k * width() + j] *= x;
                if (k == 0) break;
                others *= 1.0 - f;
                x = any ? ((double)(n - k + 1) * f * x + others) / (double)k : others;
            }
        }
    }
};

} // namespace carina::v10
