#pragma once
// What the qualities that a sequencer states for its bases are worth.
//
// Of a stated quality its decade is kept: four classes. How a base looks to the sequencer depends on the place: at weak places also
// right bases look bad, on many reads, and some errors look good on every read that shows them. So the classes of the bases that show
// one allele of a place are drawn from one of two urns (Polya's: what has been drawn becomes more likely), a good-looking and a
// bad-looking one. How often each is used differs between right bases at any place, errors that several reads repeat, and the right
// bases beside such errors. The urns and these shares are learned by expectation maximisation, the errors from alleles that several
// reads show although the reads split nowhere else in a way that fits.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <vector>

namespace carina::v10 {

using QualityCounts = std::array<uint16_t, 4>; // how many bases of each class
enum Bases : size_t { kRight, kBeside, kWrong }; // right ones at any place; right ones beside repeated errors; these errors

struct SeenQualities {
    std::array<std::map<QualityCounts, double>, 3> kinds; // of the bases that show one allele of a place
    std::array<double, 4> once{};                         // of errors that one read shows
    void see(Bases kind, const QualityCounts& n) { if (n != QualityCounts{}) kinds[kind][n] += 1.0; }
    void add(const SeenQualities& o) {
        for (size_t k = 0; k < 3; ++k) for (const auto& [n, times] : o.kinds[k]) kinds[k][n] += times;
        for (size_t q = 0; q < 4; ++q) once[q] += o.once[q];
    }
};

class QualityLaw {
public:
    friend struct CkptIO;
    // How much likelier (nats) are the qualities at a place if the bases that show an allele are errors than if it is a variant,
    // that is if these and the `others` are right?
    float doubt(const QualityCounts& shown, const QualityCounts& others) const {
        const int n = total(shown);
        if (n == 0 || !learned_) return 0.0f;
        QualityCounts all = others;
        for (size_t q = 0; q < 4; ++q) all[q] = (uint16_t)(all[q] + shown[q]);
        return (float)((n == 1 ? single(shown) + looks(kRight, others) : looks(kWrong, shown) + looks(kBeside, others)) - looks(kRight, all));
    }
    // The same for a place at which some reads err for certain, and the question is which.
    float doubt(const QualityCounts& shown) const {
        const int n = total(shown);
        return n == 0 || !learned_ ? 0.0f : (float)((n == 1 ? single(shown) : looks(kWrong, shown)) - looks(kBeside, shown));
    }

    void learn(const SeenQualities& seen) {
        auto kinds = seen.kinds;
        int most = 2;
        for (auto& kind : kinds) for (const auto& [n, times] : kind) most = std::max(most, total(n));
        for (auto& kind : kinds) for (size_t q = 0; q < 4; ++q) { QualityCounts two{}; two[q] = 2; kind[two] += 0.25; } // as if one place more, at which all look alike
        good_ = Urn(kinds[kRight]);
        bad_ = Urn(kinds[kWrong]);
        look_good_ = {0.9, 0.9, 0.1};
        for (double before = -HUGE_VAL, now = 0.0;; before = now) {
            good_.tabulate(most);
            bad_.tabulate(most);
            std::map<QualityCounts, double> from_good, from_bad;
            std::array<double, 3> good{}, all{};
            now = 0.0;
            for (size_t k = 0; k < 3; ++k) for (const auto& [n, times] : kinds[k]) {
                const double p = looks((Bases)k, n), g = times * std::exp(std::log(look_good_[k]) + good_(n) - p);
                from_good[n] += g;
                from_bad[n] += times - g;
                good[k] += g;
                all[k] += times;
                now += times * p;
            }
            if (now - before < 1.0) break; // nats, over all places
            for (size_t k = 0; k < 3; ++k) look_good_[k] = (good[k] + 0.5) / (all[k] + 1.0);
            good_.fit(from_good);
            bad_.fit(from_bad);
        }
        const auto usual = bad_.shares();
        const double all = seen.once[0] + seen.once[1] + seen.once[2] + seen.once[3];
        for (size_t q = 0; q < 4; ++q) once_[q] = (seen.once[q] + usual[q]) / (all + 1.0);
        learned_ = true;
    }

    // Shares of bases of the best class: among those that look good, that look bad, and among errors of single reads; and how
    // many look good of the right bases, of those beside repeated errors, and of these errors.
    std::array<double, 6> summary() const { return {good_.shares()[3], bad_.shares()[3], once_[3], look_good_[kRight], look_good_[kBeside], look_good_[kWrong]}; }

private:
    class Urn {
    public:
        friend struct CkptIO;
        std::array<double, 4> balls{2.5, 2.5, 2.5, 2.5};
        Urn() { tabulate(0); }
        explicit Urn(const std::map<QualityCounts, double>& seen) {
            std::array<double, 4> n{};
            double all = 0.0;
            for (const auto& [v, times] : seen) for (size_t q = 0; q < 4; ++q) { n[q] += times * v[q]; all += times * v[q]; }
            for (size_t q = 0; q < 4; ++q) balls[q] = 10.0 * n[q] / all; // the fit goes on from here
        }
        double sum() const { return balls[0] + balls[1] + balls[2] + balls[3]; }
        std::array<double, 4> shares() const { auto p = balls; for (double& x : p) x /= sum(); return p; }
        // ln chance of these classes in one order
        double operator()(const QualityCounts& n) const {
            double p = -drawn(4, total(n));
            for (size_t q = 0; q < 4; ++q) p += drawn(q, n[q]);
            return p;
        }
        void tabulate(int most) {
            for (size_t q = 0; q < 5; ++q) {
                table_[q].assign((size_t)most + 1, 0.0);
                for (int k = 1; k <= most; ++k) table_[q][(size_t)k] = table_[q][(size_t)k - 1] + std::log((q < 4 ? balls[q] : sum()) + k - 1);
            }
        }
        // One step towards the likeliest urn (Minka's fixed point).
        void fit(const std::map<QualityCounts, double>& seen) {
            std::array<std::vector<double>, 5> more; // places with more than k bases of a class, or in all
            auto count = [&](size_t q, int n, double times) { if ((int)more[q].size() < n) more[q].resize((size_t)n, 0.0); for (int k = 0; k < n; ++k) more[q][(size_t)k] += times; };
            for (const auto& [n, times] : seen) { count(4, total(n), times); for (size_t q = 0; q < 4; ++q) count(q, n[q], times); }
            auto slope = [&](size_t q, double x) { double s = 0.0; for (size_t k = 0; k < more[q].size(); ++k) s += more[q][k] / (x + (double)k); return s; };
            const double all = slope(4, sum());
            for (size_t q = 0; q < 4; ++q) balls[q] = std::max(1e-6, balls[q] * slope(q, balls[q]) / all);
        }

    private:
        std::array<std::vector<double>, 5> table_; // ln of rising factorials
        double drawn(size_t q, int n) const {
            const auto& t = table_[q];
            if (n < (int)t.size()) return t[(size_t)n];
            const double x = q < 4 ? balls[q] : sum();
            return std::lgamma(x + n) - std::lgamma(x);
        }
    };
    static int total(const QualityCounts& n) { return (int)n[0] + n[1] + n[2] + n[3]; }
    double looks(Bases kind, const QualityCounts& n) const { return either(std::log(look_good_[kind]) + good_(n), std::log1p(-look_good_[kind]) + bad_(n)); }
    double single(const QualityCounts& n) const { for (size_t q = 0; q < 4; ++q) if (n[q] > 0) return std::log(once_[q]); return 0.0; }
    static double either(double x, double y) { const double m = std::max(x, y); return m + std::log(std::exp(x - m) + std::exp(y - m)); }
    bool learned_ = false;
    Urn good_, bad_;
    std::array<double, 4> once_{0.25, 0.25, 0.25, 0.25};
    std::array<double, 3> look_good_{0.5, 0.5, 0.5};
};

} // namespace carina::v10
