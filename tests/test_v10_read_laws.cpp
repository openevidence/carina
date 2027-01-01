// The laws that tell what is in the reads from what the sequencer did to them, each against data made up by its own rules.
#include "carina/v10/aln_pieces.hpp"
#include "carina/v10/hap_ec.hpp"
#include "carina/v10/overlap_law.hpp"
#include "carina/v10/read_choice.hpp"
#include "carina/v10/read_breaks.hpp"
#include "carina/v10/read_placements.hpp"
#include "carina/v10/shown_versions.hpp"
#include "carina/v10/site_law.hpp"

#include <algorithm>
#include <array>
#include <functional>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <unordered_set>
#include <string>
#include <tuple>
#include <vector>
#include <unistd.h>

using namespace carina::v10;
namespace {

int failed = 0;
void check(bool ok, const std::string& what) {
    std::cout << (ok ? "PASS " : "FAIL ") << what << "\n";
    failed += !ok;
}
std::string num(double x) { std::ostringstream s; s << x; return s.str(); }

AlleleCounts counts(int k, int n) { return {(uint16_t)k, (uint16_t)n}; }

// Places of a genome seen by about 30 reads: variants (with and without others in reach), errors that many reads repeat, errors that a
// few do, and errors of single reads.
struct Sample { double linked, alone, often, rarely, share_of_variants, share_of_errors; };
SiteLaw learned(const Sample& s, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0, 1);
    SiteCounts c;
    auto draw = [&](double f, int n) { int k = 0; for (int i = 0; i < n; ++i) k += U(rng) < f; return counts(std::min(k, n - k), n); };
    auto depth = [&] { return 26 + (int)(U(rng) * 9); };
    c.see(0, 30, 3000000);
    for (int i = 0; i < 20000; ++i) c.see(1, 30);
    auto place = [&](double f, int others, double nats) { const auto x = draw(f, depth()); c.see(x.shown, x.reads); if (x.shown > 1) c.see_company(x, others, nats); };
    for (int i = 0; i < s.linked; ++i) { const double u = U(rng); place(s.share_of_variants, u < 0.05 ? 1 : u < 0.12 ? 2 : 3, 20.0 + 40.0 * U(rng)); }
    for (int i = 0; i < s.alone; ++i) place(s.share_of_variants, 0, 0.0);
    for (int i = 0; i < s.often + s.rarely; ++i) { const bool chance = U(rng) < 0.1; place(i < s.often ? s.share_of_errors : 0.05 + 0.2 * U(rng), chance, chance ? -std::log(1.0 - U(rng)) : 0.0); }
    SiteLaw law;
    law.learn(c);
    law.learn_company(c);
    return law;
}

void variants_and_repeated_errors() {
    const auto human = learned({14000, 40, 60, 100, 0.45, 0.12}, 1), bacterium = learned({60, 3, 1300, 20000, 0.35, 0.2}, 2), nothing = learned({0, 0, 20, 100, 0.45, 0.2}, 3);
    check(human.evidence(counts(14, 30), 3, 20.0) > 5.0, "an allele that half of the reads show, and that splits them as another place does, is a variant");
    check(human.evidence(counts(14, 30)) > 0.0, "in a genome with many variants also one without company is " + num(human.evidence(counts(14, 30))));
    check(human.evidence(counts(3, 30)) < 0.0, "a tenth of the reads without company are not");
    check(bacterium.evidence(counts(6, 30)) < 0.0, "a fifth of the reads are none in a bacterium " + num(bacterium.evidence(counts(6, 30))));
    check(bacterium.evidence(counts(6, 30), 2, 25.0) > 0.0, "with company they are");
    check(nothing.evidence(counts(14, 30)) < 0.0, "where nothing varies, half of the reads are an error too " + num(nothing.evidence(counts(14, 30))));
    check(bacterium.evidence(counts(6, 30)) < bacterium.evidence(counts(12, 30)), "what is often seen of errors is weaker evidence than what is not");
    check(bacterium.evidence(counts(6, 30), 2, 4.0) > bacterium.evidence(counts(6, 30), 1, 2.0), "a second place that fits is evidence too");
    const double found = human.variants_alone() / human.variants() * 14040.0;
    check(found > 10.0 && found < 400.0, "40 variants without company among 14,040: estimated " + num(found));
    check(human.evidence(counts(10, 30), 0, 0.0, 8.0) < human.evidence(counts(10, 30), 0, 0.0, 0.0), "reads that err much are weaker evidence");
    double before = -HUGE_VAL;
    bool rising = true;
    for (int k = 1; k <= 15; ++k) { const double x = -bacterium.error(counts(k, 30)); rising &= x >= before; before = x; }
    check(rising, "of two alleles errors never explain the more frequent one better");

    // Errors that seem to fit another place, or two or three, as often as chance has it: hardly any is taken for a variant.
    std::mt19937_64 rng(4);
    std::uniform_real_distribution<double> U(0, 1);
    size_t errors = 0, taken = 0;
    for (int i = 0; i < 100000; ++i) {
        const double f = 0.05 + 0.2 * U(rng);
        int k = 0, others = 0;
        for (int r = 0; r < 30; ++r) k += U(rng) < f;
        double nats = 0.0;
        while (U(rng) < 0.1) { ++others; nats -= std::log(1.0 - U(rng)); }
        if (k < 2 || k > 15) continue;
        ++errors;
        taken += bacterium.evidence(counts(k, 30), others, nats) > 0.0;
    }
    check(taken * 1000 < errors, "repeated errors taken for variants: " + std::to_string(taken) + " of " + std::to_string(errors));
}

// Of the shares of the reads that show an allele: the chances are the integrals they stand for, for any number of reads, and what is
// fitted explains places at least as well as the law they were drawn from.
void shares() {
    using carina::v10::ShareLaw;
    auto integral = [](int k, int n, double f) { double sum = 0.0; constexpr int steps = 20000; for (int i = 0; i < steps; ++i) { const double x = f * (i + 0.5) / steps; sum += std::exp(k * std::log(x) + (n - k) * std::log1p(-x)); } return std::log(sum / steps); };
    double worst = 0.0;
    for (const auto& [k, n, f] : std::vector<std::tuple<int, int, double>>{{0, 30, 0.5}, {3, 30, 0.1}, {15, 30, 0.5}, {2, 20, 0.01}, {10, 25, 0.3}, {40, 90, 0.4}}) {
        ShareLaw falling({f}, true, 40), fixed({f}, false, 40);
        falling.seen = fixed.seen = 1e30; // nothing beside the one share
        worst = std::max({worst, std::abs(std::log(falling(k, n)) - integral(k, n, f)), std::abs(std::log(fixed(k, n)) - k * std::log(f) - (n - k) * std::log1p(-f))});
    }
    check(worst < 1e-4, "chances of given sets of reads, off by at most " + num(worst) + " nats");
    std::mt19937_64 rng(8);
    std::uniform_real_distribution<double> U(0, 1);
    constexpr int n = 30;
    std::vector<double> places(ShareLaw::at(0, 65), 0.0);
    const double most = ShareLaw::down_to(3.0)[3]; // 0.32
    for (int i = 0; i < 50000; ++i) { const double f = most * U(rng); int k = 0; for (int r = 0; r < n; ++r) k += U(rng) < f; ++places[ShareLaw::at(k, n)]; }
    double truth = 0.0;
    for (int k = 0; k <= n; ++k) truth += places[ShareLaw::at(k, n)] * integral(k, n, most);
    ShareLaw law(ShareLaw::down_to(1e5), true, 64);
    double before = -HUGE_VAL, now = law.fit(places);
    int steps = 1;
    bool rising = true;
    for (; now - before > 0.1; ++steps) { before = now; now = law.fit(places); rising &= now > before - 1e-6; }
    check(rising && now > truth - 1.0 && steps < 200 && std::abs(law.above(0.5 * most) - 0.5) < 0.05, "any share up to a third: likelihood against that of the truth " + num(now - truth) + " nats after " + std::to_string(steps) + " steps");
}

// What is skipped because it cannot fit must not fit.
void skipping_is_exact() {
    std::mt19937_64 rng(5);
    std::uniform_real_distribution<double> U(0, 1);
    const auto law = learned({60, 3, 1300, 20000, 0.35, 0.2}, 7);
    size_t pairs = 0, skipped = 0, wrong = 0, fitting = 0;
    for (int t = 0; t < 4000; ++t) {
        const int n = 8 + (int)(U(rng) * 80);
        const size_t words = (size_t)n / 64 + 1;
        std::vector<uint64_t> over[2], with[2];
        std::vector<double> rate((size_t)n);
        for (double& r : rate) r = 1.5 * (U(rng) + U(rng) - 1.0);
        for (int x = 0; x < 2; ++x) { over[x].assign(words, 0); with[x].assign(words, 0); }
        const double f = 0.05 + 0.45 * U(rng), tie = U(rng) < 0.5 ? 1.0 : U(rng);
        for (int r = 0; r < n; ++r) {
            const uint64_t bit = 1ULL << (r % 64);
            const bool a = U(rng) < f, b = U(rng) < tie ? a : U(rng) < f;
            if (U(rng) < 0.9) { over[0][(size_t)r / 64] |= bit; if (a) with[0][(size_t)r / 64] |= bit; }
            if (U(rng) < 0.9) { over[1][(size_t)r / 64] |= bit; if (b) with[1][(size_t)r / 64] |= bit; }
        }
        AlleleReads s[2];
        bool empty = false;
        for (int x = 0; x < 2; ++x) {
            AlleleCounts c;
            for (size_t w = 0; w < words; ++w) { c.reads = (uint16_t)(c.reads + std::popcount(over[x][w])); c.shown = (uint16_t)(c.shown + std::popcount(with[x][w])); }
            c.doubt = (float)(6.0 * (U(rng) - 0.5));
            empty |= c.shown == 0;
            s[x] = {with[x].data(), over[x].data(), 0.3 * (U(rng) - 0.5), c.doubt, law.rarity(c)};
        }
        if (empty) continue;
        const double all = law.fits(s[0], s[1], rate, -HUGE_VAL), needed = 12.0 * U(rng), quick = law.fits(s[0], s[1], rate, needed);
        ++pairs;
        skipped += quick == -HUGE_VAL && all != -HUGE_VAL;
        fitting += all > needed;
        wrong += (all > needed) ? quick != all : quick > needed;
    }
    check(wrong == 0 && skipped > pairs / 10 && fitting > pairs / 50, "pairs of places that cannot fit are skipped, none that fits: " + num((double)pairs) + " pairs, " + num((double)skipped) + " skipped, " + num((double)fitting) + " fit, " + num((double)wrong) + " wrong");
    // Of two alleles that no more than one in eight reads show, two reads have to show both.
    double most = -HUGE_VAL;
    for (int trial = 0; trial < 200000; ++trial) {
        const int n = 16 + (int)(U(rng) * 240);
        const size_t words = (size_t)n / 64 + 1;
        std::vector<double> rate((size_t)n);
        for (double& r : rate) r = 1.5 * (U(rng) + U(rng) - 1.0);
        std::vector<int> order((size_t)n);
        std::iota(order.begin(), order.end(), 0);
        std::shuffle(order.begin(), order.end(), rng);
        const int a = 2 + (int)(U(rng) * (n / 8 - 1)), b = 2 + (int)(U(rng) * (n / 8 - 1)), both = (int)(U(rng) * 2);
        std::vector<uint64_t> over(words, 0), with[2] = {std::vector<uint64_t>(words, 0), std::vector<uint64_t>(words, 0)};
        auto put = [](std::vector<uint64_t>& v, int r) { v[(size_t)r / 64] |= 1ULL << (r % 64); };
        for (int r = 0; r < n; ++r) put(over, r);
        for (int k = 0; k < a; ++k) put(with[0], order[(size_t)k]);
        for (int k = 0; k < b; ++k) put(with[1], order[(size_t)(a - both + k)]);
        const AlleleCounts c{(uint16_t)b, (uint16_t)n, 0.0f, 0};
        most = std::max(most, law.fits({with[0].data(), over.data(), 0.0, 0.0f, 0.0}, {with[1].data(), over.data(), 0.0, 0.0f, law.rarity(c)}, rate, -HUGE_VAL));
    }
    check(most < std::log(3.0 * 350.0), "two rare alleles that share a read at most fit by no more than " + num(most) + " nats, which counts for no read as long as an alignment has to be");
}

void qualities() {
    std::mt19937_64 rng(11);
    std::uniform_real_distribution<double> U(0, 1);
    SeenQualities seen;
    auto draw = [&](const std::array<double, 4>& p, int n) { QualityCounts q{}; for (int i = 0; i < n; ++i) { double u = U(rng); size_t k = 0; while (k < 3 && u >= p[k]) u -= p[k++]; ++q[k]; } return q; };
    const std::array<double, 4> good{0.02, 0.08, 0.2, 0.7}, bad{0.5, 0.35, 0.13, 0.02};
    for (int i = 0; i < 20000; ++i) {
        seen.see(kRight, draw(U(rng) < 0.98 ? good : bad, 30));
        seen.see(kBeside, draw(U(rng) < 0.85 ? good : bad, 20));
        seen.see(kWrong, draw(U(rng) < 0.03 ? good : bad, 2 + (int)(4 * U(rng))));
        seen.once[0] += 0.5; seen.once[1] += 0.35; seen.once[2] += 0.13; seen.once[3] += 0.02;
    }
    QualityLaw law;
    const QualityCounts ten_good{0, 0, 2, 8}, five_bad{3, 2, 0, 0}, rest{0, 2, 4, 14}, bad_rest{12, 6, 2, 0};
    check(law.doubt(five_bad, rest) == 0.0f && law.doubt(five_bad) == 0.0f, "before anything is learned qualities say nothing");
    law.learn(seen);
    check(law.doubt(ten_good, rest) < -3.0f, "bases that look good are no errors " + num(law.doubt(ten_good, rest)));
    check(law.doubt(five_bad, rest) > 5.0f, "bases that look bad beside good ones are " + num(law.doubt(five_bad, rest)));
    check(law.doubt(five_bad, bad_rest) < law.doubt(five_bad, rest) - 3.0f, "less so where all bases look bad");
    check(law.doubt(QualityCounts{0, 2, 8, 30}, rest) > -12.0f, "but errors can look good on all reads, so there is an end to it: " + num(law.doubt(QualityCounts{0, 2, 8, 30}, rest)));
    SeenQualities none;
    for (int i = 0; i < 5000; ++i) { none.see(kRight, {0, 0, 0, 30}); none.see(kBeside, {0, 0, 0, 24}); none.see(kWrong, {0, 0, 0, 3}); none.once[3] += 1.0; }
    law.learn(none);
    const auto d = law.doubt(QualityCounts{0, 0, 0, 11}, QualityCounts{0, 0, 0, 19});
    check(std::abs(d) < 0.1f, "where no qualities are stated they say nothing: " + num(d));
}

void breaks() {
    struct Aln { int32_t u_beg, u_end, v_beg, v_end, v_len; uint32_t v = 0; uint8_t rc = 0; };
    std::mt19937_64 rng(11);
    auto uniform = [&] { return (double)(rng() >> 11) * 0x1.0p-53; }; // portable across libstdc++ and libc++
    auto place = [](int others, int here, int turns = 0, int window = 63) { return ReadBreak{0, 0, others, here - others, 0, turns, 0, 0, window}; };
    struct Judged { BreakLaw law; int wrong = 0, missed = 0, right = 0, cut = 0; }; // of the wrong reads those that are kept; right ones that are cut
    // Reads of 8 kb over a genome of so many places, 63 runs wide. Each read is wrong so many times per run, at a rate that differs from
    // place to place; and so many times per run two copies differ, with any division of the reads or mostly with few on one side.
    auto sample = [&](int places, double depth, double wrong_per_run, double copies_per_run, double looked_at = 1.0, bool skewed = false) {
        constexpr int kWindow = 63, kLength = 127; // runs, places of a read
        const int reads = (int)(depth * places / kLength);
        std::vector<int> start;
        std::vector<std::vector<int>> over((size_t)places);
        for (int r = 0; r < reads; ++r) {
            start.push_back((int)(rng() % (uint64_t)(places - kLength)));
            for (int p = 0; p < kLength; ++p) over[(size_t)(start.back() + p)].push_back(r);
        }
        std::vector<std::vector<ReadBreak>> seen((size_t)reads);
        std::vector<std::pair<ReadBreak, bool>> all;
        for (int p = 0; p < places; ++p) {
            auto& at = over[(size_t)p];
            const int m = (int)at.size();
            if (m < 2) continue;
            const bool copies = uniform() < copies_per_run * kWindow;
            const double rate = std::min(1.0, -std::log(1.0 - uniform()) * wrong_per_run * kWindow);
            int part = 0;
            if (copies) part = skewed ? (int)std::pow((double)m, uniform()) : 1 + (int)(uniform() * (m - 1));
            else for (int k = 0; k < m; ++k) part += uniform() < rate;
            if (part == 0 || part >= m) continue;
            for (int i = m; i > 1; --i) std::swap(at[(size_t)(i - 1)], at[(size_t)(rng() % (uint64_t)i)]);
            for (int i = 0; i < m; ++i) {
                ReadBreak b = place(i < part ? part - 1 : m - part - 1, m - 1);
                b.near_end = std::min(p - start[(size_t)at[(size_t)i]], start[(size_t)at[(size_t)i]] + kLength - 1 - p) * kWindow < 350;
                seen[(size_t)at[(size_t)i]].push_back(b);
                all.push_back({b, !copies && i < part});
            }
        }
        Judged j;
        for (const auto& s : seen) if (uniform() < looked_at) j.law.see(kLength * kWindow, 350, s);
        j.law.learn(0.5 * depth);
        for (const auto& [b, wrong] : all) { ++(wrong ? j.wrong : j.right); j.missed += wrong && !j.law.wrong(b); j.cut += !wrong && j.law.wrong(b); }
        return j;
    };
    auto say = [&](const Judged& j) { return num(j.wrong) + " wrong reads, " + num(j.missed) + " of them kept, " + num(j.cut) + " of " + num(j.right) + " right ones cut"; };
    const auto precise = sample(50000, 30.0, 1e-6, 1e-6), noisy = sample(10000, 40.0, 1e-4, 1e-6), dense = sample(2000, 300.0, 5e-5, 1e-6, 0.2), thin = sample(50000, 3.0, 1e-6, 1e-5);
    check(precise.wrong > 40 && precise.missed == 0 && 20 * precise.cut <= precise.wrong, "precise reads: " + say(precise));
    check(noisy.wrong > 2000 && 50 * noisy.missed <= noisy.wrong && 50 * noisy.cut <= noisy.wrong, "reads with many artefacts: " + say(noisy));
    check(dense.wrong > 1000 && 20 * dense.missed <= dense.wrong && 20 * dense.cut <= dense.wrong, "300 of them at a place: " + say(dense));
    check(4 * thin.cut < thin.right, "where only a few reads are, being alone says little: " + say(thin));
    for (const bool skewed : {false, true}) {
        const auto repeats = sample(50000, 30.0, 1e-7, 1e-4, 1.0, skewed);
        check(repeats.right > 5000 && 100 * repeats.cut < repeats.right, std::string("where nearly all breaks are differences between copies") + (skewed ? ", mostly of few reads" : "") + ", they are left alone: " + say(repeats));
    }
    std::vector<ReadBreak> some;
    for (int k = 0; k < 40; ++k) some.push_back(place(k % 5, 6 + k));
    BreakLaw forward, reversed;
    for (size_t k = 0; k < some.size(); ++k) { forward.see(8000, 350, {some[k]}); reversed.see(8000, 350, {some[some.size() - 1 - k]}); }
    forward.learn(10.0);
    reversed.learn(10.0);
    check(forward.per_million() == reversed.per_million(), "the order in which places are seen does not matter");
    BreakLaw nothing;
    nothing.learn(10.0);
    check(!nothing.wrong(place(0, 1)) && !nothing.wrong(place(1, 3)), "before anything is seen a lone read is not cut");

    std::vector<Aln> alns;
    for (int i = 0; i < 12; ++i) alns.push_back({0, 6000 + i, 2000, 8000 + i, 15000});              // the first 6 kb of a chimera
    for (int i = 0; i < 5; ++i) alns.push_back({6000 - i, 10000, 4000 - i, 8000, 15000});           // and the rest
    std::vector<ReadBreak> found;
    const std::vector<int32_t> no_seeds;
    find_breaks(alns, alns.size(), 10000, 31, 31, 350, no_seeds, found);
    auto part = confirmed_part(alns, alns.size(), 10000, found, precise.law);
    check(found.size() == 1 && found[0].here() == 12 && part.first == 0 && part.second >= 5996 && part.second <= 6011, "a chimera is cut to the piece of which other reads show most: " + num(part.first) + "-" + num(part.second));
    alns.push_back({1000, 9000, 1000, 9000, 9500});
    find_breaks(alns, alns.size(), 10000, 31, 31, 350, no_seeds, found);
    part = confirmed_part(alns, alns.size(), 10000, found, precise.law);
    check(part.first == 0 && part.second == 10000 && found.size() == 3 && found[1].others == 1, "where artefacts are rare, one other read that goes on is enough to keep it whole");
    check(dense.law.wrong(place(2, 60)) && !dense.law.wrong(place(30, 60)), "where they are frequent, two others may be so by chance, but not half of all");

    // A read that turns after 5 kb: thirty others lie over both halves and go straight on; two turn 20 runs before and after it.
    alns.clear();
    for (uint32_t v = 0; v < 30; ++v) for (uint8_t rc : {0, 1}) alns.push_back(rc ? Aln{5060, 10000, 7000, 11940, 15000, v, 1} : Aln{0, 5000 - (int)v, 3000, 8000 - (int)v, 15000, v, 0});
    for (uint32_t v = 30; v < 32; ++v) alns.push_back({0, 10000, 0, 10040, 10040, v, 0});
    find_breaks(alns, alns.size(), 10000, 31, 31, 350, no_seeds, found);
    check(found.size() == 1 && found[0].turns == 30 && found[0].others == 2 && found[0].here() == 32, "a turn is one place, seen by all that lie over both halves: " + num(found.size()) + " places, " + num(found[0].turns) + " turns, " + num(found[0].others) + " others");
    auto across = alns; // where the sequence at the turn is its own reverse complement, the alignments of both halves reach over it
    for (auto& a : across) if (a.v < 30) { if (a.rc) { a.u_beg -= 200; a.v_beg -= 200; } else { a.u_end += 200; a.v_end += 200; } }
    find_breaks(across, across.size(), 10000, 31, 31, 350, no_seeds, found);
    check(found.size() == 1 && found[0].turns == 30 && found[0].others == 2 && found[0].first > 4980 && found[0].last < 5080, "and only what reaches over all of it goes on: " + num(found[0].others) + " others, cut at " + num(found[0].first) + "-" + num(found[0].last));
    find_breaks(alns, alns.size(), 10000, 31, 31, 350, no_seeds, found);
    // The two that turn with it were aligned; of 300 others that go straight on, of 18 more that turn and of some that end before or
    // are not known to stop here, only seeds are known: one every 60 runs or so.
    ReadBreak many = found[0];
    auto unaligned = [&](int32_t u_beg, int32_t u_end, int32_t v_beg, int32_t v_len, int32_t gap_from = 0, int32_t gap_to = 0, int32_t lost = 0) {
        const int32_t first = u_beg + (int32_t)(rng() % 60);
        count_unaligned(many, [&](const auto& visit) { for (int32_t u = first; u + 31 <= u_end; u += 60) if (u + 31 <= gap_from || u >= gap_to) visit(u, v_beg + u - u_beg + (u >= gap_to ? lost : 0)); }, v_len, 31, 350, seeds_follow);
    };
    for (int i = 0; i < 18; ++i) unaligned(100, 9900, 100, 10040);
    for (int i = 0; i < 300; ++i) unaligned(0, 5000 - i % 40, 3000, 15000);
    for (int i = 0; i < 50; ++i) unaligned(0, 4900, 5000, 9950);           // its last bases are there
    for (int i = 0; i < 50; ++i) unaligned(0, 3000, 5000, 15000);          // stops elsewhere
    check(many.others == 20 && many.here() == 350, "reads that were not aligned count by their seeds: " + num(many.others) + " of " + num(many.here()) + " turn");
    const int ends = many.ending;
    unaligned(0, 10000, 0, 10040, 4900, 6000); // the sequence in between is not its own
    unaligned(0, 10000, 3000, 15000, 4900, 5150, 130); // both sides are its own, but this read has lost 130 runs in between
    check(many.others == 20 && many.ending == ends + 2, "one whose seeds go on only far behind the place, or where the other read has more in between, does not go on there");
    ReadBreak sharp{5000, 5000, 0, 0, 0, 0, 5000, 5000};
    count_unaligned(sharp, [](const auto& visit) { for (int32_t u = 4969; u > 3000; u -= 60) visit(u, u + 2000); }, 15000, 31, 350, seeds_follow);
    check(sharp.others == 0 && sharp.ending == 1, "nor does one whose last seed ends just there");
    // 300 reads at a place, of which a fifth turns somewhere; and forty, of which a fiftieth does. Every read is seen with its breaks.
    BreakLaw organelle, chromosome;
    for (int r = 0; r < 4000; ++r) {
        std::vector<ReadBreak> of_organelle, of_chromosome;
        if (r % 5 == 0) of_organelle.push_back(place((int)std::poisson_distribution<>(2.7)(rng), 300, 50));
        if (r % 50 == 0) of_chromosome.push_back(place(0, 40, 40));
        organelle.see(6000, 350, of_organelle);
        chromosome.see(6000, 350, of_chromosome);
    }
    organelle.learn(20.0);
    chromosome.learn(20.0);
    BreakLaw adapters; // at the end of every read, and one in twenty turns
    for (int r = 0; r < 4000; ++r) {
        std::vector<ReadBreak> of_read{place(0, 40)};
        of_read[0].near_end = true;
        if (r % 20 == 0) of_read.push_back(place(0, 40, 40));
        adapters.see(3000, 350, of_read);
    }
    adapters.learn(20.0);
    check(adapters.wrong(place(0, 40, 40)), "a read that turns is cut also where most reads have an adapter at an end");
    part = confirmed_part(alns, alns.size(), 10000, found, organelle);
    check(part.second - part.first < 5050, "two others turn with it by chance where reads turn every 45 bases: " + num(part.second - part.first) + " runs are left");
    check(organelle.wrong(place(6, 300, 50)) && !organelle.wrong(place(150, 300, 50)) && !organelle.wrong(place(299, 300, 1)) && chromosome.wrong(place(1, 40, 39)) && !chromosome.wrong(place(20, 40, 20)) && !chromosome.wrong(place(38, 39, 1)), "a true palindrome is kept, on both haplotypes or on one: " + num(chromosome.per_million()[2]) + " and " + num(organelle.per_million()[2]) + " turns per million runs");
}

void placements() {
    std::mt19937_64 rng(17);
    auto genome = [&](size_t n) { carina::RLESeq s; char last = 0; while (s.bases.size() < n) { const char b = "ACGT"[rng() % 4]; if (b == last) continue; s.bases += last = b; s.runs.push_back(1); } return s; };
    auto with_errors = [&](const carina::RLESeq& s, double rate) { carina::RLESeq r = s; for (size_t i = 1; i + 1 < r.bases.size(); ++i) if ((double)(rng() % 100000) < 1e5 * rate) for (char b : {'A', 'C', 'G', 'T'}) if (b != r.bases[i - 1] && b != r.bases[i + 1] && b != r.bases[i]) { r.bases[i] = b; break; } return r; };
    auto straight = [](int32_t u, int32_t v, int32_t n) { carina_ext::FastAln a; a.u_beg = u; a.u_end = u + n; a.v_beg = v; a.v_end = v + n; a.cigar = {(uint32_t)n << 2}; return a; };
    const auto home = genome(20000);
    auto other = genome(8000);
    std::copy(home.bases.begin() + 9000, home.bases.begin() + 10300, other.bases.begin() + 3000); // a copy of 1.3 kb
    const auto read = with_errors(home, 0.02);
    std::vector<ReadPlacement> from(2);
    from[0].add(home, 0, read, false, straight(0, 0, 20000));
    from[1].add(other, 0, read, false, straight(3000, 9000, 1300));
    PlacementOdds odds;
    odds.judge(from, 4e6, 0.02);
    check(odds.odds_at(9500, 0) > 15.0 && odds.odds_at(9500, 1) < -15.0, "a read with 400 errors is from where all of it fits, not from a copy of a part: " + num(odds.odds_at(9500, 0)));

    // the same read on the other strand
    auto turned = [](const carina::RLESeq& s) { carina::RLESeq r; for (size_t i = s.bases.size(); i-- > 0;) { r.bases += carina::revcomp(std::string(1, s.bases[i])); r.runs.push_back(s.runs[i]); } return r; };
    std::vector<ReadPlacement> back(2);
    back[0].add(turned(home), 0, turned(read), true, straight(0, 0, 20000));
    back[1].add(turned(other), 0, turned(read), true, straight(3700, 9700, 1300));
    PlacementOdds odds_back;
    odds_back.judge(back, 4e6, 0.02);
    bool same = odds.stretches() == odds_back.stretches();
    for (size_t b = 0; same && b < odds.stretches(); ++b) for (size_t p = 0; p < 2; ++p) same &= odds.stretch(b) == odds_back.stretch(b) && (odds.odds(b, p) == odds_back.odds(b, p) || std::abs(odds.odds(b, p) - odds_back.odds(b, p)) < 6.0);
    check(same, "on either strand the odds are the same but for how neighbouring errors are grouped");

    std::vector<ReadPlacement> halves(2);
    halves[0].add(home, 0, read, false, straight(0, 0, 9000));
    halves[1].add(home, 0, read, false, straight(9000, 9000, 11000));
    odds.judge(halves, 4e6, 0.02);
    check(odds.odds_at(4000, 0) > 15.0 && odds.odds_at(15000, 1) > 15.0, "each half of a read that fits two places half and half counts there");

    std::vector<ReadPlacement> twins(2);
    for (auto& t : twins) t.add(home, 0, read, false, straight(0, 0, 20000));
    odds.judge(twins, 4e6, 0.02);
    check(std::abs(odds.odds_at(100, 0)) < 1e-9 && std::abs(odds.odds_at(19000, 1)) < 1e-9, "a read that fits two places as well is from either with even odds");
    twins[0].prior = 8.0;
    twins[1].prior = -8.0;
    odds.judge(twins, 4e6, 0.02);
    check(std::abs(odds.odds_at(100, 0) - 16.0) < 1e-3, "unless its parent is known");

    std::vector<ReadPlacement> open(2); // the second place has a doubtful stretch in between, on which it says nothing
    open[0].add(home, 0, read, false, straight(0, 0, 20000));
    open[1].add(home, 0, read, false, straight(0, 0, 5000));
    open[1].add(home, 0, read, false, straight(6000, 6000, 14000));
    odds.judge(open, 4e6, 0.02);
    check(std::abs(odds.odds_at(5500, 1)) < 1e-6 && std::abs(odds.odds_at(12000, 1)) < 1e-6, "a stretch that a placement leaves open counts neither for nor against it");

    carina_ext::FastAln a;
    a.u_beg = 10; a.v_beg = 5; a.cigar = {100u << 2, 7u << 2 | 1u, 50u << 2, 9u << 2 | 2u, 60u << 2};
    a.u_end = 10 + 219; a.v_end = 5 + 217;
    bool whole = true;
    for (int32_t cut = 1; cut < 230; ++cut) {
        const auto x = part_of(a, 0, cut), y = part_of(a, cut, 400);
        int32_t u = 0, v = 0;
        for (const auto* p : {&x, &y}) for (const uint32_t c : p->cigar) { if ((c & 3u) != 1u) u += (int32_t)(c >> 2); if ((c & 3u) != 2u) v += (int32_t)(c >> 2); }
        whole &= u == 219 && v == 217 && (x.cigar.empty() || y.cigar.empty() || (x.v_end == y.v_beg && x.u_end == y.u_beg)) && (x.cigar.empty() || (x.u_beg == 10 && x.v_beg == 5)) && (y.cigar.empty() || (y.u_end == a.u_end && y.v_end == a.v_end));
    }
    check(whole, "the two parts of an alignment make up the whole, wherever it is cut");
}

void overlaps() {
    std::mt19937_64 rng(29);
    std::uniform_real_distribution<double> U(0, 1);
    auto edge = [](int32_t n, int subs, int gaps) { OvlEdge e; e.u_end = n; e.v_end = n; e.n_sub = (uint16_t)subs; e.n_gap = (uint16_t)gaps; return e; };
    auto count = [&](double mean) { int k = 0; for (double p = std::exp(-mean), u = U(rng); u > p && k < 1000; u -= p, ++k, p *= mean / (double)k) {} return k; };
    std::vector<OvlEdge> clean, noisy;
    for (int i = 0; i < 50000; ++i) {
        const int32_t n = 1000 + (int32_t)(rng() % 15000);
        const bool alone = U(rng) < 0.01; // where few reads are, errors stay
        clean.push_back(edge(n, count(n * (alone ? 3e-4 : 1e-6)), count(n * (alone ? 6e-4 : 1.5e-5))));
        noisy.push_back(edge(n, count(n * 2e-3), count(n * 3e-3)));
    }
    OverlapLaw a, b, none;
    a.learn(clean);
    b.learn(noisy);
    check(a.cost(edge(8000, 0, 0)) == 0.0 && a.cost(edge(8000, 0, 1)) == 0.0, "no difference, or one of the common kind, costs nothing");
    check(a.cost(edge(4000, 1, 1)) < 3.0, "nor do the errors of a stretch that few reads cover cost much: " + num(a.cost(edge(4000, 1, 1))));
    check(a.cost(edge(3900, 10, 2)) > 5.0, "ten substitutions in 4 kb do: " + num(a.cost(edge(3900, 10, 2))));
    check(a.cost(edge(3900, 400, 200)) < 2.0 * std::log(50001.0) + 0.01, "though never more than as if no other overlap were like it: " + num(a.cost(edge(3900, 400, 200))));
    check(b.cost(edge(3900, 10, 12)) == 0.0, "among reads that differ as often everywhere they cost nothing");
    check(none.cost(edge(3900, 10, 2)) == 0.0, "and nothing if no overlap has been seen");
}

// Alignments of runs, read base by base: one base that a read lost, gained or changed is one difference, wherever it is.
void pieces() {
    std::mt19937_64 rng(31);
    auto encode = [](const std::string& s) { return carina::rle_encode(s); };
    // The run-by-run alignment with the fewest differing runs, gaps as far left as they go (as an aligner would give it).
    auto align = [](const carina::RLESeq& T, const carina::RLESeq& R) {
        const size_t n = T.bases.size(), m = R.bases.size();
        std::vector<std::vector<int>> d(n + 1, std::vector<int>(m + 1, 0));
        for (size_t i = 0; i <= n; ++i) for (size_t j = 0; j <= m; ++j) {
            if (i == 0 || j == 0) { d[i][j] = (int)(i + j); continue; }
            d[i][j] = std::min({d[i - 1][j] + 1, d[i][j - 1] + 1, d[i - 1][j - 1] + (T.bases[i - 1] == R.bases[j - 1] ? 0 : 3)});
        }
        carina_ext::FastAln a;
        a.u_beg = a.v_beg = 0; a.u_end = (int)n; a.v_end = (int)m;
        a.cigar.clear();
        std::vector<uint32_t> back;
        for (size_t i = n, j = m; i > 0 || j > 0; ) {
            uint32_t op = 0;
            if (i > 0 && j > 0 && T.bases[i - 1] == R.bases[j - 1] && d[i][j] == d[i - 1][j - 1]) { --i; --j; }
            else if (i > 0 && d[i][j] == d[i - 1][j] + 1) { op = 2; --i; }
            else if (j > 0 && d[i][j] == d[i][j - 1] + 1) { op = 1; --j; }
            else { --i; --j; }
            if (!back.empty() && (back.back() & 3u) == op) back.back() += 4u; else back.push_back(4u | op);
        }
        a.cigar.assign(back.rbegin(), back.rend());
        return a;
    };
    // How many bases differ if the pieces are read as they say; -1 if they do not cover both sequences in order.
    auto differ = [](const carina::RLESeq& T, const carina::RLESeq& R, const std::vector<AlnPiece>& ps) {
        int u = 0, v = 0, sum = 0;
        for (const auto& p : ps) {
            if (p.u != u || p.v != v) return -1;
            auto runs = [&](const carina::RLESeq& s, int from, int step) { int x = 0; for (int k = from; k < p.n; k += step) x += s.runs[(size_t)((&s == &T ? p.u : p.v) + k)]; return x; };
            if (p.kind == AlnPiece::kAligned) for (int k = 0; k < p.n; ++k) sum += T.bases[(size_t)(u + k)] != R.bases[(size_t)(v + k)] ? 1 : std::abs((int)T.runs[(size_t)(u + k)] - (int)R.runs[(size_t)(v + k)]);
            if (p.kind == AlnPiece::kAdded) sum += runs(R, 0, 1);
            if (p.kind == AlnPiece::kLost) sum += runs(T, 0, 1);
            if (p.kind == AlnPiece::kJoined) {
                int equal = 0;
                for (int k = 0; k < p.n; ++k) if (T.bases[(size_t)(u + k)] == R.bases[(size_t)v]) equal += T.runs[(size_t)(u + k)];
                const int others = runs(T, 0, 1) - equal;
                sum += others + std::abs((int)R.runs[(size_t)v] - equal - (p.replaced ? others : 0));
            }
            if (p.kind == AlnPiece::kSplit) sum += runs(R, 1, 2) + std::abs((int)T.runs[(size_t)u] - runs(R, 0, 2) - (p.replaced ? runs(R, 1, 2) : 0));
            u += p.kind == AlnPiece::kAdded ? 0 : p.kind == AlnPiece::kSplit ? 1 : p.n;
            v += p.kind == AlnPiece::kLost ? 0 : p.kind == AlnPiece::kJoined ? 1 : p.n;
        }
        return u == (int)T.bases.size() && v == (int)R.bases.size() ? sum : -1;
    };
    int n = 0, broken = 0, one = 0, before = 0, right_place = 0, within = 0;
    std::vector<AlnPiece> ps;
    for (int trial = 0; trial < 20000; ++trial) {
        std::string t = "AGCT";
        for (int k = 0; k < 6; ++k) { static const char* const kWords[] = {"GA", "GAGAGA", "TC", "ACACAC", "GAGACC", "T", "GGG", "CA"}; t += kWords[rng() % 8]; }
        t += "TCAG";
        std::string r = t;
        const size_t at = 5 + rng() % (t.size() - 8);
        const auto kind = rng() % 3;
        if (kind == 0) r.erase(at, 1);
        else if (kind == 1) r.insert(at, 1, "ACGT"[rng() % 4]);
        else r[at] = "ACGT"[rng() % 4];
        if (r == t) continue;
        const auto T = encode(t), R = encode(r);
        const auto a = align(T, R);
        pieces_of(T, R, a, ps);
        const int d = differ(T, R, ps);
        std::vector<AlnPiece> plain;
        int u = 0, v = 0;
        for (const uint32_t c : a.cigar) { const int k = (int)(c >> 2); const uint32_t op = c & 3u; plain.push_back({op == 0 ? AlnPiece::kAligned : op == 1 ? AlnPiece::kAdded : AlnPiece::kLost, false, u, v, k}); if (op != 1) u += k; if (op != 2) v += k; }
        const int raw = differ(T, R, plain);
        ++n;
        broken += d < 0 || d > raw;
        one += d == 1;
        before += raw == 1;
        if (kind == 0 && T.bases.size() == R.bases.size() + 2) { // the base was all that lay between two equal ones
            ++within;
            int run = 0;
            for (size_t k = 0, x = 0; x <= at; x += T.runs[k++]) run = (int)k;
            bool here = false;
            for (const auto& p : ps) here |= p.kind == AlnPiece::kJoined && !p.replaced && p.n == 3 && p.u + 1 == run;
            right_place += here;
        }
    }
    check(broken == 0, "pieces cover both sequences and never explain more differences: " + num(broken) + " of " + num(n) + " do not");
    check(one > n * 4 / 5, "a base lost, gained or changed is one difference unless it is at the end of a longer run: in " + num(one) + " of " + num(n) + " cases, run by run in " + num(before));
    check(within > 500 && right_place == within, "a base lost between two equal ones is found where it was: " + num(right_place) + " of " + num(within));
}

void stored_qualities() {
    std::mt19937_64 rng(23);
    const std::string dir = std::getenv("CARINA_TEST_TMP") ? std::getenv("CARINA_TEST_TMP") : ".", path = dir + "/read_laws.bin";
    carina_ext::PackedReadStore store;
    std::vector<std::string> seqs;
    std::vector<std::vector<uint8_t>> classes;
    check(store.open_for_write(path), "a store can be written");
    for (int i = 0; i < 40; ++i) {
        std::string s;
        std::vector<uint8_t> q;
        for (int k = 0, n = 300 + (int)(rng() % 900); k < n; ++k) {
            s += rng() % 3 == 0 && k ? s.back() : "ACGT"[rng() % 4];
            if (k == 0 || s[(size_t)k] != s[(size_t)k - 1]) q.push_back(i % 4 == 0 ? carina_ext::kBestQuality : (uint8_t)(rng() % 4));
        }
        std::vector<uint8_t> bytes;
        const uint32_t runs = carina_ext::pack_dna_2bit(s, bytes);
        const bool stated = carina_ext::pack_quality(q, bytes);
        if (i < 2) check(stated == (i % 4 != 0), i % 4 == 0 ? "one class for all runs takes no room" : "other classes are kept");
        store.append_packed(bytes.data(), bytes.size(), (uint32_t)s.size(), runs, 20.0f, 0, false, carina_ext::fast_hash_seq128(s), 0, stated);
        seqs.push_back(s);
        classes.push_back(q);
    }
    check(store.finalize_and_mmap(false), "and read again");
    bool same = true;
    for (uint32_t r = 0; r < seqs.size(); ++r) for (bool rc : {false, true}) {
        carina::RLESeq seq;
        if (rc) store.decode_rle_rc(r, seq); else store.decode_rle(r, seq);
        seq.quality = store.quality(r, rc);
        const size_t n = classes[r].size();
        same &= seq.runs.size() == n;
        for (size_t t = 0; t < n; ++t) same &= seq.quality[t] == classes[r][rc ? n - 1 - t : t];
    }
    check(same, "every run has its class, on either strand");
    store.close_mapping();
    std::filesystem::remove(path);
}

// Versions of a place that reads show: the right one by some share of the reads of either strand, wrong ones mostly on one strand.
// Reads err by a law of their own at one motif, on either strand; elsewhere rarely. It is found, whoever looks at the reads in whatever
// order, and also if the sequence is given with most of these places wrong.
void errors_by_context() {
    using carina::v10::ReadErrors;
    using carina::v10::detail::VersionLaw;
    std::mt19937_64 rng(5);
    std::uniform_real_distribution<double> U(0, 1);
    auto turned = [](const std::string& s) { return carina::revcomp(s); };
    std::string s;
    for (int i = 0; i < 300000; ++i) s += "ACGT"[rng() % 4];
    for (size_t at = 200; at + 200 < s.size(); at += 1000 + rng() % 1000) s.replace(at, 6, rng() % 2 ? "GAGACC" : "GGTCTC");
    struct Contig { std::string seq; };
    using Shown = carina::v10::detail::Difference;
    // What a read shows of t[at, at + n): the G of GAGACC is lost in 30 % of the reads and read as A in 20 %, other bases are wrong in 0.6 %.
    auto read = [&](const std::string& t, size_t at, size_t n, bool& differs) {
        std::string out;
        for (size_t i = at; i < at + n; ++i) {
            const bool plus = i >= 2 && t.compare(i - 2, 6, "GAGACC") == 0, minus = i >= 3 && t.compare(i - 3, 6, "GGTCTC") == 0;
            const double u = U(rng);
            const bool lost = u < (plus || minus ? 0.3 : 0.002), other = !lost && u < (plus || minus ? 0.5 : 0.004), more = !lost && !other && u < 0.504 && u > (plus || minus ? 0.5 : 0.502);
            differs |= lost || other || more;
            if (lost) continue;
            out += other ? (plus ? 'A' : minus ? 'T' : "ACGT"[(carina::base2code(t[i]) + 1u + rng() % 3u) & 3u]) : t[i];
            if (more) out += "ACGT"[rng() % 4];
        }
        return out;
    };
    constexpr int kDepth = 30;
    std::vector<std::vector<Shown>> shown(3);
    ReadErrors::Counts over;
    auto judged = [&](std::vector<VersionLaw::Place>& places, const std::vector<std::vector<Shown>>& differences, const auto& contigs, int threads) {
        std::vector<VersionLaw::Elsewhere> there(1);
        there[0].differences = differences;
        there[0].over = over;
        there[0].depth = 30.0;
        VersionLaw law;
        law.judge(places, there, contigs, threads);
        return law.errors[0];
    };
    for (size_t at = 10; at + 30 < s.size(); at += 12) for (int r = 0; r < kDepth; ++r) { // twelve bases at a time, whole on either side
        bool differs = false;
        const std::string x = s.substr(at, 2) + read(s, at + 2, 8, differs) + s.substr(at + 10, 2);
        if (!differs || x.size() > 22) continue;
        Shown d{}; d.cid = 0; d.at = (uint32_t)at; d.n = 12; d.m = (uint8_t)x.size();
        d.clear_seq(); for (size_t i = 0; i < x.size() && i < Shown::kLongest; ++i) d.set_base(i, x[i]);
        shown[rng() % shown.size()].push_back(d);
    }
    uint32_t around = 0;
    for (size_t i = 0; i + 3 < s.size(); ++i) { around = ReadErrors::extend(around, s[i + 3]); if (i >= 12 && (i - 10) % 12 >= 2 && (i - 10) % 12 < 10) over.see(around, kDepth); }
    const std::vector<Contig> contigs{{s}};
    std::vector<VersionLaw::Place> none;
    const ReadErrors a = judged(none, shown, contigs, 2);
    auto [worst, share] = a.worst();
    check((worst.substr(1) == "GAGACC" || worst.substr(0, 6) == "GGTCTC") && std::abs(share - 0.5) < 0.05, "the motif is found: " + worst + ", wrong in " + num(share) + " of the reads");
    std::vector<std::vector<Shown>> mixed(2);
    for (size_t k = shown.size(); k-- > 0; ) for (size_t q = shown[k].size(); q-- > 0; ) mixed[q % 2].push_back(shown[k][q]);
    const ReadErrors b = judged(none, mixed, contigs, 1);
    ReadErrors::Scratch w;
    int unequal = 0;
    double most = 0.0;
    for (int k = 0; k < 400; ++k) {
        const size_t at = 100 + rng() % (s.size() - 200), n = 8 + rng() % 8;
        const std::string t = s.substr(at - 3, n + 6), back = turned(t);
        bool differs = false;
        const std::string x = t.substr(3, 1) + read(t, 4, n - 2, differs) + t.substr(n + 2, 1);
        const double p = a.show(t, 3, n, x, w);
        unequal += p != b.show(t, 3, n, x, w);
        most = std::max(most, std::abs(p - a.show(back, 3, n, turned(x), w)));
    }
    check(unequal == 0, "it does not matter in what order, and by how many threads, reads are looked at");
    check(most < 1e-9, "a sequence and its reverse complement have one law: " + num(most) + " nats apart at most");

    // The same genome, but 2 of 3 of these places are wrong in the contig: the G is missing.
    std::vector<VersionLaw::Place> places;
    int before = 0, after = 0, not_shown = 0; // wrong places; those whose right version no read shows
    for (const std::string motif : {"GAGACC", "GGTCTC"}) for (size_t at = s.find(motif, 100); at != std::string::npos && at + 100 < s.size(); at = s.find(motif, at + 1)) {
        std::map<std::string, int> n;
        bool differs = false;
        for (int r = 0; r < kDepth; ++r) ++n[s.substr(at - 2, 1) + read(s, at - 1, 8, differs) + s.substr(at + 7, 1)];
        const std::string right = s.substr(at - 2, 10), short_one = right.substr(0, motif[1] == 'A' ? 4 : 5) + right.substr(motif[1] == 'A' ? 5 : 6);
        const bool wrong = rng() % 3 != 0;
        VersionLaw::Place p{s.substr(at - 5, 3), s.substr(at + 8, 3), {wrong ? short_one : right}, {}, 0};
        for (const auto& [v, k] : n) {
            const bool present = v == p.versions[0];
            if (!present) p.versions.push_back(v);
            p.shown.push_back({present ? 0u : (uint32_t)p.versions.size() - 1u, 0u, (double)k});
        }
        places.push_back(p);
        before += wrong;
        not_shown += std::find(p.versions.begin(), p.versions.end(), right) == p.versions.end();
    }
    auto copies = [](int n) { std::string x; while (n-- > 0) x += "CTTC"; return x; };
    places.push_back({"ACG", "TGA", {copies(400), copies(150), copies(390)}, {{1u, 0u, 1.0}, {2u, 0u, 1.0}}, 0}); // so long that no read has all of it right
    std::vector<std::vector<Shown>> elsewhere(1);
    for (const auto& v : shown) for (const auto& d : v) { const std::string t = s.substr(d.at - 6, 24); if (t.find("GAGACC") == std::string::npos && t.find("GGTCTC") == std::string::npos) elsewhere[0].push_back(d); }
    judged(places, elsewhere, contigs, 2);
    places.pop_back();
    for (const auto& p : places) {
        const std::string& now = p.versions[p.right];
        after += now.find("GAGACC") == std::string::npos && now.find("GGTCTC") == std::string::npos;
    }
    check(before > 100 && after <= before / 20 + not_shown, "of " + num((double)places.size()) + " such places " + num(before) + " are wrong before and " + num(after) + " after");
}

void shown_versions() {
    std::mt19937_64 rng(77);
    // The whole step: reads that each lost another base of GAGAGACC agree, run by run, that two are missing.
    const std::string dir = std::getenv("CARINA_TEST_TMP") ? std::getenv("CARINA_TEST_TMP") : ".", path = dir + "/versions.bin";
    std::string genome, contig;
    for (int k = 0; k < 40; ++k) {
        std::string s;
        for (int i = 0; i < 800; ++i) s += "ACGT"[rng() % 4];
        genome += s + "TGAGAGACCT";
        contig += s + "TGAGACCT";
    }
    carina_ext::PackedReadStore store;
    if (!store.open_for_write(path)) { check(false, "a store can be written"); return; }
    for (int r = 0; r < 400; ++r) {
        const size_t len = 4000 + rng() % 2000, from = rng() % (genome.size() - len);
        const bool minus = r % 2 != 0;
        std::string s;
        for (size_t i = from; i < from + len; ++i) {
            const size_t in = i % 810; // GAGAGACC from 801 on: eight of ten reads of one strand lose a base there, half of the other's have one more
            const uint64_t at = carina::splitmix64((uint64_t)r * 1000003ULL + i / 810), which = 802 + (at >> 8) % 4;
            if (!minus && in == which && at % 10 < 8) continue;
            if (minus && in == which && at % 10 < 5) s += 'T';
            if (rng() % 200 == 0) { if (rng() % 2) s += "ACGT"[rng() % 4]; else continue; }
            s += genome[i];
        }
        const std::string read = minus ? carina::revcomp(s) : s;
        store.append_seq(read, 20.0f, 0, false, carina_ext::fast_hash_seq128(read));
    }
    check(store.finalize_and_mmap(false), "and read again");
    struct Contig { std::string seq; bool is_circular = false; };
    std::vector<Contig> contigs{{contig}};
    const size_t changed = carina::v10::settle_on_shown_versions(contigs, {{&store, 0.01, false}}, nullptr, 2);
    size_t whole = 0; // the contig may have been turned
    for (const char* const motif : {"TGAGAGACCT", "AGGTCTCTCA"}) for (size_t at = contigs[0].seq.find(motif); at != std::string::npos; at = contigs[0].seq.find(motif, at + 1)) ++whole;
    check(changed > 34 && whole == changed && contigs[0].seq.size() == contig.size() + 2 * changed, "a consensus that no read has is replaced by the right one at " + num((double)whole) + " of 40 places, and nothing else is changed");
    const std::string then = contigs[0].seq;
    check(carina::v10::settle_on_shown_versions(contigs, {{&store, 0.01, false}}, nullptr, 2) == 0 && contigs[0].seq == then, "and then it stays");
    store.close_mapping();
    std::filesystem::remove(path);
}

// Copies of a repeat that is longer than the reads, one of them turned round.
void versions_of_copies() {
    std::mt19937_64 rng(4711);
    const std::string dir = std::getenv("CARINA_TEST_TMP") ? std::getenv("CARINA_TEST_TMP") : ".";
    auto any = [&](int n) { std::string s; while (n-- > 0) s += "ACGT"[rng() % 4]; return s; };
    const std::string first = any(4000), second = any(4000), copy = first + "GGGGCTACTTGAAGATG" + second, before = any(9000), between = any(9000), behind = any(9000);
    auto genome_with = [&](const std::string& a, const std::string& b) { return before + a + between + carina::revcomp(b) + behind; };
    const std::string genome = genome_with(copy, copy);
    struct Contig { std::string seq; bool is_circular = false; };
    auto same = [](const std::string& a, const std::string& b) { return a == b || carina::revcomp(a) == b; };
    for (const bool is_short : {false, true}) {
        // From one strand most reads show something else at the one place: the same at both copies, as if one of the two had it.
        carina_ext::PackedReadStore store;
        const std::string path = dir + "/copies.bin";
        if (!store.open_for_write(path)) { check(false, "a store can be written"); return; }
        const size_t read = is_short ? 250 : 3000, reads = genome.size() * 60 / read;
        for (size_t r = 0; r < reads; ++r) {
            const size_t from = rng() % (genome.size() - read);
            std::string s = genome.substr(from, read);
            const bool minus = rng() % 2 != 0;
            if (minus) s = carina::revcomp(s);
            const auto at = s.find("CTTCAAGTAGCCCC");
            if (!is_short && at != std::string::npos && rng() % 10 < 9) s.replace(at, 14, rng() % 3 != 0 ? "CTTCAGAGTCGCCCC" : rng() % 2 ? "CTTCAAGTCGCCCC" : "CTTCGAGTCGCCCC");
            std::string shown;
            for (const char c : s) {
                if (rng() % (is_short ? 1000 : 100) != 0) { shown += c; continue; }
                const auto kind = rng() % 3;
                if (kind == 0) shown += "ACGT"[rng() % 4]; else if (kind == 1) { shown += c; shown += "ACGT"[rng() % 4]; }
            }
            store.append_seq(shown, 20.0f, 0, false, carina_ext::fast_hash_seq128(shown));
        }
        check(store.finalize_and_mmap(false), "and read again");
        const std::vector<carina::v10::ReadKind> kinds{{&store, is_short ? 0.001 : 0.01, is_short}};
        const std::string what = is_short ? " (short reads)" : " (long reads)";
        std::vector<Contig> right{{genome}};
        carina::v10::settle_on_shown_versions(right, kinds, nullptr, 2);
        check(same(right[0].seq, genome), "two copies that are right stay as they are, though from one strand most reads show something else" + what);
        std::string wrong = copy; // three runs are missing
        wrong.replace(1500, 40, "");
        wrong.insert(1500, copy.substr(1500, 18) + copy.substr(23, 1) + copy.substr(1523, 17));
        for (const auto& [a, b, which] : std::vector<std::tuple<std::string, std::string, std::string>>{{wrong, copy, "the first"}, {copy, wrong, "the second"}, {wrong, wrong, "each"}}) {
            std::vector<Contig> contigs{{genome_with(a, b)}};
            carina::v10::settle_on_shown_versions(contigs, kinds, nullptr, 2);
            check(same(contigs[0].seq, genome), "where " + which + " of two copies has what no read shows, it gets what the reads show" + what);
        }
        store.close_mapping();
        std::filesystem::remove(path);
    }
}

// Where every read has many errors, two of them err alike at some place and at another by chance all the time. If the genome has no
// copies the reads do not differ. And reads of two sequences that differ at one place in 500 keep what is their own.
void noisy_reads_are_told_apart_only_where_they_differ() {
    for (const bool two : {false, true}) {
        std::mt19937_64 rng(two ? 72 : 71);
        std::string genome;
        while (genome.size() < 40000) genome += "ACGT"[rng() % 4];
        std::string other = genome;
        std::vector<size_t> places;
        for (size_t p = 250; two && p < genome.size(); p += 300 + rng() % 400) { places.push_back(p); other[p] = "ACGT"[(std::string("ACGT").find(genome[p]) + 1 + rng() % 3) % 4]; }
        const auto dir = std::filesystem::temp_directory_path() / ("carina_noisy_" + std::to_string(::getpid()));
        std::filesystem::create_directories(dir);
        carina_ext::PackedReadStore store;
        store.open_for_write((dir / "reads.2bit").string(), true);
        std::vector<size_t> begins;
        for (int r = 0; r < 400; ++r) {
            begins.push_back(rng() % (genome.size() - 6000));
            std::string shown;
            for (const char c : (two && r % 2 ? other : genome).substr(begins.back(), 6000)) {
                const auto p = rng() % 1000;
                if (p < 90 && p % 3 == 0) shown += "ACGT"[rng() % 4];
                if (p >= 90 || p % 3 == 1) shown += c;
                if (p < 90 && p % 3 == 1) shown += "ACGT"[rng() % 4];
            }
            store.append_seq(shown, 20.0f, 0, false, carina_ext::fast_hash_seq128(shown));
        }
        check(store.finalize_and_mmap(false), "noisy reads are stored");
        const EcStats st = run_hap_ec(store, 0.09, dir.string(), 4);
        size_t own = 0, foreign = 0, passed = 0;
        std::string s;
        for (size_t r = 0; r < store.size() && r < begins.size(); ++r) {
            store.decode_seq(r, s);
            for (const size_t p : places) if (p > begins[r] + 200 && p + 200 < begins[r] + 6000) {
                ++passed;
                own += s.find((r % 2 ? other : genome).substr(p - 10, 21)) != std::string::npos;
                foreign += s.find((r % 2 ? genome : other).substr(p - 10, 21)) != std::string::npos;
            }
        }
        const std::string what = std::to_string(st.informative_sites) + " places in the last round; " + std::to_string(own) + " of " + std::to_string(passed) + " bases kept, " + std::to_string(foreign) + " taken over";
        if (!two) check(st.ok && st.informative_sites * 10 < begins.size(), "noisy reads of one sequence do not differ: " + what);
        else check(st.ok && 10 * own > 9 * passed && 50 * foreign < passed, "noisy reads of two sequences keep what is their own: " + what);
        store.close_mapping();
        std::filesystem::remove_all(dir);
    }
}

// However many errors reads have, a seed is never so short that it is found elsewhere by chance, on either strand.
void seeds_are_too_long_to_be_met_by_chance() {
    std::string wrong;
    for (const double bases : {1e7, 4e8, 6e9}) for (const double errors : {0.0005, 0.01, 0.04, 0.12, 0.25}) {
        const int K = calibrate_hpc_seed((uint64_t)bases, errors).K;
        const double met = 2.0 * bases / (4.0 * std::pow(3.0, K - 1)); // after the first run each has one of three bases
        if (met >= 1.0) wrong += " " + std::to_string(K) + " of " + std::to_string(bases) + " bases: " + std::to_string(met);
    }
    check(wrong.empty(), "seeds are too long to be met by chance:" + wrong);
}

// Reads of which every seventh base is wrong. The genome has a gene twice, the second time the other way round and a quarter of it
// different, and an insertion element at ten places. Most reads become what is there where they are from. (Between the elements all may still
// have the same few errors. The contigs are told by the reads as they were: test_noisy_reads_around_insertion_elements.)
void noisy_reads_are_not_corrected_towards_other_places() {
    std::mt19937_64 rng(2718);
    auto dna = [&](size_t n) { std::string s; while (s.size() < n) s += "ACGT"[rng() % 4]; return s; };
    auto changed = [&](std::string s, uint64_t of_100) { for (char& c : s) if (rng() % 100 < of_100) c = "ACGT"[(std::string("ACGT").find(c) + 1 + rng() % 3) % 4]; return s; };
    const std::string gene = dna(5000), element = dna(1300);
    std::string genome = dna(9000) + gene + dna(1500) + carina::revcomp(changed(gene, 22)) + dna(9000);
    for (int k = 0; k < 10; ++k) genome += (k % 2 ? element : carina::revcomp(element)) + dna(2500 + rng() % 2000);
    const auto dir = std::filesystem::temp_directory_path() / ("carina_places_" + std::to_string(::getpid()));
    std::filesystem::create_directories(dir);
    carina_ext::PackedReadStore store;
    store.open_for_write((dir / "reads.2bit").string(), true);
    const std::string around = genome + genome;
    std::vector<std::string> from;
    for (size_t r = 0; r < 60 * genome.size() / 7000; ++r) {
        const size_t length = 5000 + rng() % 4000;
        from.push_back(around.substr(rng() % genome.size(), length));
        std::string shown;
        for (const char c : from.back()) {
            const auto p = rng() % 1000; // most errors are insertions
            if (p < 80) shown += "ACGT"[rng() % 4];
            if (p < 115 && p >= 80) continue;
            shown += p >= 115 && p < 140 ? "ACGT"[rng() % 4] : c;
        }
        if (rng() & 1) { shown = carina::revcomp(shown); from.back() = carina::revcomp(from.back()); }
        store.append_seq(shown, 20.0f, 0, false, carina_ext::fast_hash_seq128(shown));
    }
    check(store.finalize_and_mmap(false), "reads of a genome with copies are stored");
    const EcStats st = run_hap_ec(store, 0.12, dir.string(), 4);
    std::string s;
    size_t words = 0, own = 0;
    for (size_t r = 0; r < store.size() && r < from.size(); ++r) {
        store.decode_seq(r, s);
        std::unordered_set<std::string> there;
        for (size_t i = 0; i + 25 <= from[r].size(); ++i) there.insert(from[r].substr(i, 25));
        for (size_t i = 300; i + 325 <= s.size(); i += 5) { ++words; own += there.contains(s.substr(i, 25)); }
    }
    check(st.ok && 10 * own > 9 * words, "noisy reads are not corrected towards other places: " + std::to_string(own) + " of " + std::to_string(words) + " words are right");
    store.close_mapping();
    std::filesystem::remove_all(dir);
}

// Of a plasmid there are two forms: half of it lies the other way round, between two copies of a repeat. Both have the same sequence on either side
// and the same length between, so that reads of one can be laid over reads of the other from end to end. Of those with the most
// errors nine in ten at least neither become a mixture of both nor are cut.
void reads_are_not_taken_for_those_with_an_inversion() {
    std::mt19937_64 rng(611);
    auto dna = [&](size_t n) { std::string s; while (s.size() < n) s += "ACGT"[rng() % 4]; return s; };
    const std::string repeat = dna(600), left = dna(2300), right = dna(2600), rest = dna(150000);
    const std::array<std::string, 2> form{repeat + left + carina::revcomp(repeat) + right, repeat + carina::revcomp(left) + carina::revcomp(repeat) + right};
    const auto dir = std::filesystem::temp_directory_path() / ("carina_forms_" + std::to_string(::getpid()));
    std::filesystem::create_directories(dir);
    carina_ext::PackedReadStore store;
    store.open_for_write((dir / "reads.2bit").string(), true);
    std::vector<std::string> from;
    std::vector<uint8_t> asked;
    auto read = [&](const std::string& molecule, bool noisy, bool ask) {
        std::string shown;
        for (const char c : molecule) {
            const auto p = rng() % 1000, more = (uint64_t)(noisy ? 3 : 1);
            if (p < 20 * more) continue;
            if (p < 30 * more) shown += "ACGT"[rng() % 4];
            shown += p >= 30 * more && p < 65 * more ? "ACGT"[rng() % 4] : c;
        }
        if (rng() & 1) { shown = carina::revcomp(shown); from.push_back(carina::revcomp(molecule)); }
        else from.push_back(molecule);
        asked.push_back(ask);
        store.append_seq(shown, 20.0f, 0, false, carina_ext::fast_hash_seq128(shown));
    };
    for (size_t r = 0; r < 40 * rest.size() / 5000; ++r) read(rest.substr(rng() % (rest.size() - 5000), 5000), false, false);
    for (int r = 0; r < 120; ++r) {
        const std::string& f = form[(size_t)(r % 2)];
        const bool noisy = r % 10 < 2;
        read((f + f).substr(rng() % f.size(), noisy ? f.size() : 2000 + rng() % 4000), noisy, noisy);
    }
    check(store.finalize_and_mmap(false), "reads of two forms are stored");
    const EcStats st = run_hap_ec(store, 0.03, dir.string(), 4);
    int spoilt = 0, all = 0;
    std::string s;
    for (size_t r = 0; r < store.size(); ++r) if (asked[r]) {
        store.decode_seq(r, s);
        std::unordered_set<std::string> there, here;
        for (size_t i = 0; i + 25 <= s.size(); ++i) here.insert(s.substr(i, 25));
        size_t words = 0, kept = 0;
        for (size_t i = 200; i + 225 <= from[r].size(); i += 5) { ++words; kept += here.contains(from[r].substr(i, 25)); }
        ++all;
        spoilt += 100 * kept < 97 * words;
    }
    check(st.ok && 10 * spoilt <= all, "reads are not taken for those with an inversion: " + std::to_string(spoilt) + " of " + std::to_string(all) + " are spoilt");
    store.close_mapping();
    std::filesystem::remove_all(dir);
}

// The places that could fit are the ones that a search through every pair, read by read, finds; for one and for several words of reads.
void company_is_exact() {
    SiteLaw law = learned({200, 50, 200, 2000, 0.3, 0.01}, 5);
    law.widen(150);
    std::mt19937_64 rng(6);
    size_t pairs = 0, judged = 0, fitting = 0, wrong = 0;
    for (const size_t reads : {4u, 9u, 20u, 40u, 64u, 65u, 150u}) for (int time = 0; time < 24; ++time) {
        const size_t words = (reads + 63) / 64, places = 150;
        std::vector<uint64_t> sets(2 * places * words, 0ULL);
        std::vector<double> rate(reads, 0.0), rare;
        std::vector<AlleleCounts> of;
        std::vector<uint32_t> kept;
        std::vector<uint8_t> seldom;
        const double needed = 6.0;
        SiteCompany company;
        company.begin(reads);
        for (size_t y = 0; y < places; ++y) {
            const double share = std::array{0.04, 0.1, 0.3, 0.5}[rng() % 4];
            const bool same = rng() % 3 == 0; // the first half of the reads, but for errors
            for (size_t r = 0; r < reads; ++r) {
                if (rng() % 10 == 0) continue;
                const double u = std::uniform_real_distribution<>(0.0, 1.0)(rng);
                sets[(2 * y + 1) * words + r / 64] |= 1ULL << (r % 64);
                if (same ? (2 * r < reads) != (u < 0.02) : u < share) sets[2 * y * words + r / 64] |= 1ULL << (r % 64);
            }
            int k = 0, n = 0;
            for (size_t w = 0; w < words; ++w) { k += std::popcount(sets[2 * y * words + w]); n += std::popcount(sets[(2 * y + 1) * words + w]); }
            of.push_back(counts(k, n));
            rare.push_back(law.rarity(of.back()));
            seldom.push_back(10 * k < 3 * n);
            if (y % 7 == 0 || k < 2) continue; // tells nothing
            kept.push_back((uint32_t)y);
            company.add((uint32_t)y, seldom.back() != 0u, &law, of.back(), rare.back(), needed);
        }
        company.end(sets);
        for (size_t x = 0; x < places; ++x) {
            const AlleleReads a{&sets[2 * x * words], &sets[(2 * x + 1) * words]};
            const auto got = company.of(a, seldom[x] != 0u, sets, needed);
            size_t at = 0;
            for (const uint32_t y : kept) {
                int shared = 0;
                for (size_t w = 0; w < words; ++w) shared += std::popcount(sets[2 * x * words + w] & sets[2 * y * words + w]);
                if (seldom[x] && seldom[y] && shared < 2) continue;
                ++pairs;
                const double fit = law.fits(a, {&sets[2 * y * words], &sets[(2 * y + 1) * words], 0.0, 0.0f, rare[y], 0}, rate, needed);
                fitting += fit > needed;
                while (at < got.size() && got[at] < y) ++at;
                wrong += fit > needed && (at == got.size() || got[at] != y);
            }
        }
        judged += company.judged;
    }
    check(wrong == 0 && fitting > 500 && 4 * judged < 3 * pairs, num((double)wrong) + " places that fit are passed over: of " + num((double)pairs) + " pairs " + num((double)judged) + " are judged, " + num((double)fitting) + " do");
}

// Which of two spellings of a read has fewer words that no other read has: the sample of words says the same as all of them.
void spellings() {
    std::mt19937_64 rng(10);
    std::string genome;
    for (int i = 0; i < 60000; ++i) genome += "ACGT"[rng() % 4];
    for (int i = 0; i < 600; ++i) genome += genome.substr(genome.size() - 170, 170); // a satellite: words that a read has many times
    const auto dir = std::filesystem::temp_directory_path() / ("spellings_" + std::to_string(::getpid()));
    std::filesystem::create_directories(dir);
    auto errors = [&](const std::string& s, int one_in) { std::string t; for (const char c : s) { const auto u = rng() % (uint64_t)one_in; if (u == 0) continue; t += u == 1 ? "ACGT"[rng() % 4] : c; if (u == 2) t += "ACGT"[rng() % 4]; } return t; };
    size_t wrong = 0, reads = 0, kept = 0;
    for (const int noise : {20, 300}) {
        std::vector<std::string> as_read, corrected;
        for (int i = 0; i < 500; ++i) {
            const std::string s = genome.substr(rng() % (genome.size() - 4000), 3000 + rng() % 1000);
            const bool swapped = rng() % 5 == 0; // a correction that made it worse
            as_read.push_back(errors(s, swapped ? 40 * noise : noise));
            corrected.push_back(errors(s, swapped ? noise : 40 * noise));
        }
        carina_ext::PackedReadStore raw, now;
        raw.open_for_write((dir / "raw").string(), true);
        now.open_for_write((dir / "now").string(), true);
        auto put = [](carina_ext::PackedReadStore& to, const std::string& s) {
            std::vector<carina_ext::PackedRead> r;
            carina_ext::pack_read(s, "", r);
            to.append_packed(r.at(0).bytes.data(), r[0].bytes.size(), r[0].len, r[0].rle_len, 0.0f, 0, r[0].flipped, r[0].h, 0, false);
        };
        for (size_t i = 0; i < as_read.size(); ++i) { put(raw, as_read[i]); put(now, corrected[i]); }
        raw.finalize_and_mmap(false);
        now.finalize_and_mmap(false);
        const auto sum = read_choice::differences(raw, now, 4);
        std::map<uint64_t, std::pair<size_t, bool>> by; // the first read with a word; and whether there is another
        for (size_t i = 0; i < as_read.size(); ++i) read_choice::words(as_read[i], [&](uint64_t h) { const auto [at, first] = by.try_emplace(h, i, false); at->second.second |= !first && at->second.first != i; });
        for (size_t i = 0; i < as_read.size(); ++i) {
            int64_t of = 0;
            auto add = [&](const std::string& s, int sign) { read_choice::words(s, [&](uint64_t h) { const auto at = by.find(h); of += at == by.end() || (!at->second.second && at->second.first == i) ? sign : 0; }); };
            add(corrected[i], 1);
            add(as_read[i], -1);
            ++reads;
            kept += of > 0;
            wrong += (of > 0) != (sum[i] > 0);
        }
    }
    std::filesystem::remove_all(dir);
    check(wrong == 0 && kept > reads / 10, "of " + num((double)reads) + " reads " + num((double)kept) + " are better as they were read; " + num((double)wrong) + " are judged otherwise by a sample of their words");
}

// Reads that lose whole stretches of a sequence, of ten bases on average: this is learned, a stretch is as likely on either strand, and that a
// read lacks twelve bases is no longer taken for twelve errors. All that a short sequence may be read as
// sums up to one, but for the stretches that would go on beyond it.
void lost_stretches() {
    std::mt19937_64 rng(12);
    const size_t beside = ReadErrors::kBeside, length = 60;
    ReadErrors law;
    ReadErrors::Scratch w;
    for (int round = 0; round < 12; ++round) {
        rng.seed(12);
        ReadErrors::Counts n;
        for (int r = 0; r < 4000; ++r) {
            std::string t, s;
            for (size_t i = 0; i < length + 2 * beside; ++i) t += "ACGT"[rng() % 4];
            for (size_t i = 0; i < length; ++i) {
                if (rng() % 200 == 0) { while (i + 1 < length && rng() % 10 != 0) ++i; continue; }
                s += rng() % 300 == 0 ? "ACGT"[rng() % 4] : t[i + beside];
            }
            law.show(t, beside, length, s, w, -HUGE_VAL, &n);
            uint32_t around = 0;
            for (size_t i = 0; i < t.size(); ++i) { around = ReadErrors::extend(around, t[i]); if (i >= 2 * beside) n.see(around, 1.0); }
        }
        law.learn(n, 1.0, false);
    }
    double worst = 0.0, off = 0.0;
    for (int time = 0; time < 200; ++time) {
        std::string t;
        for (size_t i = 0; i < length + 2 * beside; ++i) t += "ACGT"[rng() % 4];
        const std::string all = t.substr(beside, length);
        const double none = law.show(t, beside, length, all, w), one = law.show(t, beside, length, all.substr(0, 20) + all.substr(21), w), twelve = law.show(t, beside, length, all.substr(0, 20) + all.substr(32), w);
        worst = std::max(worst, one - twelve); // 11 ln(10/9) = 1.2 nats, or less if one base may be lost at several places
        const double turned = law.show(carina::revcomp(t), beside, length, carina::revcomp(all.substr(0, 20) + all.substr(32)), w);
        off = std::max(off, std::abs(turned - twelve));
        if (none < one) off = HUGE_VAL;
    }
    // A sequence of two bases, read as up to eight.
    double sum = 0.0;
    const std::string t = "ACGTACGT";
    for (size_t m = 0; m <= 8; ++m) for (size_t x = 0; x < (size_t{1} << (2 * m)); ++x) {
        std::string s;
        for (size_t i = 0; i < m; ++i) s += "ACGT"[(x >> (2 * i)) & 3u];
        sum += std::exp(law.show(t, beside, 2, s, w));
    }
    check(worst < 4.5 && off < 1e-6 && sum <= 1.0 + 1e-9 && sum > 0.98, "lost stretches: one of twelve bases is at most " + num(worst) + " nats less likely than one base, strands differ by " + num(off) + ", all that may be read sums up to " + num(sum));
}

// Several reads at once get what each gets alone, to the last bit: short and long ones, on the band and beyond it.
void side_by_side() {
    std::mt19937_64 rng(9);
    ReadErrors law;
    ReadErrors::Counts n;
    for (uint32_t c = 0; c < ReadErrors::kBases; ++c) { n.bases[c] = ReadErrors::Counts::whole(1000.0); for (auto& x : n.base[c]) x = ReadErrors::Counts::whole((double)(rng() % 60)); }
    for (uint32_t c = 0; c < ReadErrors::kGaps; ++c) { n.gaps[c] = ReadErrors::Counts::whole(1000.0); for (size_t e = 0; e < 4; ++e) n.gap[c][e] = ReadErrors::Counts::whole((double)(rng() % 60)); }
    n.longer = ReadErrors::Counts::whole(300.0);
    n.ended = ReadErrors::Counts::whole(900.0);
    n.lost_longer = ReadErrors::Counts::whole(700.0);
    n.lost_ended = ReadErrors::Counts::whole(300.0);
    law.learn(n, 1.0, true, true);
    ReadErrors::Scratch w;
    size_t differ = 0, far = 0, all = 0;
    for (int time = 0; time < 1500; ++time) {
        const size_t length = time % 5 == 0 ? rng() % 200 : rng() % 40;
        std::string t;
        for (size_t i = 0; i < length + 2 * ReadErrors::kBeside; ++i) t += "ACGT"[rng() % 4];
        std::vector<std::string> reads(1 + rng() % ReadErrors::kAtOnce);
        std::array<const std::string*, ReadErrors::kAtOnce> of{};
        std::array<double, ReadErrors::kAtOnce> strays{}, shown{};
        for (size_t r = 0; r < reads.size(); ++r) {
            for (size_t i = 0; i < length; ++i) {
                if (rng() % 12 == 0) continue;
                reads[r] += rng() % 12 == 0 ? "ACGT"[rng() % 4] : t[i + ReadErrors::kBeside];
                while (rng() % 10 == 0) reads[r] += "ACGT"[rng() % 4];
            }
            if (rng() % 8 == 0) reads[r] = reads[r].substr(0, rng() % (reads[r].size() + 1));
            if (rng() % 8 == 0) reads[r] += t + t;
            of[r] = &reads[r];
            strays[r] = rng() % 3 == 0 ? -HUGE_VAL : std::log(1e-3) - std::log(4.0) * (double)reads[r].size();
        }
        ReadErrors::prepare_contexts(t, ReadErrors::kBeside, length, w);
        law.show_all(t, ReadErrors::kBeside, length, of.data(), reads.size(), w, strays.data(), shown.data());
        for (size_t r = 0; r < reads.size(); ++r) {
            const double alone = law.show(t, ReadErrors::kBeside, length, reads[r], w, strays[r]);
            ++all;
            differ += alone != shown[r];
            far += std::abs((double)reads[r].size() - (double)length) > 32.0;
        }
    }
    check(differ == 0 && far > 100, "reads side by side: " + num((double)differ) + " of " + num((double)all) + " differ from what each is alone, " + num((double)far) + " of them much longer or shorter than the sequence");
}

// A word is so long that it is not found elsewhere by chance, however often reads err; and no longer than it was where they seldom do.
void words_tell_places() {
    std::mt19937_64 rng(7);
    WordChance even, two; // any base after any other; C and G are rare
    std::string s = "A", t = "A";
    while (s.size() < 200000) { const char c = "ACGT"[rng() % 4]; if (c != s.back()) s += c; }
    while (t.size() < 200000) { const char c = rng() % 4 == 0 ? "CG"[rng() % 2] : "AT"[rng() % 2]; if (c != t.back()) t += c; }
    even.add(s);
    two.add(t);
    const uint64_t runs = 240000000; // 100-fold of a bacterium
    const int noisy = calibrate_hpc_seed(runs, 0.078, 51, even).K, plain = calibrate_hpc_seed(runs, 0.078, 51, two).K, good = calibrate_hpc_seed(runs, 0.001, 51, even).K;
    check(even.found((double)runs, noisy) < 1.0 && even.found((double)runs, noisy - 2) >= 1.0, "at 14 % errors a word of " + num(noisy) + " runs is found by chance " + num(even.found((double)runs, noisy)) + " times");
    check(plain > noisy && two.found((double)runs, plain) < 1.0, "where two bases are rare it takes " + num(plain));
    check(good == 51, "where reads are accurate it is as long as before");
    // The estimate is what counting gives.
    const int k = 7;
    std::vector<uint32_t> words;
    std::mt19937_64 other(8);
    std::string u = "A";
    while (u.size() < 200000) { const char c = "ACGT"[other() % 4]; if (c != u.back()) u += c; }
    std::vector<uint32_t> count(1u << (2 * k), 0u);
    auto code = [&](const std::string& x, size_t i) { uint32_t f = 0, r = 0; for (int j = 0; j < k; ++j) { f = f << 2 | carina::base2code(x[i + (size_t)j]); r |= (3u - carina::base2code(x[i + (size_t)j])) << (2 * j); } return std::min(f, r); };
    for (size_t i = 0; i + (size_t)k <= s.size(); ++i) ++count[code(s, i)];
    double met = 0.0;
    for (size_t i = 0; i + (size_t)k <= u.size(); ++i) met += count[code(u, i)];
    met /= (double)(u.size() - (size_t)k + 1);
    check(std::abs(met / even.found((double)s.size(), k) - 1.0) < 0.1, "a word of 7 is met " + num(met) + " times, expected " + num(even.found((double)s.size(), k)));
}

} // namespace

int main() {
    company_is_exact();
    side_by_side();
    lost_stretches();
    spellings();
    words_tell_places();
    shares();
    variants_and_repeated_errors();
    skipping_is_exact();
    qualities();
    breaks();
    placements();
    overlaps();
    pieces();
    stored_qualities();
    errors_by_context();
    // P0-1 + P0-2 regression: d.m == Difference::kLongest (48) under 2-strand EM (update_mol_llr + freeze_error_tables)!
    {
        using Shown = carina::v10::detail::Difference;
        std::vector<carina::v10::ContigRecord> cs(1);
        cs[0].seq = std::string(120, 'A') + std::string(40, 'C') + std::string(120, 'G');
        carina::v10::detail::VersionLaw::Elsewhere ek;
        ek.every = 1.0;
        ek.differences.resize(1);
        for (uint32_t m = 0; m < 8u; ++m) {
            Shown d{}; d.cid = 0; d.at = 120; d.n = 40; d.m = (uint8_t)Shown::kLongest;
            d.mol_hash = 0x12345ULL + m; d.mol_id = m;
            for (size_t i = 0; i < Shown::kLongest; ++i) d.set_base(i, (i & 1u) ? 'C' : 'T');
            ek.differences[0].push_back(d);
        }
        std::vector<carina::v10::detail::VersionLaw::Place> pls;
        std::vector<uint8_t> ties(8u, 1u);
        carina::v10::detail::VersionLaw svl;
        svl.judge(pls, {std::move(ek)}, cs, 2, 8u, ties.data());
    }
    shown_versions();
    versions_of_copies();
    noisy_reads_are_told_apart_only_where_they_differ();
    seeds_are_too_long_to_be_met_by_chance();
    noisy_reads_are_not_corrected_towards_other_places();
    reads_are_not_taken_for_those_with_an_inversion();
    std::cout << (failed ? "FAILED " + std::to_string(failed) : std::string("all passed")) << "\n";
    return failed != 0;
}
