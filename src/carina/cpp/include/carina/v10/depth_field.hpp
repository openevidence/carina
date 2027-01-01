#pragma once
// How deep is each place covered, relative to the others?
//
// Where cells grow fast their chromosomes are copied faster than they divide: the origin of replication is there two or three times as
// often as the terminus, and the logarithm of the coverage falls evenly from the one to the other. If all places were taken to be equally
// deep, those near the origin would seem to be there twice.
//
// It is learned from walks. Only places that are walked once tell something: how often others are is known from their reads alone, so that
// half the coverage and twice as many walks would do as well. They are as deep as what is beside them.
//
// All forks go on at the same speed, so the coverage falls everywhere as fast, and turns only at an origin and at a terminus: along a walk its
// logarithm changes by `steep` for every read length, up or down. (So it is not what is seen where a repeat is there more or less often than
// was thought: elsewhere on the walk it would change as well.) At every place it is seen with the error of the number of its reads, with that
// of those that may as well be from elsewhere, and with that of the coverage itself, which is uneven from one read length to the next as well
// (variance `uneven` for each of them). Both numbers are those under which all that is seen is the likeliest. That it changes at all is
// believed only if it explains what is seen better by more than `sure` nats, and so is every turn.
//
// What else there may be are steps: from one place to the next the coverage is another where a repeat was walked too seldom, or one haplotype
// lacks a stretch. Any slope is like many steps, and some steps are like a slope. So it has to explain what is seen better than any number of
// steps do, each at the price of a turn and to a level of its own.
//
// Both numbers are the same for all chromosomes, for these are copied in the same cells: what looks like a gradient on one and is not there on
// the others is none.
//
// Along a tree the likeliest turns are found from the leaves to the root. What lies behind a place says of its level x that all is as likely as
// exp(-p x^2 / 2 + h x + c). The turns do not change p, so that of all ways to turn the best at any x is a line on the upper hull.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

namespace carina::v10 {

class DepthField {
public:
    // Reads on it, and at even coverage; how long it is, in read lengths (0: there is no such place); what part of its reads may as well be
    // from elsewhere. Without reads it tells nothing.
    struct Place { double reads = 0.0, expected = 0.0, length = 0.0, shared = 0.0; };
    struct Link { size_t a = 0, b = 0; double d = 0.0; }; // two ends that follow each other (2 * place, + 1 for its other end), and how far apart the places are
    std::vector<double> ln;    // of the coverage of every place against what was expected (0 where nothing is told)
    std::vector<uint8_t> told; // is it?
    double gain = 0.0, steep = 0.0, uneven = 0.0; // nats, if it changes

    // The links that come first are taken first.
    DepthField(std::vector<Place> places, const std::vector<Link>& links, double sure, int n_threads = 1) : ln(places.size(), 0.0), told(places.size(), 0u), at_(std::move(places)) {
        const size_t n = at_.size();
        std::vector<size_t> set(n);
        std::iota(set.begin(), set.end(), size_t{0});
        auto find = [&](size_t u) { while (set[u] != u) u = set[u] = set[set[u]]; return u; };
        struct Way { size_t mine, other; double d; };
        std::vector<std::vector<Way>> tree(n);
        for (const Link& l : links) {
            const size_t a = find(l.a >> 1), b = find(l.b >> 1);
            if (a == b || !there(l.a >> 1) || !there(l.b >> 1)) continue;
            set[std::max(a, b)] = std::min(a, b);
            tree[l.a >> 1].push_back({l.a & 1, l.b, l.d});
            tree[l.b >> 1].push_back({l.b & 1, l.a, l.d});
        }
        std::vector<uint8_t> done(n, 0u);
        std::vector<std::vector<Node>> pieces;
        for (size_t u = 0; u < n; ++u) {
            if (done[u] || !tells(u)) continue; // so that the root tells something
            std::vector<Node> piece{{u, 0, 0.0, 1.0, 0}};
            done[u] = 1u;
            for (size_t i = 0; i < piece.size(); ++i) for (const Way& w : tree[piece[i].place]) if (const size_t v = w.other >> 1; !done[v]) {
                done[v] = 1u;
                piece.push_back({v, i, w.d, w.mine != piece[i].in ? 1.0 : -1.0, w.other & 1}); // back over the end by which it was entered: the other way
            }
            if (std::count_if(piece.begin(), piece.end(), [&](const Node& p) { return tells(p.place); }) > 2) pieces.push_back(std::move(piece));
        }
        fit(pieces, sure, n_threads);
    }

private:
    struct Node { size_t place, parent; double d, turn; size_t in; }; // in the order of a search from the root; `in`: the end by which it is entered
    std::vector<Place> at_;
    bool there(size_t u) const { return at_[u].length > 0.0; }
    bool tells(size_t u) const { return there(u) && at_[u].reads > 0.0 && at_[u].expected > 0.0; }
    // Some places that hang together, as one: of no more than 1/kParts of the whole piece, for nothing finer than that is asked for.
    struct Block { double reads = 0.0, expected = 0.0, length = 0.0, shared = 0.0; size_t parent = 0; double d = 0.0, turn = 1.0; };
    static bool tells(const Block& p) { return p.reads > 0.0 && p.expected > 0.0; }
    static double seen(const Block& p) { return std::log(p.reads / p.expected); }
    static double error(const Block& p, double uneven_here) { const double s = p.shared / p.reads; return 1.0 / p.reads + s * s + uneven_here / p.length; }
    std::vector<Block> blocks(const std::vector<Node>& piece, std::vector<size_t>& of) const {
        constexpr double kParts = 256.0;
        double whole = 0.0;
        for (const Node& p : piece) whole += at_[p.place].length;
        std::vector<Block> all;
        std::vector<std::pair<double, double>> to(piece.size()); // from the first place of the block: how far, and is it the same way?
        std::vector<double> long_so_far;
        of.assign(piece.size(), 0);
        for (size_t i = 0; i < piece.size(); ++i) {
            const Place& p = at_[piece[i].place];
            const auto [d, turn] = i == 0 ? std::pair(0.0, 1.0) : std::pair(to[piece[i].parent].first + piece[i].d, to[piece[i].parent].second * piece[i].turn);
            const size_t up = i == 0 ? 0 : of[piece[i].parent];
            if (i > 0 && long_so_far[up] + p.length <= whole / kParts) {
                of[i] = up;
                to[i] = {d, turn};
            } else {
                of[i] = all.size();
                all.push_back({0.0, 0.0, 0.0, 0.0, up, d, turn});
                long_so_far.push_back(0.0);
                to[i] = {0.0, 1.0};
            }
            long_so_far[of[i]] += p.length;
            if (!tells(piece[i].place)) continue;
            Block& b = all[of[i]];
            b.reads += p.reads; b.expected += p.expected; b.length += p.length; b.shared += p.shared * p.reads;
        }
        return all;
    }

    // How likely it is what is seen at one piece if nothing changes (nats, but for what does not depend on the rates).
    static double even(const std::vector<Block>& piece, double uneven_here) {
        double w = 0.0, wy = 0.0, wyy = 0.0, nats = 0.0;
        for (const Block& p : piece) if (tells(p)) {
            const double e = error(p, uneven_here), y = seen(p);
            w += 1.0 / e; wy += y / e; wyy += y * y / e;
            nats -= 0.5 * std::log(e);
        }
        return nats - 0.5 * (wyy - wy * wy / w);
    }
    // The same if it may change from any place to the next, less `sure` for every time. To what is not known: any level that some place has may be
    // it, so that its likelihood is the mean over all of them.
    static double stepping(const std::vector<Block>& piece, double uneven_here, double sure) {
        constexpr double kFine = 64.0; // levels per factor e
        double least = HUGE_VAL, most = -HUGE_VAL;
        for (const Block& p : piece) if (tells(p)) { least = std::min(least, seen(p)); most = std::max(most, seen(p)); }
        const size_t n = (size_t)std::ceil((most - least) * kFine) + 1;
        std::vector<std::vector<double>> best(piece.size());
        for (size_t i = piece.size(); i-- > 0; ) {
            std::vector<double>& mine = best[i];
            mine.resize(n, 0.0);
            if (tells(piece[i])) {
                const double e = error(piece[i], uneven_here), y = seen(piece[i]) - least;
                for (size_t x = 0; x < n; ++x) { const double off = y - (double)x / kFine; mine[x] -= 0.5 * (std::log(e) + off * off / e); }
            }
            if (i == 0) return *std::max_element(mine.begin(), mine.end());
            const double top = *std::max_element(mine.begin(), mine.end());
            double mean = 0.0;
            for (const double x : mine) mean += std::exp(x - top) / (double)n;
            const double other = top + std::log(mean) - sure;
            std::vector<double>& up = best[piece[i].parent];
            up.resize(n, 0.0);
            for (size_t x = 0; x < n; ++x) up[x] += std::max(mine[x], other);
            std::vector<double>().swap(mine);
        }
        return 0.0;
    }
    // One way to turn behind a place: what it says of the level there, and where it is from (`from`: a record).
    struct Line { double h, c; int32_t from; };
    using Hull = std::vector<Line>; // the best at some x each, by h
    struct Record { int32_t rest, line, node; int8_t way; bool turned; }; // one more place behind (its line, which way it goes there), and the others

    static constexpr double kHopeless = 32.0; // nats
    // Lines that are nowhere better than those beside them by more than kNothing nats are left out: they are many, and differ in turns of no matter.
    // So are those that are the best only where all is less likely than at the best level by more than kHopeless nats. (Both can but make a change
    // of the coverage seem less likely than it is.)
    static void thin(Hull& lines, double p) {
        constexpr double kNothing = 0.01;
        size_t n = 0;
        if (p > 0.0) {
            auto here = [&](size_t i) { // the most that is said where it is the best
                const double from = i > 0 ? (lines[i - 1].c - lines[i].c) / (lines[i].h - lines[i - 1].h) : -HUGE_VAL, to = i + 1 < lines.size() ? (lines[i].c - lines[i + 1].c) / (lines[i + 1].h - lines[i].h) : HUGE_VAL;
                const double x = std::max(from, std::min(to, lines[i].h / p));
                return lines[i].c + x * (lines[i].h - 0.5 * p * x);
            };
            double best = -HUGE_VAL;
            for (size_t i = 0; i < lines.size(); ++i) best = std::max(best, here(i));
            size_t first = 0, last = lines.size();
            while (here(first) < best - kHopeless) ++first;
            while (here(last - 1) < best - kHopeless) --last;
            lines.resize(last);
            lines.erase(lines.begin(), lines.begin() + (std::ptrdiff_t)first);
        }
        const double same = kNothing / 16.0 * std::sqrt(p); // all that is not hopeless lies within 16 / sqrt(p): so little turned a line is the same
        for (size_t i = 0; i < lines.size(); ++i) {
            if (n > 0 && i + 1 < lines.size()) {
                const Line &a = lines[n - 1], &b = lines[i + 1];
                if (b.h - a.h <= same) continue;
                const double x = (a.c - b.c) / (b.h - a.h); // where these two are as good as each other
                if (lines[i].h * x + lines[i].c < a.h * x + a.c + kNothing) continue;
            }
            lines[n++] = lines[i];
        }
        lines.resize(n);
    }
    static void upper(Hull& lines, size_t second, double p) { // the lines from `second` on are sorted, and so are those before
        std::inplace_merge(lines.begin(), lines.begin() + (std::ptrdiff_t)second, lines.end(), [](const Line& a, const Line& b) { return a.h != b.h ? a.h < b.h : a.c > b.c; });
        size_t n = 0;
        for (const Line l : lines) {
            if (n > 0 && lines[n - 1].h == l.h) continue;
            while (n > 1 && (l.c - lines[n - 2].c) * (lines[n - 1].h - lines[n - 2].h) >= (lines[n - 1].c - lines[n - 2].c) * (l.h - lines[n - 2].h)) --n;
            lines[n++] = l;
        }
        lines.resize(n);
        thin(lines, p);
    }
    // The best of both at any x.
    static void add(const Hull& a, const Hull& b, Hull& sum, std::vector<Record>& records) {
        sum.clear();
        for (size_t i = 0, j = 0; ; ) {
            Record r = records[(size_t)b[j].from];
            r.rest = a[i].from;
            records.push_back(r);
            sum.push_back({a[i].h + b[j].h, a[i].c + b[j].c, (int32_t)records.size() - 1});
            const bool more_a = i + 1 < a.size(), more_b = j + 1 < b.size();
            if (!more_a && !more_b) return;
            const double xa = more_a ? (a[i].c - a[i + 1].c) / (a[i + 1].h - a[i].h) : HUGE_VAL, xb = more_b ? (b[j].c - b[j + 1].c) / (b[j + 1].h - b[j].h) : HUGE_VAL;
            if (xa <= xb && more_a) ++i;
            if (xb <= xa && more_b) ++j;
        }
    }
    // The same if it may, less `sure` for every turn. The levels of all places if asked for.
    static double turning(const std::vector<Block>& piece, double steep_here, double uneven_here, double sure, std::vector<double>* levels = nullptr) {
        const size_t n = piece.size();
        std::vector<Record> records;
        std::vector<double> p(n, 0.0);
        std::vector<std::array<Hull, 2>> best(n); // which way it goes from there away from the root: up (0), down (1)
        for (size_t i = 0; i < n; ++i) {
            Line own{0.0, 0.0, -1};
            if (tells(piece[i])) {
                const double e = error(piece[i], uneven_here), y = seen(piece[i]);
                p[i] = 1.0 / e;
                own = {y / e, -0.5 * (std::log(e) + y * y / e), -1};
            }
            best[i][0] = best[i][1] = {own};
        }
        Hull behind, sum;
        for (size_t i = n; i-- > 1; ) {
            const size_t up = piece[i].parent;
            for (const int way : {0, 1}) {
                behind.clear();
                size_t second = 0;
                const int on = piece[i].turn > 0.0 ? way : 1 - way;
                for (const bool turned : {false, true}) { // half way there: then there is no change
                    const int here = turned ? 1 - on : on;
                    second = behind.size();
                    const double by = turned ? 0.0 : (here == 0 ? steep_here : -steep_here) * piece[i].d;
                    for (const Line& l : best[i][(size_t)here]) {
                        records.push_back({-1, l.from, (int32_t)i, (int8_t)here, turned});
                        behind.push_back({l.h - p[i] * by, l.c + l.h * by - 0.5 * p[i] * by * by - (turned ? sure : 0.0), (int32_t)records.size() - 1});
                    }
                }
                upper(behind, second, p[i]);
                add(best[up][(size_t)way], behind, sum, records);
                thin(sum, p[up] + p[i]);
                best[up][(size_t)way].swap(sum);
            }
            p[up] += p[i];
            for (Hull& h : best[i]) Hull().swap(h);
        }
        double nats = -HUGE_VAL, level = 0.0;
        int32_t from = -1;
        for (const Hull& h : best[0]) for (const Line& l : h) if (const double all = l.c + 0.5 * l.h * l.h / p[0]; all > nats) { nats = all; level = l.h / p[0]; from = l.from; }
        if (levels) {
            levels->assign(n, 0.0);
            std::vector<double>& by = *levels; // of each against its parent
            std::vector<int32_t> open{from};
            while (!open.empty()) {
                const int32_t r = open.back();
                open.pop_back();
                if (r < 0) continue;
                const Record& x = records[(size_t)r];
                by[(size_t)x.node] = x.turned ? 0.0 : (x.way == 0 ? steep_here : -steep_here) * piece[(size_t)x.node].d;
                open.push_back(x.rest);
                open.push_back(x.line);
            }
            by[0] = level;
            for (size_t i = 1; i < n; ++i) by[i] += by[piece[i].parent];
        }
        return nats;
    }

    void fit(const std::vector<std::vector<Node>>& pieces, double sure, [[maybe_unused]] int n_threads) {
        const size_t n = pieces.size();
        std::vector<std::vector<Block>> all(n);
        std::vector<std::vector<size_t>> of(n);
        double longest = 1.0;
        for (size_t k = 0; k < n; ++k) {
            all[k] = blocks(pieces[k], of[k]);
            double whole = 0.0;
            for (const Block& b : all[k]) whole += b.d;
            longest = std::max(longest, whole);
        }
        std::vector<double> nats(n, 0.0);
        auto over_all = [&](const auto& nats_of) {
            #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 1) if (n_threads > 1 && n > 1)
            for (size_t k = 0; k < n; ++k) nats[k] = nats_of(all[k]);
            return std::accumulate(nats.begin(), nats.end(), 0.0);
        };
        // Both numbers are improved by turns in ever smaller steps, from less than matters to more than any coverage differs: `uneven` by powers
        // of two, `steep` by those of 2^(1/16).
        constexpr int kSixteenth = 16, kLeast = -32, kMost = 4;
        auto uneven_of = [](int k) { return k <= kLeast ? 0.0 : std::ldexp(1.0, k); };
        auto steep_of = [](int k) { return std::exp2((double)k / kSixteenth); };
        auto flat_at = [&](int k) { return over_all([&](const auto& piece) { return even(piece, uneven_of(k)); }); };
        auto turning_at = [&](int s, int k) { return over_all([&](const auto& piece) { return turning(piece, steep_of(s), uneven_of(k), sure); }); };
        auto climb = [&](int& k, int step, int least, int most, double& best, const auto& nats_of) {
            bool ever = false;
            for (; step > 0; step /= 2) for (const int by : {-step, step}) for (int y = std::clamp(k + by, least, most); y != k; y = std::clamp(k + by, least, most)) {
                const double now = nats_of(y);
                if (!(now > best)) break;
                best = now; k = y; ever = true;
            }
            return ever;
        };
        if (n == 0) return;
        int flat = -8;
        double none = flat_at(flat);
        climb(flat, 8, kLeast, kMost, none, flat_at);
        int steep_here = 0, uneven_here = flat;
        double best = -HUGE_VAL;
        const int least = -kSixteenth * (3 + (int)std::ceil(std::log2(longest))); // from one end to the other it changes by an eighth
        for (int k = least; k <= 0; k += kSixteenth) {
            const double now = turning_at(k, flat);
            if (now > best) { best = now; steep_here = k; }
            else if (now < best - kHopeless) break; // steeper still is worse
        }
        for (bool more = true; more; ) {
            more = climb(uneven_here, 4, kLeast, kMost, best, [&](int k) { return turning_at(steep_here, k); });
            more |= climb(steep_here, kSixteenth / 2, least, 0, best, [&](int k) { return turning_at(k, uneven_here); });
        }
        if (!(best - none > sure)) return;
        auto stepping_at = [&](int k) { return over_all([&](const auto& piece) { return stepping(piece, uneven_of(k), sure); }); };
        int stepped = uneven_here;
        double steps = stepping_at(stepped);
        climb(stepped, 4, kLeast, kMost, steps, stepping_at);
        none = std::max(none, steps);
        if (!(best - none > sure)) return;
        gain = best - none;
        steep = steep_of(steep_here);
        uneven = uneven_of(uneven_here);
        for (size_t k = 0; k < n; ++k) {
            std::vector<double> levels;
            turning(all[k], steep, uneven, sure, &levels);
            for (size_t i = 0; i < pieces[k].size(); ++i) { ln[pieces[k][i].place] = levels[of[k][i]]; told[pieces[k][i].place] = 1u; }
        }
    }
};

} // namespace carina::v10
