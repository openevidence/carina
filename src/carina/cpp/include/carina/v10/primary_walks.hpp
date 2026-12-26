#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <numeric>
#include <queue>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#else
#ifndef CARINA_OMP_STUBS_DEFINED
#define CARINA_OMP_STUBS_DEFINED
static inline int omp_get_thread_num() { return 0; }
static inline int omp_get_max_threads() { return 1; }
static inline void omp_set_num_threads(int) {}
#endif
#endif

#include "carina/common.hpp"
#include "carina/v10/types.hpp"
#include "carina/v10/unphased_joins.hpp"

namespace carina::v10 {

// The primary assembly holds every locus once. It follows the haplotype contigs, and where one ends inside the sequence of
// another haplotype it walks on there, so it is broken only where all haplotypes are. The reads tell which contigs are
// versions of one locus: along both, in the same order, they contradict each other or are the same, and the depth has room
// for one locus only.

// The contigs as rows of reads, and which reads hold versions of the same sequence.
struct ContigReads {
    struct Read {
        int32_t id = 0;              // dense
        bool turned = false;         // it is the reverse complement that lies on the contig
        int64_t beg = 0, end = 0;    // on the contig
        double depth = 0.0;          // all reads over it, of any version
    };
    struct Version {
        int32_t id = 0;              // a read with another version of the sequence of this one
        ReadPlace place;             // where it begins on this one
    };
    std::vector<std::vector<Read>> rows;
    std::vector<int64_t> length;       // of every contig
    std::vector<uint8_t> circular;
    std::vector<int32_t> runs;         // homopolymer runs of every read
    std::vector<uint32_t> version_off; // by read
    std::vector<Version> versions;
    double read_length = 1.0;          // of a mean read
    double depth = 0.0, locus = 0.0;   // of one copy, and of all haplotypes of a locus
    double bar = 0.0;                  // evidence (nats) that makes a join as reliable as an ordinary overlap

    // The part of a read, on its contig, beside another one of so many runs that begins at `place` on it.
    std::pair<int64_t, int64_t> beside(const Read& r, ReadPlace place, int32_t other) const {
        const int32_t n = runs[(size_t)r.id];
        const double bases = (double)(r.end - r.beg) / (double)std::max(1, n);
        const int64_t from = std::llround(bases * std::clamp(place.start(), 0, n)), to = std::llround(bases * std::clamp(place.start() + other, 0, n));
        return r.turned ? std::make_pair(r.end - to, r.end - from) : std::make_pair(r.beg + from, r.beg + to);
    }
};

// Read i of contig a and read j of contig b hold versions of the same sequence, here [a0, a1) and there [b0, b1).
struct Meeting {
    int32_t b = 0, i = 0, j = 0;
    bool turned = false;             // the contigs run opposite ways
    int64_t a0 = 0, a1 = 0, b0 = 0, b1 = 0;
};

// Two contigs that are versions of one locus: where they meet, in the order of contig `a`. `beyond`: sequence before the
// first and after the last of these places, in the direction of a.
struct SameLocus {
    int32_t a = 0, b = 0;
    bool turned = false;
    std::vector<Meeting> places;
    int64_t beyond_a[2] = {0, 0}, beyond_b[2] = {0, 0};
};

class LocusMap {
public:
    LocusMap(const ContigReads& contigs, int n_threads) : c_(contigs), off_(contigs.runs.size() + 1, 0u) {
        for (const auto& row : c_.rows) for (const auto& r : row) ++off_[(size_t)r.id + 1];
        std::partial_sum(off_.begin(), off_.end(), off_.begin());
        at_.resize(off_.back());
        std::vector<uint32_t> fill(off_.begin(), off_.end() - 1);
        for (size_t c = 0; c < c_.rows.size(); ++c) for (size_t i = 0; i < c_.rows[c].size(); ++i) at_[fill[(size_t)c_.rows[c][i].id]++] = {(int32_t)c, (int32_t)i};
        std::vector<std::vector<SameLocus>> found((size_t)std::max(1, n_threads));
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (size_t a = 0; a < c_.rows.size(); ++a) compare_with_later((int32_t)a, found[(size_t)omp_get_thread_num()]);
        for (auto& f : found) std::move(f.begin(), f.end(), std::back_inserter(matches_));
        std::sort(matches_.begin(), matches_.end(), [](const SameLocus& x, const SameLocus& y) { return std::tie(x.a, x.b) < std::tie(y.a, y.b); });
    }
    const std::vector<SameLocus>& matches() const { return matches_; }

    // Calls f for every place where another version of read i of contig a lies, or the read itself once more.
    template <class F> void meetings(int32_t a, int32_t i, F&& f) const {
        const auto& r = c_.rows[(size_t)a][(size_t)i];
        const int32_t n = c_.runs[(size_t)r.id];
        for (uint32_t k = off_[(size_t)r.id]; k < off_[(size_t)r.id + 1]; ++k) {
            const auto [b, j] = at_[k];
            const auto& s = c_.rows[(size_t)b][(size_t)j];
            if (b != a || j != i) f(Meeting{b, i, j, r.turned != s.turned, r.beg, r.end, s.beg, s.end});
        }
        for (uint32_t v = c_.version_off[(size_t)r.id]; v < c_.version_off[(size_t)r.id + 1]; ++v) {
            const auto& [id, place] = c_.versions[v];
            const int32_t m = c_.runs[(size_t)id];
            const auto here = c_.beside(r, place, m);
            if (here.first >= here.second) continue;
            for (uint32_t k = off_[(size_t)id]; k < off_[(size_t)id + 1]; ++k) {
                const auto [b, j] = at_[k];
                const auto& s = c_.rows[(size_t)b][(size_t)j];
                const auto there = c_.beside(s, seen_from_other(place, n, m), n);
                f(Meeting{b, i, j, (place.turned() != r.turned) != s.turned, here.first, here.second, there.first, there.second});
            }
        }
    }

private:
    const ContigReads& c_;
    std::vector<uint32_t> off_;                   // by read: its places in the contigs
    std::vector<std::pair<int32_t, int32_t>> at_; // (contig, index in its row)
    std::vector<SameLocus> matches_;

    void compare_with_later(int32_t a, std::vector<SameLocus>& out) const {
        std::vector<Meeting> all;
        for (int32_t i = 0; i < (int32_t)c_.rows[(size_t)a].size(); ++i) meetings(a, i, [&](const Meeting& m) { if (m.b > a) all.push_back(m); });
        std::sort(all.begin(), all.end(), [](const Meeting& x, const Meeting& y) { return std::tie(x.b, x.turned, x.i, x.b0, x.b1, x.j) < std::tie(y.b, y.turned, y.i, y.b0, y.b1, y.j); });
        for (size_t k = 0; k < all.size(); ) {
            Series best;
            const int32_t b = all[k].b;
            while (k < all.size() && all[k].b == b) {
                size_t e = k;
                while (e < all.size() && all[e].b == b && all[e].turned == all[k].turned) ++e;
                Series s = best_series(all.data() + k, all.data() + e);
                if (s.score > best.score) best = std::move(s);
                k = e;
            }
            if (best.places.empty()) continue;
            SameLocus s{a, b, best.places.front().turned, std::move(best.places), {best.a0, c_.length[(size_t)a] - best.a1}, {best.b0, c_.length[(size_t)b] - best.b1}};
            if (s.turned) std::swap(s.beyond_b[0], s.beyond_b[1]);
            for (int64_t* beyond : {&s.beyond_a[0], &s.beyond_a[1], &s.beyond_b[0], &s.beyond_b[1]}) *beyond = std::max<int64_t>(0, *beyond);
            // If the two lay at one locus they would share all sequence from where the later one begins to where the first one
            // ends. Most of it has to be a version of the other's, and its reads those of one locus, not of one more copy.
            const double alone = best.matched - best.score + (double)std::min(s.beyond_a[0], s.beyond_b[0]) + (double)std::min(s.beyond_a[1], s.beyond_b[1]);
            double reads = 0.0;
            for (const Meeting& m : s.places) reads += c_.rows[(size_t)a][(size_t)m.i].depth;
            const double evidence = best.matched / c_.read_length * (c_.depth - reads / (double)s.places.size() * std::log1p(c_.depth / c_.locus));
            if (best.matched > alone && evidence > c_.bar) out.push_back(std::move(s));
        }
    }

    // The best series of stretches that goes the same way through two contigs: every base matched speaks for it, every base
    // left out, or passed twice, against it.
    struct Series {
        double score = 0.0, matched = 0.0;
        std::vector<Meeting> places;     // one for every read of a
        int64_t a0 = 0, a1 = 0, b0 = 0, b1 = 0;
    };
    Series best_series(const Meeting* from, const Meeting* to) const {
        const bool turned = from->turned;
        // Read i of a and all reads of b there: the middle one of them, and all they cover.
        struct Cell { Meeting middle; int64_t a0, a1, b0, b1; };
        std::vector<Cell> cells;
        for (const Meeting* h = from; h < to; ) {
            Cell c{*h, h->a0, h->a1, h->b0, h->b1};
            const Meeting* e = h + 1;
            for (; e < to && e->i == h->i && e->b0 < c.b1; ++e) { c.a0 = std::min(c.a0, e->a0); c.a1 = std::max(c.a1, e->a1); c.b1 = std::max(c.b1, e->b1); }
            c.middle = h[(e - h) / 2];
            cells.push_back(c);
            h = e;
        }
        std::sort(cells.begin(), cells.end(), [](const Cell& x, const Cell& y) { return std::tie(x.a0, x.a1, x.b0, x.b1, x.middle.i) < std::tie(y.a0, y.a1, y.b0, y.b1, y.middle.i); });
        // Runs: cells that overlap in both contigs. Of several runs that a cell may continue, the one with the least shift.
        struct Run { size_t first, last; int64_t a0, a1, b0, b1; };
        std::vector<Run> runs;
        std::vector<size_t> open, next(cells.size(), SIZE_MAX);
        for (size_t k = 0; k < cells.size(); ++k) {
            const Cell& x = cells[k];
            std::erase_if(open, [&](size_t r) { return cells[runs[r].last].a1 <= x.a0; });
            size_t best = SIZE_MAX;
            int64_t least = INT64_MAX;
            for (size_t r : open) {
                const Cell& y = cells[runs[r].last];
                if (y.b0 >= x.b1 || x.b0 >= y.b1) continue;
                const int64_t in_a = x.a0 + x.a1 - y.a0 - y.a1, in_b = x.b0 + x.b1 - y.b0 - y.b1, shift = std::abs(turned ? in_a + in_b : in_a - in_b);
                if (shift < least) { least = shift; best = r; }
            }
            if (best == SIZE_MAX) {
                open.push_back(runs.size());
                runs.push_back({k, k, x.a0, x.a1, x.b0, x.b1});
            } else {
                Run& r = runs[best];
                next[r.last] = k;
                r = {r.first, k, r.a0, std::max(r.a1, x.a1), std::min(r.b0, x.b0), std::max(r.b1, x.b1)};
            }
        }
        std::vector<double> score(runs.size()), matched(runs.size()), reach(runs.size());
        std::vector<size_t> before(runs.size(), SIZE_MAX);
        size_t top = 0;
        for (size_t n = 0; n < runs.size(); ++n) {
            const Run& x = runs[n];
            const double length = (double)std::min(x.a1 - x.a0, x.b1 - x.b0);
            for (size_t m = n; m-- > 0 && reach[m] - (double)x.a0 > score[n]; ) { // no earlier run can give more
                const Run& y = runs[m];
                if (x.a1 <= y.a1 || (turned ? x.b0 >= y.b0 : x.b1 <= y.b1)) continue;
                const int64_t in_a = x.a0 - y.a1, in_b = turned ? y.b0 - x.b1 : x.b0 - y.b1; // bases between the two, or passed twice if negative
                const double twice = (double)std::max<int64_t>({0, -in_a, -in_b}), so_far = score[m] - twice - (double)std::max<int64_t>({0, in_a, in_b});
                if (so_far > score[n]) { score[n] = so_far; matched[n] = matched[m] - twice; before[n] = m; }
            }
            score[n] += length;
            matched[n] += length;
            reach[n] = std::max(score[n] + (double)x.a1, n > 0 ? reach[n - 1] : -HUGE_VAL);
            if (score[n] > score[top]) top = n;
        }
        std::vector<size_t> chain;
        for (size_t n = top; n != SIZE_MAX; n = before[n]) chain.push_back(n);
        std::reverse(chain.begin(), chain.end());
        const Run &x = runs[chain.front()], &y = runs[chain.back()];
        Series s{score[top], matched[top], {}, x.a0, y.a1, turned ? y.b0 : x.b0, turned ? x.b1 : y.b1};
        for (size_t n : chain) for (size_t k = runs[n].first; k != SIZE_MAX; k = next[k]) s.places.push_back(cells[k].middle);
        return s;
    }
};

// How many bases the first homopolymer runs of a sequence take, so many of them; or the last ones.
static inline int64_t bases_of_runs(std::string_view s, int64_t runs, bool last) {
    size_t n = 0;
    auto base = [&](size_t i) { return s[last ? s.size() - 1 - i : i]; };
    for (; n < s.size(); ++n) if (n > 0 && base(n) != base(n - 1) && --runs == 0) break;
    return (int64_t)n;
}

// Contigs that follow each other in the likeliest genome, each overlapping the next one.
struct ContigChain {
    struct Part {
        size_t contig = 0;
        bool turned = false;
        int64_t beg = 0, length = 0; // on the chain
    };
    std::vector<Part> parts;
    int64_t length = 0;

    void append(size_t contig, bool turned, int64_t n, int64_t shared) { // shared: with the one before
        parts.push_back({contig, turned, length - shared, n});
        length += n - shared;
    }
    const Part& first() const { return *std::min_element(parts.begin(), parts.end(), [](const Part& x, const Part& y) { return x.contig < y.contig; }); }
    ContigChain reversed() const {
        ContigChain out;
        for (size_t k = parts.size(); k-- > 0; ) out.parts.push_back({parts[k].contig, !parts[k].turned, length - parts[k].beg - parts[k].length, parts[k].length});
        out.length = length;
        return out;
    }
    std::vector<ContigReads::Read> reads(const std::vector<std::vector<ContigReads::Read>>& of_contig) const {
        std::vector<ContigReads::Read> out;
        for (const Part& p : parts) {
            const auto& row = of_contig[p.contig];
            for (size_t i = 0; i < row.size(); ++i) {
                ContigReads::Read r = row[p.turned ? row.size() - 1 - i : i];
                if (p.turned) { std::tie(r.beg, r.end) = std::make_pair(p.length - r.end, p.length - r.beg); r.turned = !r.turned; }
                r.beg += p.beg;
                r.end += p.beg;
                out.push_back(r);
            }
        }
        return out;
    }
    // A stretch of the chain as stretches of its contigs. It changes from one to the next where the two overlap.
    void follow(const PrimaryPiece& piece, std::vector<PrimaryPiece>& out) const {
        const size_t first = out.size();
        auto place = [&](const Part& p, int64_t beg, int64_t end) {
            ContigPlace q;
            q.contig = p.contig;
            q.contig_len = p.length;
            q.beg = std::clamp<int64_t>(p.turned ? p.beg + p.length - end : beg - p.beg, 0, p.length);
            q.end = std::clamp<int64_t>(p.turned ? p.beg + p.length - beg : end - p.beg, q.beg, p.length);
            return q;
        };
        for (size_t k = 0; k < parts.size(); ++k) {
            const Part& p = parts[k];
            const bool enters = k > 0 && parts[k - 1].beg + parts[k - 1].length > piece.left.beg, leaves = k + 1 < parts.size() && parts[k + 1].beg < piece.right.end;
            if (p.beg >= piece.right.end || p.beg + p.length <= piece.left.beg) continue;
            PrimaryPiece x;
            x.contig = p.contig;
            x.turned = p.turned != piece.turned;
            x.left = enters ? place(p, p.beg, parts[k - 1].beg + parts[k - 1].length) : place(p, piece.left.beg, piece.left.end);
            x.right = leaves ? place(p, parts[k + 1].beg, p.beg + p.length) : place(p, piece.right.beg, piece.right.end);
            x.again = piece.turned ? enters : leaves;
            if (p.turned) std::swap(x.left, x.right);
            out.push_back(std::move(x));
        }
        if (piece.turned) std::reverse(out.begin() + (ptrdiff_t)first, out.end());
    }
};

// Chooses the primary contigs. A stretch is worth its length if none of them holds it; if they hold n versions of it, the
// reads over it decide (Poisson) between n loci and one more. No stretch of a contig is written twice. The contig that adds
// most is extended on either side by whatever goes on farthest, and the stretch of this walk that adds most is taken.
class PrimaryWalks {
public:
    PrimaryWalks(const ContigReads& contigs, int n_threads) : c_(contigs), map_(contigs, n_threads) {
        const size_t C = c_.rows.size();
        held_.resize(C);
        written_.resize(C);
        of_.resize(C);
        for (size_t c = 0; c < C; ++c) { held_[c].assign(c_.rows[c].size(), 0); written_[c].assign(c_.rows[c].size(), 0u); }
        for (size_t m = 0; m < map_.matches().size(); ++m) for (int32_t c : {map_.matches()[m].a, map_.matches()[m].b}) of_[(size_t)c].push_back((int32_t)m);
        std::vector<uint8_t> used(C, 0u);
        std::vector<double> offered(C, 0.0);
        std::priority_queue<std::pair<double, int64_t>> next; // the best stretch of every contig; the first contig among equals
        auto offer = [&](size_t c) {
            offered[c] = best_of(whole(c)).gain;
            if (offered[c] > c_.bar) next.push({offered[c], -(int64_t)c});
        };
        for (size_t c = 0; c < C; ++c) offer(c);
        while (!next.empty()) {
            const double gain = next.top().first;
            const size_t c = (size_t)-next.top().second;
            next.pop();
            if (gain != offered[c]) continue; // offered again since
            offer(c);
            if (offered[c] != gain) continue; // held in part since
            std::vector<Piece> walk = whole(c);
            if (!used[c] && !c_.circular[c]) extend(walk, used);
            used[c] = 1u;
            walk = cut(walk, best_of(walk));
            hold(walk);
            for (const Piece& p : walk) if (p.contig != c) offer(p.contig);
            std::vector<PrimaryPiece> placed;
            for (const Piece& p : walk) placed.push_back(place(p));
            walks_.push_back(std::move(placed));
        }
    }
    const std::vector<std::vector<PrimaryPiece>>& walks() const { return walks_; }
    const LocusMap& map() const { return map_; }

private:
    using Part = std::pair<int64_t, int64_t>;
    struct Piece {
        size_t contig = 0;
        bool turned = false;
        int32_t first = 0, last = 0;          // reads, in the direction the contig is followed
        Part comes_over{0, 0}, goes_over{0, 0}; // on the contig: where the walk changes contigs; empty if it does not
    };
    struct Stretch { double gain = 0.0; size_t first = 0, last = 0; }; // evidence (nats), and the reads along the walk

    // The rows are counted in steps: from the start of a read to that of the next one.
    const ContigReads& c_;
    const LocusMap map_;
    std::vector<std::vector<int32_t>> held_;    // by contig and step: walks that hold it or another version of it
    std::vector<std::vector<uint8_t>> written_; // is it in one of them itself?
    std::vector<std::vector<int32_t>> of_;      // by contig: its matches
    std::vector<std::vector<PrimaryPiece>> walks_;

    std::vector<Piece> whole(size_t c) const { return {Piece{c, false, 0, (int32_t)c_.rows[c].size() - 1, {0, 0}, {0, 0}}}; }
    static int32_t towards(const Piece& p) { return p.turned ? -1 : 1; }
    int64_t end_of_step(size_t c, size_t i) const {
        const auto& row = c_.rows[c];
        return i + 1 < row.size() ? row[i + 1].beg : c_.circular[c] ? row[0].beg + c_.length[c] : row[i].end;
    }

    // The stretch of a walk that adds most. To cut a walk takes as much evidence as to join one.
    Stretch best_of(const std::vector<Piece>& walk) const {
        Stretch best;
        double sum = 0.0; // of the best stretch that ends here
        size_t n = 0, start = 0;
        for (const Piece& p : walk) {
            const auto& row = c_.rows[p.contig];
            for (int32_t i = p.first; ; i += towards(p)) {
                const auto& r = row[(size_t)i];
                const int32_t held = held_[p.contig][(size_t)i];
                const double worth = held == 0 ? 1.0 : std::min(1.0, r.depth / c_.locus * std::log1p(1.0 / (double)held) - 1.0);
                if (written_[p.contig][(size_t)i]) sum = -HUGE_VAL;
                else if (n > 0 && !(sum > -c_.bar)) { sum = -c_.bar; start = n; }
                sum += worth * c_.locus * (double)std::max<int64_t>(0, end_of_step(p.contig, (size_t)i) - r.beg) / c_.read_length;
                const bool to_the_end = i == p.last && &p == &walk.back();
                if (sum - (to_the_end ? 0.0 : c_.bar) > best.gain) best = {sum - (to_the_end ? 0.0 : c_.bar), start, n};
                ++n;
                if (i == p.last) break;
            }
        }
        return best;
    }

    static std::vector<Piece> cut(const std::vector<Piece>& walk, const Stretch& s) {
        std::vector<Piece> out;
        size_t n = 0;
        for (Piece p : walk) {
            const size_t beg = n, end = n + (size_t)std::abs(p.last - p.first) + 1;
            n = end;
            if (end <= s.first || beg > s.last) continue;
            const int32_t first = p.first;
            if (s.first >= beg) { p.first = first + towards(p) * (int32_t)(s.first - beg); p.comes_over = {0, 0}; }
            if (s.last < end) { p.last = first + towards(p) * (int32_t)(s.last - beg); p.goes_over = {0, 0}; }
            out.push_back(p);
        }
        return out;
    }

    void extend(std::vector<Piece>& walk, std::vector<uint8_t>& used) const {
        used[walk.front().contig] = 1u;
        for (const bool to_the_right : {true, false}) {
            while (true) {
                Piece& end = to_the_right ? walk.back() : walk.front();
                const bool forward = end.turned != to_the_right; // the direction, on its own contig, in which it leaves
                const int32_t entered = to_the_right ? end.first : end.last;
                int64_t farthest = std::llround(c_.bar * c_.read_length / c_.locus); // what goes on there has to be worth a join
                const SameLocus* way = nullptr;
                const Meeting* over = nullptr;
                std::vector<const Meeting*> ahead;
                for (int32_t m : of_[end.contig]) {
                    const SameLocus& s = map_.matches()[(size_t)m];
                    const bool is_a = (size_t)s.a == end.contig;
                    const size_t other = (size_t)(is_a ? s.b : s.a), side = (is_a ? forward : forward != s.turned) ? 1 : 0;
                    const int64_t gain = is_a ? s.beyond_b[side] - s.beyond_a[side] : s.beyond_a[side] - s.beyond_b[side];
                    if (used[other] || c_.circular[other] || gain <= farthest) continue;
                    ahead.clear();
                    for (const Meeting& q : s.places) if (forward ? (is_a ? q.i : q.j) > entered : (is_a ? q.i : q.j) < entered) ahead.push_back(&q);
                    if (ahead.empty()) continue;
                    farthest = gain;
                    way = &s;
                    over = ahead[ahead.size() / 2]; // as far as possible from the ends of both
                }
                if (way == nullptr) break;
                const bool is_a = (size_t)way->a == end.contig;
                const Part here = is_a ? Part{over->a0, over->a1} : Part{over->b0, over->b1}, there = is_a ? Part{over->b0, over->b1} : Part{over->a0, over->a1};
                Piece next;
                next.contig = (size_t)(is_a ? way->b : way->a);
                next.turned = end.turned != way->turned;
                used[next.contig] = 1u;
                const int32_t far = next.turned != to_the_right ? (int32_t)c_.rows[next.contig].size() - 1 : 0;
                if (to_the_right) {
                    end.last = is_a ? over->i : over->j;
                    end.goes_over = here;
                    next.comes_over = there;
                    next.first = is_a ? over->j : over->i;
                    next.last = far;
                    walk.push_back(next);
                } else {
                    end.first = is_a ? over->i : over->j;
                    end.comes_over = here;
                    next.goes_over = there;
                    next.last = is_a ? over->j : over->i;
                    next.first = far;
                    walk.insert(walk.begin(), next);
                }
            }
        }
    }

    // Marks what a walk holds: its own sequence, all other versions its reads meet, and of every contig at the same locus
    // what lies between two such places, unless most of that is missing here, or as far beyond the last ones as this walk
    // goes on.
    void hold(const std::vector<Piece>& walk) {
        std::vector<std::tuple<int32_t, int64_t, int64_t>> held;
        for (const Piece& p : walk) {
            const auto& own = c_.rows[p.contig];
            const int32_t lo = std::min(p.first, p.last), hi = std::max(p.first, p.last);
            const Part &left = p.turned ? p.goes_over : p.comes_over, &right = p.turned ? p.comes_over : p.goes_over;
            held.push_back({(int32_t)p.contig, left.first < left.second ? left.first : own[(size_t)lo].beg, right.first < right.second ? right.second : own[(size_t)hi].end});
            for (int32_t i = lo; i <= hi; ++i) {
                written_[p.contig][(size_t)i] = 1u;
                map_.meetings((int32_t)p.contig, i, [&](const Meeting& m) { held.push_back({m.b, m.b0, m.b1}); });
            }
            for (int32_t m : of_[p.contig]) {
                const SameLocus& s = map_.matches()[(size_t)m];
                const bool is_a = (size_t)s.a == p.contig;
                const int32_t other = is_a ? s.b : s.a;
                auto here = [&](const Meeting& q) { return is_a ? Part{q.a0, q.a1} : Part{q.b0, q.b1}; };
                auto there = [&](const Meeting& q) { return is_a ? Part{q.b0, q.b1} : Part{q.a0, q.a1}; };
                auto inside = [&](const Meeting& q) { const int32_t i = is_a ? q.i : q.j; return i >= lo && i <= hi; };
                auto between = [](const Part& x, const Part& y) { return Part{std::min(x.second, y.second), std::max(x.first, y.first)}; };
                for (size_t k = 0; k + 1 < s.places.size(); ++k) {
                    if (!inside(s.places[k]) || !inside(s.places[k + 1])) continue;
                    const Part x = between(here(s.places[k]), here(s.places[k + 1])), y = between(there(s.places[k]), there(s.places[k + 1]));
                    if (y.second > y.first && 2 * (x.second - x.first) >= y.second - y.first) held.push_back({other, y.first, y.second});
                }
                for (const bool after : {false, true}) {
                    const Meeting& q = after ? s.places.back() : s.places.front();
                    if (!inside(q)) continue;
                    const bool up = is_a ? after : after != s.turned, up_there = is_a ? after != s.turned : after; // towards the end of its contig
                    const int64_t goes_on = std::max<int64_t>(0, up ? own[(size_t)hi].end - here(q).second : here(q).first - own[(size_t)lo].beg);
                    if (up_there) held.push_back({other, there(q).second, there(q).second + goes_on});
                    else held.push_back({other, there(q).first - goes_on, there(q).first});
                }
            }
        }
        std::sort(held.begin(), held.end());
        for (size_t k = 0; k < held.size(); ) {
            const int32_t c = std::get<0>(held[k]);
            const auto& row = c_.rows[(size_t)c];
            int64_t to = INT64_MIN; // up to here all is marked
            size_t i = 0;
            for (; k < held.size() && std::get<0>(held[k]) == c; ++k) { // a step is held if its middle is
                const int64_t from = std::max(to, std::get<1>(held[k]));
                to = std::max(to, std::get<2>(held[k]));
                for (; i < row.size() && row[i].beg < to; ++i) {
                    const int64_t middle = (row[i].beg + end_of_step((size_t)c, i)) / 2;
                    if (middle >= to) break;
                    if (middle >= from) ++held_[(size_t)c][i];
                }
            }
        }
    }

    PrimaryPiece place(const Piece& p) const {
        const auto& row = c_.rows[p.contig];
        const int64_t len = c_.length[p.contig];
        const size_t lo = (size_t)std::min(p.first, p.last), hi = (size_t)std::max(p.first, p.last);
        auto at = [&](Part part, int64_t otherwise) { // a change of contigs, or an end
            if (part.first >= part.second) part = {otherwise, otherwise};
            ContigPlace q;
            q.contig = p.contig;
            q.contig_len = len;
            q.beg = std::clamp<int64_t>(part.first, 0, len);
            q.end = std::clamp<int64_t>(part.second, q.beg, len);
            return q;
        };
        PrimaryPiece out;
        out.contig = p.contig;
        out.turned = p.turned;
        out.left = at(p.turned ? p.goes_over : p.comes_over, lo == 0 ? 0 : row[lo].beg);
        out.right = at(p.turned ? p.comes_over : p.goes_over, hi + 1 == row.size() ? len : row[hi].end);
        return out;
    }
};

// The longest sequence two stretches share: where it begins in either, and its length.
static inline std::array<size_t, 3> longest_common(std::string_view a, std::string_view b) {
    struct State { std::array<int32_t, 5> next; int32_t link; int32_t length; int32_t end; }; // of the suffix automaton of a
    auto code = [](char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4; };
    std::vector<State> s;
    s.reserve(2 * a.size() + 1);
    s.push_back({{-1, -1, -1, -1, -1}, -1, 0, -1});
    int32_t last = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        const size_t c = (size_t)code(a[i]);
        const int32_t now = (int32_t)s.size();
        s.push_back({{-1, -1, -1, -1, -1}, 0, s[(size_t)last].length + 1, (int32_t)i});
        int32_t p = last;
        for (; p >= 0 && s[(size_t)p].next[c] < 0; p = s[(size_t)p].link) s[(size_t)p].next[c] = now;
        if (p >= 0) {
            const int32_t q = s[(size_t)p].next[c];
            if (s[(size_t)p].length + 1 == s[(size_t)q].length) {
                s[(size_t)now].link = q;
            } else {
                const int32_t copy = (int32_t)s.size();
                s.push_back(s[(size_t)q]);
                s.back().length = s[(size_t)p].length + 1;
                for (; p >= 0 && s[(size_t)p].next[c] == q; p = s[(size_t)p].link) s[(size_t)p].next[c] = copy;
                s[(size_t)q].link = s[(size_t)now].link = copy;
            }
        }
        last = now;
    }
    std::array<size_t, 3> best{0, 0, 0};
    int32_t at = 0;
    size_t n = 0;
    for (size_t j = 0; j < b.size(); ++j) {
        const size_t c = (size_t)code(b[j]);
        while (at > 0 && s[(size_t)at].next[c] < 0) { at = s[(size_t)at].link; n = (size_t)s[(size_t)at].length; }
        if (s[(size_t)at].next[c] >= 0) { at = s[(size_t)at].next[c]; ++n; }
        if (n > best[2]) best = {(size_t)s[(size_t)at].end + 1 - n, j + 1 - n, n};
    }
    return best;
}

// A stretch [beg, end) of a contig as it stands in a primary contig, from `at` on. The next one follows a change of contigs;
// `common` bases around it are the same in both.
struct WrittenPiece {
    size_t contig = 0;
    bool turned = false;
    int64_t beg = 0, end = 0, at = 0, common = 0;
    bool again = false; // see PrimaryPiece
};

// Writes a primary contig. Between two pieces it changes contigs within the longest sequence both have there, in the middle
// of what the walk has not yet left behind.
static inline std::string write_walk(const std::vector<PrimaryPiece>& walk, const std::vector<ContigRecord>& contigs, std::vector<WrittenPiece>* pieces = nullptr) {
    auto stretch = [&](size_t contig, bool turned, int64_t beg, int64_t end) {
        const int64_t clen = (int64_t)contigs[contig].seq.size();
        const int64_t b = std::clamp<int64_t>(beg, 0, clen), e = std::clamp<int64_t>(end, b, clen);
        const std::string s = contigs[contig].seq.substr((size_t)b, (size_t)(e - b));
        return turned ? carina::revcomp_keep_n(s) : s;
    };
    std::vector<WrittenPiece> out;
    for (const PrimaryPiece& p : walk) {
        const int64_t len_p = (int64_t)contigs[p.contig].seq.size();
        WrittenPiece now{p.contig, p.turned, std::clamp<int64_t>(p.left.beg, 0, len_p), std::clamp<int64_t>(p.right.end, 0, len_p), 0, 0, p.again};
        if (!out.empty()) {
            WrittenPiece& last = out.back();
            const PrimaryPiece& q = walk[out.size() - 1];
            const int64_t len_q = (int64_t)contigs[q.contig].seq.size();
            const ContigPlace &leave = q.turned ? q.left : q.right, &enter = p.turned ? p.right : p.left;
            const auto [i, j, n] = longest_common(stretch(q.contig, q.turned, leave.beg, leave.end), stretch(p.contig, p.turned, enter.beg, enter.end));
            const int64_t behind = q.turned ? leave.end - last.end : last.beg - leave.beg, end = (int64_t)(i + n);
            const int64_t from = std::max(behind, (int64_t)i), x = std::max(from, (from + end) / 2);
            const int64_t enter_span = std::max<int64_t>(0, enter.end - enter.beg);
            const int64_t y = std::clamp<int64_t>(x + (int64_t)j - (int64_t)i, 0, enter_span);
            if (q.turned) last.beg = std::clamp<int64_t>(leave.end - x, 0, len_q); else last.end = std::clamp<int64_t>(leave.beg + x, 0, len_q);
            if (p.turned) now.end = std::clamp<int64_t>(enter.end - y, 0, len_p); else now.beg = std::clamp<int64_t>(enter.beg + y, 0, len_p);
            last.common = std::max<int64_t>(0, end - from);
        }
        out.push_back(now);
    }
    std::string seq;
    for (WrittenPiece& p : out) {
        const int64_t clen = (int64_t)contigs[p.contig].seq.size();
        p.at = (int64_t)seq.size();
        p.beg = std::clamp<int64_t>(p.beg, 0, clen);
        p.end = std::clamp<int64_t>(p.end, p.beg, clen);
        seq += stretch(p.contig, p.turned, p.beg, p.end);
    }
    if (pieces) *pieces = std::move(out);
    return seq;
}

// Finds a piece again in the polished contig. When `known_turned` is 0 or 1 (from the polisher),
// only that post-polish strand is searched and whole-contig pieces skip anchor searching altogether.
static inline void relocate(PrimaryPiece& p, const ContigRecord& contig, int known_turned = -1) {
    const bool from_start = p.left.end == 0, to_end = p.right.beg == p.right.contig_len;
    const int64_t len = (int64_t)contig.seq.size();
    if (from_start && to_end && known_turned >= 0) {
        const bool turned = (known_turned > 0);
        p.left.beg = p.left.end = turned ? len : 0;
        p.right.beg = p.right.end = turned ? 0 : len;
        if (turned) { std::swap(p.left, p.right); p.turned = !p.turned; }
        return;
    }
    const int64_t lb0 = p.left.beg, le0 = p.left.end, rb0 = p.right.beg, re0 = p.right.end;
    bool fl = false, fr = false, tl = false, tr = false;
    if (!from_start) tl = relocate(p.left, contig, &fl, known_turned);
    if (!to_end) tr = relocate(p.right, contig, &fr, known_turned);
    bool turned = false;
    if (known_turned >= 0) {
        turned = (known_turned != 0);
    } else if (fl && fr) {
        turned = tr;
    } else if (fl) {
        turned = tl;
    } else if (fr) {
        turned = tr;
    } else {
        ContigPlace probe;
        if (from_start && !p.left.at_beg.empty()) { probe = p.left; tl = relocate(probe, contig, &fl); }
        if (!fl && to_end && !p.right.at_end.empty()) { probe = p.right; tr = relocate(probe, contig, &fr); }
        if (fl) turned = tl;
        else if (fr) turned = tr;
    }
    if (known_turned < 0 && !from_start && !fl && turned) {
        p.left.beg = std::clamp<int64_t>(len - le0, 0, len);
        p.left.end = std::clamp<int64_t>(len - lb0, p.left.beg, len);
    }
    if (known_turned < 0 && !to_end && !fr && turned) {
        p.right.beg = std::clamp<int64_t>(len - re0, 0, len);
        p.right.end = std::clamp<int64_t>(len - rb0, p.right.beg, len);
    }
    if (from_start) p.left.beg = p.left.end = turned ? len : 0;
    if (to_end) p.right.beg = p.right.end = turned ? 0 : len;
    if (turned) { std::swap(p.left, p.right); p.turned = !p.turned; }
}

// The places of guessed joins in a primary contig, and those where it changes contigs.
static inline void list_joins(const std::vector<ContigPlace>& joins, const std::vector<WrittenPiece>& pieces, const std::string& name, uint32_t& n_changes, std::vector<JoinRow>& rows) {
    const size_t first = rows.size();
    const int64_t total_len = pieces.empty() ? 0 : pieces.back().at + std::max<int64_t>(0, pieces.back().end - pieces.back().beg);
    for (size_t k = 0; k < pieces.size(); ++k) {
        const WrittenPiece& p = pieces[k];
        for (const ContigPlace& q : joins) if (q.contig == p.contig && q.beg >= p.beg && q.end <= p.end) {
            const int64_t jb = std::clamp<int64_t>(p.at + (p.turned ? p.end - q.end : q.beg - p.beg), 0, total_len);
            const int64_t je = std::clamp<int64_t>(p.at + (p.turned ? p.end - q.beg : q.end - p.beg), jb, total_len);
            rows.push_back({name, jb, je, q.id, q.loop ? "loop" : "join"});
        }
        if (k + 1 < pieces.size()) {
            const int64_t raw_b = pieces[k + 1].at - p.common / 2;
            const int64_t jb = std::clamp<int64_t>(raw_b, 0, total_len);
            const int64_t je = std::clamp<int64_t>(raw_b + p.common, jb, total_len);
            rows.push_back({name, jb, je, n_changes++, p.again ? "repeat" : "change"});
        }
    }
    std::sort(rows.begin() + (ptrdiff_t)first, rows.end(), [](const JoinRow& x, const JoinRow& y) { return std::make_tuple(x.beg, x.end, std::string_view(x.kind), x.id) < std::make_tuple(y.beg, y.end, std::string_view(y.kind), y.id); });
}

} // namespace carina::v10
