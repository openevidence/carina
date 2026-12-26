// Check every valid traceback cell against ordinary score DP, including cells
// that are visited but never taken by the final traceback. Also check ends and
// CIGAR output at the two call sites, in both directions and on reused scratch.
#include "carina/v10/hap_ec.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace {
namespace band = carina::v10::edit_band;

struct Grid {
    std::vector<int> previous, current;
    std::vector<std::uint8_t> directions;
    int stride = 0;

    int direction(int i, int j) const {
        return directions[std::size_t(i) * stride + j];
    }

    band::Endpoint score(const std::string& a, const std::string& b, int half,
                         bool extend, bool reverse, int drop) {
        constexpr int missing = -1000000000;
        const int m = int(a.size()), n = int(b.size());
        stride = n + 1;
        previous.resize(stride);
        current.resize(stride);
        directions.resize(std::size_t(m + 1) * stride);
        auto set = [&](int i, int j, int d) {
            directions[std::size_t(i) * stride + j] = std::uint8_t(d);
        };
        band::Endpoint result{};
        for (int j = 0; j <= std::min(n, half); ++j) {
            previous[j] = -5 * j;
            set(0, j, 2);
        }
        for (int i = 1; i <= m; ++i) {
            result.rows = i;
            if (i <= half) {
                current[0] = -5 * i;
                set(i, 0, 1);
            }
            int best = missing;
            for (int j = std::max(1, i - half); j <= std::min(n, i + half); ++j) {
                const bool same = a[reverse ? m - i : i - 1] == b[reverse ? n - j : j - 1];
                const int diag = previous[j - 1] + (same ? 2 : -4);
                const int up = j <= i - 1 + half ? previous[j] - 5 : missing;
                const int left = j - 1 >= i - half ? current[j - 1] - 5 : missing;
                current[j] = std::max({diag, up, left});
                set(i, j, current[j] == diag ? 0 : current[j] == up ? 1 : 2);
                if (extend && current[j] >= result.score) result = {i, j, i, current[j]};
                best = std::max(best, current[j]);
            }
            if (extend && best < result.score - drop) break;
            previous.swap(current);
        }
        if (!extend) { result.i = m; result.j = n; }
        return result;
    }
};

std::uint64_t cases, cells, stopped, traced;

[[noreturn]] void mismatch(const char* what, int i, int j) {
    std::cerr << "alignment mismatch: " << what << " in case " << cases
              << " at (" << i << ", " << j << ")\n";
    std::exit(1);
}

void check(const std::string& a, const std::string& b, int half, bool reverse, int drop) {
    static band::Scratch scratch;
    static Grid grid;
    const int m = int(a.size()), n = int(b.size());
    for (bool extend : {false, true}) {
        if (!extend && std::abs(m - n) > half) continue;
        ++cases;
        const auto x = grid.score(a, b, half, extend, reverse, drop);
        const auto y = extend
            ? band::fill<true>(a.data(), m, b.data(), n, half, reverse, drop, scratch)
            : band::fill<false>(a.data(), m, b.data(), n, half, reverse, drop, scratch);
        if (x.i != y.i || x.j != y.j || x.rows != y.rows || x.score != y.score)
            mismatch("endpoint", x.i, x.j);
        if (extend && x.rows < m) ++stopped;
        if (extend) {
            auto& t = scratch.extension;
            const auto z = t.run(a.data(), m, b.data(), n, half, reverse, drop);
            if (x.i != z.i || x.j != z.j || x.rows != z.rows || x.score != z.score) {
                mismatch("frontier", x.i, x.j);
            }
            for (int i = x.i, j = x.j; i || j;) {
                const bool same = i && j && a[reverse ? m - i : i - 1] == b[reverse ? n - j : j - 1];
                const auto dir = t.step(i, j, same);
                if (dir != grid.direction(i, j)) mismatch("frontier move", i, j);
                i -= int(dir != 2); j -= int(dir != 1);
            }
        }
        for (int i = 0; i <= x.rows; ++i) {
            for (int j = std::max(0, i - half); j <= std::min(n, i + half); ++j) {
                if (!i && !j) continue;
                ++cells;
                if (grid.direction(i, j) != scratch.direction(i, j)) mismatch("direction", i, j);
            }
        }
    }
}

// Each input pair here has mismatches at the first and last two positions
// and fits one extension window. No trimming, exact run or substitution-only
// shortcut should apply before the first DP.
void check_trace(const std::string& a, const std::string& b, bool extend, bool reverse) {
    static carina::v10::AlnScratchV10 scratch;
    static Grid grid;
    const int m = int(a.size()), n = int(b.size());
    const auto end = grid.score(a, b, extend ? 36 : 128, extend, reverse, 54);
    int i = end.i, j = end.j, eq = 0, sub = 0, gap = 0;
    std::vector<int> events;
    while (i || j) {
        const int dir = grid.direction(i, j);
        if (dir == 0) {
            events.push_back(0);
            if (a[reverse ? m - i : i - 1] == b[reverse ? n - j : j - 1]) ++eq;
            else ++sub;
            --i; --j;
        } else if (dir == 1) {
            events.push_back(2); --i; ++gap;
        } else {
            events.push_back(1); --j; ++gap;
        }
    }
    if (!reverse) std::reverse(events.begin(), events.end());
    int matches = 1, mismatches = 2, indels = 3;
    std::vector<std::uint32_t> cigar;
    if (extend) {
        cigar.push_back(5);
        carina::v10::xdrop_end_v10(a.data(), m, b.data(), n, reverse, i, j, cigar,
                                   matches, mismatches, indels, scratch);
        if (i != end.i || j != end.j) mismatch("extent", i, j);
    } else {
        if (!carina::v10::banded_nw_v10(a.data(), m, b.data(), n, 128, cigar,
                                         matches, mismatches, indels, scratch))
            mismatch("accepted span", m, n);
    }
    std::vector<int> actual;
    for (auto run : cigar) {
        if (!(run >> 2) || (!actual.empty() && actual.back() == int(run & 3)))
            mismatch("noncanonical run", m, n);
        actual.insert(actual.end(), run >> 2, int(run & 3));
    }
    if (matches != eq + 1 || mismatches != sub + 2 || indels != gap + 3 || actual != events)
        mismatch("traceback", m, n);
    ++traced;
}

// Integrate step-by-step, without a lookup table. Exhaust all legal sign
// patterns for short spans and include tails of each possible machine length.
void check_peak(band::Word p, band::Word q, int n) {
    const auto valid = ~band::Word{} >> (band::width - n);
    p |= ~valid;
    q &= valid;
    int score = 0, best = -1000, where = 0;
    band::detail::peak(p, q, n, 41, score, best, where);
    int sum = 0, high = -1000, col = 0;
    for (int j = 0; j < n; ++j) {
        sum += 1 + 6 * (int((q >> j) & 1) - int((p >> j) & 1));
        if (sum >= high) { high = sum; col = 41 + j + 1; }
    }
    if (score != sum || best != high || where != col) mismatch("peak", n, col);
}

std::string binary(int i) {
    std::string s;
    while (i > 1) { s.push_back(i & 1 ? 'A' : 'G'); i /= 2; }
    return s;
}
} // namespace

int main() {
    // Scores 1, -4, -3, -2, -1, 0, 1: a tied maximum across a block boundary.
    check_peak(2, 0, 7);
    std::mt19937_64 rng(145451);
    for (int n = 1; n <= band::width; ++n) {
        if (n <= 6) {
            for (unsigned p = 0; p < (1u << n); ++p)
                for (unsigned q = 0; q < (1u << n); ++q)
                    if (!(p & q)) check_peak(p, q, n);
        }
        for (int j = 0; j < 100; ++j) {
            const auto p = rng(), q = rng() & ~p;
            check_peak(p, q, n);
        }
    }
    for (int i = 2; i < 64; ++i) for (int j = 2; j < 64; ++j) {
        const auto a = binary(i), b = binary(j);
        for (int k = 0; k <= 6; ++k) for (bool reverse : {false, true}) {
            check(a, b, k, reverse, 54);
            check(a, b, k, reverse, 0);
        }
    }
    const int spans[] = {1, 2, 3, 5, 6, 7, 11, 12, 13, 30, 31, 32, 33, 35, 36, 37,
                         62, 63, 64, 65, 66, 71, 72, 73, 126, 127, 128, 129, 193,
                         256, 257, 511, 512, 1199, 1200, 1201, 1999, 2000};
    for (int half : {0, 1, 2, 5, 12, 16, 31, 32, 33, 36, 63, 64, 65, 127, 128}) {
        for (int n : spans) {
            std::string a(n, 'A'), b(n, 'A');
            check(a, b, half, false, 54);
            for (int j = 0; j < n; ++j) { a[j] = char(rng() % 256); b[j] = char(rng() % 256); }
            check(a, b, half, true, 54);
        }
    }
    for (int i = 0; i < 1200; ++i) {
        const int n = 1 + rng() % 265, m = 1 + rng() % 265, half = rng() % 129;
        std::string a(n, 'A'), b(m, 'A');
        for (char& c : a) c = "GTNAC"[rng() % 5];
        for (char& c : b) c = "GTNAC"[rng() % 5];
        check(a, b, half, i & 1, i % 78);
    }
    for (int n : spans) if (n >= 5) {
        std::string a(n, 'A');
        for (char& c : a) c = "GTAC"[rng() % 4];
        a[0] = a[1] = a[n - 2] = a[n - 1] = 'T';
        for (int remove = 0; remove <= std::min(n - 4, 32); ++remove) {
            auto b = a;
            b.erase((n - remove) / 2, remove);
            b[0] = b[1] = b[b.size() - 2] = b.back() = 'A';
            check_trace(a, b, false, false);
            if (n <= 1200) {
                check_trace(a, b, true, false);
                check_trace(a, b, true, true);
            }
        }
    }
    // Edge cases: empty strings (n=0 / m=0) and wide half-bands > 128 (multi-word DP).
    check("", "", 0, false, 0);
    check("", "", 16, true, 10);
    check("", "ACGTACGT", 16, false, 20);
    check("ACGTACGT", "", 16, true, 20);
    for (int half : {129, 160, 192}) {
        std::string a(240, 'A'), b(240, 'A');
        for (char& c : a) c = "ACGT"[rng() % 4];
        for (char& c : b) c = "ACGT"[rng() % 4];
        check(a, b, half, false, 54);
        check(a, b, half, true, 54);
    }
    // Half-periodic period-6 sequences create equal-penalty (6*d+k) ties at different edit depths;
    // pins Extension's descending-d (largest-column) tie-breaking rule in both directions.
    for (int trial = 0; trial < 200; ++trial) {
        const std::string unit = (trial & 1) ? "ACGTAC" : "GTTACG";
        std::string a, b;
        const int n = 36 + int(rng() % 72), m = 36 + int(rng() % 72);
        a.reserve((size_t)n); b.reserve((size_t)m);
        for (int i = 0; i < n; ++i) a.push_back((rng() % 10 == 0) ? "ACGT"[rng() & 3] : unit[(size_t)(i % 6)]);
        for (int i = 0; i < m; ++i) b.push_back((rng() % 10 == 0) ? "ACGT"[rng() & 3] : unit[(size_t)((i + (trial % 6)) % 6)]);
        for (int half : {6, 12, 24, 36}) {
            check(a, b, half, false, 54);
            check(a, b, half, true, 54);
            check(a, b, half, false, 12);
        }
    }
    std::cout << "checked " << cases << " grids, " << cells << " cells, "
              << stopped << " early stops, " << traced << " traces\n";
}
