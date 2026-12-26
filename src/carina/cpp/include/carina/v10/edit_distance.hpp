#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace carina::v10::detail {

// Levenshtein distance. Furthest-reaching diagonals need O(n + d^2) steps, columns of 64 cells at a time O(n m / 64)
// whatever the distance is. The first way is given up once it has cost as much as the second one would.
class EditDistance {
public:
    int operator()(const std::string& a, const std::string& b) {
        const int64_t columns = ((int64_t)a.size() + 63) / 64 * (int64_t)b.size();
        const int d = by_diagonals(a, b, columns);
        return d >= 0 ? d : by_columns(a, b);
    }

    // -1 if the distance is not found within `steps` diagonals.
    int by_diagonals(const std::string& a, const std::string& b, int64_t steps) {
        const int n = (int)a.size(), m = (int)b.size();
        reach_.assign((size_t)(n + m + 3), -2); // furthest position in a on the diagonal k = position in b - position in a
        int* const at = reach_.data() + n + 1;
        for (int e = 0; ; ++e) {
            const int lo = std::max(-e, -n), hi = std::min(e, m);
            steps -= hi - lo + 1;
            if (steps < 0 && e > 0) return -1;
            int left = -2; // the diagonal before, one edit ago
            for (int k = lo; k <= hi; ++k) {
                const int was = at[k];
                int i = e == 0 ? 0 : std::max({left, was + 1, at[k + 1] + 1}); // one more base of b, a substitution, one more base of a
                left = was;
                i = std::min({i, n, m - k});
                if (i < 0 || i + k < 0) { at[k] = -2; continue; }
                i = slide(a, b, i, i + k);
                if (i == n && i + k == m) return e;
                at[k] = i;
            }
        }
    }

    // Bit-vectors of vertical differences (Myers 1999, Hyyro 2003), from end to end.
    int by_columns(const std::string& a, const std::string& b) {
        const size_t n = a.size(), W = (n + 63) / 64;
        if (n == 0) return (int)b.size();
        same_.assign(256 * W, 0ULL);
        for (size_t i = 0; i < n; ++i) same_[(size_t)(uint8_t)a[i] * W + i / 64] |= 1ULL << (i % 64);
        up_.assign(W, ~0ULL);
        down_.assign(W, 0ULL);
        const uint64_t last = 1ULL << ((n - 1) % 64);
        int d = (int)n;
        for (const char c : b) {
            const uint64_t* const eq = same_.data() + (size_t)(uint8_t)c * W;
            uint64_t up_in = 1ULL, down_in = 0ULL; // the first row grows by one per column
            for (size_t w = 0; w < W; ++w) {
                const uint64_t pv = up_[w], mv = down_[w], e = eq[w] | down_in;
                const uint64_t xv = eq[w] | mv, xh = (((e & pv) + pv) ^ pv) | e;
                uint64_t ph = mv | ~(xh | pv), mh = pv & xh;
                if (w + 1 == W) d += (ph & last ? 1 : 0) - (mh & last ? 1 : 0);
                const uint64_t up_out = ph >> 63, down_out = mh >> 63;
                ph = (ph << 1) | up_in;
                mh = (mh << 1) | down_in;
                up_[w] = mh | ~(xv | ph);
                down_[w] = ph & xv;
                up_in = up_out;
                down_in = down_out;
            }
        }
        return d;
    }

private:
    std::vector<int> reach_;
    std::vector<uint64_t> same_, up_, down_;

    static int slide(const std::string& a, const std::string& b, int i, int j) {
        const int n = (int)a.size(), m = (int)b.size();
        while (i + 8 <= n && j + 8 <= m) {
            uint64_t x, y;
            std::memcpy(&x, a.data() + i, 8);
            std::memcpy(&y, b.data() + j, 8);
            if (x != y) {
                if constexpr (std::endian::native == std::endian::little) {
                    return i + (std::countr_zero(x ^ y) >> 3);
                } else {
                    return i + (std::countl_zero(x ^ y) >> 3);
                }
            }
            i += 8; j += 8;
        }
        while (i < n && j < m && a[(size_t)i] == b[(size_t)j]) { ++i; ++j; }
        return i;
    }
};

} // namespace carina::v10::detail
