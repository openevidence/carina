#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstring>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace carina::v10::edit_band {
using Word = std::uint64_t;
constexpr int width = 64;

// Masks are numbered left to right from the least significant bit.
struct Gradient { Word positive, negative; };
struct Direction { Word up, left; };
struct Endpoint { int i, j, rows, score; };

// When only the best extension is traced, a record is one reachable
// diagonal, not one row of the matrix. At k=i-j the score is
//     2*i - (6*d + k),   d = banded edit distance.
// For fixed k the prefixes reachable within d edits form an initial
// interval: deleting the last letter of both strings cannot increase
// distance. In an optimal alignment remove the final diagonal step, or
// remove the last gap and shorten the consumption of the other letter to
// a gap; the intervening gap run stays between its old extremes.
//
// Visit (d,k) in increasing penalty 6*d+k. The first record reaching a
// new row therefore certifies its best score. For equal penalty, largest
// d gives largest column, as in a left-to-right scan with >=. A block
// of newly reached rows has slope +2, so only the first can X-drop and
// only the last can set the new record. The three predecessor penalties
// are smaller by 5, 6 or 7. No score limit or truncation is needed.
class Extension {
    std::vector<int> far_;
    int band_ = 0, stride_ = 0, used_ = 0;
    int* row(int d) { return far_.data() + std::size_t(d) * stride_ + band_ + 2; }
    int reach(int d, int k) {
        return k < -band_ || k > band_ || k < -d || k > d ? -1 : row(d)[k];
    }
    template<bool reverse>
    static int snake(const char* a, int m, const char* b, int n, int i, int k, int limit) {
        constexpr int block = sizeof(Word);
        while (i <= limit - block) {
            Word x, y;
            std::memcpy(&x, a + (reverse ? m - i - block : i), block);
            std::memcpy(&y, b + (reverse ? n - i + k - block : i - k), block);
            if (x != y) {
                if constexpr (reverse == (std::endian::native == std::endian::little))
                    return i + std::countl_zero(x ^ y) / 8;
                else return i + std::countr_zero(x ^ y) / 8;
            }
            i += block;
        }
        while (i < limit && a[reverse ? m - i - 1 : i] == b[reverse ? n - i + k - 1 : i - k]) ++i;
        return i;
    }
    template<bool reverse>
    Endpoint search(const char* a, int m, const char* b, int n, int half, int drop) {
        band_ = std::min(half, std::max(m, n));
        stride_ = 2 * band_ + 5;
        Endpoint end{};
        used_ = 0;
        const int last = n ? std::min(m, n + band_) : 0;
        int next = 1, made = -1;
        for (int cost = 0; next <= last; ++cost) {
            // Every future record has at least this penalty.
            if (2 * next - cost < end.score - drop) { end.rows = next; return end; }
            const int low = std::max((cost + 6) / 7, (cost - band_ + 5) / 6);
            const int high = std::min(cost / 5, (cost + band_) / 6);
            if (high > made) {
                made = high;
                const auto size = std::size_t(high + 1) * stride_;
                if (far_.size() < size) far_.resize(size);
                // Adjacent levels differ in width by at most one. Two
                // guards on each side therefore cover all three parents.
                int* v = row(high);
                const int w = std::min(band_, high);
                v[-w-2] = v[-w-1] = v[w+1] = v[w+2] = -1;
            }
            for (int d = high; d >= low; --d) {
                const int k = cost - 6 * d;
                int& to = row(d)[k];
                if (k < -n || k > m) { to = -1; continue; }
                int i = 0;
                if (d) {
                    const int* p = &to - stride_;
                    i = std::max({p[0] + 1, p[-1] + 1, p[1]});
                }
                const int limit = std::min(m, n + k);
                i = to = snake<reverse>(a, m, b, n, std::min(i, limit), k, limit);
                if (i < next || i <= k) continue;
                if (2 * i - cost >= end.score) {
                    end = {i, i - k, i, 2 * i - cost};
                    used_ = d;
                }
                next = i + 1;
                if (next > last) break;
            }
        }
        end.rows = std::min(m, next);
        return end;
    }
public:
    Endpoint run(const char* a, int m, const char* b, int n, int half, bool reverse, int drop) {
        return reverse ? search<true>(a, m, b, n, half, drop) : search<false>(a, m, b, n, half, drop);
    }
    // Consume the optimal traceback in reverse, diagonal before up before
    // left. Reachability at d-1 answers each predecessor test exactly.
    std::uint8_t step(int i, int j, bool same) {
        if (same) return 0;
        --used_;
        if (!i) return 2;
        if (!j) return 1;
        if (reach(used_, i-j) >= i-1) return 0;
        if (reach(used_, i-j-1) >= i-1) return 1;
        return 2;
    }
};

struct Scratch {
    Extension extension;
    std::vector<Direction> traceback;
    std::vector<Gradient> slopes;
    std::vector<Word> matches;
    int half = 0, stride = 0;

    std::uint8_t direction(int i, int j) const {
        if (!i) return 2;
        if (!j) return 1;
        const int from = std::max(0, i - half - 1) / width;
        const auto& d = traceback[std::size_t(i - 1) * stride + (j - 1) / width - from];
        const Word bit = Word{1} << ((j - 1) % width);
        return d.up & bit ? 1 : d.left & bit ? 2 : 0;
    }
};

// A table of all short walks avoids a per-column loop in X-drop. Six steps
// occupy 12 KiB: two bit masks address three signed bytes. This changes no
// candidate or stopping rule. Off-band final steps are strictly decreasing.
namespace detail {
constexpr int block = 6;
constexpr int mask = (1 << block) - 1;
struct Walk { std::int8_t end, best, where; };
inline constexpr auto walks = [] {
    std::array<Walk, 1 << (2 * block)> v{};
    for (std::size_t k = 0; k < v.size(); ++k) {
        Walk a{0, -6, 0};
        for (int j = 0; j < block; ++j) {
            a.end += 1 + 6 * (int((k >> (j + block)) & 1) - int((k >> j) & 1));
            if (a.end >= a.best) { a.best = a.end; a.where = std::int8_t(j + 1); }
        }
        v[k] = a;
    }
    return v;
}();

inline void peak(Word pos, Word neg, int n, int origin, int& score, int& best, int& col) {
    for (int offset = 0; offset < n; offset += block) {
        const int take = std::min(block, n - offset);
        const Word p = pos | (~Word{} << take);
        const auto a = walks[((neg & mask) << block) | (p & mask)];
        if (score + a.best >= best) { best = score + a.best; col = origin + offset + a.where; }
        score += a.end;
        pos >>= block;
        neg >>= block;
    }
    // Padded steps after the last real column scored -5 each.
    score += 5 * ((block - n % block) % block);
}
} // namespace detail

// Match +2, substitution -4, gap -5 gives S(i,j) = i+j-6*D(i,j), where D
// is unit edit distance on exactly the same band. Adjacent valid D entries
// differ by at most one. Relative to D(i-1,j-1) the three increments are
// mismatch, 1+h and 1+v (horizontal difference above, vertical at left).
// A missing predecessor behaves like +1 and cannot win. The zero increment
// propagates right through consecutive positive h; ordinary unsigned word
// addition realizes that recurrence, with vertical signs carried to the
// next word. Preserve diagonal > up > left on ties, not just the distance.
template<bool Extend>
inline Endpoint fill(const char* a, int m, const char* b, int n, int half,
                     bool reverse, int drop, Scratch& sc) {
    const int words = (n + width - 1) / width;
    sc.half = half;
    sc.stride = std::min(words, (2 * half + width + width - 1) / width);
    const auto size = std::size_t(m) * sc.stride;
    if (sc.traceback.size() < size) sc.traceback.resize(size);
    sc.slopes.assign(words, {~Word{}, 0});
    std::array<uint16_t, 256> slot_of;
    slot_of.fill(UINT16_MAX);
    uint16_t n_slots = 0;
    int indexed = 0, prior_first = 0;
    Endpoint result{};
    for (int i = 1; i <= m; ++i) {
        result.rows = i;
        const int lo = std::max(0, i - half - 1), hi = std::min(n, i + half);
        if (lo >= hi) break;
        const int first = lo / width, last = (hi - 1) / width;
        const int until = std::min(n, (last + 1) * width);
        for (; indexed < until; ++indexed) {
            const auto ch = static_cast<unsigned char>(b[reverse ? n - 1 - indexed : indexed]);
            uint16_t& sl = slot_of[ch];
            if (sl == UINT16_MAX) {
                sl = n_slots++;
                if (sc.matches.size() < (std::size_t)n_slots * (std::size_t)words) {
                    sc.matches.resize(std::max<std::size_t>(8u, (std::size_t)n_slots) * (std::size_t)words);
                }
                std::fill_n(sc.matches.data() + (std::size_t)sl * (std::size_t)words, words, Word{});
            }
            sc.matches[(std::size_t)sl * (std::size_t)words + (std::size_t)(indexed / width)] |= Word{1} << (indexed % width);
        }
        const auto ch = static_cast<unsigned char>(a[reverse ? m - i : i - 1]);
        const uint16_t sl_a = slot_of[ch];
        const Word* match = (sl_a != UINT16_MAX) ? (sc.matches.data() + (std::size_t)sl_a * (std::size_t)words) : nullptr;
        auto* row = sc.traceback.data() + std::size_t(i - 1) * sc.stride;
        int score = lo ? prior_first - 5 : -5 * i;
        int best = -5 * (m + n) - 1, col = 0;
        Word cp = 1, cn = 0;
        for (int w = first; w <= last; ++w) {
            const int start = w == first ? lo % width : 0;
            const int end = w == last ? (hi - 1) % width + 1 : width;
            const Word valid = (~Word{} << start) & (~Word{} >> (width - end));
            const Word eq = match ? (match[w] & valid) : 0;
            const Word hp = sc.slopes[w].positive & valid, hn = sc.slopes[w].negative & valid;
            const Word g = eq | hn | cn;
            const Word z = g | ((((g & hp) + hp) ^ hp));
            const Word next_n = z & hp, next_p = hn | ~(z | hp);
            const Word vn = (next_n << 1) | cn, vp = (next_p << 1) | cp;
            row[w - first] = {hn & ~eq, vn & ~(eq | hn)};
            cp = next_p >> (width - 1);
            cn = next_n >> (width - 1);
            const Word pos = vn | ~(z | vp), neg = z & vp;
            sc.slopes[w] = {pos | ~valid, neg & valid};
            if constexpr (Extend) {
                // When column zero has been clipped, the virtual leftmost
                // score came from the previous row's first cell minus five.
                const int len = end - start;
                const Word used = ~Word{} >> (width - len);
                const Word p = (pos >> start) | ~used, q = (neg >> start) & used;
                if (w == first) prior_first = score + 1 + 6 * (int(q & 1) - int(p & 1));
                detail::peak(p, q, len, w * width + start, score, best, col);
            }
        }
        if constexpr (Extend) {
            if (best >= result.score) { result.score = best; result.i = i; result.j = col; }
            if (best < result.score - drop) break;
        }
    }
    if constexpr (!Extend) { result.i = m; result.j = n; result.rows = m; }
    return result;
}

inline unsigned dna_slot(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 0u;
        case 'C': case 'c': return 1u;
        case 'G': case 'g': return 2u;
        case 'T': case 't': return 3u;
        case 'N': case 'n': return 4u;
        default: return 5u;
    }
}

inline Endpoint fill_dna(const char* a, int m, const char* b, int n, int half, Scratch& sc) {
    const int words = (n + width - 1) / width;
    sc.half = half;
    sc.stride = std::min(words, (2 * half + width + width - 1) / width);
    const auto size = std::size_t(m) * sc.stride;
    if (sc.traceback.size() < size) sc.traceback.resize(size);
    sc.slopes.assign(words, {~Word{}, 0});
    if (sc.matches.size() < 6u * (std::size_t)words) sc.matches.resize(6u * (std::size_t)words);
    std::fill_n(sc.matches.data(), 6u * (std::size_t)words, Word{});
    int indexed = 0;
    Endpoint result{};
    for (int i = 1; i <= m; ++i) {
        const int lo = std::max(0, i - half - 1), hi = std::min(n, i + half);
        if (lo >= hi) break;
        const int first = lo / width, last = (hi - 1) / width;
        const int until = std::min(n, (last + 1) * width);
        for (; indexed < until; ++indexed) {
            const unsigned sl = dna_slot(b[indexed]);
            if (sl < 5u) sc.matches[sl * (std::size_t)words + (std::size_t)(indexed / width)] |= Word{1} << (indexed % width);
        }
        const unsigned sl_a = dna_slot(a[i - 1]);
        const Word* const match = sc.matches.data() + sl_a * (std::size_t)words;
        auto* row = sc.traceback.data() + std::size_t(i - 1) * sc.stride;
        Word cp = 1, cn = 0;
        for (int w = first; w <= last; ++w) {
            const int start = w == first ? lo % width : 0;
            const int end = w == last ? (hi - 1) % width + 1 : width;
            const Word valid = (~Word{} << start) & (~Word{} >> (width - end));
            const Word eq = match[w] & valid;
            const Word hp = sc.slopes[w].positive & valid, hn = sc.slopes[w].negative & valid;
            const Word g = eq | hn | cn;
            const Word z = g | ((((g & hp) + hp) ^ hp));
            const Word next_n = z & hp, next_p = hn | ~(z | hp);
            const Word vn = (next_n << 1) | cn, vp = (next_p << 1) | cp;
            row[w - first] = {hn & ~eq, vn & ~(eq | hn)};
            cp = next_p >> (width - 1);
            cn = next_n >> (width - 1);
            const Word pos = vn | ~(z | vp), neg = z & vp;
            sc.slopes[w] = {pos | ~valid, neg & valid};
        }
    }
    result.i = m; result.j = n; result.rows = m;
    return result;
}
} // namespace carina::v10::edit_band
