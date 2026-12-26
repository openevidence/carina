#pragma once

#include "carina/common.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#endif

namespace carina_ext::packed_runs {

// Store convention: split longer runs, starting at the beginning of the
// requested strand. This makes the two directions asymmetric for long runs.
inline constexpr uint32_t kRunLimit = 65000u;

// There are four two-bit bases per byte. A run ends at a position if
// and only if the next base differs, so a byte and one two-bit lookahead
// completely specify the emitted bases. Only the length of the first
// emitted run can depend on the preceding byte.
struct RunByte {
    char bases[4]{};
    uint16_t lengths[4]{};
    uint16_t open_mask = 0;  // all ones if no run ends here
    uint8_t count = 0;
    uint8_t tail = 0;        // bases carried out of this byte
};

template<bool Reverse>
constexpr auto make_run_bytes() {
    std::array<RunByte, 1u << 10> result{};
    for (unsigned key = 0; key < result.size(); ++key) {
        auto& q = result[key];
        auto at = [key](unsigned pos) {
            if (pos == 4) return key >> 8;
            return (key >> (2 * (Reverse ? 3 - pos : pos))) & 3u;
        };
        for (unsigned i = 0; i < 4; ++i) {
            ++q.tail;
            if (at(i) == at(i + 1)) continue;
            q.bases[q.count] = "ACGT"[at(i) ^ (Reverse ? 3u : 0u)];
            q.lengths[q.count++] = q.tail;
            q.tail = 0;
        }
        if (q.count == 0) q.open_mask = UINT16_MAX;
    }
    return result;
}

template<bool Reverse>
inline constexpr auto run_bytes = make_run_bytes<Reverse>();

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
// Each bit marks the last member of a run. Its set-bit rank gives the
// destination, and the distance from the previous set bit gives the count.
struct alignas(16) RunMask {
    uint8_t pick[8]{};
    uint8_t delta[8]{};
};
struct EmitInfo {
    uint16_t open_mask = 0;
    uint8_t count = 0;
    uint8_t tail = 0;
};
struct RunTable {
    RunMask mask[256]{};
    EmitInfo step[256]{};
    constexpr RunTable() {
        for (unsigned m = 0; m < 256; ++m) {
            auto& w = mask[m];
            auto& t = step[m];
            for (unsigned i = 0; i < 8; ++i) {
                ++t.tail;
                if (!((m >> i) & 1u)) continue;
                w.pick[t.count] = (uint8_t)i;
                w.delta[t.count++] = t.tail;
                t.tail = 0;
            }
            if (!m) t.open_mask = UINT16_MAX;
        }
    }
};
inline constexpr RunTable select_runs{};

__attribute__((target("ssse3,sse4.1"),always_inline))
inline void compact8(unsigned m, __m128i letters, char* bases,
                     uint16_t* runs, size_t& pos, unsigned& carry) noexcept {
    const auto& t = select_runs.step[m];
    const auto p = _mm_load_si128((const __m128i*)&select_runs.mask[m]);
    const auto b = _mm_shuffle_epi8(letters, p);
    const auto l = _mm_cvtepu8_epi16(_mm_srli_si128(p, 8));
    const auto r = _mm_add_epi16(l, _mm_cvtsi32_si128((int)carry));
    _mm_storel_epi64((__m128i*)(bases + pos), b);
    _mm_storeu_si128((__m128i*)(runs + pos), r);
    carry = (carry & t.open_mask) + t.tail;
    pos += t.count;
}

__attribute__((target("ssse3,sse4.1"),always_inline))
inline void compact16(__m128i a, __m128i next, char* bases, uint16_t* runs,
                      size_t& pos, unsigned& carry) noexcept {
    const auto b = _mm_alignr_epi8(next, a, 1);
    const unsigned ends = ~(unsigned)_mm_movemask_epi8(_mm_cmpeq_epi8(a, b));
    compact8(ends & 255u, a, bases, runs, pos, carry);
    compact8((ends >> 8) & 255u, _mm_srli_si128(a, 8), bases, runs, pos, carry);
}

// Called only after aligning the reverse traversal to a packed byte. Each
// iteration has a real lookahead in the requested direction. Overlapping
// writes for unused lanes require at most 64 extra destination slots.
struct Position {
    size_t done, written;
    unsigned carry;
};

template<bool Reverse>
__attribute__((target("ssse3,sse4.1")))
inline bool blocks(const uint8_t* data, size_t n, size_t count,
                   char* bases, uint16_t* runs, Position& pos) noexcept {
    auto [done, written, carry] = pos;
    const auto letters = Reverse ? _mm_setr_epi8('T','G','C','A',0,0,0,0,0,0,0,0,0,0,0,0)
                                 : _mm_setr_epi8('A','C','G','T',0,0,0,0,0,0,0,0,0,0,0,0);
    const auto mask = _mm_set1_epi8(3);
    while (n - done > 64) {
        if (carry > kRunLimit - 64 || written > count) return false;
        const size_t j = Reverse ? (n - done) / 4 - 16 : done / 4;
        auto a = _mm_loadu_si128((const __m128i*)(data + j));
        if constexpr (Reverse) {
            a = _mm_shuffle_epi8(a, _mm_setr_epi8(15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0));
        }
        const auto b = _mm_srli_epi16(a, 2);
        const auto c = _mm_srli_epi16(a, 4);
        const auto d = _mm_srli_epi16(a, 6);
        const auto p = _mm_unpacklo_epi8(Reverse ? d : a, Reverse ? c : b);
        const auto q = _mm_unpacklo_epi8(Reverse ? b : c, Reverse ? a : d);
        const auto r = _mm_unpackhi_epi8(Reverse ? d : a, Reverse ? c : b);
        const auto s = _mm_unpackhi_epi8(Reverse ? b : c, Reverse ? a : d);
        const auto u = _mm_shuffle_epi8(letters, _mm_and_si128(mask, _mm_unpacklo_epi16(p, q)));
        const auto v = _mm_shuffle_epi8(letters, _mm_and_si128(mask, _mm_unpackhi_epi16(p, q)));
        const auto w = _mm_shuffle_epi8(letters, _mm_and_si128(mask, _mm_unpacklo_epi16(r, s)));
        const auto z = _mm_shuffle_epi8(letters, _mm_and_si128(mask, _mm_unpackhi_epi16(r, s)));
        const auto lookahead = _mm_cvtsi32_si128(Reverse ? "TGCA"[data[j - 1] >> 6] : "ACGT"[data[j + 16] & 3u]);
        compact16(u, v, bases, runs, written, carry);
        compact16(v, w, bases, runs, written, carry);
        compact16(w, z, bases, runs, written, carry);
        compact16(z, lookahead, bases, runs, written, carry);
        done += 64;
    }
    pos = {done, written, carry};
    return true;
}
#endif

// Writes only complete runs, allowing overlapping writes of unused slots at
// each step. A stale recorded count or a possible long-run split requests
// a scalar replay of the read. No padding is needed on the input.
template<bool Reverse>
inline bool transduce(const uint8_t* data, uint32_t n, uint32_t recorded,
                      carina::RLESeq& out) {
    constexpr size_t slack = 64;  // full-block stores
    const size_t count = std::min(recorded, n);
    if (count > SIZE_MAX - slack) return false;
    out.bases.resize(count + slack);
    out.runs.resize(count + slack);
    char* bases = out.bases.data();
    uint16_t* runs = out.runs.data();
    size_t done = 0, written = 0;
    unsigned carry = 0;
    auto one = [&]() {
        const size_t i = Reverse ? n - 1 - done : done;
        const unsigned b = (data[i / 4] >> (2 * (i % 4))) & 3u;
        ++done;
        if (++carry > kRunLimit) return false;
        if (done < n) {
            const size_t j = Reverse ? i - 1 : i + 1;
            if (b == ((data[j / 4] >> (2 * (j % 4))) & 3u)) return true;
        }
        if (written == count) return false;
        bases[written] = "ACGT"[b ^ (Reverse ? 3u : 0u)];
        runs[written++] = static_cast<uint16_t>(carry);
        carry = 0;
        return true;
    };
    // Skip padding in the last byte of a reverse traversal.
    if constexpr (Reverse) {
        while (done < n % 4) if (!one()) return false;
    }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (__builtin_cpu_supports("ssse3") && __builtin_cpu_supports("sse4.1")) {
        Position pos{done, written, carry};
        if (!blocks<Reverse>(data, n, count, bases, runs, pos)) return false;
        done = pos.done;
        written = pos.written;
        carry = pos.carry;
    }
#endif
    // The final byte must end a run even if its padding would match it.
    while (n - done > 4) {
        const size_t i = Reverse ? (n - done) / 4 - 1 : done / 4;
        const unsigned next = Reverse ? data[i - 1] >> 6 : data[i + 1] & 3u;
        const auto& q = run_bytes<Reverse>[data[i] + (next << 8)];
        if (carry > kRunLimit - 4 || written > count) return false;
        uint16_t lengths[4];
        std::memcpy(lengths, q.lengths, sizeof(lengths));
        lengths[0] += static_cast<uint16_t>(carry);
        std::memcpy(bases + written, q.bases, sizeof(q.bases));
        std::memcpy(runs + written, lengths, sizeof(lengths));
        carry = (carry & q.open_mask) + q.tail;
        done += 4;
        written += q.count;
    }
    if (written > count) return false;
    while (done < n) if (!one()) return false;
    if (written != recorded) return false;
    out.bases.resize(written);
    out.runs.resize(written);
    return true;
}

template<bool Reverse>
inline void decode(const uint8_t* data, uint32_t n, uint32_t recorded,
                   carina::RLESeq& out) {
    out.raw_len = static_cast<int>(n);
    if (n && transduce<Reverse>(data, n, recorded, out)) return;
    out.bases.clear();
    out.runs.clear();
    for (uint32_t pos = 0; pos < n; ++pos) {
        const uint32_t i = Reverse ? n - 1 - pos : pos;
        const unsigned code = (data[i / 4] >> (2 * (i % 4))) & 3u;
        const char base = "ACGT"[code ^ (Reverse ? 3u : 0u)];
        if (!out.bases.empty() && out.bases.back() == base && out.runs.back() < kRunLimit) {
            ++out.runs.back();
        } else {
            out.bases.push_back(base);
            out.runs.push_back(1);
        }
    }
}

} // namespace carina_ext::packed_runs
