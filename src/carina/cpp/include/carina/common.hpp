#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <zlib.h>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace carina {

static inline void trim_heap() noexcept {
#if defined(__GLIBC__)
    ::malloc_trim(0);
#endif
}

static inline char comp_base(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'A';
    }
}

static inline uint8_t base2code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 0;
    }
}

static inline char code2base(uint8_t b) {
    static const char T[4] = {'A', 'C', 'G', 'T'};
    return T[b & 3];
}

static inline bool has_gz_suffix(const std::string& path) noexcept {
    if (path.size() < 3) return false;
    const size_t n = path.size();
    return path[n - 3] == '.' &&
           (path[n - 2] == 'g' || path[n - 2] == 'G') &&
           (path[n - 1] == 'z' || path[n - 1] == 'Z');
}

static inline bool is_iupac_base(char c) noexcept {
    switch (c) {
        case 'A': case 'C': case 'G': case 'T': case 'U':
        case 'R': case 'Y': case 'S': case 'W': case 'K':
        case 'M': case 'B': case 'D': case 'H': case 'V': case 'N':
        case 'a': case 'c': case 'g': case 't': case 'u':
        case 'r': case 'y': case 's': case 'w': case 'k':
        case 'm': case 'b': case 'd': case 'h': case 'v': case 'n':
            return true;
        default:
            return false;
    }
}

static inline bool is_valid_iupac_seq(const std::string& s) noexcept {
    for (char c : s) {
        if (!is_iupac_base(c)) return false;
    }
    return true;
}

static inline std::string revcomp(const std::string& s) {
    std::string rc(s.size(), 'A');
    size_t n = s.size();
    for (size_t i = 0; i < n; ++i) {
        rc[i] = comp_base(s[n - 1 - i]);
    }
    return rc;
}

static inline std::string normalize_seq_keep_n(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    for (char c : s) {
        switch (c) {
            case 'A': case 'a': out.push_back('A'); break;
            case 'C': case 'c': out.push_back('C'); break;
            case 'G': case 'g': out.push_back('G'); break;
            case 'T': case 't': out.push_back('T'); break;
            default: out.push_back('N'); break;
        }
    }
    return out;
}

static inline std::string revcomp_keep_n(const std::string& s) {
    std::string rc(s.size(), 'N');
    size_t n = s.size();
    for (size_t i = 0; i < n; ++i) {
        switch (s[n - 1 - i]) {
            case 'A': case 'a': rc[i] = 'T'; break;
            case 'C': case 'c': rc[i] = 'G'; break;
            case 'G': case 'g': rc[i] = 'C'; break;
            case 'T': case 't': rc[i] = 'A'; break;
            default: rc[i] = 'N'; break;
        }
    }
    return rc;
}

// Deterministic 64-bit SplitMix hash
static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Deterministic 128-bit sequence hash for collision-free canonical sorting
struct Hash128 {
    uint64_t h1 = 0, h2 = 0;
    bool operator<(const Hash128& o) const {
        return h1 < o.h1 || (h1 == o.h1 && h2 < o.h2);
    }
    bool operator==(const Hash128& o) const {
        return h1 == o.h1 && h2 == o.h2;
    }
};

// Four run-quality classes fit in one byte. A byte of four best classes is
// implicit in the sparse form. For each word of presence bits, store its
// payload offset and the bytes whose bits are set, in order. Rank among
// earlier bits gives constant-time access on either strand.
struct RunQuality {
    const uint8_t* packed = nullptr;
    uint32_t n = 0;
    bool rc = false;
    bool indexed = false;

    static constexpr size_t width = std::numeric_limits<uint64_t>::digits;
    static constexpr size_t header = sizeof(uint64_t) + sizeof(uint32_t);

    static bool index(const uint8_t* src, size_t bytes, std::vector<uint8_t>& dst) {
        const size_t start = ((bytes + width - 1) / width) * header;
        if (start >= bytes) return false;
        dst.resize(start);
        for (size_t b = 0; b < bytes; b += width) {
            uint64_t mask = 0;
            const auto offset = (uint32_t)dst.size();
            const size_t end = std::min(b + width, bytes);
            for (size_t i = b; i < end; ++i) if (src[i] != UINT8_MAX) {
                if (dst.size() + 1 >= bytes) return false;
                mask |= uint64_t{1} << (i - b);
                dst.push_back(src[i]);
            }
            auto* p = dst.data() + b / width * header;
            std::memcpy(p, &mask, sizeof(mask));
            std::memcpy(p + sizeof(mask), &offset, sizeof(offset));
        }
        return true;
    }

    uint64_t presence(size_t i) const {
        uint64_t m;
        std::memcpy(&m, packed + i / width * header, sizeof(m));
        return m;
    }
    size_t offset(size_t i) const {
        uint32_t p;
        std::memcpy(&p, packed + i / width * header + sizeof(uint64_t), sizeof(p));
        return p;
    }
    size_t bytes() const {
        if (n == 0 || !packed) return 0;
        const size_t len = ((size_t)n + 3) / 4;
        return indexed ? offset(len - 1) + std::popcount(presence(len - 1)) : len;
    }
    uint8_t operator[](size_t t) const {
        if (t >= n) return 3u;
        if (!packed) return 3u;
        const size_t i = rc ? n - 1u - t : t;
        size_t at = i >> 2;
        if (indexed) {
            const uint64_t m = presence(at), bit = uint64_t{1} << (at % width);
            if (!(m & bit)) return 3u;
            at = offset(at) + std::popcount(m & (bit - 1));
        }
        return (uint8_t)((packed[at] >> ((i & 3u) << 1)) & 3u);
    }
};

// Lossless Run-Length Encoding (RLE) Bijection: S <-> (B, r)
struct RLESeq {
    std::string bases;
    std::vector<uint16_t> runs;
    int raw_len = 0;
    RunQuality quality; // set from PackedReadStore::quality
    std::vector<uint8_t> quality_buf; // owned backing buffer ONLY in >4 GiB pread streaming mode
};

static inline RLESeq rle_encode(const std::string& s) {
    RLESeq r;
    r.raw_len = (int)s.size();
    if (s.empty()) return r;
    r.bases.reserve(s.size() * 3 / 4 + 4);
    r.runs.reserve(s.size() * 3 / 4 + 4);
    char cur = s[0];
    uint16_t cnt = 1;
    for (size_t i = 1; i < s.size(); ++i) {
        if (s[i] == cur && cnt < 65000) {
            ++cnt;
        } else {
            r.bases.push_back(cur);
            r.runs.push_back(cnt);
            cur = s[i];
            cnt = 1;
        }
    }
    r.bases.push_back(cur);
    r.runs.push_back(cnt);
    return r;
}

// Booth's O(n) lexicographically minimal rotation for bit-exact circular canonicalization
static inline int booth_min_rotation(const std::string& s) {
    int n = (int)s.size();
    if (n <= 1) return 0;
    std::string ss = s + s;
    std::vector<int> f(2 * n, -1);
    int k = 0;
    for (int j = 1; j < 2 * n; ++j) {
        char sj = ss[j];
        int i = f[j - k - 1];
        while (i != -1 && sj != ss[k + i + 1]) {
            if (sj < ss[k + i + 1]) k = j - i - 1;
            i = f[i];
        }
        if (sj != ss[k + i + 1]) {
            if (sj < ss[k]) k = j;
            f[j - k] = -1;
        } else {
            f[j - k] = i + 1;
        }
    }
    return k;
}

static inline std::string canonicalize_contig(const std::string& s, bool is_circular, bool* flipped = nullptr) {
    if (flipped) *flipped = false;
    if (s.empty()) return s;
    std::string rc = revcomp(s);
    if (!is_circular) {
        const bool rev = !(s <= rc);
        if (flipped) *flipped = rev;
        return rev ? rc : s;
    }
    int r1 = booth_min_rotation(s);
    std::string rot1 = s.substr(r1) + s.substr(0, r1);
    int r2 = booth_min_rotation(rc);
    std::string rot2 = rc.substr(r2) + rc.substr(0, r2);
    const bool rev = !(rot1 <= rot2);
    if (flipped) *flipped = rev;
    return rev ? rot2 : rot1;
}

static inline bool gz_readline(gzFile gz, std::string& line, std::vector<char>& buf) {
    line.clear();
    while (true) {
        char* r = gzgets(gz, buf.data(), (int)buf.size());
        if (!r) return !line.empty();
        size_t len = std::strlen(r);
        if (len > 0 && r[len - 1] == '\n') {
            --len;
            if (len > 0 && r[len - 1] == '\r') --len;
            line.append(r, len);
            return true;
        }
        line.append(r, len);
        if (gzeof(gz)) return !line.empty();
    }
}


static inline bool gz_read_exact(gzFile gz, void* dst, size_t n) {
    uint8_t* p = static_cast<uint8_t*>(dst);
    size_t got = 0;
    while (got < n) {
        int r = gzread(gz, p + got, (unsigned)std::min<size_t>(n - got, 1u << 24));
        if (r <= 0) return false;
        got += (size_t)r;
    }
    return true;
}

static inline bool gz_skip_exact(gzFile gz, uint64_t n) {
    std::array<char, 65536> scratch;
    uint64_t rem = n;
    while (rem > 0) {
        unsigned chunk = static_cast<unsigned>(std::min<uint64_t>(rem, scratch.size()));
        int r = gzread(gz, scratch.data(), chunk);
        if (r <= 0) return false;
        rem -= static_cast<uint64_t>(r);
    }
    return true;
}

// Every read of a BAM or uBAM file as it was sequenced: visit(bases, qualities), until that is false. Alignments are ignored, and
// secondary and supplementary records left out, so that every read is seen once. False if the file is damaged as far as it was read.
template <class Visit>
static inline bool visit_bam(const std::string& path, const Visit& visit) {
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return false;
    gzbuffer(gz, 1 << 20);
    char magic[4];
    if (!gz_read_exact(gz, magic, 4) || std::memcmp(magic, "BAM\1", 4) != 0) {
        gzclose(gz);
        return false;
    }
    uint32_t l_text = 0;
    if (!gz_read_exact(gz, &l_text, 4)) { gzclose(gz); return false; }
    if (l_text > 0 && !gz_skip_exact(gz, l_text)) { gzclose(gz); return false; }
    int32_t n_ref = 0;
    if (!gz_read_exact(gz, &n_ref, 4) || n_ref < 0) { gzclose(gz); return false; }
    for (int32_t i = 0; i < n_ref; ++i) {
        uint32_t l_name = 0;
        if (!gz_read_exact(gz, &l_name, 4)) { gzclose(gz); return false; }
        if (!gz_skip_exact(gz, static_cast<uint64_t>(l_name) + 4ULL)) { gzclose(gz); return false; }
    }
    static const char BAM_NT16[16] = {'=','A','C','M','G','R','S','V','T','W','Y','H','K','D','B','N'};
    std::vector<uint8_t> rec;
    uint32_t block_size = 0;
    while (true) {
        int r = gzread(gz, &block_size, 4);
        if (r == 0) break;
        if (r != 4 || block_size < 32 || block_size > (256u << 20)) { gzclose(gz); return false; }
        rec.resize(block_size);
        if (!gz_read_exact(gz, rec.data(), block_size)) { gzclose(gz); return false; }
        uint8_t l_read_name = rec[8];
        uint16_t n_cigar_op = 0;
        uint16_t flag = 0;
        int32_t l_seq = 0;
        std::memcpy(&n_cigar_op, rec.data() + 12, 2);
        std::memcpy(&flag, rec.data() + 14, 2);
        std::memcpy(&l_seq, rec.data() + 16, 4);
        if (l_seq < 0) { gzclose(gz); return false; }
        size_t seq_off = 32u + (size_t)l_read_name + 4u * (size_t)n_cigar_op;
        size_t seq_bytes = ((size_t)l_seq + 1u) / 2u;
        size_t qual_off = seq_off + seq_bytes;
        if (qual_off + (size_t)l_seq > block_size) { gzclose(gz); return false; }
        if ((flag & 0x900u) != 0u || l_seq == 0) continue; // skip secondary/supplementary or empty SEQ='*'
        std::string seq((size_t)l_seq, 'A');
        for (int32_t i = 0; i < l_seq; ++i) {
            uint8_t b = rec[seq_off + (size_t)(i >> 1)];
            uint8_t nibble = (i & 1) ? (b & 0x0Fu) : (b >> 4);
            seq[(size_t)i] = BAM_NT16[nibble & 0x0Fu];
        }
        std::string qual((size_t)l_seq, 'I');
        bool missing_qual = (rec[qual_off] == 0xFFu);
        if (!missing_qual) {
            for (int32_t i = 0; i < l_seq; ++i) {
                uint8_t qv = rec[qual_off + (size_t)i];
                if (qv > 93) qv = 93;
                qual[(size_t)i] = (char)(qv + 33);
            }
        }
        // If aligned reverse-strand record, reverse-complement back to original read orientation
        if ((flag & 0x10u) != 0u && (flag & 0x4u) == 0u) {
            seq = revcomp_keep_n(seq);
            std::reverse(qual.begin(), qual.end());
        }
        if (!visit(std::move(seq), std::move(qual))) { gzclose(gz); return true; }
    }
    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    bool eof_ok = (gzeof(gz) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END);
    int close_rc = gzclose(gz);
    return eof_ok && close_rc == Z_OK;
}

static inline bool is_bam_file(const std::string& path) {
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return false;
    char magic[4] = {0, 0, 0, 0};
    int r = gzread(gz, magic, 4);
    gzclose(gz);
    return r == 4 && std::memcmp(magic, "BAM\1", 4) == 0;
}

struct LchilDiff {
    int32_t raw_pos;   // raw-bp coordinate on template u
    int32_t u_tok;     // RLE token index on template u
    uint8_t ref_b;     // base2code of template u (0..3)
    uint8_t alt_b;     // base2code of neighbor v (0..3)
    uint8_t is_neg;    // physical strand of neighbor (0=+, 1=-)
    uint8_t _pad;
    int32_t nb_id;     // caller-assigned neighbor index
    int32_t v_tok = 0; // RLE token index on neighbor v
};

struct LchilNonConserving {
    int32_t u_tok;
    int32_t nb_id;
    uint8_t is_neg;
    uint8_t is_del;    // 1 if consumes u token (deletion in v), 0 if insertion in v
};

static inline void compute_rle_raw_offsets(const RLESeq& R, std::vector<int32_t>& raw_off) {
    const size_t L = R.bases.size();
    raw_off.resize(L + 1);
    int32_t acc = 0;
    for (size_t i = 0; i < L; ++i) {
        raw_off[i] = acc;
        acc += (int32_t)R.runs[i];
    }
    raw_off[L] = acc;
}

// Lift minimal raw-length-conserving (dL_raw == 0) RLE alignment bubbles (<= 3 core tokens,
// up to 1 flanking matched-base anchor on each side) and adjacent matched-base +/-1 run-boundary
// shifts into exact raw-bp single-nucleotide differences on template u.
// Returns the number of lifted diffs falling strictly inside [ib_u, ie_u).
static inline int extract_lchil_from_cigar(
    const RLESeq& RU,
    const std::vector<int32_t>& raw_off_u,
    const RLESeq& RV,
    int32_t u_beg,
    int32_t v_beg,
    const std::vector<uint32_t>& cigar,
    int32_t nb_id,
    uint8_t is_neg,
    int32_t ib_u,
    int32_t ie_u,
    std::vector<LchilDiff>* out_diffs,
    std::vector<LchilNonConserving>* out_nc
) {
    const int32_t Lu = (int32_t)RU.bases.size();
    const int32_t Lv = (int32_t)RV.bases.size();
    int int_cnt = 0;
    constexpr int MAX_RAW_EXP = 64;

    int32_t last_consumed_u = u_beg - 1;
    bool in_bub = false;
    int bub_max_l = 0;
    int32_t b_u0 = 0, b_v0 = 0;
    int match_run = 0;

    auto flush_bubble = [&](int32_t u0, int32_t u1, int32_t v0, int32_t v1, int max_l, int max_r) {
        bool resolved = false;
        if ((u1 - u0) <= 3 && (v1 - v0) <= 3 && (u1 > u0 || v1 > v0)) {
            for (int tot_e = 0; tot_e <= max_l + max_r && !resolved; ++tot_e) {
              for (int dl = std::min(tot_e, max_l); dl >= std::max(0, tot_e - max_r); --dl) {
                int dr = tot_e - dl;
                if (u0 - dl <= last_consumed_u) continue;
                int32_t au0 = u0 - dl, au1 = u1 + dr;
                int32_t av0 = v0 - dl, av1 = v1 + dr;
                if (au0 < 0 || au1 > Lu || av0 < 0 || av1 > Lv) continue;
                int32_t lu_raw = raw_off_u[au1] - raw_off_u[au0];
                if (lu_raw <= 0 || lu_raw > MAX_RAW_EXP) continue;
                int32_t lv_raw = 0;
                for (int32_t j = av0; j < av1; ++j) lv_raw += (int32_t)RV.runs[j];
                if (lv_raw != lu_raw) continue;

                char bu[MAX_RAW_EXP], bv[MAX_RAW_EXP];
                int32_t tu[MAX_RAW_EXP], tv[MAX_RAW_EXP];
                int pu = 0;
                for (int32_t i = au0; i < au1; ++i) {
                    char ch = RU.bases[i];
                    uint16_t rn = RU.runs[i];
                    for (uint16_t r = 0; r < rn; ++r) { bu[pu] = ch; tu[pu] = i; ++pu; }
                }
                int pv = 0;
                for (int32_t j = av0; j < av1; ++j) {
                    char ch = RV.bases[j];
                    uint16_t rn = RV.runs[j];
                    for (uint16_t r = 0; r < rn; ++r) { bv[pv] = ch; tv[pv] = j; ++pv; }
                }
                int n_mm = 0;
                int mm_idx[3];
                for (int k = 0; k < lu_raw; ++k) {
                    if (bu[k] != bv[k]) {
                        if (n_mm < 3) mm_idx[n_mm] = k;
                        ++n_mm;
                    }
                }
                if (n_mm >= 1 && n_mm <= 2) {
                    for (int m = 0; m < n_mm; ++m) {
                        int k = mm_idx[m];
                        int32_t ut = tu[k];
                        if (ut >= ib_u && ut < ie_u) ++int_cnt;
                        if (out_diffs) {
                            out_diffs->push_back({
                                raw_off_u[au0] + k,
                                ut,
                                base2code(bu[k]),
                                base2code(bv[k]),
                                is_neg,
                                0,
                                nb_id,
                                tv[k]
                            });
                        }
                    }
                    last_consumed_u = au1 - 1;
                    resolved = true;
                    break;
                }
              }
            }
        }
        if (!resolved) {
            if (out_nc) {
                if (u1 > u0) {
                    for (int32_t t = u0; t < u1; ++t) {
                        out_nc->push_back({t, nb_id, is_neg, 1});
                    }
                } else if (u0 > 0 && u0 < Lu) {
                    out_nc->push_back({u0, nb_id, is_neg, 0});
                }
            }
            if (u1 > u0) last_consumed_u = u1 - 1;
        }
    };

    int32_t cu = u_beg, cv = v_beg;
    for (uint32_t cop : cigar) {
        uint32_t op = cop & 3u, len = cop >> 2;
        if (op == 0) {
            // No open bubble: equal tokens with equal runs have no event.
            // Even a shift across the front boundary requires a difference
            // in *both* run lengths. Advance the match count, never an anchor.
            constexpr int block = 16; // one 16-byte base vector
            for (uint32_t k = 0; k < len; ++k) {
                if (!in_bub && len - k >= block && cu >= 0 && cv >= 0 &&
                    cu <= Lu - block && cv <= Lv - block &&
                    std::memcmp(RU.bases.data() + cu, RV.bases.data() + cv, block) == 0 &&
                    std::memcmp(RU.runs.data() + cu, RV.runs.data() + cv, block * sizeof(uint16_t)) == 0) {
                    cu += block;
                    cv += block;
                    k += block - 1;
                    match_run += block;
                    continue;
                }
                if (cu >= 0 && cu < Lu && cv >= 0 && cv < Lv && RU.bases[cu] == RV.bases[cv]) {
                    if (in_bub) {
                        int max_r = 1;
                        while (max_r < 4 && cu + max_r < Lu && cv + max_r < Lv &&
                               RU.bases[cu + max_r] == RV.bases[cv + max_r]) ++max_r;
                        flush_bubble(b_u0, cu, b_v0, cv, bub_max_l, max_r);
                        in_bub = false;
                    } else if (match_run >= 1 && cu - 1 > last_consumed_u && cu > 0 && cv > 0) {
                        int ru0 = (int)RU.runs[cu - 1], ru1 = (int)RU.runs[cu];
                        int rv0 = (int)RV.runs[cv - 1], rv1 = (int)RV.runs[cv];
                        if (ru0 != rv0 && (ru0 + ru1 == rv0 + rv1) &&
                            std::abs(ru0 - rv0) == 1 && (ru0 + ru1) <= MAX_RAW_EXP) {
                            int32_t rp, ut, vt;
                            uint8_t rb, ab;
                            if (ru0 == rv0 + 1) {
                                rp = raw_off_u[cu - 1] + rv0;
                                ut = cu - 1;
                                vt = cv;
                                rb = base2code(RU.bases[cu - 1]);
                                ab = base2code(RU.bases[cu]);
                            } else {
                                rp = raw_off_u[cu - 1] + ru0;
                                ut = cu;
                                vt = cv - 1;
                                rb = base2code(RU.bases[cu]);
                                ab = base2code(RU.bases[cu - 1]);
                            }
                            if (ut >= ib_u && ut < ie_u) ++int_cnt;
                            if (out_diffs) {
                                out_diffs->push_back({rp, ut, rb, ab, is_neg, 0, nb_id, vt});
                            }
                            last_consumed_u = cu;
                        }
                    }
                    ++match_run;
                } else {
                    if (!in_bub) {
                        in_bub = true;
                        b_u0 = cu; b_v0 = cv;
                        bub_max_l = std::min(4, match_run);
                    }
                    match_run = 0;
                }
                ++cu; ++cv;
            }
        } else if (op == 1) {
            if (!in_bub) {
                in_bub = true;
                b_u0 = cu; b_v0 = cv;
                bub_max_l = std::min(4, match_run);
            }
            match_run = 0;
            cv += (int32_t)len;
        } else {
            if (!in_bub) {
                in_bub = true;
                b_u0 = cu; b_v0 = cv;
                bub_max_l = std::min(4, match_run);
            }
            match_run = 0;
            cu += (int32_t)len;
        }
    }
    if (in_bub) {
        flush_bubble(b_u0, cu, b_v0, cv, bub_max_l, 0);
    }
    return int_cnt;
}

struct IsingEdge {
    int32_t u;
    int32_t v;
    float J;
};

static inline std::vector<double> solve_ising_bp(
    int32_t n_nodes,
    const std::vector<double>& h,
    const std::vector<IsingEdge>& edges,
    int max_iters = 40,
    double damp = 0.5,
    double tol = 1e-4
) {
    std::vector<double> b(n_nodes, 0.0);
    for (int32_t i = 0; i < n_nodes && i < (int32_t)h.size(); ++i) b[i] = h[i];
    if (n_nodes <= 1 || edges.empty()) return b;

    struct DirEdge { int32_t src, dst, rev; double thJ; };
    std::vector<DirEdge> de;
    de.reserve(edges.size() * 2);
    for (const auto& e : edges) {
        if (e.u < 0 || e.u >= n_nodes || e.v < 0 || e.v >= n_nodes || e.u == e.v) continue;
        if (std::abs((double)e.J) < 1e-9) continue;
        double th = std::clamp(std::tanh((double)e.J), -0.999999, 0.999999);
        int32_t id = (int32_t)de.size();
        de.push_back({e.u, e.v, id + 1, th});
        de.push_back({e.v, e.u, id, th});
    }
    const int32_t E = (int32_t)de.size();
    if (E == 0) return b;

    std::vector<std::vector<int32_t>> in_e(n_nodes);
    for (int32_t i = 0; i < E; ++i) in_e[de[i].dst].push_back(i);

    std::vector<double> m_cur(E, 0.0), m_nxt(E, 0.0), sum_in(n_nodes, 0.0);
    for (int it = 0; it < max_iters; ++it) {
        for (int32_t i = 0; i < n_nodes; ++i) {
            double s = (i < (int32_t)h.size()) ? h[i] : 0.0;
            for (int32_t ei : in_e[i]) s += m_cur[ei];
            sum_in[i] = s;
        }
        double max_diff = 0.0;
        for (int32_t i = 0; i < E; ++i) {
            double cav = sum_in[de[i].src] - m_cur[de[i].rev];
            double prod = std::clamp(de[i].thJ * std::tanh(cav), -0.999999, 0.999999);
            double upd = std::atanh(prod);
            double nv = (1.0 - damp) * m_cur[i] + damp * upd;
            double d = std::abs(nv - m_cur[i]);
            if (d > max_diff) max_diff = d;
            m_nxt[i] = nv;
        }
        m_cur.swap(m_nxt);
        if (max_diff < tol) break;
    }
    for (int32_t i = 0; i < n_nodes; ++i) {
        double s = (i < (int32_t)h.size()) ? h[i] : 0.0;
        for (int32_t ei : in_e[i]) s += m_cur[ei];
        b[i] = s;
    }
    return b;
}


} // namespace carina
