#pragma once
#include <algorithm>
#include <array>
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

namespace carina {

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

static inline std::string revcomp(const std::string& s) {
    std::string rc(s.size(), 'A');
    size_t n = s.size();
    for (size_t i = 0; i < n; ++i) {
        rc[i] = comp_base(s[n - 1 - i]);
    }
    return rc;
}

static inline std::string sanitize_seq(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    for (char c : s) {
        switch (c) {
            case 'A': case 'a': out.push_back('A'); break;
            case 'C': case 'c': out.push_back('C'); break;
            case 'G': case 'g': out.push_back('G'); break;
            case 'T': case 't': out.push_back('T'); break;
            default: out.push_back('A'); break;
        }
    }
    return out;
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

static inline Hash128 hash_seq128(const std::string& s) {
    uint64_t h1 = 0x243f6a8885a308d3ULL ^ (uint64_t)s.size();
    uint64_t h2 = 0x13198a2e03707344ULL ^ ((uint64_t)s.size() * 0x9e3779b97f4a7c15ULL);
    for (size_t i = 0; i < s.size(); ++i) {
        uint64_t c = (uint64_t)(unsigned char)s[i];
        h1 = splitmix64(h1 ^ (c + (i * 0x517cc1b727220a95ULL)));
        h2 = splitmix64((h2 + (c * 0x94d049bb133111ebULL)) ^ (i << 7));
    }
    return {h1, h2};
}

// Lossless Run-Length Encoding (RLE) Bijection: S <-> (B, r)
struct RLESeq {
    std::string bases;
    std::vector<uint16_t> runs;
    int raw_len = 0;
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

static inline std::string rle_decode(const RLESeq& r) {
    std::string s;
    s.reserve(r.raw_len > 0 ? r.raw_len : r.bases.size() * 2);
    for (size_t i = 0; i < r.bases.size(); ++i) {
        s.append(r.runs[i], r.bases[i]);
    }
    return s;
}

static inline RLESeq rle_revcomp(const RLESeq& r) {
    RLESeq out;
    out.raw_len = r.raw_len;
    size_t n = r.bases.size();
    out.bases.resize(n);
    out.runs.resize(n);
    for (size_t i = 0; i < n; ++i) {
        out.bases[i] = comp_base(r.bases[n - 1 - i]);
        out.runs[i] = r.runs[n - 1 - i];
    }
    return out;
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

struct RawRead {
    std::string seq;
    std::string qual;
    double mean_q = 20.0;
    int regime = 0;
    int mate_id = -1;       // index into canonical reads vector (-1 if unpaired)
    bool mate_same_dir = false; // relative orientation of mates after individual canonicalization
    bool flipped_canon = false; // whether read was reverse-complemented during canonicalization
    Hash128 h;
};

static inline double compute_mean_q(const std::string& qual) {
    if (qual.empty()) return 20.0;
    double sum = 0.0;
    for (char c : qual) {
        int q = (int)(unsigned char)c - 33;
        if (q < 2) q = 2;
        if (q > 60) q = 60;
        sum += q;
    }
    return sum / (double)qual.size();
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

// Read the SEQ, '+' and QUAL lines after an '@' header. Returns false on a truncated or misframed
// record (missing '+' separator or |QUAL| != |SEQ|) so callers fail closed instead of dropping reads.
static inline bool gz_read_fastq_body(gzFile gz, std::string& seq, std::string& qual, std::vector<char>& buf) {
    if (!gz_readline(gz, seq, buf)) return false;
    if (!gz_readline(gz, qual, buf) || qual.empty() || qual[0] != '+') return false;
    gz_readline(gz, qual, buf); // leaves qual empty at EOF
    return qual.size() == seq.size();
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

// Native zero-dependency BAM / uBAM reader over BGZF/zlib stream (ignores any alignment fields;
// skips secondary/supplementary flags 0x900 so every physical read is ingested exactly once!)
static inline bool read_bam_zlib(const std::string& path, std::vector<std::pair<std::string, std::string>>& out) {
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
        out.emplace_back(normalize_seq_keep_n(seq), std::move(qual));
    }
    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    bool eof_ok = (gzeof(gz) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END);
    int close_rc = gzclose(gz);
    return eof_ok && close_rc == Z_OK;
}


// Streaming O(1)-RAM BAM peek: scans primary reads until any read >= long_bp or verified EOF,
// validating BAM record geometry (l_read_name, n_cigar_op, l_seq vs block_size) before trusting l_seq.
static inline bool peek_bam_zlib(const std::string& path, size_t long_bp, size_t& n_seen, bool& has_long) {
    n_seen = 0; has_long = false;
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return false;
    gzbuffer(gz, 1 << 18);
    char magic[4];
    if (gzread(gz, magic, 4) != 4 || std::memcmp(magic, "BAM\1", 4) != 0) { gzclose(gz); return false; }
    uint32_t l_text = 0;
    if (!gz_read_exact(gz, &l_text, 4)) { gzclose(gz); return false; }
    if (l_text > 0 && !gz_skip_exact(gz, l_text)) { gzclose(gz); return false; }
    int32_t n_ref = 0;
    if (!gz_read_exact(gz, &n_ref, 4) || n_ref < 0) { gzclose(gz); return false; }
    for (int32_t r = 0; r < n_ref; ++r) {
        uint32_t l_name = 0;
        if (!gz_read_exact(gz, &l_name, 4)) { gzclose(gz); return false; }
        if (!gz_skip_exact(gz, static_cast<uint64_t>(l_name) + 4ULL)) { gzclose(gz); return false; }
    }
    std::vector<uint8_t> rec;
    uint32_t block_size = 0;
    while (true) {
        int r = gzread(gz, &block_size, 4);
        if (r == 0) break;
        if (r != 4 || block_size < 32 || block_size > (256u << 20)) { gzclose(gz); return false; }
        rec.resize(block_size);
        if (!gz_read_exact(gz, rec.data(), block_size)) { gzclose(gz); return false; }
        uint8_t l_read_name = rec[8];
        uint16_t n_cigar_op = 0; std::memcpy(&n_cigar_op, rec.data() + 12, 2);
        uint16_t flag = 0; std::memcpy(&flag, rec.data() + 14, 2);
        int32_t l_seq = 0; std::memcpy(&l_seq, rec.data() + 16, 4);
        if (l_seq < 0) { gzclose(gz); return false; }
        size_t need = 32ULL + (size_t)l_read_name + 4ULL * (size_t)n_cigar_op
                    + (((size_t)l_seq + 1ULL) >> 1) + (size_t)l_seq;
        if (need > (size_t)block_size) { gzclose(gz); return false; }
        if (flag & (0x100 | 0x800)) continue;
        ++n_seen;
        if ((size_t)l_seq >= long_bp) { has_long = true; break; }
    }
    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    bool eof_ok = has_long || ((gzeof(gz) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END));
    int close_rc = gzclose(gz);
    return eof_ok && (has_long || close_rc == Z_OK);
}

static inline bool is_bam_file(const std::string& path) {
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return false;
    char magic[4] = {0, 0, 0, 0};
    int r = gzread(gz, magic, 4);
    gzclose(gz);
    return r == 4 && std::memcmp(magic, "BAM\1", 4) == 0;
}

static inline bool read_fastq_file(const std::string& path, std::vector<std::pair<std::string, std::string>>& out) {
    if (is_bam_file(path)) return read_bam_zlib(path, out);
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return false;
    gzbuffer(gz, 1 << 20);
    std::vector<char> buf(65536);
    std::string line, seq;
    bool bad_rec = false;
    while (gz_readline(gz, line, buf)) {
        if (line.empty()) continue;
        if (line[0] == '@') {
            do {
                if (line.empty()) continue;
                std::string s, q;
                if (line[0] != '@' || !gz_read_fastq_body(gz, s, q, buf)) { bad_rec = true; break; }
                if (s.empty()) continue;
                s = normalize_seq_keep_n(s);
                out.emplace_back(std::move(s), std::move(q));
            } while (gz_readline(gz, line, buf));
            break;
        } else if (line[0] == '>') {
            // FASTA record (possibly multi-line)
            while (gz_readline(gz, line, buf)) {
                if (line.empty()) continue;
                if (line[0] == '>') {
                    if (!seq.empty()) {
                        seq = normalize_seq_keep_n(seq);
                        out.emplace_back(seq, std::string(seq.size(), 'I'));
                        seq.clear();
                    }
                } else if (line[0] == '@') {
                    bad_rec = true; // FASTQ record inside FASTA
                    break;
                } else {
                    seq += line;
                }
            }
            if (!bad_rec && !seq.empty()) {
                seq = normalize_seq_keep_n(seq);
                out.emplace_back(seq, std::string(seq.size(), 'I'));
                seq.clear();
            }
            break;
        } else {
            bad_rec = true;
            break;
        }
    }
    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    bool eof_ok = (gzeof(gz) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END);
    int close_rc = gzclose(gz);
    if (bad_rec || !eof_ok || close_rc != Z_OK) {
        std::cerr << "[ERROR] Corrupt or truncated input: " << path << "\n";
        return false;
    }
    return true;
}

// Load reads and canonicalize both read strand and order for 100% bit-exact permutation & RC invariance
static inline std::vector<RawRead> load_canonical_reads(const std::string& fq1, const std::string& fq2) {
    std::vector<std::pair<std::string, std::string>> r1, r2;
    if (!read_fastq_file(fq1, r1)) {
        std::cerr << "[ERROR] Cannot open or read " << fq1 << "\n";
        std::exit(2);
    }
    bool paired = false;
    if (!fq2.empty()) {
        if (!read_fastq_file(fq2, r2)) {
            std::cerr << "[ERROR] Cannot open paired-end file " << fq2 << "\n";
            std::exit(2);
        }
        if (r2.size() != r1.size()) {
            std::cerr << "[ERROR] Paired-end read counts differ: " << r1.size() << " vs " << r2.size() << "\n";
            std::exit(2);
        }
        paired = true;
    }

    struct TempRead {
        std::string seq;
        std::string qual;
        double mean_q;
        Hash128 h;
        int orig_idx;
        int pair_idx;
        bool flipped;
    };

    std::vector<TempRead> tmp;
    tmp.reserve(r1.size() + r2.size());

    auto add_one = [&](std::string& s, std::string& q, int orig_idx, int pair_idx) {
        std::string sn = normalize_seq_keep_n(s);
        s.clear(); s.shrink_to_fit();
        std::string rc = revcomp_keep_n(sn);
        bool flip = (rc < sn);
        std::string cs = sanitize_seq(flip ? rc : sn);
        q.clear(); q.shrink_to_fit();
        TempRead tr;
        tr.mean_q = 20.0;
        tr.h = hash_seq128(cs);
        tr.seq = std::move(cs);
        tr.orig_idx = orig_idx;
        tr.pair_idx = pair_idx;
        tr.flipped = flip;
        tmp.push_back(std::move(tr));
    };

    if (!paired) {
        for (size_t i = 0; i < r1.size(); ++i) {
            add_one(r1[i].first, r1[i].second, (int)i, -1);
        }
    } else {
        for (size_t i = 0; i < r1.size(); ++i) {
            add_one(r1[i].first, r1[i].second, (int)(2 * i), (int)i);
            add_one(r2[i].first, r2[i].second, (int)(2 * i + 1), (int)i);
        }
    }
    r1.clear(); r1.shrink_to_fit();
    r2.clear(); r2.shrink_to_fit();

    // For paired reads, build canonical sort key that depends only on the pair's unordered canonical sequences
    std::vector<int> order(tmp.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        const auto& A = tmp[a];
        const auto& B = tmp[b];
        if (A.seq.size() != B.seq.size()) return A.seq.size() < B.seq.size();
        if (!(A.h == B.h)) return A.h < B.h;
        if (A.seq != B.seq) return A.seq < B.seq;
        // Tie-break by mate's canonical hash if paired (order-invariant!)
        if (paired && A.pair_idx >= 0 && B.pair_idx >= 0) {
            int ma = (a ^ 1);
            int mb = (b ^ 1);
            if (!(tmp[ma].h == tmp[mb].h)) return tmp[ma].h < tmp[mb].h;
        }
        return false;
    });

    // Group-theoretic strand-parity tie-break on exact canonical-sequence duplicate runs:
    // invariant under any input shuffle AND equivariant under global reverse-complement (`allrc`)!
    size_t tot_flipped = 0;
    for (const auto& t : tmp) if (t.flipped) ++tot_flipped;
    const bool global_maj_flip = (tot_flipped * 2 > tmp.size());
    for (size_t i = 0; i < order.size(); ) {
        size_t j = i + 1;
        const auto& A = tmp[order[i]];
        while (j < order.size() && tmp[order[j]].seq.size() == A.seq.size() &&
               tmp[order[j]].h == A.h && tmp[order[j]].seq == A.seq &&
               (!paired || A.pair_idx < 0 || tmp[order[j]].pair_idx < 0 ||
                tmp[order[j] ^ 1].h == tmp[order[i] ^ 1].h)) ++j;
        if (j - i > 1) {
            size_t c_flip = 0;
            for (size_t k = i; k < j; ++k) if (tmp[order[k]].flipped) ++c_flip;
            if (c_flip > 0 && c_flip < (j - i)) {
                bool first_flip = (c_flip * 2 != (j - i)) ? (c_flip * 2 > (j - i)) : global_maj_flip;
                std::stable_partition(order.begin() + (ptrdiff_t)i, order.begin() + (ptrdiff_t)j,
                                      [&](int idx) { return tmp[idx].flipped == first_flip; });
            }
        }
        i = j;
    }

    std::vector<int> inv_order(tmp.size());
    for (size_t i = 0; i < order.size(); ++i) inv_order[order[i]] = (int)i;

    std::vector<RawRead> reads(tmp.size());
    for (size_t i = 0; i < order.size(); ++i) {
        int oi = order[i];
        reads[i].seq = std::move(tmp[oi].seq);
        reads[i].qual = std::move(tmp[oi].qual);
        reads[i].mean_q = tmp[oi].mean_q;
        reads[i].h = tmp[oi].h;
        reads[i].flipped_canon = tmp[oi].flipped;
        if (paired && tmp[oi].pair_idx >= 0) {
            int mate_oi = (oi ^ 1);
            reads[i].mate_id = inv_order[mate_oi];
            // Original Illumina FR pair: R1 is +, R2 is - (inward-facing).
            // If neither or both flipped, they remain opposite strands (mate_same_dir = false).
            // If exactly one flipped, they are now on the same canonical strand (mate_same_dir = true).
            reads[i].mate_same_dir = (tmp[oi].flipped != tmp[mate_oi].flipped);
        }
    }
    return reads;
}

// Template: unified unit entering the Fuzzy Overlap Manifold (either long read or short SA-LCP super-read)
struct Template {
    int id = 0;
    std::string seq;
    RLESeq rle;
    int regime = 0;
    double err_rate = 0.01;     // estimated per-base error rate
    double rle_err_rate = 0.005;// estimated RLE base error rate
    double hp_sigma = 0.25;     // run-length noise std
    double weight = 1.0;        // read support weight (1.0 for single long read; depth for super-read)
    int support_reads = 1;
    bool is_superread = false;
    bool is_chimeric = false;
    bool flipped_canon = false;
    Hash128 h;
};

struct MateHyperedge {
    int u = -1, v = -1;     // template IDs
    int off_u = 0, off_v = 0;
    bool dir_u = true, dir_v = true; // orientation of read on template u / v (true = +)
    bool same_strand = false;        // true if mate reads have same canonical strand on original DNA
    // For Illumina FR pair: if read1 is on + of u near end, read2 should be on - of v near start
};


// =============================================================================
// Shared First-Principles Primitives:
//   1. Exact allele-conditioned without-replacement coalescent LLR
//   2. Length-Conserving Differential Lifting (LCHIL, dL_raw == 0)
//   3. Damped sparse signed-edge Ising cavity Belief Propagation
// =============================================================================

static inline double coalescent_llr_biallelic(
    bool is_a2_a, bool is_a2_b, int K, int m1, int m2, double ea, double eb
) {
    if (K < 2) return 0.0;
    const double e1a = is_a2_a ? ea : (1.0 - ea);
    const double e2a = is_a2_a ? (1.0 - ea) : ea;
    const double e1b = is_a2_b ? eb : (1.0 - eb);
    const double e2b = is_a2_b ? (1.0 - eb) : eb;
    const double dK = (double)K;
    const double dm1 = (double)m1;
    const double dm2 = (double)m2;
    const double p_same = (dm1 * e1a * e1b + dm2 * e2a * e2b) / dK;
    const double p_diff = (dm1 * (dm1 - 1.0) * e1a * e1b +
                           dm2 * (dm2 - 1.0) * e2a * e2b +
                           dm1 * dm2 * (e1a * e2b + e2a * e1b)) / (dK * (dK - 1.0));
    return std::log(std::max(1e-12, p_same) / std::max(1e-12, p_diff));
}

struct LchilDiff {
    int32_t raw_pos;   // raw-bp coordinate on template u
    int32_t u_tok;     // RLE token index on template u
    uint8_t ref_b;     // base2code of template u (0..3)
    uint8_t alt_b;     // base2code of neighbor v (0..3)
    uint8_t is_neg;    // physical strand of neighbor (0=+, 1=-)
    uint8_t _pad;
    int32_t nb_id;     // caller-assigned neighbor index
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
                int32_t tu[MAX_RAW_EXP];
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
                    for (uint16_t r = 0; r < rn; ++r) { bv[pv++] = ch; }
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
                                nb_id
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
                            int32_t rp, ut;
                            uint8_t rb, ab;
                            if (ru0 == rv0 + 1) {
                                rp = raw_off_u[cu - 1] + rv0;
                                ut = cu - 1;
                                rb = base2code(RU.bases[cu - 1]);
                                ab = base2code(RU.bases[cu]);
                            } else {
                                rp = raw_off_u[cu - 1] + ru0;
                                ut = cu;
                                rb = base2code(RU.bases[cu]);
                                ab = base2code(RU.bases[cu - 1]);
                            }
                            if (ut >= ib_u && ut < ie_u) ++int_cnt;
                            if (out_diffs) {
                                out_diffs->push_back({rp, ut, rb, ab, is_neg, 0, nb_id});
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
