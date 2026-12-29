#pragma once

#include "carina/v10/types.hpp"
#include "carina/v10/contact_information.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <iostream>
#include <limits>
#include <memory>
#include <type_traits>
#include <string>
#include <utility>
#include <vector>
#include <zlib.h>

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

namespace carina::v10 {

// =============================================================================
// Native ONT-UL (--ul) and Hi-C (--h1/--h2) Graph-Integration Hooks.
// Parallel stages write to per-item/per-shard buffers and reduce in strict
// canonical total order (with integer support/margin accumulation) for
// bit-exact 1t == 8t == 32t, read-order, and strand/mate-swap invariance.
// =============================================================================

namespace hook_detail {

constexpr size_t GZ_BUF_BYTES = 1u << 20;          // 1 MiB zlib decompression buffer
constexpr size_t LINE_BUF_BYTES = 65536u;          // 64 KiB gz_readline scratch buffer

// ONT-UL adaptive odd HPC minimizer parameters:
// K=19 survives ~2% ONT non-HP error ((1 - 2*eps)^19) and scales up to K=25 on
// multi-Gb graphs so random HPC collision space 2 * 3^(K-1) stays well above G.
constexpr int UL_MIN_K = 19;                       // Minimum odd HPC k-mer length for ONT error survival
constexpr int UL_MAX_K = 25;                       // Maximum odd HPC k-mer length (50-bit exact key)
constexpr int UL_MINIMIZER_W = 23;                 // HPC winnowing window size (~2/(W+1) = 1/12 density)
constexpr uint64_t UL_SPACE_MULT = 4ULL;           // Collision-free ratio 2*3^(K-1) >= 4 * total_hpc_bp
constexpr size_t UL_MAX_OCC = 2u;                  // Keep unique (1n/2n) and sister-arm (2-copy) anchors only
constexpr size_t UL_NUM_SHARDS = 64u;              // Parallel radix shards for minimizer index build
constexpr int UL_BKT_BITS = 10;                    // 1024 lookup buckets per shard (65536 total)
constexpr size_t UL_BKTS_PER_SHARD = 1u << UL_BKT_BITS; // Derived power-of-two bucket count per shard
constexpr int UL_SHARD_SHIFT = 58;                 // Top 6 bits of 64-bit bijective hash select shard
constexpr int UL_BKT_SHIFT = 48;                   // Next 10 bits select bucket within shard
constexpr int UL_CHAIN_LOOKBACK = 64;              // Predecessor window in collinear DP chaining
constexpr int32_t UL_MAX_GAP_HPC = 12000;          // Maximum HPC gap between chained minimizers
constexpr int32_t UL_MIN_DRIFT_HPC = 256;          // Minimum allowed |dq - dt| indel slack
constexpr int UL_DRIFT_DENOM = 4;                  // Fractional indel slack max(dq, dt) / 4
constexpr double UL_GAP_PENALTY = 1.0 / 16.0;      // Linear drift penalty per HPC bp (exact power of two)
constexpr int32_t UL_MIN_CHAIN_HITS = 4;           // Minimum collinear minimizers per anchored span
constexpr int32_t UL_MIN_SPAN_HPC = 300;           // Minimum HPC span length for an anchored unitig
constexpr int32_t UL_MIN_UNIQ_HITS = 2;            // Minimum unique (occ==1) minimizers to call an anchor
constexpr int32_t UL_DOM_MULT = 3;                 // Strict dominance ratio best >= 3*second + 1 (matches Trio)
constexpr int UL_MAX_BRIDGE_HOPS = 8;              // Maximum consecutive 2n/repeat unitigs bridged per vote
constexpr int32_t UL_LINK_TOL_MIN_HPC = 2048;      // Minimum coordinate tolerance across a graph link
constexpr int UL_LINK_TOL_DENOM = 2;               // Fractional tolerance (tail + head + ovl) / 2
constexpr size_t UL_BATCH_READS = 256u;            // Max reads per parallel UL mapping batch
constexpr size_t UL_BATCH_BASES = 32u << 20;       // Max bases (32 MiB) per parallel UL batch

// Hi-C exact canonical K=31 index parameters:
constexpr int HIC_K = 31;                          // Exact 62-bit canonical k-mer length (zero collisions)
constexpr uint64_t HIC_K_MASK = (1ULL << (2 * HIC_K)) - 1ULL;
constexpr int HIC_K_SHIFT = (HIC_K - 1) * 2;
constexpr int HIC_BKT_BITS = 16;                   // 65,536 sorted buckets matching TrioYakFilter layout
constexpr size_t HIC_NUM_BKTS = 1u << HIC_BKT_BITS; // Derived power-of-two total bucket count (2^16)
constexpr uint64_t HIC_BKT_MASK = HIC_NUM_BKTS - 1ULL;
constexpr size_t HIC_NUM_SHARDS = 64u;             // 64 parallel shards (1024 buckets per shard)
constexpr int HIC_SHARD_BKT_SHIFT = 10;            // bkt >> 10 -> shard in [0, 63]
constexpr size_t HIC_SHARDS_PER_PASS = 8u;         // Bounds peak build RAM on multi-Gb diploid genomes
constexpr uint64_t HIC_MULTIPASS_BP = 500000000ULL; // Use 8-pass shard build above 500 Mb total unitigs
constexpr size_t HIC_UNITIG_CHUNK_BP = 1u << 20;   // 1 MiB chunk size for parallel k-mer extraction
constexpr size_t HIC_BATCH_PAIRS = 16384u;         // Read pairs per parallel Hi-C mapping batch
constexpr int32_t HIC_DOM_MIN = 2;                 // Min best hits when competing unique unitig hits exist
constexpr int32_t HIC_DOM_MULT = 3;                // Strict dominance ratio best >= 3*second + 1
inline int encode_base_strict(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline char norm_base_keep_n(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 'A';
        case 'C': case 'c': return 'C';
        case 'G': case 'g': return 'G';
        case 'T': case 't': return 'T';
        default: return 'N';
    }
}

inline char comp_base_keep_n(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

inline bool is_rc_lex_smaller(const std::string& s) noexcept {
    size_t i = 0, j = s.size();
    while (i < j) {
        --j;
        char a = norm_base_keep_n(s[i]);
        char b = comp_base_keep_n(s[j]);
        if (a != b) return b < a;
        ++i;
    }
    return false;
}

inline void canonicalize_read_strand_inplace(std::string& s) {
    if (!is_rc_lex_smaller(s)) return;
    size_t i = 0, j = s.size();
    while (i < j) {
        --j;
        char a = comp_base_keep_n(s[i]);
        char b = comp_base_keep_n(s[j]);
        s[i] = b;
        s[j] = a;
        ++i;
    }
}

// Strict streaming FASTQ/FASTA(.gz) reader reusing carina::gz_readline.
class SeqStream {
public:
    SeqStream() : buf_(LINE_BUF_BYTES) {}
    ~SeqStream() { if (gz_) (void)close(); }

    SeqStream(const SeqStream&) = delete;
    SeqStream& operator=(const SeqStream&) = delete;

    bool open(const std::string& path) {
        path_ = path;
        if (path.empty() || carina::is_bam_file(path)) {
            err_ = true;
            return false;
        }
        gz_ = gzopen(path.c_str(), "rb");
        if (!gz_) {
            err_ = true;
            return false;
        }
        gzbuffer(gz_, (unsigned)GZ_BUF_BYTES);
        fmt_ = 0;
        has_pending_ = false;
        pending_.clear();
        eof_ = false;
        err_ = false;
        n_records_ = 0;
        return true;
    }

    bool next(std::string& seq_out) {
        seq_out.clear();
        if (!gz_ || err_ || eof_) return false;
        if (fmt_ == 0) {
            while (true) {
                if (!carina::gz_readline(gz_, line_, buf_)) {
                    eof_ = true;
                    return false;
                }
                if (line_.empty()) continue;
                if (line_[0] == '@') {
                    fmt_ = 1;
                    pending_ = line_;
                    has_pending_ = true;
                    break;
                }
                if (line_[0] == '>') {
                    fmt_ = 2;
                    pending_ = line_;
                    has_pending_ = true;
                    break;
                }
                err_ = true;
                return false;
            }
        }

        if (fmt_ == 1) {
            while (true) {
                if (has_pending_) {
                    has_pending_ = false;
                } else {
                    if (!carina::gz_readline(gz_, pending_, buf_)) {
                        eof_ = true;
                        return false;
                    }
                    if (pending_.empty()) continue;
                }
                if (pending_[0] != '@') { err_ = true; return false; }
                std::string plus, qual;
                if (!carina::gz_readline(gz_, seq_out, buf_) ||
                    !carina::gz_readline(gz_, plus, buf_) ||
                    !carina::gz_readline(gz_, qual, buf_)) {
                    err_ = true;
                    return false;
                }
                if (plus.empty() || plus[0] != '+' || qual.size() != seq_out.size()) {
                    err_ = true;
                    return false;
                }
                ++n_records_;
                return true;
            }
        }

        // FASTA format (multi-line sequences supported)
        while (true) {
            if (!has_pending_) {
                if (!carina::gz_readline(gz_, pending_, buf_)) {
                    eof_ = true;
                    return false;
                }
                if (pending_.empty()) continue;
            }
            if (pending_[0] != '>') { err_ = true; return false; }
            has_pending_ = false;
            seq_out.clear();
            while (carina::gz_readline(gz_, line_, buf_)) {
                if (line_.empty()) continue;
                if (line_[0] == '>') {
                    pending_ = line_;
                    has_pending_ = true;
                    break;
                }
                if (line_[0] == '@') { err_ = true; return false; } // FASTQ in FASTA
                seq_out.append(line_);
            }
            if (!has_pending_) eof_ = true;
            ++n_records_;
            return true;
        }
    }

    bool close() {
        if (!gz_) return !err_;
        int gz_err = Z_OK;
        gzerror(gz_, &gz_err);
        bool eof_ok = (gzeof(gz_) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END);
        int close_rc = gzclose(gz_);
        gz_ = nullptr;
        if (err_ || !eof_ok || close_rc != Z_OK) {
            err_ = true;
            return false;
        }
        return true;
    }

    bool has_error() const noexcept { return err_; }
    uint64_t records_read() const noexcept { return n_records_; }

private:
    std::string path_;
    gzFile gz_ = nullptr;
    std::vector<char> buf_;
    std::string line_;
    std::string pending_;
    int fmt_ = 0; // 0=unknown, 1=FASTQ, 2=FASTA
    bool has_pending_ = false;
    bool eof_ = false;
    bool err_ = false;
    uint64_t n_records_ = 0;
};

// Bi-directional sorted adjacency table over oriented unitigs (2*uid + dir).
struct AdjEntry {
    int32_t from_ou = 0;
    int32_t to_ou = 0;
    int32_t ovl_bp = 0;
    bool operator<(const AdjEntry& o) const noexcept {
        if (from_ou != o.from_ou) return from_ou < o.from_ou;
        if (to_ou != o.to_ou) return to_ou < o.to_ou;
        return ovl_bp < o.ovl_bp;
    }
};

struct GraphAdj {
    std::vector<AdjEntry> edges;

    void build(const UnitigGraphView& view) {
        edges.clear();
        const int32_t n = (int32_t)view.unitigs.size();
        edges.reserve(view.links.size() * 2u);
        for (const auto& l : view.links) {
            if (l.from_ou < 0 || l.to_ou < 0) continue;
            if ((l.from_ou >> 1) >= n || (l.to_ou >> 1) >= n) continue;
            int32_t ovl = std::max(0, l.ovl_bp);
            edges.push_back({l.from_ou, l.to_ou, ovl});
            edges.push_back({l.to_ou ^ 1, l.from_ou ^ 1, ovl});
        }
        std::sort(edges.begin(), edges.end());
        edges.erase(std::unique(edges.begin(), edges.end(), [](const AdjEntry& a, const AdjEntry& b) {
            return a.from_ou == b.from_ou && a.to_ou == b.to_ou;
        }), edges.end());
    }

    bool find_link(int32_t from_ou, int32_t to_ou, int32_t& ovl_out) const noexcept {
        AdjEntry key{from_ou, to_ou, 0};
        auto it = std::lower_bound(edges.begin(), edges.end(), key);
        if (it != edges.end() && it->from_ou == from_ou && it->to_ou == to_ou) {
            ovl_out = it->ovl_bp;
            return true;
        }
        return false;
    }

    bool has_link(int32_t from_ou, int32_t to_ou) const noexcept {
        int32_t dummy = 0;
        return find_link(from_ou, to_ou, dummy);
    }
};

struct HpcMin {
    uint64_t h = 0;     // splitmix64(canonical_key), bijective on 64 bits
    uint32_t pos = 0;   // 0-based HPC start position of the K-mer
    uint8_t dir = 0;    // 0 if forward K-mer == canonical, 1 if RC
};

inline uint64_t count_hpc_bases(const std::string& seq) noexcept {
    uint64_t cnt = 0;
    int prev = -1;
    for (char ch : seq) {
        int c = encode_base_strict(ch);
        if (c < 0) { prev = -1; continue; }
        if (c != prev) { ++cnt; prev = c; }
    }
    return cnt;
}

inline int choose_ul_k(uint64_t total_hpc_bp) noexcept {
    int k = UL_MIN_K;
    while (k < UL_MAX_K) {
        // Distinct canonical HPC K-mers = 4 * 3^(K-1) / 2 = 2 * 3^(K-1) (exact for odd K).
        uint64_t space = 2ULL;
        bool overflow = false;
        for (int i = 1; i < k; ++i) {
            if (space > std::numeric_limits<uint64_t>::max() / 3ULL) { overflow = true; break; }
            space *= 3ULL;
        }
        if (overflow || space / UL_SPACE_MULT >= total_hpc_bp) break;
        k += 2;
    }
    return k;
}

// Robust winnowing HPC minimizers (emits all window-minimum ties for exact RC symmetry).
inline uint32_t extract_hpc_minimizers(
    const std::string& seq,
    int k,
    int w,
    std::vector<HpcMin>& out
) {
    out.clear();
    const uint64_t kmask = (1ULL << (2 * k)) - 1ULL;
    const int shift = (k - 1) * 2;
    struct DqItem { uint64_t h; uint32_t pos; int64_t kidx; uint8_t dir; };
    std::deque<DqItem> dq;
    uint32_t hpc_pos = 0;
    int prev = -1;
    int l = 0;
    int64_t kidx = 0;
    int64_t last_emit = -1;
    uint64_t xf = 0, xr = 0;

    auto flush_short = [&]() {
        if (kidx > 0 && kidx < (int64_t)w && !dq.empty()) {
            uint64_t mh = dq.front().h;
            for (const auto& e : dq) {
                if (e.h != mh) break;
                if (e.kidx > last_emit) {
                    out.push_back({e.h, e.pos, e.dir});
                    last_emit = e.kidx;
                }
            }
        }
        dq.clear();
        kidx = 0;
        last_emit = -1;
    };

    for (char ch : seq) {
        int c = encode_base_strict(ch);
        if (c < 0) {
            flush_short();
            prev = -1;
            l = 0;
            xf = 0;
            xr = 0;
            continue;
        }
        if (c == prev) continue;
        prev = c;
        xf = ((xf << 2) | (uint64_t)c) & kmask;
        xr = (xr >> 2) | ((uint64_t)(3 - c) << shift);
        ++hpc_pos;
        if (++l >= k) {
            uint8_t dir = (xf < xr) ? 0u : 1u;
            uint64_t key = (dir == 0u) ? xf : xr;
            uint64_t h = carina::splitmix64(key);
            uint32_t kpos = hpc_pos - (uint32_t)k;
            while (!dq.empty() && dq.back().h > h) dq.pop_back();
            dq.push_back({h, kpos, kidx, dir});
            while (!dq.empty() && dq.front().kidx <= kidx - (int64_t)w) dq.pop_front();
            if (kidx + 1 >= (int64_t)w) {
                uint64_t mh = dq.front().h;
                for (const auto& e : dq) {
                    if (e.h != mh) break;
                    if (e.kidx > last_emit) {
                        out.push_back({e.h, e.pos, e.dir});
                        last_emit = e.kidx;
                    }
                }
            }
            ++kidx;
        }
    }
    flush_short();
    return hpc_pos;
}

} // namespace hook_detail

// =============================================================================
// ONT-UL Graph Integration: align_ul_to_graph
// =============================================================================
namespace hook_detail {

struct UlSlot {
    uint64_t h = 0;       // splitmix64(canonical_key)
    uint32_t uid = 0;     // unitig id
    uint32_t pos_dir = 0; // (hpc_pos << 1) | dir
    bool operator<(const UlSlot& o) const noexcept {
        if (h != o.h) return h < o.h;
        if (uid != o.uid) return uid < o.uid;
        return pos_dir < o.pos_dir;
    }
};

struct UlMinIndex {
    int k = UL_MIN_K;
    int w = UL_MINIMIZER_W;
    std::vector<uint32_t> u_hpc_len;
    std::vector<CopyClass> u_cc;
    struct Shard {
        std::vector<UlSlot> slots;
        std::vector<uint32_t> bkt_off; // size UL_BKTS_PER_SHARD + 1
    };
    std::vector<Shard> shards;

    bool build(const UnitigGraphView& view, int n_threads) {
        const size_t n = view.unitigs.size();
        const int T = std::max(1, n_threads);
        u_hpc_len.assign(n, 0u);
        u_cc.assign(n, CopyClass::ONE_N);
        std::vector<size_t> by_id(n, std::numeric_limits<size_t>::max());
        for (size_t i = 0; i < n; ++i) {
            int32_t id = view.unitigs[i].id;
            if (id < 0 || (size_t)id >= n || by_id[(size_t)id] != std::numeric_limits<size_t>::max()) {
                return false;
            }
            by_id[(size_t)id] = i;
        }
        uint64_t total_hpc = 0;
        #pragma omp parallel for num_threads(T) schedule(dynamic, 4) reduction(+:total_hpc)
        for (size_t uid = 0; uid < n; ++uid) {
            const auto& u = view.unitigs[by_id[uid]];
            uint64_t hl = count_hpc_bases(u.seq);
            u_hpc_len[uid] = (uint32_t)std::min<uint64_t>(hl, (uint64_t)std::numeric_limits<uint32_t>::max() >> 1);
            u_cc[uid] = u.copy_class;
            total_hpc += hl;
        }
        k = choose_ul_k(total_hpc);
        w = UL_MINIMIZER_W;

        std::vector<std::vector<std::vector<UlSlot>>> tls(
            (size_t)T, std::vector<std::vector<UlSlot>>(UL_NUM_SHARDS)
        );
        #pragma omp parallel num_threads(T)
        {
            const int tid = omp_get_thread_num();
            std::vector<HpcMin> mins;
            #pragma omp for schedule(dynamic, 1)
            for (size_t uid = 0; uid < n; ++uid) {
                const auto& seq = view.unitigs[by_id[uid]].seq;
                if (seq.size() < (size_t)k) continue;
                extract_hpc_minimizers(seq, k, w, mins);
                for (const auto& m : mins) {
                    size_t sh = (size_t)(m.h >> UL_SHARD_SHIFT);
                    tls[(size_t)tid][sh].push_back({m.h, (uint32_t)uid, (m.pos << 1) | (uint32_t)m.dir});
                }
            }
        }

        shards.resize(UL_NUM_SHARDS);
        #pragma omp parallel for num_threads(T) schedule(dynamic, 1)
        for (size_t sh = 0; sh < UL_NUM_SHARDS; ++sh) {
            size_t tot = 0;
            for (int t = 0; t < T; ++t) tot += tls[(size_t)t][sh].size();
            std::vector<UlSlot> raw;
            raw.reserve(tot);
            for (int t = 0; t < T; ++t) {
                auto& v = tls[(size_t)t][sh];
                raw.insert(raw.end(), v.begin(), v.end());
                std::vector<UlSlot>().swap(v);
            }
            std::sort(raw.begin(), raw.end());
            auto& out = shards[sh].slots;
            out.clear();
            out.reserve(raw.size());
            size_t i = 0;
            while (i < raw.size()) {
                size_t j = i + 1;
                while (j < raw.size() && raw[j].h == raw[i].h) ++j;
                if (j - i <= UL_MAX_OCC) {
                    for (size_t p = i; p < j; ++p) out.push_back(raw[p]);
                }
                i = j;
            }
            auto& off = shards[sh].bkt_off;
            off.assign(UL_BKTS_PER_SHARD + 1u, 0u);
            for (const auto& s : out) {
                size_t b = (size_t)((s.h >> UL_BKT_SHIFT) & (UL_BKTS_PER_SHARD - 1u));
                ++off[b + 1u];
            }
            for (size_t b = 1; b <= UL_BKTS_PER_SHARD; ++b) off[b] += off[b - 1u];
        }
        return true;
    }

    inline std::pair<const UlSlot*, size_t> lookup(uint64_t h) const noexcept {
        if (shards.empty()) return {nullptr, 0u};
        const auto& sh = shards[(size_t)(h >> UL_SHARD_SHIFT)];
        const size_t b = (size_t)((h >> UL_BKT_SHIFT) & (UL_BKTS_PER_SHARD - 1u));
        const uint32_t lo = sh.bkt_off[b];
        const uint32_t hi = sh.bkt_off[b + 1u];
        if (lo == hi) return {nullptr, 0u};
        const UlSlot* base = sh.slots.data();
        const UlSlot* first = std::lower_bound(
            base + lo, base + hi, h, [](const UlSlot& s, uint64_t key) { return s.h < key; }
        );
        if (first == base + hi || first->h != h) return {nullptr, 0u};
        const UlSlot* last = first + 1;
        while (last < base + hi && last->h == h) ++last;
        return {first, (size_t)(last - first)};
    }
};

struct RawBridgeVote {
    int32_t h_ou = 0;
    int32_t in_ou = 0;
    int32_t out_ou = 0;
    uint32_t margin = 0;
    bool operator<(const RawBridgeVote& o) const noexcept {
        if (h_ou != o.h_ou) return h_ou < o.h_ou;
        if (in_ou != o.in_ou) return in_ou < o.in_ou;
        return out_ou < o.out_ou;
    }
};

inline RawBridgeVote canonicalize_bridge_vote(int32_t h_ou, int32_t in_ou, int32_t out_ou, uint32_t margin) noexcept {
    if ((h_ou & 1) != 0) {
        return {h_ou ^ 1, out_ou ^ 1, in_ou ^ 1, margin};
    }
    return {h_ou, in_ou, out_ou, margin};
}

struct SeedHit {
    int32_t ou = 0;
    int32_t q_pos = 0;
    int32_t t_pos = 0;
    uint8_t is_uniq = 0;
    bool operator<(const SeedHit& o) const noexcept {
        if (ou != o.ou) return ou < o.ou;
        if (q_pos != o.q_pos) return q_pos < o.q_pos;
        if (t_pos != o.t_pos) return t_pos < o.t_pos;
        return is_uniq > o.is_uniq;
    }
};

struct UlAnchor {
    int32_t ou = 0;
    int32_t q_beg = 0;
    int32_t q_end = 0;
    int32_t t_beg = 0;
    int32_t t_end = 0;
    int32_t n_hits = 0;
    int32_t n_uniq = 0;
    int32_t comp_uniq = 0;
    double score = 0.0;
};

inline bool map_ul_read(
    std::string& seq,
    const UlMinIndex& idx,
    const GraphAdj& adj,
    std::vector<HpcMin>& mins,
    std::vector<SeedHit>& hits,
    std::vector<RawBridgeVote>& votes_out
) {
    votes_out.clear();
    if (seq.size() < (size_t)idx.k) return false;
    canonicalize_read_strand_inplace(seq);
    extract_hpc_minimizers(seq, idx.k, idx.w, mins);
    if (mins.empty()) return false;

    hits.clear();
    for (const auto& m : mins) {
        auto [ptr, cnt] = idx.lookup(m.h);
        if (cnt == 0u) continue;
        const uint8_t is_uniq = (cnt == 1u) ? 1u : 0u;
        for (size_t r = 0; r < cnt; ++r) {
            const uint32_t uid = ptr[r].uid;
            const uint32_t u_pos = ptr[r].pos_dir >> 1;
            const uint8_t u_dir = (uint8_t)(ptr[r].pos_dir & 1u);
            const uint32_t ulen = idx.u_hpc_len[uid];
            if (ulen < (uint32_t)idx.k) continue;
            const int32_t dir = (m.dir == u_dir) ? 0 : 1;
            const int32_t t_pos = (dir == 0) ? (int32_t)u_pos : (int32_t)(ulen - (uint32_t)idx.k - u_pos);
            hits.push_back({(int32_t)(2u * uid + (uint32_t)dir), (int32_t)m.pos, t_pos, is_uniq});
        }
    }
    if ((int32_t)hits.size() < UL_MIN_CHAIN_HITS) return false;
    std::sort(hits.begin(), hits.end());

    std::vector<UlAnchor> anchors;
    std::vector<double> f;
    std::vector<int32_t> parent;
    std::vector<uint8_t> used;
    std::vector<int32_t> chain_idx;

    size_t g_beg = 0;
    while (g_beg < hits.size()) {
        size_t g_end = g_beg + 1;
        while (g_end < hits.size() && hits[g_end].ou == hits[g_beg].ou) ++g_end;
        const size_t m = g_end - g_beg;
        if ((int32_t)m >= UL_MIN_CHAIN_HITS) {
            f.assign(m, (double)idx.k);
            parent.assign(m, -1);
            used.assign(m, 0u);
            for (size_t i = 0; i < m; ++i) {
                const auto& hi = hits[g_beg + i];
                double best_f = (double)idx.k;
                int32_t best_p = -1;
                const size_t j_lo = (i > (size_t)UL_CHAIN_LOOKBACK) ? (i - (size_t)UL_CHAIN_LOOKBACK) : 0u;
                for (size_t j = i; j-- > j_lo;) {
                    const auto& hj = hits[g_beg + j];
                    const int32_t dq = hi.q_pos - hj.q_pos;
                    const int32_t dt = hi.t_pos - hj.t_pos;
                    if (dq <= 0 || dt <= 0) continue;
                    if (dq > UL_MAX_GAP_HPC || dt > UL_MAX_GAP_HPC) continue;
                    const int32_t dd = std::abs(dq - dt);
                    const int32_t max_d = std::max(dq, dt);
                    if (dd > std::max(UL_MIN_DRIFT_HPC, max_d / UL_DRIFT_DENOM)) continue;
                    const int32_t alpha = std::min(std::min(dq, dt), idx.k);
                    const double pen = (dd == 0) ? 0.0 : (UL_GAP_PENALTY * (double)dd + 0.5 * std::log2(1.0 + (double)dd));
                    const double sc = f[j] + (double)alpha - pen;
                    if (sc > best_f) {
                        best_f = sc;
                        best_p = (int32_t)j;
                    }
                }
                f[i] = best_f;
                parent[i] = best_p;
            }
            // Extract best non-overlapping chains in descending DP score order.
            std::vector<int32_t> order(m);
            for (size_t i = 0; i < m; ++i) order[i] = (int32_t)i;
            std::sort(order.begin(), order.end(), [&](int32_t a, int32_t b) {
                if (f[(size_t)a] != f[(size_t)b]) return f[(size_t)a] > f[(size_t)b];
                return a < b;
            });
            for (int32_t end_i : order) {
                if (used[(size_t)end_i]) continue;
                chain_idx.clear();
                int32_t cur = end_i;
                while (cur >= 0 && !used[(size_t)cur]) {
                    chain_idx.push_back(cur);
                    cur = parent[(size_t)cur];
                }
                if ((int32_t)chain_idx.size() < UL_MIN_CHAIN_HITS) {
                    used[(size_t)end_i] = 1u;
                    continue;
                }
                for (int32_t ci : chain_idx) used[(size_t)ci] = 1u;
                const auto& first_h = hits[g_beg + (size_t)chain_idx.back()];
                const auto& last_h = hits[g_beg + (size_t)chain_idx.front()];
                const int32_t q_span = last_h.q_pos - first_h.q_pos + idx.k;
                const int32_t t_span = last_h.t_pos - first_h.t_pos + idx.k;
                if (q_span < UL_MIN_SPAN_HPC || t_span < UL_MIN_SPAN_HPC) continue;
                int32_t nu = 0;
                for (int32_t ci : chain_idx) nu += (int32_t)hits[g_beg + (size_t)ci].is_uniq;
                anchors.push_back({
                    hits[g_beg].ou,
                    first_h.q_pos, last_h.q_pos + idx.k,
                    first_h.t_pos, last_h.t_pos + idx.k,
                    (int32_t)chain_idx.size(), nu, 0,
                    f[(size_t)end_i]
                });
            }
        }
        g_beg = g_end;
    }

    if (anchors.empty()) return false;

    // Resolve allelic sister-arm and repeat competitors using unique minimizer dominance.
    std::vector<UlAnchor> kept;
    kept.reserve(anchors.size());
    for (size_t i = 0; i < anchors.size(); ++i) {
        const auto& a = anchors[i];
        int32_t comp_u = 0;
        const int32_t a_len = a.q_end - a.q_beg;
        for (size_t j = 0; j < anchors.size(); ++j) {
            if (i == j) continue;
            const auto& b = anchors[j];
            if (b.ou == a.ou) continue;
            const int32_t ov = std::min(a.q_end, b.q_end) - std::max(a.q_beg, b.q_beg);
            if (ov <= 0) continue;
            const int32_t b_len = b.q_end - b.q_beg;
            if (2 * ov < std::min(a_len, b_len)) continue;
            // Sequential graph-linked dovetail neighbors are not competing alleles.
            if (a.q_beg <= b.q_beg && a.q_end <= b.q_end && (a.q_beg < b.q_beg || a.q_end < b.q_end) &&
                adj.has_link(a.ou, b.ou)) {
                continue;
            }
            if (b.q_beg <= a.q_beg && b.q_end <= a.q_end && (b.q_beg < a.q_beg || b.q_end < a.q_end) &&
                adj.has_link(b.ou, a.ou)) {
                continue;
            }
            if (b.n_uniq > comp_u) comp_u = b.n_uniq;
        }
        if (a.n_uniq >= UL_MIN_UNIQ_HITS && a.n_uniq >= UL_DOM_MULT * comp_u + 1) {
            UlAnchor ka = a;
            ka.comp_uniq = comp_u;
            kept.push_back(ka);
        }
    }
    if (kept.empty()) return false;

    std::sort(kept.begin(), kept.end(), [](const UlAnchor& a, const UlAnchor& b) {
        if (a.q_beg != b.q_beg) return a.q_beg < b.q_beg;
        if (a.q_end != b.q_end) return a.q_end < b.q_end;
        return a.ou < b.ou;
    });

    auto is_bridge_cc = [&](int32_t ou) noexcept {
        CopyClass cc = idx.u_cc[(size_t)(ou >> 1)];
        return cc == CopyClass::TWO_N || cc == CopyClass::REPEAT;
    };
    auto is_one_n_cc = [&](int32_t ou) noexcept {
        return idx.u_cc[(size_t)(ou >> 1)] == CopyClass::ONE_N;
    };
    auto valid_step = [&](const UlAnchor& a, const UlAnchor& b) noexcept {
        int32_t ovl_bp = 0;
        if (!adj.find_link(a.ou, b.ou, ovl_bp)) return false;
        if (b.q_beg < a.q_beg || b.q_end <= a.q_end) return false;
        const int64_t tail_a = (int64_t)idx.u_hpc_len[(size_t)(a.ou >> 1)] - (int64_t)a.t_end;
        const int64_t head_b = (int64_t)b.t_beg;
        const int64_t ovl_hpc = ((int64_t)ovl_bp * 3LL) / 4LL;
        const int64_t expected_gap = tail_a + head_b - ovl_hpc;
        const int64_t q_gap = (int64_t)b.q_beg - (int64_t)a.q_end;
        const int64_t tol = std::max<int64_t>(
            (int64_t)UL_LINK_TOL_MIN_HPC,
            (tail_a + head_b + ovl_hpc) / (int64_t)UL_LINK_TOL_DENOM
        );
        return std::abs(q_gap - expected_gap) <= tol;
    };

    const size_t K = kept.size();
    for (size_t i = 0; i + 1 < K; ++i) {
        if (!is_one_n_cc(kept[i].ou)) continue;
        size_t j = i + 1;
        if (is_one_n_cc(kept[j].ou) && (kept[i].ou >> 1) != (kept[j].ou >> 1) && valid_step(kept[i], kept[j])) { // two walks cross without a shared unitig
            const int32_t margin = std::min({kept[i].n_uniq - kept[i].comp_uniq, kept[j].n_uniq - kept[j].comp_uniq, idx.k});
            const int32_t in_ou = std::min(kept[i].ou, kept[j].ou ^ 1), out_ou = in_ou == kept[i].ou ? kept[j].ou : kept[i].ou ^ 1;
            votes_out.push_back({-1, in_ou, out_ou, (uint32_t)std::max(1, margin)});
            continue;
        }
        while (j < K && (int)(j - i) <= UL_MAX_BRIDGE_HOPS &&
               is_bridge_cc(kept[j].ou) && valid_step(kept[j - 1], kept[j])) {
            ++j;
        }
        if (j > i + 1 && j < K && is_one_n_cc(kept[j].ou) && valid_step(kept[j - 1], kept[j])) {
            const int32_t in_ou = kept[i].ou;
            const int32_t out_ou = kept[j].ou;
            if ((in_ou >> 1) == (out_ou >> 1)) continue;
            const int32_t m_in = std::max(1, kept[i].n_uniq - kept[i].comp_uniq);
            const int32_t m_out = std::max(1, kept[j].n_uniq - kept[j].comp_uniq);
            const uint32_t m_min = (uint32_t)std::min(m_in, m_out);
            const uint32_t m_cap = std::min<uint32_t>(m_min, (uint32_t)idx.k);
            for (size_t t = i + 1; t < j; ++t) {
                // The single-copy unitigs at either side name a passage through a bridge. If the read passes the bridge
                // more than once (copies in tandem), only the neighbours of each passage do.
                bool again = false;
                for (size_t r = i + 1; r < j; ++r) again = again || (r != t && (kept[r].ou >> 1) == (kept[t].ou >> 1));
                votes_out.push_back(canonicalize_bridge_vote(kept[t].ou, again ? kept[t - 1].ou : in_ou, again ? kept[t + 1].ou : out_ou, m_cap));
            }
        }
    }
    if (votes_out.size() > 1u) {
        std::sort(votes_out.begin(), votes_out.end());
        size_t wpos = 0;
        for (size_t r = 0; r < votes_out.size(); ++r) {
            if (wpos == 0u ||
                votes_out[wpos - 1u].h_ou != votes_out[r].h_ou ||
                votes_out[wpos - 1u].in_ou != votes_out[r].in_ou ||
                votes_out[wpos - 1u].out_ou != votes_out[r].out_ou) {
                votes_out[wpos++] = votes_out[r];
            } else {
                votes_out[wpos - 1u].margin = std::max(votes_out[wpos - 1u].margin, votes_out[r].margin);
            }
        }
        votes_out.resize(wpos);
    }
    return true;
}

} // namespace hook_detail

inline bool align_ul_to_graph(
    const std::vector<std::string>& ul_paths,
    const UnitigGraphView& view,
    PhaseEvidence& ev,
    int n_threads = 16
) {
    ev.ul_paths.clear();
    ev.n_ul_reads_mapped = 0;
    if (ul_paths.empty()) return true;

    const int T = std::max(1, n_threads);
    const bool have_graph = !view.unitigs.empty();
    hook_detail::UlMinIndex idx;
    hook_detail::GraphAdj adj;
    if (have_graph) {
        if (!idx.build(view, T)) {
            std::cerr << "[ERROR] Invalid UnitigGraphView unitig IDs for ONT-UL indexing.\n";
            return false;
        }
        adj.build(view);
    }

    std::vector<hook_detail::RawBridgeVote> all_votes;
    uint64_t total_mapped = 0;

    std::vector<std::string> batch;
    batch.reserve(hook_detail::UL_BATCH_READS);
    std::vector<std::vector<hook_detail::RawBridgeVote>> batch_votes;
    std::vector<uint8_t> batch_mapped;

    auto flush_batch = [&]() {
        if (batch.empty()) return;
        const size_t B = batch.size();
        batch_votes.resize(B);
        batch_mapped.assign(B, 0u);
        #pragma omp parallel num_threads(T)
        {
            std::vector<hook_detail::HpcMin> mins;
            std::vector<hook_detail::SeedHit> hits;
            #pragma omp for schedule(dynamic, 1)
            for (size_t i = 0; i < B; ++i) {
                if (hook_detail::map_ul_read(batch[i], idx, adj, mins, hits, batch_votes[i])) {
                    batch_mapped[i] = 1u;
                }
            }
        }
        for (size_t i = 0; i < B; ++i) {
            total_mapped += (uint64_t)batch_mapped[i];
            if (!batch_votes[i].empty()) {
                all_votes.insert(all_votes.end(), batch_votes[i].begin(), batch_votes[i].end());
            }
        }
        batch.clear();
    };

    for (const auto& path : ul_paths) {
        hook_detail::SeqStream ss;
        if (!ss.open(path)) {
            std::cerr << "[ERROR] Cannot open or invalid ONT-UL input: " << path << "\n";
            return false;
        }
        std::string seq;
        size_t batch_bp = 0;
        while (ss.next(seq)) {
            if (!have_graph) continue;
            batch_bp += seq.size();
            batch.push_back(std::move(seq));
            if (batch.size() >= hook_detail::UL_BATCH_READS || batch_bp >= hook_detail::UL_BATCH_BASES) {
                flush_batch();
                batch_bp = 0;
            }
        }
        bool closed_ok = ss.close();
        if (!closed_ok || ss.records_read() == 0u) {
            std::cerr << "[ERROR] Corrupt, truncated, or empty ONT-UL input: " << path << "\n";
            return false;
        }
        if (have_graph) flush_batch();
    }

    // Canonical sort & exact integer aggregation -> bit-exact across threads and read orders.
    std::sort(all_votes.begin(), all_votes.end());
    const double unit_llr = std::log(3.0); // Log-odds per unique allele marker vs 3 alternate bases
    size_t i = 0;
    while (i < all_votes.size()) {
        size_t j = i + 1;
        uint64_t margin_sum = all_votes[i].margin;
        while (j < all_votes.size() &&
               all_votes[j].h_ou == all_votes[i].h_ou &&
               all_votes[j].in_ou == all_votes[i].in_ou &&
               all_votes[j].out_ou == all_votes[i].out_ou) {
            margin_sum += all_votes[j].margin;
            ++j;
        }
        uint32_t sup = (uint32_t)std::min<size_t>(j - i, (size_t)std::numeric_limits<uint32_t>::max());
        BridgeVote bv;
        bv.h_ou = all_votes[i].h_ou;
        bv.in_ou = all_votes[i].in_ou;
        bv.out_ou = all_votes[i].out_ou;
        bv.support = sup;
        bv.weight = (float)((double)margin_sum * unit_llr);
        ev.ul_paths.push_back(bv);
        i = j;
    }
    ev.n_ul_reads_mapped = total_mapped;
    return true;
}

// =============================================================================
// Hi-C Graph Integration: align_hic_to_graph & build_phase_evidence
// =============================================================================
namespace hook_detail {

// Low bucket bits are implicit. The remaining key and the low owner bits
// share a word. Extra owner bits are needed only for very many unitigs;
// this never shortens the key or changes which copies are counted.
struct HicKmerIndex {
    static constexpr unsigned OWNER_BITS = 64u - (2u * HIC_K - HIC_BKT_BITS);
    static constexpr uint32_t OWNER_MASK = (uint32_t{1} << OWNER_BITS) - 1u;
    static_assert(OWNER_BITS + 16 >= 33 && OWNER_BITS < 32);
    struct Bucket {
        std::vector<uint64_t> codes;
        std::vector<uint16_t> upper;

        uint32_t owner(size_t i) const {
            uint32_t low = static_cast<uint32_t>(codes[i]) & OWNER_MASK;
            return upper.empty() ? low : low | (uint32_t(upper[i]) << OWNER_BITS);
        }
    };
    std::vector<Bucket> buckets;
    struct Source { const std::string* seq = nullptr; bool eligible = false; };
    using PairTables = std::vector<std::vector<std::pair<uint64_t, uint64_t>>>;

    bool find(uint64_t x, uint32_t& owner) const {
        const auto& b = buckets[x & HIC_BKT_MASK];
        const uint64_t key = x >> HIC_BKT_BITS;
        auto it = std::lower_bound(b.codes.begin(), b.codes.end(), key << OWNER_BITS);
        if (it == b.codes.end() || (*it >> OWNER_BITS) != key) return false;
        owner = b.owner(static_cast<size_t>(it - b.codes.begin()));
        return true;
    }

    struct Chunk { uint32_t uid; size_t beg; size_t end; };
    template<bool Wide, bool Strands = false>
    static void fill_pass(HicKmerIndex& dst, const std::vector<Source>& sources,
                          const std::vector<Chunk>& chunks, int T, PairTables* pairs,
                          size_t shards_per_pass) {
        using Word = std::conditional_t<Wide, std::pair<uint64_t, uint16_t>, uint64_t>;
        auto code = [](const Word& v) -> uint64_t {
            if constexpr (Wide) return v.first;
            else return v;
        };
        // Only the transient occurrence array needs strand. In a doubleton
        // two distinct owners supply the extra bit in their order (ascending
        // if the strands agree). Singletons retain their full owner number.
        const unsigned strand_bits = Strands && pairs != nullptr;
        auto uid = [&](const Word& v) -> uint32_t {
            uint64_t x = code(v) & OWNER_MASK;
            if constexpr (Wide) x |= uint64_t(v.second) << OWNER_BITS;
            return static_cast<uint32_t>(x >> strand_bits);
        };
        // Logical workers own the same chunks in both scans, even if the
        // runtime changes the size of an OpenMP team between scans.
        auto scan = [&](int worker, auto emit) {
            for (size_t ci = static_cast<size_t>(worker); ci < chunks.size(); ci += T) {
                const auto& ch = chunks[ci];
                const auto& s = *sources[ch.uid].seq;
                uint64_t xf = 0, xr = 0;
                int l = 0;
                for (size_t p = ch.beg; p < ch.end; ++p) {
                    int c = encode_base_strict(s[p]);
                    if (c < 0) { l = 0; xf = 0; xr = 0; continue; }
                    xf = ((xf << 2) | static_cast<uint64_t>(c)) & HIC_K_MASK;
                    xr = (xr >> 2) | (static_cast<uint64_t>(3 - c) << HIC_K_SHIFT);
                    if (++l >= HIC_K) {
                        const auto key = carina_ext::TrioYakFilter::yak_hash64(std::min(xf, xr), HIC_K_MASK);
                        emit(key & HIC_BKT_MASK, key >> HIC_BKT_BITS, ch.uid, xf > xr);
                    }
                }
            }
        };
        std::vector<std::vector<size_t>> cursor(T, std::vector<size_t>(HIC_NUM_BKTS));
        #pragma omp parallel for num_threads(T) schedule(static)
        for (int t = 0; t < T; ++t) {
            auto& row = cursor[t];
            scan(t, [&](size_t b, uint64_t, uint32_t, bool) { ++row[b]; });
        }
        std::vector<size_t> start(HIC_NUM_BKTS + 1u);
        for (size_t sb = 0; sb < HIC_NUM_SHARDS; sb += shards_per_pass) {
            const size_t se = std::min(HIC_NUM_SHARDS, sb + shards_per_pass);
            const size_t first = sb << HIC_SHARD_BKT_SHIFT, last = se << HIC_SHARD_BKT_SHIFT;
            size_t n = 0;
            for (size_t b = first; b < last; ++b) {
                start[b] = n;
                for (auto& row : cursor) {
                    const size_t count = row[b];
                    row[b] = n;
                    n += count;
                }
            }
            start[last] = n;
            if (n == 0u) continue;
            // Entries are assigned exactly once, with disjoint writes. Never
            // allocate a second full-sized array to concatenate worker outputs.
            std::unique_ptr<Word[]> raw(new Word[n]);
            #pragma omp parallel for num_threads(T) schedule(static)
            for (int t = 0; t < T; ++t) {
                auto& row = cursor[t];
                scan(t, [&](size_t b, uint64_t key, uint32_t u, bool reverse) {
                    if (b < first || b >= last) return;
                    const uint64_t tag = (uint64_t(u) << strand_bits) | (strand_bits & reverse);
                    const uint64_t bits = (key << OWNER_BITS) | (tag & OWNER_MASK);
                    if constexpr (Wide) raw[row[b]++] = {bits, static_cast<uint16_t>(tag >> OWNER_BITS)};
                    else raw[row[b]++] = bits;
                });
            }
            #pragma omp parallel for num_threads(T) schedule(dynamic, 1)
            for (size_t s = sb; s < se; ++s) {
                std::vector<uint64_t> both;
                const size_t stop = (s + 1u) << HIC_SHARD_BKT_SHIFT;
                for (size_t b = s << HIC_SHARD_BKT_SHIFT; b < stop; ++b) {
                    Word* row = raw.get() + start[b];
                    size_t m = start[b + 1u] - start[b];
                    std::sort(row, row + m);
                    size_t kept = 0;
                    for (size_t i = 0, j; i < m; i = j) {
                        uint64_t key = code(row[i]) >> OWNER_BITS;
                        j = i + 1u;
                        while (j < m && (code(row[j]) >> OWNER_BITS) == key) ++j;
                        if (j - i == 1u && sources[uid(row[i])].eligible) {
                            row[kept++] = row[i];
                        } else if (pairs && j - i == 2u) {
                            uint32_t u = uid(row[i]), v = uid(row[i + 1u]);
                            if (u == v) continue;
                            const bool opposite = Strands && ((code(row[i]) ^ code(row[i + 1u])) & 1u);
                            if ((v < u) != opposite) std::swap(u, v);
                            both.push_back((uint64_t(u) << 32) | v);
                        }
                    }
                    auto& bucket = dst.buckets[b];
                    bucket.codes.resize(kept);
                    if constexpr (Wide) bucket.upper.resize(kept);
                    for (size_t i = 0; i < kept; ++i) {
                        const uint32_t owner = uid(row[i]);
                        bucket.codes[i] = (code(row[i]) & ~uint64_t(OWNER_MASK)) | (owner & OWNER_MASK);
                        if constexpr (Wide) bucket.upper[i] = static_cast<uint16_t>(owner >> OWNER_BITS);
                    }
                }
                if (pairs) {
                    std::sort(both.begin(), both.end());
                    for (size_t i = 0, j; i < both.size(); i = j) {
                        j = i + 1u;
                        while (j < both.size() && both[j] == both[i]) ++j;
                        (*pairs)[s].emplace_back(both[i], static_cast<uint64_t>(j - i));
                    }
                }
            }
        }
    }

    // The standard table is an unordered pair census. The stranded
    // projection also distinguishes opposite strands of the same pair.
    template<bool Strands = false>
    void index(const std::vector<Source>& sources, int threads, PairTables* pairs) {
        buckets.assign(HIC_NUM_BKTS, {});
        if (pairs) pairs->assign(HIC_NUM_SHARDS, {});
        uint64_t total_bp = 0;
        std::vector<Chunk> chunks;
        for (size_t u = 0; u < sources.size(); ++u) {
            const size_t len = sources[u].seq->size();
            total_bp += len;
            if (len < size_t(HIC_K)) continue;
            const size_t count = len - size_t(HIC_K) + 1u;
            for (size_t pos = 0; pos < count; pos += HIC_UNITIG_CHUNK_BP) {
                const size_t stop = std::min(count, pos + HIC_UNITIG_CHUNK_BP);
                chunks.push_back({static_cast<uint32_t>(u), pos, stop + size_t(HIC_K) - 1u});
            }
        }
        if (chunks.empty()) return;
        const int teams = static_cast<int>(std::min<size_t>(chunks.size(), std::max(1, threads)));
        const size_t batch = total_bp > HIC_MULTIPASS_BP ? HIC_SHARDS_PER_PASS : HIC_NUM_SHARDS;
        if (sources.size() - 1u <= (OWNER_MASK >> (Strands && pairs != nullptr))) fill_pass<false, Strands>(*this, sources, chunks, teams, pairs, batch);
        else fill_pass<true, Strands>(*this, sources, chunks, teams, pairs, batch);
    }

    bool build(const UnitigGraphView& view, int n_threads) {
        std::vector<Source> sources(view.unitigs.size());
        for (const auto& u : view.unitigs) {
            if (u.id < 0 || static_cast<size_t>(u.id) >= sources.size() || sources[u.id].seq) {
                buckets.clear();
                return false;
            }
            sources[u.id] = {&u.seq, u.copy_class == CopyClass::ONE_N};
        }
        index(sources, n_threads, nullptr);
        return true;
    }

    inline int32_t map_read(const std::string& seq, std::vector<int32_t>& hits) const {
        hits.clear();
        if (seq.size() < (size_t)HIC_K || buckets.empty()) return -1;
        uint64_t xf = 0, xr = 0;
        int l = 0;
        for (char ch : seq) {
            int c = encode_base_strict(ch);
            if (c < 0) { l = 0; xf = 0; xr = 0; continue; }
            xf = ((xf << 2) | (uint64_t)c) & HIC_K_MASK;
            xr = (xr >> 2) | ((uint64_t)(3 - c) << HIC_K_SHIFT);
            if (++l >= HIC_K) {
                uint64_t y = (xf < xr) ? xf : xr;
                uint64_t x = carina_ext::TrioYakFilter::yak_hash64(y, HIC_K_MASK);
                uint32_t owner;
                if (find(x, owner)) hits.push_back(static_cast<int32_t>(owner));
            }
        }
        if (hits.empty()) return -1;
        std::sort(hits.begin(), hits.end());
        int32_t best_u = -1;
        int32_t best_c = 0;
        int32_t sec_c = 0;
        size_t i = 0;
        while (i < hits.size()) {
            size_t j = i + 1;
            while (j < hits.size() && hits[j] == hits[i]) ++j;
            int32_t cnt = (int32_t)(j - i);
            if (cnt > best_c) {
                sec_c = best_c;
                best_c = cnt;
                best_u = hits[i];
            } else if (cnt > sec_c) {
                sec_c = cnt;
            }
            i = j;
        }
        if (sec_c == 0 && best_c >= 1) return best_u;
        if (best_c >= HIC_DOM_MIN && best_c >= HIC_DOM_MULT * sec_c + 1) return best_u;
        return -1;
    }
};

// Where the doubletons of two sequences lie on them. Of a large genome a sample by hash, one word in `stride` (a power of two), so that
// no more than kMostPlaces are held at once.
inline std::vector<origin::SharedWord> shared_words(const std::vector<HicKmerIndex::Source>& sources, [[maybe_unused]] int threads, int64_t& stride) {
    constexpr uint64_t kMostPlaces = uint64_t{1} << 23;
    uint64_t total_bp = 0;
    for (const auto& s : sources) total_bp += s.seq->size();
    for (stride = 1; total_bp / (uint64_t)stride > kMostPlaces; stride *= 2) {}
    struct Place { uint64_t key; uint32_t contig; bool reverse; int64_t at; };
    std::vector<Place> places;
    #pragma omp parallel num_threads(threads)
    {
        std::vector<Place> mine;
        #pragma omp for schedule(dynamic, 1) nowait
        for (size_t u = 0; u < sources.size(); ++u) {
            const std::string& s = *sources[u].seq;
            uint64_t xf = 0, xr = 0;
            int l = 0;
            for (size_t p = 0; p < s.size(); ++p) {
                const int c = encode_base_strict(s[p]);
                if (c < 0) { l = 0; xf = 0; xr = 0; continue; }
                xf = ((xf << 2) | static_cast<uint64_t>(c)) & HIC_K_MASK;
                xr = (xr >> 2) | (static_cast<uint64_t>(3 - c) << HIC_K_SHIFT);
                if (++l < HIC_K) continue;
                const uint64_t key = carina_ext::TrioYakFilter::yak_hash64(std::min(xf, xr), HIC_K_MASK);
                if ((key & (uint64_t)(stride - 1)) == 0u) mine.push_back({key, static_cast<uint32_t>(u), xf > xr, (int64_t)p + 1 - HIC_K});
            }
        }
        #pragma omp critical(carina_shared_words)
        places.insert(places.end(), mine.begin(), mine.end());
    }
    std::sort(places.begin(), places.end(), [](const Place& a, const Place& b) { return std::tie(a.key, a.contig, a.at) < std::tie(b.key, b.contig, b.at); });
    std::vector<origin::SharedWord> words;
    for (size_t i = 0, j = 0; i < places.size(); i = j) {
        while (j < places.size() && places[j].key == places[i].key) ++j;
        const Place &a = places[i], &b = places[j - 1];
        if (j - i != 2 || a.contig == b.contig) continue;
        const bool opposite = a.reverse != b.reverse;
        words.push_back({a.contig, b.contig, opposite, a.at, opposite ? (int64_t)sources[b.contig].seq->size() - HIC_K - b.at : b.at});
    }
    std::sort(words.begin(), words.end(), [](const auto& a, const auto& b) {
        return std::tie(a.u, a.v, a.opposite, a.u_at, a.v_at) < std::tie(b.u, b.v, b.opposite, b.u_at, b.v_at);
    });
    return words;
}

// Mate direction is needed for the null, not for the edge census.
inline uint64_t undirected_edges(const std::vector<std::pair<uint64_t,uint32_t>>& counts) {
    uint64_t n = 0;
    for (const auto& entry : counts) {
        const uint64_t k = entry.first, rev = (k >> 32) | (k << 32);
        if (k <= rev) { ++n; continue; }
        const auto it = std::lower_bound(counts.begin(),counts.end(),std::make_pair(rev,uint32_t{}));
        n += (it == counts.end() || it->first != rev);
    }
    return n;
}

// Effective error of a sign with the observed information per pair.
// Preserve mate direction until conditioning on the arm margins.
inline double estimate_hic_trans_rate(
    const UnitigGraphView& view, const std::vector<UnitigPairVote>& pairs,
    std::vector<UnitigPairVote>* scored = nullptr
) {
    if (pairs.empty()) {
        if (scored) scored->clear();
        return 0.5;
    }
    GraphAdj adj;
    adj.build(view);
    const contact::Geometry geometry(view, adj.edges);
    return contact::score(geometry, pairs, scored);
}

} // namespace hook_detail

inline bool align_hic_to_graph(
    const std::vector<std::string>& h1_paths,
    const std::vector<std::string>& h2_paths,
    const UnitigGraphView& view,
    PhaseEvidence& ev,
    int n_threads = 16
) {
    ev.hic_contacts.clear();
    ev.n_hic_pairs_mapped = 0;
    ev.n_hic_contact_edges_raw = 0;
    if (h1_paths.empty() && h2_paths.empty()) return true;
    if (h1_paths.size() != h2_paths.size()) {
        std::cerr << "[ERROR] Hi-C R1 and R2 file counts differ: "
                  << h1_paths.size() << " vs " << h2_paths.size() << "\n";
        return false;
    }

    const int T = std::max(1, n_threads);
    const bool have_graph = !view.unitigs.empty();
    hook_detail::HicKmerIndex idx;
    if (have_graph) {
        if (!idx.build(view, T)) {
            std::cerr << "[ERROR] Invalid UnitigGraphView unitig IDs for Hi-C indexing.\n";
            return false;
        }
    }

    constexpr uint64_t INVALID_PAIR = std::numeric_limits<uint64_t>::max();
    std::vector<uint64_t> raw_pairs;
    std::vector<std::pair<uint64_t, uint32_t>> merged_pairs;
    uint64_t total_mapped = 0;
    auto compact_pairs = [&]() {
        if (raw_pairs.empty()) return;
        std::sort(raw_pairs.begin(), raw_pairs.end());
        std::vector<std::pair<uint64_t, uint32_t>> tmp;
        tmp.reserve(merged_pairs.size() + raw_pairs.size() / 2u + 16u);
        size_t a = 0, b = 0;
        while (a < merged_pairs.size() || b < raw_pairs.size()) {
            uint64_t k = 0;
            uint64_t c = 0;
            if (b >= raw_pairs.size() || (a < merged_pairs.size() && merged_pairs[a].first < raw_pairs[b])) {
                k = merged_pairs[a].first;
                c = merged_pairs[a].second;
                ++a;
            } else {
                k = raw_pairs[b];
                if (a < merged_pairs.size() && merged_pairs[a].first == k) {
                    c += merged_pairs[a].second;
                    ++a;
                }
                while (b < raw_pairs.size() && raw_pairs[b] == k) { ++c; ++b; }
            }
            uint32_t sat = (uint32_t)std::min<uint64_t>(c, (uint64_t)std::numeric_limits<uint32_t>::max());
            tmp.emplace_back(k, sat);
        }
        merged_pairs.swap(tmp);
        raw_pairs.clear();
    };
    std::vector<std::pair<std::string, std::string>> batch;
    batch.reserve(hook_detail::HIC_BATCH_PAIRS);
    std::vector<uint64_t> batch_out;

    auto flush_batch = [&]() {
        if (batch.empty()) return;
        const size_t B = batch.size();
        batch_out.assign(B, INVALID_PAIR);
        #pragma omp parallel num_threads(T)
        {
            std::vector<int32_t> hits;
            #pragma omp for schedule(dynamic, 128)
            for (size_t i = 0; i < B; ++i) {
                int32_t u1 = idx.map_read(batch[i].first, hits);
                if (u1 < 0) continue;
                int32_t u2 = idx.map_read(batch[i].second, hits);
                if (u2 < 0 || u1 == u2) continue;
                batch_out[i] = ((uint64_t)(uint32_t)u1 << 32) | (uint64_t)(uint32_t)u2;
            }
        }
        for (size_t i = 0; i < B; ++i) {
            if (batch_out[i] != INVALID_PAIR) {
                raw_pairs.push_back(batch_out[i]);
                ++total_mapped;
            }
        }
        batch.clear();
        if (raw_pairs.size() >= (1u << 22)) compact_pairs(); // <= 32 MiB streaming pair buffer
    };

    for (size_t fi = 0; fi < h1_paths.size(); ++fi) {
        hook_detail::SeqStream s1, s2;
        if (!s1.open(h1_paths[fi])) {
            std::cerr << "[ERROR] Cannot open or invalid Hi-C R1 input: " << h1_paths[fi] << "\n";
            return false;
        }
        if (!s2.open(h2_paths[fi])) {
            std::cerr << "[ERROR] Cannot open or invalid Hi-C R2 input: " << h2_paths[fi] << "\n";
            return false;
        }
        std::string r1, r2;
        bool mismatch = false;
        while (true) {
            bool ok1 = s1.next(r1);
            bool ok2 = s2.next(r2);
            if (ok1 != ok2) {
                mismatch = true;
                break;
            }
            if (!ok1) break;
            if (!have_graph) continue;
            batch.emplace_back(std::move(r1), std::move(r2));
            if (batch.size() >= hook_detail::HIC_BATCH_PAIRS) flush_batch();
        }
        bool c1 = s1.close();
        bool c2 = s2.close();
        if (mismatch || !c1 || !c2 || s1.records_read() == 0u || s1.records_read() != s2.records_read()) {
            std::cerr << "[ERROR] Corrupt, truncated, empty, or mismatched Hi-C pair: "
                      << h1_paths[fi] << " vs " << h2_paths[fi] << "\n";
            return false;
        }
        if (have_graph) flush_batch();
    }

    compact_pairs();
    ev.hic_contacts.reserve(merged_pairs.size());
    for (const auto& mp : merged_pairs) {
        UnitigPairVote pv;
        pv.u = (int32_t)(mp.first >> 32);
        pv.v = (int32_t)(mp.first & 0xFFFFFFFFULL);
        pv.support = mp.second;
        pv.weight = 0.0f;
        ev.hic_contacts.push_back(pv);
    }

    ev.n_hic_contact_edges_raw = hook_detail::undirected_edges(merged_pairs);
    ev.hic_raw_contacts = ev.hic_contacts;
    std::vector<UnitigPairVote> scored;
    hook_detail::estimate_hic_trans_rate(view, ev.hic_contacts, &scored);
    ev.hic_contacts.swap(scored);
    ev.n_hic_pairs_mapped = total_mapped;
    return true;
}

inline bool build_phase_evidence(
    const std::vector<std::string>& ul_paths,
    const std::vector<std::string>& h1_paths,
    const std::vector<std::string>& h2_paths,
    const UnitigGraphView& view,
    PhaseEvidence& ev,
    int n_threads = 16
) {
    ev = PhaseEvidence{};
    if (!align_ul_to_graph(ul_paths, view, ev, n_threads)) return false;
    if (!align_hic_to_graph(h1_paths, h2_paths, view, ev, n_threads)) return false;
    return true;
}


// =============================================================================
// Assign the two unparented sets from sequence continuity and contacts.
// =============================================================================
struct HicGlobalPhaseStats {
    uint64_t n_1n_contigs = 0;
    uint64_t n_allelic_edges = 0;
    uint64_t n_hic_pairs_mapped = 0;
    uint64_t n_contact_edges = 0;
    double e_hic_global = 0.5;
    double z_score = 0.0;
    uint64_t n_components_phased = 0;
    uint64_t n_contigs_flipped = 0;
    bool signal_passed = false;
};

inline bool phase_haplotypes_with_hic(
    const std::vector<std::string>& h1_paths,
    const std::vector<std::string>& h2_paths,
    std::vector<ContigRecord>& hap1_contigs,
    std::vector<ContigRecord>& hap2_contigs,
    int n_threads = 16,
    HicGlobalPhaseStats* stats_out = nullptr,
    const origin::Terminals& terminal_span = {}
) {
    HicGlobalPhaseStats st;
    auto finish_ok = [&]() {
        if (stats_out) *stats_out = st;
        return true;
    };
    if (h1_paths.size() != h2_paths.size()) return false;
    auto validate_streams_only = [&]() -> bool {
        for (size_t fi = 0; fi < h1_paths.size(); ++fi) {
            hook_detail::SeqStream s1, s2;
            if (!s1.open(h1_paths[fi]) || !s2.open(h2_paths[fi])) return false;
            std::string r1, r2;
            bool mismatch = false;
            while (true) {
                bool ok1 = s1.next(r1), ok2 = s2.next(r2);
                if (ok1 != ok2) { mismatch = true; break; }
                if (!ok1) break;
            }
            bool c1 = s1.close(), c2 = s2.close();
            if (mismatch || !c1 || !c2 || s1.records_read() == 0u || s1.records_read() != s2.records_read()) return false;
        }
        return true;
    };
    if (hap1_contigs.empty() && hap2_contigs.empty()) {
        if (!validate_streams_only()) return false;
        return finish_ok();
    }

    const int T = std::max(1, n_threads);

    // 1. Identify canonical sequence hashes to separate dosage==2 shared contigs (present in BOTH
    //    hap1 and hap2) from dosage==1 haplotype-exclusive contigs (present in EITHER hap1 OR hap2).
    auto canon_hash = [](const std::string& seq) -> Hash128 {
        Hash128 hf = carina_ext::fast_hash_seq128(seq);
        std::string rc = carina::revcomp(seq);
        Hash128 hr = carina_ext::fast_hash_seq128(rc);
        return (hr < hf) ? hr : hf;
    };

    std::vector<Hash128> h1_ch(hap1_contigs.size()), h2_ch(hap2_contigs.size());
    for (size_t i = 0; i < hap1_contigs.size(); ++i) h1_ch[i] = canon_hash(hap1_contigs[i].seq);
    for (size_t i = 0; i < hap2_contigs.size(); ++i) h2_ch[i] = canon_hash(hap2_contigs[i].seq);

    std::vector<Hash128> h1_sorted = h1_ch, h2_sorted = h2_ch;
    std::sort(h1_sorted.begin(), h1_sorted.end());
    std::sort(h2_sorted.begin(), h2_sorted.end());

    struct OneNCtg {
        uint8_t orig_hap = 0; // 1 = hap1, 2 = hap2
        size_t orig_idx = 0;
        size_t len = 0;
        Hash128 ch{};
        const std::string* seq = nullptr;
    };
    std::vector<OneNCtg> one_n;
    std::vector<uint8_t> h1_is_1n(hap1_contigs.size(), 0u), h2_is_1n(hap2_contigs.size(), 0u);
    for (size_t i = 0; i < hap1_contigs.size(); ++i) {
        if (hap1_contigs[i].dosage == 1 && !std::binary_search(h2_sorted.begin(), h2_sorted.end(), h1_ch[i])) {
            h1_is_1n[i] = 1u;
            one_n.push_back({1u, i, hap1_contigs[i].seq.size(), h1_ch[i], &hap1_contigs[i].seq});
        }
    }
    for (size_t i = 0; i < hap2_contigs.size(); ++i) {
        if (hap2_contigs[i].dosage == 1 && !std::binary_search(h1_sorted.begin(), h1_sorted.end(), h2_ch[i])) {
            h2_is_1n[i] = 1u;
            one_n.push_back({2u, i, hap2_contigs[i].seq.size(), h2_ch[i], &hap2_contigs[i].seq});
        }
    }
    st.n_1n_contigs = (uint64_t)one_n.size();
    if (one_n.size() < 2u) { if (!validate_streams_only()) return false; return finish_ok(); }

    // Canonical order (len DESC, ch ASC) guarantees 100% invariance under input order, allrc, and 1t==Nt!
    std::sort(one_n.begin(), one_n.end(), [](const OneNCtg& a, const OneNCtg& b) {
        if (a.len != b.len) return a.len > b.len;
        if (!(a.ch == b.ch)) return a.ch < b.ch;
        return a.orig_hap < b.orig_hap;
    });
    const size_t M = one_n.size();

    // Count every 31-mer across the 1n contigs. Keep unique keys for
    // placement and the distinct-owner doubletons for homologous pairs.
    using Index = hook_detail::HicKmerIndex;
    Index idx;
    Index::PairTables shard_occ2;
    std::vector<Index::Source> sources;
    sources.reserve(M);
    uint64_t total_bp = 0;
    for (const auto& contig : one_n) {
        sources.push_back({contig.seq, !h1_paths.empty()});
        total_bp += contig.len;
    }
    if (total_bp < (uint64_t)hook_detail::HIC_K) { if (!validate_streams_only()) return false; return finish_ok(); }
    idx.index<true>(sources, T, &shard_occ2);

    origin::StrandCounts counts;
    for (auto& part : shard_occ2) {
        for (const auto& [key, count] : part) {
            const size_t a = key >> 32, b = (uint32_t)key;
            counts[std::minmax(a, b)][a > b] += static_cast<int64_t>(count);
        }
        Index::PairTables::value_type().swap(part);
    }
    std::vector<int64_t> lengths;
    for (const auto& contig : one_n) lengths.push_back((int64_t)contig.len);
    int64_t stride = 1;
    const auto words = hook_detail::shared_words(sources, T, stride);
    const origin::Shares alleles = origin::allelic_shares(lengths, counts, words, hook_detail::HIC_K, stride);
    for (const auto& [pair, count] : counts) {
        const auto share = alleles.find(pair);
        st.n_allelic_edges += share == alleles.end() || (double)count[0] * share->second[0] + (double)count[1] * share->second[1] >= 1.0;
    }

    std::vector<int8_t> initial(M);
    std::map<size_t, size_t> first_port;
    for (size_t i = 0; i < M; ++i) {
        const auto& z = one_n[i];
        const auto& rec = z.orig_hap == 1 ? hap1_contigs[z.orig_idx] : hap2_contigs[z.orig_idx];
        initial[i] = z.orig_hap == 1 ? 1 : -1;
        if (rec.source >= 0) {
            const auto id = static_cast<size_t>(rec.source);
            const bool turn = !terminal_span.flipped.empty() && terminal_span.flipped.at(id);
            first_port.emplace(id, 2 * i + (turn != rec.turned));
        }
    }
    auto graph = origin::sequence_links(M, terminal_span, first_port, counts, alleles);
    counts.clear();

    // 3. Stream paired (R1, R2) Hi-C reads against the unique occ==1 k=31 index (bounded 32 MiB buffer!)
    const uint64_t INVALID_PAIR = std::numeric_limits<uint64_t>::max();
    std::vector<uint64_t> raw_pairs;
    std::vector<std::pair<uint64_t, uint32_t>> contacts;
    uint64_t total_mapped = 0;
    auto compact_pairs = [&]() {
        if (raw_pairs.empty()) return;
        std::sort(raw_pairs.begin(), raw_pairs.end());
        std::vector<std::pair<uint64_t, uint32_t>> tmp;
        tmp.reserve(contacts.size() + raw_pairs.size() / 2u + 16u);
        size_t a = 0, b = 0;
        while (a < contacts.size() || b < raw_pairs.size()) {
            uint64_t k = 0, c = 0;
            if (b >= raw_pairs.size() || (a < contacts.size() && contacts[a].first < raw_pairs[b])) {
                k = contacts[a].first; c = contacts[a].second; ++a;
            } else {
                k = raw_pairs[b];
                if (a < contacts.size() && contacts[a].first == k) { c += contacts[a].second; ++a; }
                while (b < raw_pairs.size() && raw_pairs[b] == k) { ++c; ++b; }
            }
            tmp.emplace_back(k, (uint32_t)std::min<uint64_t>(c, (uint64_t)std::numeric_limits<uint32_t>::max()));
        }
        contacts.swap(tmp);
        raw_pairs.clear();
    };

    std::vector<std::pair<std::string, std::string>> batch;
    batch.reserve(hook_detail::HIC_BATCH_PAIRS);
    std::vector<uint64_t> batch_out;
    auto flush_batch = [&]() {
        if (batch.empty()) return;
        const size_t B = batch.size();
        batch_out.assign(B, INVALID_PAIR);
        #pragma omp parallel num_threads(T)
        {
            std::vector<int32_t> hits;
            #pragma omp for schedule(dynamic, 128)
            for (size_t i = 0; i < B; ++i) {
                int32_t u1 = idx.map_read(batch[i].first, hits);
                if (u1 < 0) continue;
                int32_t u2 = idx.map_read(batch[i].second, hits);
                if (u2 < 0 || u1 == u2) continue;
                batch_out[i] = ((uint64_t)(uint32_t)u1 << 32) | (uint64_t)(uint32_t)u2;
            }
        }
        for (size_t i = 0; i < B; ++i) {
            if (batch_out[i] != INVALID_PAIR) { raw_pairs.push_back(batch_out[i]); ++total_mapped; }
        }
        batch.clear();
        if (raw_pairs.size() >= (1u << 22)) compact_pairs();
    };

    for (size_t fi = 0; fi < h1_paths.size(); ++fi) {
        hook_detail::SeqStream s1, s2;
        if (!s1.open(h1_paths[fi]) || !s2.open(h2_paths[fi])) return false;
        std::string r1, r2;
        bool mismatch = false;
        while (true) {
            bool ok1 = s1.next(r1);
            bool ok2 = s2.next(r2);
            if (ok1 != ok2) { mismatch = true; break; }
            if (!ok1) break;
            batch.emplace_back(std::move(r1), std::move(r2));
            if (batch.size() >= hook_detail::HIC_BATCH_PAIRS) flush_batch();
        }
        bool c1 = s1.close(), c2 = s2.close();
        if (mismatch || !c1 || !c2 || s1.records_read() == 0u || s1.records_read() != s2.records_read()) return false;
        flush_batch();
    }
    compact_pairs();
    // Free k-mer index immediately before signed orientation fit.
    { hook_detail::HicKmerIndex empty_idx; std::swap(idx, empty_idx); }
    st.n_hic_pairs_mapped = total_mapped;
    st.n_contact_edges = hook_detail::undirected_edges(contacts);
    const auto evidence = origin::contacts(graph, M, hook_detail::HIC_K, contacts);
    st.n_components_phased = evidence.components;
    st.e_hic_global = evidence.trans;
    st.z_score = evidence.max_z;
    st.signal_passed = evidence.components != 0;
    if (!st.signal_passed) return finish_ok();
    const auto assignment = origin::fit(initial, origin::ordered(graph));
    if (assignment.sign == initial) return finish_ok();

    // Rebuild the two views without altering the dosage of shared sequences.
    std::vector<ContigRecord> new_h1, new_h2;
    new_h1.reserve(hap1_contigs.size());
    new_h2.reserve(hap2_contigs.size());
    for (size_t i = 0; i < hap1_contigs.size(); ++i) {
        if (!h1_is_1n[i]) new_h1.push_back(std::move(hap1_contigs[i]));
    }
    for (size_t i = 0; i < hap2_contigs.size(); ++i) {
        if (!h2_is_1n[i]) new_h2.push_back(std::move(hap2_contigs[i]));
    }
    for (size_t u = 0; u < M; ++u) {
        ContigRecord rec = (one_n[u].orig_hap == 1u)
                               ? std::move(hap1_contigs[one_n[u].orig_idx])
                               : std::move(hap2_contigs[one_n[u].orig_idx]);
        const uint8_t tgt = assignment.sign[u] > 0 ? 1u : 2u;
        if (tgt != one_n[u].orig_hap) ++st.n_contigs_flipped;
        if (tgt == 1u) new_h1.push_back(std::move(rec));
        else new_h2.push_back(std::move(rec));
    }
    auto sort_and_rename = [&](std::vector<ContigRecord>& vec, const char* pfx) {
        std::vector<std::pair<size_t, Hash128>> keys(vec.size());
        for (size_t i = 0; i < vec.size(); ++i) keys[i] = {i, canon_hash(vec[i].seq)};
        std::sort(keys.begin(), keys.end(), [&](const auto& a, const auto& b) {
            if (vec[a.first].seq.size() != vec[b.first].seq.size())
                return vec[a.first].seq.size() > vec[b.first].seq.size();
            return a.second < b.second;
        });
        std::vector<ContigRecord> sorted;
        sorted.reserve(vec.size());
        for (size_t i = 0; i < keys.size(); ++i) {
            auto rec = std::move(vec[keys[i].first]);
            rec.name = std::string(pfx) + "_" + std::to_string(i + 1u) +
                       (rec.is_circular ? "_circ" : "_lin") + "_c" + std::to_string(rec.dosage);
            sorted.push_back(std::move(rec));
        }
        vec.swap(sorted);
    };
    sort_and_rename(new_h1, "h1");
    sort_and_rename(new_h2, "h2");
    hap1_contigs.swap(new_h1);
    hap2_contigs.swap(new_h2);
    return finish_ok();
}

} // namespace carina::v10
