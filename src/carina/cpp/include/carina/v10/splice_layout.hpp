#pragma once

#include "carina/common.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/v10/types.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

namespace carina::v10 {

// =============================================================================
// Exact Base-Space Splice Stitching, ContigLayout Tracking, Canonicalization,
// and Deterministic HPC Minimizer Helpers.
// =============================================================================

struct BaseSplice {
    int a_cut = 0;  // keep a[0..a_cut)
    int b_cut = 0;  // append b[b_cut..lb)
    int ovl_bp = 0; // (la - a_cut) + b_cut
};

inline int rle_prefix_bp(const std::string& s, int n_tok) noexcept {
    const int n = (int)s.size();
    int bp = 0, tok = 0;
    char prev = 0;
    while (bp < n) {
        char c = s[(size_t)bp];
        if (c != prev) {
            if (tok >= n_tok) break;
            prev = c;
            ++tok;
        }
        ++bp;
    }
    return bp;
}

inline int rle_suffix_bp(const std::string& s, int n_tok) noexcept {
    const int n = (int)s.size();
    int bp = 0, tok = 0;
    char prev = 0;
    while (bp < n) {
        char c = s[(size_t)(n - 1 - bp)];
        if (c != prev) {
            if (tok >= n_tok) break;
            prev = c;
            ++tok;
        }
        ++bp;
    }
    return bp;
}

inline BaseSplice find_base_splice(const std::string& a, const std::string& b, int approx_rle_ovl) {
    const int la = (int)a.size(), lb = (int)b.size();
    if (la == 0 || lb == 0 || approx_rle_ovl <= 0) return {la, 0, 0};

    const int ra = rle_suffix_bp(a, approx_rle_ovl);
    const int rb = rle_prefix_bp(b, approx_rle_ovl);
    const int max_win = std::min(la, lb);
    const int approx_bp = std::min(max_win, std::max(std::min(50, max_win), (ra + rb) / 2));
    const int search_tol = std::max(512, approx_bp / 4);

    auto search_k = [&](int K, BaseSplice& out) -> bool {
        if (max_win < K || approx_bp < K) return false;
        const int margin = std::min(512, std::max(0, (approx_bp - K) / 2));
        const int outer_lo = K;
        const int outer_hi = std::min(la, approx_bp);
        const int inner_lo = std::min(outer_hi, std::max(outer_lo, K + margin));
        const int inner_hi = std::min(outer_hi, std::max(inner_lo, approx_bp - std::min(512, std::max(0, (approx_bp - K) / 3))));
        const int mid = inner_lo;
        const int step = std::max(64, approx_bp / 32);

        bool have_rep = false;
        int rep_best_d = 1000000000;
        BaseSplice rep_sp{la, approx_bp, approx_bp};

        auto probe_at = [&](int a_from_end) -> bool {
            if (a_from_end < K || a_from_end > la) return false;
            const int a_pos = la - a_from_end;
            const int exp_b = approx_bp - a_from_end;
            const int lo = std::max(0, exp_b - search_tol);
            const int hi = std::min(lb - K, exp_b + search_tol);
            if (lo > hi) return false;
            const char* probe = a.data() + a_pos;
            const char* p = b.data() + lo;
            const char* end = b.data() + hi + 1;
            int hits = 0, best_b = -1, best_d = 1000000000;
            while (p < end) {
                const char* hit = (const char*)std::memchr(p, probe[0], (size_t)(end - p));
                if (!hit) break;
                if (std::memcmp(hit, probe, (size_t)K) == 0) {
                    ++hits;
                    const int pos_b = (int)(hit - b.data());
                    const int d = std::abs(pos_b - exp_b);
                    if (d < best_d) { best_d = d; best_b = pos_b; }
                    if (hits >= 3 && best_d == 0) break;
                }
                p = hit + 1;
            }
            if (best_b < 0) return false;
            const int ovl = best_b + a_from_end;
            if (ovl < K) return false;
            if (hits == 1) {
                out = {a_pos, best_b, ovl};
                return true;
            }
            if (best_d < rep_best_d) {
                rep_best_d = best_d;
                rep_sp = {a_pos, best_b, ovl};
                have_rep = true;
            }
            return false;
        };

        auto scan_range = [&](int r_lo, int r_hi) -> bool {
            const int max_span = std::max(mid - r_lo, r_hi - mid);
            for (int off = 0; off <= max_span; off += step) {
                const int p1 = mid + off;
                if (p1 >= r_lo && p1 <= r_hi && probe_at(p1)) return true;
                if (off > 0) {
                    const int p2 = mid - off;
                    if (p2 >= r_lo && p2 <= r_hi && probe_at(p2)) return true;
                }
            }
            return false;
        };

        if (scan_range(inner_lo, inner_hi)) return true;
        if ((inner_lo > outer_lo || inner_hi < outer_hi) && scan_range(outer_lo, outer_hi)) return true;
        if (have_rep) { out = rep_sp; return true; }
        return false;
    };

    BaseSplice sp{la, approx_bp, approx_bp};
    static constexpr int kProbeLens[3] = {49, 31, 19}; // descending exact anchor lengths
    for (int K : kProbeLens) {
        if (search_k(K, sp)) return sp;
    }
    const int fb = std::min(max_win, std::max(0, approx_bp));
    return {la, fb, fb};
}

// Fast zero-allocation check whether revcomp(s) < s lexicographically.
inline bool is_revcomp_smaller(const std::string& s) noexcept {
    const size_t n = s.size();
    const char* p = s.data();
    auto comp = [](char c) noexcept -> char {
        switch (c) {
            case 'A': return 'T';
            case 'C': return 'G';
            case 'G': return 'C';
            case 'T': return 'A';
            default:  return 'N';
        }
    };
    for (size_t i = 0; i < n; ++i) {
        char cf = p[i];
        char cr = comp(p[n - 1 - i]);
        if (cr != cf) return cr < cf;
    }
    return false;
}

// Canonicalize contig sequence identically to carina::canonicalize_contig while
// keeping every LayoutRead's [c_beg, c_end) and rc orientation synchronized.
inline void canonicalize_with_layout(std::string& seq, ContigLayout* lay, bool is_circular) {
    if (seq.empty()) return;
    const int32_t L = (int32_t)seq.size();
    if (!is_circular) {
        if (is_revcomp_smaller(seq)) {
            seq = carina::revcomp(seq);
            if (lay) {
                for (auto& lr : lay->reads) {
                    int32_t nb = L - lr.c_end;
                    int32_t ne = L - lr.c_beg;
                    lr.c_beg = std::max<int32_t>(0, nb);
                    lr.c_end = std::min<int32_t>(L, ne);
                    lr.rc ^= 1u;
                }
                std::reverse(lay->reads.begin(), lay->reads.end());
            }
        }
        return;
    }
    std::string rc = carina::revcomp(seq);
    int r1 = carina::booth_min_rotation(seq);
    std::string rot1 = seq.substr((size_t)r1) + seq.substr(0, (size_t)r1);
    int r2 = carina::booth_min_rotation(rc);
    std::string rot2 = rc.substr((size_t)r2) + rc.substr(0, (size_t)r2);
    if (rot1 <= rot2) {
        seq = std::move(rot1);
        if (lay && L > 0) {
            for (auto& lr : lay->reads) {
                int32_t span = std::max<int32_t>(1, lr.c_end - lr.c_beg);
                int32_t nb = (lr.c_beg - r1) % L;
                if (nb < 0) nb += L;
                lr.c_beg = nb;
                lr.c_end = nb + span;
            }
        }
    } else {
        seq = std::move(rot2);
        if (lay && L > 0) {
            for (auto& lr : lay->reads) {
                int32_t fb = L - lr.c_end;
                int32_t span = std::max<int32_t>(1, lr.c_end - lr.c_beg);
                int32_t nb = (fb - r2) % L;
                if (nb < 0) nb += L;
                lr.c_beg = nb;
                lr.c_end = nb + span;
                lr.rc ^= 1u;
            }
            std::reverse(lay->reads.begin(), lay->reads.end());
        }
    }
}

// Spell a sequence from oriented non-contained read IDs and optional RLE overlaps,
// tracking backbone and anchored contained-read coordinates when `lay != nullptr`.
inline void spell_onodes(
    const carina_ext::PackedReadStore& store,
    const std::vector<uint32_t>& local2global,
    const std::vector<int32_t>& onodes,
    const std::vector<int32_t>& ovls,
    bool is_circular,
    int32_t wrap_ovl,
    int32_t est_bp,
    double rle_to_raw,
    const std::vector<uint32_t>* cont_off,
    const std::vector<uint32_t>* cont_ids,
    const std::vector<ContAnchor>* cont_parent,
    std::string& rseq_buf,
    std::string& seq_out,
    ContigLayout* lay_out
) {
    seq_out.clear();
    seq_out.reserve((size_t)std::max<int32_t>(est_bp, 256) + 1024);
    if (lay_out) {
        lay_out->reads.clear();
        lay_out->reads.reserve(onodes.size() * 2);
    }

    int32_t prefix_trim = 0;
    for (size_t k = 0; k < onodes.size(); ++k) {
        const int32_t nd = onodes[k];
        const uint32_t gid = local2global[(size_t)(nd >> 1)];
        const uint8_t rrc = (uint8_t)(nd & 1);
        if (rrc) store.decode_seq_rc(gid, rseq_buf);
        else store.decode_seq(gid, rseq_buf);
        const int32_t rlen = (int32_t)rseq_buf.size();
        int32_t r_beg = 0;
        if (k == 0) {
            seq_out = rseq_buf;
            r_beg = 0;
        } else {
            BaseSplice sp = find_base_splice(seq_out, rseq_buf, ovls[k - 1]);
            r_beg = sp.a_cut - sp.b_cut;
            seq_out.resize((size_t)sp.a_cut);
            if (sp.b_cut < rlen) {
                seq_out.append(rseq_buf.data() + sp.b_cut, (size_t)(rlen - sp.b_cut));
            }
        }
        if (lay_out) {
            lay_out->reads.push_back({gid, std::max<int32_t>(0, r_beg), r_beg + rlen, rrc, 0u, {0, 0}});
            if (cont_off && cont_ids && cont_parent && gid + 1 < cont_off->size()) {
                const uint32_t cb = (*cont_off)[gid], ce = (*cont_off)[gid + 1];
                const int32_t prle = std::max<int32_t>(1, (int32_t)store.meta[gid].rle_len);
                const double scale = (rlen > 0) ? ((double)rlen / (double)prle) : rle_to_raw;
                for (uint32_t ci = cb; ci < ce; ++ci) {
                    const uint32_t cid = (*cont_ids)[ci];
                    const auto& ca = (*cont_parent)[cid];
                    int32_t lb = (int32_t)std::llround((double)ca.p_beg * scale);
                    int32_t le = (int32_t)std::llround((double)ca.p_end * scale);
                    int32_t off_b = rrc ? (rlen - le) : lb;
                    int32_t off_e = rrc ? (rlen - lb) : le;
                    if (off_e <= off_b) off_e = off_b + (int32_t)store.meta[cid].len;
                    lay_out->reads.push_back({
                        cid,
                        std::max<int32_t>(0, r_beg + off_b),
                        r_beg + off_e,
                        (uint8_t)(rrc ^ (ca.rc & 1u)),
                        1u,
                        {0, 0}
                    });
                }
            }
        }
    }
    if (is_circular && wrap_ovl > 0 && seq_out.size() >= 400) {
        BaseSplice sp = find_base_splice(seq_out, seq_out, wrap_ovl);
        if (sp.ovl_bp > 0 && sp.a_cut > sp.b_cut && (size_t)sp.ovl_bp + 200 < seq_out.size()) {
            seq_out.resize((size_t)sp.a_cut);
            if (sp.b_cut > 0) {
                seq_out.erase(0, (size_t)sp.b_cut);
                prefix_trim = sp.b_cut;
            }
        }
    }
    if (lay_out && prefix_trim > 0) {
        const int32_t L = (int32_t)seq_out.size();
        for (auto& lr : lay_out->reads) {
            lr.c_beg = std::max<int32_t>(0, lr.c_beg - prefix_trim);
            lr.c_end = std::max<int32_t>(lr.c_beg, std::min<int32_t>(L, lr.c_end - prefix_trim));
        }
    }
}

// Extract deduplicated canonical 64-bit HPC minimizer hashes (k <= 31) using a
// monotone deque (O(n) time, zero unordered containers). Returns HPC length.
inline size_t extract_hpc_minimizers_sorted(
    const std::string& seq,
    int k,
    int w,
    std::vector<uint64_t>& out_keys,
    std::vector<std::pair<uint64_t, uint32_t>>* out_pos = nullptr
) {
    out_keys.clear();
    if (out_pos) out_pos->clear();
    if (k <= 0 || k > 31 || w <= 0 || seq.empty()) return 0;
    const uint64_t mask = (1ULL << (2 * k)) - 1ULL;
    const int shift = 2 * (k - 1);
    struct DqEntry { uint64_t h; size_t kidx; uint32_t raw_pos; };
    std::vector<DqEntry> dq;
    dq.reserve((size_t)w + 4);
    size_t dq_head = 0;

    uint64_t xf = 0, xr = 0;
    int run_l = 0;
    uint8_t prev = 255u;
    size_t hpc_len = 0;
    size_t kidx = 0;
    uint64_t last_emit = UINT64_MAX;
    size_t last_pos = SIZE_MAX;
    const size_t seq_n = seq.size();

    for (size_t raw_i = 0; raw_i < seq_n; ++raw_i) {
        const char ch = seq[raw_i];
        uint8_t b = 255u;
        switch (ch) {
            case 'A': case 'a': b = 0u; break;
            case 'C': case 'c': b = 1u; break;
            case 'G': case 'g': b = 2u; break;
            case 'T': case 't': b = 3u; break;
            default: b = 255u; break;
        }
        if (b == 255u) {
            prev = 255u; run_l = 0; xf = 0; xr = 0;
            continue;
        }
        if (b == prev) continue;
        prev = b;
        ++hpc_len;
        xf = ((xf << 2) | b) & mask;
        xr = (xr >> 2) | ((uint64_t)(3u - b) << shift);
        if (++run_l < k) continue;
        const uint64_t h = carina::splitmix64(std::min(xf, xr));
        while (dq.size() > dq_head && dq.back().h >= h) dq.pop_back();
        dq.push_back({h, kidx, (uint32_t)raw_i});
        while (dq.size() > dq_head && dq[dq_head].kidx + (size_t)w <= kidx) ++dq_head;
        if (kidx + 1 >= (size_t)w) {
            const auto& m = dq[dq_head];
            if (m.kidx != last_pos || m.h != last_emit) {
                out_keys.push_back(m.h);
                if (out_pos) out_pos->push_back({m.h, m.raw_pos});
                last_pos = m.kidx;
                last_emit = m.h;
            }
        }
        if (dq_head > 256 && dq_head * 2 >= dq.size()) {
            dq.erase(dq.begin(), dq.begin() + (ptrdiff_t)dq_head);
            dq_head = 0;
        }
        ++kidx;
    }
    std::sort(out_keys.begin(), out_keys.end());
    out_keys.erase(std::unique(out_keys.begin(), out_keys.end()), out_keys.end());
    return hpc_len;
}

} // namespace carina::v10
