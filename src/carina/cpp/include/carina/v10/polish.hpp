#pragma once

#include "carina/v10/types.hpp"
#include "carina/v10/read_placements.hpp"
#include "carina/v10/hpc_seed.hpp"
#include "carina/v10/hap_ec.hpp"
#include "carina/v10/polish_ranges.hpp"
#include "carina/v10/read_consensus.hpp"
#include "carina/v10/shown_versions.hpp"
#include "carina/v10/read_support.hpp"
#include "carina/v10/run_length.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <climits>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <array>
#include <atomic>
#include <fcntl.h>
#include <iostream>
#include <mutex>
#include <unistd.h>
#include <string>
#include <utility>
#include <vector>

namespace carina::v10 {

// =============================================================================
// From the sequence that the graph spells to the one that the reads show, in three steps:
// - Every read votes once, for its bases, run lengths, insertions and losses at every place where it may be from, as much as it is
//   likely to be from there (read_placements.hpp). Where the graph has put a read, there it is looked for in any case.
// - Of the versions that reads show at a place the likeliest one is taken (shown_versions.hpp).
// - Where no other read confirms the sequence, the contig takes over the likeliest read (read_consensus.hpp).
// Ends that no second read confirms are trimmed. The sweeps over the votes are disjoint and do not depend on their order.
// =============================================================================
namespace detail {

struct ReadLayoutAnchor {
    uint32_t cid = 0;
    int32_t c_beg = 0;
    int32_t c_end = 0;
    uint8_t rc = 0;
    uint8_t _pad[3] = {0, 0, 0};
};

// Short seeds that a read shares with the part of a contig where the graph has put it, for want of others.
static inline void collect_local_window_anchors(
    const std::string& c_bases,
    int64_t win_beg,
    int64_t win_end,
    const std::string& r_bases,
    std::vector<std::pair<int32_t, int32_t>>& out_anc
) {
    out_anc.clear();
    constexpr int kLocK = 19; // exact local seed length (38 bits)
    const int64_t Lc = (int64_t)c_bases.size();
    const int Lr = (int)r_bases.size();
    const int wb = (int)std::max<int64_t>(0, std::min<int64_t>(win_beg, Lc));
    const int we = (int)std::max<int64_t>(wb, std::min<int64_t>(win_end, Lc));
    if (we - wb < kLocK || Lr < kLocK) return;

    const uint64_t mask = (1ULL << (2 * kLocK)) - 1ULL;
    constexpr int kStep = 7; // sparse local sampling stride inside anchored window
    std::vector<std::pair<uint64_t, int32_t>> c_km;
    c_km.reserve((size_t)((we - wb) / kStep + 8));
    uint64_t kf = 0;
    for (int i = wb; i < we; ++i) {
        kf = ((kf << 2) | (uint64_t)(carina::base2code(c_bases[(size_t)i]) & 3u)) & mask;
        if (i - wb >= kLocK - 1 && ((i - wb) % kStep) == 0) {
            c_km.emplace_back(kf, i - kLocK + 1);
        }
    }
    std::sort(c_km.begin(), c_km.end());

    kf = 0;
    for (int i = 0; i < Lr; ++i) {
        kf = ((kf << 2) | (uint64_t)(carina::base2code(r_bases[(size_t)i]) & 3u)) & mask;
        if (i < kLocK - 1) continue;
        auto it = std::lower_bound(c_km.begin(), c_km.end(), kf,
            [](const std::pair<uint64_t, int32_t>& p, uint64_t key) { return p.first < key; });
        int hits = 0;
        while (it != c_km.end() && it->first == kf && hits < 4) {
            out_anc.emplace_back(it->second, i - kLocK + 1);
            ++it;
            ++hits;
        }
        if (hits >= 4) out_anc.resize(out_anc.size() - (size_t)hits);
    }
}

// Votes of a genome too large for memory, on disk by stretches of the contigs.
constexpr size_t kPolShards = 32;
struct PolRecHdr { uint64_t tile; uint32_t n_spans, n_excs, n_ins_obs, n_ins_tok; };
struct PolSpillShards {
    std::array<std::mutex, kPolShards> mu;
    std::array<int, kPolShards> fds;
    std::array<std::string, kPolShards> paths;
    std::array<uint64_t, kPolShards> bytes_written{}, bytes_advised{};
    std::atomic<bool> io_err{false};
    bool active = false;
    PolSpillShards() { fds.fill(-1); }
    ~PolSpillShards() { close_all(); }
    PolSpillShards(const PolSpillShards&) = delete;
    PolSpillShards& operator=(const PolSpillShards&) = delete;
    void init(const std::string& dir, bool enable) {
        close_all();
        if (!enable || dir.empty()) return;
        for (size_t b = 0; b < kPolShards; ++b) {
            std::string p = dir + "/polvt_" + std::to_string(b) + "_" + std::to_string((long)::getpid()) + ".tmp";
            int fd = ::open(p.c_str(), O_RDWR | O_CREAT | O_TRUNC, 0600);
            if (fd < 0) { close_all(); return; }
            fds[b] = fd;
            paths[b] = std::move(p);
        }
        active = true;
    }
    static void put(std::vector<uint8_t>& out, size_t tile, const RangeVotes& rv) {
        const PolRecHdr hdr{(uint64_t)tile, (uint32_t)rv.spans.size(), (uint32_t)rv.exceptions.size(),
                            (uint32_t)rv.insertions.obs.size(), (uint32_t)rv.insertions.bases.size()};
        auto add_b = [&](const void* p, size_t len) {
            if (!len) return;
            const size_t old = out.size(); out.resize(old + len); std::memcpy(out.data() + old, p, len);
        };
        add_b(&hdr, sizeof(hdr));
        add_b(rv.spans.data(), rv.spans.size() * sizeof(RangeVotes::Span));
        add_b(rv.exceptions.data(), rv.exceptions.size() * sizeof(RangeVotes::Exception));
        add_b(rv.insertions.obs.data(), rv.insertions.obs.size() * sizeof(InsObs));
        add_b(rv.insertions.bases.data(), rv.insertions.bases.size() * sizeof(uint8_t));
        add_b(rv.insertions.runs.data(), rv.insertions.runs.size() * sizeof(uint16_t));
    }
    void append(size_t b, const std::vector<uint8_t>& buf) {
        if (buf.empty() || !active || fds[b] < 0) return;
        std::lock_guard<std::mutex> lk(mu[b]);
        const uint8_t* p = buf.data();
        size_t rem = buf.size();
        while (rem > 0) {
            ssize_t w = ::write(fds[b], p, rem);
            if (w <= 0) { if (w < 0 && errno == EINTR) continue; io_err.store(true, std::memory_order_relaxed); return; }
            p += w; rem -= (size_t)w;
        }
        bytes_written[b] += buf.size();
#if defined(__linux__)
        if (bytes_written[b] - bytes_advised[b] >= (16ULL << 20)) {
            (void)::posix_fadvise(fds[b], (off_t)bytes_advised[b], (off_t)(bytes_written[b] - bytes_advised[b]), POSIX_FADV_DONTNEED);
            bytes_advised[b] = bytes_written[b];
        }
#endif
    }
    bool load_window(size_t b_lo, size_t b_hi, VoteMap& dst, bool drop_cache) {
        VoteMap().swap(dst);
        std::vector<uint8_t> raw;
        RangeVotes tmp;
        for (size_t b = b_lo; b < b_hi; ++b) {
            const uint64_t sz = bytes_written[b];
            if (sz == 0) continue;
            if (fds[b] < 0) return false;
            raw.resize((size_t)sz);
            uint64_t off = 0;
            while (off < sz) {
                ssize_t r = ::pread(fds[b], raw.data() + off, (size_t)(sz - off), (off_t)off);
                if (r <= 0) { if (r < 0 && errno == EINTR) continue; return false; }
                off += (uint64_t)r;
            }
#if defined(__linux__)
            if (drop_cache) (void)::posix_fadvise(fds[b], 0, 0, POSIX_FADV_DONTNEED);
#endif
            const uint8_t* ptr = raw.data();
            const uint8_t* end = ptr + raw.size();
            while (ptr < end) {
                PolRecHdr hdr;
                std::memcpy(&hdr, ptr, sizeof(hdr)); ptr += sizeof(hdr);
                tmp.spans.resize(hdr.n_spans);
                if (hdr.n_spans) { std::memcpy(tmp.spans.data(), ptr, hdr.n_spans * sizeof(RangeVotes::Span)); ptr += hdr.n_spans * sizeof(RangeVotes::Span); }
                tmp.exceptions.resize(hdr.n_excs);
                if (hdr.n_excs) { std::memcpy(tmp.exceptions.data(), ptr, hdr.n_excs * sizeof(RangeVotes::Exception)); ptr += hdr.n_excs * sizeof(RangeVotes::Exception); }
                tmp.insertions.obs.resize(hdr.n_ins_obs);
                if (hdr.n_ins_obs) { std::memcpy(tmp.insertions.obs.data(), ptr, hdr.n_ins_obs * sizeof(InsObs)); ptr += hdr.n_ins_obs * sizeof(InsObs); }
                tmp.insertions.bases.resize(hdr.n_ins_tok);
                if (hdr.n_ins_tok) { std::memcpy(tmp.insertions.bases.data(), ptr, hdr.n_ins_tok * sizeof(uint8_t)); ptr += hdr.n_ins_tok * sizeof(uint8_t); }
                tmp.insertions.runs.resize(hdr.n_ins_tok);
                if (hdr.n_ins_tok) { std::memcpy(tmp.insertions.runs.data(), ptr, hdr.n_ins_tok * sizeof(uint16_t)); ptr += hdr.n_ins_tok * sizeof(uint16_t); }
                auto& d = dst[(size_t)hdr.tile];
                d.spans.insert(d.spans.end(), tmp.spans.begin(), tmp.spans.end());
                d.exceptions.insert(d.exceptions.end(), tmp.exceptions.begin(), tmp.exceptions.end());
                const uint32_t tok_base = (uint32_t)d.insertions.bases.size();
                for (auto o : tmp.insertions.obs) { o.tok_off += tok_base; d.insertions.obs.push_back(o); }
                d.insertions.bases.insert(d.insertions.bases.end(), tmp.insertions.bases.begin(), tmp.insertions.bases.end());
                d.insertions.runs.insert(d.insertions.runs.end(), tmp.insertions.runs.begin(), tmp.insertions.runs.end());
            }
        }
        return true;
    }
    void close_all() noexcept {
        for (size_t b = 0; b < kPolShards; ++b) {
            if (fds[b] >= 0) { ::close(fds[b]); fds[b] = -1; }
            if (!paths[b].empty()) { ::unlink(paths[b].c_str()); paths[b].clear(); }
        }
        active = false;
    }
};

} // namespace detail

// `max_group_rle`: so many runs of contigs are put together at a time, which bounds the memory but changes nothing.
static inline uint64_t polish_contigs(
    std::vector<ContigRecord>& contigs,
    const carina_ext::PackedReadStore& raw_store,
    int n_threads,
    double emp_eps_hpc = 0.002,
    const std::vector<uint8_t>* contig_hap = nullptr,
    const std::vector<ContigLayout>* layouts = nullptr,
    const OvlGraph* ovl = nullptr,
    uint64_t max_group_rle = 0ULL,
    std::vector<uint8_t>* contig_flipped = nullptr,
    const ReadKind& short_reads = {},
    const std::string& tmp_dir = ""
) {
    using namespace detail;
    (void)n_threads;
    if (contig_flipped) contig_flipped->assign(contigs.size(), 0u);
    if (contigs.empty() || raw_store.empty()) return 0ULL;
    const auto t_all0 = std::chrono::steady_clock::now();
    const int C = (int)contigs.size();
    // Rotate circular contigs by half their RLE length at an exact RLE-run boundary so the canonical
    // pos-0/L seam sits in the interior across both polishing stages without splitting a homopolymer.
    std::vector<int32_t> circ_rle_len((size_t)C, 0);
    std::vector<int32_t> circ_rle_half((size_t)C, 0);
    for (int cid = 0; cid < C; ++cid) {
        auto& c = contigs[(size_t)cid];
        if (!c.is_circular || c.seq.size() < 2) continue;
        size_t rlen_c = 0;
        char prev = 0;
        for (char ch : c.seq) {
            if (ch != prev) { ++rlen_c; prev = ch; }
        }
        if (rlen_c < 2) continue;
        const size_t rhalf = rlen_c / 2;
        size_t bp_half = 0, r_idx = 0;
        prev = 0;
        for (size_t i = 0; i < c.seq.size(); ++i) {
            if (c.seq[i] != prev) {
                if (r_idx == rhalf) { bp_half = i; break; }
                ++r_idx;
                prev = c.seq[i];
            }
        }
        if (bp_half > 0 && bp_half < c.seq.size()) {
            const bool seam_merge = (c.seq.front() == c.seq.back());
            c.seq = c.seq.substr(bp_half) + c.seq.substr(0, bp_half);
            circ_rle_len[(size_t)cid] = (int32_t)(seam_merge ? (rlen_c - 1) : rlen_c);
            circ_rle_half[(size_t)cid] = (int32_t)rhalf;
        }
    }
    const uint32_t N = (uint32_t)raw_store.size();
    const int nt = std::max(1, n_threads);

    // Where the graph has put every read: those that make up a contig, and those that lie within them.
    std::vector<size_t> anc_off;
    std::vector<ReadLayoutAnchor> anc_list;
    const bool has_layouts = (layouts != nullptr && (int)layouts->size() == C);
    if (has_layouts) {
        std::vector<std::pair<uint32_t, ReadLayoutAnchor>> raw_anc;
        for (int cid = 0; cid < C; ++cid) {
            const int32_t r_len = circ_rle_len[(size_t)cid];
            const int32_t r_half = circ_rle_half[(size_t)cid];
            for (const auto& lr : (*layouts)[(size_t)cid].reads) {
                if (lr.rid < N) {
                    int32_t cb = lr.c_beg, ce = lr.c_end;
                    if (r_len > 0) {
                        const int32_t span = std::max<int32_t>(1, ce - cb);
                        cb = (cb - r_half) % r_len;
                        if (cb < 0) cb += r_len;
                        ce = cb + span;
                    }
                    raw_anc.push_back({lr.rid, {(uint32_t)cid, cb, ce, (uint8_t)(lr.rc & 1u), {0, 0, 0}}});
                }
            }
        }
        // Build base backbone lookup for transitive propagation of contained reads.
        std::sort(raw_anc.begin(), raw_anc.end(), [](const auto& a, const auto& b) {
            if (a.first != b.first) return a.first < b.first;
            if (a.second.cid != b.second.cid) return a.second.cid < b.second.cid;
            if (a.second.c_beg != b.second.c_beg) return a.second.c_beg < b.second.c_beg;
            return a.second.rc < b.second.rc;
        });
        if (ovl != nullptr && ovl->cont_parent.size() == N && !raw_anc.empty()) {
            const size_t base_sz = raw_anc.size();
            std::vector<uint32_t> bb_off((size_t)N + 1, 0u);
            for (size_t i = 0; i < base_sz; ++i) bb_off[raw_anc[i].first + 1u]++;
            for (uint32_t u = 0; u < N; ++u) bb_off[u + 1u] += bb_off[u];
            std::vector<std::pair<uint32_t, ReadLayoutAnchor>> extra;
            for (uint32_t u = 0; u < N; ++u) {
                if (bb_off[u + 1u] > bb_off[u]) continue;
                uint32_t cur = u;
                int64_t off_beg = 0;
                int64_t off_end = (int64_t)raw_store.meta[u].rle_len;
                uint8_t acc_rc = 0u;
                for (int dep = 0; dep < 4; ++dep) {
                    const auto& cp = ovl->cont_parent[cur];
                    if (cp.parent >= N || cp.parent == cur || cp.parent == u) break;
                    const int64_t par_len = (int64_t)raw_store.meta[cp.parent].rle_len;
                    // [off_beg, off_end) is in cur's forward RLE coordinates, so projection into
                    // cp.parent depends strictly on the current step's cp.rc (not cumulative acc_rc).
                    int64_t nb = 0, ne = 0;
                    if ((cp.rc & 1u) == 0u) {
                        nb = (int64_t)cp.p_beg + off_beg;
                        ne = (int64_t)cp.p_beg + off_end;
                    } else {
                        nb = (int64_t)cp.p_end - off_end;
                        ne = (int64_t)cp.p_end - off_beg;
                    }
                    if (nb > ne) std::swap(nb, ne);
                    off_beg = std::max<int64_t>(0, std::min<int64_t>(nb, par_len));
                    off_end = std::max<int64_t>(off_beg, std::min<int64_t>(ne, par_len));
                    acc_rc ^= (cp.rc & 1u);
                    cur = cp.parent;
                    if (bb_off[cur + 1u] > bb_off[cur]) {
                        for (uint32_t k = bb_off[cur]; k < bb_off[cur + 1u]; ++k) {
                            const auto& pa = raw_anc[k].second;
                            const int64_t cb64 = pa.rc ? ((int64_t)pa.c_end - off_end) : ((int64_t)pa.c_beg + off_beg);
                            const int64_t ce64 = pa.rc ? ((int64_t)pa.c_end - off_beg) : ((int64_t)pa.c_beg + off_end);
                            const int32_t cb = (int32_t)std::max<int64_t>(0, std::min<int64_t>(cb64, (int64_t)INT32_MAX));
                            const int32_t ce = (int32_t)std::max<int64_t>(cb, std::min<int64_t>(ce64, (int64_t)INT32_MAX));
                            extra.push_back({u, {pa.cid, cb, ce, (uint8_t)(pa.rc ^ acc_rc), {0, 0, 0}}});
                        }
                        break;
                    }
                }
            }
            raw_anc.insert(raw_anc.end(), extra.begin(), extra.end());
            std::sort(raw_anc.begin(), raw_anc.end(), [](const auto& a, const auto& b) {
                if (a.first != b.first) return a.first < b.first;
                if (a.second.cid != b.second.cid) return a.second.cid < b.second.cid;
                if (a.second.c_beg != b.second.c_beg) return a.second.c_beg < b.second.c_beg;
                return a.second.rc < b.second.rc;
            });
        }
        anc_off.assign((size_t)N + 1, 0);
        anc_list.reserve(raw_anc.size());
        for (const auto& [rid, ra] : raw_anc) {
            anc_off[(size_t)rid + 1]++;
            anc_list.push_back(ra);
        }
        for (uint32_t u = 0; u < N; ++u) anc_off[(size_t)u + 1] += anc_off[u];
    }

    std::vector<carina::RLESeq> c_rle((size_t)C);
    uint64_t tot_c_rle = 0;
    #pragma omp parallel for num_threads(n_threads) reduction(+:tot_c_rle) schedule(dynamic, 4)
    for (int cid = 0; cid < C; ++cid) {
        c_rle[(size_t)cid] = carina::rle_encode(contigs[(size_t)cid].seq);
        tot_c_rle += c_rle[(size_t)cid].bases.size();
    }
    if (tot_c_rle == 0ULL) return 0ULL;
    std::vector<size_t> tile_base((size_t)C + 1, 0);
    for (int cid = 0; cid < C; ++cid) tile_base[(size_t)cid + 1] = tile_base[(size_t)cid] + (c_rle[(size_t)cid].bases.size() + kVoteTile - 1) / kVoteTile;
    const size_t n_tiles = tile_base.back();
    constexpr uint32_t kWUnit = 16u;                   // a vote in fixed point
    constexpr uint32_t kMaxInsRle = 128u;              // max inserted RLE token length
    constexpr uint32_t kEnough = kConsensus * kWUnit;  // so many reads at least must show a change
    constexpr uint8_t kConfirmed = 2u;                 // a read, and another one that confirms it: so many must show the end of a contig

    const HpcSeedParams sp = calibrate_hpc_seed(tot_c_rle * 20ULL, emp_eps_hpc, 51, WordChance(), tot_c_rle);
    uint64_t n_keys = 0;
    const bool spill_pol = (!tmp_dir.empty() && raw_store.total_raw_bases >= (32ULL << 30) && n_tiles >= 512u);
    auto pol_shard_of = [&](size_t tile) noexcept -> size_t {
        return tile * kPolShards / std::max<size_t>(1, n_tiles);
    };
    PolSpillShards pol_spill;
    pol_spill.init(tmp_dir, spill_pol);
    const bool use_pol_spill = pol_spill.active;
    auto flush_vote_map = [&](VoteMap& vm, std::array<std::vector<uint8_t>, kPolShards>& bufs) {
        if (vm.empty()) return;
        for (const auto& [tile, rv] : vm) {
            const size_t b = pol_shard_of(tile);
            auto& out = bufs[b];
            PolSpillShards::put(out, tile, rv);
            if (out.size() >= (256ULL << 10)) { pol_spill.append(b, out); out.clear(); }
        }
        vm.clear();
    };
    std::vector<VoteMap> streams(use_pol_spill ? 1u : (size_t)nt);
    {
        HpcIndex cidx;
        cidx.build_from_contigs(c_rle, sp.K, sp.W, n_threads);
        n_keys = cidx.total_kept_keys;
        raw_store.release_page_cache();
        const carina_ext::ReadWindows pages(raw_store, 64);
        const double aln_tol = emp_eps_hpc * 4.0 + 0.025;
        #pragma omp parallel num_threads(n_threads)
        {
            const int tid = omp_get_thread_num();
            VoteMap tl_vm;
            std::array<std::vector<uint8_t>, kPolShards> pol_bufs;
            size_t local_batches = 0;
            carina::RLESeq R_fwd, R_rc;
            std::vector<HpcMin> mins;
            HitAxes chits;
            struct CCand {
                uint64_t score_w;
                int nh;
                uint32_t cid;
                uint8_t rc;
                uint8_t is_layout;
                size_t beg, end;
            };
            std::vector<CCand> ccands;
            std::vector<std::pair<int32_t, int32_t>> anc;
            carina_ext::AlnScratch sc;
            carina_ext::PolGotohScratch gs;
            std::vector<ReadPlacement> from_there;
            PlacementOdds from;
            std::vector<std::pair<int32_t, uint8_t>> weights; // of the read's tokens from here on, on the aligned strand

            #pragma omp for schedule(dynamic)
            for (size_t batch = 0; batch < pages.size(); ++batch) {
                for (uint32_t rid : pages[batch]) {
                if (raw_store.meta[rid].rle_len < 200u) continue;
                raw_store.decode_rle(rid, R_fwd);
                const int Lr = (int)R_fwd.bases.size();
                cidx.extract_minimizers(R_fwd.bases, mins);

                chits.clear();
                for (size_t mi = 0; mi < mins.size(); ++mi) {
                    if (mi + 12u < mins.size()) cidx.prefetch_span(mins[mi + 12u].hash);
                    const auto& m = mins[mi];
                    const auto* ke = cidx.find_span(m.key, m.hash);
                    if (!ke) continue;
                    for (uint32_t j = 0; j < ke->len; ++j) {
                        const uint64_t val = cidx.postings[(size_t)(ke->beg + j)];
                        const uint32_t cid = HpcIndex::unpack_rid(val);
                        const uint8_t rc = (m.ori != HpcIndex::unpack_ori(val)) ? 1u : 0u;
                        const int32_t cp = (int32_t)HpcIndex::unpack_pos(val);
                        const int32_t rp = rc ? (Lr - (int32_t)m.pos - sp.K) : (int32_t)m.pos;
                        chits.push_back(WeightedHit::make(cid, rc, cp, rp, ke->raw_occ));
                    }
                }
                chits.sort();

                ccands.clear();
                const uint32_t max_dg = (uint32_t)std::max(128, std::min(1000, (int)std::ceil(4.0 * emp_eps_hpc * (double)Lr) + 128));
                for (size_t gi = 0; gi < chits.size(); ) {
                    const uint32_t hcid = chits[gi].v();
                    const uint8_t hrc = chits[gi].rc();
                    CCand top2[2]{};
                    int n_top = 0;
                    while (gi < chits.size() && chits[gi].v() == hcid && chits[gi].rc() == hrc) {
                        const auto grp = chits.gather(gi, max_dg);
                        const size_t j = grp.end;
                        if (grp.count >= 3) {
                            CCand cc{grp.sum, (int)grp.count, hcid, hrc, 0u, gi, j};
                            auto better = [](const CCand& x, const CCand& y) noexcept {
                                return (x.score_w != y.score_w) ? (x.score_w > y.score_w) : (x.nh > y.nh);
                            };
                            if (n_top == 0) { top2[0] = cc; n_top = 1; }
                            else if (better(cc, top2[0])) { top2[1] = top2[0]; top2[0] = cc; n_top = 2; }
                            else if (n_top == 1 || better(cc, top2[1])) { top2[1] = cc; n_top = 2; }
                        }
                        gi = j;
                    }
                    for (int ti = 0; ti < n_top; ++ti) ccands.push_back(top2[ti]);
                }

                // Is one of them where the graph has put the read? If not, that place is looked at as well.
                const int64_t pad = (int64_t)std::max(2000, Lr / 4);
                for (size_t ak = has_layouts ? anc_off[rid] : 0; has_layouts && ak < anc_off[rid + 1u]; ++ak) {
                    const auto& la = anc_list[ak];
                    bool found = false;
                    for (auto& cc : ccands) {
                        if (cc.cid != la.cid || cc.rc != la.rc || cc.nh == 0) continue;
                        const auto at = chits.bounds(cc.beg, cc.end).first;
                        if (std::abs((int64_t)at.first - at.second - la.c_beg) > pad) continue;
                        cc.is_layout = 1u;
                        found = true;
                    }
                    if (!found) ccands.push_back({WeightedHit::kWeightScale, 0, la.cid, la.rc, 1u, ak, ak});
                }
                if (ccands.empty()) continue;

                std::sort(ccands.begin(), ccands.end(), [](const CCand& a, const CCand& b) {
                    if (a.is_layout != b.is_layout) return a.is_layout > b.is_layout;
                    if (a.score_w != b.score_w) return a.score_w > b.score_w;
                    if (a.nh != b.nh) return a.nh > b.nh;
                    if (a.cid != b.cid) return a.cid < b.cid;
                    if (a.rc != b.rc) return a.rc < b.rc;
                    return a.beg < b.beg;
                });

                const size_t top_k = std::min<size_t>(8, ccands.size());
                struct ScoredAln { int k; carina_ext::FastAln aln; };
                std::vector<ScoredAln> salns;
                salns.reserve(top_k);
                from_there.clear();
                bool rc_decoded = false;
                const uint8_t r_thap = raw_store.meta[rid].trio_hap;

                for (size_t k = 0; k < top_k; ++k) {
                    const auto& cc = ccands[k];
                    if (cc.rc && !rc_decoded) { raw_store.decode_rle_rc(rid, R_rc); rc_decoded = true; }
                    const auto& RR = cc.rc ? R_rc : R_fwd;
                    anc.clear();
                    int use_k = sp.K;
                    if (cc.nh > 0) {
                        chits.expand(cc.beg, cc.end, anc);
                    } else if (cc.is_layout) {
                        // In runs of the contig; on a rotated circle it may go beyond the end.
                        const auto& la = anc_list[cc.beg];
                        const int64_t Lc64 = (int64_t)c_rle[(size_t)cc.cid].bases.size();
                        const int64_t cb = std::max<int64_t>(0, std::min<int64_t>((int64_t)la.c_beg, Lc64));
                        const int64_t ce = std::max<int64_t>(cb, std::min<int64_t>((int64_t)la.c_end, Lc64));
                        const int64_t wb = std::max<int64_t>(0, cb - pad);
                        const int64_t we = std::min<int64_t>(Lc64, ce + pad);
                        collect_local_window_anchors(c_rle[(size_t)cc.cid].bases, wb, we, RR.bases, anc);
                        use_k = 19;
                    }
                    if (anc.size() < 2) continue;
                    carina_ext::FastAln aln;
                    if (!carina_ext::pol_align_rle_pair(c_rle[(size_t)cc.cid], RR, anc, use_k, 300, aln_tol, aln, sc, gs)) continue;

                    ReadPlacement there;
                    if (contig_hap && r_thap != 0u && cc.cid < contig_hap->size()) {
                        const uint8_t ch = (*contig_hap)[cc.cid];
                        if (ch == 1u || ch == 2u) there.prior = (ch == r_thap) ? 8.0 : -8.0;
                    }
                    there.add(c_rle[(size_t)cc.cid], 0, RR, cc.rc != 0u, aln);
                    from_there.push_back(std::move(there));
                    salns.push_back({(int)k, std::move(aln)});
                }
                if (salns.empty()) continue;
                from.judge(from_there, (double)tot_c_rle, emp_eps_hpc);

                for (size_t p = 0; p < salns.size(); ++p) {
                    const auto& sa = salns[p];
                    const auto& cc = ccands[(size_t)sa.k];
                    // Every stretch of the read counts as much as it is likely to be from here.
                    weights.clear();
                    for (size_t x = 0; x < from.stretches(); ++x) {
                        const size_t b = cc.rc ? from.stretches() - 1 - x : x;
                        const auto [beg, end] = from.stretch(b);
                        const auto wq = (uint8_t)std::llround((double)kWUnit / (1.0 + std::exp(-from.odds(b, p))));
                        if (weights.empty() || weights.back().second != wq) weights.push_back({cc.rc ? Lr - end : beg, wq});
                    }
                    for (size_t x = 0; x < weights.size(); ++x) {
                        const uint8_t wq = weights[x].second;
                        if (wq == 0 && contigs[cc.cid].is_circular) continue; // only the coverage of an end asks for it
                        route_votes(use_pol_spill ? tl_vm : streams[(size_t)tid], tile_base[cc.cid], c_rle[cc.cid], cc.rc ? R_rc : R_fwd,
                                    weights.size() == 1 ? sa.aln : part_of(sa.aln, x == 0 ? 0 : weights[x].first, x + 1 < weights.size() ? weights[x + 1].first : Lr), wq, kMaxInsRle);
                    }
                }
                }
                const auto w = pages[batch];
                if (w.begin() != w.end()) raw_store.release_reads(*w.begin(), *(w.end() - 1));
                if (use_pol_spill && ((++local_batches & 7u) == 0u)) flush_vote_map(tl_vm, pol_bufs);
            }
            if (use_pol_spill) {
                flush_vote_map(tl_vm, pol_bufs);
                for (size_t b = 0; b < kPolShards; ++b) if (!pol_bufs[b].empty()) { pol_spill.append(b, pol_bufs[b]); std::vector<uint8_t>().swap(pol_bufs[b]); }
            }
        }
        raw_store.release_page_cache();
    }
    std::vector<size_t>().swap(anc_off);
    std::vector<ReadLayoutAnchor>().swap(anc_list);
    carina::trim_heap();

    std::vector<VoteSweep> sweeps((size_t)nt);
    struct Tile { int cid; size_t start, stop; };
    auto sweep_tile = [&](size_t tile, VoteSweep& sweep, bool consume = false) {
        const int cid = (int)(std::upper_bound(tile_base.begin(), tile_base.end(), tile) - tile_base.begin()) - 1;
        const auto& CR = c_rle[(size_t)cid];
        const size_t start = (tile - tile_base[(size_t)cid]) * kVoteTile, stop = std::min(CR.bases.size(), start + kVoteTile);
        sweep.reset(stop - start, !contigs[(size_t)cid].is_circular);
        for (auto& stream : streams) {
            const auto it = stream.find(tile);
            if (it != stream.end()) {
                sweep.merge(it->second, CR, start);
                if (consume) RangeVotes{}.swap(it->second);
            }
        }
        sweep.sweep(CR, start);
        std::sort(sweep.long_runs.begin(), sweep.long_runs.end(), [](const LongRunObs& a, const LongRunObs& b) {
            if (a.pos_key != b.pos_key) return a.pos_key < b.pos_key;
            if (a.rl != b.rl) return a.rl < b.rl;
            return a.wq < b.wq;
        });
        return Tile{cid, start, stop};
    };
    // The run lengths that reads show in one column, sorted; `lr` walks along the list of long ones.
    auto observed_runs = [](const VoteSweep& sweep, size_t start, size_t p, size_t& lr, std::vector<RunObservation>& o) {
        o.clear();
        const auto& v = sweep.votes[p - start];
        for (int r = 0; r < 10; ++r) if (v.run[r] > 0u) o.push_back({r + 1, v.run[r]});
        if (v.run[10] == 0u) return;
        const auto& longer = sweep.long_runs;
        while (lr < longer.size() && longer[lr].pos_key < p) ++lr;
        for (; lr < longer.size() && longer[lr].pos_key == p; ++lr) {
            if (o.empty() || o.back().len != (int32_t)longer[lr].rl) o.push_back({(int32_t)longer[lr].rl, 0u});
            o.back().weight += longer[lr].wq;
        }
    };
    static_assert(kVoteTile == RunLengthModel::kBlock);
    if (use_pol_spill && pol_spill.io_err.load(std::memory_order_relaxed)) throw std::runtime_error("Failed writing polish vote spill shard");
    RunLengthModel run_lengths;
    auto rl_visit = [&](uint64_t block, const auto& wanted, const auto& visit) {
        auto& sweep = sweeps[(size_t)omp_get_thread_num()];
        const auto [cid, start, stop] = sweep_tile((size_t)block, sweep);
        const auto& CR = c_rle[(size_t)cid];
        size_t lr = 0;
        std::vector<RunObservation> o;
        for (size_t p = start; p < stop; ++p) {
            const uint64_t i = block * kVoteTile + (p - start);
            if (!wanted(i)) continue;
            observed_runs(sweep, start, p, lr, o);
            if (!o.empty()) visit(i, carina::base2code(CR.bases[p]), o, (int)CR.runs[p]);
        }
    };
    if (use_pol_spill) {
        run_lengths.learn_sharded(n_tiles, kPolShards, pol_shard_of, [&](size_t b0, size_t b1) {
            if (!pol_spill.load_window(b0, b1, streams[0], false)) throw std::runtime_error("Failed reading polish vote spill shard");
        }, rl_visit, n_threads);
        VoteMap().swap(streams[0]);
        carina::trim_heap();
    } else {
        run_lengths.learn(n_tiles, rl_visit, n_threads);
    }

    // One tile of a contig, as the votes have it.
    struct Piece {
        std::string bases;
        size_t last_run = 0;           // how many bases it has for its last run
        size_t before = SIZE_MAX;      // how many are left of the last run of the piece before, if another base comes within it
        size_t first_out = SIZE_MAX, last_out = 0; // the part that enough reads show
        uint64_t changed = 0;
    };
    uint64_t all_changed = 0, all_ins = 0, all_del = 0, all_sub = 0, all_hp = 0, all_trim = 0;
    const uint64_t group_cap = max_group_rle > 0ULL ? max_group_rle : 450000000ULL;
    for (int c_start = 0, c_end = 0; c_start < C; c_start = c_end) {
        for (uint64_t size = 0; c_end < C; ++c_end) {
            size += c_rle[(size_t)c_end].bases.size();
            if (c_end > c_start && size > group_cap) break;
        }
        const size_t first = tile_base[(size_t)c_start], last = tile_base[(size_t)c_end];
        std::vector<Piece> pieces(last - first);
        const size_t b_grp_lo = (use_pol_spill && first < last) ? pol_shard_of(first) : 0u;
        const size_t b_grp_hi = (use_pol_spill && first < last) ? (pol_shard_of(last - 1u) + 1u) : 1u;
        for (size_t b_cur = b_grp_lo; b_cur < b_grp_hi; b_cur += 2u) {
        const size_t b_end = std::min(b_grp_hi, b_cur + 2u);
        if (use_pol_spill && first < last) {
            if (!pol_spill.load_window(b_cur, b_end, streams[0], false)) throw std::runtime_error("Failed reading polish vote spill shard");
        }
        #pragma omp parallel for num_threads(n_threads) reduction(+:all_ins,all_del,all_sub,all_hp) schedule(dynamic)
        for (size_t tile = first; tile < last; ++tile) {
            if (use_pol_spill && (pol_shard_of(tile) < b_cur || pol_shard_of(tile) >= b_end)) continue;
            auto& sweep = sweeps[(size_t)omp_get_thread_num()];
            const auto [cid, start, stop] = sweep_tile(tile, sweep, true);
            const auto& CR = c_rle[(size_t)cid];
            const bool have_cov = !contigs[(size_t)cid].is_circular;
            const auto& votes = sweep.votes;
            const auto& raw_cov = sweep.raw_cov;
            auto& ins = sweep.ins.obs;
            auto& ins_b = sweep.ins.bases;
            auto& ins_r = sweep.ins.runs;
            std::sort(ins.begin(), ins.end(), [&](const InsObs& a, const InsObs& b) {
                if (a.pos_key != b.pos_key) return a.pos_key < b.pos_key;
                if (a.len != b.len) return a.len < b.len;
                if ((a.first > 0u) != (b.first > 0u)) return a.first == 0u;
                const int cmp = std::memcmp(ins_b.data() + a.tok_off, ins_b.data() + b.tok_off, a.len);
                if (cmp != 0) return cmp < 0;
                if (a.wq != b.wq) return a.wq < b.wq;
                for (uint16_t k = 0; k < a.len; ++k) if (ins_r[a.tok_off + k] != ins_r[b.tok_off + k]) return ins_r[a.tok_off + k] < ins_r[b.tok_off + k];
                return a.first < b.first;
            });
            auto& part = pieces[tile - first];
            auto& pol = part.bases;
            pol.reserve(stop - start);
            auto shown_at = [&](size_t from) { // enough reads show what has been written from there on
                if (part.first_out == SIZE_MAX) part.first_out = from;
                part.last_out = pol.size();
            };
            size_t ins_ptr = 0, lr_ptr = 0;
            std::vector<RunObservation> r_obs;
            std::vector<int32_t> edit_row;
            auto by_length = [](const RunObservation& x, const RunObservation& y) { return x.len < y.len; };
            auto same_al = [&](const InsObs& x, const InsObs& y) noexcept -> bool {
                return x.len == y.len && (x.first > 0u) == (y.first > 0u) && std::memcmp(ins_b.data() + x.tok_off, ins_b.data() + y.tok_off, x.len) == 0;
            };

            for (size_t p = start; p < stop; ++p) {
                const size_t pol_before = pol.size();
                const uint8_t rcv = have_cov ? raw_cov[(size_t)((p - start) >> kCovShift)] : 0u;
                const auto& v = votes[p - start];
                const uint8_t cur_b = carina::base2code(CR.bases[p]);
                const uint32_t btot = (uint32_t)v.base[0] + v.base[1] + v.base[2] + v.base[3], tot = btot + v.lost;

                while (ins_ptr < ins.size() && ins[ins_ptr].pos_key < p) ++ins_ptr;
                size_t ins_end = ins_ptr;
                while (ins_end < ins.size() && ins[ins_end].pos_key == p) ++ins_end;
                if (ins_end > ins_ptr && tot >= kEnough) {
                    // Of what the reads have here the version from which all of them differ least, if more than half of them
                    // have it, with errors or without. Copies of a short repeat, too: the one of median length.
                    struct Shown { size_t from, to; uint64_t weight; };
                    std::vector<Shown> shown;
                    for (size_t gb = ins_ptr, ge = gb; gb < ins_end; gb = ge) {
                        uint64_t weight = 0;
                        for (; ge < ins_end && same_al(ins[gb], ins[ge]); ++ge) weight += ins[ge].wq;
                        shown.push_back({gb, ge, weight});
                    }
                    auto version = [&](size_t i) { const auto& x = ins[shown[i].from]; return std::string_view(reinterpret_cast<const char*>(ins_b.data()) + x.tok_off, x.len); };
                    const size_t best = central_version(shown.size(), version, [&](size_t i) { return shown[i].weight; }, [&](std::string_view a, std::string_view b) { return edits(a, b, edit_row); });
                    const size_t best_gb = shown[best].from, best_ge = shown[best].to;
                    uint64_t with = 0;
                    for (size_t i = 0; i < shown.size(); ++i) if (i == best || edits(version(best), version(i), edit_row) < (int32_t)version(i).size()) with += shown[i].weight; // nearer to it than to nothing
                    if (with >= kEnough && with * 2u > tot) {
                        const uint16_t ilen = ins[best_gb].len;
                        const uint64_t ref_off = ins[best_gb].tok_off;
                        if (ins[best_gb].first > 0u) { // within the run before: that much of it comes first
                            r_obs.clear();
                            for (size_t q = best_gb; q < best_ge; ++q) r_obs.push_back({(int32_t)ins[q].first, ins[q].wq});
                            std::sort(r_obs.begin(), r_obs.end(), by_length);
                            const auto kept = (size_t)run_lengths.call(carina::base2code(CR.bases[p - 1]), r_obs, 0);
                            if (p == start) part.before = kept;
                            else if (part.last_run > kept) pol.resize(pol.size() - (part.last_run - kept));
                        }
                        for (uint16_t k = 0; k < ilen; ++k) {
                            r_obs.clear();
                            for (size_t q = best_gb; q < best_ge; ++q) r_obs.push_back({std::max<int32_t>(1, ins_r[ins[q].tok_off + k]), ins[q].wq});
                            std::sort(r_obs.begin(), r_obs.end(), by_length);
                            const int rl_k = run_lengths.call(ins_b[ref_off + k], r_obs, 0);
                            pol.append((size_t)rl_k, carina::code2base(ins_b[ref_off + k]));
                            part.changed += (uint64_t)rl_k;
                            all_ins += (uint64_t)rl_k;
                        }
                    }
                }
                ins_ptr = ins_end;

                if (v.lost >= kEnough && v.lost * 2u > tot) {
                    part.changed += CR.runs[p];
                    all_del += CR.runs[p];
                    part.last_run = 0;
                    if (rcv >= kConfirmed && pol.size() > pol_before) shown_at(pol_before);
                    continue;
                }

                uint8_t call_b = cur_b;
                if (btot >= 4u * kWUnit) {
                    uint8_t best_a = cur_b;
                    for (uint8_t a = 0; a < 4u; ++a) if (v.base[a] > v.base[best_a]) best_a = a;
                    const uint32_t best_c = v.base[best_a], cur_c = v.base[cur_b];
                    if (best_a != cur_b && best_c >= kEnough && best_c * 3u >= 2u * btot && cur_c * 4u <= btot) {
                        call_b = best_a;
                        ++part.changed;
                        ++all_sub;
                    }
                }

                uint16_t call_run = CR.runs[p];
                if (call_b == cur_b) {
                    observed_runs(sweep, start, p, lr_ptr, r_obs);
                    if (!r_obs.empty()) {
                        const int len = run_lengths.call(cur_b, r_obs, (int)call_run), by = std::abs(len - (int)call_run);
                        part.changed += (uint64_t)by;
                        all_hp += (uint64_t)by;
                        call_run = (uint16_t)len;
                    }
                }
                pol.append(call_run, carina::code2base(call_b));
                part.last_run = call_run;
                if (rcv >= kConfirmed) shown_at(pol_before);
            }
            if (sweep.ins.bases.capacity() > 65536u) { Insertions{}.obs.swap(sweep.ins.obs); std::vector<uint8_t>().swap(sweep.ins.bases); std::vector<uint16_t>().swap(sweep.ins.runs); }
        }
        carina::trim_heap();

        } // end 2-shard window loop
        if (use_pol_spill) {
            VoteMap().swap(streams[0]);
            carina::trim_heap();
        } else {
            #pragma omp parallel for num_threads(n_threads) schedule(static)
            for (int t = 0; t < nt; ++t) for (size_t tile = first; tile < last; ++tile) streams[(size_t)t].erase(tile);
        }
        #pragma omp parallel for num_threads(n_threads) reduction(+:all_changed,all_trim) schedule(dynamic)
        for (int cid = c_start; cid < c_end; ++cid) {
            auto& contig = contigs[(size_t)cid];
            uint64_t changed = 0;
            size_t size = 0, first_out = SIZE_MAX, last_out = 0;
            for (size_t t = tile_base[(size_t)cid]; t < tile_base[(size_t)cid + 1]; ++t) {
                const auto& part = pieces[t - first];
                if (t > tile_base[(size_t)cid] && part.before < pieces[t - 1 - first].last_run) {
                    auto& before = pieces[t - 1 - first];
                    const size_t gone = before.last_run - part.before;
                    before.bases.resize(before.bases.size() - gone);
                    size -= gone;
                }
                if (part.first_out != SIZE_MAX) {
                    if (first_out == SIZE_MAX) first_out = size + part.first_out;
                    last_out = size + part.last_out;
                }
                size += part.bases.size();
                changed += part.changed;
            }
            size_t from = 0;
            if (!contig.is_circular && first_out < last_out && last_out - first_out >= 250) {
                all_trim += (uint64_t)(size - (last_out - first_out));
                from = first_out;
                size = last_out - first_out;
            }
            if (size == 0 || (changed == 0ULL && size == contig.seq.size())) continue;
            all_changed += changed;
            std::string().swap(contig.seq);
            contig.seq.reserve(size);
            size_t pos = 0;
            for (size_t t = tile_base[(size_t)cid]; t < tile_base[(size_t)cid + 1]; ++t) {
                const auto& bases = pieces[t - first].bases;
                const size_t lo = std::max(pos, from), hi = std::min(pos + bases.size(), from + size);
                if (lo < hi) contig.seq.append(bases, lo - pos, hi - lo);
                pos += bases.size();
            }
            if (contig.is_circular) continue;
            std::string rc = carina::revcomp(contig.seq);
            if (rc < contig.seq) {
                contig.seq.swap(rc);
                if (contig_flipped) (*contig_flipped)[(size_t)cid] ^= 1u;
            }
        }
    }
    std::cerr << "[CARINA-EXT-POL] Votes in " << std::fixed << std::setprecision(2) << std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all0).count()
              << "s (K=" << sp.K << " W=" << sp.W << " keys=" << n_keys << ")\n";
    pol_spill.close_all();
    std::vector<VoteMap>().swap(streams);
    std::vector<VoteSweep>().swap(sweeps);
    std::vector<carina::RLESeq>().swap(c_rle);
    carina::trim_heap();
    std::vector<size_t>().swap(anc_off);
    std::vector<ReadLayoutAnchor>().swap(anc_list);

    uint64_t assembled_bp = 0;
    for (const auto& c : contigs) assembled_bp += c.seq.size();
    std::vector<ReadKind> kinds{{&raw_store, emp_eps_hpc, false}};
    if (short_reads.reads && !short_reads.reads->empty() &&
        short_reads.reads->total_raw_bases >= 2ULL * std::max<uint64_t>(1ULL, assembled_bp)) {
        kinds.push_back(short_reads);
    }
    settle_on_shown_versions(contigs, kinds, contig_hap, n_threads, contig_flipped, tmp_dir);
    std::vector<const carina_ext::PackedReadStore*> witnesses;
    for (const ReadKind& kind : kinds) witnesses.push_back(kind.reads);
    ReadSupport support = count_read_kmers(witnesses, assembled_bp, emp_eps_hpc, n_threads);
    uint64_t witnessed = 0;
    for (const auto* reads : witnesses) witnessed += reads->total_raw_bases;
    support.expect((double)witnessed / (double)std::max<uint64_t>(1ULL, assembled_bp), right_words(contigs, witnesses, n_threads));
    const int32_t anchored = settle_on_likeliest_reads(contigs, raw_store, contig_hap, support, emp_eps_hpc, n_threads, contig_flipped);
    all_trim += cut_unconfirmed_ends(contigs, support, anchored, n_threads, contig_flipped);

    const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all0).count();
    std::cerr << "[CARINA-EXT-POL] Chunked polish in " << std::fixed << std::setprecision(2)
              << dt << "s | bases_changed=" << all_changed
              << " (ins=" << all_ins << " del=" << all_del
              << " sub=" << all_sub << " hp=" << all_hp << ") | trim_bp=" << all_trim << "\n";
    for (size_t cid = 0; cid < contigs.size(); ++cid) {
        auto& c = contigs[cid];
        if (c.is_circular && !c.seq.empty()) {
            bool cflip = false;
            c.seq = carina::canonicalize_contig(c.seq, true, &cflip);
            if (cflip && contig_flipped) (*contig_flipped)[cid] ^= 1u;
        }
    }
    return all_changed;
}

} // namespace carina::v10
