#pragma once

#include "carina/v10/hap_ec.hpp"
#include "carina/v10/overlap_law.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fcntl.h>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <queue>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

namespace carina::v10 {

// Exact upper tail test P(Poisson(mu) >= k) < alpha for residual post-EC error screening.
// Smoothly yields exact 0-mismatch (k >= 1 rejected) on polished HiFi (mu << 0.05) while
// tolerating occasional random residual errors on noisy long reads (mu ~ 1).
static inline bool poisson_tail_below(int k, double mu, double alpha) noexcept {
    if (k <= 0) return false;
    if (mu <= 1e-12) return true;
    if (mu > 50.0) {
        // Normal approximation for large mu (prevents exp(-mu) underflow).
        const double z = ((double)k - 0.5 - mu) / std::sqrt(mu);
        return z > 2.0 && 0.5 * std::erfc(z * 0.7071067811865475) < alpha;
    }
    const double e_neg = std::exp(-mu);
    double term = e_neg;
    double cdf = term;
    for (int i = 1; i < k; ++i) {
        term *= mu / (double)i;
        cdf += term;
        if (1.0 - cdf < alpha) return true;
    }
    return (1.0 - cdf) < alpha;
}

// A seed of a read, how often it occurs in all reads, and whether every pair of this read with another one that holds the
// seed is seen: because the index kept all places of the seed, or because it kept this one, so that the others find it.
struct SeedPlaces {
    int32_t pos = 0;
    uint32_t places = 0;
    bool complete = true;
};
// The search finds a read by three seeds. The third rarest seed of a stretch therefore decides how completely the reads
// that hold the stretch are listed.
struct ThirdRarest {
    uint32_t low[3] = {UINT32_MAX, UINT32_MAX, UINT32_MAX};
    void add(uint32_t places) noexcept { for (uint32_t& l : low) if (places < l) std::swap(places, l); }
    bool known() const noexcept { return low[2] != UINT32_MAX; }
};

// Of a frequent seed the index keeps `kept` places only, so the read that continues this one may be missing from its
// list. Appends the overlaps of which it lists a share only: places kept over places of the third rarest seed inside.
static inline void listed_share(const std::vector<SeedPlaces>& seeds, int K, int read_len, uint32_t end, uint64_t kept, std::vector<ListedShare>& out) {
    const bool right = (end & 1u) == 0u;
    ThirdRarest rare;
    const size_t first = out.size();
    float from = 0.0f, share = 0.0f; // an overlap without three seeds is never found
    auto up_to = [&](int x) {
        if ((float)x > from && share < 1.0f) {
            if (out.size() > first && out.back().share == share && out.back().to == from) out.back().to = (float)x;
            else out.push_back({end, from, (float)x, share});
        }
        from = (float)x;
    };
    bool complete = true;
    for (size_t i = 0; i < seeds.size(); ++i) {
        const SeedPlaces& s = seeds[right ? seeds.size() - 1 - i : i];
        up_to(right ? read_len - s.pos : s.pos + K); // the shortest overlap that holds the seed
        rare.add(s.complete ? (uint32_t)std::min<uint64_t>(s.places, kept) : s.places);
        if (rare.known()) share = (float)std::min(1.0, (double)kept / (double)rare.low[2]);
        complete = complete && (!rare.known() || share == 1.0f);
    }
    up_to(read_len);
    if (complete) out.resize(first); // where all lists are complete nothing is missing but what no search could find
}

// How often the sequence shared by two reads occurs in all reads: the third rarest seed of `u` inside the overlap, seeds
// over a difference between the two reads left out. `diffs` is scratch space.
static inline float shared_places(const carina_ext::FastAln& a, const std::string& u, const std::string& v,
                                  const std::vector<SeedPlaces>& seeds, int K, std::vector<int32_t>& diffs) {
    diffs.clear();
    if (a.n_sub + a.n_indel > 0) {
        int32_t i = a.u_beg, j = a.v_beg;
        for (const uint32_t c : a.cigar) {
            const uint32_t op = c & 3u;
            const int32_t len = (int32_t)(c >> 2);
            if (op == 0u) {
                int32_t k = 0;
                while (k + 8 <= len) {
                    uint64_t xu, xv;
                    std::memcpy(&xu, u.data() + i + k, 8);
                    std::memcpy(&xv, v.data() + j + k, 8);
                    if (xu != xv) {
                        for (int b = 0; b < 8; ++b) if (u[(size_t)(i + k + b)] != v[(size_t)(j + k + b)]) diffs.push_back(i + k + b);
                    }
                    k += 8;
                }
                for (; k < len; ++k) if (u[(size_t)(i + k)] != v[(size_t)(j + k)]) diffs.push_back(i + k);
            } else {
                for (int32_t k = 0; k < (op == 1u ? 1 : len); ++k) diffs.push_back(i + k);
            }
            if (op != 1u) i += len;
            if (op != 2u) j += len;
        }
    }
    ThirdRarest rare;
    size_t d = 0;
    for (const SeedPlaces& s : seeds) {
        if (s.pos < a.u_beg || s.pos + K > a.u_end) continue;
        while (d < diffs.size() && diffs[d] < s.pos) ++d;
        if (d == diffs.size() || diffs[d] >= s.pos + K) rare.add(s.places);
    }
    return rare.known() ? (float)rare.low[2] : 0.0f;
}

// RAII lo-range-sharded spill buffer for OVL intermediate records.
// Keeps named spill files alive until close/release (safe on local disk, NFS, and object-store FUSE mounts)
// and unlinks every shard on release or destruction; falls back to in-RAM vectors for small graphs or empty tmp_dir.
namespace ovl_detail {
template <typename T, size_t S = 16>
struct ShardedSpill {
    std::array<std::mutex, S> mu;
    std::array<int, S> fds;
    std::array<std::string, S> paths;
    std::array<uint64_t, S> counts{};
    std::array<uint64_t, S> bytes_written{}, bytes_advised{};
    std::array<std::vector<T>, S> mem;
    std::atomic<bool> io_err{false};
    bool on_disk = false;

    ShardedSpill() { fds.fill(-1); }
    ~ShardedSpill() { close_all(); }
    ShardedSpill(const ShardedSpill&) = delete;
    ShardedSpill& operator=(const ShardedSpill&) = delete;

    void init(const std::string& tmp_dir, const char* tag, bool use_disk) {
        close_all();
        if (!use_disk || tmp_dir.empty()) return;
        for (size_t s = 0; s < S; ++s) {
            std::string p = tmp_dir + "/ovl_" + tag + "_" + std::to_string(s) + "_" + std::to_string((long)::getpid()) + ".tmp";
            int fd = ::open(p.c_str(), O_RDWR | O_CREAT | O_TRUNC, 0600);
            if (fd < 0) { close_all(); return; }
            fds[s] = fd;
            paths[s] = std::move(p);
        }
        on_disk = true;
    }

    void append(size_t s, const std::vector<T>& buf) {
        if (buf.empty()) return;
        std::lock_guard<std::mutex> lk(mu[s]);
        if (!on_disk) {
            mem[s].insert(mem[s].end(), buf.begin(), buf.end());
            counts[s] += (uint64_t)buf.size();
            return;
        }
        const char* p = reinterpret_cast<const char*>(buf.data());
        size_t rem = buf.size() * sizeof(T);
        while (rem > 0) {
            ssize_t w = ::write(fds[s], p, rem);
            if (w <= 0) {
                if (w < 0 && errno == EINTR) continue;
                io_err.store(true, std::memory_order_relaxed);
                return;
            }
            p += w;
            rem -= (size_t)w;
        }
        counts[s] += (uint64_t)buf.size();
        bytes_written[s] += buf.size() * sizeof(T);
#if defined(__linux__)
        if (bytes_written[s] - bytes_advised[s] >= (16ULL << 20)) {
            (void)::posix_fadvise(fds[s], (off_t)bytes_advised[s], (off_t)(bytes_written[s] - bytes_advised[s]), POSIX_FADV_DONTNEED);
            bytes_advised[s] = bytes_written[s];
        }
#endif
    }

    void read_and_release(size_t s, std::vector<T>& out) {
        out.clear();
        if (!on_disk) {
            out.swap(mem[s]);
            return;
        }
        const uint64_t n = counts[s];
        auto release_one = [&]() noexcept {
            if (fds[s] >= 0) { ::close(fds[s]); fds[s] = -1; }
            if (!paths[s].empty()) { ::unlink(paths[s].c_str()); paths[s].clear(); }
        };
        if (n == 0) {
            release_one();
            return;
        }
        if (fds[s] < 0) {
            io_err.store(true, std::memory_order_relaxed);
            release_one();
            throw std::runtime_error("OVL spill shard " + std::to_string(s) + " descriptor is closed");
        }
        out.resize((size_t)n);
        if (::lseek(fds[s], 0, SEEK_SET) < 0) {
            io_err.store(true, std::memory_order_relaxed);
            out.clear();
            release_one();
            throw std::runtime_error("Failed seeking OVL spill shard " + std::to_string(s));
        }
        char* p = reinterpret_cast<char*>(out.data());
        size_t rem = (size_t)n * sizeof(T);
        while (rem > 0) {
            ssize_t r = ::read(fds[s], p, rem);
            if (r <= 0) {
                if (r < 0 && errno == EINTR) continue;
                io_err.store(true, std::memory_order_relaxed);
                out.clear();
                release_one();
                throw std::runtime_error("Failed reading OVL spill shard " + std::to_string(s));
            }
            p += r;
            rem -= (size_t)r;
        }
#ifdef POSIX_FADV_DONTNEED
        ::posix_fadvise(fds[s], 0, 0, POSIX_FADV_DONTNEED);
#endif
        release_one();
    }

    uint64_t total_count() const noexcept {
        uint64_t tot = 0;
        for (size_t s = 0; s < S; ++s) tot += counts[s];
        return tot;
    }

    void close_all() noexcept {
        for (size_t s = 0; s < S; ++s) {
            if (fds[s] >= 0) { ::close(fds[s]); fds[s] = -1; }
            if (!paths[s].empty()) { ::unlink(paths[s].c_str()); paths[s].clear(); }
            std::vector<T>().swap(mem[s]);
        }
        on_disk = false;
    }
};
} // namespace ovl_detail

// =============================================================================
// Exact Post-EC Overlap Discovery & Non-Transitive Containment (OvlGraph)
// - K <= 51 occurrence-aware PSV-preserving HpcIndex.
// - Applies informative-site 0-mismatch check to ALL read pairs, separating
//   99.9%-identity paralogs, centromeric HOR copies and haplotypes. Reads are
//   compared by what they show; what parents tell counts for whole unitigs.
// - Divergence gate derived from Bonferroni over expected pairwise tests
//   (no hardcoded LLR constant).
// - Non-transitive containment rule (Heng Li's general rule
//   rescuing any contained read u bridging a non-contained dovetail w where
//   every container v of u has a repulsive conflict with w).
// - Records cont_parent[u] in forward-parent HPC coordinates for polishing.
// =============================================================================
static inline OvlGraph discover_overlaps(
    const carina_ext::PackedReadStore& store,
    const std::string& tmp_dir,
    int n_threads,
    double init_eps_hpc = 0.001,
    SiteLaw sites = SiteLaw(),
    LengthLaws lengths = LengthLaws(),
    const FirstReading& first = FirstReading() // what was read where the correction changed the reads
) {
    (void)n_threads;
    OvlGraph res;
    const uint32_t N = (uint32_t)store.size();
    res.n_reads = N;
    res.is_contained.assign(N, 0u);
    res.cont_parent.assign(N, ContAnchor{});
    res.k_loc.assign(N, 1u);
    res.hap_depth.assign(N, 1.0f);
    res.tot_depth.assign(N, 1.0f);
    res.compat_depth.assign(N, 1.0f);
    res.span_compat_depth.assign(N, 1.0f);
    res.med_kmer_occ.assign(N, 1.0f);
    if (N < 2u) return res;

    const auto t0 = std::chrono::steady_clock::now();

    // Canonical longest-first read rank (strict total order).
    std::vector<uint32_t> order(N), rank(N);
    std::iota(order.begin(), order.end(), 0u);
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        if (store.meta[a].rle_len != store.meta[b].rle_len) return store.meta[a].rle_len > store.meta[b].rle_len;
        if (!(store.meta[a].h == store.meta[b].h)) return store.meta[a].h < store.meta[b].h;
        return a < b;
    });
    for (uint32_t r = 0; r < N; ++r) rank[order[r]] = r;

    const HpcSeedParams sp = calibrate_hpc_seed(store.total_rle_bases, std::min(init_eps_hpc, 0.5), 51, word_chance(store));
    HpcIndex idx;
    if (!idx.build_from_reads(store, sp.K, sp.W, tmp_dir + "/ovl_idx", n_threads)) {
        std::cerr << "[ERROR] Failed building v10 Overlap HpcIndex\n";
        res.ok = false;
        return res;
    }
    const double t_idx = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const double emp_eps_post = estimate_emp_eps_hpc(store, idx, n_threads, init_eps_hpc * 0.5);
    res.emp_eps_post = emp_eps_post;
    res.idx_med_occ = (double)idx.med_occ;
    res.seed = (uint32_t)sp.K;
    std::vector<uint8_t> read_thinned = std::move(idx.read_thinned);

    constexpr double kResidAlpha = 0.05;    // residual-error tail threshold for exact 0-mismatch check
    constexpr int kProtTol = 60;            // protrusion tolerance (RLE tokens) for containment
    const double eps_pair_alt = std::max(1e-6, (2.0 * emp_eps_post) / 3.0);
    constexpr double kMatchLlr = 0.788;     // log(0.99 / 0.45) GC-skew-safe RLE match log-odds
    constexpr double kDiffLlr = 1.609;      // -log(0.20) mismatch/indel penalty
    const double w_match_ovl = kMatchLlr;
    const double w_diff_ovl = kDiffLlr;
    const double w_agree = nats_per_site(emp_eps_post);
    const double min_ovl_llr = std::log(std::max(10000.0, (double)store.total_rle_bases * 10.0));
    // Bonferroni divergence threshold over expected pairwise overlap comparisons.
    const double min_div_llr = std::log(std::max(1000.0, (double)N * (double)std::max<uint64_t>(4ULL, idx.med_occ)));

    const size_t cap_b[3] = {
        std::max<size_t>(48, std::min<size_t>(96, (size_t)(idx.med_occ * 2ULL))),
        std::max<size_t>(32, std::min<size_t>(64, (size_t)(idx.med_occ * 2ULL))),
        std::max<size_t>(32, std::min<size_t>(64, (size_t)(idx.med_occ * 2ULL)))
    };

    const int most_reads = (int)(cap_b[0] + cap_b[1] * 2 + cap_b[2] * 2) + 1; // that can lie over a place
    sites.widen(most_reads);
    lengths.widen(most_reads);

    std::cerr << "[CARINA-V10-OVL] idx " << std::fixed << std::setprecision(2) << t_idx
              << "s (K=" << sp.K << " W=" << sp.W << " S=" << (idx.sketch_mask + 1ULL)
              << " again=" << idx.seen_again << " from=" << idx.min_tier0 << " med=" << idx.med_occ << " keys=" << idx.total_kept_keys
              << " post=" << idx.total_kept_postings << " eps_post=" << std::scientific << std::setprecision(2)
              << emp_eps_post << std::fixed << " div_llr=" << std::setprecision(2) << min_div_llr << ")\n";

    // What an alignment says holds for its own offset, not for others at which the same two reads could overlap (one copy of a tandem
    // repeat further). Seen from either read it has the same offsets: those of its beginning and end, and all between.
    struct PairVote {
        uint32_t lo, hi;
        int32_t diag_lo, diag_hi; // where hi begins on lo, or its reverse complement, according to either end of the alignment
        float llr;
        uint8_t rc;
        uint8_t n_obs;
        uint8_t hard_rej; // kRejected, kAlong
    };
    // Reads that do not belong together, and, of these, the ones that run along each other over all that they would share: two versions
    // of one sequence, rather than two sequences with a repeat inside.
    constexpr uint8_t kRejected = 1, kAlong = 2;
    struct MergedVote {
        uint32_t lo, hi;
        int32_t diag_lo, diag_hi;
        float llr;
        uint8_t rc;
        uint8_t n_obs;
        uint8_t hard_rej;
    };
    struct ContCand {
        uint32_t u, v;
        int32_t p_beg, p_end; // forward-parent HPC coordinates
        int32_t canon_diag;
        uint8_t rc;
        float score;
    };

    const int nt = std::max(1, n_threads);
    // The same for reads u and v, of so many runs, of which v (turned: its reverse complement) begins at `one` and `other` on u.
    auto offsets = [](uint32_t u, uint32_t v, bool turned, int32_t length_u, int32_t length_v, int32_t one, int32_t other) {
        if (u > v) for (int32_t* d : {&one, &other}) *d = turned ? length_v - length_u + *d : -*d;
        return std::minmax({one, other});
    };
    (void)nt;
    constexpr size_t kOvlShards = 64;
    const uint32_t shard_span = (uint32_t)((N + kOvlShards - 1) / kOvlShards);
    auto shard_of = [&](uint32_t lo) noexcept -> size_t {
        return shard_span > 0 ? std::min<size_t>(kOvlShards - 1, (size_t)(lo / shard_span)) : 0u;
    };
    const bool use_ovl_spill = (!tmp_dir.empty() && N >= 65536u);
    ovl_detail::ShardedSpill<PairVote, kOvlShards> sp_vote;
    ovl_detail::ShardedSpill<ContCand, kOvlShards> sp_cont;
    ovl_detail::ShardedSpill<OvlEdge, kOvlShards> sp_dov;
    ovl_detail::ShardedSpill<ListedShare, 1> sp_listed;
    sp_vote.init(tmp_dir, "vote", use_ovl_spill);
    sp_cont.init(tmp_dir, "cont", use_ovl_spill);
    sp_dov.init(tmp_dir, "dov", use_ovl_spill);
    sp_listed.init(tmp_dir, "list", use_ovl_spill);
    // Per-oriented-end flag recording whether at least one queried minimizer inside the terminal
    // kEndScanWin RLE tokens has raw_occ <= 2 * idx.med_occ (preserves unique-anchor screening
    // in Step 3 dead-end rescue after idx is freed).
    std::vector<uint8_t> tip_unique((size_t)2u * N, 0u);
    const uint64_t idx_med_occ = idx.med_occ;
    const uint64_t idx_soft_keep = idx.soft_keep;
    const int seed_k = sp.K;
    const int k_dead = std::min(seed_k, 51);
    // Derived geometric dead-end short-overlap regime: spans below main (seed_k, sp.W) kConsensus-seed guarantee
    // down to the exact kConsensus non-overlapping k_dead-mer / Bonferroni min_ovl_llr floor.
    const int short_min_ovl = std::max((int)kConsensus * k_dead, (int)std::ceil(min_ovl_llr / std::max(0.1, w_match_ovl)));
    const int short_max_ovl = std::max(short_min_ovl + k_dead, seed_k + (int)kConsensus * (sp.W + seed_k));
    const int short_end_win = short_max_ovl + k_dead;

    std::vector<uint8_t> held(N, 0u), again(N, 0u); // is a read in another one? Must it be compared again?
    std::vector<uint32_t> v_rle_len(N);
    for (uint32_t r = 0; r < N; ++r) v_rle_len[r] = store.meta[r].rle_len;
    #pragma omp parallel num_threads(n_threads)
    {
        std::array<std::vector<PairVote>, kOvlShards> loc_vote;
        std::array<std::vector<ContCand>, kOvlShards> loc_cont;
        std::array<std::vector<OvlEdge>, kOvlShards> loc_dov;
        std::vector<ListedShare> loc_listed;
        std::vector<PairVote> u_votes;
        std::vector<ContCand> u_conts;
        std::vector<OvlEdge> u_dovs;
        constexpr size_t kFlushVote = 4096, kFlushCont = 2048, kFlushDov = 2048, kFlushList = 8192;
        auto push_vote = [&](const PairVote& pv) {
            const size_t s = shard_of(pv.lo);
            loc_vote[s].push_back(pv);
            if (loc_vote[s].size() >= kFlushVote) { sp_vote.append(s, loc_vote[s]); loc_vote[s].clear(); }
        };
        auto push_cont = [&](const ContCand& cc) {
            const size_t s = shard_of(std::min(cc.u, cc.v));
            loc_cont[s].push_back(cc);
            if (loc_cont[s].size() >= kFlushCont) { sp_cont.append(s, loc_cont[s]); loc_cont[s].clear(); }
        };
        auto push_dov = [&](const OvlEdge& oe) {
            const size_t s = shard_of(oe.u);
            loc_dov[s].push_back(oe);
            if (loc_dov[s].size() >= kFlushDov) { sp_dov.append(s, loc_dov[s]); loc_dov[s].clear(); }
        };
        carina::RLESeq RU;
        std::vector<HpcMin> mins;
        HitAxes hits;
        struct CandG {
            int64_t same;  // evidence that both reads are from the same place (SamePlace)
            double worth;  // these odds times the length of the stretch that they share, or, where one holds the other, of read v (ln)
            int cnt;
            int32_t est_ovl;
            int32_t at;    // where v begins on u
            size_t beg, end;
            uint32_t v;
            uint8_t rc;
            uint8_t bkt;
            uint8_t full_col;
        };
        std::vector<CandG> bkts[3], cgroups;
        SamePlace place;
        std::vector<std::pair<const HpcIndex::KeyEntry*, const HpcMin*>> listed;
        std::vector<uint32_t> occs;
        std::vector<SeedPlaces> seeds;
        std::vector<int32_t> diffs;
        std::vector<uint8_t> aln_bkt;
        std::vector<std::pair<int32_t, int32_t>> anc;
        AlnScratchV10 asc;
        std::vector<carina_ext::FastAln> alns;
        std::vector<carina::RLESeq> nb_rles;
        InfoSiteScratch isc;
        LengthPlaces differ;

        const double pair_err = emp_eps_post * 6.0 + 0.015;
        const double p0_div = std::min(0.5, 2.0 * emp_eps_post + 0.0005);
        double p1_div = 4.0 * p0_div + 0.002;
        if (p1_div > 0.5) p1_div = 0.5;
        const double p0_safe = std::max(1e-6, p0_div);
        const double log_p1_p0 = (p1_div > p0_safe) ? std::log(p1_div / p0_safe) : 0.0;
        const double log_q1_q0 = (p1_div > p0_safe) ? std::log((1.0 - p1_div) / (1.0 - p0_safe)) : 0.0;

        carina::RLESeq s1_rv;
        carina_ext::FastAln s1_aln;
        // Where reads are deep a read cannot be compared with all that overlap it, and those that stay in the graph are few among them.
        // So a read that lies in none of those it was compared with comes a second time, once it is known which others do not either.
        for (const bool second : {false, true}) {
        #pragma omp for schedule(dynamic, 16)
        for (uint32_t u = 0; u < N; ++u) {
            if (store.meta[u].rle_len < 250u || (second && !again[u])) continue;
            u_votes.clear(); u_conts.clear(); u_dovs.clear();
            bool all_compared = true;
            store.decode_rle(u, RU);
            RU.quality = store.quality(u, false, RU.quality_buf);
            const int Lu = (int)RU.bases.size();
            const uint32_t ru = rank[u];

            idx.extract_minimizers(RU.bases, mins);
            hits.clear();
            occs.clear();
            occs.reserve(mins.size());
            seeds.clear();
            listed.clear();
            for (size_t mi = 0; mi < mins.size(); ++mi) {
                if (mi + 12u < mins.size()) idx.prefetch_span(mins[mi + 12u].hash);
                if (const auto* ke = idx.find_span(mins[mi].key, mins[mi].hash)) listed.push_back({ke, &mins[mi]});
            }
            const uint32_t whole = longest_list(listed, idx.soft_keep);
            place.begin(sites, lengths.of[0], idx.seen_again, 0.5 * (double)idx.med_occ, sp.K, sp.K + sp.W);
            for (const auto& [ke, m] : listed) place.add((int32_t)m->pos, ke->len, ke->len <= whole);
            place.finish(Lu);
            for (size_t s = 0; s < listed.size(); ++s) {
                const auto* ke = listed[s].first;
                const HpcMin& m = *listed[s].second;
                occs.push_back(ke->raw_occ);
                const bool all = ke->len <= whole;
                bool complete = all;
                if (ke->raw_occ <= idx_med_occ * 2ULL) {
                    const int mp = (int)m.pos;
                    if (mp + seed_k >= Lu - short_end_win) tip_unique[(size_t)2u * u] = 1u;
                    if (mp <= short_end_win) tip_unique[(size_t)2u * u + 1u] = 1u;
                }
                const uint32_t lim_j = all ? ke->len : idx.longest(*ke);
                const float sw = place.weight(s);
                for (uint32_t j = 0; j < lim_j; ++j) {
                    if (j + 8u < lim_j) {
                        const uint32_t vp8 = HpcIndex::unpack_rid(idx.postings[(size_t)(ke->beg + j + 8u)]);
                        __builtin_prefetch(&v_rle_len[vp8]);
                    }
                    const uint64_t val = idx.postings[(size_t)(ke->beg + j)];
                    const uint32_t v = HpcIndex::unpack_rid(val);
                    if (v == u) { complete = true; continue; }
                    const uint8_t rc = (m.ori != HpcIndex::unpack_ori(val)) ? 1u : 0u;
                    int32_t vp = (int32_t)HpcIndex::unpack_pos(val);
                    if (rc) vp = (int32_t)v_rle_len[v] - vp - sp.K;
                    hits.push_back(WeightedHit::weighted(v, rc, (int32_t)m.pos, vp, sw));
                }
                seeds.push_back({(int32_t)m.pos, ke->raw_occ, complete});
            }
            if (!occs.empty()) {
                std::nth_element(occs.begin(), occs.begin() + (ptrdiff_t)(occs.size() / 2), occs.end());
                res.med_kmer_occ[u] = (float)occs[occs.size() / 2];
            }
            for (uint32_t end = 0; end < 2u && !second; ++end) {
                listed_share(seeds, sp.K, Lu, 2u * u + end, idx.soft_keep, loc_listed);
                if (loc_listed.size() >= kFlushList) { sp_listed.append(0, loc_listed); loc_listed.clear(); }
            }
            if (hits.empty()) continue;
            hits.sort();

            // 3-bucket geometric candidate selection (0=containment, 1=right-dov, 2=left-dov).
            // Error-scaled max_dg prevents tandem-repeat HOR copies from merging into one group,
            // and keeping at most the top 2 highest-weight diagonals per (v, rc) keeps bucket
            // slots dedicated to distinct neighbor reads inside tandem-repeat arrays.
            bkts[0].clear(); bkts[1].clear(); bkts[2].clear();
            const uint32_t max_dg = (uint32_t)std::max(128, std::min(1000, (int)std::ceil(4.0 * emp_eps_post * (double)Lu) + 128));
            for (size_t gi = 0; gi < hits.size(); ) {
                const uint32_t v = hits[gi].v();
                const uint8_t rc = hits[gi].rc();
                const int Lv = (int)store.meta[v].rle_len;
                CandG top2[2]{}, likeliest{};
                int n_top = 0;
                while (gi < hits.size() && hits[gi].v() == v && hits[gi].rc() == rc) {
                    const auto selection = hits.gather(gi, max_dg);
                    const size_t hj = selection.end;
                    const auto [from, to] = hits.over(gi, hj, Lu, Lv);
                    const int64_t sw = (int64_t)selection.sum + place.none(from > 0 ? from + sp.W : 0, to < Lu ? to - sp.W : Lu);
                    const int32_t min_up = selection.lo, max_up = selection.hi;
                    const int cnt = (int)selection.count;
                    if (cnt >= 3) {
                        const size_t stp = std::max<size_t>(1, selection.count / 9);
                        const int v_on_u_beg = hits.sampled_median(gi, selection.count, stp);
                        const int v_on_u_end = v_on_u_beg + Lv;
                        int b = 0;
                        if ((v_on_u_beg <= 120 && v_on_u_end >= Lu - 120) ||
                            (v_on_u_beg >= -120 && v_on_u_end <= Lu + 120)) b = 0;
                        else if (v_on_u_beg > 120 && v_on_u_end > Lu + 120) b = 1;
                        else if (v_on_u_beg < -120 && v_on_u_end < Lu - 120) b = 2;
                        else b = (v_on_u_end - Lu > -v_on_u_beg) ? 1 : 2;
                        const int32_t est_ovl = std::max(0, std::min(Lu, v_on_u_end) - std::max(0, v_on_u_beg));
                        const int32_t anc_span = (max_up - min_up) + sp.K;
                        const int32_t min_col_cnt = std::max(3, est_ovl / std::max(1, sp.W * 4));
                        const uint8_t full_col = (est_ovl >= 300 && cnt >= min_col_cnt &&
                                                  (int64_t)anc_span * 10 >= (int64_t)est_ovl * 8) ? 1u : 0u;
                        const CandG cg{sw, place.nats(sw) + std::log((double)std::max(1, b == 0 ? Lv : est_ovl)), cnt, est_ovl, v_on_u_beg, gi, hj, v, rc, (uint8_t)b, full_col};
                        auto better_cg = [](const CandG& x, const CandG& y) noexcept {
                            return std::tie(x.worth, x.cnt, x.est_ovl) > std::tie(y.worth, y.cnt, y.est_ovl);
                        };
                        // Within a tandem repeat two reads share some seeds at every shift, and the longest overlap is worth the most although
                        // more speaks for a shorter one. So that for which the most speaks is one of the two.
                        if (n_top == 0 || std::tie(cg.same, cg.cnt, cg.est_ovl) > std::tie(likeliest.same, likeliest.cnt, likeliest.est_ovl)) likeliest = cg;
                        if (n_top == 0) { top2[0] = cg; n_top = 1; }
                        else if (better_cg(cg, top2[0])) { top2[1] = top2[0]; top2[0] = cg; n_top = 2; }
                        else if (n_top == 1 || better_cg(cg, top2[1])) { top2[1] = cg; n_top = 2; }
                    }
                    gi = hj;
                }
                if (n_top == 2 && likeliest.beg != top2[0].beg) top2[1] = likeliest;
                for (int ti = 0; ti < n_top; ++ti) bkts[top2[ti].bkt].push_back(top2[ti]);
            }

            double bkt_scale[3] = {1.0, 1.0, 1.0};
            cgroups.clear();
            for (int b = 0; b < 3; ++b) {
                auto& bv = bkts[b];
                if (bv.empty()) continue;
                std::sort(bv.begin(), bv.end(), [&](const CandG& a, const CandG& c) {
                    if (a.worth != c.worth) return a.worth > c.worth;
                    if (rank[a.v] != rank[c.v]) return rank[a.v] < rank[c.v];
                    return a.beg < c.beg;
                });
                size_t keep = std::min(bv.size(), cap_b[b]);
                // Zero-eviction additive extension for dovetail buckets (b != 0): retain all top
                // cap_b[b] candidates and append up to cap_b[b]/2 overflow full-colinear
                // dovetails spanning >= 1/4 of min(Lu, Lv) (blocking short repeat bridges while
                // admitting genuine long dovetails crowded past cap_b by repeat/TE paralogs).
                auto add = [&](size_t most, const auto& wanted) {
                    const auto from = bv.begin() + (ptrdiff_t)keep;
                    keep += std::min<size_t>((size_t)(std::stable_partition(from, bv.end(), wanted) - from), most);
                };
                if (b != 0) add(cap_b[b] / 2, [&](const CandG& cg) { return cg.full_col != 0u && (int64_t)cg.est_ovl * 4LL >= (int64_t)std::min(Lu, (int)store.meta[cg.v].rle_len); });
                if (second) add(cap_b[b], [&](const CandG& cg) { return cg.full_col != 0u && held[cg.v] == 0u; });
                all_compared &= std::none_of(bv.begin() + (ptrdiff_t)keep, bv.end(), [](const CandG& cg) { return cg.full_col != 0u; });
                uint64_t raw_bp = 0, cap_bp = 0;
                for (size_t i = 0; i < bv.size(); ++i) {
                    if (bv[i].full_col) {
                        raw_bp += (uint64_t)bv[i].est_ovl;
                        if (i < keep) cap_bp += (uint64_t)bv[i].est_ovl;
                    }
                }
                if (cap_bp > 0 && raw_bp > cap_bp) {
                    bkt_scale[b] = (double)raw_bp / (double)cap_bp;
                }
                for (size_t i = 0; i < keep; ++i) cgroups.push_back(bv[i]);
            }
            // Those that are from elsewhere so surely that among all pairs of reads not one from the same place is lost need not be aligned.
            const auto near = std::stable_partition(cgroups.begin(), cgroups.end(), [&](const CandG& c) { return place.nats(c.same) > -min_div_llr; });
            double elsewhere = 0.0; // bases of these over this read
            for (auto c = near; c != cgroups.end(); ++c) {
                const auto [start, end] = hits.ends(c->beg, c->end);
                if (c->full_col) elsewhere += bkt_scale[c->bkt] * (double)c->est_ovl;
                const auto [least, most] = offsets(u, c->v, c->rc != 0u, Lu, (int32_t)store.meta[c->v].rle_len, start, end);
                u_votes.push_back({std::min(u, c->v), std::max(u, c->v), least, most, (float)std::clamp(place.nats(c->same), -50.0, -1.0), c->rc, 1u, (uint8_t)(kRejected | (c->full_col ? kAlong : 0u))});
            }
            cgroups.erase(near, cgroups.end());
            const uint8_t tu_u = store.meta[u].trio_hap;
            auto eval_cg = [&](const CandG& cg, carina::RLESeq& RV, carina_ext::FastAln& aln, bool& is_u_in_v) -> bool {
                is_u_in_v = false;
                if (cg.rc) store.decode_rle_rc(cg.v, RV);
                else store.decode_rle(cg.v, RV);
                if (!align_axes(RU, RV, hits, cg.beg, cg.end, anc, sp.K, 300, pair_err, aln, asc)) return false;
                RV.quality = store.quality(cg.v, cg.rc != 0u, RV.quality_buf);
                const int aln_len = aln.n_match + aln.n_sub + aln.n_indel;
                const double llr_ovl = w_match_ovl * (double)aln.n_match - w_diff_ovl * (double)(aln.n_sub + aln.n_indel);
                if (llr_ovl < min_ovl_llr) return false;

                const int Lv = (int)RV.bases.size();
                const int oh_uL = aln.u_beg, oh_uR = Lu - aln.u_end;
                const int oh_vL = aln.v_beg, oh_vR = Lv - aln.v_end;
                const int max_oh = std::max(80, std::min(250, aln_len / 10));

                if (std::min(oh_uL, oh_vL) <= max_oh && std::min(oh_uR, oh_vR) <= max_oh) {
                    const bool v_in_u = (oh_vL <= max_oh && oh_vR <= max_oh && oh_vL <= oh_uL + kProtTol && oh_vR <= oh_uR + kProtTol);
                    const bool u_in_v = (oh_uL <= max_oh && oh_uR <= max_oh && oh_uL <= oh_vL + kProtTol && oh_uR <= oh_vR + kProtTol);
                    if (v_in_u || u_in_v) {
                        aln.type = 1;
                        is_u_in_v = u_in_v;
                    } else if (oh_uR <= max_oh && oh_vL <= max_oh && oh_uL >= oh_vL && oh_vR >= oh_uR) {
                        aln.type = 2; aln.u_suffix = 1;
                    } else if (oh_vR <= max_oh && oh_uL <= max_oh && oh_vL >= oh_uL && oh_uR >= oh_vR) {
                        aln.type = 2; aln.u_suffix = 0;
                    } else if (oh_uR <= max_oh && oh_vL <= max_oh) {
                        aln.type = 2; aln.u_suffix = 1;
                    } else if (oh_vR <= max_oh && oh_uL <= max_oh) {
                        aln.type = 2; aln.u_suffix = 0;
                    } else {
                        aln.type = 1;
                    }
                } else if (aln_len >= 400 && (double)aln.n_match * 20.0 >= (double)aln_len * 17.0) {
                    aln.type = 3;
                } else {
                    return false;
                }
                aln.v = cg.v;
                aln.rc = cg.rc;
                return true;
            };

            size_t n_alns_used = 0;
            aln_bkt.clear();
            std::vector<int8_t> p1_state; // 0 = untried, 1 = aligned in s1 cache, -1 = failed (100% bit-exact reuse!)
            size_t p1_hit_idx = cgroups.size();
            if (!second && !all_compared) {
                bool any_cont = false;
                p1_state.assign(cgroups.size(), 0);
                for (size_t ci = 0; ci < cgroups.size(); ++ci) {
                    const auto& cg = cgroups[ci];
                    const uint8_t tv = store.meta[cg.v].trio_hap;
                    if (rank[cg.v] >= ru || (tu_u != 0u && tv != 0u && tu_u != tv)) continue;
                    bool is_u_in_v = false;
                    if (eval_cg(cg, s1_rv, s1_aln, is_u_in_v)) {
                        if (is_u_in_v) {
                            any_cont = true;
                            p1_state[ci] = 1;
                            p1_hit_idx = ci;
                            break;
                        }
                    } else {
                        p1_state[ci] = -1;
                    }
                }
                if (!any_cont) {
                    held[u] = 0u;
                    again[u] = 1u;
                    continue;
                }
            }
            for (size_t ci = 0; ci < cgroups.size(); ++ci) {
                if (!p1_state.empty() && p1_state[ci] == -1) continue;
                const auto& cg = cgroups[ci];
                if (n_alns_used == nb_rles.size()) nb_rles.emplace_back();
                if (n_alns_used == alns.size()) alns.emplace_back();
                bool dummy = false;
                if (ci == p1_hit_idx) {
                    std::swap(nb_rles[n_alns_used], s1_rv);
                    std::swap(alns[n_alns_used], s1_aln);
                } else if (!eval_cg(cg, nb_rles[n_alns_used], alns[n_alns_used], dummy)) {
                    continue;
                }
                aln_bkt.push_back(cg.bkt);
                ++n_alns_used;
            }
            if (n_alns_used == 0 && elsewhere == 0.0) continue;

            double tot_cov_bp = elsewhere + (double)Lu;
            for (size_t ai = 0; ai < n_alns_used; ++ai) {
                const auto& a = alns[ai];
                if (a.type == 1 || a.type == 2) tot_cov_bp += bkt_scale[aln_bkt[ai]] * (double)(a.u_end - a.u_beg);
            }
            res.tot_depth[u] = (float)(tot_cov_bp / (double)Lu);

            differ.find(RU, alns, nb_rles, (int)n_alns_used, kTipMargin, 2, [](const carina_ext::FastAln& a) { return a.type != 1 && a.type != 2; });
            const int n_info = screen_informative_sites_v10(RU, alns, nb_rles, true, sites, sp.K, 5, isc, (int)n_alns_used, Sites::kUse, nullptr, nullptr, u, &first, &differ, &lengths);
            res.k_loc[u] = (uint8_t)std::min(255, isc.max_alleles);

            double hap_cov_bp = (double)Lu;
            double compat_cov_bp = (double)Lu;
            std::array<double, 16> compat_tiles;
            compat_tiles.fill(1.0);

            for (size_t ni = 0; ni < n_alns_used; ++ni) {
                const auto& a = alns[ni];
                if (a.type != 1 && a.type != 2) continue;
                const uint32_t v = a.v;
                const uint32_t lo = std::min(u, v), hi = std::max(u, v);
                const auto [least, most] = offsets(u, v, a.rc != 0u, a.u_len, a.v_len, a.u_beg - a.v_beg, a.u_end - a.v_end);

                bool hard_rej = false;
                int agree = 0, dis = 0;
                double llr = 0.0;

                if (n_info > 0) {
                    agree = isc.nb_agree[ni];
                    dis = isc.nb_dis[ni];
                    const int n_sites = agree + dis;
                    if (n_sites > 0) {
                        if (dis > 0) {
                            const double mu_err = (double)n_sites * eps_pair_alt;
                            if (poisson_tail_below(dis, mu_err, kResidAlpha)) {
                                hard_rej = true;
                                llr = -(double)dis * w_agree;
                            } else {
                                llr = (double)(agree - dis) * w_agree;
                            }
                        } else {
                            llr = (double)agree * w_agree;
                        }
                    }
                    const double against = isc.nb_against[ni]; // the lengths
                    hard_rej |= against > min_div_llr;
                    llr = hard_rej ? std::min(llr, -against) : llr - against;
                }

                // Bonferroni-calibrated binomial tail test on interior substitutions (no hardcoded 12.0!).
                if (!hard_rej && a.int_len >= 500 && a.int_sub >= 2) {
                    const double k_sub = (double)a.int_sub;
                    const double n_int = (double)a.int_len;
                    const double llr_div = k_sub * log_p1_p0 + (n_int - k_sub) * log_q1_q0;
                    if (llr_div > min_div_llr) {
                        hard_rej = true;
                        llr = std::min(llr, -llr_div);
                    }
                }

                if (hard_rej) {
                    const float clamped_llr = (float)std::max(-50.0, std::min(llr, -1.0));
                    u_votes.push_back({lo, hi, least, most, clamped_llr, a.rc, 1u, kRejected | kAlong});
                    continue;
                }
                const float clamped_llr = (agree + dis > 0) ? (float)std::max(-50.0, std::min(llr, 50.0)) : 0.0f;
                u_votes.push_back({lo, hi, least, most, clamped_llr, a.rc, 1u, 0u});

                const double dw = (agree == 0 && res.k_loc[u] >= 2u) ? 0.5 : 1.0;
                const double w_cov = bkt_scale[aln_bkt[ni]];
                hap_cov_bp += dw * (double)(a.u_end - a.u_beg);
                compat_cov_bp += w_cov * (double)(a.u_end - a.u_beg);
                if (Lu > 0 && a.u_end > a.u_beg) {
                    const int64_t ab16 = (int64_t)a.u_beg * 16, ae16 = (int64_t)a.u_end * 16;
                    for (int ti = (int)(ab16 / (int64_t)Lu); ti < 16; ++ti) {
                        const int64_t t0 = (int64_t)ti * (int64_t)Lu, t1 = (int64_t)(ti + 1) * (int64_t)Lu;
                        if (t0 >= ae16) break;
                        const int64_t ov16 = std::min(t1, ae16) - std::max(t0, ab16);
                        if (ov16 > 0) compat_tiles[(size_t)ti] += w_cov * ((double)ov16 / (double)Lu);
                    }
                }

                const float ovl_score = (float)(w_match_ovl * (double)a.n_match - w_diff_ovl * (double)(a.n_sub + a.n_indel));
                if (a.type == 1) {
                    const int Lv = a.v_len;
                    const int oh_uL = a.u_beg, oh_uR = Lu - a.u_end;
                    const int oh_vL = a.v_beg, oh_vR = Lv - a.v_end;
                    const int aln_len = a.n_match + a.n_sub + a.n_indel;
                    const int max_oh = std::max(80, std::min(250, aln_len / 10));
                    const bool u_in_v = (oh_uL <= max_oh && oh_uR <= max_oh && oh_uL <= oh_vL + 60 && oh_uR <= oh_vR + 60);
                    const uint8_t tu = store.meta[u].trio_hap, tv = store.meta[v].trio_hap;
                    const bool opp_trio = (tu != 0u && tv != 0u && tu != tv);
                    if (u_in_v && rank[v] < ru && !opp_trio) {
                        const int32_t pb = a.rc ? (Lv - a.v_end) : a.v_beg;
                        const int32_t pe = a.rc ? (Lv - a.v_beg) : a.v_end;
                        u_conts.push_back({u, v, pb, pe, least, a.rc, ovl_score});
                    }
                } else if (a.type == 2) {
                    OvlEdge oe{};
                    oe.u = u;
                    oe.v = v;
                    oe.u_beg = a.u_beg;
                    oe.u_end = a.u_end;
                    oe.v_beg = a.v_beg;
                    oe.v_end = a.v_end;
                    oe.flags = (uint32_t)(a.rc ? 1u : 0u) | (uint32_t)(a.u_suffix ? 2u : 0u);
                    oe.n_sub = (uint16_t)std::min(a.int_sub, 65535);
                    oe.n_gap = (uint16_t)std::min(a.int_gaps, 65535);
                    oe.n_psv_agree = (int16_t)std::min(agree, 32767);
                    oe.n_psv_dis = (int16_t)std::min(dis, 32767);
                    oe.score = ovl_score;
                    oe.places = shared_places(a, RU.bases, nb_rles[ni].bases, seeds, sp.K, diffs);
                    if (oe.u > oe.v) {
                        const uint32_t ou = oe.u, ov = oe.v;
                        const int32_t oub = oe.u_beg, oue = oe.u_end, ovb = oe.v_beg, ove = oe.v_end;
                        const int32_t oul = a.u_len, ovl = a.v_len;
                        oe.u = ov;
                        oe.v = ou;
                        if (!oe.rc()) {
                            oe.u_beg = ovb; oe.u_end = ove;
                            oe.v_beg = oub; oe.v_end = oue;
                            oe.flags ^= 2u;
                        } else {
                            oe.u_beg = ovl - ove; oe.u_end = ovl - ovb;
                            oe.v_beg = oul - oue; oe.v_end = oul - oub;
                        }
                    }
                    u_dovs.push_back(oe);
                }
            }
            res.hap_depth[u] = (float)(hap_cov_bp / (double)Lu);
            res.compat_depth[u] = (float)(compat_cov_bp / (double)Lu);
            std::sort(compat_tiles.begin(), compat_tiles.end());
            res.span_compat_depth[u] = (float)compat_tiles[6]; // >=10/16 of read u supported (strand-symmetric, rejects half-repeat chimeras)
            if (!second) {
                held[u] = !u_conts.empty();
                again[u] = !held[u] && !all_compared;
                if (again[u]) continue;
            }
            for (const auto& pv : u_votes) push_vote(pv);
            for (const auto& cc : u_conts) push_cont(cc);
            for (const auto& oe : u_dovs) push_dov(oe);
        }
        }
        for (size_t s = 0; s < kOvlShards; ++s) {
            sp_vote.append(s, loc_vote[s]); loc_vote[s].clear();
            sp_cont.append(s, loc_cont[s]); loc_cont[s].clear();
            sp_dov.append(s, loc_dov[s]); loc_dov[s].clear();
        }
        sp_listed.append(0, loc_listed); loc_listed.clear();
    } // end omp parallel

    // Release the full-corpus index immediately after Step 1 (Step 3 builds a
    // tiny local index strictly over dead-end terminal slices, avoiding ~26 GB WGS retention).
    idx = HpcIndex{};
    carina::trim_heap();

    if (sp_vote.io_err.load() || sp_cont.io_err.load() || sp_dov.io_err.load() || sp_listed.io_err.load()) {
        std::cerr << "[ERROR] Failed writing OVL spill buffers in " << tmp_dir << "\n";
        return res;
    }

    auto parallel_sort_det = [&](auto& vec, auto cmp) {
        const size_t n = vec.size();
        const int pnt = std::min<int>(std::max(1, n_threads), 64);
        if (pnt <= 1 || n < 65536u) {
            std::sort(vec.begin(), vec.end(), cmp);
            return;
        }
        std::array<size_t, 65> b_off{};
        for (int t = 0; t <= pnt; ++t) b_off[(size_t)t] = ((size_t)t * n) / (size_t)pnt;
        #pragma omp parallel for num_threads(pnt) schedule(static, 1)
        for (int t = 0; t < pnt; ++t) {
            std::sort(vec.begin() + (ptrdiff_t)b_off[(size_t)t], vec.begin() + (ptrdiff_t)b_off[(size_t)t + 1], cmp);
        }
        using ElemT = typename std::decay_t<decltype(vec)>::value_type;
        std::vector<ElemT> tmp(n);
        for (int step = 1; step < pnt; step *= 2) {
            const int n_pairs = (pnt + 2 * step - 1) / (2 * step);
            #pragma omp parallel for num_threads(pnt) schedule(dynamic, 1)
            for (int p = 0; p < n_pairs; ++p) {
                const int i = p * 2 * step;
                const size_t l = b_off[(size_t)i];
                const size_t m = b_off[(size_t)std::min(pnt, i + step)];
                const size_t r = b_off[(size_t)std::min(pnt, i + 2 * step)];
                if (m < r) std::merge(vec.begin() + (ptrdiff_t)l, vec.begin() + (ptrdiff_t)m,
                                      vec.begin() + (ptrdiff_t)m, vec.begin() + (ptrdiff_t)r,
                                      tmp.begin() + (ptrdiff_t)l, cmp);
                else std::copy(vec.begin() + (ptrdiff_t)l, vec.begin() + (ptrdiff_t)r, tmp.begin() + (ptrdiff_t)l);
            }
            vec.swap(tmp);
        }
    };

    auto vote_less = [](const PairVote& a, const PairVote& b) noexcept -> bool {
        if (a.lo != b.lo) return a.lo < b.lo;
        if (a.hi != b.hi) return a.hi < b.hi;
        if (a.rc != b.rc) return a.rc < b.rc;
        if (a.diag_lo != b.diag_lo) return a.diag_lo < b.diag_lo;
        if (a.diag_hi != b.diag_hi) return a.diag_hi < b.diag_hi;
        if (a.hard_rej != b.hard_rej) return a.hard_rej < b.hard_rej;
        return a.llr < b.llr;
    };
    auto ovl_edge_less = [](const OvlEdge& a, const OvlEdge& b) noexcept -> bool {
        if (a.u != b.u) return a.u < b.u;
        if (a.v != b.v) return a.v < b.v;
        if (a.flags != b.flags) return a.flags < b.flags;
        if (a.score != b.score) return a.score > b.score;
        if (a.u_beg != b.u_beg) return a.u_beg < b.u_beg;
        if (a.u_end != b.u_end) return a.u_end < b.u_end;
        if (a.v_beg != b.v_beg) return a.v_beg < b.v_beg;
        if (a.v_end != b.v_end) return a.v_end < b.v_end;
        if (a.n_psv_agree != b.n_psv_agree) return a.n_psv_agree > b.n_psv_agree;
        if (a.n_psv_dis != b.n_psv_dis) return a.n_psv_dis < b.n_psv_dis;
        if (a.n_sub != b.n_sub) return a.n_sub < b.n_sub;
        if (a.n_gap != b.n_gap) return a.n_gap < b.n_gap;
        if (a.j_llr != b.j_llr) return a.j_llr > b.j_llr;
        return a.places < b.places;
    };
    auto ovl_edge_same_key = [](const OvlEdge& a, const OvlEdge& b) noexcept -> bool {
        return a.u == b.u && a.v == b.v && a.flags == b.flags;
    };
    auto is_vote_rejected = [](const MergedVote* mv) noexcept -> bool {
        if (!mv) return false;
        if ((mv->hard_rej & kRejected) != 0u) return true;
        return mv->llr < -3.0f * (float)std::max<uint8_t>(1u, mv->n_obs);
    };

    struct PairRej { uint32_t lo, hi; float worst_llr; ReadPlace place; bool along; };
    std::vector<PairRej> global_rej;
    ovl_detail::ShardedSpill<ContCand, kOvlShards> sp_ucont;
    sp_ucont.init(tmp_dir, "ucont", use_ovl_spill);
    std::array<std::vector<ContCand>, kOvlShards> ucont_buf;
    store.release_page_cache();
    carina::trim_heap();
    std::vector<OvlEdge> all_dov;
    all_dov.reserve((size_t)sp_dov.total_count() / 2 + 1024);

    // Process 1/16th lo-shard at a time after HpcIndex is freed so votes, containment, and
    // dovetails never coexist in RAM with HpcIndex.
    std::vector<PairVote> sv;
    std::vector<MergedVote> smv;
    std::vector<ContCand> sc;
    std::vector<OvlEdge> sd;
    for (size_t s = 0; s < kOvlShards; ++s) {
        sp_vote.read_and_release(s, sv);
        parallel_sort_det(sv, vote_less);
        smv.clear();
        smv.reserve(sv.size() / 2 + 256);
        {
            bool have_cur = false;
            uint32_t cur_lo = 0, cur_hi = 0;
            uint8_t cur_rc = 0, cur_hrej = 0;
            int32_t cur_dlo = 0, cur_dhi = 0;
            double cur_lsum = 0.0;
            uint32_t cur_nobs = 0;
            auto flush_cur = [&]() {
                if (!have_cur) return;
                smv.push_back({cur_lo, cur_hi, cur_dlo, cur_dhi,
                               (float)std::max(-50.0, std::min(cur_lsum, 50.0)),
                               cur_rc, (uint8_t)std::min<uint32_t>(cur_nobs, 255u), cur_hrej});
                have_cur = false;
            };
            for (const auto& pv : sv) {
                if (have_cur && pv.lo == cur_lo && pv.hi == cur_hi && pv.rc == cur_rc && pv.diag_lo <= cur_dhi) {
                    cur_lsum += (double)pv.llr;
                    cur_nobs += pv.n_obs;
                    cur_hrej |= pv.hard_rej;
                    cur_dhi = std::max(cur_dhi, pv.diag_hi);
                } else {
                    flush_cur();
                    have_cur = true;
                    cur_lo = pv.lo; cur_hi = pv.hi; cur_rc = pv.rc;
                    cur_dlo = pv.diag_lo; cur_dhi = pv.diag_hi;
                    cur_lsum = (double)pv.llr; cur_nobs = pv.n_obs; cur_hrej = pv.hard_rej;
                }
            }
            flush_cur();
        }
        std::vector<PairVote>().swap(sv);

        for (size_t i = 0; i < smv.size(); ) {
            size_t j = i;
            bool any_good = false, any_rej = false, along = false;
            float wllr = 0.0f;
            ReadPlace place;
            const uint32_t lo = smv[i].lo, hi = smv[i].hi;
            while (j < smv.size() && smv[j].lo == lo && smv[j].hi == hi) {
                if (is_vote_rejected(&smv[j])) {
                    if (!any_rej || smv[j].llr < wllr) place = ReadPlace(smv[j].diag_lo, smv[j].rc != 0u);
                    any_rej = true;
                    along |= (smv[j].hard_rej & kRejected) == 0u || (smv[j].hard_rej & kAlong) != 0u;
                    if (smv[j].llr < wllr) wllr = smv[j].llr;
                } else {
                    any_good = true;
                }
                ++j;
            }
            if (any_rej && !any_good) {
                global_rej.push_back({lo, hi, wllr, place, along});
                ++res.n_cross_cut;
            }
            i = j;
        }

        std::vector<size_t> smv_lo_off((size_t)N + 1u, 0u);
        for (const auto& mv : smv) if (mv.lo < N) ++smv_lo_off[(size_t)mv.lo + 1u];
        for (uint32_t r = 0; r < N; ++r) smv_lo_off[(size_t)r + 1u] += smv_lo_off[(size_t)r];
        auto find_vote_s = [&](uint32_t lo, uint32_t hi, uint8_t rc, int32_t diag) -> const MergedVote* {
            if (lo >= N) return nullptr;
            size_t l = smv_lo_off[(size_t)lo], r = smv_lo_off[(size_t)lo + 1u];
            const size_t row_end = r;
            while (l < r) {
                const size_t m = l + ((r - l) >> 1);
                if (smv[m].hi < hi || (smv[m].hi == hi && smv[m].rc < rc)) l = m + 1;
                else r = m;
            }
            while (l < row_end && smv[l].hi == hi && smv[l].rc == rc) {
                if (diag >= smv[l].diag_lo && diag <= smv[l].diag_hi) return &smv[l];
                if (smv[l].diag_lo > diag) break;
                ++l;
            }
            return nullptr;
        };

        sp_cont.read_and_release(s, sc);
        auto u_block_of = [N](uint32_t u) noexcept -> size_t {
            return (size_t)(((uint64_t)u * (uint64_t)kOvlShards) / (uint64_t)std::max<uint32_t>(1u, N));
        };
        for (const auto& cc : sc) {
            const uint32_t lo = std::min(cc.u, cc.v), hi = std::max(cc.u, cc.v);
            if (is_vote_rejected(find_vote_s(lo, hi, cc.rc, cc.canon_diag))) continue;
            const size_t ub_idx = u_block_of(cc.u);
            auto& ub = ucont_buf[ub_idx];
            ub.push_back(cc);
            if (ub.size() >= 65536u) { sp_ucont.append(ub_idx, ub); ub.clear(); }
        }
        for (size_t us = 0; us < kOvlShards; ++us) {
            if (!ucont_buf[us].empty()) { sp_ucont.append(us, ucont_buf[us]); std::vector<ContCand>().swap(ucont_buf[us]); }
        }
        std::vector<ContCand>().swap(sc);

        sp_dov.read_and_release(s, sd);
        size_t w = 0;
        for (size_t i = 0; i < sd.size(); ++i) {
            OvlEdge oe = sd[i];
            const MergedVote* mv = find_vote_s(oe.u, oe.v, (uint8_t)(oe.rc() ? 1u : 0u), oe.u_beg - oe.v_beg);
            if (is_vote_rejected(mv)) continue;
            oe.j_llr = mv ? mv->llr : 0.0f;
            sd[w++] = oe;
        }
        sd.resize(w);
        parallel_sort_det(sd, ovl_edge_less);
        w = 0;
        for (const OvlEdge& oe : sd) {
            if (w > 0 && ovl_edge_same_key(sd[w - 1], oe)) sd[w - 1].places = std::min(sd[w - 1].places, oe.places);
            else sd[w++] = oe;
        }
        sd.resize(w);
        all_dov.insert(all_dov.end(), sd.begin(), sd.end());
        std::vector<OvlEdge>().swap(sd);
        std::vector<MergedVote>().swap(smv);
    }

    if (sp_ucont.io_err.load()) {
        std::cerr << "[ERROR] Failed writing OVL ucont spill buffers in " << tmp_dir << "\n";
        return res;
    }
    // L1-resident CSR row index over global_rej by `lo` (turns 24-step 272 MB binary searches into 1-cache-line lookups!).
    std::vector<size_t> rej_lo_off((size_t)N + 1u, 0u);
    for (const auto& gr : global_rej) if (gr.lo < N) ++rej_lo_off[(size_t)gr.lo + 1u];
    for (uint32_t r = 0; r < N; ++r) rej_lo_off[(size_t)r + 1u] += rej_lo_off[(size_t)r];
    auto is_pair_globally_rejected = [&](uint32_t a, uint32_t b) noexcept -> bool {
        const uint32_t lo = std::min(a, b), hi = std::max(a, b);
        if (lo >= N) return false;
        size_t l = rej_lo_off[(size_t)lo], r = rej_lo_off[(size_t)lo + 1u];
        while (l < r) {
            const size_t m = l + ((r - l) >> 1);
            if (global_rej[m].hi < hi) l = m + 1u;
            else r = m;
        }
        return (l < rej_lo_off[(size_t)lo + 1u] && global_rej[l].hi == hi);
    };
    // Deduplicate identical (u, v) keeping the highest-scoring anchor, 1/16th u-shard at a time.
    std::vector<size_t> cont_off((size_t)N + 1, 0);
    struct Place { uint32_t in; int32_t at; }; // on read in / 2, which is turned if that is odd: where the first token of the contained one lies
    std::vector<Place> places;
    std::vector<uint32_t> cont_parents_flat;
    {
        std::vector<ContCand> uc;
        for (size_t us = 0; us < kOvlShards; ++us) {
            sp_ucont.read_and_release(us, uc);
            parallel_sort_det(uc, [&](const ContCand& a, const ContCand& b) {
                if (a.u != b.u) return a.u < b.u;
                if (rank[a.v] != rank[b.v]) return rank[a.v] < rank[b.v];
                if (a.score != b.score) return a.score > b.score;
                if (a.v != b.v) return a.v < b.v;
                if (a.rc != b.rc) return a.rc < b.rc;
                if (a.p_beg != b.p_beg) return a.p_beg < b.p_beg;
                return a.p_end < b.p_end;
            });
            size_t i = 0;
            while (i < uc.size()) {
                const uint32_t u = uc[i].u;
                size_t j = i;
                while (j < uc.size() && uc[j].u == u) ++j;
                const auto& best = uc[i];
                res.cont_parent[u] = {best.v, best.p_beg, best.p_end, best.rc, {0, 0, 0}};
                for (size_t k = i; k < j; ++k) {
                    const uint32_t v = uc[k].v;
                    if (k == i || v != uc[k - 1].v) {
                        cont_parents_flat.push_back(v);
                        cont_off[(size_t)u + 1]++;
                        const auto& c = uc[k];
                        const int32_t middle = (c.p_beg + c.p_end) / 2, half = (int32_t)store.meta[u].rle_len / 2;
                        places.push_back({2u * v + (c.rc ? 1u : 0u), c.rc ? middle + half : middle - half});
                    }
                }
                i = j;
            }
            std::vector<ContCand>().swap(uc);
        }
        for (uint32_t u = 0; u < N; ++u) cont_off[(size_t)u + 1] += cont_off[u];
    }
    cont_parents_flat.shrink_to_fit();
    places.shrink_to_fit();
    carina::trim_heap();

    // Step 1: Mark all reads with at least one valid container as provisionally contained.
    // (Asymmetric containment is rescued strictly at dead-ends in Step 2 below so
    // already-connected regions never acquire redundant parallel chords.)
    for (uint32_t u = 0; u < N; ++u) {
        if (cont_off[(size_t)u + 1] > cont_off[u]) res.is_contained[u] = 1u;
    }

    // (all_dov already filtered, deduplicated, and sorted across lo-shards above!)
    {
        OverlapLaw law;
        law.learn(all_dov);
        for (OvlEdge& e : all_dov) e.unlike = (float)law.cost(e);
    }

    // Step 2: General non-transitive containment rule (Trio AND HiFi-only).
    // Do NOT drop contained read u if u has a valid dovetail u <-> w with a non-contained
    // read w such that EVERY valid container v of u has a repulsive/rejected conflict with w.
    auto all_containers_conflict = [&](uint32_t u, uint32_t w) noexcept -> bool {
        const size_t cb = cont_off[u], ce = cont_off[(size_t)u + 1];
        if (cb == ce) return false;
        for (size_t k = cb; k < ce; ++k) {
            const uint32_t v = cont_parents_flat[k];
            if (v == w) return false;
            if (!is_pair_globally_rejected(v, w)) return false;
        }
        return true;
    };

    auto orient_dov = [&](const OvlEdge& oe, uint32_t& oa, uint32_t& ob, int32_t& ex_f, int32_t& ovl_l) noexcept -> bool {
        const int32_t Lu = (int32_t)store.meta[oe.u].rle_len;
        const int32_t Lv = (int32_t)store.meta[oe.v].rle_len;
        ovl_l = ((oe.u_end - oe.u_beg) + (oe.v_end - oe.v_beg)) / 2;
        int32_t sh_f = 0;
        if (oe.u_suffix()) {
            oa = 2u * oe.u;
            ob = 2u * oe.v + (oe.rc() ? 1u : 0u);
            sh_f = oe.u_beg - oe.v_beg;
            ex_f = (Lv - oe.v_end) - (Lu - oe.u_end);
        } else {
            oa = 2u * oe.v + (oe.rc() ? 1u : 0u);
            ob = 2u * oe.u;
            sh_f = oe.v_beg - oe.u_beg;
            ex_f = (Lu - oe.u_end) - (Lv - oe.v_end);
        }
        return (oa != ob && oa != (ob ^ 1u) && sh_f > 0 && ex_f > 0);
    };

    // Rescue strictly the furthest-extending non-transitive bridge at each dead-end oriented
    // tip (has_out[tip] == 0) whose containers all conflict with the tip read, iterating to fixed point.
    std::vector<uint8_t> has_out((size_t)2u * N, 0u);
    std::vector<int32_t> best_ex((size_t)2u * N, 0);
    std::vector<uint32_t> best_cand((size_t)2u * N, UINT32_MAX);
    std::vector<uint8_t> rescue_flag(N, 0u);
    constexpr int kDiagMaxContRescuePasses = 64; // diagnostic guard only; breaks on n_new == 0
    bool cont_rescue_hit_guard = true;
    for (int pass = 0; pass < kDiagMaxContRescuePasses; ++pass) {
        std::fill(has_out.begin(), has_out.end(), 0u);
        #pragma omp parallel for num_threads(n_threads) schedule(static, 4096)
        for (size_t di = 0; di < all_dov.size(); ++di) {
            const auto& oe = all_dov[di];
            if (res.is_contained[oe.u] || res.is_contained[oe.v]) continue;
            uint32_t oa = 0, ob = 0;
            int32_t ex_f = 0, ovl_l = 0;
            if (orient_dov(oe, oa, ob, ex_f, ovl_l)) {
                std::atomic_ref<uint8_t>(has_out[oa]).store(1u, std::memory_order_relaxed);
                std::atomic_ref<uint8_t>(has_out[ob ^ 1u]).store(1u, std::memory_order_relaxed);
            }
        }
        std::fill(best_ex.begin(), best_ex.end(), 0);
        std::fill(best_cand.begin(), best_cand.end(), UINT32_MAX);
        auto consider = [&](uint32_t tip_o, uint32_t cont_u, int32_t ext, int32_t ovl_l) {
            if (has_out[tip_o] || ovl_l < 500 || ext <= 0) return;
            if (ext < best_ex[tip_o]) return;
            if (ext == best_ex[tip_o] && cont_u >= best_cand[tip_o]) return;
            if (!all_containers_conflict(cont_u, tip_o >> 1)) return;
            best_ex[tip_o] = ext;
            best_cand[tip_o] = cont_u;
        };
        for (const auto& oe : all_dov) {
            if (res.is_contained[oe.u] == res.is_contained[oe.v]) continue;
            uint32_t oa = 0, ob = 0;
            int32_t ex_f = 0, ovl_l = 0;
            if (!orient_dov(oe, oa, ob, ex_f, ovl_l)) continue;
            const uint32_t ra = oa >> 1, rb = ob >> 1;
            const int32_t sh_f = (int32_t)store.meta[ra].rle_len + ex_f - (int32_t)store.meta[rb].rle_len;
            if (!res.is_contained[ra] && res.is_contained[rb]) {
                consider(oa, rb, ex_f, ovl_l);
            } else if (res.is_contained[ra] && !res.is_contained[rb]) {
                consider(ob ^ 1u, ra, sh_f, ovl_l);
            }
        }
        uint64_t n_new = 0;
        for (size_t t = 0; t < (size_t)2u * N; ++t) {
            const uint32_t u = best_cand[t];
            if (u < N && !rescue_flag[u]) {
                rescue_flag[u] = 1u;
                res.is_contained[u] = 0u;
                res.cont_parent[u].parent = UINT32_MAX;
                ++n_new;
            }
        }
        for (uint32_t u = 0; u < N; ++u) rescue_flag[u] = 0u;
        res.n_cont_rescued += n_new;
        if (n_new == 0ULL) { cont_rescue_hit_guard = false; break; }
    }
    if (cont_rescue_hit_guard) {
        std::cerr << "[WARN] containment rescue hit diagnostic guard (" << kDiagMaxContRescuePasses << " passes)\n";
    }

    // Thinned-read 2-read spanning containment: when HpcIndex::soft_keep evicts >50% of a read u's
    // minimizers (read_thinned[u]: raw_post_cnt > 0, kept_post_cnt*2 < raw_post_cnt, and less than
    // 1/kLowCopyFracDen (1/16) solid occ>=4 low-copy flank seeds, so reads with >=1/16 low-copy flank seeds are never thinned),
    // u lacks symmetric U<->U edges and would otherwise form parallel v1 -> u_1..u_k -> v2 bubbles.
    // Mark u contained iff:
    //   (1) u is strictly interior to a >soft_keep high-copy locus (med_kmer_occ[u] > soft_keep,
    //       no active neighbor with med_kmer_occ <= soft_keep, and no live global_rej repulsive pair
    //       where both reads have med_kmer_occ > soft_keep),
    //   (2) two non-thinned active reads v1, v2 have oe.n_psv_dis == 0 on v1 -> u and u -> v2
    //       (tolerating a leftover private base error on u) and exact 0-diff (oe.n_sub == 0 && oe.n_gap == 0 &&
    //       oe.n_psv_dis == 0) on the direct bridge v1 -> v2,
    //   (3) geometric full-read span ovl(v1, u) + ovl(u, v2) >= rle_len(u), and
    //   (4) Myers transitive-triangle identity |ex(v1->u) + ex(u->v2) - ex(v1->v2)| <= kSpanTriFuzz (16)
    //       (algebraically RC-symmetric; prevents shifted tandem alpha-sat/monomer edges from collapsing u).
    {
        constexpr int32_t kSpanTriFuzz = 16; // RLE end-clip slack (<< 171 bp alpha-sat monomer ~128 RLE)
        size_t n_thin = 0;
        for (uint32_t u = 0; u < N; ++u) {
            if (!res.is_contained[u] && u < read_thinned.size() && read_thinned[u]) ++n_thin;
        }
        if (n_thin > 0) {
            struct IdxEdge {
                uint64_t key;
                int32_t ex_f;
                bool operator<(const IdxEdge& o) const noexcept {
                    return (key != o.key) ? (key < o.key) : (ex_f < o.ex_f);
                }
                bool operator==(const IdxEdge& o) const noexcept { return key == o.key && ex_f == o.ex_f; }
            };
            struct ThinNb { uint32_t node; int32_t ovl_l; int32_t ex_f; };
            std::vector<IdxEdge> idx_edges;
            std::vector<std::vector<ThinNb>> thin_in(N), thin_out(N);
            std::vector<uint8_t> touches_le_sk(N, 0u);
            for (const auto& oe : all_dov) {
                if (res.is_contained[oe.u] || res.is_contained[oe.v]) continue;
                if (res.med_kmer_occ[oe.v] <= (float)idx_soft_keep) touches_le_sk[oe.u] = 1u;
                if (res.med_kmer_occ[oe.u] <= (float)idx_soft_keep) touches_le_sk[oe.v] = 1u;
                if (oe.n_psv_dis != 0) continue;
                const bool tu = (oe.u < read_thinned.size() && read_thinned[oe.u]);
                const bool tv = (oe.v < read_thinned.size() && read_thinned[oe.v]);
                if (!tu && !tv && (oe.n_sub != 0 || oe.n_gap != 0)) continue;
                uint32_t oa = 0, ob = 0;
                int32_t ex_f = 0, ovl_l = 0;
                if (!orient_dov(oe, oa, ob, ex_f, ovl_l)) continue;
                const int32_t sh_f = (int32_t)store.meta[oa >> 1].rle_len + ex_f - (int32_t)store.meta[ob >> 1].rle_len;
                if (!tu && !tv) {
                    idx_edges.push_back({((uint64_t)oa << 32) | (uint64_t)ob, ex_f});
                    idx_edges.push_back({((uint64_t)(ob ^ 1u) << 32) | (uint64_t)(oa ^ 1u), sh_f});
                } else if (tu != tv) {
                    const uint32_t pairs[2][2] = {{oa, ob}, {ob ^ 1u, oa ^ 1u}};
                    const int32_t exs[2] = {ex_f, sh_f};
                    for (int p = 0; p < 2; ++p) {
                        const uint32_t a = pairs[p][0], b = pairs[p][1];
                        if ((a & 1u) == 0u && read_thinned[a >> 1] && !read_thinned[b >> 1]) {
                            thin_out[a >> 1].push_back({b, ovl_l, exs[p]});
                        }
                        if ((b & 1u) == 0u && read_thinned[b >> 1] && !read_thinned[a >> 1]) {
                            thin_in[b >> 1].push_back({a, ovl_l, exs[p]});
                        }
                    }
                }
            }
            std::sort(idx_edges.begin(), idx_edges.end());
            idx_edges.erase(std::unique(idx_edges.begin(), idx_edges.end()), idx_edges.end());
            std::vector<uint8_t> has_rep(N, 0u);
            for (const auto& rp : global_rej) {
                if (rp.lo < N && rp.hi < N &&
                    res.med_kmer_occ[rp.lo] > (float)idx_soft_keep &&
                    res.med_kmer_occ[rp.hi] > (float)idx_soft_keep) {
                    has_rep[rp.lo] = 1u;
                    has_rep[rp.hi] = 1u;
                }
            }
            uint64_t n_thin_cont = 0;
            for (uint32_t u = 0; u < N; ++u) {
                if (res.is_contained[u] || !read_thinned[u] || has_rep[u] ||
                    touches_le_sk[u] || res.med_kmer_occ[u] <= (float)idx_soft_keep) continue;
                const auto& ins = thin_in[u];
                const auto& outs = thin_out[u];
                if (ins.empty() || outs.empty()) continue;
                const int32_t Lu = (int32_t)store.meta[u].rle_len;
                bool bridged = false;
                for (const auto& nb_in : ins) {
                    for (const auto& nb_out : outs) {
                        if ((nb_in.node >> 1) == (nb_out.node >> 1)) continue;
                        if (nb_in.ovl_l + nb_out.ovl_l < Lu) continue;
                        const uint64_t key = ((uint64_t)nb_in.node << 32) | (uint64_t)nb_out.node;
                        const int64_t tri_ex = (int64_t)nb_in.ex_f + (int64_t)nb_out.ex_f;
                        auto it = std::lower_bound(idx_edges.begin(), idx_edges.end(), IdxEdge{key, INT32_MIN});
                        for (; it != idx_edges.end() && it->key == key; ++it) {
                            if (std::llabs(tri_ex - (int64_t)it->ex_f) <= (int64_t)kSpanTriFuzz) {
                                bridged = true;
                                break;
                            }
                        }
                        if (bridged) break;
                    }
                    if (bridged) break;
                }
                if (bridged) {
                    res.is_contained[u] = 1u;
                    ++n_thin_cont;
                }
            }
            if (n_thin_cont > 0) {
                std::cerr << "[CARINA-V10-OVL] Thinned-read 2-read containment: marked " << n_thin_cont
                          << "/" << n_thin << " index-thinned reads spanned by exact Myers triangles\n";
            }
        }
    }

    // Where reads are deep a read has been compared only with some of those that contain it. It is in all that contain these as well,
    // unless it contradicts them: so all reads of the graph are found that hold it. Longest first, those of its containers are known.
    {
        std::vector<Place> held, all;
        std::vector<std::pair<size_t, size_t>> of(N, {0, 0});
        std::vector<uint32_t> dir_stamp(N, 0u), ind_slot(N, UINT32_MAX);
        std::vector<uint32_t> ind_touched;
        uint32_t stamp = 0u;
        for (const uint32_t u : order) {
            if (!res.is_contained[u]) continue;
            if (++stamp == 0u) { std::fill(dir_stamp.begin(), dir_stamp.end(), 0u); stamp = 1u; }
            all.clear();
            for (size_t k = cont_off[u]; k < cont_off[(size_t)u + 1]; ++k) {
                if (!res.is_contained[places[k].in >> 1]) {
                    all.push_back(places[k]);
                    dir_stamp[places[k].in >> 1] = stamp;
                }
            }
            const size_t direct = all.size();
            const int32_t half = (int32_t)store.meta[u].rle_len / 2;
            auto off_centre = [&](const Place& p) noexcept { return std::abs(2 * ((p.in & 1u) ? p.at - half : p.at + half) - (int32_t)store.meta[p.in >> 1].rle_len); };
            ind_touched.clear();
            for (size_t k = cont_off[u]; k < cont_off[(size_t)u + 1]; ++k) {
                const Place& p = places[k];
                if (!res.is_contained[p.in >> 1]) continue;
                for (size_t h = of[p.in >> 1].first; h < of[p.in >> 1].second; ++h) {
                    const Place cand{held[h].in ^ (p.in & 1u), (held[h].in & 1u) ? held[h].at - p.at : held[h].at + p.at};
                    const uint32_t nc = cand.in >> 1;
                    if (dir_stamp[nc] == stamp) continue;
                    const uint32_t sl = ind_slot[nc];
                    if (sl == UINT32_MAX) {
                        ind_slot[nc] = (uint32_t)all.size();
                        ind_touched.push_back(nc);
                        all.push_back(cand);
                    } else {
                        const Place& cur = all[sl];
                        if (std::tuple(off_centre(cand), cand.in, cand.at) < std::tuple(off_centre(cur), cur.in, cur.at)) {
                            all[sl] = cand;
                        }
                    }
                }
            }
            for (uint32_t nc : ind_touched) ind_slot[nc] = UINT32_MAX;
            auto by_read = [](const Place& a, const Place& b) { return a.in >> 1 < b.in >> 1; };
            std::sort(all.begin(), all.begin() + (std::ptrdiff_t)direct, by_read);
            std::sort(all.begin() + (std::ptrdiff_t)direct, all.end(), by_read);
            of[u].first = held.size();
            for (size_t k = 0; k < direct; ++k) held.push_back(all[k]);
            for (size_t k = direct; k < all.size(); ++k) {
                if (is_pair_globally_rejected(u, all[k].in >> 1)) continue;
                held.push_back(all[k]);
            }
            of[u].second = held.size();
        }
        std::vector<Place>().swap(all);
        std::vector<Place>().swap(places);
        std::vector<uint32_t>().swap(cont_parents_flat);
        std::vector<size_t>().swap(cont_off);
        res.containers.reserve(held.size());
        for (uint32_t u = 0; u < N; ++u) for (size_t h = of[u].first; h < of[u].second; ++h) {
            const int32_t half = (int32_t)store.meta[u].rle_len / 2;
            res.containers.push_back({u, held[h].in >> 1, (uint32_t)std::max(0, (held[h].in & 1u) ? held[h].at - half : held[h].at + half)});
        }
    }
    carina::trim_heap();

    // Emit final active-active dovetails (already canonically sorted & deduplicated).
    res.dovetails.reserve(all_dov.size() / 2 + 1024);
    std::fill(has_out.begin(), has_out.end(), 0u);
    for (const auto& oe : all_dov) {
        if (!res.is_contained[oe.u] && !res.is_contained[oe.v]) {
            res.dovetails.push_back(oe);
            uint32_t oa = 0, ob = 0;
            int32_t ex_f = 0, ovl_l = 0;
            if (orient_dov(oe, oa, ob, ex_f, ovl_l)) {
                has_out[oa] = 1u;
                has_out[ob ^ 1u] = 1u;
            }
        }
    }
    std::vector<OvlEdge>().swap(all_dov);
    {
        std::vector<ListedShare> tmp_listed;
        sp_listed.read_and_release(0, tmp_listed);
        res.listed.reserve(tmp_listed.size());
        for (const ListedShare& x : tmp_listed) if (!res.is_contained[x.end >> 1]) res.listed.push_back(x);
    }
    parallel_sort_det(res.listed, [](const ListedShare& a, const ListedShare& b) { return std::tie(a.end, a.from) < std::tie(b.end, b.from); });

    // Step 3: Strictly dead-end-only, mutual-unique, exact 0-diff short-overlap bridge rescue
    // (150 <= ol < 300 RLE tokens, zero overhang, exact HPC identity, unique-anchor terminal
    // window, non-conflicting). Decodes and indexes ONLY the terminal kShortEndWin RLE tokens
    // of dead-end reads using a compact local canonical K-mer minimizer table so full-corpus
    // idx stays freed before vote/dovetail merging (< 50 MB on 3.1-Gb WGS).
    uint64_t n_short_resc = 0;
    if (k_dead >= 15 && k_dead <= short_min_ovl) {
        std::vector<uint32_t> dead_reads;
        for (uint32_t u = 0; u < N; ++u) {
            if (res.is_contained[u]) continue;
            if (store.meta[u].rle_len <= (uint32_t)short_max_ovl ||
                res.med_kmer_occ[u] > (float)(idx_med_occ * 2ULL) ||
                res.k_loc[u] > 1u) continue;
            const bool ds = (!has_out[2u * u] && tip_unique[2u * u]);
            const bool dp = (!has_out[2u * u + 1u] && tip_unique[2u * u + 1u]);
            if (ds || dp) dead_reads.push_back(u);
        }
        // Normalize each dead end so its outward-facing tip sits at the END of `tail` (len <= kShortEndWin).
        struct DeadEnd {
            uint32_t oa;
            uint32_t rle_len;
            std::string tail;
        };
        struct DeadSeed {
            Key128 key;
            uint64_t hash;
            uint32_t eidx;
            uint16_t pos;
            uint8_t ori;
        };
        std::vector<DeadEnd> dends;
        if (dead_reads.size() >= 2) {
            std::vector<std::vector<DeadEnd>> tl_de((size_t)nt);
            #pragma omp parallel num_threads(nt)
            {
                const int tid = omp_get_thread_num();
                auto& lde = tl_de[(size_t)tid];
                carina::RLESeq RU;
                #pragma omp for schedule(dynamic, 32)
                for (size_t di = 0; di < dead_reads.size(); ++di) {
                    const uint32_t u = dead_reads[di];
                    store.decode_rle(u, RU);
                    const uint32_t Lu = (uint32_t)RU.bases.size();
                    if (Lu <= (uint32_t)short_max_ovl) continue;
                    const uint32_t wlen = std::min<uint32_t>(Lu, (uint32_t)short_end_win);
                    if (!has_out[2u * u] && tip_unique[2u * u]) {
                        lde.push_back({2u * u, Lu, RU.bases.substr(Lu - wlen, wlen)});
                    }
                    if (!has_out[2u * u + 1u] && tip_unique[2u * u + 1u]) {
                        lde.push_back({2u * u + 1u, Lu, carina::revcomp_keep_n(RU.bases.substr(0, wlen))});
                    }
                }
            }
            for (int t = 0; t < nt; ++t) {
                for (auto& de : tl_de[(size_t)t]) dends.push_back(std::move(de));
                std::vector<DeadEnd>().swap(tl_de[(size_t)t]);
            }
            std::sort(dends.begin(), dends.end(), [](const DeadEnd& a, const DeadEnd& b) {
                return a.oa < b.oa;
            });
        }

        if (dends.size() >= 2) {
            // Winnowing window derived from k_dead / kConsensus so every overlap >= short_min_ovl contains >= 2*kConsensus windows.
            const int dead_w = std::max(1, k_dead / (int)kConsensus);
            std::vector<std::vector<DeadSeed>> tl_ds((size_t)nt);
            #pragma omp parallel num_threads(nt)
            {
                const int tid = omp_get_thread_num();
                auto& lds = tl_ds[(size_t)tid];
                struct Dq { uint64_t h; Key128 k; uint16_t p; uint8_t o; };
                const int cap = dead_w + 2;
                std::vector<Dq> dq((size_t)cap);
                #pragma omp for schedule(dynamic, 32)
                for (size_t ei = 0; ei < dends.size(); ++ei) {
                    const std::string& s = dends[ei].tail;
                    const int n = (int)s.size();
                    if (n < k_dead) continue;
                    const int n_km = n - k_dead + 1;
                    const int eff_w = std::min(dead_w, n_km);
                    int hd = 0, tl = 0;
                    uint16_t last_p = UINT16_MAX;
                    RollingKmer128 rk(k_dead);
                    for (int i = 0; i < n; ++i) {
                        rk.push((uint64_t)carina::base2code(s[(size_t)i]) & 3ULL);
                        if (i < k_dead - 1) continue;
                        const uint16_t p = (uint16_t)(i - k_dead + 1);
                        Key128 ck; uint8_t ori = 0;
                        rk.canonical(ck, ori);
                        const uint64_t h = mix_key128(ck);
                        while (hd != tl && (int)dq[hd].p + eff_w <= (int)p) {
                            hd = (hd + 1 == cap) ? 0 : (hd + 1);
                        }
                        while (hd != tl) {
                            const int bk = (tl == 0) ? (cap - 1) : (tl - 1);
                            if (h < dq[bk].h || (h == dq[bk].h && ck < dq[bk].k)) tl = bk;
                            else break;
                        }
                        dq[tl] = {h, ck, p, ori};
                        tl = (tl + 1 == cap) ? 0 : (tl + 1);
                        if ((int)p >= eff_w - 1 && dq[hd].p != last_p) {
                            lds.push_back({dq[hd].k, dq[hd].h, (uint32_t)ei, dq[hd].p, dq[hd].o});
                            last_p = dq[hd].p;
                        }
                    }
                }
            }
            size_t tot_ds = 0;
            for (int t = 0; t < nt; ++t) tot_ds += tl_ds[(size_t)t].size();
            std::vector<DeadSeed> dseeds;
            dseeds.reserve(tot_ds);
            for (int t = 0; t < nt; ++t) {
                dseeds.insert(dseeds.end(), tl_ds[(size_t)t].begin(), tl_ds[(size_t)t].end());
                std::vector<DeadSeed>().swap(tl_ds[(size_t)t]);
            }
            std::sort(dseeds.begin(), dseeds.end(), [](const DeadSeed& a, const DeadSeed& b) {
                if (a.key != b.key) return a.key < b.key;
                if (a.eidx != b.eidx) return a.eidx < b.eidx;
                if (a.pos != b.pos) return a.pos < b.pos;
                return a.ori < b.ori;
            });

            auto comp_base = [](char c) noexcept -> char {
                switch (c) {
                    case 'A': return 'T';
                    case 'C': return 'G';
                    case 'G': return 'C';
                    case 'T': return 'A';
                    default:  return 'N';
                }
            };
            const size_t max_dead_key_occ = 2u * (size_t)kConsensus; // at most diploid alleles x kConsensus dead-end tips at a coverage gap
            struct ShortCand { uint32_t oa, ob_rev; int32_t ol; OvlEdge oe; };
            std::vector<ShortCand> scands;
            for (size_t i = 0; i < dseeds.size(); ) {
                size_t j = i + 1;
                while (j < dseeds.size() && dseeds[j].key == dseeds[i].key) ++j;
                if (j - i >= 2 && j - i <= max_dead_key_occ) {
                    for (size_t p = i; p < j; ++p) {
                        for (size_t q = p + 1; q < j; ++q) {
                            const auto& sa = dseeds[p];
                            const auto& sb = dseeds[q];
                            // Outward tail_a suffix matches revcomp(tail_b) prefix iff ori differs.
                            if (sa.eidx == sb.eidx || sa.ori == sb.ori) continue;
                            const auto& da = dends[sa.eidx];
                            const auto& db = dends[sb.eidx];
                            const uint32_t ra = da.oa >> 1, rb = db.oa >> 1;
                            if (ra == rb) continue;
                            const int la = (int)da.tail.size();
                            const int lb = (int)db.tail.size();
                            const int pb_rc = lb - (int)sb.pos - k_dead;
                            const int shift = (int)sa.pos - pb_rc;
                            const int ol = la - shift;
                            if (ol < short_min_ovl || ol >= short_max_ovl || ol > la || ol > lb) continue;
                            if (is_pair_globally_rejected(ra, rb)) continue;
                            bool eq = true;
                            const char* pa_s = da.tail.data() + (la - ol);
                            const char* pb_s = db.tail.data();
                            for (int k = 0; k < ol; ++k) {
                                if (pa_s[k] != comp_base(pb_s[lb - 1 - k])) { eq = false; break; }
                            }
                            if (!eq) continue;
                            uint32_t oa = da.oa, ob_rev = db.oa;
                            int32_t Lu = (int32_t)da.rle_len, Lv = (int32_t)db.rle_len;
                            if ((oa >> 1) > (ob_rev >> 1)) {
                                std::swap(oa, ob_rev);
                                std::swap(Lu, Lv);
                            }
                            const uint32_t u = oa >> 1, v = ob_rev >> 1;
                            const uint32_t u_rev = oa & 1u, v_drev = ob_rev & 1u;
                            OvlEdge oe{};
                            oe.u = u;
                            oe.v = v;
                            oe.score = (float)(w_match_ovl * (double)ol);
                            if (u_rev == 0u) {
                                oe.u_beg = Lu - ol; oe.u_end = Lu;
                                oe.v_beg = 0;       oe.v_end = ol;
                                oe.flags = (v_drev ^ 1u) | 2u;
                            } else {
                                oe.u_beg = 0;       oe.u_end = ol;
                                oe.v_beg = Lv - ol; oe.v_end = Lv;
                                oe.flags = v_drev;
                            }
                            scands.push_back({oa, ob_rev, (int32_t)ol, oe});
                        }
                    }
                }
                i = j;
            }
            std::vector<DeadSeed>().swap(dseeds);
            std::sort(scands.begin(), scands.end(), [](const ShortCand& a, const ShortCand& b) {
                if (a.oa != b.oa) return a.oa < b.oa;
                if (a.ob_rev != b.ob_rev) return a.ob_rev < b.ob_rev;
                if (a.ol != b.ol) return a.ol > b.ol;
                return a.oe.flags < b.oe.flags;
            });
            scands.erase(std::unique(scands.begin(), scands.end(), [](const ShortCand& a, const ShortCand& b) {
                return a.oa == b.oa && a.ob_rev == b.ob_rev;
            }), scands.end());
            std::vector<uint32_t> deg_end((size_t)2u * N, 0u);
            for (const auto& sc : scands) { deg_end[sc.oa]++; deg_end[sc.ob_rev]++; }
            for (const auto& sc : scands) {
                if (deg_end[sc.oa] == 1u && deg_end[sc.ob_rev] == 1u) {
                    res.dovetails.push_back(sc.oe);
                    ++n_short_resc;
                }
            }
            if (n_short_resc > 0ULL) {
                std::sort(res.dovetails.begin(), res.dovetails.end(), ovl_edge_less);
                res.dovetails.erase(std::unique(res.dovetails.begin(), res.dovetails.end(), ovl_edge_same_key),
                                    res.dovetails.end());
            }
        }
    }
    std::vector<uint8_t>().swap(tip_unique);
    res.dovetails.shrink_to_fit();

    // Retain repulsive couplings between final non-contained reads: two versions of one sequence
    // (only pairs with a rejected diagonal and NO accepted diagonal).
    res.repulsive_pairs.reserve(global_rej.size() / 4 + 256);
    for (const auto& gr : global_rej) {
        if (!gr.along || res.is_contained[gr.lo] || res.is_contained[gr.hi]) continue;
        res.repulsive_pairs.push_back({gr.lo, gr.hi, (float)std::max(-30.0f, std::min(gr.worst_llr, -3.0f)), gr.place});
    }
    res.repulsive_pairs.shrink_to_fit();
    std::vector<PairRej>().swap(global_rej);

    uint64_t n_nc = 0;
    for (uint32_t u = 0; u < N; ++u) if (!res.is_contained[u]) ++n_nc;
    res.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[CARINA-V10-OVL] Done in " << std::fixed << std::setprecision(2) << res.wall_s
              << "s | non_cont=" << n_nc << " cont_resc=" << res.n_cont_rescued
              << " dovetails=" << res.dovetails.size()
              << " repulsive=" << res.repulsive_pairs.size()
              << " cross_cut=" << res.n_cross_cut
              << " short_resc=" << n_short_resc << "\n";
    return res;
}

} // namespace carina::v10
