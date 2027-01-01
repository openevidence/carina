#pragma once

#include "carina/v10/hap_ec.hpp"
#include "carina/v10/hpc_seed.hpp"
#include "carina/v10/read_errors.hpp"
#include "carina/v10/read_placements.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <unistd.h>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace carina::v10 {

// =============================================================================
// A consensus that explains what the reads show
//
// Reads are compared as runs of equal bases. A read that lost the one base between two equal ones shows a longer run instead, and
// in runs two are gone; in a short repeat the alignment puts such a gap at the same end whichever base was lost. So reads that each
// lost another base of a few agree that two are missing, and a vote run by run leaves what no read has. So it does where reads err in
// many ways. Where many reads differ, all that they show there is therefore compared as a whole, and of the versions that reads show
// that one is taken under which all that is shown is most likely. How likely reads are to show this for that is learned from all
// places of the kind (read_errors.hpp). Which versions are right is not known then, so both are found in turn, beginning with errors
// that are as likely everywhere.
// =============================================================================
// Reads of one kind err alike. Long ones are found by few seeds, and an alignment of theirs has at least 300 runs. Short ones (of a
// sequencer that reads short fragments, but more exactly) have to fit over two thirds of their length.
struct ReadKind {
    const carina_ext::PackedReadStore* reads = nullptr;
    double eps_hpc = 0.0; // errors per run
    bool is_short = false;
    int shortest(uint32_t rle_len) const { return is_short ? (int)(2u * rle_len / 3u) : 300; }
    HpcSeedParams seeds(uint64_t contig_runs) const {
        HpcSeedParams sp = calibrate_hpc_seed(contig_runs * 20ULL, eps_hpc, 31, WordChance(), contig_runs);
        if (is_short) sp.W = std::min(sp.W, 17); // several in every read
        return sp;
    }
};

namespace detail {

struct VersionPlace { uint32_t cid = 0; int32_t beg = 0, end = 0; }; // runs of the contig
// What a read has there; and ln of the odds that it is from there: as the contigs are now, and if nothing were known of what it and they
// have just there. `mol_hash` identifies the aligned molecule on +contig (independent of read order and FASTQ strand).
struct ShownVersion {
    uint64_t mol_hash = 0;
    uint32_t place = 0, off = 0, len = 0;
    uint16_t tid = 0, kind = 0;
    float now = HUGE_VALF, around = HUGE_VALF;
};

static inline uint64_t placement_mol_hash(uint32_t cid, const carina_ext::FastAln& aln, const carina::RLESeq& R) noexcept {
    uint64_t h = carina::splitmix64(((uint64_t)cid << 32) ^ (uint64_t)(uint32_t)aln.u_beg);
    h = carina::splitmix64(h ^ (((uint64_t)(uint32_t)aln.u_end << 32) | (uint64_t)(uint32_t)(aln.v_end - aln.v_beg)));
    const int32_t vb = std::max<int32_t>(0, aln.v_beg), ve = std::min<int32_t>((int32_t)R.bases.size(), aln.v_end);
    uint64_t fnv = 14695981039346656037ULL;
    for (int32_t k = vb; k < ve; ++k) {
        fnv ^= (uint64_t)(uint8_t)R.bases[(size_t)k] | ((uint64_t)R.runs[(size_t)k] << 8);
        fnv *= 1099511628211ULL;
    }
    return carina::splitmix64(h ^ fnv) | 1ULL;
}

static inline bool same_rle_bases(std::string_view a, std::string_view b) noexcept {
    size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        if (a[i] != b[j]) return false;
        const char ca = a[i];
        while (i < a.size() && a[i] == ca) ++i;
        while (j < b.size() && b[j] == ca) ++j;
    }
    return i == a.size() && j == b.size();
}

// How many of the reads that show one version are from here? Each with the chance that it is, as the contigs are now. But where a copy
// of a repeat is wrong, all its reads fit the other copies better, and none is left to tell. So if there are fewer than lie over the
// contig elsewhere, or than what is around the place says, the chances of all are raised until there are as many.
template <class Reads> // of one place and kind
double raised_until(const Reads& reads, double enough) {
    double expected = 0.0, highest = 0.0;
    auto chance = [](double odds) { return 1.0 / (1.0 + std::exp(-odds)); };
    for (const ShownVersion& r : reads) { expected += chance((double)r.around); highest = std::max(highest, -(double)r.now); }
    enough = std::min(enough, expected);
    auto too_few = [&](double by) { double sum = 0.0; for (const ShownVersion& r : reads) sum += chance((double)r.now + by); return sum < enough; };
    if (!too_few(0.0)) return 0.0;
    double least = 0.0, most = std::min(highest, 1000.0) + 40.0;
    for (int step = 0; step < 40; ++step) { const double x = 0.5 * (least + most); (too_few(x) ? least : most) = x; }
    return most;
}

// Where one read differs from the contig, with two equal runs on either side: `n` bases of the contig from `at` on, `m` of the read.
struct Difference {
    static constexpr size_t kLongest = 48;
    std::array<uint64_t, 2> seq_w{};
    uint64_t mol_hash = 0;
    uint32_t cid = 0, at = 0, mol_id = 0;
    uint8_t n = 0, m = 0;
    static inline uint64_t enc_base(char c) noexcept {
        switch (c) {
            case 'C': case 'c': return 1ULL;
            case 'G': case 'g': return 2ULL;
            case 'T': case 't': return 3ULL;
            default: return 0ULL;
        }
    }
    inline void clear_seq() noexcept { seq_w = {0ULL, 0ULL}; }
    inline void set_base(size_t i, char c) noexcept {
        const uint64_t code = enc_base(c);
        const size_t wi = i >> 5;
        const unsigned sh = (unsigned)((31u - (i & 31u)) * 2u);
        seq_w[wi] = (seq_w[wi] & ~(3ULL << sh)) | (code << sh);
    }
    inline char base_at(size_t i) const noexcept {
        static constexpr char kDec[4] = {'A', 'C', 'G', 'T'};
        const unsigned sh = (unsigned)((31u - (i & 31u)) * 2u);
        return kDec[(seq_w[i >> 5] >> sh) & 3ULL];
    }
    inline void unpack_to(std::array<char, kLongest>& buf) const noexcept {
        for (size_t i = 0; i < m; ++i) buf[i] = base_at(i);
    }
};

// Aligns every read with the contigs it fits. visit(read, its runs, those of its other strand, placements, alignments, odds). A read
// of which no part is `wanted`(contig, first run, last run) is left out.
struct PlacedRead { uint32_t cid = 0; uint8_t rc = 0; carina_ext::FastAln aln; };
template <class Wanted, class Visit>
void place_reads(const std::vector<carina::RLESeq>& contigs, const HpcIndex& idx, const ReadKind& kind,
                 const std::vector<uint8_t>* contig_hap, double total, [[maybe_unused]] int n_threads, const Wanted& wanted, const Visit& visit,
                 const std::vector<uint32_t>* subset_rids = nullptr) {
    const carina_ext::PackedReadStore& reads = *kind.reads;
    const double eps_hpc = kind.eps_hpc;
    const carina_ext::ReadWindows pages(reads, 64, subset_rids);
    #pragma omp parallel num_threads(n_threads)
    {
        struct Group { uint64_t weight; uint32_t cid; uint8_t rc; size_t beg, end; };
        carina::RLESeq fwd, rev;
        std::vector<HpcMin> mins;
        HitAxes hits;
        std::vector<Group> groups;
        std::vector<std::pair<int32_t, int32_t>> anc;
        std::vector<PlacedRead> placed;
        std::vector<ReadPlacement> from_there;
        PlacementOdds from;
        carina_ext::AlnScratch sc;
        carina_ext::PolGotohScratch gs;
        #pragma omp for schedule(dynamic)
        for (size_t b = 0; b < pages.size(); ++b) for (const uint32_t rid : pages[b]) {
            if (reads.meta[rid].rle_len < (kind.is_short ? (uint32_t)idx.K : 200u)) continue;
            reads.decode_rle(rid, fwd);
            const int L = (int)fwd.bases.size();
            idx.extract_minimizers(fwd.bases, mins);
            hits.clear();
            for (size_t mi = 0; mi < mins.size(); ++mi) {
                if (mi + 12u < mins.size()) idx.prefetch_span(mins[mi + 12u].hash);
                const auto& m = mins[mi];
                const auto* ke = idx.find_span(m.key, m.hash);
                if (!ke) continue;
                for (uint32_t j = 0; j < ke->len; ++j) {
                    const uint64_t val = idx.postings[(size_t)(ke->beg + j)];
                    const uint8_t rc = (m.ori != HpcIndex::unpack_ori(val)) ? 1u : 0u;
                    hits.push_back(WeightedHit::make(HpcIndex::unpack_rid(val), rc, (int32_t)HpcIndex::unpack_pos(val), rc ? (L - (int32_t)m.pos - idx.K) : (int32_t)m.pos, ke->raw_occ));
                }
            }
            hits.sort();
            groups.clear();
            const uint32_t max_dg = (uint32_t)std::max(128, std::min(1000, (int)std::ceil(4.0 * eps_hpc * (double)L) + 128));
            for (size_t i = 0; i < hits.size(); ) {
                const auto g = hits.gather(i, max_dg);
                if (g.count >= (kind.is_short ? 2u : 3u)) groups.push_back({g.sum, hits[i].v(), hits[i].rc(), i, g.end});
                i = g.end;
            }
            std::sort(groups.begin(), groups.end(), [](const Group& a, const Group& b) { return a.weight != b.weight ? a.weight > b.weight : std::tie(a.cid, a.rc, a.beg) < std::tie(b.cid, b.rc, b.beg); });
            if (groups.size() > 8) groups.resize(8);
            if (std::none_of(groups.begin(), groups.end(), [&](const Group& g) {
                    const auto [lo, hi] = hits.bounds(g.beg, g.end);
                    return wanted(g.cid, lo.first - lo.second - (int32_t)max_dg, hi.first + L - hi.second + (int32_t)max_dg);
                })) continue;
            placed.clear();
            from_there.clear();
            bool have_rev = false;
            for (const auto& g : groups) {
                if (!placed.empty() && g.weight * 3ULL < groups[0].weight &&
                    placed[0].aln.v_end - placed[0].aln.v_beg >= (L * 9) / 10 &&
                    placed[0].aln.ident >= 1.0 - 2.0 * eps_hpc - 0.005) break;
                if (g.rc && !have_rev) { reads.decode_rle_rc(rid, rev); have_rev = true; }
                const auto& R = g.rc ? rev : fwd;
                hits.expand(g.beg, g.end, anc);
                carina_ext::FastAln aln;
                if (!carina_ext::pol_align_rle_pair(contigs[g.cid], R, anc, idx.K, kind.shortest((uint32_t)L), eps_hpc * 4.0 + 0.025, aln, sc, gs)) continue;
                ReadPlacement there;
                const uint8_t rh = reads.meta[rid].trio_hap, ch = contig_hap ? (*contig_hap)[g.cid] : 0u;
                if (rh != 0u && (ch == 1u || ch == 2u)) there.prior = ch == rh ? 8.0 : -8.0;
                there.add(contigs[g.cid], 0, R, g.rc != 0u, aln);
                from_there.push_back(std::move(there));
                placed.push_back({g.cid, g.rc, std::move(aln)});
            }
            if (placed.empty()) continue;
            from.judge(from_there, total, eps_hpc);
            visit(rid, fwd, rev, placed, from_there, from);
        }
    }
}

// Which version is right at every place, and how reads of every kind err.
// When molecule observations (`mol_obs` / `mol_hash != 0`) are supplied, each sequenced molecule's physical
// pore translocation direction (+contig vs -contig) is inferred unsupervised via Leave-One-Out Bayesian EM
// from its context-dependent error profile alone (zero FASTQ strand labels -> bit-exact under read shuffle & 50%-RC).
class VersionLaw {
public:
    static constexpr size_t kKinds = 2; // long reads and short ones
    struct Shown { uint32_t version = 0, kind = 0; double reads = 0.0; }; // so many reads of one kind from here show this version
    struct MolObs { uint32_t mol_id = 0; uint16_t weight_q16 = 0; uint8_t version = 0, kind = 0; double weight() const noexcept { return (double)weight_q16 * (1.0 / 65535.0); } };
    struct Place {
        std::string before, behind;         // bases of the contig on either side, as many as matter to errors
        std::vector<std::string> versions;  // the present one comes first
        std::vector<Shown> shown;           // every version and kind once
        size_t right = 0;                   // the version found to be the right one
        bool run_only = false;              // true iff all candidate versions share the same RLE base sequence
        std::vector<MolObs> mol_obs{};      // optional per-molecule observations for latent pore-strand EM
    };
    // What reads of one kind show where they agree: their differences that lie in none of the places, by thread, and how many reads
    // lie over every context there. One of `every` reads was looked at for them. `depth`: reads over a place.
    struct Elsewhere {
        std::vector<std::vector<Difference>> differences;
        ReadErrors::Counts over;
        double every = 1.0, depth = 0.0;
    };

    template <class Contigs>
    void judge(std::vector<Place>& places, std::vector<Elsewhere> kinds, const Contigs& contigs, int n_threads,
               size_t n_molecules = 0, const uint8_t* mol_tie = nullptr) {
        errors.assign(kinds.size(), ReadErrors());
        for (Place& at : places) {
            bool ro = at.versions.size() > 1;
            for (size_t v = 1; ro && v < at.versions.size(); ++v) ro = same_rle_bases(at.versions[0], at.versions[v]);
            at.run_only = ro;
        }
        const bool use_latent_strand = (n_molecules > 0 && mol_tie != nullptr);
        std::vector<std::vector<std::string>> all_rc_vers;
        if (use_latent_strand) {
            all_rc_vers.resize(places.size());
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 64)
            for (size_t p = 0; p < places.size(); ++p) {
                Place& at = places[p];
                all_rc_vers[p].resize(at.versions.size());
                for (size_t v = 0; v < at.versions.size(); ++v) all_rc_vers[p][v] = carina::revcomp(at.versions[v]);
                if (at.mol_obs.size() > 1u) {
                    // Order molecule observations by descending version support so early-exit pruning
                    // (odds[c] < most - 40) fires after the 1-2 dominant versions with identical sums.
                    std::vector<double> vreads(at.versions.size(), 0.0);
                    for (const Shown& r : at.shown) vreads[r.version] += r.reads;
                    std::stable_sort(at.mol_obs.begin(), at.mol_obs.end(), [&](const MolObs& a, const MolObs& b) {
                        if (vreads[a.version] != vreads[b.version]) return vreads[a.version] > vreads[b.version];
                        return std::tie(a.version, a.kind) < std::tie(b.version, b.kind);
                    });
                }
            }
        }
        std::vector<double> mol_llr(use_latent_strand ? n_molecules : 0, 0.0);
        // Double-stranded background context denominator outside `places`: half +contig molecules, half -contig molecules.
        std::vector<ReadErrors::Counts> over_ds;
        if (use_latent_strand) {
            over_ds.resize(kinds.size());
            for (size_t kind = 0; kind < kinds.size(); ++kind) {
                const auto& src = kinds[kind].over;
                auto& dst = over_ds[kind];
                for (uint32_t c = 0; c < ReadErrors::kBases; ++c) {
                    const uint32_t rc = ReadErrors::revcomp_context(c, 2 * ReadErrors::kBeside + 1);
                    const int64_t half = src.bases[c] / 2;
                    dst.bases[c] += src.bases[c] - half;
                    dst.bases[rc] += half;
                }
                for (uint32_t g = 0; g < ReadErrors::kGaps; ++g) {
                    const uint32_t rcg = ReadErrors::revcomp_context(g, 2 * ReadErrors::kBeside);
                    const int64_t half = src.gaps[g] / 2;
                    dst.gaps[g] += src.gaps[g] - half;
                    dst.gaps[rcg] += half;
                }
            }
        }

        static constexpr size_t kDetBlocks = 64u;
        static constexpr size_t kRcWinCap = Difference::kLongest + 2u * (size_t)ReadErrors::kBeside + 16u;
        static constexpr size_t kRcSvCap = Difference::kLongest + 16u;
        // Canonicalize differences inside judge() into 64 (cid, at)-hashed buckets IN PLACE (ZERO 2x merge buffer,
        // and kinds[k].differences stays populated for BOTH update_mol_llr & freeze_error_tables!).
        auto diff_bkt = [](const Difference& d) noexcept -> size_t {
            const uint64_t h = ((uint64_t)d.cid * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)d.at * 0xbf58476d1ce4e5b9ULL);
            return (size_t)((h * 0x94d049bb133111ebULL) >> 58);
        };
        for (size_t k = 0; k < kinds.size(); ++k) {
            auto cmp_d = [](const Difference& a, const Difference& b) {
                if (a.cid != b.cid) return a.cid < b.cid;
                if (a.at != b.at) return a.at < b.at;
                if (a.n != b.n) return a.n < b.n;
                if (a.m != b.m) return a.m < b.m;
                if (a.seq_w != b.seq_w) return a.seq_w < b.seq_w;
                if (a.mol_hash != b.mol_hash) return a.mol_hash < b.mol_hash;
                return a.mol_id < b.mol_id;
            };
            auto& dvs = kinds[k].differences;
            [[maybe_unused]] const int st = std::min(std::max(1, n_threads), 16);
            std::array<size_t, kDetBlocks> b_sz{};
            for (const auto& dv : dvs) for (const auto& d : dv) ++b_sz[diff_bkt(d)];
            std::vector<std::vector<Difference>> bkts(kDetBlocks);
            for (size_t b = 0; b < kDetBlocks; ++b) bkts[b].reserve(b_sz[b]);
            for (size_t i = dvs.size(); i-- > 0; ) {
                for (const auto& d : dvs[i]) bkts[diff_bkt(d)].push_back(d);
                std::vector<Difference>().swap(dvs[i]);
            }
            dvs = std::move(bkts);
            #pragma omp parallel for num_threads(st) schedule(dynamic, 1)
            for (size_t b = 0; b < kDetBlocks; ++b) std::sort(dvs[b].begin(), dvs[b].end(), cmp_d);
        }
        std::vector<ReadErrors::Counts> counts(kDetBlocks);
        // Every version that reads of a kind show at a place, once: put(version, plus, minus).
        auto each_version = [&](const Place& at, const std::vector<std::string>& rc_vers, size_t kind, std::vector<uint32_t>& mark, uint32_t stamp, const Around& plus, const Around& minus, ReadErrors::Scratch& wp, ReadErrors::Scratch& wm, const auto& put) {
            Asked some;
            for (const MolObs& o : at.mol_obs) {
                if (o.kind != kind || mark[o.version] == stamp) continue;
                mark[o.version] = stamp;
                some.add(o.version, o.kind, at.versions[o.version], &rc_vers[o.version]);
                if (some.full()) some.work_out(errors, plus, minus, wp, wm, put);
            }
            some.work_out(errors, plus, minus, wp, wm, put);
        };
        auto learn = [&](bool by_context, bool strand_specific) {
            for (size_t kind = 0; kind < kinds.size(); ++kind) {
                const Elsewhere& there = kinds[kind];
                const size_t np_tot = places.size();
                #pragma omp parallel num_threads(n_threads)
                {
                    ReadErrors::Scratch w, wm;
                    std::vector<double> lp_v, lm_v, rp_v, rm_v;
                    std::vector<uint32_t> ver_mark;
                    uint32_t stamp = 0;
                    #pragma omp for schedule(dynamic, 1)
                    for (size_t blk = 0; blk < kDetBlocks; ++blk) {
                        auto& n = counts[blk];
                        n = ReadErrors::Counts();
                        const auto& dv = there.differences[blk];
                        const size_t di1 = dv.size();
                        for (size_t di = 0; di < di1; ) {
                            {
                                const auto& d0 = dv[di];
                                std::array<char, Difference::kLongest> d0_buf{}; d0.unpack_to(d0_buf);
                                const std::string_view sv(d0_buf.data(), d0.m);
                                if (!strand_specific || d0.mol_hash == 0) {
                                    size_t dj = di + 1u;
                                    while (dj < di1 && (!strand_specific || dv[dj].mol_hash == 0) &&
                                           dv[dj].cid == d0.cid && dv[dj].at == d0.at && dv[dj].n == d0.n && dv[dj].m == d0.m &&
                                           dv[dj].seq_w == d0.seq_w) ++dj;
                                    errors[kind].show(contigs[d0.cid].seq, d0.at, d0.n, sv, w, -HUGE_VAL, &n, 1.0, false, (int64_t)(dj - di));
                                    di = dj;
                                } else {
                                    const size_t beside = (size_t)ReadErrors::kBeside;
                                    const size_t wlen = (size_t)d0.n + 2 * beside;
                                    const std::string_view win(contigs[d0.cid].seq.data() + d0.at - beside, wlen);
                                    char rc_win_buf[kRcWinCap]{}, rc_sv_buf[kRcSvCap]{};
                                    for (size_t bi = 0; bi < wlen; ++bi) rc_win_buf[bi] = carina::comp_base(win[wlen - 1u - bi]);
                                    for (size_t bi = 0; bi < d0.m; ++bi) rc_sv_buf[bi] = carina::comp_base(sv[d0.m - 1u - bi]);
                                    const std::string_view rc_win(rc_win_buf, wlen), rc_sv(rc_sv_buf, d0.m);
                                    const double stray = -HUGE_VAL;
                                    const double lp = errors[kind].show(win, beside, d0.n, sv, w, stray, nullptr);
                                    const double lm = errors[kind].show(rc_win, beside, d0.n, rc_sv, w, stray, nullptr);
                                    double sum_gp = 0.0, sum_gm = 0.0;
                                    size_t dj = di;
                                    while (dj < di1 && dv[dj].mol_hash != 0 &&
                                           dv[dj].cid == d0.cid && dv[dj].at == d0.at && dv[dj].n == d0.n && dv[dj].m == d0.m &&
                                           dv[dj].seq_w == d0.seq_w) {
                                        const double loo = std::clamp(mol_llr[dv[dj].mol_id] - (lp - lm), -30.0, 30.0);
                                        const double pi_p = 1.0 / (1.0 + std::exp(-loo));
                                        const double m = std::max(lp, lm);
                                        const double num_p = pi_p * std::exp(lp - m), num_m = (1.0 - pi_p) * std::exp(lm - m);
                                        const double gp = (num_p + num_m > 0.0) ? num_p / (num_p + num_m) : 0.5;
                                        if (gp > 1e-4) sum_gp += gp;
                                        if (1.0 - gp > 1e-4) sum_gm += (1.0 - gp);
                                        ++dj;
                                    }
                                    if (sum_gp > 0.0) errors[kind].show(win, beside, d0.n, sv, w, stray, &n, sum_gp);
                                    if (sum_gm > 0.0) errors[kind].show(rc_win, beside, d0.n, rc_sv, w, stray, &n, sum_gm);
                                    di = dj;
                                }
                            }
                        }
                        const size_t stride_p = std::max<size_t>(1u, np_tot / 8192u);
                        const double eff_every = there.every / (double)stride_p;
                        const size_t np_str = (np_tot + stride_p - 1u) / stride_p;
                        const size_t s0 = (blk * np_str) / kDetBlocks, s1 = ((blk + 1u) * np_str) / kDetBlocks;
                        for (size_t si = s0; si < s1; ++si) {
                            const size_t p = si * stride_p;
                            const Place& at = places[p];
                            if (!strand_specific || at.mol_obs.empty()) {
                                const Around right_p(at, at.versions[at.right], false);
                                right_p.prepare(w);
                                double all = 0.0;
                                for (const Shown& r : at.shown) if (r.kind == kind) {
                                    all += r.reads;
                                    right_p.show(errors[kind], at.versions[r.version], w, &n, r.reads / eff_every, true);
                                }
                                if (all > 0.0) {
                                    uint32_t c = 0;
                                    for (size_t i = 0; i < right_p.t.size(); ++i) {
                                        c = ReadErrors::extend(c, right_p.t[i]);
                                        if (i >= right_p.beg + ReadErrors::kBeside && i < right_p.beg + right_p.size + ReadErrors::kBeside) n.see(c, all / eff_every);
                                    }
                                }
                            } else {
                                bool any_k = false;
                                for (const MolObs& o : at.mol_obs) if (o.kind == kind) { any_k = true; break; }
                                if (!any_k) continue;
                                const Around right_p(at, at.versions[at.right], false);
                                const Around right_m(at, at.versions[at.right], true);
                                const auto& rc_vers = all_rc_vers[p];
                                const size_t V = at.versions.size();
                                if (lp_v.size() < V) { lp_v.resize(V); lm_v.resize(V); rp_v.resize(V); rm_v.resize(V); ver_mark.resize(V, 0u); }
                                if (++stamp == 0u) { std::fill(ver_mark.begin(), ver_mark.end(), 0u); stamp = 1u; }
                                double all_p = 0.0, all_m = 0.0;
                                right_p.prepare(w);
                                right_m.prepare(wm);
                                each_version(at, rc_vers, kind, ver_mark, stamp, right_p, right_m, w, wm, [&](size_t v, double lp, double lm) { lp_v[v] = lp; lm_v[v] = lm; rp_v[v] = 0.0; rm_v[v] = 0.0; });
                                for (const MolObs& o : at.mol_obs) {
                                    if (o.kind != kind) continue;
                                    const size_t v = o.version;
                                    const double lp = lp_v[v], lm = lm_v[v];
                                    const double loo = std::clamp(mol_llr[o.mol_id] - o.weight() * (lp - lm), -30.0, 30.0);
                                    const double pi_p = 1.0 / (1.0 + std::exp(-loo));
                                    const double m = std::max(lp, lm);
                                    const double np = pi_p * std::exp(lp - m), nm = (1.0 - pi_p) * std::exp(lm - m);
                                    const double gp = (np + nm > 0.0) ? np / (np + nm) : 0.5;
                                    const double ow = o.weight();
                                    rp_v[v] += ow * gp;
                                    rm_v[v] += ow * (1.0 - gp);
                                    all_p += ow * gp;
                                    all_m += ow * (1.0 - gp);
                                }
                                for (size_t v = 0; v < V; ++v) {
                                    if (ver_mark[v] != stamp) continue;
                                    if (rp_v[v] > 1e-4) right_p.show(errors[kind], at.versions[v], w, &n, rp_v[v] / eff_every);
                                    if (rm_v[v] > 1e-4) right_m.show(errors[kind], rc_vers[v], w, &n, rm_v[v] / eff_every);
                                }
                                uint32_t cp = 0, cm = 0;
                                for (size_t i = 0; i < right_p.t.size(); ++i) {
                                    cp = ReadErrors::extend(cp, right_p.t[i]);
                                    if (i >= right_p.beg + ReadErrors::kBeside && i < right_p.beg + right_p.size + ReadErrors::kBeside) n.see(cp, all_p / eff_every);
                                }
                                for (size_t i = 0; i < right_m.t.size(); ++i) {
                                    cm = ReadErrors::extend(cm, right_m.t[i]);
                                    if (i >= right_m.beg + ReadErrors::kBeside && i < right_m.beg + right_m.size + ReadErrors::kBeside) n.see(cm, all_m / eff_every);
                                }
                            }
                        }
                    }
                }
                for (size_t k = 1; k < kDetBlocks; ++k) counts[0] += counts[k];
                counts[0] += strand_specific ? over_ds[kind] : there.over;
                errors[kind].learn(counts[0], there.depth, by_context, strand_specific);
            }
        };

        // Recompute total per-molecule strand log-odds Lambda[mol_id] = sum (L_+ - L_-) across all differences & places.
        auto update_mol_llr = [&]() {
            if (!use_latent_strand) return;
            const int nt = std::max(1, n_threads);
            std::fill(mol_llr.begin(), mol_llr.end(), 0.0);
            std::vector<std::vector<std::pair<uint32_t, float>>> tl_d((size_t)nt);
            for (size_t kind = 0; kind < kinds.size(); ++kind) {
                const Elsewhere& there = kinds[kind];
                #pragma omp parallel num_threads(n_threads)
                {
                    ReadErrors::Scratch w, wm;
                    auto& loc = tl_d[(size_t)omp_get_thread_num()];
                    #pragma omp for schedule(dynamic, 1) nowait
                    for (size_t k = 0; k < there.differences.size(); ++k) {
                        const auto& dv = there.differences[k];
                        for (size_t di = 0; di < dv.size(); ) {
                            const auto& d = dv[di];
                            if (d.mol_hash == 0) { ++di; continue; }
                            const size_t beside = (size_t)ReadErrors::kBeside;
                            const size_t wlen = (size_t)d.n + 2 * beside;
                            const std::string_view win(contigs[d.cid].seq.data() + d.at - beside, wlen);
                            std::array<char, Difference::kLongest> d_buf{}; d.unpack_to(d_buf);
                            const std::string_view sv(d_buf.data(), d.m);
                            char rc_win_buf[kRcWinCap]{}, rc_sv_buf[kRcSvCap]{};
                            for (size_t bi = 0; bi < wlen; ++bi) rc_win_buf[bi] = carina::comp_base(win[wlen - 1u - bi]);
                            for (size_t bi = 0; bi < d.m; ++bi) rc_sv_buf[bi] = carina::comp_base(sv[d.m - 1u - bi]);
                            const double lp = errors[kind].show(win, beside, d.n, sv, w, -HUGE_VAL, nullptr);
                            const double lm = errors[kind].show(std::string_view(rc_win_buf, wlen), beside, d.n, std::string_view(rc_sv_buf, d.m), w, -HUGE_VAL, nullptr);
                            const float dl = (float)(lp - lm);
                            size_t dj = di;
                            while (dj < dv.size() && dv[dj].mol_hash != 0 &&
                                   dv[dj].cid == d.cid && dv[dj].at == d.at && dv[dj].n == d.n && dv[dj].m == d.m &&
                                   dv[dj].seq_w == d.seq_w) {
                                if (dl != 0.0f) loc.push_back({dv[dj].mol_id, dl});
                                ++dj;
                            }
                            di = dj;
                        }
                    }
                    std::vector<float> dv;
                    std::vector<uint32_t> ver_mark;
                    uint32_t stamp = 0;
                    #pragma omp for schedule(dynamic, 16)
                    for (size_t p = 0; p < places.size(); ++p) {
                        const Place& at = places[p];
                        if (at.mol_obs.empty()) continue;
                        bool any_k = false;
                        for (const MolObs& o : at.mol_obs) if (o.kind == kind) { any_k = true; break; }
                        if (!any_k) continue;
                        const Around right_p(at, at.versions[at.right], false);
                        const Around right_m(at, at.versions[at.right], true);
                        const auto& rc_vers = all_rc_vers[p];
                        const size_t V = at.versions.size();
                        if (dv.size() < V) { dv.resize(V); ver_mark.resize(V, 0u); }
                        if (++stamp == 0u) { std::fill(ver_mark.begin(), ver_mark.end(), 0u); stamp = 1u; }
                        right_p.prepare(w);
                        right_m.prepare(wm);
                        each_version(at, rc_vers, kind, ver_mark, stamp, right_p, right_m, w, wm, [&](size_t v, double lp, double lm) { dv[v] = (float)(lp - lm); });
                        for (const MolObs& o : at.mol_obs) {
                            if (o.kind != kind) continue;
                            const size_t v = o.version;
                            if (dv[v] != 0.0f) loc.push_back({o.mol_id, (float)o.weight() * dv[v]});
                        }
                    }
                }
            }
            // Fixed-point int64 accumulation guarantees 100% bit-exact 1t==4t==16t==64t invariance under schedule(dynamic).
            std::vector<int64_t> mol_fp(n_molecules, 0);
            constexpr double kLlrScale = 1048576.0;
            for (auto& loc : tl_d) {
                for (const auto& [mid, dl] : loc) {
                    mol_fp[mid] += std::llround(std::clamp((double)dl, -1e6, 1e6) * kLlrScale);
                }
                std::vector<std::pair<uint32_t, float>>().swap(loc);
            }
            for (size_t m = 0; m < n_molecules; ++m) mol_llr[m] = (double)mol_fp[m] / kLlrScale;
        };

        learn(false, false);
        choose(places, n_threads, false, mol_llr);
        if (!use_latent_strand) {
            learn(true, false);
            std::array<size_t, 2> before_moved{SIZE_MAX, SIZE_MAX};
            for (int round = 1; round < 20; ++round) {
                const size_t moved = choose(places, n_threads, false, mol_llr);
                if (round > 1 && (moved == 0 || (round > 2 && moved >= before_moved[1]))) break;
                before_moved = {moved, before_moved[0]};
                learn(true, false);
            }
            return;
        }

        // Unsupervised coherent pore-strand seeding from the dominant non-palindromic 5-mer error motif (zero FASTQ strand labels).
        learn(true, false);
        const std::vector<ReadErrors> errors_sym = errors;
        {
            std::array<uint32_t, kKinds> m5_plus{}, m5_minus{};
            for (size_t kind = 0; kind < kinds.size(); ++kind) {
                const uint32_t w7 = errors[kind].worst_code();
                const uint32_t c7 = std::min(w7, ReadErrors::revcomp_context(w7, 2 * ReadErrors::kBeside + 1));
                m5_plus[kind] = (c7 >> 2) & 1023u;
                m5_minus[kind] = ReadErrors::revcomp_context(m5_plus[kind], 5);
            }
            auto score_window = [&](std::string_view win, size_t kind) -> double {
                if (win.size() < 5) return 0.0;
                uint32_t c5 = 0;
                double s = 0.0;
                for (size_t i = 0; i < win.size(); ++i) {
                    c5 = ((c5 << 2) | carina::base2code(win[i])) & 1023u;
                    if (i >= 4) {
                        if (c5 == m5_plus[kind]) s += 1.0;
                        else if (c5 == m5_minus[kind]) s -= 1.0;
                    }
                }
                return s;
            };
            for (size_t kind = 0; kind < kinds.size(); ++kind) {
                for (const auto& dv : kinds[kind].differences) for (const auto& d : dv) {
                    if (d.mol_hash == 0) continue;
                    const size_t b0 = d.at >= 2 ? d.at - 2 : 0, b1 = std::min(contigs[d.cid].seq.size(), (size_t)d.at + d.n + 2);
                    mol_llr[d.mol_id] += score_window(std::string_view(contigs[d.cid].seq.data() + b0, b1 - b0), kind);
                }
            }
            for (const Place& at : places) {
                if (at.mol_obs.empty()) continue;
                const std::string t = at.before + at.versions[at.right] + at.behind;
                std::array<double, kKinds> sw{};
                for (size_t k = 0; k < kinds.size(); ++k) sw[k] = score_window(t, k);
                for (const MolObs& o : at.mol_obs) if (o.version != at.right) mol_llr[o.mol_id] += o.weight() * sw[o.kind];
            }
            for (size_t m = 0; m < n_molecules; ++m) if (mol_llr[m] == 0.0) mol_llr[m] = mol_tie[m] ? 0.15 : -0.15;
        }
        learn(true, true);
        update_mol_llr();
        // Zero-constant leave-one-out (LOO) predictive log-likelihood test: keep 2-strand mixture EM
        // strictly when a molecule's LOO strand posterior from other sites improves held-out likelihood
        // over the 1-strand symmetric model (ll_str_loo > ll_sym).
        std::vector<double> pl_sym(places.size(), 0.0), pl_str(places.size(), 0.0);
        #pragma omp parallel num_threads(n_threads)
        {
            ReadErrors::Scratch w;
            std::vector<double> s_sym, s_p, s_m;
            std::vector<uint32_t> mark;
            uint32_t st = 0;
            #pragma omp for schedule(dynamic, 16)
            for (size_t p = 0; p < places.size(); ++p) {
                const Place& at = places[p];
                if (at.mol_obs.empty()) continue;
                const size_t V = at.versions.size(), K = errors.size(), VK = V * K;
                if (s_sym.size() < VK) { s_sym.resize(VK); s_p.resize(VK); s_m.resize(VK); mark.resize(VK, 0u); }
                if (++st == 0u) { std::fill(mark.begin(), mark.end(), 0u); st = 1u; }
                const Around rp(at, at.versions[at.right], false), rm(at, at.versions[at.right], true);
                const auto& rcv = all_rc_vers[p];
                double loc_sym = 0.0, loc_str = 0.0;
                for (const MolObs& o : at.mol_obs) {
                    const size_t idx = (size_t)o.kind * V + (size_t)o.version;
                    if (mark[idx] != st) {
                        mark[idx] = st;
                        s_sym[idx] = rp.show(errors_sym[o.kind], at.versions[o.version], w);
                        s_p[idx]   = rp.show(errors[o.kind], at.versions[o.version], w);
                        s_m[idx]   = rm.show(errors[o.kind], rcv[o.version], w);
                    }
                    const double ow = o.weight();
                    const double lp = s_p[idx], lm = s_m[idx];
                    const double loo = std::clamp(mol_llr[o.mol_id] - ow * (lp - lm), -30.0, 30.0);
                    const double pi_p = 1.0 / (1.0 + std::exp(-loo));
                    const double m = std::max(lp, lm);
                    loc_sym += ow * s_sym[idx];
                    loc_str += ow * (m + std::log(pi_p * std::exp(lp - m) + (1.0 - pi_p) * std::exp(lm - m)));
                }
                pl_sym[p] = loc_sym;
                pl_str[p] = loc_str;
            }
        }
        double ll_sym = 0.0, ll_str_loo = 0.0;
        for (size_t p = 0; p < places.size(); ++p) { ll_sym += pl_sym[p]; ll_str_loo += pl_str[p]; }
        if (!(ll_str_loo > ll_sym)) {
            errors = errors_sym;
            std::array<size_t, 2> before_moved{SIZE_MAX, SIZE_MAX};
            for (int round = 1; round < 20; ++round) {
                const size_t moved = choose(places, n_threads, false, mol_llr);
                if (round > 1 && (moved == 0 || (round > 2 && moved >= before_moved[1]))) break;
                before_moved = {moved, before_moved[0]};
                learn(true, false);
            }
            return;
        }
        std::vector<uint32_t> prev_r1(places.size(), 0u), prev_r2(places.size(), 0u);
        std::array<size_t, 2> before_moved{SIZE_MAX, SIZE_MAX};
        bool errors_frozen = false;
        std::vector<int64_t> base_diff_fp;
        std::vector<std::vector<uint32_t>> p_orders;
        std::vector<std::vector<uint32_t>> p_obs_keys; // sorted unique ((kind << 24) | version) — zero overflow at >=256 versions!
        std::vector<std::vector<uint32_t>> p_obs_slot; // parallel to at.mol_obs: compact slot index into p_obs_keys[p]!
        std::vector<size_t> tbl_off;
        std::vector<float> tbl_lp, tbl_lm;
        constexpr double kLlrScaleF = 1048576.0;

        auto freeze_error_tables = [&]() {
            const int nt_f = std::max(1, n_threads);
            base_diff_fp.assign(n_molecules, 0);
            std::vector<std::vector<std::pair<uint32_t, float>>> tl_bd((size_t)nt_f);
            for (size_t kind = 0; kind < kinds.size(); ++kind) {
                #pragma omp parallel num_threads(n_threads)
                {
                    ReadErrors::Scratch w;
                    auto& loc = tl_bd[(size_t)omp_get_thread_num()];
                    #pragma omp for schedule(dynamic, 1)
                    for (size_t blk = 0; blk < kDetBlocks; ++blk) {
                        const auto& dv = kinds[kind].differences[blk];
                        const size_t di1 = dv.size();
                        for (size_t di = 0; di < di1; ) {
                            const auto& d = dv[di];
                            if (d.mol_hash == 0) { ++di; continue; }
                            const size_t beside = (size_t)ReadErrors::kBeside;
                            const size_t wlen = (size_t)d.n + 2 * beside;
                            const std::string_view win(contigs[d.cid].seq.data() + d.at - beside, wlen);
                            std::array<char, Difference::kLongest> d_buf{}; d.unpack_to(d_buf);
                            const std::string_view sv(d_buf.data(), d.m);
                            char rc_win_buf[kRcWinCap]{}, rc_sv_buf[kRcSvCap]{};
                            for (size_t bi = 0; bi < wlen; ++bi) rc_win_buf[bi] = carina::comp_base(win[wlen - 1u - bi]);
                            for (size_t bi = 0; bi < d.m; ++bi) rc_sv_buf[bi] = carina::comp_base(sv[d.m - 1u - bi]);
                            const double lp = errors[kind].show(win, beside, d.n, sv, w, -HUGE_VAL, nullptr);
                            const double lm = errors[kind].show(std::string_view(rc_win_buf, wlen), beside, d.n, std::string_view(rc_sv_buf, d.m), w, -HUGE_VAL, nullptr);
                            const float dl = (float)(lp - lm);
                            size_t dj = di;
                            while (dj < di1 && dv[dj].mol_hash != 0 &&
                                   dv[dj].cid == d.cid && dv[dj].at == d.at && dv[dj].n == d.n && dv[dj].m == d.m &&
                                   dv[dj].seq_w == d.seq_w) {
                                if (dl != 0.0f) loc.push_back({dv[dj].mol_id, dl});
                                ++dj;
                            }
                            di = dj;
                        }
                    }
                }
            }
            for (const auto& loc : tl_bd) {
                for (const auto& [mid, dl] : loc) base_diff_fp[mid] += std::llround(std::clamp((double)dl, -1e6, 1e6) * kLlrScaleF);
            }
            for (auto& ek : kinds) std::vector<std::vector<Difference>>().swap(ek.differences);
            carina::trim_heap();

            // Compact lazy table over distinct observed (kind, version) pairs (< 20 MB RAM; -40 nat pruned!).
            p_orders.resize(places.size());
            p_obs_keys.resize(places.size());
            p_obs_slot.resize(places.size());
            tbl_off.assign(places.size() + 1u, 0u);
            for (size_t p = 0; p < places.size(); ++p) {
                Place& at = places[p];
                std::sort(at.shown.begin(), at.shown.end(), [&](const Shown& x, const Shown& y) {
                    if (x.reads != y.reads) return x.reads > y.reads;
                    if (x.version != y.version) return at.versions[x.version] < at.versions[y.version];
                    return x.kind < y.kind;
                });
                auto& ord = p_orders[p];
                ord.assign(1u, 0u);
                std::array<size_t, kKinds> taken{};
                for (const Shown& r : at.shown) {
                    if (r.version == 0u || taken[r.kind]++ >= kMostVersions) continue;
                    if (std::find(ord.begin(), ord.end(), r.version) == ord.end()) ord.push_back(r.version);
                }
                auto& ukeys = p_obs_keys[p];
                ukeys.clear();
                if (!at.mol_obs.empty()) {
                    ukeys.reserve(at.mol_obs.size());
                    for (const MolObs& o : at.mol_obs) ukeys.push_back(((uint32_t)o.kind << 24) | (uint32_t)o.version);
                    std::sort(ukeys.begin(), ukeys.end());
                    ukeys.erase(std::unique(ukeys.begin(), ukeys.end()), ukeys.end());
                    auto& slots = p_obs_slot[p];
                    slots.resize(at.mol_obs.size());
                    for (size_t oi = 0; oi < at.mol_obs.size(); ++oi) {
                        const uint32_t kv = ((uint32_t)at.mol_obs[oi].kind << 24) | (uint32_t)at.mol_obs[oi].version;
                        slots[oi] = (uint32_t)(std::lower_bound(ukeys.begin(), ukeys.end(), kv) - ukeys.begin());
                    }
                }
                tbl_off[p + 1u] = tbl_off[p] + ord.size() * ukeys.size();
            }
            const float nan_f = std::numeric_limits<float>::quiet_NaN();
            tbl_lp.assign(tbl_off.back(), nan_f);
            tbl_lm.assign(tbl_off.back(), nan_f);
            errors_frozen = true;
        };

        // The versions that reads show, from the given ones on, if place p were its ci-th candidate: as many as are worked out at once.
        auto eval_frozen_slots = [&](size_t p, size_t ci, size_t n, const auto& slot_of, const Around& hp, const Around& hm, ReadErrors::Scratch& wp, ReadErrors::Scratch& wm) {
            const Place& at = places[p];
            const size_t base = tbl_off[p] + ci * p_obs_keys[p].size();
            Asked some;
            for (size_t i = 0; i < n && !some.full(); ++i) {
                const size_t idx = base + slot_of(i);
                if (!std::isnan(tbl_lp[idx])) continue;
                tbl_lp[idx] = 0.0f; // it is asked for
                const uint32_t kv = p_obs_keys[p][slot_of(i)];
                some.add(idx, kv >> 24, at.versions[kv & 0xFFFFFFu], &all_rc_vers[p][kv & 0xFFFFFFu]);
            }
            some.work_out(errors, hp, hm, wp, wm, [&](size_t idx, double lp, double lm) { tbl_lp[idx] = (float)lp; tbl_lm[idx] = (float)lm; });
        };

        auto run_frozen_round = [&]() -> size_t {
            const int nt_f = std::max(1, n_threads);
            std::vector<int64_t> mol_fp = base_diff_fp;
            std::vector<std::vector<std::pair<uint32_t, float>>> tl_pd((size_t)nt_f);
            #pragma omp parallel num_threads(n_threads)
            {
                ReadErrors::Scratch wp, wm;
                auto& loc = tl_pd[(size_t)omp_get_thread_num()];
                #pragma omp for schedule(dynamic, 64)
                for (size_t p = 0; p < places.size(); ++p) {
                    const auto& ukeys = p_obs_keys[p];
                    if (ukeys.empty()) continue;
                    const Place& at = places[p];
                    const auto& ord = p_orders[p];
                    const size_t ci_cur = (size_t)(std::find(ord.begin(), ord.end(), (uint32_t)at.right) - ord.begin());
                    if (ci_cur >= ord.size()) continue;
                    const size_t U = ukeys.size(), base = tbl_off[p] + ci_cur * U;
                    size_t from = 0;
                    while (from < U && !std::isnan(tbl_lp[base + from])) ++from;
                    if (from < U) {
                        const Around hp(at, at.versions[ord[ci_cur]], false), hm(at, at.versions[ord[ci_cur]], true);
                        hp.prepare(wp); hm.prepare(wm);
                        for (; from < U; ++from) if (std::isnan(tbl_lp[base + from])) eval_frozen_slots(p, ci_cur, U - from, [&](size_t i) { return from + i; }, hp, hm, wp, wm);
                    }
                    const auto& slots = p_obs_slot[p];
                    for (size_t oi = 0; oi < at.mol_obs.size(); ++oi) {
                        const MolObs& o = at.mol_obs[oi];
                        const size_t idx = base + (size_t)slots[oi];
                        const float dl = tbl_lp[idx] - tbl_lm[idx];
                        if (dl != 0.0f) loc.push_back({o.mol_id, (float)o.weight() * dl});
                    }
                }
            }
            for (const auto& loc : tl_pd) {
                for (const auto& [mid, dl] : loc) mol_fp[mid] += std::llround(std::clamp((double)dl, -1e6, 1e6) * kLlrScaleF);
            }
            for (size_t m = 0; m < n_molecules; ++m) mol_llr[m] = (double)mol_fp[m] * (1.0 / kLlrScaleF);

            size_t moved = 0;
            std::vector<double> is_wrong(places.size(), 0.0);
            #pragma omp parallel num_threads(n_threads) reduction(+:moved)
            {
                ReadErrors::Scratch wp, wm;
                std::vector<double> odds;
                #pragma omp for schedule(dynamic, 64)
                for (size_t p = 0; p < places.size(); ++p) {
                    Place& at = places[p];
                    const auto& ord = p_orders[p];
                    if (ord.size() == 1u) {
                        is_wrong[p] = 0.0;
                        moved += (at.right != 0u);
                        at.right = 0u;
                        continue;
                    }
                    odds.assign(ord.size(), 0.0);
                    const double chg = changed_[at.run_only ? 1 : 0];
                    const size_t last = (size_t)(std::find(ord.begin(), ord.end(), (uint32_t)at.right) - ord.begin());
                    if (at.mol_obs.empty()) {
                        double most = -HUGE_VAL;
                        for (size_t k = 0; k < ord.size(); ++k) {
                            const size_t c = k == 0 ? last : k <= last ? k - 1 : k;
                            const Around here(at, at.versions[ord[c]], false);
                            here.prepare(wp);
                            odds[c] = std::log(c == 0 ? 1.0 - chg : chg / (double)std::max<size_t>(1, ord.size() - 1));
                            here.add_shown(errors, at, wp, most - 40.0, odds[c]);
                            most = std::max(most, odds[c]);
                        }
                    } else {
                        const size_t U = p_obs_keys[p].size();
                        const auto& slots = p_obs_slot[p];
                        const size_t cur_base = tbl_off[p] + last * U;
                        double most = -HUGE_VAL;
                        for (size_t ki = 0; ki < ord.size(); ++ki) {
                            const size_t c = ki == 0 ? last : ki <= last ? ki - 1 : ki;
                            const size_t c_base = tbl_off[p] + c * U;
                            const Around hp_c(at, at.versions[ord[c]], false), hm_c(at, at.versions[ord[c]], true);
                            bool prep_c = false;
                            odds[c] = std::log(c == 0 ? 1.0 - chg : chg / (double)std::max<size_t>(1, ord.size() - 1));
                            for (size_t oi = 0; oi < at.mol_obs.size(); ++oi) {
                                if (odds[c] < most - 40.0) break;
                                const MolObs& o = at.mol_obs[oi];
                                const size_t sl = (size_t)slots[oi];
                                if (std::isnan(tbl_lp[c_base + sl])) {
                                    if (!prep_c) { hp_c.prepare(wp); hm_c.prepare(wm); prep_c = true; }
                                    eval_frozen_slots(p, c, slots.size() - oi, [&](size_t i) { return (size_t)slots[oi + i]; }, hp_c, hm_c, wp, wm);
                                }
                                const double lp = (double)tbl_lp[c_base + sl], lm = (double)tbl_lm[c_base + sl];
                                const double ow = o.weight();
                                if (lp == lm) {
                                    odds[c] += ow * lp;
                                } else {
                                    const double dl_cur = (double)tbl_lp[cur_base + sl] - (double)tbl_lm[cur_base + sl];
                                    const double loo = std::clamp(mol_llr[o.mol_id] - ow * dl_cur, -30.0, 30.0);
                                    odds[c] += ow * (lm + log1p_exp_fast(loo + (lp - lm)) - log1p_exp_fast(loo));
                                }
                            }
                            most = std::max(most, odds[c]);
                        }
                    }
                    const size_t best = (size_t)(std::max_element(odds.begin(), odds.end()) - odds.begin());
                    double all_o = 0.0;
                    for (const double x : odds) all_o += std::exp(x - odds[best]);
                    is_wrong[p] = 1.0 - std::exp(odds[0] - odds[best]) / all_o;
                    moved += ord[best] != at.right;
                    at.right = ord[best];
                }
            }
            std::array<double, 2> wrong{0.0, 0.0};
            std::array<size_t, 2> cnt{0, 0};
            for (size_t p = 0; p < places.size(); ++p) {
                const size_t b = places[p].run_only ? 1 : 0;
                wrong[b] += is_wrong[p];
                ++cnt[b];
            }
            for (size_t b = 0; b < 2; ++b) changed_[b] = (wrong[b] + 1.0) / ((double)cnt[b] + 2.0);
            return moved;
        };

        for (int round = 1; round < 20; ++round) {
            size_t moved = 0;
            if (!errors_frozen) {
                if (round > 1) update_mol_llr();
                moved = choose(places, n_threads, true, mol_llr, &all_rc_vers);
            } else {
                moved = run_frozen_round();
            }
            if (round > 2 && (moved == 0 || (round > 3 && moved >= before_moved[1]))) break;
            before_moved = {moved, before_moved[0]};
            bool cyc = (round > 3);
            if (cyc) {
                for (size_t p = 0; p < places.size(); ++p) if ((uint32_t)places[p].right != prev_r2[p]) { cyc = false; break; }
            }
            if (cyc) break; // exact 2-cycle detection: prevents oscillating sites spinning 19 rounds
            prev_r2.swap(prev_r1);
            for (size_t p = 0; p < places.size(); ++p) prev_r1[p] = (uint32_t)places[p].right;
            if (!errors_frozen) {
                learn(true, true);
                freeze_error_tables();
            }
        }
    }

    std::vector<ReadErrors> errors; // of every kind of reads

private:
    static constexpr double kStray = 1e-3; // of the reads one in so many is not from here, and shows anything
    static constexpr size_t kMostVersions = 8; // of every kind of reads, beside the present one
    std::array<double, 2> changed_{0.5, 0.5}; // places at which the present version is wrong: [0]=base/indel, [1]=run-length only

    // A place with one of its versions (on +contig or reverse-complemented -contig pore strand).
    struct Around {
        char buf_[128]{};
        std::string heap_;
        std::string_view t{};
        size_t beg = 0, size = 0;
        Around(const Place& at, const std::string& version, bool minus = false)
            : beg(minus ? at.behind.size() : at.before.size()),
              size(version.size()) {
            const size_t tot_len = at.before.size() + version.size() + at.behind.size();
            char* dst = nullptr;
            if (tot_len <= sizeof(buf_)) {
                dst = buf_;
            } else {
                heap_.resize(tot_len);
                dst = heap_.data();
            }
            if (!minus) {
                if (!at.before.empty()) std::memcpy(dst, at.before.data(), at.before.size());
                if (!version.empty()) std::memcpy(dst + at.before.size(), version.data(), version.size());
                if (!at.behind.empty()) std::memcpy(dst + at.before.size() + version.size(), at.behind.data(), at.behind.size());
            } else {
                size_t pos = 0;
                for (size_t i = at.behind.size(); i-- > 0; ) dst[pos++] = carina::comp_base(at.behind[i]);
                for (size_t i = version.size(); i-- > 0; ) dst[pos++] = carina::comp_base(version[i]);
                for (size_t i = at.before.size(); i-- > 0; ) dst[pos++] = carina::comp_base(at.before[i]);
            }
            t = std::string_view(dst, tot_len);
        }
        Around(const Around&) = delete;
        Around& operator=(const Around&) = delete;
        // ln of the probability that a read from here shows `v`, or a stray one. `counts`: the errors expected in so many reads are added.
        void prepare(ReadErrors::Scratch& w) const { ReadErrors::prepare_contexts(t, beg, size, w); }
        double show(const ReadErrors& errors, const std::string& v, ReadErrors::Scratch& w, ReadErrors::Counts* counts = nullptr, double reads = 1.0, bool ctx_ready = false) const {
            return errors.show(t, beg, size, v, w, stray(v), counts, reads, ctx_ready);
        }
        // The same for several versions, each shown by reads of its kind. The contexts are prepared.
        void show_all(const std::vector<ReadErrors>& errors, const std::string* const* v, const uint32_t* kinds, size_t versions, ReadErrors::Scratch& w, double* shown) const {
            for (uint32_t kind = 0; kind < errors.size(); ++kind) for (size_t i = 0; i < versions; ) {
                std::array<const std::string*, ReadErrors::kAtOnce> of{};
                std::array<double, ReadErrors::kAtOnce> strays{}, out{};
                std::array<size_t, ReadErrors::kAtOnce> to{};
                size_t n = 0;
                for (; i < versions && n < of.size(); ++i) if (kinds[i] == kind) { of[n] = v[i]; strays[n] = stray(*v[i]); to[n++] = i; }
                if (n > 0) errors[kind].show_all(t, beg, size, of.data(), n, w, strays.data(), out.data());
                for (size_t k = 0; k < n; ++k) shown[to[k]] = out[k];
            }
        }
        // Adds what all reads of a place say, or until the sum is less than `least`.
        void add_shown(const std::vector<ReadErrors>& errors, const Place& at, ReadErrors::Scratch& w, double least, double& sum) const {
            std::array<const std::string*, ReadErrors::kAtOnce> v{};
            std::array<uint32_t, ReadErrors::kAtOnce> kind{};
            std::array<double, ReadErrors::kAtOnce> of{};
            for (size_t i = 0; i < at.shown.size() && !(sum < least); ++i) {
                const size_t k = i % v.size();
                if (k == 0) {
                    size_t n = 0;
                    for (; n < v.size() && i + n < at.shown.size(); ++n) { v[n] = &at.versions[at.shown[i + n].version]; kind[n] = at.shown[i + n].kind; }
                    show_all(errors, v.data(), kind.data(), n, w, of.data());
                }
                sum += at.shown[i].reads * of[k];
            }
        }
        static double stray(const std::string& v) { return std::log(kStray) - std::log(4.0) * (double)v.size(); }
    };

    // Versions that are asked for one by one are worked out with those that will be asked for next.
    struct Asked {
        std::array<const std::string*, ReadErrors::kAtOnce> plus{}, minus{};
        std::array<uint32_t, ReadErrors::kAtOnce> kind{};
        std::array<size_t, ReadErrors::kAtOnce> at{};
        std::array<double, ReadErrors::kAtOnce> of_plus{}, of_minus{};
        size_t n = 0;
        bool full() const { return n == at.size(); }
        void add(size_t where, uint32_t k, const std::string& p, const std::string* m = nullptr) { at[n] = where; kind[n] = k; plus[n] = &p; minus[n++] = m; }
        // On either strand; put(where, plus, minus). The contexts are prepared.
        template <class Put> void work_out(const std::vector<ReadErrors>& errors, const Around& p, const Around& m, ReadErrors::Scratch& wp, ReadErrors::Scratch& wm, const Put& put) {
            p.show_all(errors, plus.data(), kind.data(), n, wp, of_plus.data());
            m.show_all(errors, minus.data(), kind.data(), n, wm, of_minus.data());
            for (size_t i = 0; i < n; ++i) put(at[i], of_plus[i], of_minus[i]);
            n = 0;
        }
    };

    static inline double log1p_exp_fast(double x) noexcept {
        if (x > 36.0) return x;
        if (x < -36.0) return 0.0;
        return x > 0.0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x));
    }

    // Takes the likeliest version of every place, and returns at how many places that is another one than before.
    size_t choose(std::vector<Place>& places, [[maybe_unused]] int n_threads, bool strand_specific, const std::vector<double>& mol_llr,
                  const std::vector<std::vector<std::string>>* all_rc_vers = nullptr, double* out_delta_ll = nullptr) {
        size_t moved = 0;
        double delta_ll = 0.0;
        std::vector<double> is_wrong(places.size(), 0.0);
        #pragma omp parallel num_threads(n_threads) reduction(+:moved, delta_ll)
        {
            ReadErrors::Scratch w, wm, whp, whm;
            std::vector<uint32_t> order;
            std::vector<double> odds;
            std::vector<double> lp_cur, lm_cur, lp_v, lm_v;
            std::vector<uint32_t> cur_mark, cand_mark;
            uint32_t cur_stamp = 0, cand_stamp = 0;
            std::vector<std::string> rc_tmp;
            #pragma omp for schedule(dynamic, 16)
            for (size_t p = 0; p < places.size(); ++p) {
                Place& at = places[p];
                std::sort(at.shown.begin(), at.shown.end(), [&](const Shown& x, const Shown& y) {
                    if (x.reads != y.reads) return x.reads > y.reads;
                    if (x.version != y.version) return at.versions[x.version] < at.versions[y.version];
                    return x.kind < y.kind;
                });
                order.assign(1, 0u); // the present version, and those that most reads of every kind show
                std::array<size_t, kKinds> taken{};
                for (const Shown& r : at.shown) {
                    if (r.version == 0u || taken[r.kind]++ >= kMostVersions) continue;
                    if (std::find(order.begin(), order.end(), r.version) == order.end()) order.push_back(r.version);
                }
                if (order.size() == 1u) {
                    is_wrong[p] = 0.0;
                    moved += (at.right != 0u);
                    at.right = 0u;
                    continue;
                }
                odds.assign(order.size(), 0.0);
                const double chg = changed_[at.run_only ? 1 : 0];
                const size_t last = (size_t)(std::find(order.begin(), order.end(), (uint32_t)at.right) - order.begin());
                if (!strand_specific || at.mol_obs.empty()) {
                    double most = -HUGE_VAL;
                    for (size_t k = 0; k < order.size(); ++k) {
                        const size_t c = k == 0 ? last : k <= last ? k - 1 : k;
                        const Around here(at, at.versions[order[c]], false);
                        here.prepare(w);
                        odds[c] = std::log(c == 0 ? 1.0 - chg : chg / (double)std::max<size_t>(1, order.size() - 1));
                        here.add_shown(errors, at, w, most - 40.0, odds[c]);
                        most = std::max(most, odds[c]);
                    }
                } else {
                    const size_t V = at.versions.size(), K = errors.size(), VK = V * K;
                    const std::vector<std::string>* rc_ptr = all_rc_vers ? &(*all_rc_vers)[p] : nullptr;
                    if (!rc_ptr) {
                        rc_tmp.resize(V);
                        for (size_t v = 0; v < V; ++v) rc_tmp[v] = carina::revcomp(at.versions[v]);
                        rc_ptr = &rc_tmp;
                    }
                    const auto& rc_vers = *rc_ptr;
                    if (lp_cur.size() < VK) {
                        lp_cur.resize(VK); lm_cur.resize(VK); cur_mark.resize(VK, 0u);
                        lp_v.resize(VK);   lm_v.resize(VK);   cand_mark.resize(VK, 0u);
                    }
                    if (++cur_stamp == 0u) { std::fill(cur_mark.begin(), cur_mark.end(), 0u); cur_stamp = 1u; }
                    // Leave-one-out delta under current at.right — evaluated lazily ONLY for observed (kind, version)!
                    const Around cur_p(at, at.versions[at.right], false), cur_m(at, at.versions[at.right], true);
                    cur_p.prepare(w); cur_m.prepare(wm);
                    double most = -HUGE_VAL;
                    for (size_t ki = 0; ki < order.size(); ++ki) {
                        const size_t c = ki == 0 ? last : ki <= last ? ki - 1 : (ki <= last ? ki - 1 : ki);
                        const bool is_cur = (order[c] == at.right);
                        Around here_p_buf(at, is_cur ? at.versions[0] : at.versions[order[c]], false);
                        Around here_m_buf(at, is_cur ? at.versions[0] : at.versions[order[c]], true);
                        const Around& here_p = is_cur ? cur_p : here_p_buf;
                        const Around& here_m = is_cur ? cur_m : here_m_buf;
                        bool cand_prep = false;
                        if (!is_cur) {
                            if (++cand_stamp == 0u) { std::fill(cand_mark.begin(), cand_mark.end(), 0u); cand_stamp = 1u; }
                        }
                        odds[c] = std::log(c == 0 ? 1.0 - chg : chg / (double)std::max<size_t>(1, order.size() - 1));
                        auto work_out = [&](size_t from, const Around& plus, const Around& minus, ReadErrors::Scratch& sp, ReadErrors::Scratch& sm, std::vector<uint32_t>& mark, uint32_t stamp, std::vector<double>& lp_of, std::vector<double>& lm_of) {
                            Asked some;
                            for (size_t j = from; j < at.mol_obs.size() && !some.full(); ++j) {
                                const MolObs& x = at.mol_obs[j];
                                const size_t idx = (size_t)x.kind * V + (size_t)x.version;
                                if (mark[idx] == stamp) continue;
                                mark[idx] = stamp;
                                some.add(idx, x.kind, at.versions[x.version], &rc_vers[x.version]);
                            }
                            some.work_out(errors, plus, minus, sp, sm, [&](size_t idx, double lp, double lm) { lp_of[idx] = lp; lm_of[idx] = lm; });
                        };
                        for (size_t oi = 0; oi < at.mol_obs.size(); ++oi) {
                            const MolObs& o = at.mol_obs[oi];
                            if (odds[c] < most - 40.0) break;
                            const size_t idx = (size_t)o.kind * V + (size_t)o.version;
                            if (cur_mark[idx] != cur_stamp) work_out(oi, cur_p, cur_m, w, wm, cur_mark, cur_stamp, lp_cur, lm_cur);
                            double lp, lm;
                            if (is_cur) {
                                lp = lp_cur[idx];
                                lm = lm_cur[idx];
                            } else {
                                if (cand_mark[idx] != cand_stamp) {
                                    if (!cand_prep) { here_p.prepare(whp); here_m.prepare(whm); cand_prep = true; }
                                    work_out(oi, here_p, here_m, whp, whm, cand_mark, cand_stamp, lp_v, lm_v);
                                }
                                lp = lp_v[idx];
                                lm = lm_v[idx];
                            }
                            const double ow = o.weight();
                            if (lp == lm) {
                                odds[c] += ow * lp;
                            } else {
                                const double loo = std::clamp(mol_llr[o.mol_id] - ow * (lp_cur[idx] - lm_cur[idx]), -30.0, 30.0);
                                odds[c] += ow * (lm + log1p_exp_fast(loo + (lp - lm)) - log1p_exp_fast(loo));
                            }
                        }
                        most = std::max(most, odds[c]);
                    }
                }
                const size_t best = (size_t)(std::max_element(odds.begin(), odds.end()) - odds.begin());
                double all = 0.0;
                for (const double x : odds) all += std::exp(x - odds[best]);
                is_wrong[p] = 1.0 - std::exp(odds[0] - odds[best]) / all;
                if (order[best] != at.right) {
                    ++moved;
                    if (last < odds.size()) delta_ll += std::max(0.0, odds[best] - odds[last]);
                }
                at.right = order[best];
            }
        }
        if (out_delta_ll) *out_delta_ll = delta_ll;
        std::array<double, 2> wrong{0.0, 0.0};
        std::array<size_t, 2> cnt{0, 0};
        for (size_t p = 0; p < places.size(); ++p) {
            const size_t cls = places[p].run_only ? 1 : 0;
            wrong[cls] += is_wrong[p];
            ++cnt[cls];
        }
        for (size_t cls : {0u, 1u}) if (cnt[cls] > 0) changed_[cls] = (wrong[cls] + 0.5) / ((double)cnt[cls] + 1.0);
        return moved;
    }
};

} // namespace detail

// Returns how many places have been changed.
template <typename ContigT>
inline size_t settle_on_shown_versions(std::vector<ContigT>& contigs, const std::vector<ReadKind>& kinds, const std::vector<uint8_t>* contig_hap, int n_threads,
                                       std::vector<uint8_t>* contig_flipped = nullptr, const std::string& tmp_dir = "") {
    using namespace detail;
    const auto t0 = std::chrono::steady_clock::now();
    const size_t C = contigs.size(), Q = kinds.size();
    const int nt = std::max(1, n_threads);
    if (Q > VersionLaw::kKinds) throw std::logic_error("more kinds of reads than are told apart");
    std::vector<carina::RLESeq> rle(C);
    uint64_t total = 0;
    #pragma omp parallel for num_threads(n_threads) reduction(+:total) schedule(dynamic, 4)
    for (size_t c = 0; c < C; ++c) { rle[c] = carina::rle_encode(contigs[c].seq); total += rle[c].bases.size(); }
    std::vector<HpcIndex> index(Q);
    for (size_t q = 0; q < Q; ++q) { const HpcSeedParams sp = kinds[q].seeds(total); index[q].build_from_contigs(rle, sp.K, sp.W, n_threads); }

    // 256-run base-offset checkpoints (0.0156 B/run vs 4 B/run = 256x smaller on WGS, bit-exact).
    std::vector<std::vector<uint32_t>> base_at_256(C);
    std::vector<uint32_t> contig_raw_len(C, 0u);
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 4)
    for (size_t c = 0; c < C; ++c) {
        const size_t nr = rle[c].bases.size();
        base_at_256[c].resize((nr >> 8) + 1u, 0u);
        uint32_t acc = 0u;
        const uint16_t* runs = rle[c].runs.data();
        for (size_t t = 0; t < nr; ++t) {
            if ((t & 255u) == 0u) base_at_256[c][t >> 8] = acc;
            acc += runs[t];
        }
        contig_raw_len[c] = acc;
    }
    auto base_pos = [&](size_t c, size_t r) -> uint32_t {
        const size_t nr = rle[c].bases.size();
        if (r >= nr) return contig_raw_len[c];
        uint32_t acc = base_at_256[c][r >> 8];
        const uint16_t* runs = rle[c].runs.data();
        for (size_t k = r & ~size_t{255u}; k < r; ++k) acc += runs[k];
        return acc;
    };

    // Compact per-run counters: uint16_t over (2 B/run, freed before Pass 2) + reusable 1-byte/run differ with lock-free overflow (bit-exact up to UINT16_MAX).
    std::vector<VersionLaw::Elsewhere> elsewhere(Q);
    constexpr uint32_t kWhole = 16;
    std::vector<std::vector<std::vector<uint16_t>>> over_cnt(Q, std::vector<std::vector<uint16_t>>(C));
    std::vector<std::vector<uint8_t>> diff_flag(C);
    for (size_t c = 0; c < C; ++c) diff_flag[c].assign(rle[c].bases.size(), 0u);
    auto add16 = [](uint16_t& x, uint32_t by) {
        if (by == 0u) return;
        uint16_t was = __atomic_load_n(&x, __ATOMIC_RELAXED);
        while (was < UINT16_MAX && !__atomic_compare_exchange_n(&x, &was, (uint16_t)std::min<uint32_t>(UINT16_MAX, (uint32_t)was + by), true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
    };
    auto fold_ovf = [](std::vector<std::pair<uint64_t, uint32_t>>& v) {
        if (v.size() <= 1u) return;
        std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        size_t w = 0;
        for (size_t i = 0; i < v.size(); ) {
            const uint64_t key = v[i].first;
            uint64_t sum = 0;
            while (i < v.size() && v[i].first == key) { sum += v[i].second; ++i; }
            v[w++] = {key, (uint32_t)std::min<uint64_t>(UINT32_MAX, sum)};
        }
        v.resize(w);
    };
    auto add8_ovf = [&fold_ovf](uint8_t& x, uint32_t by, uint32_t cid, uint32_t u, std::vector<std::pair<uint64_t, uint32_t>>& ovf, size_t& ovf_cap) {
        if (by == 0u) return;
        uint8_t was = __atomic_load_n(&x, __ATOMIC_RELAXED);
        uint32_t rem = by;
        while (was < 255u) {
            const uint32_t sum = (uint32_t)was + by;
            const uint8_t nxt = sum >= 255u ? 255u : (uint8_t)sum;
            if (__atomic_compare_exchange_n(&x, &was, nxt, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
                if (sum <= 255u) return;
                rem = sum - 255u;
                break;
            }
        }
        ovf.push_back({((uint64_t)cid << 32) | (uint64_t)u, rem});
        if (ovf.size() >= ovf_cap) {
            fold_ovf(ovf);
            ovf_cap = std::max<size_t>(262144u, 2u * ovf.size());
        }
    };
    auto share = [](double odds) { return (uint32_t)std::lround((double)kWhole / (1.0 + std::exp(-odds))); };
    const auto all = [](uint32_t, int32_t, int32_t) { return true; };
    auto par_sort_det = [&](auto& vec, auto cmp) {
        const size_t n = vec.size();
        const int st = std::min(std::max(1, n_threads), 16);
        if (st <= 1 || n < 65536u) { std::sort(vec.begin(), vec.end(), cmp); return; }
        std::vector<size_t> bnd((size_t)st + 1u, 0u);
        for (int t = 0; t <= st; ++t) bnd[(size_t)t] = ((size_t)t * n) / (size_t)st;
        #pragma omp parallel for num_threads(st) schedule(static, 1)
        for (int t = 0; t < st; ++t) std::sort(vec.begin() + (ptrdiff_t)bnd[(size_t)t], vec.begin() + (ptrdiff_t)bnd[(size_t)t + 1u], cmp);
        std::decay_t<decltype(vec)> tmp(n);
        bool in_tmp = false;
        for (size_t step = 1u; step < (size_t)st; step <<= 1) {
            const size_t n_m = ((size_t)st + 2u * step - 1u) / (2u * step);
            #pragma omp parallel for num_threads(st) schedule(dynamic, 1)
            for (size_t m = 0; m < n_m; ++m) {
                const size_t c0 = m * 2u * step, c1 = std::min((size_t)st, c0 + step), c2 = std::min((size_t)st, c0 + 2u * step);
                const size_t i0 = bnd[c0], i1 = bnd[c1], i2 = bnd[c2];
                if (!in_tmp) {
                    if (c1 < c2) std::merge(vec.begin() + (ptrdiff_t)i0, vec.begin() + (ptrdiff_t)i1, vec.begin() + (ptrdiff_t)i1, vec.begin() + (ptrdiff_t)i2, tmp.begin() + (ptrdiff_t)i0, cmp);
                    else std::copy(vec.begin() + (ptrdiff_t)i0, vec.begin() + (ptrdiff_t)i1, tmp.begin() + (ptrdiff_t)i0);
                } else {
                    if (c1 < c2) std::merge(tmp.begin() + (ptrdiff_t)i0, tmp.begin() + (ptrdiff_t)i1, tmp.begin() + (ptrdiff_t)i1, tmp.begin() + (ptrdiff_t)i2, vec.begin() + (ptrdiff_t)i0, cmp);
                    else std::copy(tmp.begin() + (ptrdiff_t)i0, tmp.begin() + (ptrdiff_t)i1, vec.begin() + (ptrdiff_t)i0);
                }
            }
            in_tmp = !in_tmp;
        }
        if (in_tmp) vec.swap(tmp);
    };

    struct PlacedSpan { uint32_t rid, cid; int32_t u_beg, u_end; };
    struct DiskU1Hdr { uint32_t rid, cid; int32_t u_beg, u_end, v_beg, v_end; uint32_t cig_len; uint8_t rc, pad0, pad1, pad2; };
    std::vector<std::vector<std::vector<PlacedSpan>>> tl_pspans(Q, std::vector<std::vector<PlacedSpan>>((size_t)nt));
    std::vector<std::vector<std::string>> p1_paths(Q, std::vector<std::string>((size_t)nt));
    std::vector<uint8_t> use_p1_stream(Q, 0u);
    std::vector<std::vector<uint8_t>> diff_cnt(C);
    const long pid_tag = (long)::getpid();
    for (size_t q = 0; q < Q; ++q) {
        const bool is_short = kinds[q].is_short;
        uint64_t in_reads = 0;
        for (const auto& r : kinds[q].reads->meta) in_reads += r.len;
        const auto every = (uint32_t)(1.0 + (double)in_reads * kinds[q].eps_hpc / 1048576.0);
        elsewhere[q].every = (double)every;
        elsewhere[q].differences.resize((size_t)nt);
        for (size_t c = 0; c < C; ++c) {
            over_cnt[q][c].assign(rle[c].bases.size() + 1, 0u);
            diff_cnt[c].assign(rle[c].bases.size() + 1, 0u);
        }
        std::vector<FILE*> p1_fps((size_t)nt, nullptr);
        if (!tmp_dir.empty() && kinds[q].reads->size() >= 4096u) {
            std::error_code ec_p;
            const auto pdir = std::filesystem::path(tmp_dir);
            if (!pdir.empty() && std::filesystem::exists(pdir, ec_p)) {
                bool ok_open = true;
                for (int t = 0; t < nt; ++t) {
                    p1_paths[q][(size_t)t] = (pdir / ("sv_p1_" + std::to_string(pid_tag) + "_" + std::to_string(q) + "_" + std::to_string(t) + ".bin")).string();
                    p1_fps[(size_t)t] = std::fopen(p1_paths[q][(size_t)t].c_str(), "wb");
                    if (!p1_fps[(size_t)t]) { ok_open = false; break; }
                }
                if (ok_open) use_p1_stream[q] = 1u;
                else {
                    for (int t = 0; t < nt; ++t) {
                        if (p1_fps[(size_t)t]) { std::fclose(p1_fps[(size_t)t]); p1_fps[(size_t)t] = nullptr; }
                        if (!p1_paths[q][(size_t)t].empty()) std::remove(p1_paths[q][(size_t)t].c_str());
                    }
                }
            }
        }
        std::atomic<bool> p1_io_ok{true};
        std::vector<std::vector<std::pair<uint64_t, uint32_t>>> tl_ovf((size_t)nt);
        std::vector<size_t> tl_ovf_cap((size_t)nt, 262144u);
        place_reads(rle, index[q], kinds[q], contig_hap, (double)total, n_threads, all, [&](uint32_t rid, const carina::RLESeq& fwd, const carina::RLESeq& rev, const std::vector<PlacedRead>& placed, const std::vector<ReadPlacement>&, const PlacementOdds& from) {
            const int L = (int)fwd.bases.size();
            const size_t tid = (size_t)omp_get_thread_num();
            auto& differ = elsewhere[q].differences[tid];
            auto& ovf = tl_ovf[tid];
            size_t& ovf_cap = tl_ovf_cap[tid];
            auto& psp = tl_pspans[q][tid];
            bool streamed_u1 = false;
            if (use_p1_stream[q] && placed.size() == 1u && p1_io_ok.load(std::memory_order_relaxed)) {
                const auto& a0 = placed[0];
                const DiskU1Hdr hdr{rid, a0.cid, a0.aln.u_beg, a0.aln.u_end, a0.aln.v_beg, a0.aln.v_end, (uint32_t)a0.aln.cigar.size(), a0.rc, 0u, 0u, 0u};
                FILE* fp = p1_fps[tid];
                if (std::fwrite(&hdr, sizeof(DiskU1Hdr), 1u, fp) == 1u &&
                    (hdr.cig_len == 0u || std::fwrite(a0.aln.cigar.data(), sizeof(uint32_t), hdr.cig_len, fp) == hdr.cig_len)) {
                    streamed_u1 = true;
                } else {
                    p1_io_ok.store(false, std::memory_order_relaxed);
                }
            }
            for (size_t p = 0; p < placed.size(); ++p) {
                const auto& at = placed[p];
                if (!streamed_u1) psp.push_back({rid, at.cid, at.aln.u_beg, at.aln.u_end});
                auto& ov = over_cnt[q][at.cid];
                auto& df = diff_cnt[at.cid];
                const carina::RLESeq &T = rle[at.cid], &R = at.rc ? rev : fwd;
                const uint64_t mhash = placement_mol_hash(at.cid, at.aln, R);
                const bool sample_diff = (mhash % every) == 0ULL;
                const std::string &there = T.bases, &own = R.bases;
                int32_t u = at.aln.u_beg, v = at.aln.v_beg;
                PlacementOdds::Stretch near;
                uint32_t near_share = 0;
                auto here = [&] {
                    const int32_t x = at.rc ? L - 1 - std::min(v, L - 1) : std::min(v, L - 1);
                    if (x < near.beg || x >= near.end) { near = from.around(x, p); near_share = share(near.odds); }
                    return near_share;
                };
                auto here_but_for = [&](float cost) { const uint32_t x = here(); return cost == 0.0f || near.odds == HUGE_VAL ? x : share(near.odds + (double)cost); };
                int32_t equal = 0, from_u = -1, from_v = -1;
                auto other = [&] {
                    if (from_u < 0 && equal >= 2 && sample_diff) { from_u = u - 2; from_v = v - 2; }
                    equal = 0;
                };
                auto same = [&] {
                    if (++equal != 2 || from_u < 0) return;
                    Difference d{}; d.cid = at.cid; d.at = base_pos(at.cid, (size_t)from_u); d.mol_hash = mhash;
                    const uint32_t bases = base_pos(at.cid, (size_t)u) - d.at;
                    size_t m = 0;
                    for (int32_t k = from_v; k < v; ++k) for (uint16_t j = 0; j < R.runs[(size_t)k]; ++j, ++m) if (m < Difference::kLongest) d.set_base(m, R.bases[(size_t)k]);
                    from_u = -1;
                    if (bases > Difference::kLongest || m > Difference::kLongest || d.at < (uint32_t)ReadErrors::kBeside || d.at + bases + (uint32_t)ReadErrors::kBeside > contig_raw_len[at.cid] || 2 * here() < kWhole) return;
                    d.n = (uint8_t)bases;
                    d.m = (uint8_t)m;
                    differ.push_back(d);
                };
                for (const uint32_t cop : at.aln.cigar) {
                    const uint32_t op = cop & 3u;
                    const auto len = (int32_t)(cop >> 2);
                    if (op != 0u) {
                        other();
                        const uint32_t x = here_but_for(ReadPlacement::gap(len));
                        if (op == 1u) { add8_ovf(df[(size_t)u], x, at.cid, (uint32_t)u, ovf, ovf_cap); v += len; continue; }
                        for (int32_t k = 0; k < len; ++k, ++u) { add16(ov[(size_t)u], x); add8_ovf(df[(size_t)u], x, at.cid, (uint32_t)u, ovf, ovf_cap); }
                        continue;
                    }
                    for (int32_t k = 0; k < len; ++k) {
                        const bool same_base = own[(size_t)v] == there[(size_t)u];
                        const int longer = (int)R.runs[(size_t)v] - (int)T.runs[(size_t)u];
                        if (!is_short || (v > 0 && v + 1 < L)) {
                            const bool differs = !same_base || (longer != 0 && (is_short || (T.runs[(size_t)u] >= kConsensus && (size_t)T.runs[(size_t)u] + 6u <= Difference::kLongest)));
                            const uint32_t x = differs ? here_but_for(same_base ? ReadPlacement::other_length(longer) : ReadPlacement::kOtherBase) : here();
                            if (x > 0u) { add16(ov[(size_t)u], x); if (differs) add8_ovf(df[(size_t)u], x, at.cid, (uint32_t)u, ovf, ovf_cap); }
                        }
                        if (!same_base || longer != 0) other();
                        ++u;
                        ++v;
                        if (same_base && longer == 0) same();
                    }
                }
            }
        });
        for (int t = 0; t < nt; ++t) {
            if (p1_fps[(size_t)t]) {
                if (std::fflush(p1_fps[(size_t)t]) != 0) p1_io_ok.store(false);
                if (std::fclose(p1_fps[(size_t)t]) != 0) p1_io_ok.store(false);
                p1_fps[(size_t)t] = nullptr;
            }
        }
        if (use_p1_stream[q] && !p1_io_ok.load()) {
            use_p1_stream[q] = 0u;
            for (int t = 0; t < nt; ++t) if (!p1_paths[q][(size_t)t].empty()) std::remove(p1_paths[q][(size_t)t].c_str());
        }
        for (auto& v : tl_ovf) fold_ovf(v);
        size_t tot_ovf = 0;
        for (const auto& v : tl_ovf) tot_ovf += v.size();
        std::vector<std::pair<uint64_t, uint32_t>> ovf_tbl;
        ovf_tbl.reserve(tot_ovf);
        for (auto& v : tl_ovf) { ovf_tbl.insert(ovf_tbl.end(), v.begin(), v.end()); std::vector<std::pair<uint64_t, uint32_t>>().swap(v); }
        fold_ovf(ovf_tbl);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (size_t c = 0; c < C; ++c) {
            const size_t nr = rle[c].bases.size();
            const uint16_t* ov = over_cnt[q][c].data();
            const uint8_t* df = diff_cnt[c].data();
            uint8_t* fl = diff_flag[c].data();
            for (size_t t = 0; t < nr; ++t) {
                if (fl[t]) continue;
                uint32_t dval = df[t];
                if (dval == 255u && !ovf_tbl.empty()) {
                    const uint64_t key = ((uint64_t)c << 32) | (uint64_t)t;
                    const auto it = std::lower_bound(ovf_tbl.begin(), ovf_tbl.end(), key, [](const auto& p, uint64_t k) { return p.first < k; });
                    if (it != ovf_tbl.end() && it->first == key) dval = std::min<uint32_t>(UINT16_MAX, 255u + it->second);
                }
                if (dval >= 2u * kWhole && 4u * dval >= (uint32_t)ov[t]) fl[t] = 1u;
            }
        }
    }
    std::vector<std::vector<uint8_t>>().swap(diff_cnt);

    // Where that is a quarter of them or more, with the short repeat in which a gap may lie, and a few runs on either side.
    constexpr int32_t kBeside = 3;
    std::vector<std::vector<VersionPlace>> found(C);
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (size_t c = 0; c < C; ++c) {
        const std::string& b = rle[c].bases;
        const auto n = (int32_t)b.size();
        for (int32_t t = 0; t < n; ++t) {
            if (!diff_flag[c][(size_t)t]) continue;
            int32_t beg = t, end = t + 1;
            for (int32_t period = 1; period <= 3; ++period) {
                int32_t x = t, y = t;
                while (x > 0 && x - 1 + period < n && b[(size_t)x - 1] == b[(size_t)(x - 1 + period)]) --x;
                while (y + period < n && b[(size_t)y] == b[(size_t)(y + period)]) ++y;
                if (y > x) { beg = std::min(beg, x); end = std::max(end, y + period); }
            }
            beg -= kBeside;
            end += kBeside;
            if (beg < ReadErrors::kBeside || end + ReadErrors::kBeside > n) continue;
            if (!found[c].empty() && beg <= found[c].back().end) found[c].back().end = std::max(found[c].back().end, end);
            else found[c].push_back({(uint32_t)c, beg, end});
        }
    }
    std::vector<std::vector<uint8_t>>().swap(diff_flag);
    std::vector<VersionPlace> places;
    std::vector<uint32_t> first(C + 1, 0u);
    for (size_t c = 0; c < C; ++c) { places.insert(places.end(), found[c].begin(), found[c].end()); first[c + 1] = (uint32_t)places.size(); }
    auto cleanup_p1_files = [&]() {
        for (size_t q = 0; q < Q; ++q) {
            for (const auto& pt : p1_paths[q]) if (!pt.empty()) std::remove(pt.c_str());
        }
    };
    if (places.empty()) { cleanup_p1_files(); return 0; }

    // Precompute usual contig depth & background context coverage, then FREE over_cnt BEFORE Pass 2!
    std::vector<std::vector<double>> usual(Q, std::vector<double>(C, 0.0));
    for (size_t q = 0; q < Q; ++q) {
        auto& there = elsewhere[q];
        std::vector<ReadErrors::Counts> over((size_t)nt);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (size_t c = 0; c < C; ++c) {
            const auto& ov = over_cnt[q][c];
            double usum = 0.0;
            for (const uint16_t v : ov) usum += (double)v / (double)kWhole / (double)ov.size();
            usual[q][c] = usum;
            auto& n = over[(size_t)omp_get_thread_num()];
            const std::string& s = contigs[c].seq;
            uint32_t around = 0, next = first[c];
            size_t i = 0;
            const size_t nr = rle[c].bases.size();
            const uint16_t* runs = rle[c].runs.data();
            for (size_t t = 0; t < nr; ++t) {
                while (next < first[c + 1] && places[next].end <= (int32_t)t) ++next;
                const bool in_place = next < first[c + 1] && places[next].beg <= (int32_t)t;
                const bool in_diff_support = (size_t)runs[t] + 6u <= Difference::kLongest;
                const double cov_w = (double)ov[t] / (double)kWhole / there.every;
                const size_t run_end = i + (size_t)runs[t];
                for (; i < run_end; ++i) {
                    if (i + (size_t)ReadErrors::kBeside < s.size()) around = ReadErrors::extend(around, s[i + (size_t)ReadErrors::kBeside]);
                    if (!in_place && in_diff_support && i >= (size_t)ReadErrors::kBeside && i + (size_t)ReadErrors::kBeside < s.size()) n.see(around, cov_w);
                }
            }
        }
        for (size_t k = 1; k < over.size(); ++k) over[0] += over[k];
        there.over = std::move(over[0]);
    }
    std::vector<std::vector<std::vector<uint16_t>>>().swap(over_cnt);

    std::vector<uint32_t> place_raw_beg(places.size()), place_raw_end(places.size());
    for (size_t p = 0; p < places.size(); ++p) {
        place_raw_beg[p] = base_pos(places[p].cid, (size_t)places[p].beg);
        place_raw_end[p] = base_pos(places[p].cid, (size_t)places[p].end);
    }

    // What every read shows there (flat POD + per-thread character pool: zero per-observation heap allocations).
    std::vector<std::vector<ShownVersion>> tl_shown((size_t)nt);
    std::vector<std::vector<std::string>> tl_pools((size_t)nt, std::vector<std::string>(1));
    const auto over_a_place = [&](uint32_t cid, int32_t beg, int32_t end) {
        const auto last = places.begin() + first[cid + 1], at = std::partition_point(places.begin() + first[cid], last, [&](const VersionPlace& d) { return d.end <= beg; });
        return at != last && at->beg < end;
    };
    std::vector<std::vector<uint32_t>> active_rids(Q);
    for (size_t q = 0; q < Q; ++q) {
        std::vector<uint8_t> keep_rid(kinds[q].reads->size(), 0u);
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (int t = 0; t < nt; ++t) {
            for (const auto& sp : tl_pspans[q][(size_t)t]) {
                if (!keep_rid[sp.rid] && over_a_place(sp.cid, sp.u_beg, sp.u_end)) keep_rid[sp.rid] = 1u;
            }
            std::vector<PlacedSpan>().swap(tl_pspans[q][(size_t)t]);
        }
        for (uint32_t r = 0; r < (uint32_t)keep_rid.size(); ++r) if (keep_rid[r]) active_rids[q].push_back(r);
    }
    std::vector<std::vector<std::vector<PlacedSpan>>>().swap(tl_pspans);
    for (size_t kind = 0; kind < Q; ++kind) if (!active_rids[kind].empty()) place_reads(rle, index[kind], kinds[kind], contig_hap, (double)total, n_threads, over_a_place, [&](uint32_t, const carina::RLESeq& fwd, const carina::RLESeq& rev, const std::vector<PlacedRead>& placed, const std::vector<ReadPlacement>& there, const PlacementOdds& from) {
        const int L = (int)fwd.bases.size();
        const size_t tid = (size_t)omp_get_thread_num();
        auto& out = tl_shown[tid];
        auto& pools = tl_pools[tid];
        for (size_t p = 0; p < placed.size(); ++p) {
            const auto& at = placed[p];
            const auto& R = at.rc ? rev : fwd;
            const uint64_t mhash = placement_mol_hash(at.cid, at.aln, R);
            const auto last = places.begin() + first[at.cid + 1];
            auto it = std::partition_point(places.begin() + first[at.cid], last, [&](const VersionPlace& d) { return d.beg <= at.aln.u_beg; });
            int32_t u = at.aln.u_beg, v = at.aln.v_beg, from_v = -1;
            // The runs of the read between those aligned with the first run of a place and with the last one.
            auto take = [&](int32_t to_v) {
                if (from_v == 0 || to_v == L - 1) return; // the first and the last run of a read may go on
                const int32_t own_beg = at.rc ? L - 1 - to_v : from_v, own_end = at.rc ? L - from_v : to_v + 1;
                // ln of the chance of every placement, with what it costs there and without
                double now = HUGE_VAL, around = HUGE_VAL;
                if (placed.size() > 1) {
                    now = from.odds_at((own_beg + own_end) / 2, p);
                    double mine = -HUGE_VAL, others = -HUGE_VAL;
                    for (size_t q = 0; q < placed.size(); ++q) {
                        const double odds = q == p ? now : from.odds_at((own_beg + own_end) / 2, q);
                        double x = odds > 0.0 ? -std::log1p(std::exp(-odds)) : odds - std::log1p(std::exp(odds));
                        for (auto e = std::lower_bound(there[q].errors.begin(), there[q].errors.end(), own_beg, [](const auto& a, int32_t b) { return a.at < b; }); e != there[q].errors.end() && e->at < own_end; ++e) x += (double)e->cost;
                        if (q == p) mine = x;
                        else if (x > -HUGE_VAL) others = std::max(others, x) + std::log1p(std::exp(std::min(others, x) - std::max(others, x)));
                    }
                    around = others == -HUGE_VAL ? HUGE_VAL : mine - others;
                }
                if (std::max(now, around) < -5.0) return; // it is from elsewhere
                uint64_t slen = 0;
                for (int32_t k = from_v; k <= to_v; ++k) slen += R.runs[(size_t)k];
                if (slen > UINT32_MAX) return;
                if (pools.back().size() + slen > (size_t)UINT32_MAX) pools.emplace_back();
                std::string& pool = pools.back();
                const uint32_t off = (uint32_t)pool.size();
                const uint16_t pool_id = (uint16_t)(tid * 64u + (pools.size() - 1u));
                for (int32_t k = from_v; k <= to_v; ++k) pool.append((size_t)R.runs[(size_t)k], R.bases[(size_t)k]);
                out.push_back({mhash, (uint32_t)(it - places.begin()), off, (uint32_t)slen, pool_id, (uint16_t)kind, (float)now, (float)around});
            };
            for (const uint32_t cop : at.aln.cigar) {
                const uint32_t op = cop & 3u;
                const auto len = (int32_t)(cop >> 2);
                if (op == 1u) { v += len; continue; }
                for (; it != last; ) {
                    if (from_v < 0) {
                        if (it->beg >= u + len) break;
                        if (op != 0u || it->beg < u) { ++it; continue; } // the read does not have its first run
                        from_v = v + it->beg - u;
                    }
                    if (it->end - 1 >= u + len) break;
                    if (op == 0u) take(v + it->end - 1 - u);
                    from_v = -1;
                    ++it;
                }
                u += len;
                if (op == 0u) v += len;
            }
        }
    }, (use_p1_stream[kind] || active_rids[kind].size() * 4u < kinds[kind].reads->size()) ? &active_rids[kind] : nullptr);
    std::vector<std::vector<uint32_t>>().swap(active_rids);
    // FREE HpcIndex (1.2+ GiB) BEFORE streaming Pass-1 unique placements into tl_shown/tl_pools!
    std::vector<HpcIndex>().swap(index);
    carina::trim_heap();
    for (size_t kind = 0; kind < Q; ++kind) {
        if (!use_p1_stream[kind]) continue;
        #pragma omp parallel num_threads(n_threads)
        {
            const size_t tid = (size_t)omp_get_thread_num();
            auto& out = tl_shown[tid];
            auto& pools = tl_pools[tid];
            carina::RLESeq R;
            carina_ext::FastAln aln_tmp;
            std::vector<uint32_t> cig_buf;
            #pragma omp for schedule(static, 1)
            for (int t = 0; t < nt; ++t) {
                const std::string& pth = p1_paths[kind][(size_t)t];
                if (pth.empty()) continue;
                FILE* fp = std::fopen(pth.c_str(), "rb");
                if (fp) {
                    DiskU1Hdr hdr{};
                    while (std::fread(&hdr, sizeof(DiskU1Hdr), 1u, fp) == 1u) {
                        if (hdr.cig_len > 0u) {
                            if (cig_buf.size() < hdr.cig_len) cig_buf.resize(hdr.cig_len);
                            if (std::fread(cig_buf.data(), sizeof(uint32_t), hdr.cig_len, fp) != hdr.cig_len) break;
                        }
                        if (!over_a_place(hdr.cid, hdr.u_beg, hdr.u_end)) continue;
                        if (hdr.rc) kinds[kind].reads->decode_rle_rc(hdr.rid, R);
                        else kinds[kind].reads->decode_rle(hdr.rid, R);
                        const int L = (int)R.bases.size();
                        aln_tmp.u_beg = hdr.u_beg; aln_tmp.u_end = hdr.u_end;
                        aln_tmp.v_beg = hdr.v_beg; aln_tmp.v_end = hdr.v_end;
                        const uint64_t mhash = placement_mol_hash(hdr.cid, aln_tmp, R);
                        const auto last = places.begin() + first[hdr.cid + 1];
                        auto it = std::partition_point(places.begin() + first[hdr.cid], last, [&](const VersionPlace& d) { return d.beg <= hdr.u_beg; });
                        int32_t u = hdr.u_beg, v = hdr.v_beg, from_v = -1;
                        auto take1 = [&](int32_t to_v) {
                            if (from_v == 0 || to_v == L - 1) return;
                            uint64_t slen = 0;
                            for (int32_t k = from_v; k <= to_v; ++k) slen += R.runs[(size_t)k];
                            if (slen > UINT32_MAX) return;
                            if (pools.back().size() + slen > (size_t)UINT32_MAX) pools.emplace_back();
                            std::string& pool = pools.back();
                            const uint32_t off = (uint32_t)pool.size();
                            const uint16_t pool_id = (uint16_t)(tid * 64u + (pools.size() - 1u));
                            for (int32_t k = from_v; k <= to_v; ++k) pool.append((size_t)R.runs[(size_t)k], R.bases[(size_t)k]);
                            out.push_back({mhash, (uint32_t)(it - places.begin()), off, (uint32_t)slen, pool_id, (uint16_t)kind, (float)HUGE_VAL, (float)HUGE_VAL});
                        };
                        for (uint32_t ci = 0; ci < hdr.cig_len; ++ci) {
                            const uint32_t cop = cig_buf[ci];
                            const uint32_t op = cop & 3u;
                            const auto len = (int32_t)(cop >> 2);
                            if (op == 1u) { v += len; continue; }
                            for (; it != last; ) {
                                if (from_v < 0) {
                                    if (it->beg >= u + len) break;
                                    if (op != 0u || it->beg < u) { ++it; continue; }
                                    from_v = v + it->beg - u;
                                }
                                if (it->end - 1 >= u + len) break;
                                if (op == 0u) take1(v + it->end - 1 - u);
                                from_v = -1;
                                ++it;
                            }
                            u += len;
                            if (op == 0u) v += len;
                        }
                    }
                    std::fclose(fp);
                }
                std::remove(pth.c_str());
            }
        }
    }
    cleanup_p1_files();
    auto seq_of = [&](const ShownVersion& r) noexcept -> std::string_view {
        const std::string& p = tl_pools[r.tid / 64u][r.tid % 64u];
        return std::string_view(p.data() + r.off, r.len);
    };
    size_t tot_shown = 0;
    for (const auto& v : tl_shown) tot_shown += v.size();
    std::vector<ShownVersion> shown;
    shown.reserve(tot_shown);
    for (auto& v : tl_shown) { shown.insert(shown.end(), v.begin(), v.end()); std::vector<ShownVersion>().swap(v); }
    std::vector<std::vector<ShownVersion>>().swap(tl_shown);
    // Filter out differences that lie inside placed sites first, then flatten & canonically partition into 64 thread-independent slices!
    for (size_t q = 0; q < Q; ++q) {
        auto& there = elsewhere[q];
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (size_t k = 0; k < there.differences.size(); ++k) {
            std::erase_if(there.differences[k], [&](const Difference& d) {
                const uint32_t f0 = first[d.cid], f1 = first[d.cid + 1];
                const auto it = std::partition_point(place_raw_end.begin() + f0, place_raw_end.begin() + f1, [&](uint32_t e) { return e <= d.at; });
                const size_t pi = (size_t)(it - place_raw_end.begin());
                return pi < f1 && place_raw_beg[pi] < d.at + d.n;
            });
        }
        size_t tot_df = 0;
        for (const auto& dv : there.differences) tot_df += dv.size();
        std::vector<Difference> all_df;
        all_df.reserve(tot_df);
        for (auto& dv : there.differences) {
            all_df.insert(all_df.end(), dv.begin(), dv.end());
            std::vector<Difference>().swap(dv);
        }
        par_sort_det(all_df, [](const Difference& a, const Difference& b) {
            if (a.cid != b.cid) return a.cid < b.cid;
            if (a.at != b.at) return a.at < b.at;
            if (a.n != b.n) return a.n < b.n;
            if (a.m != b.m) return a.m < b.m;
            if (a.seq_w != b.seq_w) return a.seq_w < b.seq_w;
            return a.mol_hash < b.mol_hash;
        });
        constexpr size_t kDiffSlices = 64u;
        there.differences.assign(kDiffSlices, {});
        for (size_t s = 0; s < kDiffSlices; ++s) {
            const size_t b0 = (s * tot_df) / kDiffSlices, b1 = ((s + 1u) * tot_df) / kDiffSlices;
            there.differences[s].assign(all_df.begin() + (ptrdiff_t)b0, all_df.begin() + (ptrdiff_t)b1);
        }
    }

    std::vector<uint64_t> mol_hashes;
    mol_hashes.reserve(shown.size() / 8u + 1024u);
    for (const auto& r : shown) mol_hashes.push_back(r.mol_hash);
    for (size_t q = 0; q < Q; ++q) for (const auto& dv : elsewhere[q].differences) for (const auto& d : dv) if (d.mol_hash != 0) mol_hashes.push_back(d.mol_hash);
    par_sort_det(mol_hashes, std::less<uint64_t>{});
    mol_hashes.erase(std::unique(mol_hashes.begin(), mol_hashes.end()), mol_hashes.end());
    auto mol_id_of = [&](uint64_t h) noexcept -> uint32_t {
        return (uint32_t)(std::lower_bound(mol_hashes.begin(), mol_hashes.end(), h) - mol_hashes.begin());
    };
    for (size_t q = 0; q < Q; ++q) {
        for (auto& dv : elsewhere[q].differences) {
            for (auto& d : dv) if (d.mol_hash != 0) d.mol_id = mol_id_of(d.mol_hash);
        }
    }

    par_sort_det(shown, [&](const auto& a, const auto& b) {
        if (a.place != b.place) return a.place < b.place;
        if (a.kind != b.kind) return a.kind < b.kind;
        const std::string_view sa = seq_of(a), sb = seq_of(b);
        if (sa != sb) return sa < sb;
        return std::tie(a.mol_hash, a.now, a.around) < std::tie(b.mol_hash, b.now, b.around);
    });

    std::vector<VersionLaw::Place> judged(places.size());
    for (size_t p = 0; p < places.size(); ++p) {
        const std::string& s = contigs[places[p].cid].seq;
        const size_t beg = place_raw_beg[p], end = place_raw_end[p], beside = (size_t)ReadErrors::kBeside;
        judged[p] = {s.substr(beg - beside, beside), s.substr(end, beside), {s.substr(beg, end - beg)}, {}, 0};
    }
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 16)
    for (size_t p = 0; p < places.size(); ++p) {
        auto& at = judged[p];
        const std::string present = at.versions[0];
        std::unordered_map<std::string, uint32_t> version_of{{present, 0u}};
        const auto end = std::partition_point(shown.begin(), shown.end(), [&](const ShownVersion& r) { return r.place <= p; });
        for (auto i = std::partition_point(shown.begin(), end, [&](const ShownVersion& r) { return r.place < p; }), j = i; i != end; i = j) {
            while (j != end && j->kind == i->kind) ++j;
            const std::span<const ShownVersion> here(i, j); // of one kind
            const double by = raised_until(here, usual[here[0].kind][places[p].cid]);
            for (size_t k = 0, next = 0; k < here.size(); k = next) {
                const std::string_view sk = seq_of(here[k]);
                std::string sk_str(sk);
                const auto [version, is_new] = version_of.emplace(sk_str, (uint32_t)at.versions.size());
                if (is_new) at.versions.push_back(std::move(sk_str));
                const uint16_t vid = (uint16_t)version->second, kid = here[0].kind;
                double reads = 0.0;
                for (; next < here.size() && seq_of(here[next]) == sk; ++next) {
                    const double w = 1.0 / (1.0 + std::exp(-(double)here[next].now - by));
                    reads += w;
                    if (!mol_hashes.empty() && vid < 255u && kid < 255u) at.mol_obs.push_back({mol_id_of(here[next].mol_hash), (uint16_t)std::lround(std::clamp(w, 0.0, 1.0) * 65535.0), (uint8_t)vid, (uint8_t)kid});
                }
                at.shown.push_back({version->second, here[0].kind, reads});
            }
        }
    }
    std::vector<ShownVersion>().swap(shown);
    std::vector<std::vector<std::string>>().swap(tl_pools);
    carina::trim_heap();
    for (const auto& p : judged) for (const auto& r : p.shown) elsewhere[r.kind].depth += r.reads / (double)places.size();

    std::vector<uint8_t> mol_tie(mol_hashes.size(), 0u);
    for (size_t m = 0; m < mol_hashes.size(); ++m) mol_tie[m] = (mol_hashes[m] & 2ULL) ? 1u : 0u;
    const size_t n_mols = mol_hashes.size();
    std::vector<uint64_t>().swap(mol_hashes);
    carina::trim_heap();
    VersionLaw law;
    law.judge(judged, std::move(elsewhere), contigs, nt, n_mols, mol_tie.empty() ? nullptr : mol_tie.data());
    std::vector<uint8_t>().swap(mol_tie);
    carina::trim_heap();
    size_t n_changed = 0;
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1) reduction(+:n_changed)
    for (size_t c = 0; c < C; ++c) {
        if (first[c] == first[c + 1]) continue;
        std::string s;
        int32_t from = 0;
        auto copy = [&](int32_t to) { for (; from < to; ++from) s.append((size_t)rle[c].runs[(size_t)from], rle[c].bases[(size_t)from]); };
        for (uint32_t p = first[c]; p < first[c + 1]; ++p) {
            if (judged[p].right == 0) continue;
            copy(places[p].beg);
            s += judged[p].versions[judged[p].right];
            from = places[p].end;
            ++n_changed;
        }
        if (from == 0) continue;
        copy((int32_t)rle[c].bases.size());
        bool flipped = false;
        contigs[c].seq = carina::canonicalize_contig(s, contigs[c].is_circular, &flipped);
        if (flipped && contig_flipped) (*contig_flipped)[c] ^= 1u;
    }
    std::cerr << "[CARINA-EXT-POL] Versions that reads show in " << std::fixed << std::setprecision(2) << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()
              << "s | places=" << places.size() << " changed=" << n_changed << " | errors by context:";
    for (size_t q = 0; q < Q; ++q) { const auto worst = law.errors[q].worst(); std::cerr << (kinds[q].is_short ? " short reads" : " long reads") << " most at " << worst.first << ", " << std::setprecision(3) << worst.second << " of them" << (q + 1 < Q ? ";" : ""); }
    std::cerr << "\n";
    return n_changed;
}

} // namespace carina::v10
