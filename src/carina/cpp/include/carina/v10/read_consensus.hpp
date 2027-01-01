#pragma once

#include "carina/v10/aln_pieces.hpp"
#include "carina/v10/edit_distance.hpp"
#include "carina/v10/hap_ec.hpp"
#include "carina/v10/hpc_seed.hpp"
#include "carina/v10/read_placements.hpp"
#include "carina/v10/read_support.hpp"
#include "carina/v10/types.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace carina::v10 {

// =============================================================================
// Consensus by the likeliest read
//
// Votes per column fail where reads disagree about the length of a low-complexity array: their insertions and
// deletions fall into different columns, none of them reaches a majority, and what remains is a mixture that occurs in
// no read. Such places betray themselves by 31-mers that no read confirms. There the contig takes over the sequence that
// makes all reads across the place most likely. Every read comes either from here, with a chance that falls geometrically
// with its edit distance to the sequence, or from another contig that it fits as well. How well it fits elsewhere and on
// either side of the place is measured by its alignments; how much reads scatter is learned at the place itself, for every
// sequence that is considered. Reads that end within the place tell which words it has. The search starts from the sequences
// that reads show. The best of them has the right number of copies of what is repeated, but also all errors of its read; so
// the reads are aligned with it, and as long as that makes them likelier it is changed to what most of them show.
// =============================================================================
namespace detail {

struct UnconfirmedPlace {
    uint32_t cid = 0;
    int32_t beg = 0, end = 0;         // run-length tokens of the contig
    int64_t raw_beg = 0, raw_end = 0; // the same in bases
};

// What one read shows at a place, and the log-odds that it is from here rather than from any other contig it fits, if just
// this is the sequence here.
struct ObservedSegment {
    uint32_t place = 0;
    float odds = 0.0f;
    std::string seq;
};

// What reads show along a sequence, base by base.
class SequenceVotes {
public:
    void start(const std::string& s) {
        s_ = s;
        all_ = 0.0;
        shown_.assign(s.size(), {});
        gained_.assign(s.size() + 1, {});
    }
    static void record_steps(const std::string& s, const std::string& r, int32_t apart, EditPath& path, std::vector<uint8_t>& steps) {
        steps.clear();
        if (apart == 0 && r.size() == s.size()) return;
        steps.reserve(std::max(s.size(), r.size()) + (size_t)std::max<int32_t>(0, apart));
        path.backwards(s, r, apart, [&](EditPath::Step step) { steps.push_back((uint8_t)step); });
    }
    void add_recorded(const std::string& r, int32_t apart, double weight, const std::vector<uint8_t>& steps) {
        all_ += weight;
        if (apart == 0 && r.size() == s_.size()) {
            for (size_t i = 0; i < s_.size(); ++i) shown_[i][(size_t)carina::base2code(s_[i])] += weight;
            return;
        }
        size_t i = s_.size(), j = r.size();
        std::string gained;
        auto put_gained = [&] {
            if (gained.empty()) return;
            std::reverse(gained.begin(), gained.end());
            gained_[i].push_back({std::move(gained), weight});
            gained.clear();
        };
        for (uint8_t st : steps) {
            const auto step = (EditPath::Step)st;
            if (step == EditPath::kGained) { gained += r[--j]; continue; }
            put_gained();
            shown_[--i][step == EditPath::kLost ? 4 : (size_t)carina::base2code(r[--j])] += weight;
        }
        put_gained();
    }
    // A read that differs by `apart` edits.
    void add(const std::string& r, int32_t apart, double weight) {
        all_ += weight;
        if (apart == 0 && r.size() == s_.size()) {
            for (size_t i = 0; i < s_.size(); ++i) shown_[i][(size_t)carina::base2code(s_[i])] += weight;
            return;
        }
        size_t i = s_.size(), j = r.size();
        std::string gained; // backwards
        auto put_gained = [&] {
            if (gained.empty()) return;
            std::reverse(gained.begin(), gained.end());
            gained_[i].push_back({std::move(gained), weight});
            gained.clear();
        };
        path_.backwards(s_, r, apart, [&](EditPath::Step step) {
            if (step == EditPath::kGained) { gained += r[--j]; return; }
            put_gained();
            shown_[--i][step == EditPath::kLost ? 4 : (size_t)carina::base2code(r[--j])] += weight;
        });
        put_gained();
    }
    // The sequence that differs least from all reads if they are aligned like this.
    std::string consensus(int par_threads = 1) {
        std::string out;
        for (size_t i = 0; i <= s_.size(); ++i) {
            if (auto& versions = gained_[i]; !versions.empty()) {
                std::sort(versions.begin(), versions.end());
                size_t w = 0;
                double rest = all_;
                for (size_t k = 0; k < versions.size(); ++k) {
                    rest -= versions[k].second;
                    if (k > 0 && versions[k].first == versions[w].first) versions[w].second += versions[k].second;
                    else if (k > 0) { if (++w != k) versions[w] = std::move(versions[k]); }
                }
                versions.resize(w + 1);
                const double w_empty = std::max(0.0, rest);
                const double w_nonempty = all_ - rest;
                // Exact Levenshtein triangle-inequality proof: since |a| >= 1 for all k <= w and d(a,b) >= |b| - |a|,
                // cost(a) - cost("") >= |a| * (w_empty - w_nonempty) > 0 strictly whenever w_empty > w_nonempty!
                if (!(w_empty > w_nonempty + 1e-12)) {
                    versions.push_back({std::string(), w_empty});
                    const size_t nv = versions.size();
                    size_t max_vl = 0;
                    for (size_t k = 0; k < nv; ++k) max_vl = std::max(max_vl, versions[k].first.size());
                    if (par_threads > 1 && nv >= 3u && nv * max_vl >= 8192u) {
                        // Precompute full symmetric integer distance matrix in parallel over upper-triangle pairs!
                        std::vector<std::pair<uint32_t, uint32_t>> pairs;
                        pairs.reserve((nv * (nv - 1u)) / 2u);
                        for (uint32_t a = 0; a < (uint32_t)nv; ++a) {
                            for (uint32_t b = a + 1u; b < (uint32_t)nv; ++b) {
                                if (!versions[a].first.empty() && !versions[b].first.empty()) pairs.push_back({a, b});
                            }
                        }
                        std::vector<int32_t> dmat(nv * nv, 0);
                        for (size_t a = 0; a < nv; ++a) {
                            dmat[a * (nv - 1u) + (nv - 1u)] = 0;
                            if (versions[nv - 1u].first.empty()) {
                                dmat[a * nv + (nv - 1u)] = (int32_t)versions[a].first.size();
                                dmat[(nv - 1u) * nv + a] = (int32_t)versions[a].first.size();
                            }
                        }
                        #pragma omp parallel num_threads(par_threads)
                        {
                            EditDistance tl_d;
                            uint32_t last_a = UINT32_MAX;
                            #pragma omp for schedule(dynamic, 1)
                            for (size_t pi = 0; pi < pairs.size(); ++pi) {
                                const auto [a, b] = pairs[pi];
                                if (a != last_a) { tl_d.prepare(versions[a].first); last_a = a; }
                                const int32_t d_ab = tl_d.against_prepared(versions[b].first);
                                dmat[(size_t)a * nv + b] = d_ab;
                                dmat[(size_t)b * nv + a] = d_ab;
                            }
                        }
                        size_t best_v = 0;
                        double least = HUGE_VAL;
                        for (size_t a = 0; a < nv; ++a) {
                            double sum = 0.0;
                            for (size_t b = 0; b < nv && sum <= least; ++b) if (b != a) sum += (double)dmat[a * nv + b] * versions[b].second;
                            if (sum < least || (sum == least && versions[a].second > versions[best_v].second)) { best_v = a; least = sum; }
                        }
                        out += versions[best_v].first;
                    } else {
                        // Single-thread prepared medoid with empty-string O(1) distance!
                        size_t best_v = nv - 1u; // check empty string first in O(nv) to tighten `least` immediately!
                        double least = 0.0;
                        for (size_t b = 0; b + 1u < nv; ++b) least += (double)versions[b].first.size() * versions[b].second;
                        for (size_t a = 0; a + 1u < nv; ++a) {
                            double sum = (double)versions[a].first.size() * versions[nv - 1u].second;
                            if (sum > least) continue;
                            distance_.prepare(versions[a].first);
                            for (size_t b = 0; b + 1u < nv && sum <= least; ++b) {
                                if (b != a) sum += (double)distance_.against_prepared(versions[b].first) * versions[b].second;
                            }
                            if (sum < least || (sum == least && (versions[a].second > versions[best_v].second || (versions[a].second == versions[best_v].second && a < best_v)))) {
                                best_v = a; least = sum;
                            }
                        }
                        out += versions[best_v].first;
                    }
                }
            }
            if (i == s_.size()) break;
            const auto now = (size_t)carina::base2code(s_[i]);
            size_t most = now;
            for (size_t x = 0; x < 5; ++x) if (shown_[i][x] > shown_[i][most]) most = x;
            if (most < 4) out += carina::code2base((uint8_t)most);
        }
        return out;
    }

private:
    std::string s_;
    double all_ = 0.0;
    std::vector<std::array<double, 5>> shown_;                      // of every base: weight of the reads that show 0-3, or nothing
    std::vector<std::vector<std::pair<std::string, double>>> gained_; // before every base, and behind the last one
    EditPath path_;
    EditDistance distance_;
};

static inline double log_one_plus_exp(double x) { return std::max(x, 0.0) + std::log1p(std::exp(-std::abs(x))); }

constexpr int kWitness = 31; // reads confirm a sequence by words of so many bases

// Visits every word of a sequence that reads do not confirm: visit(where it begins).
template <class Visit>
inline void each_unconfirmed(std::string_view s, const ReadSupport& support, const Visit& visit) {
    constexpr uint64_t kMask = (1ULL << (2 * kWitness)) - 1ULL;
    uint64_t kf = 0, kr = 0;
    int run = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i] == 'N' || s[i] == 'n') { run = 0; continue; }
        const uint64_t b = (uint64_t)carina::base2code(s[i]) & 3ULL;
        kf = ((kf << 2) | b) & kMask;
        kr = (kr >> 2) | ((3ULL - b) << (2 * kWitness - 2));
        if (++run >= kWitness && !support.confirmed(mix64_pol(std::min(kf, kr)))) visit(i + 1 - (size_t)kWitness);
    }
}

// Stretches of contig covered by words that no second read contains, in whole run-length tokens. Two of them are one
// place unless reads can be anchored in between, that is unless `min_between` tokens lie there. Places at a contig end
// have no far side; they go to `at_ends` and reach to the end. `share`: of all words of the contigs, those that are not confirmed.
// There are none if most of these words are to be expected in contigs without an error: where reads err at one base in seven hardly any of
// their words is right, and that nobody else has a word says nothing.
template <typename ContigT>
inline std::vector<UnconfirmedPlace> find_unconfirmed_places(const std::vector<ContigT>& contigs, const ReadSupport& support, int32_t min_between, [[maybe_unused]] int n_threads, double& share, std::vector<UnconfirmedPlace>* at_ends = nullptr) {
    constexpr int kK = kWitness;
    struct Piece { uint32_t cid; size_t beg, end; std::vector<std::pair<int64_t, int64_t>> found; }; // words that start in [beg, end)
    std::vector<Piece> pieces;
    constexpr size_t kPiece = 1 << 20;
    for (uint32_t c = 0; c < contigs.size(); ++c) for (size_t beg = 0; beg + kK <= contigs[c].seq.size(); beg += kPiece) pieces.push_back({c, beg, std::min(beg + kPiece, contigs[c].seq.size() - kK + 1), {}});
    uint64_t words = 0, unconfirmed = 0;
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1) reduction(+:words, unconfirmed)
    for (size_t q = 0; q < pieces.size(); ++q) {
        auto& [c, beg, end, found] = pieces[q];
        words += end - beg;
        each_unconfirmed(std::string_view(contigs[c].seq).substr(beg, end - beg + kK - 1), support, [&](size_t at) {
            const auto p = (int64_t)(beg + at);
            ++unconfirmed;
            if (found.empty() || p >= found.back().second) found.push_back({p, 0});
            found.back().second = p + kK;
        });
    }
    share = (double)(unconfirmed + 1) / (double)(words + 2);
    if (2.0 * support.by_chance >= share) return {};
    std::vector<std::vector<UnconfirmedPlace>> per((size_t)contigs.size());
    for (const auto& piece : pieces) for (const auto& [beg, end] : piece.found) {
        auto& out = per[piece.cid];
        if (out.empty() || beg >= out.back().raw_end) { UnconfirmedPlace u; u.cid = piece.cid; u.raw_beg = beg; out.push_back(u); }
        out.back().raw_end = end;
    }
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (size_t c = 0; c < contigs.size(); ++c) {
        const std::string& s = contigs[c].seq;
        auto& out = per[c];
        if (out.empty()) continue;
        int64_t at = 0;
        int32_t tok = 0;
        size_t j = 0;
        bool open = false;
        for (size_t i = 0; i < s.size(); ++tok) {
            size_t e = i + 1;
            while (e < s.size() && s[e] == s[i]) ++e;
            at = (int64_t)e;
            while (j < out.size()) {
                if (!open && at > out[j].raw_beg) { out[j].raw_beg = (int64_t)i; out[j].beg = tok; open = true; }
                if (!open || at < out[j].raw_end) break;
                out[j].raw_end = at; out[j].end = tok + 1; ++j; open = false;
            }
            i = e;
        }
        size_t w = 0;
        for (size_t k = 1; k < out.size(); ++k) {
            if (out[k].beg - out[w].end < min_between) { out[w].end = out[k].end; out[w].raw_end = out[k].raw_end; }
            else out[++w] = out[k];
        }
        if (!out.empty()) out.resize(w + 1);
        for (UnconfirmedPlace& u : out) {
            if (u.beg < min_between) u.raw_beg = 0;
            if (u.end + min_between > tok) u.raw_end = (int64_t)s.size();
        }
    }
    std::vector<UnconfirmedPlace> all;
    for (const auto& v : per) for (const UnconfirmedPlace& u : v) {
        if (u.raw_beg > 0 && u.raw_end < (int64_t)contigs[u.cid].seq.size()) all.push_back(u);
        else if (at_ends) at_ends->push_back(u);
    }
    return all;
}

} // namespace detail

// Near its end a contig is what one read or two show, with their errors, and nothing can be put right there for want of a far side. So
// it is cut back until the reads confirm it from its new end on for `anchored` tokens. Returns how many bases that takes.
template <typename ContigT>
inline uint64_t cut_unconfirmed_ends(std::vector<ContigT>& contigs, const ReadSupport& support, int32_t anchored, int n_threads, std::vector<uint8_t>* contig_flipped = nullptr) {
    using namespace detail;
    std::vector<UnconfirmedPlace> ends;
    double share = 0.0;
    find_unconfirmed_places(contigs, support, anchored, n_threads, share, &ends);
    uint64_t gone = 0;
    for (size_t k = ends.size(); k-- > 0;) { // the right end of a contig before its left one
        const UnconfirmedPlace& u = ends[k];
        std::string& s = contigs[u.cid].seq;
        const size_t was = s.size();
        if (contigs[u.cid].is_circular || (u.raw_beg == 0 && u.raw_end >= (int64_t)was)) continue; // it has no end; or no part that is any better
        if (u.raw_beg == 0) s.erase(0, (size_t)u.raw_end - (size_t)(kWitness - 1)); // the last word that is wrong is so because of its first base
        else s.resize((size_t)u.raw_beg + (size_t)(kWitness - 1));
        gone += was - s.size();
        if (k > 0 && ends[k - 1].cid == u.cid) continue;
        bool flipped = false;
        s = carina::canonicalize_contig(s, false, &flipped);
        if (flipped && contig_flipped && u.cid < contig_flipped->size()) (*contig_flipped)[u.cid] ^= 1u;
    }
    return gone;
}

struct ReadConsensusStats { size_t n_places = 0, n_spanned = 0, n_changed = 0; uint64_t bases_changed = 0; int32_t anchored = 0; }; // the last: tokens beside a place in which reads are anchored
struct ContigRange { uint32_t cid = 0; int64_t beg = 0, end = 0; }; // in bases

// One pass over the given reads. The first one (`open` empty) judges every unconfirmed place. A better sequence lets
// reads be anchored that could not be before: on return `open` holds the places that changed and those that share a
// placed read with one of them, and `readers` the reads that may come from there, for the next pass.
template <typename ContigT>
inline ReadConsensusStats settle_once(
    std::vector<ContigT>& contigs,
    const carina_ext::PackedReadStore& raw_store,
    const std::vector<uint8_t>* contig_hap,
    const ReadSupport& support,
    double eps_hpc,
    int n_threads,
    std::vector<uint32_t>& readers,
    std::vector<ContigRange>& open,
    double& unconfirmed, // share of the words of the contigs: found in the first pass
    std::vector<carina::RLESeq>* cached_rle = nullptr,
    std::vector<uint8_t>* dirty_ctg = nullptr,
    std::vector<std::vector<detail::UnconfirmedPlace>>* cached_places = nullptr,
    const std::vector<uint8_t>* circ_ctg_flag = nullptr,
    std::vector<uint32_t>* circ_readers_out = nullptr
) {
    using namespace detail;
    ReadConsensusStats st;
    const size_t C = contigs.size();
    std::vector<carina::RLESeq> local_rle;
    std::vector<carina::RLESeq>& rle = cached_rle ? *cached_rle : local_rle;
    if (rle.size() != C) rle.resize(C);
    uint64_t total = 0;
    #pragma omp parallel for num_threads(n_threads) reduction(+:total) schedule(dynamic, 4)
    for (size_t c = 0; c < C; ++c) {
        if (!dirty_ctg || (*dirty_ctg)[c]) rle[c] = carina::rle_encode(contigs[c].seq);
        total += rle[c].bases.size();
    }
    const HpcSeedParams sp = calibrate_hpc_seed(total * 20ULL, eps_hpc, 31, WordChance(), total);
    // Every window of W + K tokens holds a seed; a piece of contig is anchored by two.
    st.anchored = 2 * (sp.W + sp.K);
    double share = 0.0;
    std::vector<UnconfirmedPlace> places;
    if (open.empty() || !cached_places || cached_places->size() != C || !dirty_ctg) {
        places = find_unconfirmed_places(contigs, support, st.anchored, n_threads, share);
        if (open.empty()) unconfirmed = share;
        if (cached_places) {
            cached_places->assign(C, {});
            for (const auto& up : places) (*cached_places)[up.cid].push_back(up);
        }
    } else {
        std::vector<ContigT> sub_ctgs;
        std::vector<uint32_t> sub_map;
        for (uint32_t c = 0; c < (uint32_t)C; ++c) {
            if ((*dirty_ctg)[c]) { sub_ctgs.push_back(contigs[c]); sub_map.push_back(c); }
        }
        if (!sub_ctgs.empty()) {
            double sub_share = 0.0;
            auto sub_pl = find_unconfirmed_places(sub_ctgs, support, st.anchored, n_threads, sub_share);
            for (uint32_t c : sub_map) (*cached_places)[c].clear();
            for (auto& up : sub_pl) { up.cid = sub_map[up.cid]; (*cached_places)[up.cid].push_back(up); }
        }
        for (size_t c = 0; c < C; ++c) {
            const auto& cp = (*cached_places)[c];
            places.insert(places.end(), cp.begin(), cp.end());
        }
    }
    if (dirty_ctg) std::fill(dirty_ctg->begin(), dirty_ctg->end(), 0u);
    if (!open.empty()) {
        std::erase_if(places, [&](const UnconfirmedPlace& p) {
            const auto it = std::partition_point(open.begin(), open.end(), [&](const ContigRange& r) { return std::tie(r.cid, r.end) < std::tie(p.cid, p.raw_beg); });
            return it == open.end() || it->cid != p.cid || it->beg > p.raw_end;
        });
    }
    open.clear();
    // Symmetrically widen any unconfirmed place whose flanking sp.K-mers repeat locally (tandem STR/VNTR)
    // outward to locally unique flanking anchors (bounded by half the median read RLE length so reads still
    // span the widened place cleanly). Eliminates both repeat-copy alignment slip and the dv >= 0 contraction veto.
    if (!places.empty() && !raw_store.meta.empty()) {
        std::vector<int32_t> rlens;
        const size_t step = std::max<size_t>(1u, raw_store.meta.size() / 4096u);
        rlens.reserve(std::min<size_t>(raw_store.meta.size(), 4096u));
        for (size_t ri = 0; ri < raw_store.meta.size(); ri += step) {
            if (raw_store.meta[ri].rle_len >= 200u) rlens.push_back((int32_t)raw_store.meta[ri].rle_len);
        }
        int32_t max_span = 0;
        if (!rlens.empty()) {
            const size_t mid = rlens.size() / 2u;
            std::nth_element(rlens.begin(), rlens.begin() + (std::ptrdiff_t)mid, rlens.end());
            max_span = rlens[mid] / 2;
        }
        if (max_span > sp.K + 2 * st.anchored) {
            auto canon_rle_kmer = [&](const std::string& b, int32_t pos, int K) -> uint64_t {
                uint64_t kf = 0, kr = 0;
                for (int t = 0; t < K; ++t) {
                    const uint64_t x = (uint64_t)carina::base2code(b[(size_t)(pos + t)]) & 3ULL;
                    kf = (kf << 2) | x;
                    kr = (kr >> 2) | ((3ULL - x) << (2 * (K - 1)));
                }
                return mix64_pol(std::min(kf, kr));
            };
            const int Kloc = std::min(sp.K, 31);
            // Expand each place symmetrically on its contig, then merge any newly adjacent places (< st.anchored).
            for (auto& up : places) {
                const auto& R = rle[up.cid];
                const int32_t Lc = (int32_t)R.bases.size();
                if (up.end - up.beg >= max_span || Lc < 2 * st.anchored + Kloc) continue;
                const int32_t win_lo = std::max(0, up.beg - max_span);
                const int32_t win_hi = std::min(Lc, up.end + max_span);
                if (win_hi - win_lo < Kloc) continue;
                std::vector<uint64_t> kh;
                kh.reserve((size_t)(win_hi - win_lo - Kloc + 1));
                for (int32_t pos = win_lo; pos + Kloc <= win_hi; ++pos) kh.push_back(canon_rle_kmer(R.bases, pos, Kloc));
                std::sort(kh.begin(), kh.end());
                auto is_local_repeat = [&](int32_t pos) -> bool {
                    if (pos < win_lo || pos + Kloc > win_hi) return false;
                    const uint64_t h = canon_rle_kmer(R.bases, pos, Kloc);
                    const auto it = std::lower_bound(kh.begin(), kh.end(), h);
                    return it != kh.end() && (it + 1) != kh.end() && *it == h && *(it + 1) == h;
                };
                int32_t nb = up.beg, ne = up.end;
                while (nb > st.anchored && is_local_repeat(nb - Kloc) && (ne - (nb - 1)) <= max_span) --nb;
                while (ne + st.anchored < Lc && is_local_repeat(ne) && ((ne + 1) - nb) <= max_span) ++ne;
                // Only commit symmetric expansion when BOTH sides land on locally unique flanks (or within max_span)!
                if (nb < up.beg || ne > up.end) {
                    const bool left_ok = (nb == up.beg) || !is_local_repeat(nb - Kloc);
                    const bool right_ok = (ne == up.end) || !is_local_repeat(ne);
                    if (left_ok && right_ok && (ne - nb) <= max_span) {
                        for (int32_t t = up.beg; t > nb; --t) up.raw_beg -= (int64_t)R.runs[(size_t)(t - 1)];
                        for (int32_t t = up.end; t < ne; ++t) up.raw_end += (int64_t)R.runs[(size_t)t];
                        up.beg = nb;
                        up.end = ne;
                    }
                }
            }
            // Merge any places on the same contig that now sit within < st.anchored tokens after repeat widening.
            size_t wp = 0;
            for (size_t k = 1; k < places.size(); ++k) {
                if (places[k].cid == places[wp].cid && places[k].beg - places[wp].end < st.anchored) {
                    places[wp].end = std::max(places[wp].end, places[k].end);
                    places[wp].raw_end = std::max(places[wp].raw_end, places[k].raw_end);
                } else {
                    places[++wp] = places[k];
                }
            }
            places.resize(wp + 1u);
        }
    }
    st.n_places = places.size();
    if (places.empty()) return st;
    std::vector<uint32_t> first(C + 1, 0u); // places of contig c: [first[c], first[c + 1])
    for (const auto& p : places) ++first[p.cid + 1];
    for (size_t c = 0; c < C; ++c) first[c + 1] += first[c];
    std::vector<uint8_t> ctg_has_place(C, 0u);
    std::vector<std::vector<int32_t>> nearest_place_dist(C);
    for (size_t c = 0; c < C; ++c) {
        if (first[c] == first[c + 1]) continue;
        ctg_has_place[c] = 1u;
        const size_t nblk = (rle[c].bases.size() >> 8) + 1u;
        nearest_place_dist[c].assign(nblk, INT32_MAX / 4);
        uint32_t cur_p = first[c];
        for (size_t blk = 0; blk < nblk; ++blk) {
            const int32_t blo = (int32_t)(blk << 8), bhi = blo + 255;
            while (cur_p + 1u < first[c + 1] && places[cur_p].end <= blo) ++cur_p;
            int32_t best_d = INT32_MAX / 4;
            for (uint32_t pk = (cur_p > first[c] ? cur_p - 1u : cur_p); pk < first[c + 1]; ++pk) {
                const int32_t pb = places[pk].beg, pe = places[pk].end;
                const int32_t d = (bhi < pb) ? (pb - bhi) : (blo >= pe ? (blo - pe + 1) : 0);
                if (d < best_d) best_d = d;
                if (pb > bhi) break;
            }
            nearest_place_dist[c][blk] = best_d;
        }
    }
    HpcIndex idx;
    idx.build_from_contigs(rle, sp.K, sp.W, n_threads);

    // L2-resident 2 MiB bitset for reads with L <= 32,768 RLE tokens (>99.8% of reads; UL reads >32,768 bypass bloom with 0 FN!):
    static constexpr int32_t kBloomMaxReadRle = 32768;
    const int32_t bloom_pad = kBloomMaxReadRle + 1024;
    uint64_t span_rle = 0;
    for (size_t cid = 0; cid < C; ++cid) {
        if (first[cid] == first[cid + 1]) continue;
        const int32_t clen = (int32_t)rle[cid].bases.size();
        int32_t cur_lo = -1, cur_hi = -1;
        for (uint32_t p = first[cid]; p < first[cid + 1]; ++p) {
            const int32_t lo = std::max(0, places[p].beg - bloom_pad);
            const int32_t hi = std::min(clen, places[p].end + bloom_pad);
            if (cur_lo < 0) { cur_lo = lo; cur_hi = hi; }
            else if (lo <= cur_hi) { cur_hi = std::max(cur_hi, hi); }
            else { span_rle += (uint64_t)(cur_hi - cur_lo); cur_lo = lo; cur_hi = hi; }
        }
        if (cur_lo >= 0) span_rle += (uint64_t)(cur_hi - cur_lo);
    }
    const bool use_bloom = (span_rle * 4ULL < total && readers.size() >= 4096u);
    static constexpr size_t kPlaceBloomWords = 1u << 18; // 262,144 uint64_t = 2 MiB
    static constexpr uint64_t kPlaceBloomMask = (uint64_t)(kPlaceBloomWords - 1u);
    std::vector<uint64_t> place_bloom;
    if (use_bloom) {
        place_bloom.assign(kPlaceBloomWords, 0ULL);
        for (int s = 0; s < HpcIndex::N_SHARDS; ++s) {
            for (const auto& ke : idx.shard_keys[s]) {
                bool near_p = false;
                for (uint32_t j = 0; j < ke.len; ++j) {
                    const uint64_t val = idx.postings[(size_t)(ke.beg + j)];
                    const uint32_t cid_h = HpcIndex::unpack_rid(val);
                    if (!ctg_has_place[cid_h]) continue;
                    const int32_t pos = (int32_t)HpcIndex::unpack_pos(val);
                    const auto last = places.begin() + first[cid_h + 1];
                    const auto it = std::partition_point(places.begin() + first[cid_h], last, [&](const UnconfirmedPlace& up) { return up.end + bloom_pad <= pos; });
                    if (it != last && it->beg - bloom_pad <= pos) { near_p = true; break; }
                }
                if (near_p) {
                    const uint64_t h = mix_key128(ke.key);
                    place_bloom[(h >> 6) & kPlaceBloomMask] |= (1ULL << (h & 63u));
                }
            }
        }
    }

    const bool collect_circ = (circ_ctg_flag != nullptr && circ_readers_out != nullptr);
    static constexpr size_t kCircBloomWords = 1u << 15; // 256 KiB L2-resident filter (0 FN)
    static constexpr uint64_t kCircBloomMask = (uint64_t)(kCircBloomWords - 1u);
    std::vector<uint64_t> circ_bloom;
    if (collect_circ) {
        circ_bloom.assign(kCircBloomWords, 0ULL);
        for (int s = 0; s < HpcIndex::N_SHARDS; ++s) {
            for (const auto& ke : idx.shard_keys[s]) {
                bool any_c = false;
                for (uint32_t j = 0; j < ke.len; ++j) {
                    if ((*circ_ctg_flag)[HpcIndex::unpack_rid(idx.postings[(size_t)(ke.beg + j)])]) { any_c = true; break; }
                }
                if (any_c) {
                    const uint64_t h = mix_key128(ke.key);
                    circ_bloom[(h >> 6) & kCircBloomMask] |= (1ULL << (h & 63u));
                }
            }
        }
    }
    const carina_ext::ReadWindows pages(raw_store, 64, (readers.size() == raw_store.size()) ? nullptr : &readers);
    struct Near { uint32_t rid, beg, end; }; // a read and the places [beg, end) under one of its placements
    std::vector<std::vector<Near>> tl_near((size_t)std::max(1, n_threads));
    std::vector<std::vector<ObservedSegment>> tl_seen((size_t)std::max(1, n_threads));
    std::vector<std::vector<uint32_t>> tl_circ((size_t)(collect_circ ? std::max(1, n_threads) : 0));
    #pragma omp parallel num_threads(n_threads)
    {
        const size_t tid_c = (size_t)omp_get_thread_num();
        auto& seen = tl_seen[tid_c];
        auto& near = tl_near[tid_c];
        struct Hits {
            uint64_t weight = 0; uint32_t cid = 0; uint8_t rc = 0;
            HitAxes::Anchor lo, hi;
            size_t start = 0, end = 0;
            std::vector<std::pair<size_t, size_t>> extra;
        };
        struct Cut { uint32_t place; int32_t v_beg, v_end; bool spanned; int32_t left, right; }; // tokens of the read on the contig's strand; where its alignments end
        struct Placement { uint32_t cid; uint8_t rc; std::vector<Cut> cuts; };
        carina::RLESeq fwd, rev, slice;
        std::vector<HpcMin> mins;
        HitAxes hits;
        std::vector<Hits> cand;
        std::vector<Placement> put;
        std::vector<ReadPlacement> from_there; // what the alignments of each of them show
        PlacementOdds from;
        std::vector<std::pair<int32_t, int32_t>> anc;
        carina_ext::AlnScratch sc;
        carina_ext::PolGotohScratch gs;
        #pragma omp for schedule(dynamic)
        for (size_t b = 0; b < pages.size(); ++b) for (uint32_t rid : pages[b]) {
            if (raw_store.meta[rid].rle_len < 200u) continue;
            raw_store.decode_rle(rid, fwd);
            const int L = (int)fwd.bases.size();
            idx.extract_minimizers(fwd.bases, mins);
            if (collect_circ) {
                bool hits_circ = false;
                for (size_t mi = 0; mi < mins.size() && !hits_circ; ++mi) {
                    const uint64_t h = mins[mi].hash;
                    if (((circ_bloom[(h >> 6) & kCircBloomMask] >> (h & 63u)) & 1ULL) == 0ULL) continue;
                    const auto* ke = idx.find_span(mins[mi].key, h);
                    if (!ke) continue;
                    for (uint32_t j = 0; j < ke->len; ++j) {
                        if ((*circ_ctg_flag)[HpcIndex::unpack_rid(idx.postings[(size_t)(ke->beg + j)])]) { hits_circ = true; break; }
                    }
                }
                if (hits_circ) tl_circ[tid_c].push_back(rid);
            }
            if (use_bloom && L <= kBloomMaxReadRle) {
                uint32_t bloom_hits = 0;
                for (const auto& m : mins) bloom_hits += (uint32_t)((place_bloom[(m.hash >> 6) & kPlaceBloomMask] >> (m.hash & 63u)) & 1ULL);
                if (bloom_hits < 3u) continue;
            }
            const uint32_t max_dg = (uint32_t)std::max(128, std::min(1000, (int)std::ceil(4.0 * eps_hpc * (double)L) + 128));
            const int32_t max_seed_dist = L + (int32_t)max_dg + 256;
            uint32_t rel_seed_hits = 0;
            for (size_t mi = 0; mi < mins.size() && rel_seed_hits < 3u; ++mi) {
                if (mi + 12u < mins.size()) idx.prefetch_span(mins[mi + 12u].hash);
                const auto& m = mins[mi];
                const auto* ke = idx.find_span(m.key, m.hash);
                if (!ke) continue;
                for (uint32_t j = 0; j < ke->len; ++j) {
                    const uint64_t val = idx.postings[(size_t)(ke->beg + j)];
                    const uint32_t cid_h = HpcIndex::unpack_rid(val);
                    if (!ctg_has_place[cid_h]) continue;
                    const int32_t pos_h = (int32_t)HpcIndex::unpack_pos(val);
                    if (nearest_place_dist[cid_h][(size_t)(pos_h >> 8)] <= max_seed_dist) {
                        if (++rel_seed_hits >= 3u) break;
                    }
                }
            }
            if (rel_seed_hits < 3u) continue;
            hits.clear();
            for (size_t mi = 0; mi < mins.size(); ++mi) {
                if (mi + 12u < mins.size()) idx.prefetch_span(mins[mi + 12u].hash);
                const auto& m = mins[mi];
                const auto* ke = idx.find_span(m.key, m.hash);
                if (!ke) continue;
                for (uint32_t j = 0; j < ke->len; ++j) {
                    const uint64_t val = idx.postings[(size_t)(ke->beg + j)];
                    const uint32_t cid_h = HpcIndex::unpack_rid(val);
                    const uint8_t rc = (m.ori != HpcIndex::unpack_ori(val)) ? 1u : 0u;
                    hits.push_back(WeightedHit::make(cid_h, rc, (int32_t)HpcIndex::unpack_pos(val), rc ? (L - (int32_t)m.pos - sp.K) : (int32_t)m.pos, ke->raw_occ));
                }
            }
            hits.sort();
            // Colinear groups of seeds; two groups on either side of an unconfirmed place are one placement.
            cand.clear();
            for (size_t i = 0; i < hits.size(); ) {
                const auto grp = hits.gather(i, max_dg);
                const size_t j = grp.end;
                if (grp.count >= 3) {
                    Hits h;
                    h.cid = hits[i].v(); h.rc = hits[i].rc();
                    h.weight = grp.sum;
                    std::tie(h.lo, h.hi) = hits.bounds(i, j);
                    h.start = i; h.end = j;
                    cand.push_back(std::move(h));
                }
                i = j;
            }
            if (cand.empty()) continue;
            std::sort(cand.begin(), cand.end(), [](const Hits& a, const Hits& b) { return std::tie(a.cid, a.rc, a.lo, a.hi) < std::tie(b.cid, b.rc, b.lo, b.hi); });
            auto place_after = [&](uint32_t cid, int32_t pos) { // first place of cid that ends behind pos
                return (uint32_t)(std::partition_point(places.begin() + first[cid], places.begin() + first[cid + 1], [&](const UnconfirmedPlace& p) { return p.end <= pos; }) - places.begin());
            };
            for (size_t i = 0; i + 1 < cand.size(); ) {
                auto& a = cand[i];
                const uint32_t p = place_after(a.cid, a.hi.first);
                size_t best_j = cand.size();
                if (p < first[a.cid + 1] && a.hi.first < places[p].end) {
                    const int64_t da = (int64_t)a.hi.first - (int64_t)a.hi.second;
                    uint64_t best_w = 0;
                    int64_t best_dd = INT64_MAX;
                    for (size_t j = i + 1; j < cand.size(); ++j) {
                        const auto& b = cand[j];
                        if (b.cid != a.cid || b.rc != a.rc) break;
                        if (a.hi.second >= b.lo.second || b.lo.first <= a.hi.first) continue;
                        if (b.lo.first + sp.K <= places[p].beg || b.lo.first - a.hi.first >= L) continue;
                        const int64_t dd = std::abs(((int64_t)b.lo.first - (int64_t)b.lo.second) - da);
                        if (b.weight > best_w || (b.weight == best_w && dd < best_dd)) {
                            best_w = b.weight;
                            best_dd = dd;
                            best_j = j;
                        }
                    }
                }
                if (best_j == cand.size()) { ++i; continue; }
                auto& b = cand[best_j];
                a.weight += b.weight;
                a.hi = b.hi;
                a.extra.emplace_back(b.start, b.end);
                a.extra.insert(a.extra.end(), b.extra.begin(), b.extra.end());
                cand.erase(cand.begin() + (std::ptrdiff_t)best_j);
            }
            std::sort(cand.begin(), cand.end(), [](const Hits& a, const Hits& b) { return a.weight != b.weight ? a.weight > b.weight : std::tie(a.cid, a.rc, a.lo) < std::tie(b.cid, b.rc, b.lo); });
            if (cand.size() > 8) cand.resize(8);
            bool relevant = false;
            for (const auto& h : cand) {
                const int32_t lo = h.lo.first - h.lo.second, hi = h.hi.first + (L - h.hi.second);
                const uint32_t beg = place_after(h.cid, lo);
                uint32_t end = beg;
                while (end < first[h.cid + 1] && places[end].beg < hi) ++end;
                if (beg == end) continue;
                near.push_back({rid, beg, end});
                relevant = true;
            }
            if (!relevant) continue;

            // Align piece by piece between the unconfirmed places.
            put.clear();
            from_there.clear();
            bool have_rev = false;
            std::vector<HitAxes::Anchor> points;
            for (const auto& h : cand) {
                hits.expand(h.start, h.end, points);
                for (const auto& r : h.extra) hits.append(r.first, r.second, points);
                std::sort(points.begin(), points.end());
                if (h.rc && !have_rev) { raw_store.decode_rle_rc(rid, rev); have_rev = true; }
                const auto& R = h.rc ? rev : fwd;
                const auto& T = rle[h.cid];
                const int32_t lo = std::max<int32_t>(0, h.lo.first - h.lo.second - (int32_t)max_dg), hi = std::min<int32_t>((int32_t)T.bases.size(), h.hi.first + (L - h.hi.second) + (int32_t)max_dg);
                Placement P;
                P.cid = h.cid; P.rc = h.rc;
                ReadPlacement there;
                const uint8_t rh = raw_store.meta[rid].trio_hap, ch = contig_hap ? (*contig_hap)[P.cid] : 0u;
                if (rh != 0u && (ch == 1u || ch == 2u)) there.prior = ch == rh ? 8.0 : -8.0;
                uint32_t p = place_after(h.cid, lo);
                int32_t beg = lo, v_min = 0;
                size_t k = 0;
                bool last_ok = false; // the previous piece reached the place before this one
                for (;;) {
                    const bool more = p < first[h.cid + 1] && places[p].beg < hi;
                    const int32_t to = more ? places[p].beg : hi;
                    anc.clear();
                    while (k < points.size() && points[k].first + sp.K <= to) {
                        if (points[k].first >= beg && points[k].second >= v_min) anc.push_back({points[k].first - beg, points[k].second});
                        ++k;
                    }
                    while (k < points.size() && more && points[k].first < places[p].end) ++k;
                    carina_ext::FastAln aln;
                    bool ok = false;
                    if (to - beg >= sp.K && !anc.empty()) {
                        slice.bases.assign(T.bases, (size_t)beg, (size_t)(to - beg));
                        slice.runs.assign(T.runs.begin() + beg, T.runs.begin() + to);
                        ok = carina_ext::pol_align_rle_pair(slice, R, anc, sp.K, 2 * sp.K, eps_hpc * 4.0 + 0.025, aln, sc, gs);
                    }
                    if (ok) {
                        if (!P.cuts.empty() && P.cuts.back().v_end < 0) { // near side of the place this piece starts from
                            auto& c = P.cuts.back();
                            c.v_end = aln.v_beg - aln.u_beg;
                            c.spanned = last_ok && aln.u_beg < sp.K && c.v_end >= c.v_beg;
                            c.right = aln.v_beg;
                        }
                        v_min = aln.v_end;
                        there.add(T, beg, R, h.rc != 0u, aln);
                    }
                    if (!more) break;
                    // An alignment that stops less than a seed short of the place is carried on to it.
                    const int32_t rest = to - beg - aln.u_end;
                    last_ok = ok && rest < sp.K && aln.v_end + rest <= L;
                    P.cuts.push_back({p, last_ok ? aln.v_end + rest : v_min, -1, false, v_min, v_min});
                    beg = places[p].end;
                    ++p;
                }
                if (there.aligned.empty()) continue;
                for (auto& c : P.cuts) if (c.v_end < 0) c.v_end = c.v_beg;
                put.push_back(std::move(P));
                from_there.push_back(std::move(there));
            }
            if (put.empty()) continue;

            from.judge(from_there, (double)total, eps_hpc);
            for (size_t p = 0; p < put.size(); ++p) {
                const auto& P = put[p];
                const auto& R = P.rc ? rev : fwd;
                for (const auto& c : P.cuts) {
                    if (!c.spanned) continue;
                    ObservedSegment o;
                    o.place = c.place;
                    o.odds = (float)(P.rc ? from.odds_if_same(L - c.right, L - c.left, p) : from.odds_if_same(c.left, c.right, p));
                    if (o.odds < -30.0f) continue;
                    for (int32_t v = c.v_beg; v < c.v_end; ++v) o.seq.append((size_t)R.runs[(size_t)v], R.bases[(size_t)v]);
                    seen.push_back(std::move(o));
                }
            }
        }
    }
    // All placements are complete. Scoring distinct observations only needs
    // the segments themselves, not the read pages, seed index or run arrays.
    if (collect_circ) {
        circ_readers_out->clear();
        for (auto& v : tl_circ) circ_readers_out->insert(circ_readers_out->end(), v.begin(), v.end());
        std::sort(circ_readers_out->begin(), circ_readers_out->end());
        circ_readers_out->erase(std::unique(circ_readers_out->begin(), circ_readers_out->end()), circ_readers_out->end());
    }
    idx.clear();
    if (!cached_rle) rle.clear();
    raw_store.release_page_cache();
    std::vector<ObservedSegment> seen;
    for (auto& v : tl_seen) { std::move(v.begin(), v.end(), std::back_inserter(seen)); v.clear(); }
    std::sort(seen.begin(), seen.end(), [](const ObservedSegment& a, const ObservedSegment& b) { return std::tie(a.place, a.seq, a.odds) < std::tie(b.place, b.seq, b.odds); });

    // Distinct sequences seen at every place, and all edit distances between them and to the present one. The distances of
    // a place are shared among threads: one long array can cost more than all other places together.
    struct Variant { size_t beg, end; }; // these reads show it
    std::vector<Variant> variants;
    std::vector<size_t> at(places.size() + 1, 0), row(places.size() + 1, 0); // first variant and first distance of a place
    for (size_t i = 0; i < seen.size(); ++i) {
        if (i > 0 && seen[i].place == seen[i - 1].place && seen[i].seq == seen[i - 1].seq) { variants.back().end = i + 1; continue; }
        variants.push_back({i, i + 1});
        ++at[(size_t)seen[i].place + 1];
    }
    for (size_t p = 0; p < places.size(); ++p) {
        row[p + 1] = row[p] + 2u * at[p + 1]; // 2 exact pivot rows per place: [0..n) = present, [n..2n) = order[0]
        at[p + 1] += at[p];
    }
    std::vector<std::vector<size_t>> place_orders(places.size());
    std::vector<std::string> presents(places.size());
    struct PivotPair { uint32_t p = 0; uint32_t piv = 0; uint32_t j = 0; size_t dst = 0; };
    std::vector<PivotPair> piv_work;
    piv_work.reserve(row.back());
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 16)
    for (size_t p = 0; p < places.size(); ++p) {
        const size_t n = at[p + 1] - at[p];
        if (n == 0) continue;
        const Variant* const v = variants.data() + at[p];
        presents[p] = contigs[places[p].cid].seq.substr((size_t)places[p].raw_beg, (size_t)(places[p].raw_end - places[p].raw_beg));
        std::vector<std::string> key(n);
        for (size_t i = 0; i < n; ++i) key[i] = std::min(seen[v[i].beg].seq, carina::revcomp_keep_n(seen[v[i].beg].seq));
        auto& order = place_orders[p];
        order.resize(n);
        std::iota(order.begin(), order.end(), (size_t)0);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            const size_t na = v[a].end - v[a].beg, nb = v[b].end - v[b].beg;
            return na != nb ? na > nb : key[a] < key[b];
        });
    }
    for (size_t p = 0; p < places.size(); ++p) {
        const size_t n = at[p + 1] - at[p];
        if (n == 0) continue;
        const size_t r0 = place_orders[p][0];
        for (size_t j = 0; j < n; ++j) piv_work.push_back({(uint32_t)p, 0u, (uint32_t)j, row[p] + j});
        for (size_t j = 0; j < n; ++j) if (j != r0) piv_work.push_back({(uint32_t)p, 1u, (uint32_t)j, row[p] + n + j});
    }
    std::vector<size_t> max_var_len(places.size(), 0u);
    for (size_t p = 0; p < places.size(); ++p) {
        size_t ml = presents[p].size();
        for (size_t k = at[p]; k < at[p + 1]; ++k) ml = std::max(ml, seen[variants[k].beg].seq.size());
        max_var_len[p] = ml;
    }
    // Group flattened (pivot, variant) pairs by (max_var_len[p] DESC, p, piv, j) so distance.prepare(ps) runs ONCE per (p, piv)!
    std::sort(piv_work.begin(), piv_work.end(), [&](const PivotPair& a, const PivotPair& b) {
        if (max_var_len[a.p] != max_var_len[b.p]) return max_var_len[a.p] > max_var_len[b.p];
        if (a.p != b.p) return a.p < b.p;
        if (a.piv != b.piv) return a.piv < b.piv;
        return a.j < b.j;
    });
    std::vector<int32_t> piv_dist(row.back(), 0);
    #pragma omp parallel num_threads(n_threads)
    {
        EditDistance distance;
        uint32_t last_p = UINT32_MAX, last_piv = UINT32_MAX;
        #pragma omp for schedule(dynamic, 4)
        for (size_t wi = 0; wi < piv_work.size(); ++wi) {
            const auto& w = piv_work[wi];
            if (w.p != last_p || w.piv != last_piv) {
                const std::string& ps = (w.piv == 0u) ? presents[w.p] : seen[variants[at[w.p] + place_orders[w.p][0]].beg].seq;
                distance.prepare(ps);
                last_p = w.p;
                last_piv = w.piv;
            }
            piv_dist[w.dst] = distance.against_prepared(seen[variants[at[w.p] + w.j].beg].seq);
        }
    }
    std::vector<PivotPair>().swap(piv_work);

    // The sequence under which all reads are most likely: the best of those observed, or the present one, and what can be
    // made of it. Exact metric triangle-inequality lower/upper bounds against pivots (present, order[0], ...) prune
    // provably suboptimal candidates in O(n) with 100.000% bit-exact medoid selection!
    std::vector<size_t> p_sched;
    p_sched.reserve(places.size());
    for (size_t p = 0; p < places.size(); ++p) if (at[p + 1] > at[p]) p_sched.push_back(p);
    std::sort(p_sched.begin(), p_sched.end(), [&](size_t a, size_t b) {
        const size_t wa = (at[a + 1] - at[a]) * max_var_len[a];
        const size_t wb = (at[b + 1] - at[b]) * max_var_len[b];
        return wa != wb ? wa > wb : a < b;
    });

    std::vector<std::string> chosen(places.size());
    std::vector<uint8_t> better(places.size(), 0u);
    const size_t n_spanned = p_sched.size();
    size_t heavy_end = 0;
    while (heavy_end < p_sched.size()) {
        const size_t ph = p_sched[heavy_end];
        if ((at[ph + 1] - at[ph]) * max_var_len[ph] < 524288u || (at[ph + 1] - at[ph]) < 16u) break;
        ++heavy_end;
    }

    auto solve_place = [&](size_t p, bool par_inner, EditDistance& distance, SequenceVotes& votes,
                           std::vector<int32_t>& d_lo, std::vector<std::vector<int32_t>>& extra_pivs, std::vector<size_t>& extra_ids) {
        const Variant* const v = variants.data() + at[p];
        const size_t n = at[p + 1] - at[p];
        const auto& order = place_orders[p];
        const std::string& present = presents[p];
        const int32_t* const d_pres = piv_dist.data() + row[p];
        const int32_t* const d_r0   = piv_dist.data() + row[p] + n;
        const size_t r0 = order[0];
        const double reads = (double)(v[n - 1].end - v[0].beg) + 1.0; // and one more, seen with one edit
        const ContigT& contig = contigs[places[p].cid];
        // What it costs (nats) to suppose a sequence here from which the others differ by so many edits: a read from here
        // shows it with a number of edits that is geometrically distributed, about the mean under which all reads are most
        // likely, but no smaller one than reads have anywhere. `per_edit`: what one costs then.
        double per_edit = 0.0;
        const double errors = std::max(1.0 / reads, eps_hpc * (double)present.size());
        auto cost = [&](const std::vector<int32_t>& edits_of, double best) {
            double least = best;
            const int32_t far = *std::max_element(edits_of.begin(), edits_of.end());
            for (double mean = errors; ; mean *= 2.0) {
                const double edit = std::log1p(1.0 / mean);
                double c = reads * std::log1p(mean) + edit;
                for (size_t j : order) {
                    if (c >= least) break;
                    const double away = edit * edits_of[j];
                    if (away == 0.0) continue;
                    // ln (1 + e^odds) - ln (1 + e^(odds - away)), also for odds beyond the range of e^x
                    for (size_t k = v[j].beg; k < v[j].end; ++k) c += away + log_one_plus_exp(-(double)seen[k].odds) - log_one_plus_exp(away - (double)seen[k].odds);
                }
                if (c < least) { least = c; per_edit = edit; }
                if (mean >= (double)far) return least;
            }
        };
        auto cost_lower_bound = [&](const std::vector<int32_t>& lo_edits, int32_t far_upper, double best) {
            double least = best;
            for (double mean = errors; ; mean *= 2.0) {
                const double edit = std::log1p(1.0 / mean);
                double c = reads * std::log1p(mean) + edit;
                for (size_t j : order) {
                    if (c >= least) break;
                    const double away = edit * lo_edits[j];
                    if (away == 0.0) continue;
                    for (size_t k = v[j].beg; k < v[j].end; ++k) c += away + log_one_plus_exp(-(double)seen[k].odds) - log_one_plus_exp(away - (double)seen[k].odds);
                }
                if (c < least) least = c;
                if (mean >= (double)far_upper) return least;
            }
        };
        // And that its words are not confirmed, by reads that end within it either: every one that shares nothing with the others is
        // as unlikely as they are in the contigs.
        const std::string before = contig.seq.substr((size_t)std::max<int64_t>(0, places[p].raw_beg - (kWitness - 1)), (size_t)std::min<int64_t>(places[p].raw_beg, kWitness - 1)), behind = contig.seq.substr((size_t)places[p].raw_end, (size_t)kWitness - 1);
        std::string around;
        auto not_confirmed = [&](const std::string& s) {
            size_t words = 0;
            around.assign(before).append(s).append(behind);
            each_unconfirmed(around, support, [&](size_t) { ++words; });
            return -std::log(unconfirmed) * (double)words / (double)kWitness;
        };
        std::vector<int32_t> by(d_pres, d_pres + n), now(n);
        double best = cost(by, HUGE_VAL) + not_confirmed(present);
        const double enough = best - std::log((double)n + 1.0); // the best of so many sequences is better by chance
        size_t pick = n;
        extra_pivs.clear();
        extra_ids.clear();
        for (size_t oi = 0; oi < n; ++oi) {
            const size_t i = order[oi];
            if (oi == 0) {
                std::copy_n(d_r0, n, now.begin());
            } else {
                const std::string& si_str = seen[v[i].beg].seq;
                const int64_t li = (int64_t)si_str.size();
                d_lo.resize(n);
                std::vector<int32_t> d_hi(n, 0);
                int32_t far_hi = 0;
                for (size_t j = 0; j < n; ++j) {
                    if (j == i) { d_lo[j] = d_hi[j] = 0; continue; }
                    if (j == r0) { d_lo[j] = d_hi[j] = d_r0[i]; far_hi = std::max(far_hi, d_r0[i]); continue; }
                    const int64_t lj = (int64_t)seen[v[j].beg].seq.size();
                    int32_t lo = (int32_t)std::max<int64_t>({std::abs((int64_t)d_pres[i] - (int64_t)d_pres[j]),
                                                             std::abs((int64_t)d_r0[i] - (int64_t)d_r0[j]),
                                                             std::abs(li - lj)});
                    int32_t hi = (int32_t)std::min<int64_t>({(int64_t)d_pres[i] + (int64_t)d_pres[j],
                                                             (int64_t)d_r0[i] + (int64_t)d_r0[j],
                                                             std::max(li, lj)});
                    for (size_t ep = 0; ep < extra_pivs.size(); ++ep) {
                        const auto& pv = extra_pivs[ep];
                        lo = std::max(lo, std::abs(pv[i] - pv[j]));
                        hi = std::min<int32_t>(hi, pv[i] + pv[j]);
                    }
                    d_lo[j] = lo;
                    d_hi[j] = hi;
                    far_hi = std::max(far_hi, hi);
                }
                if (!(cost_lower_bound(d_lo, far_hi, best) < best)) continue;
                bool pruned_mid = false;
                if (par_inner && n_threads > 1 && n >= 4u) {
                    #pragma omp parallel num_threads(n_threads)
                    {
                        EditDistance tl_dist;
                        tl_dist.prepare(si_str);
                        #pragma omp for schedule(dynamic, 1)
                        for (size_t j = 0; j < n; ++j) {
                            if (d_lo[j] == d_hi[j]) { now[j] = d_lo[j]; continue; }
                            bool found_ep = false;
                            for (size_t ep = 0; ep < extra_ids.size(); ++ep) {
                                if (extra_ids[ep] == j) { now[j] = extra_pivs[ep][i]; found_ep = true; break; }
                            }
                            if (!found_ep) now[j] = tl_dist.against_prepared(seen[v[j].beg].seq);
                        }
                    }
                } else {
                    distance.prepare(si_str);
                    size_t computed = 0;
                    for (size_t oj = 0; oj < n; ++oj) {
                        const size_t j = order[oj];
                        if (d_lo[j] == d_hi[j]) { now[j] = d_lo[j]; continue; }
                        bool found_ep = false;
                        for (size_t ep = 0; ep < extra_ids.size(); ++ep) {
                            if (extra_ids[ep] == j) { now[j] = extra_pivs[ep][i]; found_ep = true; break; }
                        }
                        if (!found_ep) now[j] = distance.against_prepared(seen[v[j].beg].seq);
                        d_lo[j] = now[j];
                        if ((++computed & 7u) == 0u && oj + 1u < n) {
                            if (!(cost_lower_bound(d_lo, far_hi, best) < best)) { pruned_mid = true; break; }
                        }
                    }
                }
                if (pruned_mid) continue;
                if (extra_pivs.size() < 256u) {
                    extra_pivs.push_back(now);
                    extra_ids.push_back(i);
                }
            }
            double c = cost(now, best);
            if (!(c < best)) continue;
            c += not_confirmed(seen[v[i].beg].seq);
            if (c < best - 1e-9) { best = c; pick = i; by = now; }
        }
        std::string s = pick < n ? seen[v[pick].beg].seq : present;
        for (int pol_it = 0; pol_it < 8; ++pol_it) { // what most of the reads from here show where they are aligned with it, for as long as they become likelier
            cost(by, HUGE_VAL);
            votes.start(s);
            if (par_inner && n_threads > 1 && n >= 4u) {
                std::vector<double> w_j(n, 0.0);
                for (size_t j = 0; j < n; ++j) {
                    double weight = 0.0;
                    for (size_t k = v[j].beg; k < v[j].end; ++k) weight += 1.0 / (1.0 + std::exp(per_edit * by[j] - (double)seen[k].odds));
                    w_j[j] = weight;
                }
                std::vector<std::vector<uint8_t>> steps_j(n);
                #pragma omp parallel num_threads(n_threads)
                {
                    EditPath tl_path;
                    #pragma omp for schedule(dynamic, 1)
                    for (size_t j = 0; j < n; ++j) {
                        if (w_j[j] > 1e-3) SequenceVotes::record_steps(s, seen[v[j].beg].seq, by[j], tl_path, steps_j[j]);
                    }
                }
                for (size_t j = 0; j < n; ++j) {
                    if (w_j[j] > 1e-3) votes.add_recorded(seen[v[j].beg].seq, by[j], w_j[j], steps_j[j]);
                }
            } else {
                for (size_t j = 0; j < n; ++j) {
                    double weight = 0.0; // how many of its reads are from here
                    for (size_t k = v[j].beg; k < v[j].end; ++k) weight += 1.0 / (1.0 + std::exp(per_edit * by[j] - (double)seen[k].odds));
                    if (weight > 1e-3) votes.add(seen[v[j].beg].seq, by[j], weight);
                }
            }
            std::string next = votes.consensus(par_inner ? n_threads : 1);
            if (next == s) break;
            if (par_inner && n_threads > 1 && n >= 4u) {
                #pragma omp parallel num_threads(n_threads)
                {
                    EditDistance tl_dist;
                    tl_dist.prepare(next);
                    #pragma omp for schedule(dynamic, 1)
                    for (size_t j = 0; j < n; ++j) now[j] = tl_dist.against_prepared(seen[v[j].beg].seq);
                }
            } else {
                distance.prepare(next);
                for (size_t j = 0; j < n; ++j) now[j] = distance.against_prepared(seen[v[j].beg].seq);
            }
            const double c = cost(now, HUGE_VAL) + not_confirmed(next);
            if (!(c < best - 1e-9)) break;
            best = c;
            by = now;
            s = std::move(next);
        }
        if (s == present || !(best < enough)) return;
        // To repair a stretch one read may do. That much more is there, or less, than reads of one sequence differ takes as many
        // that agree on it as a consensus: every read of a satellite goes on differently.
        auto alike = [&](int32_t edits, size_t length) { return (double)edits <= std::max(31.0, (eps_hpc * 4.0 + 0.025) * (double)length); };
        if (pick < n && !alike(d_pres[pick], std::max(s.size(), present.size()))) {
            double agree = 0.0;
            for (size_t j = 0; j < n; ++j) {
                if (alike(by[j], std::max(s.size(), seen[v[j].beg].seq.size()))) for (size_t k = v[j].beg; k < v[j].end; ++k) agree += 1.0 / (1.0 + std::exp(per_edit * by[j] - (double)seen[k].odds));
            }
            if (agree < (double)kConsensus) return;
        }
        chosen[p] = std::move(s);
        better[p] = 1u;
    };

    const size_t seq_heavy_end = heavy_end;
    if (seq_heavy_end > 0) {
        EditDistance distance;
        SequenceVotes votes;
        std::vector<int32_t> d_lo;
        std::vector<std::vector<int32_t>> extra_pivs;
        std::vector<size_t> extra_ids;
        for (size_t si = 0; si < seq_heavy_end; ++si) solve_place(p_sched[si], true, distance, votes, d_lo, extra_pivs, extra_ids);
    }
    if (seq_heavy_end < p_sched.size()) {
        #pragma omp parallel num_threads(n_threads)
        {
            EditDistance distance;
            SequenceVotes votes;
            std::vector<int32_t> d_lo;
            std::vector<std::vector<int32_t>> extra_pivs;
            std::vector<size_t> extra_ids;
            #pragma omp for schedule(dynamic, 1)
            for (size_t si = seq_heavy_end; si < p_sched.size(); ++si) solve_place(p_sched[si], false, distance, votes, d_lo, extra_pivs, extra_ids);
        }
    }
    st.n_spanned = n_spanned;
    std::vector<uint32_t> before(places.size() + 1, 0u); // marked places before each one
    auto holds = [&](const Near& x) { return before[x.end] > before[x.beg]; };
    auto count = [&](const std::vector<uint8_t>& mark) { for (size_t p = 0; p < places.size(); ++p) before[p + 1] = before[p] + mark[p]; };
    count(better);
    std::vector<uint8_t> again = better;
    for (const auto& v : tl_near) for (const auto& x : v) if (holds(x)) std::fill(again.begin() + x.beg, again.begin() + x.end, 1u);
    count(again);
    readers.clear();
    for (const auto& v : tl_near) for (const auto& x : v) if (holds(x)) readers.push_back(x.rid);
    std::sort(readers.begin(), readers.end());
    readers.erase(std::unique(readers.begin(), readers.end()), readers.end());
    int64_t shift = 0; // how far the rest of the contig moves
    for (uint32_t p = 0; p < places.size(); ++p) {
        if (p == first[places[p].cid]) shift = 0;
        if (!again[p]) continue;
        const int64_t beg = places[p].raw_beg + shift, was = places[p].raw_end - places[p].raw_beg, now = better[p] ? (int64_t)chosen[p].size() : was;
        open.push_back({places[p].cid, beg, beg + now});
        if (!better[p]) continue;
        ++st.n_changed;
        shift += now - was;
        st.bases_changed += (uint64_t)std::max(was, now);
    }
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (size_t c = 0; c < C; ++c) {
        std::string s;
        size_t from = 0;
        for (uint32_t p = first[c]; p < first[c + 1]; ++p) {
            if (!better[p]) continue;
            s.append(contigs[c].seq, from, (size_t)places[p].raw_beg - from);
            s += chosen[p];
            from = (size_t)places[p].raw_end;
        }
        if (from == 0) continue;
        s.append(contigs[c].seq, from, std::string::npos);
        contigs[c].seq.swap(s);
        if (dirty_ctg) (*dirty_ctg)[c] = 1u;
    }
    return st;
}

// Returns how many tokens there have to be beside a place for reads to be anchored in.
template <typename ContigT>
inline int32_t settle_on_likeliest_reads(
    std::vector<ContigT>& contigs,
    const carina_ext::PackedReadStore& raw_store,
    const std::vector<uint8_t>* contig_hap,
    const ReadSupport& support,
    double eps_hpc,
    int n_threads,
    std::vector<uint8_t>* contig_flipped = nullptr
) {
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<uint8_t> rewritten(contigs.size(), 0u);
    size_t n_places = 0, n_spanned = 0, n_changed = 0;
    uint64_t bases = 0;
    int passes = 0;
    int32_t anchored = 0;
    double unconfirmed = 0.5;
    std::vector<uint8_t> circ_flag(contigs.size(), 0u);
    bool any_circ = false;
    for (size_t c = 0; c < contigs.size(); ++c) {
        if (contigs[c].is_circular && contigs[c].seq.size() >= 2) { circ_flag[c] = 1u; any_circ = true; }
    }
    std::vector<uint32_t> circ_readers;
    bool have_circ_readers = false;
    auto run_frame = [&](std::vector<ContigRange> seed_open, const std::vector<uint32_t>* init_readers = nullptr) {
        std::vector<uint32_t> readers;
        if (init_readers) {
            readers = *init_readers;
        } else {
            readers.resize(raw_store.size());
            std::iota(readers.begin(), readers.end(), 0u);
        }
        std::vector<ContigRange> open = std::move(seed_open);
        std::vector<carina::RLESeq> cached_rle(contigs.size());
        std::vector<uint8_t> dirty_ctg(contigs.size(), open.empty() ? 1u : 0u);
        if (!open.empty()) for (const auto& r : open) dirty_ctg[r.cid] = 1u;
        std::vector<std::vector<detail::UnconfirmedPlace>> cached_places(open.empty() ? 0u : contigs.size());
        if (!open.empty()) {
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 4)
            for (size_t c = 0; c < contigs.size(); ++c) if (!dirty_ctg[c]) cached_rle[c] = carina::rle_encode(contigs[c].seq);
        }
        bool first_in_frame = true;
        for (size_t last = SIZE_MAX; ; ) { // for as long as fewer and fewer places change
            const bool want_circ = (first_in_frame && init_readers == nullptr && any_circ);
            first_in_frame = false;
            const auto s = settle_once(contigs, raw_store, contig_hap, support, eps_hpc, n_threads, readers, open, unconfirmed,
                                       &cached_rle, &dirty_ctg, &cached_places,
                                       want_circ ? &circ_flag : nullptr, want_circ ? &circ_readers : nullptr);
            if (want_circ && s.n_places > 0) have_circ_readers = true;
            if (++passes == 1) { n_places = s.n_places; n_spanned = s.n_spanned; anchored = s.anchored; }
            n_changed += s.n_changed;
            bases += s.bases_changed;
            for (const auto& r : open) rewritten[r.cid] = 1u;
            if (s.n_changed == 0 || s.n_changed >= last) break;
            last = s.n_changed;
        }
    };
    run_frame({});
    // Frame 2 strictly for circular contigs: cut at the exact opposite L/2 seam (independent of
    // canonical homopolymer origin shifts) reusing the already-built ReadSupport k-mer filters.
    std::vector<ContigRange> circ_open;
    for (size_t c = 0; c < contigs.size(); ++c) {
        if (contigs[c].is_circular && contigs[c].seq.size() >= 2) {
            auto& cs = contigs[c].seq;
            const size_t hh = cs.size() / 2;
            cs = cs.substr(hh) + cs.substr(0, hh);
            circ_open.push_back({(uint32_t)c, 0, (int64_t)cs.size()});
        }
    }
    if (!circ_open.empty()) run_frame(std::move(circ_open), have_circ_readers ? &circ_readers : nullptr);
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (size_t c = 0; c < contigs.size(); ++c) {
        if (rewritten[c] || contigs[c].is_circular) {
            bool flipped = false;
            contigs[c].seq = carina::canonicalize_contig(contigs[c].seq, contigs[c].is_circular, &flipped);
            if (flipped && contig_flipped && c < contig_flipped->size()) (*contig_flipped)[c] ^= 1u;
        }
    }
    std::cerr << "[CARINA-EXT-POL] Likeliest reads in " << std::fixed << std::setprecision(2)
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << "s | unconfirmed places=" << n_places
              << " (words not confirmed: " << std::scientific << std::setprecision(1) << unconfirmed << ", by chance " << support.by_chance << std::fixed << ") spanned=" << n_spanned << " replaced=" << n_changed << " span_changed=" << bases << " passes=" << passes << "\n";
    return anchored;
}
} // namespace carina::v10
