#pragma once
// Which reads of the input make up a contig, and where on it they lie: for the A lines of a GFA file.
//
// A store keeps neither names nor the strand that was read, and the graph knows places in runs of a sequence that was polished since. Only
// who asks for these lines pays for them: the input is read once more for the names, and every read is looked up on the finished contig.

#include "carina/carina_ext_store.hpp"
#include "carina/v10/gfa_io.hpp"
#include "carina/v10/read_files.hpp"
#include "carina/v10/types.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <future>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace carina::v10 {

struct ReadSource {
    std::string name;      // as the file has it
    uint32_t from = 0;     // where in that read the stored one begins
    bool flipped = false;  // the store has its other strand
    bool matched = false;
};

// Of the reads `wanted` (ids, ascending) of a store. Of reads that are the same in every base and quality each gets one of the names, in
// their order. False if a file cannot be read again.
inline bool find_sources(const std::vector<std::string>& paths, const carina_ext::PackedReadStore& store, const std::vector<uint32_t>& wanted, int n_threads, std::vector<ReadSource>& sources) {
    sources.assign(wanted.size(), {});
    std::vector<uint32_t> by_hash(wanted.size());
    for (uint32_t i = 0; i < by_hash.size(); ++i) by_hash[i] = i;
    auto hash = [&](uint32_t i) -> const carina::Hash128& { return store.meta[wanted[i]].h; };
    std::sort(by_hash.begin(), by_hash.end(), [&](uint32_t a, uint32_t b) { return hash(a) == hash(b) ? a < b : hash(a) < hash(b); });
    auto first_with = [&](const carina::Hash128& h) { return std::lower_bound(by_hash.begin(), by_hash.end(), h, [&](uint32_t i, const carina::Hash128& x) { return hash(i) < x; }); };
    struct Found { size_t at; ReadSource source; };
    std::vector<Found> found;
    constexpr size_t kBatchBases = 64 << 20;
    struct Read { std::string bases, qualities, name; };
    for (const auto& path : paths) {
        ReadFile in;
        in.open(path, n_threads);
        auto read = [&in] {
            std::vector<Read> batch;
            size_t bases = 0;
            for (Read r; bases < kBatchBases && in.next(r.bases, r.qualities); r = {}) {
                if (r.bases.size() < carina_ext::kLongRead) continue;
                bases += r.bases.size();
                r.name = in.name();
                batch.push_back(std::move(r));
            }
            return batch;
        };
        auto next = std::async(std::launch::async, read);
        for (auto batch = next.get(); !batch.empty(); batch = next.get()) {
            next = std::async(std::launch::async, read);
            #pragma omp parallel num_threads(n_threads)
            {
                std::vector<carina_ext::PackedRead> pieces;
                std::vector<Found> mine;
                #pragma omp for schedule(dynamic, 16) nowait
                for (size_t i = 0; i < batch.size(); ++i) {
                    pieces.clear();
                    carina_ext::pack_read(batch[i].bases, batch[i].qualities, pieces);
                    for (const auto& p : pieces) {
                        const auto it = first_with(p.h);
                        if (it != by_hash.end() && hash(*it) == p.h) {
                            mine.push_back({(size_t)(it - by_hash.begin()), {batch[i].name, p.from, p.flipped, true}});
                        }
                    }
                }
                #pragma omp critical(carina_read_sources)
                found.insert(found.end(), std::make_move_iterator(mine.begin()), std::make_move_iterator(mine.end()));
            }
        }
        if (!in.ok()) return false;
    }
    std::sort(found.begin(), found.end(), [](const Found& a, const Found& b) {
        return std::tie(a.at, a.source.name, a.source.from) < std::tie(b.at, b.source.name, b.source.from);
    });
    for (size_t i = 0, j = 0; i < found.size(); i = j) {
        for (j = i; j < found.size() && found[j].at == found[i].at; ++j) {
            const size_t at = found[i].at + (j - i);
            if (at < by_hash.size() && hash(by_hash[at]) == hash(by_hash[found[i].at])) {
                sources[by_hash[at]] = std::move(found[j].source);
            }
        }
    }
    for (size_t i = 0; i < sources.size(); ++i) {
        if (!sources[i].matched) return false;
        if (!gfa_detail::is_valid_gfa_token(sources[i].name)) {
            sources[i].name = "read_" + std::to_string(wanted[i]);
        }
    }
    return true;
}

// Where a stored read lies on a contig: `beg` is the first base there; [from, to) of the read, on the strand that the contig has, is on it.
struct ReadOnContig {
    int64_t beg = 0, end = 0;
    int32_t from = 0, to = 0;
};

// Looks up reads by words that a contig has once.
class ReadsOnContigs {
public:
    static constexpr int kWord = 21;
    // `errors`: of the reads, per base; `length`: of a typical one. One word in so many is kept that some 64 without an error are left of it.
    ReadsOnContigs(const std::vector<ContigRecord>& contigs, double errors, double length, [[maybe_unused]] int n_threads)
        : contigs_(contigs), words_(contigs.size()) {
        const double sound = length * std::pow(1.0 - std::min(errors, 0.5), kWord) / 64.0;
        while ((double)(2 * (mask_ + 1)) <= sound) mask_ = 2 * mask_ + 1;
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (size_t c = 0; c < contigs.size(); ++c) {
            auto& w = words_[c];
            each_word(contigs[c].seq, [&](uint64_t word, int64_t at) { w.push_back({word, at}); });
            std::sort(w.begin(), w.end());
            size_t kept = 0;
            for (size_t i = 0, j = 0; i < w.size(); i = j) {
                for (j = i; j < w.size() && w[j].first == w[i].first; ++j) {}
                if (j == i + 1) w[kept++] = w[i];
            }
            w.resize(kept);
        }
    }
    // `read`: on the strand of the contig. `about`: where the graph has put it, or -1 if nobody knows (a circle has been turned since).
    // Without two words that follow each other it stays where it was put.
    ReadOnContig find(size_t contig, const std::string& read, int64_t about) const {
        const auto& w = words_[contig];
        const int64_t length = (int64_t)contigs_[contig].seq.size(), L = (int64_t)read.size();
        const bool circle = contigs_[contig].is_circular;
        std::vector<std::pair<int64_t, int64_t>> hits; // in the read; in the contig
        each_word(read, [&](uint64_t word, int64_t at) {
            const auto it = std::lower_bound(w.begin(), w.end(), std::pair{word, (int64_t)0});
            if (it == w.end() || it->first != word) return;
            if (about >= 0 && std::abs(it->second - at - about) > std::max<int64_t>(L, 1000)) return; // a copy elsewhere
            hits.push_back({at, it->second});
        });
        // The longest chain of words that follow each other in both; on a circle it may pass the end.
        const size_t n = hits.size();
        std::vector<int32_t> before(n, -1), many(n, 1);
        size_t last = 0;
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = i; j-- > 0 && i - j <= 32; ) {
                const int64_t du = hits[i].first - hits[j].first;
                int64_t dv = hits[i].second - hits[j].second;
                if (circle && dv < 0) dv += length;
                if (du > 0 && dv > 0 && std::abs(du - dv) <= 32 + std::max(du, dv) / 6 && many[j] + 1 > many[i]) {
                    many[i] = many[j] + 1;
                    before[i] = (int32_t)j;
                }
            }
            if (many[i] > many[last]) last = i;
        }
        ReadOnContig r;
        if (n > 0 && many[last] >= 2) {
            size_t first = last;
            int64_t span = hits[last].second;
            while (before[first] >= 0) first = (size_t)before[first];
            if (circle && span < hits[first].second) span += length;
            r.beg = hits[first].second - hits[first].first;
            r.end = span + (L - hits[last].first);
        } else {
            r.beg = std::clamp<int64_t>(about, 0, std::max<int64_t>(0, length - L));
            r.end = r.beg + L;
        }
        r.to = (int32_t)L;
        if (circle) {
            const int64_t turns = length > 0 ? (r.beg >= 0 ? r.beg / length : -((-r.beg + length - 1) / length)) : 0;
            r.beg -= turns * length;
            r.end -= turns * length;
            return r;
        }
        if (r.beg < 0) { r.from = (int32_t)std::min(L, -r.beg); r.beg = 0; }
        if (r.end > length) { r.to = (int32_t)std::max<int64_t>(r.from, L - (r.end - length)); r.end = length; }
        r.beg = std::min(r.beg, r.end);
        return r;
    }

private:
    template <class Visit> void each_word(const std::string& s, const Visit& visit) const {
        constexpr uint64_t all = (1ULL << (2 * kWord)) - 1ULL;
        uint64_t word = 0;
        for (size_t i = 0; i < s.size(); ++i) {
            word = ((word << 2) | carina::base2code(s[i])) & all;
            if (i + 1 >= (size_t)kWord && (carina::splitmix64(word) & mask_) == 0u) visit(word, (int64_t)i + 1 - kWord);
        }
    }
    const std::vector<ContigRecord>& contigs_;
    std::vector<std::vector<std::pair<uint64_t, int64_t>>> words_;
    uint64_t mask_ = 0;
};

} // namespace carina::v10
