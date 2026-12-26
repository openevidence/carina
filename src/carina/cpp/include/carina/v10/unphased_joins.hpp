#pragma once

#include <algorithm>
#include <cstdint>
#include <limits>
#include <cstdio>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "carina/common.hpp"
#include "carina/v10/types.hpp"

namespace carina::v10 {

static inline void remember(ContigPlace& p, const std::string& contig) {
    constexpr int64_t kAnchor = 2000;
    p.at_beg = contig.substr((size_t)p.beg, (size_t)kAnchor);
    p.at_end = contig.substr((size_t)std::max<int64_t>(0, p.end - kAnchor), (size_t)std::min(p.end, kAnchor));
}

// Places of all guessed joins in the contigs before polishing, in the order of the contigs.
static inline std::vector<ContigPlace> locate_unphased_joins(const AssemblyOutput& a) {
    std::vector<std::pair<uint32_t, uint32_t>> joins_of; // (read, join)
    for (uint32_t i = 0; i < a.unphased_joins.size(); ++i) for (const uint32_t r : {a.unphased_joins[i].left, a.unphased_joins[i].right}) joins_of.push_back({r, i});
    std::sort(joins_of.begin(), joins_of.end());
    std::vector<ContigPlace> out;
    struct Seen { uint32_t join; int64_t beg, end; bool left; };
    std::vector<Seen> seen;
    for (size_t c = 0; c < a.all_layouts.size(); ++c) {
        seen.clear();
        for (const LayoutRead& r : a.all_layouts[c].reads) {
            if (r.is_contained) continue;
            for (auto it = std::lower_bound(joins_of.begin(), joins_of.end(), std::make_pair(r.rid, 0u)); it != joins_of.end() && it->first == r.rid; ++it)
                seen.push_back({it->second, r.c_beg, r.c_end, a.unphased_joins[it->second].left == r.rid});
        }
        std::sort(seen.begin(), seen.end(), [](const Seen& x, const Seen& y) { return std::tie(x.join, x.beg) < std::tie(y.join, y.beg); });
        const std::string& seq = a.all_contigs[c].seq;
        const int64_t len = (int64_t)seq.size();
        const size_t first = out.size();
        for (size_t i = 0; i + 1 < seen.size(); ++i) {
            const Seen &x = seen[i], &y = seen[i + 1];
            if (x.join != y.join || x.left == y.left) continue;
            ContigPlace p;
            p.id = a.unphased_joins[x.join].id;
            p.loop = a.unphased_joins[x.join].loop;
            p.contig = c;
            p.contig_len = len;
            p.beg = std::clamp<int64_t>(std::min(x.end, y.beg), 0, len);
            p.end = std::clamp<int64_t>(std::max(x.end, y.beg), p.beg, len);
            if (a.all_contigs[c].is_circular && 2 * (p.end - p.beg) > len) { p.beg = std::min(y.end, len); p.end = len; } // across the origin
            remember(p, seq);
            out.push_back(std::move(p));
        }
        std::sort(out.begin() + (ptrdiff_t)first, out.end(), [](const ContigPlace& x, const ContigPlace& y) { return std::tie(x.beg, x.end, x.id) < std::tie(y.beg, y.end, y.id); });
    }
    return out;
}

// Finds a place again in the polished contig: by the first 40-mer from either end of the stretch that occurs exactly once
// near where it is expected, on the strand that holds it. True if the contig was turned round.
static inline bool relocate(ContigPlace& p, const ContigRecord& contig, bool* found = nullptr, int known_turned = -1) {
    constexpr size_t K = 40;
    const std::string_view seq(contig.seq);
    const int64_t len = (int64_t)seq.size(), slack = contig.is_circular ? len : std::abs(len - p.contig_len) + 5000;
    auto find = [&](std::string_view kmer, int64_t expected) -> int64_t {
        const int64_t lo = std::clamp<int64_t>(expected - slack, 0, len), hi = std::clamp<int64_t>(expected + slack + (int64_t)K, lo, len);
        const std::string_view window = seq.substr((size_t)lo, (size_t)(hi - lo));
        const size_t at = window.find(kmer);
        return at == std::string_view::npos || window.find(kmer, at + 1) != std::string_view::npos ? -1 : lo + (int64_t)at;
    };
    // The base at `pos` of the old contig lies `from` bases into the anchor.
    auto place = [&](const std::string& anchor, int64_t anchor_beg, int64_t pos, bool forward) -> int64_t {
        const bool inwards = pos == anchor_beg;
        for (size_t j = 0; j + K <= anchor.size(); ++j) {
            const size_t at = inwards ? j : anchor.size() - K - j;
            const std::string kmer = forward ? anchor.substr(at, K) : carina::revcomp_keep_n(anchor.substr(at, K));
            const int64_t old = anchor_beg + (int64_t)at, hit = find(kmer, forward ? old : len - old - (int64_t)K);
            if (hit >= 0) return forward ? hit + (pos - old) : hit + (int64_t)K - (pos - old);
        }
        return std::numeric_limits<int64_t>::min();
    };
    const int64_t not_found = std::numeric_limits<int64_t>::min();
    const int64_t end_anchor = p.end - (int64_t)p.at_end.size();
    auto try_strand = [&](bool forward) -> bool {
        const int64_t b = place(p.at_beg, p.beg, p.beg, forward), e = place(p.at_end, end_anchor, p.end, forward);
        if (b == not_found && e == not_found) return false;
        const int64_t width = p.end - p.beg, from = b != not_found ? b : forward ? e - width : e + width, to = e != not_found ? e : forward ? b + width : b - width;
        p.beg = std::clamp<int64_t>(std::min(from, to), 0, len);
        p.end = std::clamp<int64_t>(std::max(from, to), p.beg, len);
        if (found) *found = true;
        return true;
    };
    if (known_turned >= 0) {
        const bool turned = (known_turned != 0);
        if (try_strand(!turned)) return turned;
        if (turned) {
            const int64_t ob = p.beg, oe = p.end;
            p.beg = std::clamp<int64_t>(len - oe, 0, len);
            p.end = std::clamp<int64_t>(len - ob, p.beg, len);
        } else {
            p.beg = std::clamp<int64_t>(p.beg, 0, len);
            p.end = std::clamp<int64_t>(p.end, p.beg, len);
        }
        if (found) *found = false;
        return turned;
    }
    for (const bool forward : {true, false}) {
        if (try_strand(forward)) return !forward;
    }
    p.beg = std::clamp<int64_t>(p.beg, 0, len);
    p.end = std::clamp<int64_t>(p.end, p.beg, len);
    if (found) *found = false;
    return false;
}

// The places in one contig as an output file names and turns it.
struct JoinRow {
    std::string contig;
    int64_t beg = 0, end = 0;
    uint32_t id = 0;
    const char* kind = "join"; // or "loop"; in a primary contig also "change" from one contig to another, or "repeat" passed twice
};
static inline void list_joins(const std::vector<ContigPlace>& places, size_t contig, const std::string& name, bool turned, size_t len, std::vector<JoinRow>& rows) {
    const size_t first = rows.size();
    const int64_t clen = (int64_t)len;
    for (const ContigPlace& p : places) if (p.contig == contig) {
        const int64_t jb = std::clamp<int64_t>(turned ? clen - p.end : p.beg, 0, clen);
        const int64_t je = std::clamp<int64_t>(turned ? clen - p.beg : p.end, jb, clen);
        rows.push_back({name, jb, je, p.id, p.loop ? "loop" : "join"});
    }
    std::sort(rows.begin() + (ptrdiff_t)first, rows.end(), [](const JoinRow& x, const JoinRow& y) { return std::tie(x.beg, x.end, x.id) < std::tie(y.beg, y.end, y.id); });
}
static inline void list_joins(const std::vector<ContigPlace>& places, const std::vector<ContigRecord>& contigs, std::vector<JoinRow>& rows) {
    for (size_t c = 0; c < contigs.size(); ++c) list_joins(places, c, contigs[c].name, false, contigs[c].seq.size(), rows);
}

static inline bool write_unphased_joins(const std::string& path, const std::vector<JoinRow>& rows) {
    std::FILE* fp = std::fopen(path.c_str(), "wb");
    if (!fp) return false;
    bool ok = true;
    for (const JoinRow& r : rows) ok = ok && std::fprintf(fp, "%s\t%lld\t%lld\t%s_%u\n", r.contig.c_str(), (long long)r.beg, (long long)r.end, r.kind, r.id + 1) > 0;
    return (std::fclose(fp) == 0) && ok;
}

} // namespace carina::v10
