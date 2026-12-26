#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

namespace carina::v10::origin {

// Consecutive vertices (2*i, 2*i+1) are the two ends of contig i.
// Match each contig internally; the other edges are physical dovetails.
// Delete the unused end of the first contig. Starting at the remaining
// free end, alternate dovetails with matched edges. Each even vertex is
// a possible exit: there is a simple walk to it using each contig once
// at most. A plain directed flood could reuse a contig in reverse.
//
// This is the one-root case of Edmonds' alternating forest. There is no
// second free vertex: we seek every possible even endpoint, not a larger
// matching. An edge between even vertices closes an odd cycle, which can
// be crossed in either direction. Contract that blossom and expose all
// its vertices as possible even exits. No walk is emitted or spliced.
class ExitPaths {
    using Vertex = size_t;
    std::vector<std::vector<Vertex>> adj_;
    std::vector<Vertex> base_, parent_, seen_, queue_, stem_;
    std::vector<uint8_t> even_, marked_;
    Vertex root_ = 0;

    Vertex previous(Vertex v) const { return base_[parent_[v ^ 1]]; }

    Vertex common(Vertex u, Vertex v) {
        stem_.clear();
        for (u = base_[u]; u != root_; u = previous(u)) {
            marked_[u] = 1;
            stem_.push_back(u);
        }
        for (v = base_[v]; v != root_ && !marked_[v]; v = previous(v)) {}
        for (Vertex x : stem_) marked_[x] = 0;
        return v;
    }

    void trace(Vertex v, Vertex child, Vertex ancestor) {
        while (base_[v] != ancestor) {
            marked_[base_[v]] = marked_[base_[v ^ 1]] = 1;
            parent_[v] = child;
            child = v ^ 1;
            v = parent_[child];
        }
    }

    void contract(Vertex u, Vertex v) {
        const Vertex a = common(u, v);
        trace(u, v, a);
        trace(v, u, a);
        for (Vertex x : seen_) {
            if (!marked_[base_[x]]) continue;
            base_[x] = a;
            if (!even_[x]) {
                even_[x] = 1;
                queue_.push_back(x);
            }
        }
        for (Vertex x : seen_) marked_[x] = 0;
    }

public:
    explicit ExitPaths(size_t contigs) : adj_(2 * contigs), base_(adj_.size()),
            parent_(adj_.size(), adj_.size()), even_(adj_.size()), marked_(adj_.size()) {
        std::iota(base_.begin(), base_.end(), size_t{0});
    }

    void connect(Vertex u, Vertex v) {
        adj_.at(u).push_back(v);
        adj_.at(v).push_back(u);
    }

    void from(Vertex root) {
        // Charge initialization only to the part visited by the last search.
        for (Vertex x : seen_) {
            base_[x] = x;
            parent_[x] = adj_.size();
            even_[x] = 0;
        }
        root_ = root;
        seen_.assign(1, root);
        queue_.assign(1, root);
        even_.at(root) = 1;
        for (size_t i = 0; i < queue_.size(); ++i) {
            const Vertex u = queue_[i];
            for (Vertex v : adj_[u]) {
                if (v == (root ^ 1) || v == (u ^ 1) || base_[u] == base_[v]) continue;
                if (even_[v]) {
                    contract(u, v);
                } else if (parent_[v] == adj_.size()) {
                    parent_[v] = u;
                    seen_.push_back(v);
                    seen_.push_back(v ^ 1);
                    even_[v ^ 1] = 1;
                    queue_.push_back(v ^ 1);
                }
            }
        }
    }

    bool reaches(Vertex exit) const { return even_.at(exit) != 0; }
};

} // namespace carina::v10::origin
