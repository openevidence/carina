#pragma once
// What the sequencer read, where a correction has changed it.
//
// Evidence is counted from the reads as they were read, in every round. A corrected base is no observation: the read took it from
// others. Where an error and a variant explain the reads about equally well, reads with different partners decide differently, and a
// base that only one strand gets wrong ends up on reads of both, which is how a variant looks. So for every base that a correction
// changed the read keeps what was there; and a base that was overwritten too early comes back when its place turns out to be a variant.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace carina::v10 {

// A base that was read and is not what the corrected read has in its run `at`.
struct ReadAs {
    uint32_t at : 26 = 0;
    uint32_t base : 3 = 4;    // 0-3; 4: none
    uint32_t quality : 2 = 0; // the class of its stated quality
    uint32_t placed : 1 = 0;  // copies were told apart at this place, and the corrected base is that of the read's own
};

class FirstReading {
public:
    friend struct CkptIO;
    void add(const std::vector<ReadAs>& of_next_read, size_t its_runs) {
        all_.insert(all_.end(), of_next_read.begin(), of_next_read.end());
        from_.push_back(all_.size());
        runs_ += (double)its_runs;
    }
    // These reads are again what was read.
    void forget(const std::vector<uint8_t>& reads) {
        size_t at = 0, kept = 0;
        for (size_t r = 0; r + 1 < from_.size(); ++r) {
            const size_t end = from_[r + 1];
            for (; at < end; ++at) if (!reads[r]) all_[kept++] = all_[at];
            from_[r + 1] = kept;
        }
        all_.resize(kept);
    }
    // What a read has changed since, by run.
    const ReadAs* begin(uint32_t read) const { return all_.data() + ((size_t)read + 1 < from_.size() ? from_[read] : 0); }
    const ReadAs* end(uint32_t read) const { return all_.data() + ((size_t)read + 1 < from_.size() ? from_[(size_t)read + 1] : 0); }
    size_t changes(uint32_t read) const { return (size_t)(end(read) - begin(read)); }
    double changes_per_run() const { return (double)all_.size() / std::max(1.0, runs_); }
    // What was read in run `at`, if it was something else.
    const ReadAs* find(uint32_t read, int32_t at) const {
        const ReadAs* const last = end(read);
        const ReadAs* const x = std::lower_bound(begin(read), last, at, [](const ReadAs& a, int32_t t) { return (int32_t)a.at < t; });
        return x != last && (int32_t)x->at == at ? x : nullptr;
    }

private:
    std::vector<ReadAs> all_;
    std::vector<uint64_t> from_{0}; // of every read, where its changes start; and where all end
    double runs_ = 0.0;             // of all reads
};

} // namespace carina::v10
