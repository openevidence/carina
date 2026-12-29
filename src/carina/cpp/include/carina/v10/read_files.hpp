#pragma once
// Reads from files: FASTQ, FASTA or BAM, packed or not

#include "carina/common.hpp"
#include "carina/v10/gz_reader.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

namespace carina::v10 {

class ReadFile {
public:
    bool open(const std::string& path, int n_threads) {
        header_.clear();
        format_ = 0;
        whole_ = in_.open(path, n_threads);
        bam_ = whole_ && in_.goes_on_with("BAM\1");
        if (bam_) whole_ = begin_bam();
        return whole_;
    }
    bool is_bam() const { return bam_; }
    // The next read as it was sequenced, and its qualities if the file has any. False at the end, and where the file is damaged.
    bool next(std::string& bases, std::string& qualities) {
        bases.clear();
        qualities.clear();
        if (bam_) return whole_ && next_of_bam(bases, qualities);
        while (whole_ && header_.empty()) if (!in_.line(header_)) return false;
        if (!whole_) return false;
        const char format = header_[0];
        if (format_ == 0) format_ = format;
        if (format != format_) return whole_ = false;
        if (format == '@') {
            whole_ = in_.line(bases) && in_.line(header_) && !header_.empty() && header_[0] == '+';
            if (whole_) {
                const bool has_qualities = in_.line(qualities);
                whole_ = (has_qualities || (bases.empty() && in_.ok())) && qualities.size() == bases.size();
            }
            header_.clear();
            return whole_;
        }
        whole_ = format == '>';
        header_.clear();
        while (whole_ && in_.line(line_)) {
            if (line_.empty()) continue;
            if (line_[0] == '>') { header_.swap(line_); break; }
            if (line_[0] == '@') { whole_ = false; break; }
            bases += line_;
        }
        return whole_;
    }
    // Once there is no other read: has all of the file been read, and without a fault?
    bool ok() const { return whole_ && in_.ok(); }

private:
    bool begin_bam() {
        uint32_t length = 0, references = 0;
        if (!in_.read(nullptr, 4) || !in_.read(&length, 4) || !in_.read(nullptr, length) || !in_.read(&references, 4)) return false;
        for (uint32_t i = 0; i < references; ++i) if (!in_.read(&length, 4) || !in_.read(nullptr, (uint64_t)length + 4)) return false;
        return true;
    }
    // Alignments are ignored, and secondary and supplementary records left out, so that every read is seen once.
    bool next_of_bam(std::string& bases, std::string& qualities) {
        while (!in_.at_end()) {
            uint32_t size = 0, n_bases = 0;
            whole_ = in_.read(&size, 4) && size >= 32 && size <= (256u << 20);
            if (!whole_) return false;
            record_.resize(size);
            whole_ = in_.read(record_.data(), size);
            if (!whole_) return false;
            uint16_t n_cigar = 0, flag = 0;
            std::memcpy(&n_cigar, record_.data() + 12, 2);
            std::memcpy(&flag, record_.data() + 14, 2);
            std::memcpy(&n_bases, record_.data() + 16, 4);
            const size_t at = 32u + (size_t)record_[8] + 4u * (size_t)n_cigar, qualities_at = at + ((size_t)n_bases + 1u) / 2u;
            whole_ = qualities_at + n_bases <= size;
            if (!whole_) return false;
            if ((flag & 0x900u) != 0u || n_bases == 0) continue;
            bases.resize(n_bases);
            for (size_t i = 0; i < n_bases; ++i) bases[i] = "=ACMGRSVTWYHKDBN"[record_[at + i / 2] >> (i % 2 == 0 ? 4 : 0) & 15];
            qualities.assign(n_bases, 'I');
            if (record_[qualities_at] != 0xFFu) for (size_t i = 0; i < n_bases; ++i) qualities[i] = (char)(33 + std::min<uint8_t>(record_[qualities_at + i], 93));
            if ((flag & 0x14u) == 0x10u) { // it is aligned to the other strand
                bases = carina::revcomp_keep_n(bases);
                std::reverse(qualities.begin(), qualities.end());
            }
            return true;
        }
        return false;
    }

    FileStream in_;
    bool whole_ = false, bam_ = false;
    char format_ = 0;
    std::string header_; // of the next read, if it has been read
    std::string line_;
    std::vector<uint8_t> record_;
};

} // namespace carina::v10
