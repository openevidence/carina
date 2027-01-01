#pragma once

#include "carina/common.hpp"
#include "carina/v10/read_files.hpp"
#include <future>
#include "carina/packed_runs.hpp"
#include "carina/parent_markers.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#else
#ifndef CARINA_OMP_STUBS_DEFINED
#define CARINA_OMP_STUBS_DEFINED
static inline int omp_get_thread_num() { return 0; }
static inline int omp_get_max_threads() { return 1; }
static inline void omp_set_num_threads(int) {}
#endif
#endif

namespace carina_ext {

// Deterministic 128-bit sequence hash (8-byte word-at-a-time).
static inline carina::Hash128 fast_hash_seq128(const std::string& s) {
    const size_t n = s.size();
    const uint8_t* p = (const uint8_t*)s.data();
    uint64_t h1 = 0x243f6a8885a308d3ULL ^ (uint64_t)n;
    uint64_t h2 = 0x13198a2e03707344ULL ^ ((uint64_t)n * 0x9e3779b97f4a7c15ULL);
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        uint64_t w;
        std::memcpy(&w, p + i, 8);
        h1 = carina::splitmix64(h1 ^ (w + i * 0x517cc1b727220a95ULL));
        h2 = carina::splitmix64((h2 + w * 0x94d049bb133111ebULL) ^ (i << 3));
    }
    if (i < n) {
        uint64_t w = 0;
        std::memcpy(&w, p + i, n - i);
        h1 = carina::splitmix64(h1 ^ (w + i * 0x517cc1b727220a95ULL));
        h2 = carina::splitmix64((h2 + w * 0x94d049bb133111ebULL) ^ (i << 3));
    }
    return {h1, h2};
}

struct ReadMeta {
    uint64_t byte_off = 0;
    uint32_t len = 0;
    uint32_t rle_len = 0;
    float mean_q = 20.0f;
    uint8_t regime = 0;
    uint8_t flags = 0;      // bit 0: flipped_canon, bit 1: is_chimeric, bit 2: is_contained, bit 3: qualities follow the bases, bit 4: indexed
    uint8_t trio_hap = 0;   // 0 = ambig/none, 1 = hap1 (pat), 2 = hap2 (mat)
    uint8_t _pad = 0;
    carina::Hash128 h;
};

static inline uint8_t pack4_byte(uint8_t b0, uint8_t b1, uint8_t b2, uint8_t b3) {
    return (uint8_t)((b0 & 3u) | ((b1 & 3u) << 2) | ((b2 & 3u) << 4) | ((b3 & 3u) << 6));
}

// Pack sanitized DNA string into 2-bit bytes and count RLE length in one fast pass
static inline uint32_t pack_dna_2bit(const std::string& seq, std::vector<uint8_t>& out_bytes) {
    const uint32_t len = (uint32_t)seq.size();
    const uint64_t nbytes = ((uint64_t)len + 3ULL) >> 2;
    out_bytes.resize((size_t)nbytes);
    uint32_t rle_len = 0;
    char prev_c = 0;
    uint64_t bi = 0;
    uint32_t i = 0;
    const char* s = seq.data();
    for (; i + 3 < len; i += 4) {
        char c0 = s[i], c1 = s[i + 1], c2 = s[i + 2], c3 = s[i + 3];
        if (c0 != prev_c) { ++rle_len; prev_c = c0; }
        if (c1 != prev_c) { ++rle_len; prev_c = c1; }
        if (c2 != prev_c) { ++rle_len; prev_c = c2; }
        if (c3 != prev_c) { ++rle_len; prev_c = c3; }
        out_bytes[bi++] = pack4_byte(
            carina::base2code(c0), carina::base2code(c1),
            carina::base2code(c2), carina::base2code(c3));
    }
    if (i < len) {
        uint8_t v = 0;
        for (uint32_t k = 0; i + k < len; ++k) {
            char ck = s[i + k];
            if (ck != prev_c) { ++rle_len; prev_c = ck; }
            v |= (uint8_t)(carina::base2code(ck) << (2 * k));
        }
        out_bytes[bi++] = v;
    }
    return rle_len;
}

// The sequencer states for every base how likely it is wrong. Kept is the decade of that probability: 0 above 1/10, ..., 3
// below 1/1000. What a class is worth is learned from the reads (site_law.hpp).
constexpr uint8_t kBestQuality = 3u;
static inline uint8_t quality_class(char phred33) { return (uint8_t)std::clamp(((int)(unsigned char)phred33 - 33) / 10, 0, (int)kBestQuality); }

// Appends the classes of the runs of a read to its packed bases, unless all are of the best class. Returns whether it did.
static inline bool pack_quality(const std::vector<uint8_t>& classes, std::vector<uint8_t>& out_bytes) {
    if (std::all_of(classes.begin(), classes.end(), [](uint8_t c) { return c == kBestQuality; })) return false;
    const size_t start = out_bytes.size();
    out_bytes.resize(start + (classes.size() + 3) / 4, 0u);
    for (size_t i = 0; i < classes.size(); ++i) out_bytes[start + i / 4] |= (uint8_t)((classes[i] & 3u) << (2 * (i % 4)));
    return true;
}

class PackedReadStore {
public:
    std::vector<ReadMeta> meta;
    uint64_t total_raw_bases = 0;
    uint64_t total_rle_bases = 0;

    PackedReadStore() = default;
    ~PackedReadStore() { close_mapping(); }
    PackedReadStore(const PackedReadStore&) = delete;
    PackedReadStore& operator=(const PackedReadStore&) = delete;
    PackedReadStore(PackedReadStore&& o) noexcept { move_from(std::move(o)); }
    PackedReadStore& operator=(PackedReadStore&& o) noexcept {
        if (this != &o) { close_mapping(); move_from(std::move(o)); }
        return *this;
    }

    static constexpr size_t kStreamStoreBytes = (size_t{4} << 30); // 4 GiB .2bit (~16 Gb reads): zero overhead below; drops RssFile ~0 on 3.1-Gb WGS!
    void set_stream_threshold(size_t bytes) noexcept { stream_threshold_ = bytes; }
    bool is_streaming() const noexcept { return fd_ >= 0 && mmap_ptr_ == nullptr && mmap_size_ > 0; }
    size_t size() const { return meta.size(); }
    bool empty() const { return meta.empty(); }

    void close_mapping() {
        if (mmap_ptr_ && mmap_ptr_ != MAP_FAILED && mmap_size_ > 0) {
            munmap((void*)mmap_ptr_, mmap_size_);
        }
        mmap_ptr_ = nullptr;
        mmap_size_ = 0;
        if (fd_ >= 0) { close(fd_); fd_ = -1; }
        if (owns_file_ && !backing_path_.empty()) {
            std::error_code ec;
            std::filesystem::remove(backing_path_, ec);
            backing_path_.clear();
        }
    }

    bool open_for_write(const std::string& path, bool remove_on_destroy = true) {
        close_mapping();
        backing_path_ = path;
        owns_file_ = remove_on_destroy;
        wfp_ = std::fopen(path.c_str(), "wb");
        if (!wfp_) return false;
        wbuf_.resize(4 << 20);
        std::setvbuf(wfp_, wbuf_.data(), _IOFBF, wbuf_.size());
        cur_byte_off_ = 0;
        meta.clear();
        total_raw_bases = 0;
        total_rle_bases = 0;
        return true;
    }

    uint32_t append_packed(const uint8_t* packed_bytes, size_t nbytes,
                           uint32_t len, uint32_t rle_len, float mean_q, uint8_t regime,
                           bool flipped_canon, const carina::Hash128& h, uint8_t trio_hap = 0, bool with_quality = false) {
        const size_t dna = ((uint64_t)len + 3) / 4;
        if (with_quality && nbytes != dna + ((uint64_t)rle_len + 3) / 4)
            throw std::invalid_argument("PackedReadStore: inconsistent quality length");
        const bool indexed = with_quality && carina::RunQuality::index(packed_bytes + dna, nbytes - dna, quality_tmp_);
        ReadMeta rm;
        rm.byte_off = cur_byte_off_;
        write_bytes(packed_bytes, indexed ? dna : nbytes);
        if (indexed) write_bytes(quality_tmp_.data(), quality_tmp_.size());
        rm.len = len;
        rm.rle_len = rle_len;
        rm.mean_q = mean_q;
        rm.regime = regime;
        rm.flags = (uint8_t)((flipped_canon ? 1u : 0u) | (with_quality ? 8u : 0u) | (indexed ? 16u : 0u));
        rm.trio_hap = trio_hap;
        rm.h = h;
        return remember(rm);
    }

    uint32_t append_seq(const std::string& seq, float mean_q, uint8_t regime,
                        bool flipped_canon, const carina::Hash128& h, uint8_t trio_hap = 0) {
        uint32_t rle_len = pack_dna_2bit(seq, pack_tmp_);
        return append_packed(pack_tmp_.data(), pack_tmp_.size(),
                             (uint32_t)seq.size(), rle_len, mean_q, regime, flipped_canon, h, trio_hap);
    }

    // A read of another store as it is, with its qualities.
    static inline bool pread_exact(int fd, uint64_t off, void* buf, size_t n) noexcept {
        auto* p = static_cast<uint8_t*>(buf);
        uint64_t cur = off;
        size_t rem = n;
        while (rem > 0) {
            const ssize_t r = ::pread(fd, p, rem, (off_t)cur);
            if (r <= 0) { if (r < 0 && errno == EINTR) continue; return false; }
            p += (size_t)r;
            cur += (uint64_t)r;
            rem -= (size_t)r;
        }
        return true;
    }

#if defined(__GNUC__) || defined(__clang__)
    __attribute__((noinline))
#endif
    const uint8_t* read_bases_pread_cold_(const ReadMeta& rm, std::vector<uint8_t>& scratch) const {
        const size_t nb = ((size_t)rm.len + 3u) / 4u;
        if (scratch.capacity() > (2ULL << 20) && nb < (256ULL << 10)) std::vector<uint8_t>().swap(scratch);
        scratch.resize(nb);
        if (!pread_exact(fd_, rm.byte_off, scratch.data(), nb))
            throw std::runtime_error("Failed pread in PackedReadStore");
        return scratch.data();
    }

    uint32_t append_read(const PackedReadStore& from, uint32_t rid) {
        const ReadMeta& m = from.meta[rid];
        const auto q = from.quality(rid, false);
        ReadMeta next = m;
        next.byte_off = cur_byte_off_;
        next.flags &= 1u | 8u | 16u;
        const size_t tot = (size_t)(((uint64_t)m.len + 3) / 4 + q.bytes());
        if (from.mmap_ptr_) {
            write_bytes(from.mmap_ptr_ + m.byte_off, tot);
        } else if (tot > 0) {
            std::vector<uint8_t> tmp(tot);
            if (!pread_exact(from.fd_, m.byte_off, tmp.data(), tot))
                throw std::runtime_error("Failed pread in append_read");
            write_bytes(tmp.data(), tot);
        }
        return remember(next);
    }

    bool finalize_and_mmap(bool sort_canonical = true) {
        if (wfp_) {
            bool ok_fl = (std::fflush(wfp_) == 0);
#if defined(__linux__)
            if (ok_fl && cur_byte_off_ > stream_threshold_) (void)::posix_fadvise(::fileno(wfp_), 0, 0, POSIX_FADV_DONTNEED);
#endif
            bool ok_cl = (std::fclose(wfp_) == 0);
            wfp_ = nullptr;
            if (!ok_fl || !ok_cl) return false;
        }
        wbuf_.clear(); wbuf_.shrink_to_fit();
        pack_tmp_.clear(); pack_tmp_.shrink_to_fit();
        quality_tmp_.clear(); quality_tmp_.shrink_to_fit();

        if (sort_canonical && !meta.empty()) {
            std::sort(meta.begin(), meta.end(), [](const ReadMeta& a, const ReadMeta& b) {
                if (!(a.h == b.h)) return a.h < b.h;
                if (a.len != b.len) return a.len < b.len;
                return a.byte_off < b.byte_off;
            });
        }
        if (cur_byte_off_ == 0) { mmap_ptr_ = nullptr; mmap_size_ = 0; return true; }

        fd_ = ::open(backing_path_.c_str(), O_RDONLY);
        if (fd_ < 0) return false;
        struct stat st{};
        if (::fstat(fd_, &st) != 0 || (uint64_t)st.st_size != cur_byte_off_) {
            ::close(fd_); fd_ = -1; return false;
        }
        mmap_size_ = (size_t)st.st_size;
        if (mmap_size_ > stream_threshold_) {
            mmap_ptr_ = nullptr;
#if defined(__linux__)
            (void)::posix_fadvise(fd_, 0, 0, POSIX_FADV_DONTNEED);
#endif
            return true;
        }
        mmap_ptr_ = (const uint8_t*)::mmap(nullptr, mmap_size_, PROT_READ, MAP_PRIVATE, fd_, 0);
        if (mmap_ptr_ == MAP_FAILED) { mmap_ptr_ = nullptr; ::close(fd_); fd_ = -1; return false; }
        ::madvise((void*)mmap_ptr_, mmap_size_, MADV_RANDOM);
        return true;
    }

    bool open_existing(const std::string& path, std::vector<ReadMeta> saved_meta,
                       uint64_t raw_bp, uint64_t rle_bp, uint64_t file_bytes,
                       bool remove_on_destroy = false) {
        close_mapping();
        backing_path_ = path;
        owns_file_ = remove_on_destroy;
        meta = std::move(saved_meta);
        total_raw_bases = raw_bp;
        total_rle_bases = rle_bp;
        cur_byte_off_ = file_bytes;
        return finalize_and_mmap(false);
    }

    void set_remove_on_destroy(bool rm) noexcept { owns_file_ = rm; }
    uint64_t backing_bytes() const noexcept { return cur_byte_off_; }
    const std::string& backing_path() const noexcept { return backing_path_; }

    bool clone_to(const std::string& dst_path, PackedReadStore& dst, bool remove_on_destroy = true) const {
        dst.close_mapping();
        if (!backing_path_.empty() && std::filesystem::exists(backing_path_)) {
            std::filesystem::copy_file(backing_path_, dst_path, std::filesystem::copy_options::overwrite_existing);
        } else {
            FILE* fp = std::fopen(dst_path.c_str(), "wb");
            if (!fp) return false;
            std::fclose(fp);
        }
        dst.backing_path_ = dst_path;
        dst.owns_file_ = remove_on_destroy;
        dst.meta = meta;
        dst.total_raw_bases = total_raw_bases;
        dst.total_rle_bases = total_rle_bases;
        dst.cur_byte_off_ = cur_byte_off_;
        return dst.finalize_and_mmap(false);
    }

    bool same_seq_packed(uint32_t rid, const PackedReadStore& other, uint32_t other_rid) const {
        const auto& a = meta[rid];
        const auto& b = other.meta[other_rid];
        if (a.len != b.len || a.rle_len != b.rle_len) return false;
        if (a.len == 0) return true;
        const uint8_t* pa = mmap_ptr_ ? (mmap_ptr_ + a.byte_off) : nullptr;
        const uint8_t* pb = other.mmap_ptr_ ? (other.mmap_ptr_ + b.byte_off) : nullptr;
        if (!pa) { thread_local std::vector<uint8_t> tl_a; pa = read_bases_pread_cold_(a, tl_a); }
        if (!pb) { thread_local std::vector<uint8_t> tl_b; pb = other.read_bases_pread_cold_(b, tl_b); }
        const size_t full = (size_t)(a.len >> 2);
        if (full && std::memcmp(pa, pb, full) != 0) return false;
        const uint32_t rem = a.len & 3u;
        if (rem) {
            const uint8_t mask = (uint8_t)((1u << (2u * rem)) - 1u);
            if ((pa[full] & mask) != (pb[full] & mask)) return false;
        }
        return true;
    }

    const uint8_t* raw_2bit_ptr(uint32_t rid, std::vector<uint8_t>& scratch) const {
        const auto& rm = meta[rid];
        const size_t nbytes = ((size_t)rm.len + 3u) >> 2;
        if (nbytes == 0u) return nullptr;
        if (mmap_ptr_) [[likely]] return mmap_ptr_ + rm.byte_off;
        scratch.resize(nbytes + 2u);
        if (!pread_exact(fd_, rm.byte_off, scratch.data(), nbytes))
            throw std::runtime_error("Failed pread in raw_2bit_ptr()");
        scratch[nbytes] = 0u; scratch[nbytes + 1u] = 0u;
        return scratch.data();
    }

    void decode_seq(uint32_t rid, std::string& out) const {
        const auto& rm = meta[rid];
        uint32_t len = rm.len;
        out.resize(len);
        if (len == 0) return;
        const uint8_t* p = mmap_ptr_ ? (mmap_ptr_ + rm.byte_off) : nullptr;
        if (!p) { thread_local std::vector<uint8_t> tl_buf; p = read_bases_pread_cold_(rm, tl_buf); }
        static constexpr char LUT[4] = {'A', 'C', 'G', 'T'};
        char* dst = out.data();
        uint32_t i = 0;
        for (; i + 3 < len; i += 4) {
            uint8_t b = p[i >> 2];
            dst[i]     = LUT[b & 3u];
            dst[i + 1] = LUT[(b >> 2) & 3u];
            dst[i + 2] = LUT[(b >> 4) & 3u];
            dst[i + 3] = LUT[(b >> 6) & 3u];
        }
        for (; i < len; ++i) dst[i] = LUT[(p[i >> 2] >> ((i & 3u) << 1)) & 3u];
    }

    void decode_seq_rc(uint32_t rid, std::string& out) const {
        const auto& rm = meta[rid];
        uint32_t len = rm.len;
        out.resize(len);
        if (len == 0) return;
        const uint8_t* p = mmap_ptr_ ? (mmap_ptr_ + rm.byte_off) : nullptr;
        if (!p) { thread_local std::vector<uint8_t> tl_buf; p = read_bases_pread_cold_(rm, tl_buf); }
        static constexpr char CLUT[4] = {'T', 'G', 'C', 'A'};
        char* dst = out.data();
        for (uint32_t i = 0; i < len; ++i) {
            uint32_t src = len - 1 - i;
            dst[i] = CLUT[(p[src >> 2] >> ((src & 3u) << 1)) & 3u];
        }
    }

    void decode_rle(uint32_t rid, carina::RLESeq& out) const {
        const auto& rm = meta[rid];
        if (mmap_ptr_) [[likely]] {
            packed_runs::decode<false>(rm.len ? mmap_ptr_ + rm.byte_off : nullptr, rm.len, rm.rle_len, out);
            return;
        }
        if (rm.len == 0) { packed_runs::decode<false>(nullptr, 0, 0, out); return; }
        thread_local std::vector<uint8_t> tl_buf;
        packed_runs::decode<false>(read_bases_pread_cold_(rm, tl_buf), rm.len, rm.rle_len, out);
    }

    void decode_rle_rc(uint32_t rid, carina::RLESeq& out) const {
        const auto& rm = meta[rid];
        if (mmap_ptr_) [[likely]] {
            packed_runs::decode<true>(rm.len ? mmap_ptr_ + rm.byte_off : nullptr, rm.len, rm.rle_len, out);
            return;
        }
        if (rm.len == 0) { packed_runs::decode<true>(nullptr, 0, 0, out); return; }
        thread_local std::vector<uint8_t> tl_buf;
        packed_runs::decode<true>(read_bases_pread_cold_(rm, tl_buf), rm.len, rm.rle_len, out);
    }

    void copy_packed_raw(uint32_t rid, std::vector<uint8_t>& dst, uint32_t& raw_len, uint32_t& rle_len, uint8_t& qflags) const {
        const auto& rm = meta[rid];
        raw_len = rm.len;
        rle_len = rm.rle_len;
        qflags = (rm.flags & 8u) ? ((rm.flags & 16u) ? 2u : 1u) : 0u;
        const size_t base_b = ((size_t)rm.len + 3u) / 4u;
        size_t qb = 0;
        if (qflags == 1u) {
            qb = ((size_t)rm.rle_len + 3u) / 4u;
        } else if (qflags == 2u) {
            thread_local std::vector<uint8_t> tl_q;
            qb = quality(rid, false, tl_q).bytes();
        }
        const size_t nb = base_b + qb;
        dst.resize(nb);
        if (nb == 0) return;
        if (mmap_ptr_) [[likely]] {
            std::memcpy(dst.data(), mmap_ptr_ + rm.byte_off, nb);
        } else if (!pread_exact(fd_, rm.byte_off, dst.data(), nb)) {
            throw std::runtime_error("Failed pread in copy_packed_raw");
        }
    }

    // This mapping is read-only. Advise only strictly interior full pages so
    // boundary pages shared with concurrent neighbour chunks stay resident.
    void prefetch_reads(uint32_t first, uint32_t last) const noexcept {
        static const long page = ::sysconf(_SC_PAGESIZE);
        if (!mmap_ptr_ || page <= 0 || first > last || last >= meta.size()) return;
        const uint64_t pg = (uint64_t)page;
        const uint64_t beg = meta[first].byte_off;
        const uint64_t end = meta[last].byte_off + (uint64_t(meta[last].len) + 3) / 4;
        if (beg >= end || end > mmap_size_) return;
        const uint64_t from = (beg / pg) * pg;
        const uint64_t to = std::min<uint64_t>(mmap_size_, ((end + pg - 1) / pg) * pg);
        if (from < to) ::madvise((void*)(mmap_ptr_ + from), (size_t)(to - from), MADV_WILLNEED);
    }

    void release_reads(uint32_t first, uint32_t last) const noexcept {
        static const long page = ::sysconf(_SC_PAGESIZE);
        if (!mmap_ptr_ || page <= 0) return;
        const uint64_t pg = (uint64_t)page;
        const uint64_t beg = meta[first].byte_off;
        const uint64_t end = meta[last].byte_off + (uint64_t(meta[last].len) + 3) / 4;
        if (beg >= end || end > mmap_size_) return;
        const uint64_t from = ((beg + pg - 1) / pg) * pg;
        const uint64_t to = (end / pg) * pg;
        if (from < to && to <= mmap_size_)
            ::madvise((void*)(mmap_ptr_ + from), (size_t)(to - from), MADV_DONTNEED);
    }

    // The quality classes of the runs of a read, or of its reverse complement.
#if defined(__GNUC__) || defined(__clang__)
    __attribute__((noinline))
#endif
    carina::RunQuality quality_pread_cold_(const ReadMeta& rm, bool rc, std::vector<uint8_t>& buf) const {
        const uint64_t qoff = rm.byte_off + (((uint64_t)rm.len + 3ULL) >> 2);
        const bool is_idx = (rm.flags & 16u) != 0u;
        const size_t raw_len = ((size_t)rm.rle_len + 3u) / 4u;
        size_t qb = raw_len;
        if (is_idx && raw_len > 0) {
            uint8_t hdr[carina::RunQuality::header];
            const size_t last_blk = (raw_len - 1u) / carina::RunQuality::width;
            if (!pread_exact(fd_, qoff + last_blk * carina::RunQuality::header, hdr, sizeof(hdr)))
                throw std::runtime_error("Failed pread in indexed quality()");
            uint64_t m = 0; uint32_t off32 = 0;
            std::memcpy(&m, hdr, sizeof(m));
            std::memcpy(&off32, hdr + sizeof(m), sizeof(off32));
            qb = (size_t)off32 + (size_t)std::popcount(m);
        }
        buf.resize(qb);
        if (qb > 0 && !pread_exact(fd_, qoff, buf.data(), qb))
            throw std::runtime_error("Failed pread in quality()");
        return {qb ? buf.data() : nullptr, rm.rle_len, rc, is_idx};
    }

    carina::RunQuality quality(uint32_t rid, bool rc, std::vector<uint8_t>& buf) const {
        const auto& rm = meta[rid];
        if ((rm.flags & 8u) == 0u) return {};
        if (mmap_ptr_) [[likely]] {
            return {mmap_ptr_ + rm.byte_off + (((uint64_t)rm.len + 3ULL) >> 2), rm.rle_len, rc, (rm.flags & 16u) != 0u};
        }
        return quality_pread_cold_(rm, rc, buf);
    }

    carina::RunQuality quality(uint32_t rid, bool rc) const {
        const auto& rm = meta[rid];
        if ((rm.flags & 8u) == 0u) return {};
        if (mmap_ptr_) [[likely]] {
            return {mmap_ptr_ + rm.byte_off + (((uint64_t)rm.len + 3ULL) >> 2), rm.rle_len, rc, (rm.flags & 16u) != 0u};
        }
        thread_local std::vector<uint8_t> tl_q;
        return quality_pread_cold_(rm, rc, tl_q);
    }

    void release_page_cache() const {
        if (mmap_ptr_ && mmap_size_ > 0) {
            ::madvise((void*)mmap_ptr_, mmap_size_, MADV_DONTNEED);
        } else if (fd_ >= 0) {
#if defined(__linux__)
            (void)::posix_fadvise(fd_, 0, 0, POSIX_FADV_DONTNEED);
#endif
        }
    }

    bool is_flipped(uint32_t rid) const { return (meta[rid].flags & 1u) != 0; }
    bool is_chimeric(uint32_t rid) const { return (meta[rid].flags & 2u) != 0; }
    bool is_contained(uint32_t rid) const { return (meta[rid].flags & 4u) != 0; }

private:
    void write_bytes(const uint8_t* bytes, size_t n) {
        if (n && std::fwrite(bytes, 1, n, wfp_) != n)
            throw std::runtime_error("PackedReadStore: disk write failed on " + backing_path_);
        cur_byte_off_ += n;
    }

    uint32_t remember(const ReadMeta& m) {
        const uint32_t idx = (uint32_t)meta.size();
        meta.push_back(m);
        total_raw_bases += m.len;
        total_rle_bases += m.rle_len;
        return idx;
    }

    std::string backing_path_;
    bool owns_file_ = true;
    FILE* wfp_ = nullptr;
    std::vector<char> wbuf_;
    std::vector<uint8_t> pack_tmp_, quality_tmp_;
    uint64_t cur_byte_off_ = 0;
    int fd_ = -1;
    const uint8_t* mmap_ptr_ = nullptr;
    size_t mmap_size_ = 0;
    size_t stream_threshold_ = kStreamStoreBytes;

    void move_from(PackedReadStore&& o) noexcept {
        meta = std::move(o.meta);
        total_raw_bases = o.total_raw_bases;
        total_rle_bases = o.total_rle_bases;
        backing_path_ = std::move(o.backing_path_);
        owns_file_ = o.owns_file_;
        wfp_ = o.wfp_; o.wfp_ = nullptr;
        cur_byte_off_ = o.cur_byte_off_;
        fd_ = o.fd_; o.fd_ = -1;
        mmap_ptr_ = o.mmap_ptr_; o.mmap_ptr_ = nullptr;
        mmap_size_ = o.mmap_size_; o.mmap_size_ = 0;
        stream_threshold_ = o.stream_threshold_;
        o.owns_file_ = false;
    }
};

// For commutative read sweeps only. Reorder the work, not the read ids or
// sequences: nearby file offsets share pages and leave the working set
// together at the end of each scheduling chunk.
class ReadWindows {
    const PackedReadStore& store_;
    std::vector<uint32_t> order_;
    size_t chunk_;
    bool contiguous_;

    struct Range {
        const PackedReadStore& store;
        const uint32_t *lo, *hi;
        bool release;
        Range(const PackedReadStore& s, const uint32_t* a, const uint32_t* b, bool rel) noexcept
            : store(s), lo(a), hi(b), release(rel) {
            if (release && lo < hi) store.prefetch_reads(*lo, hi[-1]);
        }
        const uint32_t* begin() const { return lo; }
        const uint32_t* end() const { return hi; }
        ~Range() { if (release && lo < hi) store.release_reads(*lo, hi[-1]); }
    };

public:
    ReadWindows(const PackedReadStore& store, size_t chunk, const std::vector<uint32_t>* subset = nullptr)
        : store_(store), order_(subset ? subset->size() : store.size()), chunk_(chunk), contiguous_(subset == nullptr) {
        if (chunk_ == 0) throw std::invalid_argument("Read window size must be positive");
        if (subset) order_ = *subset;
        else std::iota(order_.begin(), order_.end(), 0u);
        std::sort(order_.begin(), order_.end(), [&](uint32_t a, uint32_t b) {
            return store.meta[a].byte_off < store.meta[b].byte_off;
        });
    }

    size_t size() const { return order_.size() / chunk_ + (order_.size() % chunk_ != 0); }
    Range operator[](size_t i) const {
        const size_t lo = i * chunk_, hi = std::min(order_.size(), lo + chunk_);
        return {store_, order_.data() + lo, order_.data() + hi, contiguous_};
    }
};

// =============================================================================
// Reads from files
// =============================================================================

// Every read of a FASTQ, FASTA or BAM file, compressed or not: visit(bases, qualities), until that is false; without qualities where
// the file has none. False if the file cannot be read, or is damaged as far as it was read.
template <class Visit>
static inline bool visit_reads(const std::string& path, const Visit& visit) {
    if (carina::is_bam_file(path)) return carina::visit_bam(path, visit);
    if (carina::has_gz_suffix(path)) {
        struct stat st{};
        if (::stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode) && st.st_size == 0) return false;
    }
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return false;
    gzbuffer(gz, 4 << 20);
    std::vector<char> buf(65536);
    std::string line, seq, plus, qual;
    bool whole = true, more = true;
    while (more && whole && carina::gz_readline(gz, line, buf)) {
        if (line.empty()) continue;
        if (line[0] == '@') {
            whole = carina::gz_readline(gz, seq, buf) && carina::gz_readline(gz, plus, buf) && carina::gz_readline(gz, qual, buf)
                 && !plus.empty() && plus[0] == '+' && qual.size() == seq.size()
                 && carina::is_valid_iupac_seq(seq);
            if (whole && !seq.empty()) more = visit(std::move(seq), std::move(qual));
            seq.clear();
        } else if (line[0] == '>') {
            seq.clear();
            while (more && whole && carina::gz_readline(gz, line, buf)) {
                if (line.empty()) continue;
                if (line[0] != '>') {
                    if (!carina::is_valid_iupac_seq(line)) { whole = false; break; }
                    seq += line;
                    continue;
                }
                if (!seq.empty()) more = visit(std::move(seq), std::string());
                seq.clear();
            }
            if (whole && more && !seq.empty()) more = visit(std::move(seq), std::string());
            break;
        } else {
            whole = false; // neither format
        }
    }
    if (!more) { gzclose(gz); return whole; }
    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    const bool at_end = gzeof(gz) != 0 && (gz_err == Z_OK || gz_err == Z_STREAM_END);
    return gzclose(gz) == Z_OK && at_end && whole;
}

// A read as the stores keep it: in the smaller one of its two orientations, split where a base is not known.
struct PackedRead {
    std::vector<uint8_t> bytes;
    uint32_t len = 0, rle_len = 0;
    uint32_t from = 0; // of the read as it is in the file: where this piece of it begins
    bool flipped = false, with_quality = false;
    carina::Hash128 h;
};
// Pieces of kLongRead bases or more can overlap each other: they make the assembly. Shorter ones only tell what is right where they
// fit. Of a quality string the decade of the stated error probability is kept for every run; where a file has none, or all are of the
// best class, nothing is stored.
constexpr size_t kLongRead = 605, kShortRead = 50;
static inline void pack_read(const std::string& raw, const std::string& stated, std::vector<PackedRead>& out) {
    auto known = [&](size_t k) { return std::strchr("ACGTacgt", raw[k]) != nullptr && raw[k] != 0; };
    for (size_t at = 0; at < raw.size(); ) {
        if (!known(at)) { ++at; continue; }
        const size_t beg = at;
        size_t end = at; // behind the last base that is known
        for (; at < raw.size() && at - end < kShortRead; ++at) if (known(at)) end = at + 1;
        if (end - beg < kShortRead) continue;
        std::string s = carina::normalize_seq_keep_n(raw.substr(beg, end - beg)), rc = carina::revcomp_keep_n(s);
        PackedRead r;
        r.from = (uint32_t)beg;
        r.flipped = rc < s;
        if (r.flipped) s.swap(rc);
        for (size_t k = 1; k < s.size(); ++k) if (s[k] == 'N') s[k] = s[k - 1];
        r.len = (uint32_t)s.size();
        r.h = fast_hash_seq128(s);
        r.rle_len = pack_dna_2bit(s, r.bytes);
        if (stated.size() == raw.size()) {
            std::vector<uint8_t> classes;
            for (size_t k = 0; k < s.size(); ++k) {
                const uint8_t c = quality_class(stated[r.flipped ? end - 1 - k : beg + k]);
                if (k == 0 || s[k] != s[k - 1]) classes.push_back(c); else classes.back() = std::max(classes.back(), c);
            }
            const size_t bases = r.bytes.size();
            r.with_quality = pack_quality(classes, r.bytes);
            // reads of the same bases are told apart by their qualities
            for (size_t k = bases; k < r.bytes.size(); ++k) r.h.h2 = carina::splitmix64(r.h.h2 ^ r.bytes[k]);
        }
        out.push_back(std::move(r));
    }
}

// The reads of all files. A store is sorted by what its reads are, so that nothing depends on the order of the input or on the strand
// that was read. `in_file`: how many reads every file has.
static inline bool load_reads(const std::vector<std::string>& paths, const std::string& directory, PackedReadStore& longer, PackedReadStore& shorter, [[maybe_unused]] int n_threads, std::vector<size_t>* in_file = nullptr) {
    if (!longer.open_for_write(directory + "/raw_reads.2bit", true) || !shorter.open_for_write(directory + "/short_reads.2bit", true)) {
        std::cerr << "[ERROR] Cannot write reads to " << directory << "\n";
        return false;
    }
    constexpr size_t kBatchBases = 64 << 20;
    using Batch = std::vector<std::pair<std::string, std::string>>;
    std::vector<std::vector<PackedRead>> packed;
    auto pack_batch = [&](const Batch& batch) {
        packed.resize(std::max(packed.size(), batch.size()));
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 16)
        for (size_t i = 0; i < batch.size(); ++i) pack_read(batch[i].first, batch[i].second, packed[i]);
        for (size_t i = 0; i < batch.size(); ++i) {
            for (const PackedRead& r : packed[i]) (r.len >= kLongRead ? longer : shorter).append_packed(r.bytes.data(), r.bytes.size(), r.len, r.rle_len, 0.0f, 0, r.flipped, r.h, 0, r.with_quality);
            packed[i].clear();
        }
    };
    for (const auto& path : paths) {
        size_t reads = 0;
        carina::v10::ReadFile in;
        in.open(path, n_threads);
        auto read = [&in] {
            Batch batch;
            size_t bases = 0;
            for (std::string s, q; bases < kBatchBases && in.next(s, q); ) {
                if (s.empty()) continue;
                bases += s.size();
                batch.emplace_back(std::move(s), std::move(q));
            }
            return batch;
        };
        auto next = std::async(std::launch::async, read);
        for (Batch batch = next.get(); !batch.empty(); batch = next.get()) {
            next = std::async(std::launch::async, read);
            reads += batch.size();
            pack_batch(batch);
        }
        if (!in.ok()) {
            std::cerr << "[ERROR] Cannot open or read (corrupt/truncated input): " << path << "\n";
            return false;
        }
        if (in_file) in_file->push_back(reads);
    }
    if (longer.finalize_and_mmap(true) && shorter.finalize_and_mmap(true)) return true;
    std::cerr << "[ERROR] Cannot read back the reads written to " << directory << "\n";
    return false;
}

// =============================================================================
// Streaming Parental Trio .yak Hap-Mer Filter (YAK\2 Binary Format)
// - Reads `yak count` binary files bucket-by-bucket (1 << pre buckets)
// - Retains parent-specific unique k-mers re-indexed into 65,536 sorted buckets
// - Derives min_cnt per parental file from that file's full count histogram
// =============================================================================
class TrioYakFilter {
public:
    static constexpr int FAST_BITS = 16;
    static constexpr size_t FAST_BKTS = 1ULL << FAST_BITS;
    static constexpr uint64_t FAST_MASK = FAST_BKTS - 1ULL;

    bool active = false;
    int k = 31;
    uint64_t k_mask = 0;
    uint64_t n_hap1_kmers = 0;
    uint64_t n_hap2_kmers = 0;

    // Flat open-addressed hash table of exact 62-bit yak hashes (k <= 31): `(x << 2) | (1 + hap_bit)`, `0` = empty.
    std::vector<uint64_t> flat_table_;
    uint64_t flat_mask_ = 0;
    std::vector<ParentMarkers> fbuckets;

    void release_lookup_tables() noexcept {
        std::vector<uint64_t>().swap(flat_table_);
        std::vector<ParentMarkers>().swap(fbuckets);
        flat_mask_ = 0;
    }

    void build_flat_from_raw(std::vector<std::vector<uint64_t>>& raw_bkt, [[maybe_unused]] int n_threads) {
        std::vector<ParentMarkers>().swap(fbuckets);
        size_t total = 0;
        for (const auto& bv : raw_bkt) total += bv.size();
        if (k <= 0 || k > 31) {
            std::vector<uint64_t>().swap(flat_table_);
            flat_mask_ = 0;
            return;
        }
        const size_t cap = std::bit_ceil(std::max<size_t>(65536, total + total / 3 + 1024));
        flat_mask_ = (uint64_t)(cap - 1);
        flat_table_.assign(cap, 0ULL);
        #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 256)
        for (size_t fb = 0; fb < raw_bkt.size(); ++fb) {
            for (const uint64_t v : raw_bkt[fb]) {
                const uint64_t hap_bit = v & 1ULL;
                const uint64_t x = ((v >> 1) << FAST_BITS) | (uint64_t)fb;
                const uint64_t entry = (x << 2) | (1ULL + hap_bit);
                uint64_t idx = (x ^ (x >> 17) ^ (x >> 35)) & flat_mask_;
                while (true) {
                    uint64_t expected = 0ULL;
                    if (__atomic_compare_exchange_n(&flat_table_[(size_t)idx], &expected, entry, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) break;
                    idx = (idx + 1ULL) & flat_mask_;
                }
            }
            std::vector<uint64_t>().swap(raw_bkt[fb]);
        }
        std::vector<std::vector<uint64_t>>().swap(raw_bkt);
        carina::trim_heap();
    }

    inline uint8_t probe_flat(uint64_t x) const noexcept {
        if (!flat_table_.empty()) [[likely]] {
            uint64_t idx = (x ^ (x >> 17) ^ (x >> 35)) & flat_mask_;
            while (true) {
                const uint64_t e = flat_table_[(size_t)idx];
                if (e == 0ULL) return 0u;
                if ((e >> 2) == x) return (uint8_t)(e & 3ULL);
                idx = (idx + 1ULL) & flat_mask_;
            }
        }
        if (fbuckets.empty()) return 0u;
        return (uint8_t)fbuckets[(size_t)(x & FAST_MASK)].parent(x >> FAST_BITS);
    }

    static inline uint64_t yak_hash64(uint64_t key, uint64_t mask) {
        key = (~key + (key << 21)) & mask;
        key = key ^ (key >> 24);
        key = ((key + (key << 3)) + (key << 8)) & mask;
        key = key ^ (key >> 14);
        key = ((key + (key << 2)) + (key << 4)) & mask;
        key = key ^ (key >> 28);
        key = (key + (key << 31)) & mask;
        return key;
    }

    static constexpr int kMaxYakLoadThreads = 64; // bounds concurrent per-bucket sort buffers (~42 MB/thread) on wide nodes

    static bool pread_exact(int fd, void* dst, size_t n, uint64_t off) noexcept {
        uint8_t* p = static_cast<uint8_t*>(dst);
        size_t got = 0;
        while (got < n) {
            const uint64_t cur = off + (uint64_t)got;
            if (cur < off || cur > (uint64_t)INT64_MAX) return false;
            const ssize_t r = ::pread(fd, p + got, n - got, static_cast<off_t>(cur));
            if (r < 0) {
                if (errno == EINTR) continue;
                return false;
            }
            if (r == 0) return false;
            got += (size_t)r;
        }
        return true;
    }

    static bool index_yak_buckets(
        int fd, uint64_t file_size, size_t n_bkt,
        std::vector<uint64_t>& offs, std::vector<uint32_t>& cnts
    ) {
        offs.resize(n_bkt);
        cnts.resize(n_bkt);
        uint64_t cur = 16ULL;
        for (size_t b = 0; b < n_bkt; ++b) {
            if (cur > file_size || file_size - cur < 8ULL) return false;
            uint32_t hdr[2];
            if (!pread_exact(fd, hdr, 8, cur)) return false;
            cur += 8ULL;
            const uint64_t bytes = (uint64_t)hdr[1] * 8ULL;
            if (bytes > file_size - cur) return false;
            offs[b] = cur;
            cnts[b] = hdr[1];
            cur += bytes;
        }
        return true;
    }

    static std::pair<int, int> bounds_from_hist(
        const uint64_t* hist_mass, const uint64_t* hist_cnt, size_t hist_max,
        uint64_t total_mass, uint64_t ge5_mass, int max_possible
    ) noexcept {
        int min_cnt = (total_mass > 0 && ge5_mass * 2 >= total_mass) ? 2 : 1;
        auto mass_median_from = [&](int start_c) -> int {
            uint64_t smass = 0;
            for (size_t c = (size_t)start_c; c < hist_max; ++c) smass += hist_mass[c];
            if (smass == 0) return start_c;
            uint64_t acc = 0;
            for (size_t c = (size_t)start_c; c < hist_max; ++c) {
                acc += hist_mass[c];
                if (acc * 2 >= smass) return (int)c;
            }
            return start_c;
        };
        int med_c = mass_median_from(min_cnt);
        // Locate the spectrum valley separating the low-count error tail from the parental peak
        // (handles Bloom-filtered YAK\2 files with hist_cnt[1] == 0 and clean synthetic spectra).
        if (min_cnt >= 2 && med_c >= 6 && hist_cnt[2] > 0) {
            const int c_base = (hist_cnt[1] > 0) ? 1 : 2;
            auto sm = [&](int c) -> double {
                int lo = std::max(c_base, c - 1);
                int hi = std::min<int>((int)hist_max - 2, c + 1);
                return ((double)hist_cnt[lo] + 2.0 * (double)hist_cnt[c] + (double)hist_cnt[hi]) * 0.25;
            };
            int valley = 2;
            bool found_valley = false;
            int max_scan = std::min<int>((int)hist_max - 4, std::max(4, med_c));
            for (int c = c_base + 1; c <= max_scan; ++c) {
                if (sm(c) <= sm(c - 1) && sm(c + 1) > sm(c) && sm(c + 2) > sm(c)) {
                    valley = c;
                    found_valley = true;
                    break;
                }
            }
            int search_start = found_valley ? (valley + 1) : std::max(3, med_c / 2);
            int best_mode = search_start;
            double best_h = -1.0;
            for (int c = search_start; c < (int)hist_max - 2; ++c) {
                double v = sm(c);
                if (v > best_h) { best_h = v; best_mode = c; }
            }
            int upper = std::max(2, best_mode / 2);
            if (best_mode >= 6 && best_h > 0.0) {
                int argmin_c = 2;
                uint64_t argmin_v = hist_cnt[2];
                for (int c = 2; c <= upper; ++c) {
                    if (hist_cnt[c] < argmin_v) {
                        argmin_v = hist_cnt[c];
                        argmin_c = c;
                    }
                    if (c >= 3 && hist_cnt[c] > argmin_v * 2 && hist_cnt[c + 1] > hist_cnt[c]) break;
                }
                if (argmin_c > 2 && (double)argmin_v < best_h * 0.5) {
                    min_cnt = argmin_c;
                    med_c = mass_median_from(min_cnt);
                }
            }
        }
        int max_cnt = (med_c >= 4) ? std::min(max_possible, std::max(16, 4 * med_c)) : max_possible;
        return {min_cnt, max_cnt};
    }

    // Derive sequencing-error valley floor and high-copy repeat ceiling from the full
    // multiplicity histogram of one YAK\2 file (distinct-count valley + occurrence-mass median).
    static std::pair<int, int> calibrate_yak_bounds(const std::string& path, size_t n_bkt, int cbits) {
        const uint64_t cmask = (1ULL << cbits) - 1ULL;
        const int max_possible = (int)std::min<uint64_t>(cmask, 0x7FFFFFFFULL);
        FILE* fp = std::fopen(path.c_str(), "rb");
        if (!fp) return {1, max_possible};
        if (std::fseek(fp, 16, SEEK_SET) != 0) { std::fclose(fp); return {1, max_possible}; }
        constexpr size_t HIST_MAX = 4096;
        std::vector<uint64_t> hist_mass(HIST_MAX, 0), hist_cnt(HIST_MAX, 0);
        uint64_t total_mass = 0, ge5_mass = 0;
        std::vector<uint64_t> buf;
        for (size_t b = 0; b < n_bkt; ++b) {
            uint32_t hdr[2];
            if (std::fread(hdr, 4, 2, fp) != 2) { std::fclose(fp); return {1, max_possible}; }
            buf.resize(hdr[1]);
            if (hdr[1] > 0 && std::fread(buf.data(), 8, hdr[1], fp) != hdr[1]) { std::fclose(fp); return {1, max_possible}; }
            for (uint64_t raw : buf) {
                uint64_t c = raw & cmask;
                if (c > 0) {
                    total_mass += c;
                    if (c >= 5) ge5_mass += c;
                    size_t bi = (size_t)std::min<uint64_t>(c, HIST_MAX - 1);
                    hist_mass[bi] += c;
                    hist_cnt[bi] += 1;
                }
            }
        }
        std::fclose(fp);
        return bounds_from_hist(hist_mass.data(), hist_cnt.data(), HIST_MAX, total_mass, ge5_mass, max_possible);
    }

    static bool validate_yak_headers(const std::string& hap1_yak_path, const std::string& hap2_yak_path) {
        const int fd1 = ::open(hap1_yak_path.c_str(), O_RDONLY);
        const int fd2 = ::open(hap2_yak_path.c_str(), O_RDONLY);
        auto close_fds = [&]() {
            if (fd1 >= 0) ::close(fd1);
            if (fd2 >= 0) ::close(fd2);
        };
        if (fd1 < 0 || fd2 < 0) {
            close_fds();
            std::cerr << "[ERROR] Cannot open Trio yak files: " << hap1_yak_path << " / " << hap2_yak_path << "\n";
            return false;
        }
        struct stat st1{}, st2{};
        if (::fstat(fd1, &st1) != 0 || ::fstat(fd2, &st2) != 0 ||
            !S_ISREG(st1.st_mode) || !S_ISREG(st2.st_mode) ||
            st1.st_size < 16 || st2.st_size < 16) {
            close_fds();
            std::cerr << "[ERROR] Invalid or truncated YAK\\2 binary files\n";
            return false;
        }
        uint8_t raw_hdr1[16], raw_hdr2[16];
        uint32_t h1[3], h2[3];
        if (!pread_exact(fd1, raw_hdr1, 16, 0) || !pread_exact(fd2, raw_hdr2, 16, 0) ||
            std::memcmp(raw_hdr1, "YAK\2", 4) != 0 || std::memcmp(raw_hdr2, "YAK\2", 4) != 0) {
            close_fds();
            std::cerr << "[ERROR] Invalid or mismatched YAK\\2 binary files\n";
            return false;
        }
        std::memcpy(h1, raw_hdr1 + 4, 12);
        std::memcpy(h2, raw_hdr2 + 4, 12);
        if (h1[0] != h2[0] || h1[1] != h2[1] || h1[2] != h2[2] ||
            h1[0] < 1 || h1[0] > 31 || h1[1] > 20 || h1[2] < 1 || h1[2] > 32) {
            close_fds();
            std::cerr << "[ERROR] Invalid or mismatched YAK\\2 binary files\n";
            return false;
        }
        close_fds();
        return true;
    }

    bool load_trio_yaks(const std::string& hap1_yak_path, const std::string& hap2_yak_path, int n_threads = 0) {
        active = false;
        const int fd1 = ::open(hap1_yak_path.c_str(), O_RDONLY);
        const int fd2 = ::open(hap2_yak_path.c_str(), O_RDONLY);
        auto close_fds = [&]() {
            if (fd1 >= 0) ::close(fd1);
            if (fd2 >= 0) ::close(fd2);
        };
        if (fd1 < 0 || fd2 < 0) {
            close_fds();
            std::cerr << "[ERROR] Cannot open Trio yak files: " << hap1_yak_path << " / " << hap2_yak_path << "\n";
            return false;
        }
        struct stat st1{}, st2{};
        if (::fstat(fd1, &st1) != 0 || ::fstat(fd2, &st2) != 0 ||
            !S_ISREG(st1.st_mode) || !S_ISREG(st2.st_mode) ||
            st1.st_size < 16 || st2.st_size < 16) {
            close_fds();
            std::cerr << "[ERROR] Invalid or truncated YAK\\2 binary files\n";
            return false;
        }
        const uint64_t sz1 = (uint64_t)st1.st_size;
        const uint64_t sz2 = (uint64_t)st2.st_size;

        uint8_t raw_hdr1[16], raw_hdr2[16];
        uint32_t h1[3], h2[3];
        if (!pread_exact(fd1, raw_hdr1, 16, 0) || !pread_exact(fd2, raw_hdr2, 16, 0) ||
            std::memcmp(raw_hdr1, "YAK\2", 4) != 0 || std::memcmp(raw_hdr2, "YAK\2", 4) != 0) {
            close_fds();
            std::cerr << "[ERROR] Invalid or mismatched YAK\\2 binary files\n";
            return false;
        }
        std::memcpy(h1, raw_hdr1 + 4, 12);
        std::memcpy(h2, raw_hdr2 + 4, 12);
        if (h1[0] != h2[0] || h1[1] != h2[1] || h1[2] != h2[2] ||
            h1[0] < 1 || h1[0] > 31 || h1[1] > 20 || h1[2] < 1 || h1[2] > 32) {
            close_fds();
            std::cerr << "[ERROR] Invalid or mismatched YAK\\2 binary files\n";
            return false;
        }
        k = (int)h1[0];
        const int pre = (int)h1[1];
        const int cbits = (int)h1[2];
        const uint64_t cmask = (1ULL << cbits) - 1ULL;
        const int max_possible = (int)std::min<uint64_t>(cmask, 0x7FFFFFFFULL);
        k_mask = (1ULL << (2 * k)) - 1ULL;
        const size_t n_bkt = (size_t)1ULL << pre;

        std::vector<uint64_t> off1, off2;
        std::vector<uint32_t> cnt1, cnt2;
        if (!index_yak_buckets(fd1, sz1, n_bkt, off1, cnt1) ||
            !index_yak_buckets(fd2, sz2, n_bkt, off2, cnt2)) {
            close_fds();
            std::cerr << "[ERROR] Truncated or corrupt YAK\\2 bucket table\n";
            return false;
        }

        if (k <= 0 || k > 31) { close_fds(); return false; }
        int workers = 1;
#ifdef _OPENMP
        workers = (n_threads > 0) ? n_threads : omp_get_max_threads();
#else
        (void)n_threads;
#endif
        workers = std::max(1, std::min(workers, kMaxYakLoadThreads));
        if ((size_t)workers > n_bkt) workers = (int)n_bkt;

        // Pass 1: Parallel full-spectrum histogram accumulation via pread (identical to calibrate_yak_bounds).
        constexpr size_t HIST_MAX = 4096;
        std::vector<uint64_t> hm1(HIST_MAX, 0), hc1(HIST_MAX, 0), hm2(HIST_MAX, 0), hc2(HIST_MAX, 0);
        uint64_t tm1 = 0, g51 = 0, tm2 = 0, g52 = 0;
        std::atomic<bool> io_ok{true};

        std::vector<std::vector<uint64_t>> th_hm1((size_t)workers, std::vector<uint64_t>(HIST_MAX, 0));
        std::vector<std::vector<uint64_t>> th_hc1((size_t)workers, std::vector<uint64_t>(HIST_MAX, 0));
        std::vector<std::vector<uint64_t>> th_hm2((size_t)workers, std::vector<uint64_t>(HIST_MAX, 0));
        std::vector<std::vector<uint64_t>> th_hc2((size_t)workers, std::vector<uint64_t>(HIST_MAX, 0));
        std::vector<uint64_t> th_tm1((size_t)workers, 0), th_g51((size_t)workers, 0);
        std::vector<uint64_t> th_tm2((size_t)workers, 0), th_g52((size_t)workers, 0);

        #pragma omp parallel num_threads(workers) if (workers > 1)
        {
            const int tid = omp_get_thread_num();
            std::vector<uint64_t> buf;
            auto accum = [&](int fd, uint64_t off, uint32_t cnt,
                             uint64_t* hm, uint64_t* hc, uint64_t& tm, uint64_t& g5) {
                if (cnt == 0) return;
                buf.resize(cnt);
                if (!pread_exact(fd, buf.data(), (size_t)cnt * 8ULL, off)) {
                    io_ok.store(false, std::memory_order_relaxed);
                    return;
                }
                for (uint64_t raw : buf) {
                    const uint64_t c = raw & cmask;
                    if (c > 0) {
                        tm += c;
                        if (c >= 5) g5 += c;
                        const size_t bi = (size_t)std::min<uint64_t>(c, HIST_MAX - 1);
                        hm[bi] += c;
                        hc[bi] += 1;
                    }
                }
            };
            #pragma omp for schedule(dynamic, 1)
            for (size_t b = 0; b < n_bkt; ++b) {
                if (!io_ok.load(std::memory_order_relaxed)) continue;
                accum(fd1, off1[b], cnt1[b], th_hm1[(size_t)tid].data(), th_hc1[(size_t)tid].data(),
                      th_tm1[(size_t)tid], th_g51[(size_t)tid]);
                if (!io_ok.load(std::memory_order_relaxed)) continue;
                accum(fd2, off2[b], cnt2[b], th_hm2[(size_t)tid].data(), th_hc2[(size_t)tid].data(),
                      th_tm2[(size_t)tid], th_g52[(size_t)tid]);
            }
        }
        if (!io_ok.load(std::memory_order_relaxed)) {
            close_fds();
            return false;
        }
        for (int t = 0; t < workers; ++t) {
            tm1 += th_tm1[(size_t)t]; g51 += th_g51[(size_t)t];
            tm2 += th_tm2[(size_t)t]; g52 += th_g52[(size_t)t];
            for (size_t c = 0; c < HIST_MAX; ++c) {
                hm1[c] += th_hm1[(size_t)t][c]; hc1[c] += th_hc1[(size_t)t][c];
                hm2[c] += th_hm2[(size_t)t][c]; hc2[c] += th_hc2[(size_t)t][c];
            }
        }
        const auto bounds1 = bounds_from_hist(hm1.data(), hc1.data(), HIST_MAX, tm1, g51, max_possible);
        const int min_cnt1 = bounds1.first, max_cnt1 = bounds1.second;
        const auto bounds2 = bounds_from_hist(hm2.data(), hc2.data(), HIST_MAX, tm2, g52, max_possible);
        const int min_cnt2 = bounds2.first, max_cnt2 = bounds2.second;

        // A source bucket b and its destination fb share their low bits.
        // Group by the shorter prefix: every destination belongs to exactly
        // one group for either relation between pre and FAST_BITS. Workers
        // reuse private staging and allocate each sorted result just once.
        const size_t groups = std::min(n_bkt, FAST_BKTS);
        std::vector<std::vector<uint64_t>> raw_bkt(FAST_BKTS);
        uint64_t n_h1 = 0, n_h2 = 0;

        auto process_bucket = [&](size_t b, std::vector<uint64_t>& v1, std::vector<uint64_t>& v2,
                                  std::vector<std::vector<uint64_t>>& rows,
                                  uint64_t& loc_h1, uint64_t& loc_h2) {
            v1.resize(cnt1[b]);
            v2.resize(cnt2[b]);
            if (cnt1[b] > 0 && !pread_exact(fd1, v1.data(), (size_t)cnt1[b] * 8ULL, off1[b])) {
                io_ok.store(false, std::memory_order_relaxed); return;
            }
            if (cnt2[b] > 0 && !pread_exact(fd2, v2.data(), (size_t)cnt2[b] * 8ULL, off2[b])) {
                io_ok.store(false, std::memory_order_relaxed); return;
            }
            auto sort_nonzero = [&](std::vector<uint64_t>& v) {
                size_t w = 0;
                for (uint64_t raw : v) {
                    if ((raw & cmask) > 0) v[w++] = raw;
                }
                v.resize(w);
                std::sort(v.begin(), v.end());
            };
            sort_nonzero(v1);
            sort_nonzero(v2);

            auto push_entry = [&](uint64_t h_hi, uint64_t hap_bit) {
                const uint64_t x = (h_hi << pre) | (uint64_t)b;
                const size_t fb = (size_t)(x & FAST_MASK);
                rows[fb / groups].push_back(((x >> FAST_BITS) << 1) | hap_bit);
            };
            size_t i = 0, j = 0;
            while (i < v1.size() && j < v2.size()) {
                const uint64_t k1 = v1[i] >> cbits;
                const uint64_t k2 = v2[j] >> cbits;
                if (k1 < k2) {
                    const int c1 = (int)(v1[i] & cmask);
                    if (c1 >= min_cnt1 && c1 <= max_cnt1) { push_entry(k1, 0ULL); ++loc_h1; }
                    ++i;
                } else if (k2 < k1) {
                    const int c2 = (int)(v2[j] & cmask);
                    if (c2 >= min_cnt2 && c2 <= max_cnt2) { push_entry(k2, 1ULL); ++loc_h2; }
                    ++j;
                } else {
                    ++i; ++j; // present in both parents (even c=1) -> not a unique hap-mer
                }
            }
            while (i < v1.size()) {
                const int c1 = (int)(v1[i] & cmask);
                if (c1 >= min_cnt1 && c1 <= max_cnt1) { push_entry(v1[i] >> cbits, 0ULL); ++loc_h1; }
                ++i;
            }
            while (j < v2.size()) {
                const int c2 = (int)(v2[j] & cmask);
                if (c2 >= min_cnt2 && c2 <= max_cnt2) { push_entry(v2[j] >> cbits, 1ULL); ++loc_h2; }
                ++j;
            }
        };

        #pragma omp parallel num_threads(workers) reduction(+:n_h1, n_h2) if (workers > 1)
        {
            std::vector<uint64_t> v1, v2;
            std::vector<std::vector<uint64_t>> rows(FAST_BKTS / groups);
            #pragma omp for schedule(dynamic, 1)
            for (size_t g = 0; g < groups; ++g) {
                if (!io_ok.load(std::memory_order_relaxed)) continue;
                for (auto& v : rows) v.clear();
                for (size_t b = g; b < n_bkt; b += groups) {
                    // Sort all nonzero entries before thresholding; even a
                    // single count in the other parent excludes that marker.
                    process_bucket(b, v1, v2, rows, n_h1, n_h2);
                    if (!io_ok.load(std::memory_order_relaxed)) break;
                }
                for (size_t i = 0; i < rows.size(); ++i) {
                    auto& v = rows[i];
                    raw_bkt[g + i * groups].swap(v);
                }
            }
        }
        close_fds();
        if (!io_ok.load(std::memory_order_relaxed)) {
            std::vector<std::vector<uint64_t>>().swap(raw_bkt);
            return false;
        }
        n_hap1_kmers = n_h1;
        n_hap2_kmers = n_h2;
        build_flat_from_raw(raw_bkt, workers);
        active = true;
        const size_t table_bytes = flat_table_.size() * sizeof(uint64_t);
        std::cerr << "[CARINA-TRIO] Loaded parental hap-mers (k=" << k
                  << " cnt=" << min_cnt1 << ".." << max_cnt1 << "/" << min_cnt2 << ".." << max_cnt2
                  << " threads=" << workers
                  << "): hap1=" << n_hap1_kmers << " hap2=" << n_hap2_kmers << " (~"
                  << (table_bytes / (1024 * 1024)) << " MiB)\n";
        return true;
    }

    // How often every k-mer of a set of sequences occurs, both strands together, by the hash that a yak file would hold.
    class WordCounts {
    public:
        static constexpr size_t kShards = 256; // by the last bits of the hash
        struct Word { uint64_t x; uint64_t n; };
        explicit WordCounts(int k) : k_(k), found_(kShards), counts_(kShards) {}

        // visit_all(add): calls add(sequence) for every one.
        template <class VisitAll>
        bool count(const VisitAll& visit_all, [[maybe_unused]] int n_threads) {
            std::vector<std::string> batch;
            size_t bases = 0;
            auto flush = [&] {
                #pragma omp parallel num_threads(n_threads)
                {
                    std::vector<std::vector<uint64_t>> mine(kShards);
                    #pragma omp for schedule(dynamic, 16) nowait
                    for (size_t i = 0; i < batch.size(); ++i) words(batch[i], k_, [&](uint64_t x) { mine[x % kShards].push_back(x); });
                    #pragma omp critical(carina_word_counts)
                    for (size_t s = 0; s < kShards; ++s) found_[s].insert(found_[s].end(), mine[s].begin(), mine[s].end());
                }
                #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
                for (size_t s = 0; s < kShards; ++s) if (found_[s].size() > counts_[s].size() / 2) settle(s); // each pass over the counts is paid for by new words
                batch.clear();
                bases = 0;
            };
            const bool ok = visit_all([&](std::string&& s) {
                bases += s.size();
                batch.push_back(std::move(s));
                if (bases >= (size_t{64} << 20)) flush();
            });
            flush();
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
            for (size_t s = 0; s < kShards; ++s) settle(s);
            return ok;
        }
        const std::vector<Word>& operator[](size_t shard) const { return counts_[shard]; }
        // Counts between which a word is neither an error nor a repeat, and the count of the typical word that is no error.
        std::array<int, 3> usual() const {
            constexpr size_t kMost = 4096;
            std::vector<uint64_t> mass(kMost, 0), distinct(kMost, 0);
            uint64_t all = 0, often = 0, again = 0;
            for (const auto& v : counts_) for (const Word& w : v) {
                const size_t c = (size_t)std::min<uint64_t>(w.n, kMost - 1);
                mass[c] += w.n;
                ++distinct[c];
                all += w.n;
                if (w.n >= 5) often += w.n;
                if (w.n >= 2) again += w.n;
            }
            int typical = 0;
            for (uint64_t c = 2, sum = 0; c < kMost && 2 * sum < again; ++c) { sum += mass[c]; typical = (int)c; }
            const auto [least, most] = bounds_from_hist(mass.data(), distinct.data(), kMost, all, often, INT32_MAX);
            return {least, most, typical};
        }

        // Every word of `k` bases of a sequence.
        template <class Visit>
        static void words(const std::string& s, int k, const Visit& visit) {
            const uint64_t mask = (1ULL << (2 * k)) - 1ULL;
            uint64_t forward = 0, back = 0;
            int run = 0;
            for (const char ch : s) {
                const char* const at = ch ? std::strchr("AaCcGgTt", ch) : nullptr;
                if (!at) { run = 0; continue; }
                const uint64_t c = carina::base2code(ch);
                forward = ((forward << 2) | c) & mask;
                back = (back >> 2) | ((3ULL - c) << (2 * (k - 1)));
                if (++run >= k) visit(yak_hash64(std::min(forward, back), mask));
            }
        }

    private:
        int k_;
        std::vector<std::vector<uint64_t>> found_;
        std::vector<std::vector<Word>> counts_;

        void settle(size_t s) {
            auto& f = found_[s];
            if (f.empty()) return;
            std::sort(f.begin(), f.end());
            std::vector<Word> sum;
            const auto& old = counts_[s];
            size_t i = 0;
            for (size_t a = 0, b = 0; a < f.size(); a = b) {
                for (b = a; b < f.size() && f[b] == f[a]; ++b) {}
                while (i < old.size() && old[i].x < f[a]) sum.push_back(old[i++]);
                sum.push_back({f[a], (uint64_t)(b - a) + (i < old.size() && old[i].x == f[a] ? old[i++].n : 0ULL)});
            }
            sum.insert(sum.end(), old.begin() + (ptrdiff_t)i, old.end());
            counts_[s].swap(sum);
            std::vector<uint64_t>().swap(f);
        }
    };

    // The same markers from the reads of both parents (`paternal`, `maternal`: files). Where one of them is not given, what the child has
    // as often as its genome and the other parent never is from the missing one; and what that parent has, too, but the child on one of
    // its two haplotypes only, is on the other: as far as that shows in how often it is read, with an error in 20.
    bool learn_from_reads(const std::string& paternal, const std::string& maternal, const PackedReadStore& child, int n_threads) {
        active = false;
        seen_in = {};
        k = 31;
        k_mask = (1ULL << (2 * k)) - 1ULL;
        std::array<WordCounts, 2> of{WordCounts(k), WordCounts(k)};
        std::array<std::array<int, 3>, 2> usual{};
        const std::array<std::string, 2> paths{paternal, maternal};
        const char* const role[2] = {"paternal", "maternal"};
        for (size_t h = 0; h < 2; ++h) {
            size_t reads = 0;
            const bool ok = paths[h].empty()
                ? of[h].count([&](const auto& add) { std::string s; for (uint32_t r = 0; r < child.size(); ++r) { child.decode_seq(r, s); add(std::string(s)); } return true; }, n_threads)
                : of[h].count([&](const auto& add) { return visit_reads(paths[h], [&](std::string&& s, std::string&&) { ++reads; add(std::move(s)); return true; }); }, n_threads);
            if (!ok || (!paths[h].empty() && reads == 0)) {
                std::cerr << "[ERROR] Cannot read, or no reads in, the " << role[h] << " file " << paths[h] << "\n";
                return false;
            }
            usual[h] = of[h].usual();
            if (!paths[h].empty()) for (const auto& w : of[h][0]) if (w.n >= (uint64_t)usual[h][0]) seen_in[h].push_back(w.x);
            // Every place of either haplotype of a parent has to be covered, or what is missing in its reads says nothing.
            if (!paths[h].empty() && usual[h][2] < 12) {
                std::cerr << "[ERROR] Too few " << role[h] << " reads: a typical 31-mer is seen " << usual[h][2] << " times in " << paths[h] << "; at least 12 are needed.\n";
                return false;
            }
        }
        // Every word that one of the two has, the other, or both.
        auto compare = [&](const auto& only, const auto& shared) {
            for (size_t s = 0; s < WordCounts::kShards; ++s) {
                const auto &a = of[0][s], &b = of[1][s];
                size_t i = 0, j = 0;
                while (i < a.size() || j < b.size()) {
                    if (j == b.size() || (i < a.size() && a[i].x < b[j].x)) only(a[i++], 0);
                    else if (i == a.size() || b[j].x < a[i].x) only(b[j++], 1);
                    else shared(a[i++], b[j++]);
                }
            }
        };
        auto usual_in = [&](uint64_t n, size_t h) { return n >= (uint64_t)usual[h][0] && n <= (uint64_t)usual[h][1]; };
        const bool both = !paternal.empty() && !maternal.empty();
        const size_t missing = paternal.empty() ? 0 : 1; // whose place the child has taken
        uint64_t once = 0;                               // the child has a word on one haplotype if it is read no more than so often
        if (!both) {
            std::vector<uint64_t> read(4097, 0);
            uint64_t ours = 0, all = 0;
            compare([&](const auto& w, size_t h) { if (h == missing && usual_in(w.n, h)) { ++read[std::min<uint64_t>(w.n, 4096)]; ++ours; ++all; } },
                    [&](const auto& a, const auto& b) { all += usual_in((missing == 0 ? a : b).n, missing); });
            uint64_t depth = 0;
            for (uint64_t sum = 0; depth < 4096 && 2 * sum < ours; ++depth) sum += read[depth + 1];
            // Of a word read n times: how many of one haplotype, and how many of both, are read so? Poisson, with depth d and with 2 d.
            const double most = ((double)depth + std::log((double)(ours + 1) / (19.0 * (double)(std::max(all, 2 * ours) - 2 * ours + 1)))) / std::log(2.0);
            once = most > 0.0 ? (uint64_t)most : 0;
        }
        std::vector<std::vector<uint64_t>> raw_bkt(FAST_BKTS);
        std::array<uint64_t, 2> found{};
        auto mark = [&](uint64_t x, size_t h) {
            raw_bkt[(size_t)(x & FAST_MASK)].push_back(((x >> FAST_BITS) << 1) | h);
            ++found[h];
        };
        compare([&](const auto& w, size_t h) { if ((both || h == missing) && usual_in(w.n, h)) mark(w.x, h); },
                [&](const auto& a, const auto& b) { if (!both && usual_in(a.n, 0) && usual_in(b.n, 1) && (missing == 0 ? a : b).n <= once) mark(a.x, 1 - missing); });
        build_flat_from_raw(raw_bkt, n_threads);
        n_hap1_kmers = found[0];
        n_hap2_kmers = found[1];
        active = true;
        std::cerr << "[CARINA-TRIO] Learned parental hap-mers (k=" << k << " cnt=" << usual[0][0] << ".." << usual[0][1] << "/" << usual[1][0] << ".." << usual[1][1]
                  << "): hap1=" << n_hap1_kmers << " hap2=" << n_hap2_kmers << "\n";
        return true;
    }

    // The words of either parent whose reads were given that are no errors, whether the other parent has them or not:
    // those of the first shard, sorted.
    std::array<std::vector<uint64_t>, 2> seen_in;
    // Can the child have a haplotype from this parent (0: the father)? Then at least half of what its reads show, errors
    // aside, is in the parent, however alike the parents are; of a stranger or a mixed-up sample next to nothing is. The
    // line is drawn half-way. What the child shows twice is taken for no error.
    bool may_be_parent(size_t h, const PackedReadStore& child, int n_threads) const {
        std::vector<uint64_t> shown = sampled_words(child, k, n_threads);
        std::sort(shown.begin(), shown.end());
        uint64_t all = 0, found = 0;
        for (size_t i = 0, j = 0; i < shown.size(); i = j) {
            while (j < shown.size() && shown[j] == shown[i]) ++j;
            if (j - i < 2) continue;
            all += j - i;
            if (std::binary_search(seen_in[h].begin(), seen_in[h].end(), shown[i])) found += j - i;
        }
        return all > 0 && 4 * found >= all;
    }

    // One in WordCounts::kShards of the words of a sequence, by their hash.
    template <class Visit>
    static void sample_words(const std::string& s, int k, const Visit& visit) {
        WordCounts::words(s, k, [&](uint64_t x) { if (x % WordCounts::kShards == 0) visit(x); });
    }
    static std::vector<uint64_t> sampled_words(const PackedReadStore& reads, int k, [[maybe_unused]] int n_threads) {
        std::vector<uint64_t> all;
        #pragma omp parallel num_threads(n_threads)
        {
            std::vector<uint64_t> mine;
            std::string s;
            #pragma omp for schedule(dynamic, 128) nowait
            for (uint32_t r = 0; r < (uint32_t)reads.size(); ++r) {
                reads.decode_seq(r, s);
                sample_words(s, k, [&](uint64_t x) { mine.push_back(x); });
            }
            #pragma omp critical(carina_sampled_words)
            all.insert(all.end(), mine.begin(), mine.end());
        }
        return all;
    }

    // Strided lookup (default stride 4 samples 7-8 distinct k-mers across each variant position)
    std::pair<int, int> count_seq(const std::string& seq, int step = 4) const {
        if (!active || (flat_table_.empty() && fbuckets.empty()) || (int)seq.size() < k) return {0, 0};
        const int shift = (k - 1) * 2;
        const size_t stride = (size_t)std::max(1, step);
        constexpr size_t kRing = 32;
        uint64_t ring[kRing];
        size_t q_len = 0, q_head = 0;
        int c1 = 0, c2 = 0;
        auto drain_one = [&]() noexcept {
            const uint8_t hit = probe_flat(ring[q_head]);
            q_head = (q_head + 1) & (kRing - 1);
            --q_len;
            if (hit == 1u) ++c1;
            else if (hit == 2u) ++c2;
        };
        uint64_t xf = 0, xr = 0;
        int l = 0;
        const size_t n = seq.size();
        const char* s = seq.data();
        for (size_t i = 0; i < n; ++i) {
            int c = -1;
            switch (s[i]) {
                case 'A': case 'a': c = 0; break;
                case 'C': case 'c': c = 1; break;
                case 'G': case 'g': c = 2; break;
                case 'T': case 't': c = 3; break;
                default: c = -1; break;
            }
            if (c >= 0) {
                xf = ((xf << 2) | (uint64_t)c) & k_mask;
                xr = (xr >> 2) | ((uint64_t)(3 - c) << shift);
                if (++l >= k && (stride == 1 || (i % stride) == 0)) {
                    const uint64_t x = yak_hash64((xf < xr) ? xf : xr, k_mask);
#if defined(__GNUC__) || defined(__clang__)
                    if (!flat_table_.empty()) {
                        const uint64_t idx = (x ^ (x >> 17) ^ (x >> 35)) & flat_mask_;
                        __builtin_prefetch(&flat_table_[(size_t)idx], 0, 1);
                    }
#endif
                    if (q_len == kRing) drain_one();
                    ring[(q_head + q_len) & (kRing - 1)] = x;
                    ++q_len;
                }
            } else {
                l = 0; xf = 0; xr = 0;
            }
        }
        while (q_len > 0) drain_one();
        return {c1, c2};
    }

    static inline uint8_t label_from_counts(int c1, int c2) {
        if (c1 >= 2 && c1 >= 3 * c2 + 1) return 1;
        if (c2 >= 2 && c2 >= 3 * c1 + 1) return 2;
        return 0;
    }

    uint8_t classify_seq(const std::string& seq) const {
        auto [c1, c2] = count_seq(seq, 4);
        return label_from_counts(c1, c2);
    }

    // Single-pass dual classification returning (all_kmer_label, rle_safe_label), where rle_safe_label
    // omits k-mers spanning a homopolymer run of length >= max_hp (default 11, matching the polishing
    // long-run boundary) so 1-bp shifts in long homopolymers collapsed by RLE-space EC do not produce
    // spurious one-sided parental hard-rejections during overlap discovery.
    struct DualCounts { int a1 = 0, a2 = 0, r1 = 0, r2 = 0, rc1 = 0, rc2 = 0; };
    DualCounts count_seq_dual(const std::string& seq, int max_hp = 11, int step = 4) const {
        if (!active || (flat_table_.empty() && fbuckets.empty()) || (int)seq.size() < k) return {};
        const int shift = (k - 1) * 2;
        const size_t stride = (size_t)std::max(1, step);
        constexpr size_t kRing = 32;
        struct Pending { uint64_t x; size_t pos; uint8_t hp_safe; };
        Pending ring[kRing];
        size_t q_len = 0, q_head = 0;
        int a1 = 0, a2 = 0, r1 = 0, r2 = 0, rc1 = 0, rc2 = 0;
        size_t last_r1_pos = SIZE_MAX, last_r2_pos = SIZE_MAX;
        auto drain_one = [&]() noexcept {
            const Pending p = ring[q_head];
            q_head = (q_head + 1) & (kRing - 1);
            --q_len;
            const uint8_t hit = probe_flat(p.x);
            if (hit == 0u) return;
            const bool is_h2 = (hit == 2u);
            if (is_h2) ++a2; else ++a1;
            if (p.hp_safe) {
                if (is_h2) {
                    ++r2;
                    if (last_r2_pos == SIZE_MAX || p.pos - last_r2_pos >= (size_t)k) ++rc2;
                    last_r2_pos = p.pos;
                } else {
                    ++r1;
                    if (last_r1_pos == SIZE_MAX || p.pos - last_r1_pos >= (size_t)k) ++rc1;
                    last_r1_pos = p.pos;
                }
            }
        };
        uint64_t xf = 0, xr = 0;
        int l = 0, prev_c = -1, cur_run = 0;
        size_t last_hp_end = SIZE_MAX;
        const size_t n = seq.size();
        const char* s = seq.data();
        for (size_t i = 0; i < n; ++i) {
            int c = -1;
            switch (s[i]) {
                case 'A': case 'a': c = 0; break;
                case 'C': case 'c': c = 1; break;
                case 'G': case 'g': c = 2; break;
                case 'T': case 't': c = 3; break;
                default: c = -1; break;
            }
            if (c >= 0) {
                if (c == prev_c) ++cur_run; else { prev_c = c; cur_run = 1; }
                if (max_hp > 0 && cur_run >= max_hp) last_hp_end = i;
                xf = ((xf << 2) | (uint64_t)c) & k_mask;
                xr = (xr >> 2) | ((uint64_t)(3 - c) << shift);
                if (++l >= k && (stride == 1 || (i % stride) == 0)) {
                    const uint64_t x = yak_hash64((xf < xr) ? xf : xr, k_mask);
#if defined(__GNUC__) || defined(__clang__)
                    if (!flat_table_.empty()) {
                        const uint64_t idx = (x ^ (x >> 17) ^ (x >> 35)) & flat_mask_;
                        __builtin_prefetch(&flat_table_[(size_t)idx], 0, 1);
                    }
#endif
                    const bool hp_safe = !(max_hp > 0 && last_hp_end != SIZE_MAX && i - (size_t)(k - 1) <= last_hp_end - (size_t)(max_hp - 1));
                    if (q_len == kRing) drain_one();
                    ring[(q_head + q_len) & (kRing - 1)] = {x, i, (uint8_t)(hp_safe ? 1u : 0u)};
                    ++q_len;
                }
            } else {
                l = 0; xf = 0; xr = 0; prev_c = -1; cur_run = 0; last_hp_end = SIZE_MAX;
            }
        }
        while (q_len > 0) drain_one();
        return {a1, a2, r1, r2, rc1, rc2};
    }
    std::pair<uint8_t, uint8_t> classify_seq_dual(const std::string& seq, int max_hp = 11, int step = 4) const {
        DualCounts dc = count_seq_dual(seq, max_hp, step);
        return {label_from_counts(dc.a1, dc.a2), label_from_counts(dc.r1, dc.r2)};
    }
};

} // namespace carina_ext

