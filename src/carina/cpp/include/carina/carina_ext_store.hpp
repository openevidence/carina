#pragma once

#include "carina/common.hpp"
#include "carina/em_regime.hpp"
#include "carina/packed_runs.hpp"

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
    uint8_t flags = 0;      // bit 0: flipped_canon, bit 1: is_chimeric, bit 2: is_contained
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
                           bool flipped_canon, const carina::Hash128& h, uint8_t trio_hap = 0) {
        if (nbytes > 0) {
            if (std::fwrite(packed_bytes, 1, nbytes, wfp_) != nbytes) {
                throw std::runtime_error("PackedReadStore: disk write failed on " + backing_path_);
            }
        }
        ReadMeta rm;
        rm.byte_off = cur_byte_off_;
        rm.len = len;
        rm.rle_len = rle_len;
        rm.mean_q = mean_q;
        rm.regime = regime;
        rm.flags = flipped_canon ? 1u : 0u;
        rm.trio_hap = trio_hap;
        rm.h = h;
        uint32_t idx = (uint32_t)meta.size();
        meta.push_back(rm);
        cur_byte_off_ += nbytes;
        total_raw_bases += len;
        total_rle_bases += rle_len;
        return idx;
    }

    uint32_t append_seq(const std::string& seq, float mean_q, uint8_t regime,
                        bool flipped_canon, const carina::Hash128& h, uint8_t trio_hap = 0) {
        uint32_t rle_len = pack_dna_2bit(seq, pack_tmp_);
        return append_packed(pack_tmp_.data(), pack_tmp_.size(),
                             (uint32_t)seq.size(), rle_len, mean_q, regime, flipped_canon, h, trio_hap);
    }

    bool finalize_and_mmap(bool sort_canonical = true) {
        if (wfp_) {
            bool ok_fl = (std::fflush(wfp_) == 0);
            bool ok_cl = (std::fclose(wfp_) == 0);
            wfp_ = nullptr;
            if (!ok_fl || !ok_cl) return false;
        }
        wbuf_.clear(); wbuf_.shrink_to_fit();
        pack_tmp_.clear(); pack_tmp_.shrink_to_fit();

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
        mmap_ptr_ = (const uint8_t*)::mmap(nullptr, mmap_size_, PROT_READ, MAP_PRIVATE, fd_, 0);
        if (mmap_ptr_ == MAP_FAILED) { mmap_ptr_ = nullptr; ::close(fd_); fd_ = -1; return false; }
        ::madvise((void*)mmap_ptr_, mmap_size_, MADV_RANDOM);
        return true;
    }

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

    void decode_seq(uint32_t rid, std::string& out) const {
        const auto& rm = meta[rid];
        uint32_t len = rm.len;
        out.resize(len);
        if (len == 0) return;
        const uint8_t* p = mmap_ptr_ + rm.byte_off;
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
        const uint8_t* p = mmap_ptr_ + rm.byte_off;
        static constexpr char CLUT[4] = {'T', 'G', 'C', 'A'};
        char* dst = out.data();
        for (uint32_t i = 0; i < len; ++i) {
            uint32_t src = len - 1 - i;
            dst[i] = CLUT[(p[src >> 2] >> ((src & 3u) << 1)) & 3u];
        }
    }

    void decode_rle(uint32_t rid, carina::RLESeq& out) const {
        const auto& rm = meta[rid];
        packed_runs::decode<false>(rm.len ? mmap_ptr_ + rm.byte_off : nullptr, rm.len, rm.rle_len, out);
    }

    void decode_rle_rc(uint32_t rid, carina::RLESeq& out) const {
        const auto& rm = meta[rid];
        packed_runs::decode<true>(rm.len ? mmap_ptr_ + rm.byte_off : nullptr, rm.len, rm.rle_len, out);
    }

    // This mapping is read-only. Advise only strictly interior full pages so
    // boundary pages shared with concurrent neighbour chunks stay resident.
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

    void release_page_cache() const {
        if (mmap_ptr_ && mmap_size_ > 0) {
            ::madvise((void*)mmap_ptr_, mmap_size_, MADV_DONTNEED);
        }
    }

    bool is_flipped(uint32_t rid) const { return (meta[rid].flags & 1u) != 0; }
    bool is_chimeric(uint32_t rid) const { return (meta[rid].flags & 2u) != 0; }
    bool is_contained(uint32_t rid) const { return (meta[rid].flags & 4u) != 0; }

private:
    std::string backing_path_;
    bool owns_file_ = true;
    FILE* wfp_ = nullptr;
    std::vector<char> wbuf_;
    std::vector<uint8_t> pack_tmp_;
    uint64_t cur_byte_off_ = 0;
    int fd_ = -1;
    const uint8_t* mmap_ptr_ = nullptr;
    size_t mmap_size_ = 0;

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
// Parallel Batch Streaming FASTQ/FASTA(.gz) Loader
// =============================================================================
static inline bool stream_load_packed_reads(
    const std::vector<std::string>& paths,
    const std::string& backing_2bit_path,
    PackedReadStore& store,
    carina::RegimeMixture& mix_out,
    int n_threads = 16
) {
    (void)n_threads;
    if (!store.open_for_write(backing_2bit_path, true)) {
        std::cerr << "[ERROR] Cannot open 2-bit store backing file: " << backing_2bit_path << "\n";
        return false;
    }

    // Split input reads on maximal contiguous non-ACGT ('N'/IUPAC) runs BEFORE canonicalization
    // (100% RC-invariant) and keep only unambiguous segments >= kMinSegBp (matching GEOM_SPAN_BP).
    // Quality strings are discarded so the external-memory engine is strictly quality-invariant.
    constexpr size_t kMinSegBp = 605;
    struct PackedRecOut {
        std::vector<uint8_t> packed;
        uint32_t len = 0;
        uint32_t rle_len = 0;
        bool flipped = false;
        carina::Hash128 h;
    };
    const size_t BATCH_SZ = 8192;
    std::vector<std::string> batch_in;
    batch_in.reserve(BATCH_SZ);
    std::vector<std::vector<PackedRecOut>> batch_out;

    auto flush_batch = [&]() {
        if (batch_in.empty()) return;
        const size_t B = batch_in.size();
        batch_out.resize(B);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 64)
        for (size_t i = 0; i < B; ++i) {
            auto& dst = batch_out[i];
            dst.clear();
            const std::string& raw = batch_in[i];
            const size_t L = raw.size();
            size_t pos = 0;
            while (pos < L) {
                while (pos < L) {
                    const char c = raw[pos];
                    if (c == 'A' || c == 'a' || c == 'C' || c == 'c' ||
                        c == 'G' || c == 'g' || c == 'T' || c == 't') break;
                    ++pos;
                }
                const size_t sb = pos;
                while (pos < L) {
                    const char c = raw[pos];
                    if (!(c == 'A' || c == 'a' || c == 'C' || c == 'c' ||
                          c == 'G' || c == 'g' || c == 'T' || c == 't')) break;
                    ++pos;
                }
                if (pos - sb < kMinSegBp) continue;
                std::string s = carina::normalize_seq_keep_n(raw.substr(sb, pos - sb));
                std::string rc = carina::revcomp_keep_n(s);
                bool flipped = false;
                if (rc < s) { s.swap(rc); flipped = true; }
                PackedRecOut pr;
                pr.len = (uint32_t)s.size();
                pr.flipped = flipped;
                pr.h = fast_hash_seq128(s);
                pr.rle_len = pack_dna_2bit(s, pr.packed);
                dst.push_back(std::move(pr));
            }
        }
        for (size_t i = 0; i < B; ++i) {
            for (const auto& pr : batch_out[i]) {
                store.append_packed(pr.packed.data(), pr.packed.size(),
                                    pr.len, pr.rle_len, 0.0f, 0, pr.flipped, pr.h, 0);
            }
            batch_out[i].clear();
        }
        batch_in.clear();
    };

    std::vector<char> buf(65536);
    std::string line, seq, qual;

    for (const auto& path : paths) {
        if (path.empty()) continue;
        gzFile gz = gzopen(path.c_str(), "rb");
        if (!gz) {
            std::cerr << "[ERROR] Cannot open input read file: " << path << "\n";
            return false;
        }
        gzbuffer(gz, 4 << 20);
        seq.clear();
        bool trunc_rec = false;
        while (carina::gz_readline(gz, line, buf)) {
            if (line.empty()) continue;
            if (line[0] == '@') {
                do {
                    if (line.empty()) continue;
                    if (line[0] != '@' || !carina::gz_read_fastq_body(gz, seq, qual, buf)) {
                        trunc_rec = true;
                        break;
                    }
                    if (!seq.empty()) {
                        qual.clear();
                        batch_in.push_back(std::move(seq));
                        if (batch_in.size() >= BATCH_SZ) flush_batch();
                    }
                } while (carina::gz_readline(gz, line, buf));
                break;
            } else if (line[0] == '>') {
                while (carina::gz_readline(gz, line, buf)) {
                    if (line.empty()) continue;
                    if (line[0] == '>') {
                        if (!seq.empty()) {
                            batch_in.push_back(std::move(seq));
                            seq.clear();
                            if (batch_in.size() >= BATCH_SZ) flush_batch();
                        }
                    } else if (line[0] == '@') {
                        trunc_rec = true; // FASTQ record inside FASTA
                        break;
                    } else {
                        seq += line;
                    }
                }
                if (!trunc_rec && !seq.empty()) {
                    batch_in.push_back(std::move(seq));
                    seq.clear();
                }
                break;
            } else {
                trunc_rec = true;
                break;
            }
        }
        if (!trunc_rec) flush_batch();
        int gz_err = Z_OK;
        gzerror(gz, &gz_err);
        bool eof_ok = (gzeof(gz) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END);
        int close_rc = gzclose(gz);
        if (trunc_rec || !eof_ok || close_rc != Z_OK) {
            std::cerr << "[ERROR] Corrupt or truncated input: " << path << "\n";
            return false;
        }
    }

    if (!store.finalize_and_mmap(true)) {
        std::cerr << "[ERROR] Failed to finalize & mmap PackedReadStore\n";
        return false;
    }

    mix_out = carina::RegimeMixture{};
    const size_t N = store.size();
    if (N == 0) return true;

    // Stream ALL N reads through fixed 128 MiB 2-hash atomic 21-mer solidity bitsets with exact f_bg debiasing,
    // then fit on a deterministic count+bp stratified sample and assign ALL N reads in full 2D (log10(L), f_solid)!
    uint64_t tot_bp = 0;
    for (size_t i = 0; i < N; ++i) tot_bp += (uint64_t)store.meta[i].len;
    const uint32_t fmh_shift = carina::em_detail::choose_fmh_shift(tot_bp);
    const uint64_t fmh_mask = (1ULL << fmh_shift) - 1ULL;
    const size_t nw = 1ULL << (carina::em_detail::FMH_TABLE_BITS - 6);
    std::vector<uint64_t> seen1a(nw, 0ULL), seen2a(nw, 0ULL), seen1b(nw, 0ULL), seen2b(nw, 0ULL);
    #pragma omp parallel num_threads(n_threads)
    {
        std::string seq_buf;
        #pragma omp for schedule(dynamic, 256)
        for (size_t i = 0; i < N; ++i) {
            store.decode_seq((uint32_t)i, seq_buf);
            carina::em_detail::accumulate_seen_seq(seq_buf, fmh_shift, fmh_mask, seen1a, seen2a, seen1b, seen2b);
        }
    }
    const double f_bg = carina::em_detail::compute_seen1_bg_rate(seen1a, seen1b);
    seen1a.clear(); seen1a.shrink_to_fit();
    seen1b.clear(); seen1b.shrink_to_fit();

    const size_t max_samp = 50000;
    std::vector<size_t> samp_ids;
    std::vector<double> s_w;
    if (N <= max_samp) {
        samp_ids.resize(N);
        std::iota(samp_ids.begin(), samp_ids.end(), 0);
        s_w.assign(N, 1.0);
    } else {
        // Order-invariant count + cumulative-bp stratification with canonical hash tie-break & exact Voronoi weights
        std::vector<size_t> lidx(N);
        std::iota(lidx.begin(), lidx.end(), 0);
        std::sort(lidx.begin(), lidx.end(), [&](size_t a, size_t b) {
            if (store.meta[a].len != store.meta[b].len) return store.meta[a].len < store.meta[b].len;
            if (store.meta[a].h.h1 != store.meta[b].h.h1) return store.meta[a].h.h1 < store.meta[b].h.h1;
            if (store.meta[a].h.h2 != store.meta[b].h.h2) return store.meta[a].h.h2 < store.meta[b].h.h2;
            return a < b;
        });
        const size_t half = max_samp / 2;
        std::vector<size_t> sel;
        sel.reserve(max_samp + 4);
        sel.push_back(0);
        sel.push_back(N - 1);
        for (size_t s = 0; s < half; ++s) sel.push_back((s * N) / half);
        std::vector<uint64_t> cbp(N + 1, 0ULL);
        for (size_t i = 0; i < N; ++i) cbp[i + 1] = cbp[i] + (uint64_t)std::max<uint32_t>(1u, store.meta[lidx[i]].len);
        uint64_t tot_c = cbp[N];
        for (size_t s = 0; s < half; ++s) {
            uint64_t target = (uint64_t)(((unsigned __int128)s * (unsigned __int128)tot_c) / (unsigned __int128)half);
            auto it = std::upper_bound(cbp.begin() + 1, cbp.end(), target);
            size_t pos = (size_t)std::clamp<ptrdiff_t>((ptrdiff_t)(it - cbp.begin()) - 1, 0, (ptrdiff_t)N - 1);
            sel.push_back(pos);
        }
        std::sort(sel.begin(), sel.end());
        sel.erase(std::unique(sel.begin(), sel.end()), sel.end());
        samp_ids.resize(sel.size());
        s_w.resize(sel.size(), 1.0);
        for (size_t k = 0; k < sel.size(); ++k) {
            samp_ids[k] = lidx[sel[k]];
            double lo = (k == 0) ? 0.0 : 0.5 * ((double)sel[k - 1] + (double)sel[k]);
            double hi = (k + 1 == sel.size()) ? (double)N : 0.5 * ((double)sel[k] + (double)sel[k + 1]);
            s_w[k] = std::max(1.0, hi - lo);
        }
    }
    const size_t Ns = samp_ids.size();
    std::vector<size_t> s_lens(Ns);
    std::vector<double> s_x0(Ns), s_x1(Ns);
    std::vector<uint8_t> s_h1(Ns, 0);
    #pragma omp parallel num_threads(n_threads)
    {
        std::string seq_buf;
        #pragma omp for schedule(dynamic, 256)
        for (size_t k = 0; k < Ns; ++k) {
            size_t i = samp_ids[k];
            store.decode_seq((uint32_t)i, seq_buf);
            s_lens[k] = seq_buf.size();
            s_x0[k] = std::log10(std::max(10.0, (double)s_lens[k]));
            auto [n_samp, n_sol] = carina::em_detail::score_solid_seq(seq_buf, fmh_shift, fmh_mask, seen2a, seen2b);
            s_h1[k] = (n_samp > 0) ? 1 : 0;
            s_x1[k] = carina::em_detail::debias_fsolid(n_samp, n_sol, f_bg);
        }
    }
    std::vector<int> samp_reg;
    mix_out = carina::em_detail::fit_2d_gmm_bic_from_features(s_lens, s_x0, s_x1, s_h1, samp_reg, &s_w, n_threads);
    if (mix_out.M <= 1) {
        for (size_t i = 0; i < N; ++i) store.meta[i].regime = 0;
        if (!mix_out.regimes.empty()) mix_out.regimes[0].count = (int)std::min<size_t>(N, 2000000000ULL);
    } else {
        std::vector<int64_t> rcnt(mix_out.M, 0);
        #pragma omp parallel num_threads(n_threads)
        {
            std::string seq_buf;
            std::vector<int64_t> lcnt(mix_out.M, 0);
            #pragma omp for schedule(dynamic, 256)
            for (size_t i = 0; i < N; ++i) {
                store.decode_seq((uint32_t)i, seq_buf);
                double ll = std::log10(std::max(10.0, (double)seq_buf.size()));
                auto [n_samp, n_sol] = carina::em_detail::score_solid_seq(seq_buf, fmh_shift, fmh_mask, seen2a, seen2b);
                bool h1 = (n_samp > 0);
                double fs = h1 ? carina::em_detail::debias_fsolid(n_samp, n_sol, f_bg) : 0.0;
                int best_m = 0;
                double best_s = -1e300;
                for (int m = 0; m < mix_out.M; ++m) {
                    const auto& rp = mix_out.regimes[m];
                    double v0 = std::max(0.01, rp.std_log_len * rp.std_log_len);
                    double d0 = ll - rp.mean_log_len;
                    double sc = std::log(std::max(1e-12, rp.pi)) - 0.5 * (std::log(2.0 * M_PI * v0) + d0 * d0 / v0);
                    if (h1) {
                        double v1 = std::max(0.0025, rp.std_fsolid * rp.std_fsolid);
                        double d1 = fs - rp.mean_fsolid;
                        sc -= 0.5 * (std::log(2.0 * M_PI * v1) + d1 * d1 / v1);
                    }
                    if (sc > best_s) { best_s = sc; best_m = m; }
                }
                store.meta[i].regime = (uint8_t)best_m;
                lcnt[best_m]++;
            }
            #pragma omp critical
            for (int m = 0; m < mix_out.M; ++m) rcnt[m] += lcnt[m];
        }
        std::vector<uint64_t> rbp((size_t)mix_out.M, 0ULL);
        for (size_t i = 0; i < N; ++i) {
            uint8_t rg = store.meta[i].regime;
            if (rg < (uint8_t)mix_out.M) rbp[rg] += (uint64_t)store.meta[i].len;
        }
        constexpr double STROBE_RAW_SPAN = 4.0 * (9.0 + 18.0 * 3.0) * (4.0 / 3.0);
        for (int m = 0; m < mix_out.M; ++m) {
            mix_out.regimes[m].count = (int)std::min<int64_t>(rcnt[m], 2000000000LL);
            mix_out.regimes[m].pi = (double)rcnt[m] / (double)std::max<size_t>(1, N);
            if (rcnt[m] > 0) {
                mix_out.regimes[m].mean_len = (double)rbp[m] / (double)rcnt[m];
                mix_out.regimes[m].is_short = (mix_out.regimes[m].mean_len < 1.8 * STROBE_RAW_SPAN);
            }
        }
    }
    return true;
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

    // For each of 65,536 buckets: sorted entries ((x >> 16) << 1) | hap_bit
    std::vector<std::vector<uint64_t>> fbuckets;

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

    static constexpr int kMaxYakLoadThreads = 16; // bounds concurrent per-bucket sort buffers (~42 MB/thread) on wide nodes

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
        fbuckets.assign(FAST_BKTS, {});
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
                    std::sort(v.begin(), v.end());
                    fbuckets[g + i * groups].assign(v.begin(), v.end());
                }
            }
        }
        close_fds();
        if (!io_ok.load(std::memory_order_relaxed)) {
            fbuckets.clear();
            return false;
        }
        n_hap1_kmers = n_h1;
        n_hap2_kmers = n_h2;
        active = true;
        std::cerr << "[CARINA-TRIO] Loaded parental hap-mers (k=" << k
                  << " cnt=" << min_cnt1 << ".." << max_cnt1 << "/" << min_cnt2 << ".." << max_cnt2
                  << " threads=" << workers
                  << "): hap1=" << n_hap1_kmers << " hap2=" << n_hap2_kmers << " (~"
                  << ((n_hap1_kmers + n_hap2_kmers) * 8 / (1024 * 1024)) << " MB)\n";
        return true;
    }

    // Strided lookup (default stride 4 samples 7-8 distinct k-mers across each variant position)
    std::pair<int, int> count_seq(const std::string& seq, int step = 4) const {
        if (!active || (int)seq.size() < k) return {0, 0};
        const int shift = (k - 1) * 2;
        const size_t stride = (size_t)std::max(1, step);
        uint64_t xf = 0, xr = 0;
        int l = 0;
        int c1 = 0, c2 = 0;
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
                    uint64_t y = (xf < xr) ? xf : xr;
                    uint64_t x = yak_hash64(y, k_mask);
                    const auto& bv = fbuckets[(size_t)(x & FAST_MASK)];
                    uint64_t key_hi = x >> FAST_BITS;
                    uint64_t target = key_hi << 1;
                    auto it = std::lower_bound(bv.begin(), bv.end(), target);
                    if (it != bv.end() && ((*it) >> 1) == key_hi) {
                        if ((*it) & 1ULL) ++c2; else ++c1;
                    }
                }
            } else {
                l = 0; xf = 0; xr = 0;
            }
        }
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
        if (!active || (int)seq.size() < k) return {};
        const int shift = (k - 1) * 2;
        const size_t stride = (size_t)std::max(1, step);
        uint64_t xf = 0, xr = 0;
        int l = 0, prev_c = -1, cur_run = 0;
        size_t last_hp_end = SIZE_MAX;
        int a1 = 0, a2 = 0, r1 = 0, r2 = 0, rc1 = 0, rc2 = 0;
        size_t last_r1_pos = SIZE_MAX, last_r2_pos = SIZE_MAX;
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
                    uint64_t y = (xf < xr) ? xf : xr;
                    uint64_t x = yak_hash64(y, k_mask);
                    const auto& bv = fbuckets[(size_t)(x & FAST_MASK)];
                    uint64_t key_hi = x >> FAST_BITS;
                    auto it = std::lower_bound(bv.begin(), bv.end(), key_hi << 1);
                    if (it != bv.end() && ((*it) >> 1) == key_hi) {
                        bool is_h2 = ((*it) & 1ULL) != 0;
                        if (is_h2) ++a2; else ++a1;
                        if (!(max_hp > 0 && last_hp_end != SIZE_MAX && i - (size_t)(k - 1) <= last_hp_end - (size_t)(max_hp - 1))) {
                            if (is_h2) {
                                ++r2;
                                if (last_r2_pos == SIZE_MAX || i - last_r2_pos >= (size_t)k) ++rc2;
                                last_r2_pos = i;
                            } else {
                                ++r1;
                                if (last_r1_pos == SIZE_MAX || i - last_r1_pos >= (size_t)k) ++rc1;
                                last_r1_pos = i;
                            }
                        }
                    }
                }
            } else {
                l = 0; xf = 0; xr = 0; prev_c = -1; cur_run = 0; last_hp_end = SIZE_MAX;
            }
        }
        return {a1, a2, r1, r2, rc1, rc2};
    }
    std::pair<uint8_t, uint8_t> classify_seq_dual(const std::string& seq, int max_hp = 11, int step = 4) const {
        DualCounts dc = count_seq_dual(seq, max_hp, step);
        return {label_from_counts(dc.a1, dc.a2), label_from_counts(dc.r1, dc.r2)};
    }
};

} // namespace carina_ext

