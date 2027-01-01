#pragma once
#include "carina/carina_ext_store.hpp"
#include "carina/v10/kmer_spectrum.hpp"
#include "carina/v10/types.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <sys/stat.h>
#include <vector>

namespace carina::v10 {

struct CkptIO {
    static constexpr uint64_t kMagicEC  = 0x31504B43414E5243ULL; // "CRNACKP1"
    static constexpr uint64_t kMagicOVL = 0x314C564F414E5243ULL; // "CRNAOVL1"
    static constexpr uint32_t kVersion  = 2u;

    static inline uint64_t fnv1a_mix(uint64_t h, const void* data, size_t n) noexcept {
        const auto* p = static_cast<const uint8_t*>(data);
        for (size_t i = 0; i < n; ++i) { h ^= p[i]; h *= 1099511628211ULL; }
        return h;
    }

    // FNV-1a over 64-bit words, the halves swapped after every one, of the first `bytes` bytes of a file. A changed word always changes
    // the digest: every step is one-to-one.
    static inline bool digest_file(const std::string& path, uint64_t bytes, uint64_t& digest) {
        FILE* fp = std::fopen(path.c_str(), "rb");
        if (!fp) return false;
        std::vector<uint64_t> words(size_t{1} << 17);
        uint64_t h = 14695981039346656037ULL ^ bytes;
        bool ok = true;
        for (uint64_t left = bytes; left > 0 && ok; ) {
            const size_t want = (size_t)std::min<uint64_t>(left, words.size() * sizeof(uint64_t)), n = (want + 7) / 8;
            words[n - 1] = 0;
            ok = std::fread(words.data(), 1, want, fp) == want;
            for (size_t i = 0; ok && i < n; ++i) h = std::rotl((h ^ words[i]) * 1099511628211ULL, 32);
            left -= want;
        }
        std::fclose(fp);
        digest = h;
        return ok;
    }
    static inline uint64_t bytes_left(FILE* fp) noexcept {
        struct stat st{};
        const off_t at = ::ftello(fp);
        return at < 0 || ::fstat(::fileno(fp), &st) != 0 || st.st_size < at ? 0ULL : (uint64_t)(st.st_size - at);
    }

    static inline uint64_t fingerprint_files(const std::vector<std::string>& paths) noexcept {
        uint64_t h = 14695981039346656037ULL;
        const uint64_t n = paths.size();
        h = fnv1a_mix(h, &n, sizeof(n));
        std::vector<uint8_t> buf(65536);
        for (const auto& p : paths) {
            const uint64_t pl = p.size();
            h = fnv1a_mix(h, &pl, sizeof(pl));
            h = fnv1a_mix(h, p.data(), p.size());
            struct stat st{};
            if (::stat(p.c_str(), &st) != 0) return 0ULL;
            if (!S_ISREG(st.st_mode)) return 0ULL; // never cache across FIFOs / process substitutions
            const uint64_t sz = (uint64_t)st.st_size;
            const int64_t mt = (int64_t)st.st_mtime;
            h = fnv1a_mix(h, &sz, sizeof(sz));
            h = fnv1a_mix(h, &mt, sizeof(mt));
            FILE* fp = std::fopen(p.c_str(), "rb");
            if (!fp) return 0ULL;
            const size_t r1 = std::fread(buf.data(), 1, buf.size(), fp);
            h = fnv1a_mix(h, buf.data(), r1);
            if (sz > buf.size()) {
                if (std::fseek(fp, -(long)buf.size(), SEEK_END) == 0) {
                    const size_t r2 = std::fread(buf.data(), 1, buf.size(), fp);
                    h = fnv1a_mix(h, buf.data(), r2);
                }
            }
            std::fclose(fp);
        }
        return h ? h : 1ULL;
    }

    template <class T> static inline bool wr_pod(FILE* fp, const T& v) { return std::fwrite(&v, sizeof(T), 1, fp) == 1; }
    template <class T> static inline bool rd_pod(FILE* fp, T& v) { return std::fread(&v, sizeof(T), 1, fp) == 1; }
    template <class T> static inline bool wr_vec(FILE* fp, const std::vector<T>& v) {
        const uint64_t n = v.size();
        return wr_pod(fp, n) && (n == 0 || std::fwrite(v.data(), sizeof(T), (size_t)n, fp) == (size_t)n);
    }
    template <class T> static inline bool rd_vec(FILE* fp, std::vector<T>& v) {
        uint64_t n = 0;
        if (!rd_pod(fp, n) || n > bytes_left(fp) / sizeof(T)) return false;
        v.resize((size_t)n);
        return n == 0 || std::fread(v.data(), sizeof(T), (size_t)n, fp) == (size_t)n;
    }

    static inline bool wr_urn(FILE* fp, const QualityLaw::Urn& u) {
        if (!wr_pod(fp, u.balls)) return false;
        for (size_t q = 0; q < 5; ++q) if (!wr_vec(fp, u.table_[q])) return false;
        return true;
    }
    static inline bool rd_urn(FILE* fp, QualityLaw::Urn& u) {
        if (!rd_pod(fp, u.balls)) return false;
        for (size_t q = 0; q < 5; ++q) if (!rd_vec(fp, u.table_[q])) return false;
        return true;
    }
    static inline bool wr_quality(FILE* fp, const QualityLaw& q) {
        return wr_pod(fp, q.learned_) && wr_urn(fp, q.good_) && wr_urn(fp, q.bad_)
            && wr_pod(fp, q.once_) && wr_pod(fp, q.look_good_);
    }
    static inline bool rd_quality(FILE* fp, QualityLaw& q) {
        return rd_pod(fp, q.learned_) && rd_urn(fp, q.good_) && rd_urn(fp, q.bad_)
            && rd_pod(fp, q.once_) && rd_pod(fp, q.look_good_);
    }
    static inline bool wr_share(FILE* fp, const ShareLaw& s) {
        return wr_pod(fp, s.seen) && wr_vec(fp, s.grid_) && wr_pod(fp, s.falling_)
            && wr_vec(fp, s.weight_) && wr_pod(fp, s.most_) && wr_vec(fp, s.given_);
    }
    static inline bool rd_share(FILE* fp, ShareLaw& s) {
        return rd_pod(fp, s.seen) && rd_vec(fp, s.grid_) && rd_pod(fp, s.falling_)
            && rd_vec(fp, s.weight_) && rd_pod(fp, s.most_) && rd_vec(fp, s.given_);
    }
    static inline bool wr_site(FILE* fp, const SiteLaw& s) {
        return wr_quality(fp, s.quality) && wr_pod(fp, s.reads_)
            && wr_share(fp, s.errors_) && wr_share(fp, s.variants_) && wr_share(fp, s.paired_)
            && wr_pod(fp, s.places_) && wr_pod(fp, s.some_) && wr_pod(fp, s.alone_) && wr_pod(fp, s.rarer_)
            && wr_vec(fp, s.by_chance_) && wr_pod(fp, s.have_) && wr_pod(fp, s.kind_)
            && wr_pod(fp, s.wrong_) && wr_pod(fp, s.right_) && wr_pod(fp, s.log1p_neg_some_)
            && wr_pod(fp, s.errors_per_run_)
            && wr_vec(fp, s.error_) && wr_vec(fp, s.linked_) && wr_vec(fp, s.lone_)
            && wr_vec(fp, s.any_variant_) && wr_vec(fp, s.share_);
    }
    static inline bool rd_site(FILE* fp, SiteLaw& s) {
        const bool ok = rd_quality(fp, s.quality) && rd_pod(fp, s.reads_)
            && rd_share(fp, s.errors_) && rd_share(fp, s.variants_) && rd_share(fp, s.paired_)
            && rd_pod(fp, s.places_) && rd_pod(fp, s.some_) && rd_pod(fp, s.alone_) && rd_pod(fp, s.rarer_)
            && rd_vec(fp, s.by_chance_) && rd_pod(fp, s.have_) && rd_pod(fp, s.kind_)
            && rd_pod(fp, s.wrong_) && rd_pod(fp, s.right_) && rd_pod(fp, s.log1p_neg_some_)
            && rd_pod(fp, s.errors_per_run_)
            && rd_vec(fp, s.error_) && rd_vec(fp, s.linked_) && rd_vec(fp, s.lone_)
            && rd_vec(fp, s.any_variant_) && rd_vec(fp, s.share_) && s.share_.size() == s.error_.size() && s.any_variant_.size() == s.error_.size() && s.error_.size() == ShareLaw::at(0, s.reads_ + 1);
        if (ok) s.tabulate_beside(); // follows from these
        return ok;
    }
    static inline bool wr_first(FILE* fp, const FirstReading& f) {
        return wr_vec(fp, f.all_) && wr_vec(fp, f.from_) && wr_pod(fp, f.runs_);
    }
    static inline bool rd_first(FILE* fp, FirstReading& f) {
        return rd_vec(fp, f.all_) && rd_vec(fp, f.from_) && rd_pod(fp, f.runs_);
    }
    static inline bool wr_store_meta(FILE* fp, const carina_ext::PackedReadStore& st) {
        const std::string name = std::filesystem::path(st.backing_path()).filename().string(); // thinned reads are in a file of their own
        uint64_t digest = 0;
        return (st.backing_bytes() == 0 || digest_file(st.backing_path(), st.backing_bytes(), digest))
            && wr_vec(fp, std::vector<char>(name.begin(), name.end())) && wr_pod(fp, digest)
            && wr_pod(fp, st.total_raw_bases) && wr_pod(fp, st.total_rle_bases)
            && wr_pod(fp, st.backing_bytes()) && wr_vec(fp, st.meta);
    }
    static inline bool rd_store(FILE* fp, const std::string& dir, carina_ext::PackedReadStore& st) {
        uint64_t raw_bp = 0, rle_bp = 0, fbytes = 0, digest = 0, found = 0;
        std::vector<char> name;
        std::vector<carina_ext::ReadMeta> meta;
        if (!rd_vec(fp, name) || !rd_pod(fp, digest) || !rd_pod(fp, raw_bp) || !rd_pod(fp, rle_bp) || !rd_pod(fp, fbytes) || !rd_vec(fp, meta)) return false;
        if (meta.empty() && fbytes == 0) { st.close_mapping(); return true; }
        for (const auto& m : meta) {
            const uint64_t bases = ((uint64_t)m.len + 3) / 4, classes = (m.flags & 24u) == 8u ? ((uint64_t)m.rle_len + 3) / 4 : 0;
            if (m.rle_len > m.len || m.byte_off > fbytes || bases + classes > fbytes - m.byte_off) return false;
        }
        const std::string file(name.begin(), name.end());
        if (file.empty() || file != std::filesystem::path(file).filename().string()) return false;
        const std::string path = dir + "/" + file;
        return digest_file(path, fbytes, found) && found == digest && st.open_existing(path, std::move(meta), raw_bp, rle_bp, fbytes, false);
    }

    // A state file ends with the digest of all that comes before. It takes its name once it is complete.
    static inline bool seal(FILE* fp, bool ok, const std::string& tmp_p, const std::string& dst_p) {
        const off_t size = ok ? ::ftello(fp) : -1;
        uint64_t digest = 0;
        ok = size > 0 && std::fflush(fp) == 0 && digest_file(tmp_p, (uint64_t)size, digest) && wr_pod(fp, digest);
        ok = (std::fclose(fp) == 0) && ok;
        std::error_code ec;
        if (ok) std::filesystem::rename(tmp_p, dst_p, ec);
        if (ok && !ec) return true;
        std::filesystem::remove(tmp_p, ec);
        return false;
    }
    // Opens one and reads its head: nothing if it is of other reads, of another version, or damaged.
    static inline FILE* open_sealed(const std::string& path, uint64_t magic, uint64_t input_fp) {
        FILE* fp = std::fopen(path.c_str(), "rb");
        if (!fp) return nullptr;
        const uint64_t size = bytes_left(fp);
        uint64_t got_magic = 0, got_fp = 0, digest = 0, found = 0;
        uint32_t version = 0;
        const bool ok = rd_pod(fp, got_magic) && rd_pod(fp, version) && rd_pod(fp, got_fp)
                     && got_magic == magic && version == kVersion && got_fp == input_fp
                     && size > sizeof(digest) && digest_file(path, size - sizeof(digest), found)
                     && ::fseeko(fp, (off_t)(size - sizeof(digest)), SEEK_SET) == 0 && rd_pod(fp, digest) && digest == found
                     && ::fseeko(fp, (off_t)(sizeof(magic) + sizeof(version) + sizeof(got_fp)), SEEK_SET) == 0;
        if (ok) return fp;
        std::fclose(fp);
        return nullptr;
    }
    static inline bool at_seal(FILE* fp) noexcept { return bytes_left(fp) == sizeof(uint64_t); }

    static inline bool save_ec(
        const std::string& ckpt_dir, uint64_t input_fp,
        const std::array<uint64_t, 2>& long_reads, const std::array<uint64_t, 2>& short_reads,
        const HpcSpectrum& ext_spec, const EcStats& ec_st,
        const carina_ext::PackedReadStore& raw_store, const carina_ext::PackedReadStore& ec_store,
        const carina_ext::PackedReadStore& short_store)
    {
        const std::string tmp_p = ckpt_dir + "/ec_state.bin.tmp";
        const std::string dst_p = ckpt_dir + "/ec_state.bin";
        FILE* fp = std::fopen(tmp_p.c_str(), "wb");
        if (!fp) return false;
        bool ok = wr_pod(fp, kMagicEC) && wr_pod(fp, kVersion) && wr_pod(fp, input_fp)
               && wr_pod(fp, long_reads) && wr_pod(fp, short_reads)
               && wr_pod(fp, ext_spec.emp_eps_hpc) && wr_pod(fp, ext_spec.modal_cov)
               && wr_pod(fp, ext_spec.solid_q25_cov) && wr_pod(fp, ext_spec.solid_q75_cov)
               && wr_pod(fp, ec_st.rounds_run) && wr_pod(fp, ec_st.total_reads)
               && wr_pod(fp, ec_st.bases_changed) && wr_pod(fp, ec_st.informative_sites)
               && wr_pod(fp, ec_st.judged_again) && wr_pod(fp, ec_st.reads_cut)
               && wr_pod(fp, ec_st.emp_eps_hpc)
               && wr_site(fp, ec_st.sites);
        for (size_t r = 0; r < LengthLaws::kRepeats && ok; ++r) ok = wr_site(fp, ec_st.lengths.of[r]);
        if (ok) ok = wr_first(fp, ec_st.first)
                  && wr_store_meta(fp, raw_store)
                  && wr_store_meta(fp, ec_store)
                  && wr_store_meta(fp, short_store);
        return seal(fp, ok, tmp_p, dst_p);
    }

    static inline bool load_ec(
        const std::string& ckpt_dir, uint64_t expected_fp,
        std::array<uint64_t, 2>& long_reads, std::array<uint64_t, 2>& short_reads,
        HpcSpectrum& ext_spec, EcStats& ec_st,
        carina_ext::PackedReadStore& raw_store, carina_ext::PackedReadStore& ec_store,
        carina_ext::PackedReadStore& short_store)
    {
        if (expected_fp == 0ULL) return false;
        FILE* fp = open_sealed(ckpt_dir + "/ec_state.bin", kMagicEC, expected_fp);
        if (!fp) return false;
        bool ok = rd_pod(fp, long_reads) && rd_pod(fp, short_reads)
               && rd_pod(fp, ext_spec.emp_eps_hpc) && rd_pod(fp, ext_spec.modal_cov)
               && rd_pod(fp, ext_spec.solid_q25_cov) && rd_pod(fp, ext_spec.solid_q75_cov)
               && rd_pod(fp, ec_st.rounds_run) && rd_pod(fp, ec_st.total_reads)
               && rd_pod(fp, ec_st.bases_changed) && rd_pod(fp, ec_st.informative_sites)
               && rd_pod(fp, ec_st.judged_again) && rd_pod(fp, ec_st.reads_cut)
               && rd_pod(fp, ec_st.emp_eps_hpc)
               && rd_site(fp, ec_st.sites);
        for (size_t r = 0; r < LengthLaws::kRepeats && ok; ++r) ok = rd_site(fp, ec_st.lengths.of[r]);
        if (ok) ok = rd_first(fp, ec_st.first)
                  && rd_store(fp, ckpt_dir, raw_store)
                  && rd_store(fp, ckpt_dir, ec_store)
                  && rd_store(fp, ckpt_dir, short_store)
                  && at_seal(fp) && raw_store.size() == ec_store.size();
        std::fclose(fp);
        if (!ok) {
            raw_store.close_mapping();
            ec_store.close_mapping();
            short_store.close_mapping();
            return false;
        }
        // The parental labels are those with which the reads were corrected: the fingerprint covers the parents.
        for (size_t i = 0; i < ec_store.meta.size(); ++i) ec_store.meta[i].trio_hap = raw_store.meta[i].trio_hap;
        ec_st.ok = true;
        return true;
    }

    static inline bool save_ovl(const std::string& ckpt_dir, uint64_t ovl_fp, const OvlGraph& g) {
        const std::string tmp_p = ckpt_dir + "/ovl_state.bin.tmp";
        const std::string dst_p = ckpt_dir + "/ovl_state.bin";
        FILE* fp = std::fopen(tmp_p.c_str(), "wb");
        if (!fp) return false;
        bool ok = wr_pod(fp, kMagicOVL) && wr_pod(fp, kVersion) && wr_pod(fp, ovl_fp)
               && wr_pod(fp, g.n_reads)
               && wr_vec(fp, g.dovetails) && wr_vec(fp, g.repulsive_pairs)
               && wr_vec(fp, g.is_contained) && wr_vec(fp, g.cont_parent)
               && wr_vec(fp, g.containers) && wr_vec(fp, g.k_loc)
               && wr_vec(fp, g.hap_depth) && wr_vec(fp, g.tot_depth)
               && wr_vec(fp, g.compat_depth) && wr_vec(fp, g.span_compat_depth)
               && wr_vec(fp, g.med_kmer_occ) && wr_vec(fp, g.listed)
               && wr_pod(fp, g.idx_med_occ) && wr_pod(fp, g.emp_eps_post)
               && wr_pod(fp, g.seed) && wr_pod(fp, g.n_cross_cut) && wr_pod(fp, g.n_cont_rescued);
        return seal(fp, ok, tmp_p, dst_p);
    }

    // Every read that the overlaps name is one of `n` reads.
    static inline bool within(const OvlGraph& g, size_t n) {
        auto each = [](const auto& v, const auto& good) { return std::all_of(v.begin(), v.end(), good); };
        auto sized = [n](const auto&... v) { return ((v.size() == n) && ...); };
        return g.n_reads == n
            && sized(g.is_contained, g.cont_parent, g.k_loc, g.hap_depth, g.tot_depth, g.compat_depth, g.span_compat_depth, g.med_kmer_occ)
            && each(g.dovetails, [n](const auto& e) { return e.u < n && e.v < n; })
            && each(g.repulsive_pairs, [n](const auto& p) { return p.lo < n && p.hi < n; })
            && each(g.cont_parent, [n](const auto& c) { return c.parent < n || c.parent == UINT32_MAX; })
            && each(g.containers, [n](const auto& c) { return c.read < n && c.in < n; })
            && each(g.listed, [n](const auto& x) { return (x.end >> 1) < n; });
    }

    static inline bool load_ovl(const std::string& ckpt_dir, uint64_t expected_fp, size_t n_reads, OvlGraph& g) {
        if (expected_fp == 0ULL) return false;
        FILE* fp = open_sealed(ckpt_dir + "/ovl_state.bin", kMagicOVL, expected_fp);
        if (!fp) return false;
        bool ok = rd_pod(fp, g.n_reads)
               && rd_vec(fp, g.dovetails) && rd_vec(fp, g.repulsive_pairs)
               && rd_vec(fp, g.is_contained) && rd_vec(fp, g.cont_parent)
               && rd_vec(fp, g.containers) && rd_vec(fp, g.k_loc)
               && rd_vec(fp, g.hap_depth) && rd_vec(fp, g.tot_depth)
               && rd_vec(fp, g.compat_depth) && rd_vec(fp, g.span_compat_depth)
               && rd_vec(fp, g.med_kmer_occ) && rd_vec(fp, g.listed)
               && rd_pod(fp, g.idx_med_occ) && rd_pod(fp, g.emp_eps_post)
               && rd_pod(fp, g.seed) && rd_pod(fp, g.n_cross_cut) && rd_pod(fp, g.n_cont_rescued)
               && at_seal(fp) && within(g, n_reads);
        std::fclose(fp);
        if (!ok) { g = OvlGraph{}; g.ok = false; return false; }
        g.ok = true;
        return true;
    }
};

} // namespace carina::v10
