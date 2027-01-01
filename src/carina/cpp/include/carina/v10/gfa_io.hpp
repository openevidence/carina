#pragma once

#include "carina/v10/types.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <zlib.h>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace carina::v10 {

// Lossless GFA v1.0 reader/writer, UnitigGraphView serialization,
// 80-char wrapped FASTA writer, and deterministic contig finalization.

namespace gfa_detail {

constexpr size_t IO_BUF_BYTES = 1u << 20;  // 1 MiB stdio buffer for streaming I/O
constexpr size_t FASTA_LINE_WIDTH = 80u;   // Standard 80-column FASTA wrap width

inline bool is_valid_gfa_token(const std::string& s) noexcept {
    if (s.empty()) return false;
    for (unsigned char c : s) {
        if (c <= 0x20u || c == 0x7Fu) return false;
    }
    return true;
}

inline bool write_bytes(FILE* fp, const char* data, size_t n) noexcept {
    return n == 0 || std::fwrite(data, 1, n, fp) == n;
}

inline bool write_str(FILE* fp, const std::string& s) noexcept {
    return write_bytes(fp, s.data(), s.size());
}

inline bool write_cstr(FILE* fp, const char* s) noexcept {
    return write_bytes(fp, s, std::strlen(s));
}

inline bool write_char(FILE* fp, char c) noexcept {
    return std::fputc((unsigned char)c, fp) != EOF;
}

inline bool write_u64(FILE* fp, uint64_t v) noexcept {
    char buf[32];
    int n = std::snprintf(buf, sizeof(buf), "%llu", (unsigned long long)v);
    return n > 0 && write_bytes(fp, buf, (size_t)n);
}

inline bool write_f32_exact(FILE* fp, float v) noexcept {
    if (!std::isfinite(v)) return false;
    char buf[32];
    int n = std::snprintf(buf, sizeof(buf), "%.9g", (double)v);
    return n > 0 && write_bytes(fp, buf, (size_t)n);
}

inline bool write_f64_exact(FILE* fp, double v) noexcept {
    if (!std::isfinite(v)) return false;
    char buf[40];
    int n = std::snprintf(buf, sizeof(buf), "%.17g", v);
    return n > 0 && write_bytes(fp, buf, (size_t)n);
}

inline bool close_writer(FILE* fp, bool ok) noexcept {
    if (!fp) return false;
    if (std::ferror(fp) != 0) ok = false;
    if (std::fflush(fp) != 0) ok = false;
    if (std::fclose(fp) != 0) ok = false;
    return ok;
}

struct GfaSink {
    FILE* fp = nullptr;
    gzFile gz = nullptr;
    std::vector<char> wbuf;

    bool open(const std::string& path, bool compressed) {
        if (compressed) {
            gz = ::gzopen(path.c_str(), "wb");
            if (!gz) return false;
            ::gzbuffer(gz, (unsigned)IO_BUF_BYTES);
            return true;
        }
        fp = std::fopen(path.c_str(), "wb");
        if (!fp) return false;
        wbuf.resize(IO_BUF_BYTES);
        std::setvbuf(fp, wbuf.data(), _IOFBF, wbuf.size());
        return true;
    }

    bool write_bytes(const char* data, size_t n) noexcept {
        if (n == 0) return true;
        if (gz) {
            while (n > 0) {
                const unsigned chunk = (unsigned)std::min<size_t>(n, 1u << 28);
                const int w = ::gzwrite(gz, data, chunk);
                if (w <= 0) return false;
                data += w;
                n -= (size_t)w;
            }
            return true;
        }
        return std::fwrite(data, 1, n, fp) == n;
    }

    bool write_str(const std::string& s) noexcept { return write_bytes(s.data(), s.size()); }
    bool write_cstr(const char* s) noexcept { return write_bytes(s, std::strlen(s)); }
    bool write_char(char c) noexcept { return write_bytes(&c, 1); }

    bool write_u64(uint64_t v) noexcept {
        char buf[32];
        int n = std::snprintf(buf, sizeof(buf), "%llu", (unsigned long long)v);
        return n > 0 && write_bytes(buf, (size_t)n);
    }

    bool write_f32_exact(float v) noexcept {
        if (!std::isfinite(v)) return false;
        char buf[32];
        int n = std::snprintf(buf, sizeof(buf), "%.9g", (double)v);
        return n > 0 && write_bytes(buf, (size_t)n);
    }

    bool close(bool ok) noexcept {
        if (gz) {
            gzFile g = gz;
            gz = nullptr;
            const int rc = ::gzclose(g);
            return ok && rc == Z_OK;
        }
        if (fp) {
            FILE* f = fp;
            fp = nullptr;
            return close_writer(f, ok);
        }
        return false;
    }
};

inline bool parse_u64_strict(const char* p, size_t len, uint64_t& out) noexcept {
    if (len == 0) return false;
    uint64_t v = 0;
    for (size_t i = 0; i < len; ++i) {
        unsigned char c = (unsigned char)p[i];
        if (c < '0' || c > '9') return false;
        uint64_t d = (uint64_t)(c - '0');
        if (v > (std::numeric_limits<uint64_t>::max() - d) / 10ULL) return false;
        v = v * 10ULL + d;
    }
    out = v;
    return true;
}

inline bool parse_f64_strict(const char* p, size_t len, double& out) {
    if (len == 0) return false;
    for (size_t i = 0; i < len; ++i) {
        unsigned char c = (unsigned char)p[i];
        if (c <= 0x20u || c == 0x7Fu) return false;
    }
    std::string tmp(p, len);
    char* end = nullptr;
    errno = 0;
    double v = std::strtod(tmp.c_str(), &end);
    if (errno == ERANGE || end != tmp.c_str() + tmp.size() || !std::isfinite(v)) return false;
    out = v;
    return true;
}

inline bool parse_f32_strict(const char* p, size_t len, float& out) {
    if (len == 0) return false;
    for (size_t i = 0; i < len; ++i) {
        unsigned char c = (unsigned char)p[i];
        if (c <= 0x20u || c == 0x7Fu) return false;
    }
    std::string tmp(p, len);
    char* end = nullptr;
    errno = 0;
    float v = std::strtof(tmp.c_str(), &end);
    if (errno == ERANGE || end != tmp.c_str() + tmp.size() || !std::isfinite(v)) return false;
    out = v;
    return true;
}

struct LineReader {
    FILE* fp = nullptr;
    std::vector<char> buf;
    size_t pos = 0;
    size_t len = 0;
    bool eof = false;
    bool err = false;

    explicit LineReader(FILE* f) : fp(f), buf(IO_BUF_BYTES) {}

    bool next(std::string& out) {
        out.clear();
        if (err || eof) return false;
        while (true) {
            if (pos == len) {
                len = std::fread(buf.data(), 1, buf.size(), fp);
                pos = 0;
                if (len == 0) {
                    if (std::ferror(fp) != 0) { err = true; return false; }
                    eof = true;
                    if (!out.empty()) err = true;
                    return false;
                }
            }
            const char* start = buf.data() + pos;
            const size_t avail = len - pos;
            const void* nl = std::memchr(start, '\n', avail);
            const size_t chunk = nl ? (size_t)((const char*)nl - start) : avail;
            if (std::memchr(start, '\0', chunk) != nullptr) { err = true; return false; }
            out.append(start, chunk);
            pos += chunk;
            if (nl != nullptr) {
                ++pos;
                if (!out.empty() && out.back() == '\r') out.pop_back();
                return true;
            }
        }
    }
};

struct FieldView {
    const char* ptr = nullptr;
    size_t len = 0;
    bool equals(const char* s) const noexcept {
        size_t n = std::strlen(s);
        return len == n && (n == 0 || std::memcmp(ptr, s, n) == 0);
    }
    bool starts_with(const char* s) const noexcept {
        size_t n = std::strlen(s);
        return len >= n && (n == 0 || std::memcmp(ptr, s, n) == 0);
    }
};

inline void split_tabs(const std::string& line, std::vector<FieldView>& fields) {
    fields.clear();
    const char* base = line.data();
    const size_t n = line.size();
    size_t i = 0;
    while (true) {
        const void* tab = (i < n) ? std::memchr(base + i, '\t', n - i) : nullptr;
        if (!tab) {
            fields.push_back({base + i, n - i});
            break;
        }
        size_t j = (size_t)((const char*)tab - base);
        fields.push_back({base + i, j - i});
        i = j + 1;
    }
}

inline bool is_valid_tag_header(const FieldView& f) noexcept {
    if (f.len < 5) return false;
    unsigned char c0 = (unsigned char)f.ptr[0];
    unsigned char c1 = (unsigned char)f.ptr[1];
    bool a0 = (c0 >= 'A' && c0 <= 'Z') || (c0 >= 'a' && c0 <= 'z');
    bool a1 = (c1 >= 'A' && c1 <= 'Z') || (c1 >= 'a' && c1 <= 'z') || (c1 >= '0' && c1 <= '9');
    if (!a0 || !a1 || f.ptr[2] != ':' || f.ptr[4] != ':') return false;
    char t = f.ptr[3];
    return t == 'A' || t == 'i' || t == 'f' || t == 'Z' || t == 'H' || t == 'B';
}

inline bool is_valid_gfa_seq(const FieldView& f) noexcept {
    if (f.len == 0 || (f.len == 1 && f.ptr[0] == '*')) return false;
    for (size_t i = 0; i < f.len; ++i) {
        unsigned char c = (unsigned char)f.ptr[i];
        if (!((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '-')) return false;
    }
    return true;
}

} // namespace gfa_detail

inline int32_t rc_ou(int32_t ou) noexcept {
    return ou ^ 1;
}

inline UnitigLink canonicalize_unitig_link(UnitigLink l) noexcept {
    const int32_t rf = rc_ou(l.to_ou);
    const int32_t rt = rc_ou(l.from_ou);
    if (rf < l.from_ou || (rf == l.from_ou && rt < l.to_ou)) {
        l.from_ou = rf;
        l.to_ou = rt;
    }
    return l;
}

inline bool unitig_link_less(const UnitigLink& a, const UnitigLink& b) noexcept {
    if (a.from_ou != b.from_ou) return a.from_ou < b.from_ou;
    if (a.to_ou != b.to_ou) return a.to_ou < b.to_ou;
    return a.ovl_bp < b.ovl_bp;
}

inline bool unitig_link_equal(const UnitigLink& a, const UnitigLink& b) noexcept {
    return a.from_ou == b.from_ou && a.to_ou == b.to_ou && a.ovl_bp == b.ovl_bp;
}

inline void canonicalize_unitig_links(std::vector<UnitigLink>& links) {
    for (auto& l : links) l = canonicalize_unitig_link(l);
    std::sort(links.begin(), links.end(), unitig_link_less);
    links.erase(std::unique(links.begin(), links.end(), unitig_link_equal), links.end());
}

inline bool has_gz_suffix(const std::string& path) noexcept {
    return carina::has_gz_suffix(path);
}

inline bool write_gfa1(
    const std::string& path,
    const std::vector<GfaSeg>& gfa_segs,
    const std::vector<GfaLink>& gfa_links,
    bool noseq = false,
    const std::vector<GfaAlign>* gfa_aligns = nullptr
) {
    gfa_detail::GfaSink out;
    if (!out.open(path, has_gz_suffix(path))) return false;

    bool ok = out.write_cstr("H\tVN:Z:1.0\n");
    for (const auto& s : gfa_segs) {
        if (!ok) break;
        gfa_detail::FieldView sv{s.seq.data(), s.seq.size()};
        if (!gfa_detail::is_valid_gfa_token(s.name) ||
            !gfa_detail::is_valid_gfa_seq(sv) ||
            !std::isfinite(s.depth) || s.depth < 0.0f || s.copy_class < 1u || s.copy_class > 3u) {
            ok = false;
            break;
        }
        const uint64_t rd_i = (uint64_t)std::llround(std::max(0.0, (double)s.depth));
        const uint64_t kc_i = (uint64_t)std::llround(std::max(0.0, (double)s.depth * (double)s.seq.size()));
        ok = out.write_cstr("S\t")
          && out.write_str(s.name)
          && out.write_char('\t')
          && (noseq ? out.write_char('*') : out.write_str(s.seq))
          && out.write_cstr("\tLN:i:")
          && out.write_u64((uint64_t)s.seq.size())
          && out.write_cstr("\trd:i:")
          && out.write_u64(rd_i)
          && out.write_cstr("\tKC:i:")
          && out.write_u64(kc_i)
          && out.write_cstr("\tdp:f:")
          && out.write_f32_exact(s.depth)
          && out.write_cstr("\tcc:i:")
          && out.write_u64((uint64_t)s.copy_class);
        if (ok && s.hap >= 0) {
            ok = out.write_cstr("\thp:i:")
              && out.write_u64((uint64_t)s.hap);
        }
        if (ok) ok = out.write_char('\n');
    }
    for (const auto& l : gfa_links) {
        if (!ok) break;
        if (!gfa_detail::is_valid_gfa_token(l.from) ||
            !gfa_detail::is_valid_gfa_token(l.to) ||
            (l.f_ori != '+' && l.f_ori != '-') ||
            (l.t_ori != '+' && l.t_ori != '-') ||
            l.ovl_bp < 0) {
            ok = false;
            break;
        }
        ok = out.write_cstr("L\t")
          && out.write_str(l.from)
          && out.write_char('\t')
          && out.write_char(l.f_ori)
          && out.write_char('\t')
          && out.write_str(l.to)
          && out.write_char('\t')
          && out.write_char(l.t_ori)
          && out.write_char('\t')
          && out.write_u64((uint64_t)l.ovl_bp)
          && out.write_cstr("M\n");
    }
    if (gfa_aligns) {
        for (const auto& a : *gfa_aligns) {
            if (!ok) break;
            if (!gfa_detail::is_valid_gfa_token(a.seg) || (a.orient != '+' && a.orient != '-') ||
                !a.read || !gfa_detail::is_valid_gfa_token(*a.read)) {
                ok = false; break;
            }
            ok = out.write_cstr("A\t")
              && out.write_str(a.seg)
              && out.write_char('\t')
              && out.write_u64(a.pos)
              && out.write_char('\t')
              && out.write_char(a.orient)
              && out.write_char('\t')
              && out.write_str(*a.read)
              && out.write_char('\t')
              && out.write_u64((uint64_t)a.r_beg)
              && out.write_char('\t')
              && out.write_u64((uint64_t)a.r_end)
              && out.write_char('\n');
        }
    }
    return out.close(ok);
}

// Serialize segment sequences, depths, copy classes, circularity, and canonical links to GFA v1.0.
// Note: per-unitig read_ids and read_rc arrays are not represented in GFA v1.0 and are omitted.
inline bool write_unitig_view_gfa1(const std::string& path, const UnitigGraphView& view) {
    if (!std::isfinite(view.est_1n_depth) || view.est_1n_depth < 0.0) return false;
    const size_t n = view.unitigs.size();
    std::vector<size_t> by_id(n, std::numeric_limits<size_t>::max());
    for (size_t i = 0; i < n; ++i) {
        int32_t id = view.unitigs[i].id;
        if (id < 0 || (size_t)id >= n || by_id[(size_t)id] != std::numeric_limits<size_t>::max()) {
            return false;
        }
        by_id[(size_t)id] = i;
    }

    std::vector<UnitigLink> links = view.links;
    for (const auto& l : links) {
        if (l.from_ou < 0 || l.to_ou < 0 || l.ovl_bp < 0) return false;
        if ((size_t)(l.from_ou >> 1) >= n || (size_t)(l.to_ou >> 1) >= n) return false;
    }
    canonicalize_unitig_links(links);

    FILE* fp = std::fopen(path.c_str(), "wb");
    if (!fp) return false;
    std::vector<char> wbuf(gfa_detail::IO_BUF_BYTES);
    std::setvbuf(fp, wbuf.data(), _IOFBF, wbuf.size());

    bool ok = gfa_detail::write_cstr(fp, "H\tVN:Z:1.0\n")
           && gfa_detail::write_cstr(fp, "H\ted:f:")
           && gfa_detail::write_f64_exact(fp, view.est_1n_depth)
           && gfa_detail::write_char(fp, '\n');
    for (size_t uid = 0; uid < n && ok; ++uid) {
        const UnitigView& u = view.unitigs[by_id[uid]];
        gfa_detail::FieldView sv{u.seq.data(), u.seq.size()};
        uint8_t cc = (uint8_t)u.copy_class;
        if (!gfa_detail::is_valid_gfa_seq(sv) || u.mean_depth < 0.0f || u.mean_mocc < 0.0f || cc < 1u || cc > 3u) {
            ok = false;
            break;
        }
        ok = gfa_detail::write_cstr(fp, "S\tutg")
          && gfa_detail::write_u64(fp, (uint64_t)uid)
          && gfa_detail::write_char(fp, '\t')
          && gfa_detail::write_str(fp, u.seq)
          && gfa_detail::write_cstr(fp, "\tLN:i:")
          && gfa_detail::write_u64(fp, (uint64_t)u.seq.size())
          && gfa_detail::write_cstr(fp, "\tdp:f:")
          && gfa_detail::write_f32_exact(fp, u.mean_depth)
          && gfa_detail::write_cstr(fp, "\tcc:i:")
          && gfa_detail::write_u64(fp, (uint64_t)cc);
        if (ok && u.mean_mocc != 0.0f) {
            ok = gfa_detail::write_cstr(fp, "\tmc:f:") && gfa_detail::write_f32_exact(fp, u.mean_mocc);
        }
        if (ok && u.is_circular) ok = gfa_detail::write_cstr(fp, "\tci:i:1");
        if (ok) ok = gfa_detail::write_char(fp, '\n');
    }
    for (const auto& l : links) {
        if (!ok) break;
        ok = gfa_detail::write_cstr(fp, "L\tutg")
          && gfa_detail::write_u64(fp, (uint64_t)(l.from_ou >> 1))
          && gfa_detail::write_char(fp, '\t')
          && gfa_detail::write_char(fp, (l.from_ou & 1) ? '-' : '+')
          && gfa_detail::write_cstr(fp, "\tutg")
          && gfa_detail::write_u64(fp, (uint64_t)(l.to_ou >> 1))
          && gfa_detail::write_char(fp, '\t')
          && gfa_detail::write_char(fp, (l.to_ou & 1) ? '-' : '+')
          && gfa_detail::write_char(fp, '\t')
          && gfa_detail::write_u64(fp, (uint64_t)l.ovl_bp)
          && gfa_detail::write_cstr(fp, "M\n");
    }
    return gfa_detail::close_writer(fp, ok);
}

inline bool read_unitig_view_gfa1(const std::string& path, UnitigGraphView& view) {
    view = UnitigGraphView{};
    FILE* fp = std::fopen(path.c_str(), "rb");
    if (!fp) return false;

    UnitigGraphView tmp;
    std::unordered_map<std::string, int32_t> name_to_id;
    struct RawLink { std::string from, to; int32_t f_dir = 0, t_dir = 0, ovl_bp = 0; };
    std::vector<RawLink> raw_links;

    gfa_detail::LineReader lr(fp);
    std::string line;
    std::vector<gfa_detail::FieldView> fields;
    bool has_vn_10 = false;
    bool ok = true;

    while (lr.next(line)) {
        if (line.empty()) { ok = false; break; }
        if (line[0] == '#') continue;
        gfa_detail::split_tabs(line, fields);
        if (fields.empty() || fields[0].len != 1) { ok = false; break; }
        const char rec = fields[0].ptr[0];
        if (rec == 'H') {
            if (fields.size() < 2) { ok = false; break; }
            for (size_t i = 1; i < fields.size(); ++i) {
                if (!gfa_detail::is_valid_tag_header(fields[i])) { ok = false; break; }
                if (fields[i].starts_with("VN:Z:")) {
                    if (!fields[i].equals("VN:Z:1.0")) { ok = false; break; }
                    has_vn_10 = true;
                } else if (fields[i].starts_with("ed:f:")) {
                    double ed = 0.0;
                    if (!gfa_detail::parse_f64_strict(fields[i].ptr + 5, fields[i].len - 5, ed) || ed < 0.0) {
                        ok = false; break;
                    }
                    tmp.est_1n_depth = ed;
                }
            }
            if (!ok) break;
        } else if (rec == 'S') {
            if (fields.size() < 3) { ok = false; break; }
            std::string name(fields[1].ptr, fields[1].len);
            if (!gfa_detail::is_valid_gfa_token(name) || !gfa_detail::is_valid_gfa_seq(fields[2]) ||
                name_to_id.find(name) != name_to_id.end() ||
                tmp.unitigs.size() >= (size_t)(std::numeric_limits<int32_t>::max() / 2)) {
                ok = false; break;
            }
            UnitigView u;
            u.id = (int32_t)tmp.unitigs.size();
            u.seq.assign(fields[2].ptr, fields[2].len);
            bool saw_ln = false, saw_dp = false, saw_cc = false;
            uint64_t ln_val = 0;
            for (size_t i = 3; i < fields.size(); ++i) {
                if (!gfa_detail::is_valid_tag_header(fields[i])) { ok = false; break; }
                if (fields[i].starts_with("LN:i:")) {
                    if (saw_ln || !gfa_detail::parse_u64_strict(fields[i].ptr + 5, fields[i].len - 5, ln_val)) {
                        ok = false; break;
                    }
                    saw_ln = true;
                } else if (fields[i].starts_with("dp:f:") || fields[i].starts_with("DP:f:")) {
                    float dp = 0.0f;
                    if (!gfa_detail::parse_f32_strict(fields[i].ptr + 5, fields[i].len - 5, dp) || dp < 0.0f) {
                        ok = false; break;
                    }
                    if (!saw_dp || fields[i].ptr[0] == 'd') { u.mean_depth = dp; saw_dp = true; }
                } else if (fields[i].starts_with("cc:i:") || fields[i].starts_with("CN:i:")) {
                    uint64_t cc = 0;
                    if (!gfa_detail::parse_u64_strict(fields[i].ptr + 5, fields[i].len - 5, cc) || cc < 1ULL || cc > 3ULL) {
                        ok = false; break;
                    }
                    if (!saw_cc || fields[i].ptr[0] == 'c') { u.copy_class = (CopyClass)(uint8_t)cc; saw_cc = true; }
                } else if (fields[i].starts_with("mc:f:")) {
                    float mc = 0.0f;
                    if (!gfa_detail::parse_f32_strict(fields[i].ptr + 5, fields[i].len - 5, mc) || mc < 0.0f) {
                        ok = false; break;
                    }
                    u.mean_mocc = mc;
                } else if (fields[i].starts_with("ci:i:")) {
                    uint64_t ci = 0;
                    if (!gfa_detail::parse_u64_strict(fields[i].ptr + 5, fields[i].len - 5, ci) || ci > 1ULL) {
                        ok = false; break;
                    }
                    u.is_circular = (ci == 1ULL);
                }
            }
            if (!ok || (saw_ln && ln_val != (uint64_t)u.seq.size())) { ok = false; break; }
            name_to_id.emplace(std::move(name), u.id);
            tmp.unitigs.push_back(std::move(u));
        } else if (rec == 'L') {
            if (fields.size() < 6) { ok = false; break; }
            std::string from(fields[1].ptr, fields[1].len);
            std::string to(fields[3].ptr, fields[3].len);
            if (!gfa_detail::is_valid_gfa_token(from) || !gfa_detail::is_valid_gfa_token(to) ||
                fields[2].len != 1 || (fields[2].ptr[0] != '+' && fields[2].ptr[0] != '-') ||
                fields[4].len != 1 || (fields[4].ptr[0] != '+' && fields[4].ptr[0] != '-')) {
                ok = false; break;
            }
            const auto& cig = fields[5];
            uint64_t ovl = 0;
            if (cig.len < 2 || cig.ptr[cig.len - 1] != 'M' ||
                !gfa_detail::parse_u64_strict(cig.ptr, cig.len - 1, ovl) ||
                ovl > (uint64_t)std::numeric_limits<int32_t>::max()) {
                ok = false; break;
            }
            for (size_t i = 6; i < fields.size(); ++i) {
                if (!gfa_detail::is_valid_tag_header(fields[i])) { ok = false; break; }
            }
            if (!ok) break;
            raw_links.push_back({std::move(from), std::move(to),
                                 (fields[2].ptr[0] == '-') ? 1 : 0,
                                 (fields[4].ptr[0] == '-') ? 1 : 0,
                                 (int32_t)ovl});
        } else if (rec == 'P' || rec == 'C' || rec == 'W' || rec == 'A') {
            if (fields.size() < (rec == 'P' ? 4u : 7u)) { ok = false; break; }
        } else {
            ok = false; break;
        }
    }

    int close_rc = std::fclose(fp);
    if (!ok || lr.err || close_rc != 0 || !has_vn_10) return false;

    tmp.links.reserve(raw_links.size());
    for (const auto& rl : raw_links) {
        auto it_f = name_to_id.find(rl.from);
        auto it_t = name_to_id.find(rl.to);
        if (it_f == name_to_id.end() || it_t == name_to_id.end()) return false;
        tmp.links.push_back({2 * it_f->second + rl.f_dir, 2 * it_t->second + rl.t_dir, rl.ovl_bp});
    }
    canonicalize_unitig_links(tmp.links);
    view = std::move(tmp);
    return true;
}

inline bool write_fasta_records(const std::string& path, const std::vector<ContigRecord>& contigs) {
    if (has_gz_suffix(path)) {
        gzFile gz = ::gzopen(path.c_str(), "wb");
        if (!gz) return false;
        ::gzbuffer(gz, (unsigned)gfa_detail::IO_BUF_BYTES);
        auto gz_put = [&](const char* p, size_t len) -> bool {
            while (len > 0) {
                const unsigned chunk = (unsigned)std::min<size_t>(len, 1u << 28);
                const int w = ::gzwrite(gz, p, chunk);
                if (w <= 0) return false;
                p += w; len -= (size_t)w;
            }
            return true;
        };
        bool ok = true;
        char hdr_buf[128];
        for (const auto& c : contigs) {
            if (!ok) break;
            if (!gfa_detail::is_valid_gfa_token(c.name) || !std::isfinite(c.mean_depth)) { ok = false; break; }
            int n = std::snprintf(hdr_buf, sizeof(hdr_buf), " len=%llu circ=%d dosage=%d depth=%.1f\n",
                                  (unsigned long long)c.seq.size(), c.is_circular ? 1 : 0, c.dosage, c.mean_depth);
            if (n <= 0 || (size_t)n >= sizeof(hdr_buf)) { ok = false; break; }
            const char gt_c = '>', nl_c = '\n';
            ok = gz_put(&gt_c, 1) && gz_put(c.name.data(), c.name.size()) && gz_put(hdr_buf, (size_t)n);
            for (size_t p = 0; p < c.seq.size() && ok; p += gfa_detail::FASTA_LINE_WIDTH) {
                size_t chunk = std::min(gfa_detail::FASTA_LINE_WIDTH, c.seq.size() - p);
                ok = gz_put(c.seq.data() + p, chunk) && gz_put(&nl_c, 1);
            }
        }
        const int crc = ::gzclose(gz);
        return ok && crc == Z_OK;
    }
    const bool to_stdout = (path == "-");
    FILE* fp = to_stdout ? stdout : std::fopen(path.c_str(), "wb");
    if (!fp) return false;
    std::vector<char> wbuf;
    if (!to_stdout) {
        wbuf.resize(gfa_detail::IO_BUF_BYTES);
        std::setvbuf(fp, wbuf.data(), _IOFBF, wbuf.size());
    }

    bool ok = true;
    char hdr_buf[128];
    for (const auto& c : contigs) {
        if (!ok) break;
        if (!gfa_detail::is_valid_gfa_token(c.name) || !std::isfinite(c.mean_depth)) {
            ok = false; break;
        }
        int n = std::snprintf(hdr_buf, sizeof(hdr_buf), " len=%llu circ=%d dosage=%d depth=%.1f\n",
                              (unsigned long long)c.seq.size(), c.is_circular ? 1 : 0, c.dosage, c.mean_depth);
        if (n <= 0 || (size_t)n >= sizeof(hdr_buf)) { ok = false; break; }
        ok = gfa_detail::write_char(fp, '>')
          && gfa_detail::write_str(fp, c.name)
          && gfa_detail::write_bytes(fp, hdr_buf, (size_t)n);
        for (size_t p = 0; p < c.seq.size() && ok; p += gfa_detail::FASTA_LINE_WIDTH) {
            size_t chunk = std::min(gfa_detail::FASTA_LINE_WIDTH, c.seq.size() - p);
            ok = gfa_detail::write_bytes(fp, c.seq.data() + p, chunk) && gfa_detail::write_char(fp, '\n');
        }
    }
    if (to_stdout) {
        if (std::ferror(fp) != 0) ok = false;
        if (std::fflush(fp) != 0) ok = false;
        return ok;
    }
    return gfa_detail::close_writer(fp, ok);
}

inline void finalize_contig_list(
    std::vector<ContigRecord>& contigs,
    const std::string& prefix = "ctg_",
    bool canonicalize_seqs = false
) {
    if (canonicalize_seqs) {
        for (auto& c : contigs) c.seq = carina::canonicalize_contig(c.seq, c.is_circular);
    }
    std::sort(contigs.begin(), contigs.end(), [](const ContigRecord& a, const ContigRecord& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
        if (a.seq != b.seq) return a.seq < b.seq;
        if (a.is_circular != b.is_circular) return a.is_circular && !b.is_circular;
        if (a.dosage != b.dosage) return a.dosage > b.dosage;
        return a.name < b.name;
    });
    for (size_t i = 0; i < contigs.size(); ++i) {
        contigs[i].name = prefix + std::to_string(i + 1)
                        + (contigs[i].is_circular ? "_circ" : "_lin")
                        + "_c" + std::to_string(contigs[i].dosage);
    }
}

} // namespace carina::v10
