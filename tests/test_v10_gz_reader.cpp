// The reader of gzip files against zlib: whatever was packed, however it was packed, and into however many parts it is cut.
#include "carina/v10/read_files.hpp"
#include "carina/v10/ul_hic_hooks.hpp"

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <unistd.h>

namespace {
int failed = 0;
void check(bool ok, const std::string& what) {
    if (!ok) std::cout << "FAIL " << what << "\n";
    failed += !ok;
}

std::string pack(const std::string& s, int level, int strategy, size_t flush_every, int flush) {
    z_stream z{};
    deflateInit2(&z, level, Z_DEFLATED, 15 + 16, 8, strategy);
    std::string out(deflateBound(&z, (uLong)s.size()) + 1024 + (flush_every ? s.size() / flush_every * 64 : 0), '\0');
    z.next_out = (Bytef*)out.data();
    z.avail_out = (uInt)out.size();
    for (size_t at = 0; flush_every && at + flush_every < s.size(); at += flush_every) {
        z.next_in = (Bytef*)s.data() + at;
        z.avail_in = (uInt)flush_every;
        deflate(&z, flush);
    }
    z.next_in = (Bytef*)s.data() + (z.total_in);
    z.avail_in = (uInt)(s.size() - z.total_in);
    deflate(&z, Z_FINISH);
    out.resize(z.total_out);
    deflateEnd(&z);
    return out;
}

const char* const kFolder = std::getenv("CARINA_TEST_TMP");
const std::string kFile = ((kFolder ? std::filesystem::path(kFolder) : std::filesystem::temp_directory_path()) / ("carina_gz_" + std::to_string(::getpid()))).string();
void store(const std::string& s) { std::ofstream(kFile, std::ios::binary).write(s.data(), (std::streamsize)s.size()); }

// What the reader gives, and whether it says that this is all of it.
std::pair<std::string, bool> unpacked(const std::string& packed, int threads, size_t part) {
    store(packed);
    carina::v10::GzReader in;
    std::string s;
    if (!in.open(kFile, threads, part)) return {s, false};
    for (;;) {
        const auto [data, n] = in.next();
        if (n == 0) break;
        s.append(data, n);
    }
    return {s, in.ok()};
}
} // namespace

int main() {
    std::mt19937_64 rng(1952);
    auto dna = [&](size_t n) { std::string s; while (s.size() < n) s += "ACGT"[rng() % 4]; return s; };
    std::string reads;
    for (int r = 0; reads.size() < 3000000; ++r) {
        const std::string s = dna(200 + rng() % 9000);
        std::string q;
        for (size_t i = 0; i < s.size(); ++i) q += (char)(rng() % 8 ? '~' : '#' + rng() % 60);
        reads += "@m84031_" + std::to_string(r) + "/ccs\n" + s + "\n+\n" + q + "\n";
    }
    std::string noise, waves = "a", mixed;
    for (int i = 0; i < 400000; ++i) noise += (char)rng();
    while (waves.size() < 2000000) waves += waves.substr(waves.size() - std::min<size_t>(waves.size(), 1 + rng() % 40000), 1 + rng() % 5000);
    for (int i = 0; i < 20; ++i) mixed += i % 3 == 0 ? noise.substr(rng() % 300000, rng() % 90000) : i % 3 == 1 ? std::string(rng() % 300000, 'N') : reads.substr(rng() % 2000000, rng() % 300000);
    const std::vector<std::pair<std::string, std::string>> texts{{"reads", reads}, {"noise", noise}, {"far repeats", waves}, {"mixed", mixed}, {"nothing", ""}, {"one letter", "A"}, {"short", "@r\nACGT\n+\nIIII\n"}, {"one letter often", std::string(1000000, 'A')}};
    int n = 0;
    auto same = [&](const std::string& what, const std::string& text, const std::string& packed) {
        for (const auto& [threads, part] : std::vector<std::pair<int, size_t>>{{1, 1 << 20}, {4, 100000}, {3, 7001}, {8, 1024}}) {
            if (part < 7000 && packed.size() > 300000) continue; // too many of them
            const auto [s, ok] = unpacked(packed, threads, part);
            ++n;
            check(ok && s == text, what + " in parts of " + std::to_string(part) + ": " + std::to_string(s.size()) + " of " + std::to_string(text.size()) + " bytes, " + (ok ? "said to be right" : "said to be damaged"));
        }
    };
    for (const auto& [name, text] : texts) {
        same(name + " as it is", text, text.size() > 1 && text[0] == '\x1f' && text[1] == '\x8b' ? "" : text);
        for (const int level : {0, 1, 6, 9}) same(name + ", level " + std::to_string(level), text, pack(text, level, Z_DEFAULT_STRATEGY, 0, 0));
        for (const int strategy : {Z_FIXED, Z_HUFFMAN_ONLY, Z_RLE}) same(name + ", strategy " + std::to_string(strategy), text, pack(text, 6, strategy, 0, 0));
        for (const int flush : {Z_SYNC_FLUSH, Z_FULL_FLUSH, Z_PARTIAL_FLUSH}) same(name + ", flushed", text, pack(text, 6, Z_DEFAULT_STRATEGY, 50000, flush));
        std::string files, pieces;
        for (size_t at = 0; at < text.size(); at += 65280) pieces += pack(text.substr(at, 65280), 6, Z_DEFAULT_STRATEGY, 0, 0); // as bgzip does
        files = pack(text, 6, Z_DEFAULT_STRATEGY, 0, 0) + pack("", 6, Z_DEFAULT_STRATEGY, 0, 0) + pack(text, 1, Z_DEFAULT_STRATEGY, 0, 0);
        if (!text.empty()) same(name + ", many files in one", text, pieces);
        same(name + ", three files in one, and zeros", text + text, files + std::string(1000, '\0'));
    }
    // Damage is told: a part that is missing, one bit that is another one, a sum that is not right.
    const std::string packed = pack(reads, 6, Z_DEFAULT_STRATEGY, 0, 0);
    for (int k = 0; k < 60; ++k) {
        std::string s = packed;
        if (k % 3 == 0) s.resize(20 + rng() % (s.size() - 20));
        else if (k % 3 == 1) { const size_t bit = 80 + rng() % (8 * s.size() - 80); s[bit / 8] = (char)(s[bit / 8] ^ (1 << (bit % 8))); }
        else s[s.size() - 1 - rng() % 8] ^= 1;
        const auto [out, ok] = unpacked(s, 1 + k % 8, k % 2 ? 100000 : 30000);
        ++n;
        check(!ok, "damage number " + std::to_string(k) + " is not told");
    }
    {
        carina::v10::GzReader in; // left before the end
        store(packed);
        check(in.open(kFile, 4, 30000) && in.next().second > 0, "the first part");
        check(!carina::v10::GzReader().open(kFile + "_missing", 4), "a file that is not there");
    }
    {
        carina::v10::FileStream in;
        store(pack("@r\nACGT\r\n\n+\nII", 6, Z_DEFAULT_STRATEGY, 0, 0));
        std::vector<std::string> got;
        std::string line;
        check(in.open(kFile, 2), "a text");
        while (in.line(line)) got.push_back(line);
        check(got == std::vector<std::string>{"@r", "ACGT", "", "+", "II"} && in.ok(), "lines");
    }
    {
        const std::string text = ">a\nACGT\n@b\nACGT\n+\nIIII\n";
        for (const std::string& s : {text, pack(text, 6, Z_DEFAULT_STRATEGY, 0, 0)}) {
            store(s);
            carina::v10::hook_detail::SeqStream in;
            std::string bases;
            check(in.open(kFile) && !in.next(bases) && !in.close(), "FASTQ in FASTA for the UL/Hi-C reader");
            ++n;
        }
    }
    {
        std::string damaged = pack("@empty\n\n+\n", 6, Z_DEFAULT_STRATEGY, 0, 0);
        damaged.pop_back();
        store(damaged);
        carina::v10::ReadFile in;
        std::string bases, qualities;
        check(in.open(kFile, 1), "open truncated gzip");
        while (in.next(bases, qualities)) {}
        check(!in.ok(), "truncated gzip with an empty trailing read");
        ++n;
    }
    {
        using Reads = std::vector<std::pair<std::string, std::string>>;
        auto reads_of = [&](const std::string& text, bool& ok) {
            Reads got;
            for (const std::string& s : {text, pack(text, 6, Z_DEFAULT_STRATEGY, 0, 0)}) {
                store(s);
                carina::v10::ReadFile in;
                in.open(kFile, 3);
                Reads now;
                for (std::string b, q; in.next(b, q); ) now.push_back({b, q});
                check(s == text || (now == got && in.ok() == ok), "the same reads packed and not: " + text.substr(0, 40));
                got = now;
                ok = in.ok();
            }
            return got;
        };
        struct Case { std::string text; Reads reads; bool ok; };
        for (const Case& c : std::vector<Case>{
                 {"@a x\nACGT\n+\nII#I\n\n@b\nNNA\n+b\n@>+", {{"ACGT", "II#I"}, {"NNA", "@>+"}}, true}, // a quality string may begin as a header does
                 {"@a\r\nAC\r\n+\r\nII\r\n", {{"AC", "II"}}, true},
                 {">a\nACG\nT\n\n>b\n>c x\nGG", {{"ACGT", ""}, {"", ""}, {"GG", ""}}, true},
                 {"@a\n\n+\n\n@b\nA\n+\nI\n", {{"", ""}, {"A", "I"}}, true},
                 {"@empty\n\n+\n", {{"", ""}}, true},
                 {"@a\nA\n+\nI\n>b\nA\n", {{"A", "I"}}, false},
                 {">a\nA\n@b\nA\n+\nI\n", {}, false},
                 {"", {}, true},
                 {"\n\n", {}, true},
                 {"@a\nACGT\n+\nIII\n", {}, false}, // a base without a quality
                 {"@a\nACGT\n+\nIIII\n@b\nACGT\n", {{"ACGT", "IIII"}}, false},
                 {"@a\nACGT\n-\nIIII\n", {}, false},
                 {"hello\n", {}, false}}) {
            bool ok = false;
            Reads got = reads_of(c.text, ok);
            if (!c.ok && got.size() > c.reads.size()) got.resize(c.reads.size());
            check(ok == c.ok && got == c.reads, "reads of " + c.text);
            ++n;
        }
        // One read of a BAM file on the other strand, one that is listed twice, one without qualities.
        auto number = [](auto x) { return std::string((const char*)&x, sizeof x); };
        auto record = [&](const std::string& bases, const std::string& q, uint16_t flag) {
            std::string s = number(int32_t(-1)) + number(int32_t(-1)) + std::string("\2\0\0\0", 4) + number(uint16_t(1)) + number(flag) + number(uint32_t(bases.size())) + std::string(12, '\0') + std::string("r\0", 2) + number(uint32_t(bases.size() << 4));
            const std::string codes = "=ACMGRSVTWYHKDBN";
            for (size_t i = 0; i < bases.size(); i += 2) s += (char)(codes.find(bases[i]) << 4 | (i + 1 < bases.size() ? codes.find(bases[i + 1]) : 0));
            return number(uint32_t(s.size() + q.size())) + s + q;
        };
        const std::string bam = std::string("BAM\1", 4) + number(uint32_t(3)) + "@HD" + number(uint32_t(1)) + number(uint32_t(3)) + std::string("c1\0", 3) + number(uint32_t(1000)) +
                                record("ACGTT", std::string("\1\2\3\4\5"), 0) + record("ACGTT", std::string("\1\2\3\4\5"), 16) + record("ACGTT", std::string("\1\2\3\4\5"), 256) + record("GGA", "\xff\xff\xff", 4);
        for (const size_t cut : {bam.size(), bam.size() - 1}) {
            bool ok = false;
            const Reads got = reads_of(bam.substr(0, cut), ok);
            check(ok == (cut == bam.size()) && got == (ok ? Reads{{"ACGTT", "\"#$%&"}, {"AACGT", "&%$#\""}, {"GGA", "III"}} : Reads{{"ACGTT", "\"#$%&"}, {"AACGT", "&%$#\""}}), "reads of a BAM file");
            ++n;
        }
    }
    std::filesystem::remove(kFile);
    std::cout << (failed ? "FAILED " + std::to_string(failed) + " of " : std::string("PASS all of ")) << n << "\n";
    return failed != 0;
}
