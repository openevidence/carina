#include "parent_rows.hpp"
#include "carina/carina_short_multik.hpp"
#include "carina/v10/types.hpp"
#include "carina/v10/hpc_seed.hpp"
#include "carina/v10/ovl_graph.hpp"
#include "carina/v10/string_graph.hpp"
#include "carina/v10/polish.hpp"
#include "carina/v10/kmer_spectrum.hpp"
#include "carina/v10/checkpoint.hpp"

#include <array>
#include <map>
#include <cassert>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace carina::v10;

// Runs the likeliest-read step on its own; returns whether it changed anything.
template <typename ContigT>
static uint64_t settle(std::vector<ContigT>& contigs, const carina_ext::PackedReadStore& reads, int n_threads, double err_rate = 0.002) {
    uint64_t bp = 0;
    std::vector<std::string> before;
    for (const auto& c : contigs) { bp += c.seq.size(); before.push_back(c.seq); }
    carina::v10::settle_on_likeliest_reads(contigs, reads, nullptr, carina::v10::count_read_kmers({&reads}, bp, err_rate, n_threads), err_rate, n_threads);
    uint64_t changed = 0;
    for (size_t i = 0; i < contigs.size(); ++i) changed += contigs[i].seq != before[i];
    return changed;
}

// Distances found along diagonals, by columns or by whichever is cheaper are those of the definition.
static bool test_edit_distance_is_exact() {
    std::mt19937_64 rng(3);
    detail::EditDistance distance;
    auto plain = [](const std::string& a, const std::string& b) {
        std::vector<int> above(b.size() + 1), here(b.size() + 1);
        for (size_t j = 0; j <= b.size(); ++j) above[j] = (int)j;
        for (size_t i = 1; i <= a.size(); ++i) {
            here[0] = (int)i;
            for (size_t j = 1; j <= b.size(); ++j) here[j] = std::min({above[j - 1] + (a[i - 1] != b[j - 1]), above[j] + 1, here[j - 1] + 1});
            above.swap(here);
        }
        return above[b.size()];
    };
    int wrong = 0, by_columns = 0;
    for (int t = 0; t < 4000; ++t) {
        const size_t len = rng() % (t % 4 == 3 ? 900 : 200);
        const uint64_t err = rng() % 60;
        std::string a, b;
        for (size_t i = 0; i < len; ++i) a += t % 4 == 1 ? "AG"[i % 2] : "ACGT"[rng() % 4];
        for (const char c : a) {
            const uint64_t u = rng() % 300;
            if (u < err) continue;                     // a base is missing,
            if (u < 2 * err) b += "ACGT"[rng() % 4];   // or one too many,
            b += u >= 300 - err ? "ACGT"[rng() % 4] : c; // or another one
        }
        if (t % 3 == 0) b.insert(rng() % (b.size() + 1), a.substr(0, rng() % 300)); // another number of copies
        const int want = plain(a, b);
        wrong += distance(a, b) != want || distance(b, a) != want || distance.by_columns(a, b) != want || distance.by_diagonals(a, b, INT64_MAX) != want;
        by_columns += distance.by_diagonals(a, b, (int64_t)((a.size() + 63) / 64 * b.size())) < 0;
    }
    const bool ok = wrong == 0 && by_columns > 400 && by_columns < 3600;
    std::cout << "[edit_distance] wrong=" << wrong << " of 4000, by columns=" << by_columns << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// The path found 64 cells at a time is that of the plain table, also if the table is computed in parts.
static bool test_edit_path_is_exact() {
    std::mt19937_64 rng(5);
    detail::EditDistance distance;
    detail::EditPath whole, in_parts(1);
    auto plain = [](const std::string& a, const std::string& b) {
        const size_t n = a.size(), m = b.size();
        std::vector<int> d((n + 1) * (m + 1));
        auto at = [&](size_t i, size_t j) -> int& { return d[i * (m + 1) + j]; };
        for (size_t i = 0; i <= n; ++i) for (size_t j = 0; j <= m; ++j) at(i, j) = i == 0 ? (int)j : j == 0 ? (int)i : std::min({at(i - 1, j - 1) + (a[i - 1] != b[j - 1]), at(i - 1, j) + 1, at(i, j - 1) + 1});
        std::string way;
        for (size_t i = n, j = m; i > 0 || j > 0; ) {
            if (i > 0 && j > 0 && at(i, j) == at(i - 1, j - 1) + (a[i - 1] != b[j - 1])) { way += '='; --i; --j; }
            else if (i > 0 && at(i, j) == at(i - 1, j) + 1) { way += '-'; --i; }
            else { way += '+'; --j; }
        }
        return way;
    };
    int wrong = 0;
    for (int t = 0; t < 3000; ++t) {
        const size_t len = t < 30 ? (size_t)t % 6 : rng() % (t % 5 == 4 ? 700 : 150);
        const uint64_t err = rng() % 60;
        std::string a, b;
        for (size_t i = 0; i < len; ++i) a += t % 4 == 1 ? "AG"[i % 2] : "ACGT"[rng() % 4];
        for (const char c : a) {
            const uint64_t u = rng() % 300;
            if (u < err) continue;
            if (u < 2 * err) b += "ACGT"[rng() % 4];
            b += u >= 300 - err ? "ACGT"[rng() % 4] : c;
        }
        if (t % 3 == 0) b.insert(rng() % (b.size() + 1), t % 2 ? a.substr(0, rng() % 300) : std::string(rng() % 500, 'A'));
        if (t % 7 == 0) std::swap(a, b);
        const std::string want = plain(a, b);
        for (auto* path : {&whole, &in_parts}) {
            std::string way;
            path->backwards(a, b, distance(a, b), [&](detail::EditPath::Step s) { way += "=-+"[s]; });
            wrong += way != want;
        }
    }
    std::cout << "[edit_path] wrong=" << wrong << " of 6000 -> " << (wrong == 0 ? "PASS" : "FAIL") << "\n";
    return wrong == 0;
}

// Reads that fit a diverged copy far worse than the place they come from (by more nats than e^x can hold) repair it.
static bool test_certain_reads_repair(const std::string& dir) {
    std::mt19937_64 rng(11);
    auto other_than = [&](std::initializer_list<char> no) { for (;;) { const char c = "ACGT"[rng() % 4]; if (std::find(no.begin(), no.end(), c) == no.end()) return c; } };
    std::string a = "A";
    while (a.size() < 30000) a += other_than({a.back()});
    std::string b = a, draft = a;
    for (size_t i = 30; i + 1 < b.size(); i += 60) b[i] = other_than({a[i - 1], a[i], a[i + 1]});
    for (size_t i : {15000, 15007, 15019}) draft[i] = other_than({a[i - 1], a[i], a[i + 1]});
    carina_ext::PackedReadStore reads;
    if (!reads.open_for_write(dir + "/certain_reads.2bit", true)) return false;
    uint64_t id = 1;
    for (const std::string* from : {&a, &b}) {
        for (size_t at = 0; at <= 6000; at += 500) {
            std::string r = from->substr(at, 24000);
            if (at % 1000) r = carina::revcomp_keep_n(r);
            auto h = carina_ext::fast_hash_seq128(r);
            h.h1 ^= (id++) * 0x9e3779b97f4a7c15ULL;
            reads.append_seq(r, 30.0f, 0u, false, h, 0u);
        }
    }
    if (!reads.finalize_and_mmap(false)) return false;
    std::vector<carina::v10::ContigRecord> contigs(2);
    contigs[0].seq = carina::canonicalize_contig(draft, false);
    contigs[1].seq = carina::canonicalize_contig(b, false);
    settle(contigs, reads, 2);
    const bool ok = contigs[0].seq == carina::canonicalize_contig(a, false) && contigs[1].seq == carina::canonicalize_contig(b, false);
    std::cout << "[certain_reads_repair] " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// The banded alignment of two run-length reads has the best score that a plain matrix finds in the same band.
static bool test_banded_alignment_is_optimal() {
    using carina_ext::PolGotohScratch;
    constexpr int kNone = -1000000;
    std::mt19937_64 rng(5);
    PolGotohScratch gs;
    int n = 0, wrong = 0;
    for (int round = 0; round < 4000; ++round) {
        const int la = 1 + (int)(rng() % 120), unit = 1 + (int)(rng() % 7), extra = 4 + (int)(rng() % 40);
        std::string a, b;
        std::vector<uint16_t> ar, br;
        for (int i = 0; i < la; ++i) {
            const bool copy = round % 3 == 0 && i >= unit; // an array of short copies
            a += copy ? a[(size_t)(i - unit)] : "ACGT"[rng() % 4];
            ar.push_back(copy ? ar[(size_t)(i - unit)] : (uint16_t)(1 + rng() % 4));
        }
        for (int i = 0; i < la; ++i) {
            if (rng() % 12 == 0) continue;
            for (int k = rng() % 12 == 0 ? 1 + (int)(rng() % 8) : 0; k > 0; --k) { b += "ACGT"[rng() % 4]; br.push_back(1); }
            b += rng() % 15 == 0 ? "ACGT"[rng() % 4] : a[(size_t)i];
            br.push_back(rng() % 8 == 0 ? (uint16_t)(1 + rng() % 4) : ar[(size_t)i]);
        }
        const int lb = (int)b.size();
        if (lb == 0) continue;
        int differ = la == lb ? 0 : la;
        if (la == lb) for (int i = 0; i < la; ++i) differ += a[(size_t)i] != b[(size_t)i];
        if (differ <= 3) continue; // taken without gaps
        std::vector<uint32_t> cigar;
        int n_match = 0, n_sub = 0, n_indel = 0;
        const bool ok = carina_ext::pol_banded_gotoh_rl(a.data(), ar.data(), la, b.data(), br.data(), lb, extra, cigar, n_match, n_sub, n_indel, gs);
        const int band = std::max(extra, std::abs(la - lb) + (std::max(la, lb) <= 24 ? 4 : 16));
        auto pair = [&](int i, int j) { return a[(size_t)i] == b[(size_t)j] ? 4 - std::min(2, std::abs((int)ar[(size_t)i] - (int)br[(size_t)j])) : PolGotohScratch::MIS; };
        std::vector<std::array<int, 3>> best((size_t)((la + 1) * (lb + 1)), {kNone, kNone, kNone}); // ends in a pair, a gap in b, a gap in a
        auto at = [&](int i, int j) -> std::array<int, 3>& { return best[(size_t)(i * (lb + 1) + j)]; };
        auto top = [](const std::array<int, 3>& x) { return std::max({x[0], x[1], x[2]}); };
        at(0, 0)[0] = 0;
        for (int i = 0; i <= la; ++i) for (int j = 0; j <= lb; ++j) {
            if (std::abs(j - i) > band) continue;
            if (i > 0 && j > 0) at(i, j)[0] = top(at(i - 1, j - 1)) + pair(i - 1, j - 1);
            if (i > 0) { const auto& x = at(i - 1, j); at(i, j)[1] = std::max(std::max(x[0], x[2]) + PolGotohScratch::GO, x[1] + PolGotohScratch::GE); }
            if (j > 0) { const auto& x = at(i, j - 1); at(i, j)[2] = std::max(std::max(x[0], x[1]) + PolGotohScratch::GO, x[2] + PolGotohScratch::GE); }
        }
        int i = 0, j = 0, score = 0, same = 0, other = 0, gaps = 0;
        for (const uint32_t c : cigar) {
            const int op = (int)(c & 3u), len = (int)(c >> 2);
            if (op == 0) for (int k = 0; k < len && i < la && j < lb; ++k, ++i, ++j) { score += pair(i, j); if (a[(size_t)i] == b[(size_t)j]) ++same; else ++other; }
            else { score += PolGotohScratch::GO + PolGotohScratch::GE * (len - 1); (op == 1 ? j : i) += len; gaps += len; }
        }
        ++n;
        wrong += !ok || i != la || j != lb || score != top(at(la, lb)) || same != n_match || other != n_sub || gaps != n_indel;
    }
    std::cout << "[banded_alignment_is_optimal] wrong=" << wrong << " of " << n << " -> " << (wrong == 0 && n > 3000 ? "PASS" : "FAIL") << "\n";
    return wrong == 0 && n > 3000;
}

// Where a contig begins or ends with what a single read shows, that goes as far as other reads do not confirm it. The rest stays, and so
// does all of a contig where the sample holds hardly more than one read of every place.
static bool test_unconfirmed_ends_are_cut(const std::string& dir) {
    bool good = true;
    for (const int others : {14, 0}) {
        std::mt19937_64 rng(11);
        std::string genome, wrong;
        while (genome.size() < 20000) genome += "ACGT"[rng() % 4];
        wrong = genome;
        for (const size_t p : {100u, 300u, 450u, 700u}) wrong[p] = "ACGT"[(std::string("ACGT").find(genome[p]) + 1) % 4];
        carina_ext::PackedReadStore reads;
        if (!reads.open_for_write(dir + "/ends.2bit", true)) return false;
        auto add = [&](const std::string& s) { reads.append_seq(s, 30.0f, 0u, false, carina_ext::fast_hash_seq128(s), 0u); };
        add(wrong.substr(0, 12000));
        if (others == 0) add(genome.substr(11000));
        for (int k = 0; k < others; ++k) add(genome.substr(800 + 10 * (size_t)k));
        if (!reads.finalize_and_mmap(false)) return false;
        std::vector<carina::v10::ContigRecord> contigs(1);
        contigs[0].seq = carina::canonicalize_contig(wrong, false);
        const auto support = carina::v10::count_read_kmers({&reads}, 20000, 0.002, 2);
        const uint64_t cut = carina::v10::cut_unconfirmed_ends(contigs, support, carina::v10::settle_on_likeliest_reads(contigs, reads, nullptr, support, 0.002, 2), 2);
        const std::string& s = contigs[0].seq;
        if (s.size() + cut != 20000) return false;
        const size_t at = std::min(genome.find(s), carina::revcomp(genome).find(s));
        const bool as_expected = others ? at != std::string::npos && s.size() >= 19200 && s.size() < 19300 : s == carina::canonicalize_contig(wrong, false);
        std::cout << "[unconfirmed_ends] beside " << others << " reads: " << s.size() << " bases of 20000 -> " << (as_expected ? "PASS" : "FAIL") << "\n";
        good &= as_expected;
    }
    return good;
}


static bool test_packed_read_store_mmap_vs_pread_bit_exact() {
    const auto td = std::filesystem::temp_directory_path();
    const std::string p_mm = (td / ("carina_test_mm_" + std::to_string(::getpid()) + ".2bit")).string();
    const std::string p_pr = (td / ("carina_test_pr_" + std::to_string(::getpid()) + ".2bit")).string();
    const std::string p_cp = (td / ("carina_test_cp_" + std::to_string(::getpid()) + ".2bit")).string();
    std::vector<std::string> seqs = {
        "ACGTTTTAAACCCGGGATTTTCCCGGGAACGTACGTTTAAA",
        std::string(600, 'A') + "CGTACGT" + std::string(400, 'G') + "TTAA",
        "TGCATGCAACGTTTTCCCGGGAAATTTCCCGGG",
    };
    carina_ext::PackedReadStore s_mm, s_pr;
    if (!s_mm.open_for_write(p_mm, true) || !s_pr.open_for_write(p_pr, true)) return false;
    s_pr.set_stream_threshold(1u); // Force pread streaming mode even on tiny store!
    for (size_t i = 0; i < seqs.size(); ++i) {
        std::vector<uint8_t> bytes;
        const uint32_t rle_len = carina_ext::pack_dna_2bit(seqs[i], bytes);
        std::vector<uint8_t> qcls(rle_len, 3u);
        for (uint32_t j = 0; j < rle_len; j += 7u) qcls[j] = (uint8_t)(j % 3u);
        const bool wq = carina_ext::pack_quality(qcls, bytes);
        const auto h = carina_ext::fast_hash_seq128(seqs[i]);
        s_mm.append_packed(bytes.data(), bytes.size(), (uint32_t)seqs[i].size(), rle_len, 30.0f, 0, false, h, 0, wq);
        s_pr.append_packed(bytes.data(), bytes.size(), (uint32_t)seqs[i].size(), rle_len, 30.0f, 0, false, h, 0, wq);
    }
    if (!s_mm.finalize_and_mmap(true) || !s_pr.finalize_and_mmap(true)) return false;
    if (s_mm.is_streaming() || !s_pr.is_streaming() || s_mm.size() != s_pr.size()) return false;
    for (uint32_t rid = 0; rid < s_mm.size(); ++rid) {
        if (!s_mm.same_seq_packed(rid, s_pr, rid) || !s_pr.same_seq_packed(rid, s_mm, rid)) return false;
        std::string a, b, ra, rb;
        s_mm.decode_seq(rid, a); s_pr.decode_seq(rid, b); if (a != b) return false;
        s_mm.decode_seq_rc(rid, ra); s_pr.decode_seq_rc(rid, rb); if (ra != rb) return false;
        carina::RLESeq ea, eb, rea, reb;
        s_mm.decode_rle(rid, ea); s_pr.decode_rle(rid, eb);
        if (ea.bases != eb.bases || ea.runs != eb.runs) return false;
        s_mm.decode_rle_rc(rid, rea); s_pr.decode_rle_rc(rid, reb);
        if (rea.bases != reb.bases || rea.runs != reb.runs) return false;
        for (bool rc : {false, true}) {
            const auto qa = s_mm.quality(rid, rc), qb = s_pr.quality(rid, rc);
            if (qa.n != qb.n || qa.bytes() != qb.bytes()) return false;
            for (size_t t = 0; t < qa.n; ++t) if (qa[t] != qb[t]) return false;
        }
    }
    carina_ext::PackedReadStore s_cp;
    if (!s_cp.open_for_write(p_cp, true)) return false;
    for (uint32_t rid = 0; rid < s_pr.size(); ++rid) s_cp.append_read(s_pr, rid);
    if (!s_cp.finalize_and_mmap(false)) return false;
    for (uint32_t rid = 0; rid < s_mm.size(); ++rid) {
        if (!s_cp.same_seq_packed(rid, s_mm, rid)) return false;
        const auto qa = s_mm.quality(rid, false), qc = s_cp.quality(rid, false);
        if (qa.n != qc.n || qa.bytes() != qc.bytes()) return false;
        for (size_t t = 0; t < qa.n; ++t) if (qa[t] != qc[t]) return false;
    }
    std::cout << "[test_packed_read_store_mmap_vs_pread_bit_exact] -> PASS\n";
    return true;
}

static bool test_shown_versions_kLongest48_and_bg_diff_mol_llr() {
    using namespace carina::v10::detail;
    // Construct a strand-asymmetric contig + molecules where:
    //  (a) a valid kLongest=48 homopolymer Difference has d.n=40, d.m=39 (33 <= d.m <= 48), which
    //      overflowed rc_sv_buf[32] in freeze_error_tables() and update_mol_llr() before the R2 fix;
    //  (b) each strand-+ molecule carries 20 background G5->G4 Difference observations, which
    //      update_mol_llr() previously dropped because kinds[kind].differences was swapped empty!
    struct FakeCtg { std::string seq; };
    std::string cseq(4000, 'C');
    const char pat[4] = {'A', 'C', 'G', 'T'};
    for (size_t i = 0; i < cseq.size(); ++i) cseq[i] = pat[(i * 7u + 3u) & 3u];
    cseq[398] = 'T'; cseq[399] = 'C';
    for (size_t i = 400; i < 438; ++i) cseq[i] = 'A';
    cseq[438] = 'G'; cseq[439] = 'T';
    for (int k = 0; k < 20; ++k) {
        size_t pos = 600u + (size_t)k * 100u;
        cseq[pos - 2] = 'C'; cseq[pos - 1] = 'A';
        for (size_t j = 0; j < 5; ++j) cseq[pos + j] = 'G';
        cseq[pos + 5] = 'T'; cseq[pos + 6] = 'C';
    }
    std::vector<FakeCtg> ctgs(1);
    ctgs[0].seq = cseq;

    VersionLaw::Place pl;
    pl.before = "CGATCGATCGATCA";
    pl.behind = "TCGATCGATCGATC";
    // True contig is GGGGG (v0); strand-+ molecules erroneously delete 1 G -> GGGG (v1) on every molecule!
    pl.versions = {"GGGGG", "GGGG"};
    pl.shown = {{0u, 0u, 24.0}, {1u, 0u, 24.0}};

    VersionLaw::Elsewhere ew;
    ew.every = 1.0;
    ew.depth = 48.0;
    ew.differences.resize(1);
    {
        uint32_t around = 0;
        for (size_t i = 0; i < cseq.size(); ++i) {
            if (i + (size_t)ReadErrors::kBeside < cseq.size()) around = ReadErrors::extend(around, cseq[i + (size_t)ReadErrors::kBeside]);
            if (i >= (size_t)ReadErrors::kBeside && i + (size_t)ReadErrors::kBeside < cseq.size()) ew.over.see(around, 48.0);
        }
    }

    const size_t n_mol = 48;
    std::vector<uint8_t> mol_tie(n_mol, 0u);
    for (size_t m = 0; m < 24; ++m) {
        const uint32_t mid_p = (uint32_t)m;
        const uint32_t mid_m = (uint32_t)(24 + m);
        const uint64_t mh_p = 0x10000ULL + (uint64_t)m;
        mol_tie[mid_m] = 1u;
        // Strand-+ molecules show erroneous GGGG (version 1); strand-- molecules show true GGGGG (version 0)
        pl.mol_obs.push_back({mid_p, 65535u, 1u, 0u});
        pl.mol_obs.push_back({mid_m, 65535u, 0u, 0u});
        // Long 39-bp Difference (33 <= d.m <= 48) exercising rc_sv_buf / rc_win_buf!
        Difference ld;
        ld.cid = 0; ld.at = 399; ld.n = 40; ld.m = 39;
        ld.mol_hash = mh_p; ld.mol_id = mid_p;
        ld.set_base(0, 'C');
        for (size_t j = 1; j < 38; ++j) ld.set_base(j, 'A');
        ld.set_base(38, 'G');
        ew.differences[0].push_back(ld);
        // 20 background G5->G4 diffs on strand-+ molecules (testing update_mol_llr reads canon_diffs!)
        for (int k = 0; k < 20; ++k) {
            Difference bd;
            bd.cid = 0; bd.at = (uint32_t)(600 + k * 100); bd.n = 5; bd.m = 4;
            bd.mol_hash = mh_p; bd.mol_id = mid_p;
            for (size_t j = 0; j < 4; ++j) bd.set_base(j, 'G');
            ew.differences[0].push_back(bd);
        }
    }
    std::vector<VersionLaw::Place> places = {pl};
    std::vector<VersionLaw::Elsewhere> kinds = {ew};
    VersionLaw law;
    law.judge(places, kinds, ctgs, 2, n_mol, mol_tie.data());
    // Must complete with zero ASan/UBSan stack overflow AND activate 2-strand pore model (|lp - lm| > 1.0)!
    ReadErrors::Scratch sc;
    const size_t b = (size_t)ReadErrors::kBeside;
    const std::string w_fwd = std::string(b, 'C') + "AGGGGGTC" + std::string(b, 'A');
    std::string w_rev(w_fwd.size(), 'A');
    for (size_t i = 0; i < w_fwd.size(); ++i) w_rev[i] = carina::comp_base(w_fwd[w_fwd.size() - 1u - i]);
    const double lp = law.errors[0].show(w_fwd, b + 1u, 5u, "GGGG", sc, -HUGE_VAL, nullptr);
    const double lm = law.errors[0].show(w_rev, b + 2u, 5u, "CCCC", sc, -HUGE_VAL, nullptr);
    const double asym = std::fabs(lp - lm);
    const bool ok = (places[0].right == 0u) && (asym > 1.0);
    std::cout << "[test_shown_versions_kLongest48_and_bg_diff_mol_llr] right="
              << places[0].right << " lp=" << lp << " lm=" << lm << " asym=" << asym
              << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// Votes that go through the shards on disk come back as they were, the lengths of runs learned from two shards at a time are those
// learned from all votes at once, and a shard that cannot be read is an error, never an empty one.
static bool test_polish_spill_is_exact_and_fails_closed() {
    using detail::VoteMap, detail::RangeVotes;
    constexpr size_t kTiles = 70;
    const auto shard_of = [](size_t tile) { return tile * detail::kPolShards / kTiles; };
    std::mt19937_64 rng(11);
    VoteMap all;
    const std::string dir = (std::filesystem::temp_directory_path() / ("carina_polvt_test_" + std::to_string((long)::getpid()))).string();
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    auto same = [](const VoteMap& a, const VoteMap& b) {
        auto of = [](const RangeVotes& v) {
            std::vector<uint64_t> all;
            for (const auto& s : v.spans) all.insert(all.end(), {s.first, s.last, s.weight});
            for (const auto& e : v.exceptions) all.insert(all.end(), {e.pos, e.run, e.code, e.weight});
            for (const auto& o : v.insertions.obs) all.insert(all.end(), {o.pos_key, o.tok_off, o.len, o.wq, o.first});
            all.insert(all.end(), v.insertions.bases.begin(), v.insertions.bases.end());
            all.insert(all.end(), v.insertions.runs.begin(), v.insertions.runs.end());
            return all;
        };
        return a.size() == b.size() && std::all_of(a.begin(), a.end(), [&](const auto& x) { return b.count(x.first) && of(x.second) == of(b.at(x.first)); });
    };
    bool exact = true, refused = false, learned = true, on_disk = false;
    {
        detail::PolSpillShards spill;
        spill.init(dir, true);
        on_disk = spill.active && std::filesystem::exists(spill.paths[0]);
        for (int part = 0; part < 3; ++part) for (size_t tile = 0; tile < kTiles; ++tile) { // several records of every tile
            RangeVotes v;
            v.spans.push_back({(uint16_t)part, (uint16_t)(100 + part), 16});
            for (uint16_t p = 0; p < 400; ++p) {
                const int length = 1 + (int)((p * 7 + tile) % 14), shown = std::max(1, length + (int)(rng() % 6) - 4);
                v.exceptions.push_back({p, (uint16_t)shown, (uint8_t)(p % 4), (uint8_t)(1 + rng() % 16)});
            }
            v.insertions.obs.push_back({tile, 0, 2, 16, (uint16_t)part});
            v.insertions.bases = {1, 2};
            v.insertions.runs = {(uint16_t)(3 + part), 4};
            std::vector<uint8_t> record;
            detail::PolSpillShards::put(record, tile, v);
            spill.append(shard_of(tile), record);
            auto& to = all[tile];
            to.spans.insert(to.spans.end(), v.spans.begin(), v.spans.end());
            to.exceptions.insert(to.exceptions.end(), v.exceptions.begin(), v.exceptions.end());
            for (auto o : v.insertions.obs) { o.tok_off += to.insertions.bases.size(); to.insertions.obs.push_back(o); }
            to.insertions.bases.insert(to.insertions.bases.end(), v.insertions.bases.begin(), v.insertions.bases.end());
            to.insertions.runs.insert(to.insertions.runs.end(), v.insertions.runs.begin(), v.insertions.runs.end());
        }
        VoteMap back, window;
        exact = spill.load_window(0, detail::kPolShards, back, false) && same(all, back);

        auto runs_of = [](const VoteMap& votes) {
            return [&votes](uint64_t block, const auto& wanted, const auto& visit) {
                std::map<uint16_t, std::map<int32_t, uint32_t>> shown;
                std::map<uint16_t, uint8_t> base;
                for (const auto& e : votes.at((size_t)block).exceptions) { shown[e.pos][e.run] += e.weight; base[e.pos] = e.code; }
                for (const auto& [pos, lengths] : shown) {
                    const uint64_t i = block * RunLengthModel::kBlock + pos;
                    if (!wanted(i)) continue;
                    std::vector<RunObservation> o;
                    for (const auto& [length, weight] : lengths) o.push_back({length, weight});
                    visit(i, base[pos], o, 1 + (int)((pos * 7 + block) % 14));
                }
            };
        };
        RunLengthModel at_once, by_shard;
        at_once.learn(kTiles, runs_of(all), 2);
        by_shard.learn_sharded(kTiles, detail::kPolShards, shard_of, [&](size_t from, size_t to) {
            if (!spill.load_window(from, to, window, false)) throw std::runtime_error("shard");
        }, runs_of(window), 2);
        for (uint8_t base = 0; base < 4; ++base) for (int a = 1; a < 20; ++a) for (int b = a + 1; b < 20; ++b) for (int now : {0, a, b}) {
            const std::vector<RunObservation> o{{a, 16u}, {b, 32u}};
            int64_t x = 0, y = 0;
            learned = learned && at_once.call(base, o, now, &x) == by_shard.call(base, o, now, &y) && x == y;
        }
        ::close(spill.fds[3]);
        spill.fds[3] = -1;
        refused = !spill.load_window(2, 4, window, false);
    }
    const bool gone = std::filesystem::is_empty(dir);
    std::filesystem::remove_all(dir);
    const bool ok = on_disk && exact && learned && refused && gone;
    std::cout << "[test_polish_spill_is_exact_and_fails_closed] disk=" << on_disk << " exact=" << exact << " learned=" << learned
              << " refused=" << refused << " gone=" << gone << " -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// A vector that says it is longer than its file is not read, and nothing is allocated for it.
static bool test_checkpoint_vector_is_bounded() {
    bool ok = true;
    for (const uint64_t n : {3ULL, 4ULL, 0x00FFFFFFFFFFFFFFULL, ~0ULL}) {
        const std::string path = (std::filesystem::temp_directory_path() / ("carina_ckpt_test_" + std::to_string((long)::getpid()))).string();
        FILE* fp = std::fopen(path.c_str(), "wb+");
        const std::array<uint32_t, 3> some{1, 2, 3};
        std::vector<uint32_t> v;
        ok = ok && fp && CkptIO::wr_pod(fp, n) && CkptIO::wr_pod(fp, some) && std::fseek(fp, 0, SEEK_SET) == 0
                && CkptIO::rd_vec(fp, v) == (n == 3) && v.size() == (n == 3 ? 3u : 0u);
        if (fp) std::fclose(fp);
        std::filesystem::remove(path);
    }
    std::cout << "[test_checkpoint_vector_is_bounded] -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

// The reads that the lesser strain needs grow with the depth of the greater one, also where exp(-depth) is no longer a double.
static bool test_majority_mean_grows_with_depth() {
    using carina_short::detail::truncated_poisson_majority_mean;
    bool ok = true;
    double before = 0.0;
    for (const double cov : {30.0, 60.0, 1000.0, 10000.0, 20000.0, 27000.0, 30000.0, 50000.0, 100000.0, 1000000.0}) {
        const double mean = truncated_poisson_majority_mean(cov, 0.005, 4e6);
        std::cout << "  majority_mean(" << cov << ")=" << mean << "\n";
        ok = ok && mean >= before;
        before = mean;
    }
    // What the sum from zero gave where it still could.
    for (const auto& [cov, mean] : {std::pair{30.0, 7.57958}, {60.0, 8.73895}, {1000.0, 39.3689}, {10000.0, 293.011}})
        ok = ok && std::abs(truncated_poisson_majority_mean(cov, 0.005, 4e6) / mean - 1.0) < 1e-5;
    ok = ok && truncated_poisson_majority_mean(50000.0, 0.005, 4e6) > 1300.0 && truncated_poisson_majority_mean(100000.0, 0.005, 4e6) > 2700.0;
    std::cout << "[test_majority_mean_grows_with_depth] -> " << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

int main(int argc, char** argv) {
    if (!test_majority_mean_grows_with_depth()) return 1;
    { const char* tmp = std::getenv("CARINA_TEST_TMP"); if (!test_unconfirmed_ends_are_cut(tmp && tmp[0] ? tmp : ".")) return 1; }
    if (!test_edit_distance_is_exact()) return 1;
    if (!test_edit_path_is_exact()) return 1;
    if (!test_banded_alignment_is_optimal()) return 1;
    { const char* tmp = std::getenv("CARINA_TEST_TMP"); if (!test_certain_reads_repair(tmp && tmp[0] ? tmp : ".")) return 1; }
    const bool check_post_fix = true; (void)argc; (void)argv;
    const char* env_tmp = std::getenv("CARINA_TEST_TMP");
    const std::string tdir = (env_tmp && env_tmp[0]) ? std::string(env_tmp) : ".";
    std::mt19937_64 rng(42);
    static const char B[4] = {'A', 'C', 'G', 'T'};

    // Build a 30 kb homopolymer-free contig C0 (RLE == raw).
    const int Lc = 30000;
    std::string c0;
    c0.reserve(Lc);
    char prev = 0;
    for (int i = 0; i < Lc; ++i) {
        char c;
        do { c = B[rng() & 3ULL]; } while (c == prev);
        c0.push_back(c);
        prev = c;
    }

    // Plant a single substitution error in the draft contig at pos = 3500 (not adjacent to identical base).
    const int err_pos = 3500;
    const char true_base = c0[err_pos];
    char bad_base = 0;
    for (int b = 0; b < 4; ++b) {
        if (B[b] != true_base && B[b] != c0[err_pos - 1] && B[b] != c0[err_pos + 1]) {
            bad_base = B[b];
            break;
        }
    }
    if (!(bad_base != 0)) { std::cerr << "assertion failed: " << "\n"; return 1; }
    std::string draft = c0;
    draft[err_pos] = bad_base;

    // Construct raw reads:
    //   read 0: backbone B covering draft[0..30000) fwd
    //   read 1: parent P contained in B at [0..30000) with cp1.rc = 0 (fwd)
    //   reads 2..17 (16 reads): 2-hop contained children u of P at [3200..3800) with cp0.rc = 1 (rc!)
    //     Each child is revcomp(c0[3200..3800)) with 1 distinct SNP every 35 bp (zero K=51 hits
    //     to draft -> forces layout-window K=19 fallback!), keeping true_base at err_pos = 3500,
    //     and 8 are on + strand / 8 on - strand (via distinct is_flipped flags in PackedReadStore).
    //     Branching on cumulative acc_rc == 1 instead of per-hop cp1.rc == 0 would misproject
    //     [3200, 3800) to [26200, 26800), missing err_pos by 23 kb.
    carina_ext::PackedReadStore store;
    const std::string p2b = tdir + "/test_cont.2bit";
    if (!(store.open_for_write(p2b, true))) { std::cerr << "assertion failed: " << "\n"; return 1; }
    auto add_read = [&](const std::string& seq, bool flipped) {
        carina::Hash128 h = carina_ext::fast_hash_seq128(seq);
        h.h1 ^= (uint64_t)store.meta.size() * 0x9e3779b97f4a7c15ULL;
        store.append_seq(seq, 30.0f, 0u, flipped, h, 0u);
    };
    add_read(draft, false); // 0: backbone B
    add_read(draft, false); // 1: parent P (same sequence, 1-hop)

    const int ub = 3200, ue = 3800, ul = ue - ub;
    const int n_kids = 16;
    for (int k = 0; k < n_kids; ++k) {
        std::string sub = c0.substr(ub, ul);
        // Scatter 1 SNP every 35 bp (different phase per read, avoiding err_pos-ub = 300)
        // so NO 51-mer matches draft while K=19 anchors easily match and consensus stays exact.
        for (int p = 10 + (k % 7) * 2; p < ul - 10; p += 35) {
            if (std::abs(p - (err_pos - ub)) <= 3) continue;
            for (int b = 0; b < 4; ++b) {
                if (B[b] != sub[p] && B[b] != sub[p - 1] && B[b] != sub[p + 1]) {
                    sub[p] = B[b];
                    break;
                }
            }
        }
        // Stored forward sequence of child u is revcomp(sub) so cp0.rc = 1!
        std::string u_seq = carina::revcomp_keep_n(sub);
        add_read(u_seq, (k & 1) != 0);
    }
    // Also include 8 2-hop contained reads covering [10200..10800) with cp0.rc=0, cp1.rc=1
    // (reverse case: parent P2 is rc(draft) at [0..30000), child u2 is fwd in P2 at [10200..10800)
    // -> maps to draft[19200..19800)!!).
    const int err_pos2 = 19500;
    const char true_base2 = c0[err_pos2];
    char bad_base2 = 0;
    for (int b = 0; b < 4; ++b) {
        if (B[b] != true_base2 && B[b] != c0[err_pos2 - 1] && B[b] != c0[err_pos2 + 1]) {
            bad_base2 = B[b];
            break;
        }
    }
    draft[err_pos2] = bad_base2;
    const uint32_t p2_id = (uint32_t)store.meta.size();
    add_read(carina::revcomp_keep_n(draft), false); // p2_id: parent P2, rc(draft) at [0..30000)
    // In P2 forward coords, draft[19200..19800) sits at [30000-19800, 30000-19200) = [10200, 10800)
    // with sequence revcomp(c0[19200..19800)).
    const uint32_t k2_start = (uint32_t)store.meta.size();
    for (int k = 0; k < n_kids; ++k) {
        std::string sub = c0.substr(19200, ul);
        for (int p = 10 + (k % 7) * 2; p < ul - 10; p += 35) {
            if (std::abs(p - (err_pos2 - 19200)) <= 3) continue;
            for (int b = 0; b < 4; ++b) {
                if (B[b] != sub[p] && B[b] != sub[p - 1] && B[b] != sub[p + 1]) {
                    sub[p] = B[b];
                    break;
                }
            }
        }
        // Stored forward sequence of child u2 matches P2 forward (cp0.rc = 0)!
        add_read(carina::revcomp_keep_n(sub), (k & 1) != 0);
    }
    if (!(store.finalize_and_mmap(false))) { std::cerr << "assertion failed: " << "\n"; return 1; }
    const uint32_t N = (uint32_t)store.size();

    OvlGraph og;
    og.n_reads = N;
    og.cont_parent.assign(N, {});
    og.is_contained.assign(N, 0u);
    og.is_contained[1] = 1u;
    og.cont_parent[1] = {0u, 0, Lc, 0u, {0, 0, 0}}; // P -> B (cp1.rc = 0)
    for (int k = 0; k < n_kids; ++k) {
        uint32_t uid = (uint32_t)(2 + k);
        og.is_contained[uid] = 1u;
        og.cont_parent[uid] = {1u, ub, ue, 1u, {0, 0, 0}}; // u -> P (cp0.rc = 1)
    }
    og.is_contained[p2_id] = 1u;
    og.cont_parent[p2_id] = {0u, 0, Lc, 1u, {0, 0, 0}}; // P2 -> B (cp1.rc = 1)
    for (int k = 0; k < n_kids; ++k) {
        uint32_t uid = k2_start + (uint32_t)k;
        og.is_contained[uid] = 1u;
        og.cont_parent[uid] = {p2_id, 10200, 10800, 0u, {0, 0, 0}}; // u2 -> P2 (cp0.rc = 0)
    }

    // Note: keep read 0 & 1 away from voting bad_base by setting raw_store? Actually only 2 reads
    // carry bad_base vs 16 kids carrying true_base -> 16/18 = 88.9% >= 2/3, flips cleanly!
    // Mark circular so terminal trimming and reverse-complement flipping stay inactive here.
    std::vector<carina::v10::ContigRecord> ctgs(1);
    ctgs[0].seq = draft;
    ctgs[0].is_circular = true; // prevents terminal trim and canonicalization flip
    std::vector<ContigLayout> lays(1);
    lays[0].reads.push_back(LayoutRead{0u, 0, Lc, 0u, 0u, {0, 0}});

    polish_contigs(ctgs, store, 4, 0.004, nullptr, &lays, &og);
    // Circular polishing preserves sequence up to canonical cyclic rotation.
    const std::string want_canon = carina::canonicalize_contig(c0, true);
    const std::string doubled = ctgs[0].seq + ctgs[0].seq;
    const bool exact_c0 = (ctgs[0].seq.size() == c0.size()) &&
                          (ctgs[0].seq == want_canon || doubled.find(c0) != std::string::npos);
    const bool ok1 = exact_c0 || (doubled.find(c0.substr(err_pos - 20, 41)) != std::string::npos);
    const bool ok2 = exact_c0 || (doubled.find(c0.substr(err_pos2 - 20, 41)) != std::string::npos);
    std::cout << "[cont_parent 2-hop RC] case1(cp0=1,cp1=0)=" << (ok1 ? "PASS" : "FAIL")
              << " case2(cp0=0,cp1=1)=" << (ok2 ? "PASS" : "FAIL")
              << " exact_30kb_match=" << (exact_c0 ? "PASS" : "FAIL") << "\n";

    // Also check HpcIndex::drop_sketch() guard when --post is passed.
    bool ok_drop = true;
    if (check_post_fix) {
        HpcIndex idx;
        std::vector<std::string> cs = {c0.substr(0, 1000)};
        idx.build_from_contigs(cs, 31, 17, 2);
        idx.drop_sketch();
        std::vector<HpcMin> mins;
        ok_drop = false;
        try {
            idx.extract_minimizers(cs[0], mins);
        } catch (const std::logic_error&) {
            ok_drop = true;
        }
        std::cout << "[HpcIndex drop_sketch guard] " << (ok_drop ? "PASS" : "FAIL") << "\n";
    }

    // Test Step 3 dead-end short-overlap bridge rescue (200 RLE exact 0-diff) across all 4 orientations!
    bool ok_short = true;
    if (check_post_fix) {
        std::string genome = c0.substr(0, 1800); // homopolymer-free 1800 bp
        // Left read covers [0..1000), right read covers [800..1800) -> exact 200-RLE overlap (< 300 main cutoff!)
        std::string Lfwd = genome.substr(0, 1000);
        std::string Rfwd = genome.substr(800, 1000);
        for (int fl = 0; fl < 2; ++fl) {
            for (int fr = 0; fr < 2; ++fr) {
                carina_ext::PackedReadStore ss;
                { bool _ok = ss.open_for_write(tdir + "/ts.2bit", true); if (!_ok) { std::cerr << "open_for_write failed\n"; return 1; } }
                std::string s0 = fl ? carina::revcomp_keep_n(Lfwd) : Lfwd;
                std::string s1 = fr ? carina::revcomp_keep_n(Rfwd) : Rfwd;
                // Add 2 copies of each (different hash) so K-mers have occ >= 2 (indexed by HpcIndex).
                for (int rep = 0; rep < 2; ++rep) {
                    auto h0 = carina_ext::fast_hash_seq128(s0); h0.h1 ^= rep;
                    auto h1 = carina_ext::fast_hash_seq128(s1); h1.h1 ^= rep;
                    ss.append_seq(s0, 30.0f, 0u, rep != 0, h0, 0u);
                    ss.append_seq(s1, 30.0f, 0u, rep != 0, h1, 0u);
                }
                if (!(ss.finalize_and_mmap(false))) { std::cerr << "assertion failed: " << "\n"; return 1; }
                auto og_s = discover_overlaps(ss, tdir + "/ts_tmp", 2, 0.0001);
                if (og_s.dovetails.size() != 1) {
                    std::cout << "  short-bridge fl=" << fl << " fr=" << fr << " FAIL n_dov=" << og_s.dovetails.size() << "\n";
                    ok_short = false;
                    continue;
                }
                const auto& oe = og_s.dovetails[0];
                const int ol = oe.u_end - oe.u_beg;
                std::string su = (oe.u == 0 || oe.u == 2) ? s0 : s1;
                std::string sv = (oe.v == 0 || oe.v == 2) ? s0 : s1;
                if (oe.rc()) sv = carina::revcomp_keep_n(sv);
                const bool match_ok = (ol == 200) &&
                    (oe.v_end - oe.v_beg == 200) &&
                    (su.substr(oe.u_beg, 200) == sv.substr(oe.v_beg, 200)) &&
                    (oe.u_suffix() ? (oe.u_end == 1000 && oe.v_beg == 0) : (oe.u_beg == 0 && oe.v_end == 1000));
                if (!match_ok) {
                    std::cout << "  short-bridge fl=" << fl << " fr=" << fr << " FAIL coords/seq\n";
                    ok_short = false;
                }
            }
        }
        std::cout << "[short-bridge 4-ori local index] " << (ok_short ? "PASS" : "FAIL") << "\n";
    }
    // Test base-space self-kmer POA: corrupt a 2-base homopolymer-rich VNTR (identical RLE
    // string "CTCTCT..."!) in a draft contig, provide 12 raw reads (6+ / 6-), and prove
    // polish_contigs restores exact base-space truth (plus verify diploid protection: a
    // second haplotype differing inside the same flanks retains its own allele!).
    bool ok_poa = true;
    {
        std::string left_flank = c0.substr(0, 600);
        std::string right_flank = c0.substr(600, 600);
        // True allele A & draft A (same RLE "CTCT..." of length 40, different raw run lengths!)
        // Identical RLE ("CTCT..." x 120 = 240 RLE tokens, 360 raw bp) with corrupted run lengths!
        std::string vntr_a, vntr_a_bad;
        for (int i = 0; i < 60; ++i) {
            vntr_a += (i % 3 == 0) ? "CCCCTT" : ((i % 3 == 1) ? "CCCTTT" : "CCTT");
            vntr_a_bad += "CTCT";
        }
        const std::string true_a = left_flank + vntr_a + right_flank;
        const std::string draft_a = left_flank + vntr_a_bad + right_flank;
        carina_ext::PackedReadStore ps;
        if (!(ps.open_for_write(tdir + "/poa_vntr.2bit", true))) { std::cerr << "assertion failed: " << "\n"; return 1; }
        for (int i = 0; i < 12; ++i) {
            std::string rs = (i & 1) ? carina::revcomp_keep_n(true_a) : true_a;
            auto h = carina_ext::fast_hash_seq128(rs);
            h.h1 ^= (uint64_t)i * 0x517cc1b727220a95ULL;
            ps.append_seq(rs, 30.0f, 0u, (i & 1) != 0, h, 0u);
        }
        if (!(ps.finalize_and_mmap(false))) { std::cerr << "assertion failed: " << "\n"; return 1; }
        std::vector<carina::v10::ContigRecord> pctgs(1);
        pctgs[0].seq = carina::canonicalize_contig(draft_a, false);
        pctgs[0].is_circular = false;
        std::vector<uint32_t> bc(12, 0u);
        std::vector<uint8_t> br(12, 255u);
        const uint64_t d2_chg = settle(pctgs, ps, 4);
        if (!(d2_chg > 0ULL)) { std::cerr << "assertion failed: " << "\n"; return 1; }
        const std::string want_a = carina::canonicalize_contig(true_a, false);
        ok_poa = (pctgs[0].seq == want_a);
        std::cout << "[base-space self-kmer POA VNTR] " << (ok_poa ? "PASS" : "FAIL")
                  << " (len=" << pctgs[0].seq.size() << " want=" << want_a.size() << ")\n";
    }
    // Helper: mutate base at pos so it differs from its immediate neighbors in both alleles
    // (guarantees a genuine HPC-space substitution, not a homopolymer merge).
    auto mutate_hpc_snp = [](std::string& s, size_t pos) {
        static const char B[4] = {'A','C','G','T'};
        char orig = s[pos];
        char L = (pos > 0) ? s[pos - 1] : 0;
        char R = (pos + 1 < s.size()) ? s[pos + 1] : 0;
        for (char c : B) {
            if (c != orig && c != L && c != R) { s[pos] = c; return; }
        }
        s[pos] = (orig == 'A') ? 'C' : 'A';
    };
    auto rand_hpfree = [](size_t len, uint64_t seed) {
        std::mt19937_64 g(seed);
        static const char B[4] = {'A','C','G','T'};
        std::string s(len, 'A');
        char prev = 0;
        for (size_t i = 0; i < len; ++i) {
            char c;
            do { c = B[g() & 3u]; } while (c == prev);
            s[i] = c; prev = c;
        }
        return s;
    };

    // Diploid gene-conversion protection probes: two allelic contigs differing by 20 SNPs
    // inside 300-bp core must never overwrite haplotype 1 with haplotype 2.
    bool ok_dip = true;
    {
        const std::string fl = rand_hpfree(600, 1001), fr = rand_hpfree(600, 1002);
        const std::string mid1 = rand_hpfree(300, 1003);
        std::string mid2 = mid1;
        for (int i = 0; i < 20; ++i) mutate_hpc_snp(mid2, 10 + (size_t)i * 14);
        const std::string hap1 = fl + mid1 + fr;
        const std::string hap2 = fl + mid2 + fr;
        std::string hap1_err = hap1;
        mutate_hpc_snp(hap1_err, 751);

        auto run_case = [&](const char* lbl, const std::string& d1,
                            int n_h1, uint32_t bc1, uint8_t bq1,
                            int n_h2, uint32_t bc2, uint8_t bq2, bool add_bg, bool flank_snp,
                            bool err_120bp_away) {
            std::string fl1 = fl, fl2 = fl;
            if (flank_snp) {
                fl1 = rand_hpfree(1000, 1101);
                fl2 = fl1;
                mutate_hpc_snp(fl2, 200);
            }
            const size_t fl_len = fl1.size();
            const std::string h1 = fl1 + mid1 + fr;
            const std::string h2 = fl2 + mid2 + fr;
            std::string draft1 = (d1 == hap1) ? h1 : (fl1 + d1.substr(600));
            if (err_120bp_away) mutate_hpc_snp(draft1, fl_len + 120);
            carina_ext::PackedReadStore rs;
            if (!rs.open_for_write(tdir + "/dip_poa.2bit", true)) { std::cerr << lbl << " open fail\n"; return false; }
            std::vector<uint32_t> bc; std::vector<uint8_t> bq;
            uint64_t seq_id = 1;
            auto add = [&](const std::string& s, bool flip, uint32_t c, uint8_t q) {
                std::string x = flip ? carina::revcomp_keep_n(s) : s;
                auto h = carina_ext::fast_hash_seq128(x);
                h.h1 ^= (seq_id++) * 0x517cc1b727220a95ULL;
                rs.append_seq(x, 30.0f, 0u, flip, h, 0u);
                bc.push_back(c); bq.push_back(q);
            };
            for (int i = 0; i < n_h1; ++i) add(h1, (i & 1) != 0, bc1, bq1);
            for (int i = 0; i < n_h2; ++i) add(h2, (i & 1) != 0, bc2, bq2);
            if (flank_snp) {
                // Solidify hap1's left flanking SNP without adding coverage over mid1.
                for (int i = 0; i < 10; ++i) add(fl1.substr(0, 600), (i & 1) != 0, 0u, 255u);
            }
            if (add_bg) {
                // Unrelated random background reads (NOT a deletion spanning the window!).
                for (int i = 0; i < 40; ++i) add(rand_hpfree(1200, 9000 + (uint64_t)i), (i & 1) != 0, UINT32_MAX, 128u);
            }
            if (!rs.finalize_and_mmap(false)) { std::cerr << lbl << " fin fail\n"; return false; }
            std::vector<carina::v10::ContigRecord> ctgs(2);
            ctgs[0].seq = carina::canonicalize_contig(draft1, false); ctgs[0].is_circular = false;
            ctgs[1].seq = carina::canonicalize_contig(h2, false); ctgs[1].is_circular = false;
            settle(ctgs, rs, 2);
            const std::string h1c = carina::canonicalize_contig(h1, false);
            const std::string h2c = carina::canonicalize_contig(h2, false);
            const bool h1_flipped = (carina::canonicalize_contig(draft1, false) != draft1);
            const std::string got = h1_flipped ? carina::revcomp_keep_n(ctgs[0].seq) : ctgs[0].seq;
            (void)h1c;
            int kept = 0;
            for (int i = 0; i < 20; ++i) {
                size_t p = fl_len + 10 + (size_t)i * 14;
                if (p < got.size() && got[p] == h1[p]) ++kept;
            }
            bool ok = (ctgs[0].seq != h2c && kept == 20);
            std::cout << "[" << lbl << "] kept_het=" << kept << "/20 eq_h2=" << (ctgs[0].seq == h2c)
                      << " -> " << (ok ? "PASS" : "FAIL") << "\n";
            return ok;
        };
        // Two reads that agree are no error, whatever all others show. (One may be: errors come in groups.)
        ok_dip &= run_case("poa_dip_2own_25sis", hap1_err, 2, 0u, 255u, 25, 1u, 255u, false, false, false);
        ok_dip &= run_case("poa_dip_10h1_14h2_ambig", hap1_err, 10, 0u, 128u, 14, 1u, 128u, false, false, false);
        ok_dip &= run_case("poa_dip_2x_true_het", hap1, 2, 0u, 128u, 16, 1u, 128u, true, true, false);
        ok_dip &= run_case("poa_dip_2x_true_het_with_err", hap1, 2, 0u, 128u, 16, 1u, 128u, true, true, true);
    }

    // In-shadow het SNP 12 bp from a 1-bp draft error, linked by a single flanking het SNP:
    // even when 18 hap2 reads outnumber 12 hap1 reads (and even when hap1 reads carry a stale
    // bc=1, bq=255 misassignment!), wide-flank HPC linkage keeps only hap1 reads, fixes the
    // draft error, and preserves the 12-bp-away het SNP.
    bool ok_shadow = true;
    for (int mode = 0; mode < 2; ++mode) {
        const std::string fl1 = rand_hpfree(1200, 3001);
        std::string fl2 = fl1;
        mutate_hpc_snp(fl2, 200); // flanking het SNP linking hap1 reads
        const std::string mid1 = rand_hpfree(400, 3002);
        std::string mid2 = mid1;
        mutate_hpc_snp(mid2, 200); // het SNP 12 bp from draft error (inside +/-30 bp shadow!)
        const std::string fr = rand_hpfree(1200, 3003);
        const std::string h1 = fl1 + mid1 + fr;
        const std::string h2 = fl2 + mid2 + fr;
        std::string d1 = h1;
        mutate_hpc_snp(d1, 1200 + 212); // 1-bp draft error 12 bp from mid1[200]
        carina_ext::PackedReadStore rs;
        if (!rs.open_for_write(tdir + "/shadow_poa.2bit", true)) return 1;
        std::vector<uint32_t> bc; std::vector<uint8_t> bq;
        uint64_t sid = 1;
        auto add = [&](const std::string& s, bool flip, uint32_t c, uint8_t q) {
            std::string x = flip ? carina::revcomp_keep_n(s) : s;
            auto h = carina_ext::fast_hash_seq128(x);
            h.h1 ^= (sid++) * 0x9e3779b97f4a7c15ULL;
            rs.append_seq(x, 30.0f, 0u, flip, h, 0u);
            bc.push_back(c); bq.push_back(q);
        };
        const uint32_t h1_bc = (mode == 0) ? 0u : 1u;
        const uint8_t h1_bq = (mode == 0) ? 128u : 255u;
        const uint8_t h2_bq = (mode == 0) ? 128u : 255u;
        for (int i = 0; i < 12; ++i) add(h1, (i & 1) != 0, h1_bc, h1_bq);
        for (int i = 0; i < 18; ++i) add(h2, (i & 1) != 0, 1u, h2_bq);
        if (!rs.finalize_and_mmap(false)) return 1;
        std::vector<carina::v10::ContigRecord> ctgs(2);
        ctgs[0].seq = carina::canonicalize_contig(d1, false); ctgs[0].is_circular = false;
        ctgs[1].seq = carina::canonicalize_contig(h2, false); ctgs[1].is_circular = false;
        settle(ctgs, rs, 2);
        const std::string want = carina::canonicalize_contig(h1, false);
        const bool ok = (ctgs[0].seq == want);
        std::cout << (mode == 0 ? "[poa_in_shadow_het_12bp_tied] " : "[poa_in_shadow_het_12bp_stale_bc] ")
                  << "exact_truth=" << ok << " -> " << (ok ? "PASS" : "FAIL") << "\n";
        ok_shadow &= ok;
    }

    // Same-contig 3-kb duplication separated by 4-kb unique spacer with NO Round-0 hints:
    // copy 1 has a 1-bp draft error 15 bp from a copy-specific PSV; 20 copy-2 reads extend
    // into the spacer/right flank and outnumber 12 copy-1 reads, yet separate left/right
    // HPC flank linkage excludes all copy-2 reads cleanly.
    bool ok_same_dup = true;
    {
        const std::string flank_l = rand_hpfree(600, 2000);
        const std::string copy1 = rand_hpfree(3000, 2001);
        std::string copy2 = copy1;
        const size_t psv_off = 1500;
        mutate_hpc_snp(copy2, psv_off);
        std::string copy1_err = copy1;
        mutate_hpc_snp(copy1_err, psv_off + 15);
        const std::string spacer = rand_hpfree(4000, 2002);
        const std::string flank_r = rand_hpfree(600, 2003);
        const std::string ctg_draft = flank_l + copy1_err + spacer + copy2 + flank_r;
        const std::string ctg_true = flank_l + copy1 + spacer + copy2 + flank_r;
        carina_ext::PackedReadStore rs;
        if (!rs.open_for_write(tdir + "/same_dup.2bit", true)) return 1;
        std::vector<uint32_t> bc; std::vector<uint8_t> bq;
        uint64_t sid = 1;
        auto add_r = [&](const std::string& s, bool flip) {
            std::string x = flip ? carina::revcomp_keep_n(s) : s;
            auto h = carina_ext::fast_hash_seq128(x);
            h.h1 ^= (sid++) * 0x9e3779b97f4a7c15ULL;
            rs.append_seq(x, 30.0f, 0u, flip, h, 0u);
            bc.push_back(0u); bq.push_back(255u);
        };
        const std::string r_c1 = flank_l + copy1 + spacer.substr(0, 600);
        const std::string r_c2 = spacer.substr(3400, 600) + copy2 + flank_r;
        for (int i = 0; i < 12; ++i) add_r(r_c1, (i & 1) != 0);
        for (int i = 0; i < 20; ++i) add_r(r_c2, (i & 1) != 0);
        if (!rs.finalize_and_mmap(false)) return 1;
        std::vector<carina::v10::ContigRecord> ctgs(1);
        ctgs[0].seq = carina::canonicalize_contig(ctg_draft, false); ctgs[0].is_circular = false;
        settle(ctgs, rs, 2, 0.002);
        const std::string want = carina::canonicalize_contig(ctg_true, false);
        ok_same_dup = (ctgs[0].seq == want);
        std::cout << "[poa_same_contig_dup_flank] exact_truth=" << ok_same_dup
                  << " -> " << (ok_same_dup ? "PASS" : "FAIL") << "\n";
    }

    // Pass-0 canonicalize_contig flip + Pass-1 second window (no stale Round-0 coordinates):
    // repairing error 1 near a terminus flips canonical strand; pass 1 rebuilds flanks on the
    // flipped contig and still resolves error 2 (placed adjacent so pass 0 trims its flank).
    bool ok_flip2 = true;
    {
        std::string truth = rand_hpfree(2000, 4001);
        truth[150] = 'A'; truth[151] = 'C';
        truth[2000 - 151] = 'G'; truth[2000 - 152] = 'C';
        // Make prefix identical to revcomp(suffix) for first 149 bp using unique HP-free DNA.
        const std::string pfx = rand_hpfree(149, 4002);
        const std::string sfx = carina::revcomp_keep_n(pfx);
        truth.replace(0, 149, pfx);
        truth.replace(2000 - 149, 149, sfx);
        truth[149] = (truth[148] == 'A') ? 'C' : 'A';
        truth[1999 - 149] = (truth[149] == 'A') ? 'T' : 'G'; // matches revcomp at 149
        truth[150] = 'A';
        truth[1999 - 150] = 'G'; // revcomp(truth)[150] = 'C' > 'A', so truth is canonical forward
        std::string draft = truth;
        draft[150] = 'T'; // draft[150] = 'T' > revcomp(draft)[150] = 'C', so draft flips on canonicalize!
        mutate_hpc_snp(draft, 520); // second error nearby
        carina_ext::PackedReadStore rs;
        if (!rs.open_for_write(tdir + "/flip2.2bit", true)) return 1;
        std::vector<uint32_t> bc; std::vector<uint8_t> bq;
        uint64_t sid = 1;
        for (int i = 0; i < 10; ++i) {
            std::string x = (i & 1) ? carina::revcomp_keep_n(truth) : truth;
            auto h = carina_ext::fast_hash_seq128(x);
            h.h1 ^= (sid++) * 0x517cc1b727220a95ULL;
            rs.append_seq(x, 30.0f, 0u, (i & 1) != 0, h, 0u);
            bc.push_back(0u); bq.push_back(255u);
        }
        if (!rs.finalize_and_mmap(false)) return 1;
        std::vector<carina::v10::ContigRecord> ctgs(1);
        ctgs[0].seq = carina::canonicalize_contig(draft, false); ctgs[0].is_circular = false;
        settle(ctgs, rs, 2, 0.002);
        const std::string want = carina::canonicalize_contig(truth, false);
        const bool did_flip_before = (carina::canonicalize_contig(draft, false) != draft);
        ok_flip2 = (did_flip_before && ctgs[0].seq == want);
        std::cout << "[poa_pass0_flip_pass1] exact_truth=" << ok_flip2
                  << " -> " << (ok_flip2 ? "PASS" : "FAIL") << "\n";
    }

    // Ultra-low coverage monotonicity: at h_cov = 0.032, err_rate = 0.05, the cancelled
    // posterior-odds rule must stay at max_bad_c = 0 (never flipping back to c<=1 and
    // overwriting a 1x-covered true allele with 6 sister reads).
    bool ok_lowcov = true;
    {
        const std::string core_t = rand_hpfree(1500, 5001);
        std::string core_s = core_t;
        for (int i = 0; i < 6; ++i) mutate_hpc_snp(core_s, 620 + (size_t)i * 20);
        // Huge unrelated contig so total_raw_bases / tot_ctg_bp ~= 0.032.
        const std::string pad_ctg = rand_hpfree(330000, 5002);
        carina_ext::PackedReadStore rs;
        if (!rs.open_for_write(tdir + "/lowcov.2bit", true)) return 1;
        std::vector<uint32_t> bc; std::vector<uint8_t> bq;
        uint64_t sid = 1;
        auto add = [&](const std::string& s) {
            auto h = carina_ext::fast_hash_seq128(s);
            h.h1 ^= (sid++) * 0x9e3779b97f4a7c15ULL;
            rs.append_seq(s, 30.0f, 0u, false, h, 0u);
            bc.push_back(UINT32_MAX); bq.push_back(128u);
        };
        add(core_t); // 1x true allele (c == 1)
        for (int i = 0; i < 6; ++i) add(core_s); // 6x sister allele (total ~10.5 kb / 331.5 kb = 0.0317)
        if (!rs.finalize_and_mmap(false)) return 1;
        std::vector<carina::v10::ContigRecord> ctgs(2);
        const std::string init0 = carina::canonicalize_contig(core_t, false);
        ctgs[0].seq = init0; ctgs[0].is_circular = false;
        ctgs[1].seq = pad_ctg; ctgs[1].is_circular = false;
        settle(ctgs, rs, 2, 0.05);
        ok_lowcov = (ctgs[0].seq == init0);
        std::cout << "[poa_low_cov_monotone] h_cov=0.032 preserved=" << ok_lowcov
                  << " -> " << (ok_lowcov ? "PASS" : "FAIL") << "\n";
    }

    // 3-way tie posterior clamp: when bc != cid and bq = 85 (P = 1/3 on contig 2), the
    // non-best contig must get pq = min(85, 170) = 85, NOT 170 (which would give 10 reads
    // from a third contig 2x the weight of 14 reads whose best contig is cid=0!).
    bool ok_tie3 = true;
    {
        const std::string fl = rand_hpfree(600, 6001), fr = rand_hpfree(600, 6002);
        const std::string mid1 = rand_hpfree(300, 6003);
        std::string mid2 = mid1;
        mutate_hpc_snp(mid2, 150);
        const std::string h1 = fl + mid1 + fr;
        const std::string h2 = fl + mid2 + fr;
        std::string d1 = h1;
        mutate_hpc_snp(d1, 600 + 162); // 1-bp draft error 12 bp from het mid1[150]
        carina_ext::PackedReadStore rs;
        if (!rs.open_for_write(tdir + "/tie3.2bit", true)) return 1;
        std::vector<uint32_t> bc; std::vector<uint8_t> bq;
        uint64_t sid = 1;
        auto add = [&](const std::string& s, bool flip, uint32_t c, uint8_t q) {
            std::string x = flip ? carina::revcomp_keep_n(s) : s;
            auto h = carina_ext::fast_hash_seq128(x);
            h.h1 ^= (sid++) * 0x517cc1b727220a95ULL;
            rs.append_seq(x, 30.0f, 0u, flip, h, 0u);
            bc.push_back(c); bq.push_back(q);
        };
        for (int i = 0; i < 14; ++i) add(h1, (i & 1) != 0, 0u, 85u);
        for (int i = 0; i < 10; ++i) add(h2, (i & 1) != 0, 2u, 85u);
        if (!rs.finalize_and_mmap(false)) return 1;
        std::vector<carina::v10::ContigRecord> ctgs(3);
        ctgs[0].seq = carina::canonicalize_contig(d1, false); ctgs[0].is_circular = false;
        ctgs[1].seq = carina::canonicalize_contig(h2, false); ctgs[1].is_circular = false;
        ctgs[2].seq = rand_hpfree(1500, 6009); ctgs[2].is_circular = false;
        settle(ctgs, rs, 2, 0.002);
        const std::string want = carina::canonicalize_contig(h1, false);
        ok_tie3 = (ctgs[0].seq == want);
        std::cout << "[poa_3way_tie_weight] exact_truth=" << ok_tie3
                  << " -> " << (ok_tie3 ? "PASS" : "FAIL") << "\n";
    }

    // Per-read flank-linkage invariance (no window-count cliff at K=4): 40-kb diploid locus
    // with left SNP at -6 kb, right SNP at +17.5 kb (beyond kFlankLink=16384), and an in-shadow
    // het 12 bp from a 1-bp draft error. Short-left H2 reads start at -3 kb (other_strong=1)
    // and never reach the -6 kb SNP, so they stay unlinked and dropped for every K in {0,1,3,4,8}.
    bool ok_per_read = true;
    {
        const std::string h1 = rand_hpfree(40000, 7001);
        std::string h2 = h1;
        mutate_hpc_snp(h2, 14000); // left SNP at -6 kb
        mutate_hpc_snp(h2, 37500); // right SNP at +17.5 kb (> kFlankLink)
        mutate_hpc_snp(h2, 19988); // in-shadow het 12 bp from error
        std::string d1 = h1;
        mutate_hpc_snp(d1, 20000); // 1-bp draft error
        const std::string want = carina::canonicalize_contig(h1, false);
        const int ks[5] = {0, 1, 3, 4, 8};
        for (int K : ks) {
            carina_ext::PackedReadStore rs;
            if (!rs.open_for_write(tdir + "/per_read_" + std::to_string(K) + ".2bit", true)) return 1;
            std::vector<uint32_t> bc; std::vector<uint8_t> bq;
            uint64_t sid = 1;
            auto add = [&](const std::string& s, bool flip, uint32_t c, uint8_t q) {
                std::string x = flip ? carina::revcomp_keep_n(s) : s;
                auto h = carina_ext::fast_hash_seq128(x);
                h.h1 ^= (sid++) * 0x517cc1b727220a95ULL;
                rs.append_seq(x, 30.0f, 0u, flip, h, 0u);
                bc.push_back(c); bq.push_back(q);
            };
            const std::string r_h1 = h1.substr(11000, 28000);
            const std::string r_h2_short = h2.substr(17000, 22000);
            const std::string r_h2_long = h2.substr(11000, 28000);
            for (int i = 0; i < 8; ++i) add(r_h1, (i & 1) != 0, 0u, 255u);
            for (int i = 0; i < 12; ++i) add(r_h2_short, (i & 1) != 0, 1u, 255u);
            for (int i = 0; i < K; ++i) add(r_h2_long, (i & 1) != 0, 1u, 255u);
            // Solidify the -6 kb alt SNP in cbf_hpc even when K is small (1 or 3).
            if (K > 0 && K < 3) {
                for (int i = 0; i < 4; ++i) add(h2.substr(13500, 1000), (i & 1) != 0, 1u, 255u);
            }
            if (!rs.finalize_and_mmap(false)) return 1;
            std::vector<carina::v10::ContigRecord> ctgs(2);
            ctgs[0].seq = carina::canonicalize_contig(d1, false); ctgs[0].is_circular = false;
            ctgs[1].seq = carina::canonicalize_contig(h2, false); ctgs[1].is_circular = false;
            settle(ctgs, rs, 2, 0.002);
            const bool ok_k = (ctgs[0].seq == want);
            if (!ok_k) {
                std::cout << "  [poa_per_read_link_no_cliff] K=" << K << " FAIL\n";
                ok_per_read = false;
            }
        }
        std::cout << "[poa_per_read_link_no_cliff] K={0,1,3,4,8} -> " << (ok_per_read ? "PASS" : "FAIL") << "\n";
    }

    // Per-read uniform weight for linked reads: 12 linked H1 reads (bc=0, bq=128) receive weight
    // 1.0 (total 12.0), beating 8 unlinked H2 reads (bc=0, bq=200, weight 0.784, total 6.27).
    // Without per-read uniform weighting, 12*0.502=6.02 < 6.27 would flip the in-shadow het.
    bool ok_unif = true;
    {
        const std::string h1 = rand_hpfree(6000, 7201);
        std::string h2 = h1;
        mutate_hpc_snp(h2, 1000); // flanking SNP at -2 kb
        mutate_hpc_snp(h2, 2988); // in-shadow het 12 bp from error
        std::string d1 = h1;
        mutate_hpc_snp(d1, 3000); // 1-bp draft error
        carina_ext::PackedReadStore rs;
        if (!rs.open_for_write(tdir + "/unif_wt.2bit", true)) return 1;
        std::vector<uint32_t> bc; std::vector<uint8_t> bq;
        uint64_t sid = 1;
        auto add = [&](const std::string& s, bool flip, uint32_t c, uint8_t q) {
            std::string x = flip ? carina::revcomp_keep_n(s) : s;
            auto h = carina_ext::fast_hash_seq128(x);
            h.h1 ^= (sid++) * 0x517cc1b727220a95ULL;
            rs.append_seq(x, 30.0f, 0u, flip, h, 0u);
            bc.push_back(c); bq.push_back(q);
        };
        for (int i = 0; i < 12; ++i) add(h1.substr(500, 5000), (i & 1) != 0, 0u, 128u);
        for (int i = 0; i < 8; ++i) add(h2.substr(2000, 3500), (i & 1) != 0, 0u, 200u);
        for (int i = 0; i < 6; ++i) add(h2.substr(500, 5000), (i & 1) != 0, 1u, 255u);
        if (!rs.finalize_and_mmap(false)) return 1;
        std::vector<carina::v10::ContigRecord> ctgs(2);
        ctgs[0].seq = carina::canonicalize_contig(d1, false); ctgs[0].is_circular = false;
        ctgs[1].seq = carina::canonicalize_contig(h2, false); ctgs[1].is_circular = false;
        settle(ctgs, rs, 2, 0.002);
        const std::string want = carina::canonicalize_contig(h1, false);
        ok_unif = (ctgs[0].seq == want);
        std::cout << "[poa_uniform_weight_linked] exact_truth=" << ok_unif
                  << " -> " << (ok_unif ? "PASS" : "FAIL") << "\n";
    }

    // Contig reverse-complement symmetry: left SNP at -10 kb, right SNP at +2 kb,
    // in-shadow het 12 bp from draft error. Long H2 reads span both SNPs; right-linked H1
    // reads span [-4 kb, +10 kb]. Must produce identical exact truth on both forward and RC
    // contig orientations (both stale-bc and uniform-weight modes).
    bool ok_rc_sym = true;
    {
        auto rseq = [](size_t len, uint64_t seed) {
            std::mt19937_64 g(seed);
            static const char B[4] = {'A','C','G','T'};
            std::string s(len, 'A');
            for (size_t i = 0; i < len; ++i) s[i] = B[g() & 3u];
            return s;
        };
        auto mut1 = [](char c) -> char { return (c == 'A') ? 'C' : (c == 'C' ? 'G' : (c == 'G' ? 'T' : 'A')); };
        const size_t L = 40000, mid = 20000;
        const std::string h1 = rseq(L, 7101);
        std::string h2 = h1;
        h2[mid - 10000] = mut1(h2[mid - 10000]);
        h2[mid + 2000] = mut1(h2[mid + 2000]);
        h2[mid] = mut1(h2[mid]);
        std::string draft = h1;
        draft[mid + 12] = mut1(draft[mid + 12]);
        for (int mode = 0; mode < 2; ++mode) {
            for (int rev_ctg = 0; rev_ctg < 2; ++rev_ctg) {
                carina_ext::PackedReadStore rs;
                if (!rs.open_for_write(tdir + "/rc_sym.2bit", true)) return 1;
                std::vector<uint32_t> bc; std::vector<uint8_t> bq;
                uint64_t sid = 1;
                auto add = [&](const std::string& sub, uint32_t c, uint8_t q) {
                    std::string x = rev_ctg ? carina::revcomp_keep_n(sub) : sub;
                    auto h = carina_ext::fast_hash_seq128(x);
                    h.h1 ^= (sid++) * 0x9e3779b97f4a7c15ULL;
                    rs.append_seq(x, 30.0f, 0u, false, h, 0u);
                    bc.push_back(c); bq.push_back(q);
                };
                // 6x solidifying background flanks
                for (int i = 0; i < 6; ++i) {
                    add(h1.substr(mid - 15000, 14000), 0u, 255u);
                    add(h1.substr(mid + 1000, 14000), 0u, 255u);
                    add(h2.substr(mid - 15000, 14000), 1u, 255u);
                    add(h2.substr(mid + 1000, 14000), 1u, 255u);
                }
                // 8 long H2 reads spanning both SNPs [-12k, +12k]
                for (int i = 0; i < 8; ++i) add(h2.substr(mid - 12000, 24000), 1u, 255u);
                // 12 right-linked H1 reads [-4k, +10k]
                if (mode == 0) {
                    for (int i = 0; i < 12; ++i) add(h1.substr(mid - 4000, 14000), 1u, 255u);
                } else {
                    for (int i = 0; i < 12; ++i) add(h1.substr(mid - 4000, 14000), 0u, 128u);
                    for (int i = 0; i < 8; ++i) add(h2.substr(mid - 1500, 3000), 0u, 200u);
                }
                if (!rs.finalize_and_mmap(false)) return 1;
                std::vector<carina::v10::ContigRecord> ctgs(2);
                const std::string d_in = rev_ctg ? carina::revcomp_keep_n(draft) : draft;
                const std::string h1_in = rev_ctg ? carina::revcomp_keep_n(h1) : h1;
                ctgs[0].seq = d_in; ctgs[0].is_circular = false;
                ctgs[1].seq = h2; ctgs[1].is_circular = false;
                settle(ctgs, rs, 2);
                const std::string want = carina::canonicalize_contig(h1_in, false);
                const std::string got = carina::canonicalize_contig(ctgs[0].seq, false);
                bool ok = (got == want);
                ok_rc_sym &= ok;
                std::cout << "[poa_rc_symmetry mode=" << mode << " rev=" << rev_ctg << "] "
                          << (ok ? "PASS" : "FAIL") << "\n";
            }
        }
    }

    // Third-copy decoy: 20 short reads of the sister haplotype cover the place and its heterozygous base but not the
    // base 6 kb away that tells the haplotypes apart, so on either side of the place they fit both contigs. They are
    // fully explained by the sister contig and must not outvote the 8 own reads, with or without reads of a third copy.
    bool ok_decoy = true;
    {
        auto rseq = [](size_t len, uint64_t seed) {
            std::mt19937_64 g(seed);
            static const char B[4] = {'A','C','G','T'};
            std::string s(len, 'A');
            for (size_t i = 0; i < len; ++i) s[i] = B[g() & 3u];
            return s;
        };
        const size_t L = 40000, mid = 20000;
        const std::string h1 = rseq(L, 7201);
        std::string h2 = h1;
        for (size_t p : {mid - 6000, mid + 17500, mid}) mutate_hpc_snp(h2, p);
        std::string h3 = h1;
        mutate_hpc_snp(h3, mid - 1500);
        std::string draft = h1;
        mutate_hpc_snp(draft, mid + 12);
        for (int nd : {0, 1, 3, 8}) {
            carina_ext::PackedReadStore rs;
            if (!rs.open_for_write(tdir + "/decoy.2bit", true)) return 1;
            std::vector<uint32_t> bc; std::vector<uint8_t> bq;
            uint64_t sid = 1;
            auto add = [&](const std::string& sub, uint32_t c, uint8_t q) {
                auto h = carina_ext::fast_hash_seq128(sub);
                h.h1 ^= (sid++) * 0x517cc1b727220a95ULL;
                rs.append_seq(sub, 30.0f, 0u, false, h, 0u);
                bc.push_back(c); bq.push_back(q);
            };
            for (int i = 0; i < 4; ++i) {
                add(h1.substr(mid - 15000, 14000), 0u, 255u);
                add(h1.substr(mid + 1000, 14000), 0u, 255u);
                add(h2.substr(mid - 15000, 14000), 1u, 255u);
                add(h3.substr(mid - 2500, 2000), 2u, 255u);
            }
            for (int i = 0; i < 8; ++i) add(h1.substr(mid - 8000, 10000), 0u, 255u);
            for (int i = 0; i < 4; ++i) add(h2.substr(mid - 8000, 10000), 1u, 255u);
            for (int i = 0; i < 20; ++i) add(h2.substr(mid - 3000, 5000), 1u, 255u);
            for (int i = 0; i < nd; ++i) add(h3.substr(mid - 2500, 4500), 2u, 255u);
            if (!rs.finalize_and_mmap(false)) return 1;
            std::vector<carina::v10::ContigRecord> ctgs(3);
            ctgs[0].seq = draft; ctgs[0].is_circular = false;
            ctgs[1].seq = h2; ctgs[1].is_circular = false;
            ctgs[2].seq = h3; ctgs[2].is_circular = false;
            settle(ctgs, rs, 2);
            bool ok = (carina::canonicalize_contig(ctgs[0].seq, false) == carina::canonicalize_contig(h1, false));
            ok_decoy &= ok;
            std::cout << "[poa_third_copy_decoy nd=" << nd << "] " << (ok ? "PASS" : "FAIL") << "\n";
        }
    }

    // Right-flank budget max() guard (both omission of max and side-threshold-only variants):
    // (a) With ovl_bad_r > 0 and partial left misses (10 <= 15), max(max_miss - hpc_miss, trip_thr_r)
    //     keeps the right scan budget >= trip_thr_r so a right-flank SNP still records r_trip.
    // (b) With a 10-bp draft insertion on the left (ovl_bad_l = 40 vs 30 read misses), the right
    //     scan budget max_miss - hpc_miss = 25 > trip_thr_r = 15 lets a full 31-miss right SNP
    //     push total misses past max_miss and reject the opposite-haplotype read.
    bool ok_rbud = true;
    {
        auto orient_mid = [](const std::string& seq, const std::string& anchor) -> std::string {
            if (seq.find(anchor) != std::string::npos) return seq;
            return carina::revcomp_keep_n(seq);
        };
        // (a) omission of max(..., trip_thr_r)
        {
            const size_t L = 12000, mid = 6000;
            const std::string h1 = rand_hpfree(L, 8101);
            std::string h2 = h1;
            mutate_hpc_snp(h2, mid - 2000); // left SNP clipped to ~11 31-mers in h2_test reads
            mutate_hpc_snp(h2, mid);        // in-shadow het
            mutate_hpc_snp(h2, mid + 2000); // right SNP (31 misses)
            std::string draft = h1;
            mutate_hpc_snp(draft, mid + 12);   // target error
            mutate_hpc_snp(draft, mid + 1000); // right draft error #1 (ovl_bad_r += 31)
            mutate_hpc_snp(draft, mid + 1500); // right draft error #2 (ovl_bad_r += 31)
            carina_ext::PackedReadStore rs;
            if (!rs.open_for_write(tdir + "/rbud_a.2bit", true)) return 1;
            std::vector<uint32_t> bc; std::vector<uint8_t> bq;
            uint64_t sid = 1;
            auto add = [&](const std::string& sub, uint32_t c, uint8_t q) {
                auto h = carina_ext::fast_hash_seq128(sub);
                h.h1 ^= (sid++) * 0x517cc1b727220a95ULL;
                rs.append_seq(sub, 30.0f, 0u, false, h, 0u);
                bc.push_back(c); bq.push_back(q);
            };
            // Solidify h1 flanks (away from draft errors at mid+1000/1500 so they stay unsupported)
            for (int i = 0; i < 6; ++i) {
                add(h1.substr(0, mid - 200), 0u, 255u);
                add(h1.substr(mid + 200, L - (mid + 200)), 0u, 255u);
                add(h2.substr(mid - 2500, 1000), 1u, 255u); // solidify clipped left SNP
                add(h2.substr(mid + 1700, 1000), 1u, 255u); // solidify right SNP
            }
            // h2 reads starting at mid - 2010: exactly ~11 solid misses on left, 93 on right (> 77)
            for (int i = 0; i < 6; ++i) add(h2.substr(mid - 2010, 5010), 1u, 255u);
            // 12 own h1 reads spanning [mid - 1500, mid + 3000) with stale bc=1, bq=255
            for (int i = 0; i < 12; ++i) add(h1.substr(mid - 1500, 4500), 1u, 255u);
            if (!rs.finalize_and_mmap(false)) return 1;
            std::vector<carina::v10::ContigRecord> ctgs(2);
            ctgs[0].seq = draft; ctgs[0].is_circular = false;
            ctgs[1].seq = h2; ctgs[1].is_circular = false;
            settle(ctgs, rs, 1, 0.002);
            const std::string got = orient_mid(ctgs[0].seq, h1.substr(mid - 200, 40));
            const bool ok_a = (got.find(h1.substr(mid - 20, 60)) != std::string::npos);
            ok_rbud &= ok_a;
            std::cout << "[poa_right_budget_max] " << (ok_a ? "PASS" : "FAIL") << "\n";
        }
        // (b) side-threshold-only (max_r = trip_thr_r)
        {
            const size_t L = 12000, mid = 6000;
            const std::string h1 = rand_hpfree(L, 8102);
            std::string h2 = h1;
            mutate_hpc_snp(h2, mid);        // in-shadow het
            mutate_hpc_snp(h2, mid + 2000); // right SNP (31 solid misses)
            const std::string ins10 = rand_hpfree(10, 8199);
            std::string draft = h1.substr(0, mid - 1000) + ins10 + h1.substr(mid - 1000);
            mutate_hpc_snp(draft, mid + 10 + 12); // target error shifted by +10 from ins10
            carina_ext::PackedReadStore rs;
            if (!rs.open_for_write(tdir + "/rbud_b.2bit", true)) return 1;
            std::vector<uint32_t> bc; std::vector<uint8_t> bq;
            uint64_t sid = 1;
            auto add = [&](const std::string& sub, uint32_t c, uint8_t q) {
                auto h = carina_ext::fast_hash_seq128(sub);
                h.h1 ^= (sid++) * 0x517cc1b727220a95ULL;
                rs.append_seq(sub, 30.0f, 0u, false, h, 0u);
                bc.push_back(c); bq.push_back(q);
            };
            // Keep flanks solid; note ins10 stays c==0 (ovl_bad_l ~= 40 while h2 left misses ~= 30).
            for (int i = 0; i < 6; ++i) {
                add(h1.substr(0, mid - 1200), 0u, 255u);
                add(h1.substr(mid - 800, 600), 0u, 255u);
                add(h1.substr(mid + 200, L - (mid + 200)), 0u, 255u);
                add(h2.substr(mid + 1500, 1500), 1u, 255u);
            }
            for (int i = 0; i < 10; ++i) add(h1.substr(mid - 600, 1200), 0u, 128u);
            // 20 h2 reads spanning ins10 (left ~30 misses) + right SNP (31 misses): 61 > 55 -> rejected.
            for (int i = 0; i < 20; ++i) add(h2.substr(mid - 2000, 4500), 1u, 128u);
            if (!rs.finalize_and_mmap(false)) return 1;
            std::vector<carina::v10::ContigRecord> ctgs(2);
            ctgs[0].seq = draft; ctgs[0].is_circular = false;
            ctgs[1].seq = h2; ctgs[1].is_circular = false;
            settle(ctgs, rs, 1, 0.002);
            const std::string got = orient_mid(ctgs[0].seq, h1.substr(mid - 200, 40));
            const bool ok_b = (got.find(h1.substr(mid - 20, 60)) != std::string::npos);
            ok_rbud &= ok_b;
            std::cout << "[poa_right_budget_combined] " << (ok_b ? "PASS" : "FAIL") << "\n";
        }
    }

    // Per-contig alt_rej recording threshold: a third-copy read assigned to bc=1 with bq=200
    // (< kStrongOtherPost=240) must NOT record a rejection distance under bc=1 and re-arm
    // shorter bc=1 sister reads.
    bool ok_rec_post = true;
    {
        const size_t L = 20000, mid = 10000;
        const std::string h1 = rand_hpfree(L, 8201);
        std::string h2 = h1;
        mutate_hpc_snp(h2, mid - 5000);
        mutate_hpc_snp(h2, mid);
        std::string h3 = h1;
        mutate_hpc_snp(h3, mid - 1200);
        std::string draft = h1;
        mutate_hpc_snp(draft, mid + 12);
        carina_ext::PackedReadStore rs;
        if (!rs.open_for_write(tdir + "/rec_post.2bit", true)) return 1;
        std::vector<uint32_t> bc; std::vector<uint8_t> bq;
        uint64_t sid = 1;
        auto add = [&](const std::string& sub, uint32_t c, uint8_t q) {
            auto h = carina_ext::fast_hash_seq128(sub);
            h.h1 ^= (sid++) * 0x9e3779b97f4a7c15ULL;
            rs.append_seq(sub, 30.0f, 0u, false, h, 0u);
            bc.push_back(c); bq.push_back(q);
        };
        for (int i = 0; i < 6; ++i) {
            add(h1.substr(0, mid - 200), 0u, 255u);
            add(h1.substr(mid + 200, L - (mid + 200)), 0u, 255u);
            add(h2.substr(0, mid - 200), 1u, 255u);
            add(h3.substr(mid - 2000, 1500), 2u, 255u);
        }
        for (int i = 0; i < 8; ++i) add(h1.substr(mid - 7000, 9000), 0u, 255u);
        for (int i = 0; i < 20; ++i) add(h2.substr(mid - 3000, 5000), 1u, 255u);
        for (int i = 0; i < 6; ++i) add(h3.substr(mid - 2000, 4000), 1u, 200u); // bq=200 < 240
        if (!rs.finalize_and_mmap(false)) return 1;
        std::vector<carina::v10::ContigRecord> ctgs(3);
        ctgs[0].seq = draft; ctgs[0].is_circular = false;
        ctgs[1].seq = h2; ctgs[1].is_circular = false;
        ctgs[2].seq = h3; ctgs[2].is_circular = false;
        settle(ctgs, rs, 1, 0.002);
        ok_rec_post = (carina::canonicalize_contig(ctgs[0].seq, false) == carina::canonicalize_contig(h1, false));
        std::cout << "[poa_alt_rej_post_threshold] " << (ok_rec_post ? "PASS" : "FAIL") << "\n";
    }

    // Per-contig alt_rej compaction must sort by key and retain the minimum (not maximum)
    // rejection distance across duplicate (wid, bc) records after each batch.
    bool ok_compact = true;
    {
        const size_t L = 20000, mid = 10000;
        const std::string h1 = rand_hpfree(L, 8301);
        std::string h_far = h1;  mutate_hpc_snp(h_far, mid - 4500);
        std::string h_near = h1; mutate_hpc_snp(h_near, mid - 1200);
        std::string draft = h1;  mutate_hpc_snp(draft, mid + 12);
        carina_ext::PackedReadStore rs;
        if (!rs.open_for_write(tdir + "/compact.2bit", true)) return 1;
        std::vector<uint32_t> bc; std::vector<uint8_t> bq;
        uint64_t sid = 1;
        auto add = [&](const std::string& sub, uint32_t c, uint8_t q) {
            auto h = carina_ext::fast_hash_seq128(sub);
            h.h1 ^= (sid++) * 0x517cc1b727220a95ULL;
            rs.append_seq(sub, 30.0f, 0u, false, h, 0u);
            bc.push_back(c); bq.push_back(q);
        };
        for (int i = 0; i < 6; ++i) {
            add(h1.substr(0, mid - 200), 0u, 255u);
            add(h1.substr(mid + 200, L - (mid + 200)), 0u, 255u);
            add(h_far.substr(mid - 5500, 1500), 1u, 255u);
            add(h_near.substr(mid - 2000, 1500), 1u, 255u);
        }
        // Emit bc=3, bc=2, then bc=1 (far first, near second) so unsorted lower_bound misses bc=1,
        // and keeping max(4500, 1200)=4500 drops the 12 h1 reads spanning only to mid-2500.
        for (int i = 0; i < 4; ++i) add(h_near.substr(mid - 2000, 4000), 3u, 255u);
        for (int i = 0; i < 4; ++i) add(h_near.substr(mid - 2000, 4000), 2u, 255u);
        for (int i = 0; i < 4; ++i) add(h_far.substr(mid - 6000, 8000), 1u, 255u);
        for (int i = 0; i < 4; ++i) add(h_near.substr(mid - 2000, 4000), 1u, 255u);
        for (int i = 0; i < 12; ++i) add(h1.substr(mid - 2500, 5000), 1u, 255u); // stale bc=1
        if (!rs.finalize_and_mmap(false)) return 1;
        std::vector<carina::v10::ContigRecord> ctgs(4);
        ctgs[0].seq = draft; ctgs[0].is_circular = false;
        ctgs[1].seq = h_near; ctgs[1].is_circular = false;
        ctgs[2].seq = h_far; ctgs[2].is_circular = false;
        ctgs[3].seq = h_far; ctgs[3].is_circular = false;
        settle(ctgs, rs, 1, 0.002);
        ok_compact = (carina::canonicalize_contig(ctgs[0].seq, false) == carina::canonicalize_contig(h1, false));
        std::cout << "[poa_alt_rej_compact_sort_min] " << (ok_compact ? "PASS" : "FAIL") << "\n";
    }

    // What the loader keeps: nothing of reads without a known base; of the others every stretch between unknown bases, the long ones
    // apart from the short ones, the same whichever strand a file has.
    bool ok_nsplit = true;
    {
        const std::string p_alln = tdir + "/all_n_1k.fq";
        {
            std::ofstream fo(p_alln);
            const std::string ns(10000, 'N'), qs(10000, 'I');
            for (int i = 0; i < 1000; ++i) fo << "@n" << i << "\n" << ns << "\n+\n" << qs << "\n";
        }
        auto load = [&](const std::string& path, const std::string& name, carina_ext::PackedReadStore& longer, carina_ext::PackedReadStore& shorter) {
            const std::string dir = tdir + "/" + name;
            std::filesystem::create_directories(dir);
            return carina_ext::load_reads({path}, dir, longer, shorter, 2);
        };
        carina_ext::PackedReadStore sn, sn_short;
        const bool ok_l = load(p_alln, "alln", sn, sn_short);
        const bool ok_an = (ok_l && sn.empty() && sn_short.empty());
        std::cout << "[all_n_null_store] ok=" << ok_l << " size=" << sn.size() << " -> " << (ok_an ? "PASS" : "FAIL") << "\n";
        ok_nsplit &= ok_an;

        // A long stretch, 500 unknown bases, a short one, 60 unknown bases, and one in which 20 in a row and single ones are not known: these do not split it
        const std::string seg1 = rand_hpfree(1200, 9101);
        const std::string seg_short = rand_hpfree(200, 9102);
        const std::string seg2 = rand_hpfree(1500, 9103), seg3 = rand_hpfree(400, 9104);
        const std::string whole = seg2 + std::string(20, 'n') + seg3.substr(0, 300) + "N" + seg3.substr(301);
        const std::string r_fwd = seg1 + std::string(500, 'N') + seg_short + std::string(60, 'n') + whole;
        const std::string r_rc = carina::revcomp_keep_n(r_fwd);
        const std::string pf = tdir + "/nr_f.fq", pr = tdir + "/nr_r.fq";
        { std::ofstream fo(pf); fo << "@f\n" << r_fwd << "\n+\n" << std::string(r_fwd.size(), '?') << "\n"; }
        { std::ofstream fo(pr); fo << "@r\n" << r_rc << "\n+\n" << std::string(r_rc.size(), '?') << "\n"; }
        carina_ext::PackedReadStore sf, sr, sf_short, sr_short;
        bool ok_nr = load(pf, "nrf", sf, sf_short) && load(pr, "nrr", sr, sr_short) &&
                     sf.size() == 2 && sr.size() == 2 && sf_short.size() == 1 && sr_short.size() == 1;
        if (ok_nr) {
            std::string a, b;
            sf_short.decode_seq(0, a); sr_short.decode_seq(0, b);
            ok_nr &= a == b && (a == seg_short || carina::revcomp(a) == seg_short);
        }
        if (ok_nr) {
            std::string a0, a1, b0, b1;
            sf.decode_seq(0, a0); sf.decode_seq(1, a1);
            sr.decode_seq(0, b0); sr.decode_seq(1, b1);
            ok_nr &= (a0 == b0 && a1 == b1);
            const std::string& joined = a0.size() > a1.size() ? a0 : a1;
            const std::string& alone = a0.size() > a1.size() ? a1 : a0;
            ok_nr &= alone == std::min(seg1, carina::revcomp(seg1)) && joined.size() == whole.size();
            for (const std::string& part : {seg2, seg3.substr(0, 300), seg3.substr(301)}) ok_nr &= joined.find(part) != std::string::npos || joined.find(carina::revcomp(part)) != std::string::npos;
        }
        std::cout << "[read_with_n_run] size=" << sf.size() << "/" << sr.size() << " -> " << (ok_nr ? "PASS" : "FAIL") << "\n";
        ok_nsplit &= ok_nr;
    }

    // HPC k=21 spectrum: RC invariance, accurate eps, tiny-genome stride=1 fallback,
    // ultra-high 4500x saturation at kMaxHistCov, and <4x no-peak fallback.
    bool ok_spec = true;
    {
        std::mt19937_64 rng_s(9201);
        static const char B[4] = {'A','C','G','T'};
        std::uniform_real_distribution<double> U(0.0, 1.0);
        // (a) 300 kb genome at 40x with 0.1% error + exact RC invariance
        const size_t GL = 300000;
        std::string g1(GL, 'A');
        for (size_t i = 0; i < GL; ++i) g1[i] = B[rng_s() & 3u];
        HpcSpectrumAccumulator af, ar;
        std::string gg = g1 + g1;
        for (int i = 0; i < 1200; ++i) {
            std::string rd = gg.substr((size_t)(rng_s() % GL), 10000);
            for (char& c : rd) {
                if (U(rng_s) < 0.001) c = B[(carina::base2code(c) + 1 + (rng_s() % 3)) & 3];
            }
            af.add_seq(rd.data(), rd.size());
            std::string rc = carina::revcomp_keep_n(rd);
            ar.add_seq(rc.data(), rc.size());
        }
        const auto sf = af.finalize(), sr = ar.finalize();
        const bool ok_rc = (sf.ok && sf.total_rle == sr.total_rle && sf.samp_occ == sr.samp_occ &&
                            sf.modal_cov == sr.modal_cov && sf.emp_eps_hpc == sr.emp_eps_hpc &&
                            sf.emp_eps_hpc > 0.0005 && sf.emp_eps_hpc < 0.003);

        // (b) Tiny 3 kb genome at 30x (1/256 yields < 16 distinct k-mers -> stride=1 fallback)
        const std::string tiny_g = rand_hpfree(3000, 9202);
        carina_ext::PackedReadStore ts;
        bool ok_tiny = ts.open_for_write(tdir + "/tiny_spec.2bit", true);
        for (int i = 0; i < 30 && ok_tiny; ++i) {
            std::string rd = tiny_g;
            if (i < 3) mutate_hpc_snp(rd, (size_t)(200 + i * 500)); // ~3/90000 = 3.3e-5
            auto h = carina_ext::fast_hash_seq128(rd); h.h1 ^= (uint64_t)(i + 1) * 0x9e3779b97f4a7c15ULL;
            ts.append_seq(rd, 0.0f, 0u, false, h, 0u);
        }
        ok_tiny &= ts.finalize_and_mmap(false);
        const auto stiny = estimate_hpc_spectrum_from_store(ts);
        ok_tiny &= (stiny.ok && stiny.samp_uniq > 1000 && stiny.modal_cov >= 25 &&
                    stiny.emp_eps_hpc < 0.001 && stiny.emp_eps_hpc != HpcSpectrumAccumulator::kDefaultEpsHpc);

        // (c) Noisy ultra-high 4500x coverage (0.2% error, 10 seeds) + 20000x (uncapped sparse mode)
        const double exp_4500 = 4500.0 * std::pow(1.0 - 0.002, 21.0);
        bool ok_ultra = true;
        uint64_t u_min = UINT64_MAX, u_max = 0;
        const std::string ug = rand_hpfree(600, 9203);
        for (uint64_t sd = 0; sd < 10; ++sd) {
            std::mt19937_64 rg(9300 + sd);
            std::poisson_distribution<int> p_err(0.002 * (double)ug.size());
            HpcSpectrumAccumulator au(0ULL);
            for (int i = 0; i < 4500; ++i) {
                std::string r = ug;
                const int ne = p_err(rg);
                for (int e = 0; e < ne; ++e) mutate_hpc_snp(r, (size_t)(rg() % r.size()));
                au.add_seq(r.data(), r.size());
            }
            const auto su = au.finalize();
            u_min = std::min(u_min, su.modal_cov);
            u_max = std::max(u_max, su.modal_cov);
            ok_ultra &= (su.ok && (double)su.modal_cov >= 0.85 * exp_4500 && (double)su.modal_cov <= 1.15 * exp_4500);
        }
        {
            std::mt19937_64 rg(9399);
            const std::string ug2 = rand_hpfree(200, 9206);
            std::poisson_distribution<int> p_err(0.002 * (double)ug2.size());
            HpcSpectrumAccumulator au2(0ULL);
            for (int i = 0; i < 20000; ++i) {
                std::string r = ug2;
                const int ne = p_err(rg);
                for (int e = 0; e < ne; ++e) mutate_hpc_snp(r, (size_t)(rg() % r.size()));
                au2.add_seq(r.data(), r.size());
            }
            const auto su2 = au2.finalize();
            const double exp_20k = 20000.0 * std::pow(1.0 - 0.002, 21.0);
            ok_ultra &= (su2.ok && (double)su2.modal_cov >= 0.85 * exp_20k && (double)su2.modal_cov <= 1.15 * exp_20k);
        }

        // (c2) Minor high-copy organelle fraction (30x nuclear + 1000x small organelle)
        HpcSpectrumAccumulator ac(0ULL);
        const std::string nuc = rand_hpfree(40000, 9204);
        const std::string org = rand_hpfree(400, 9205);
        for (int i = 0; i < 30; ++i) ac.add_seq(nuc.data(), nuc.size());
        for (int i = 0; i < 1000; ++i) ac.add_seq(org.data(), org.size());
        const auto sc_org = ac.finalize();
        const bool ok_org = (sc_org.ok && sc_org.modal_cov == 30);

        // (d) < 4x coverage (no solid peak) -> kNoPeakEpsHpc (0.05)
        HpcSpectrumAccumulator al(0ULL);
        al.add_seq(ug.data(), ug.size());
        const auto sl = al.finalize();
        const bool ok_np = (sl.ok && sl.modal_cov == 0 && sl.emp_eps_hpc == HpcSpectrumAccumulator::kNoPeakEpsHpc);

        ok_spec = (ok_rc && ok_tiny && ok_ultra && ok_org && ok_np);
        // High-copy single satellite (37-bp tandem at ~1.2% of genome) with shotgun Poisson
        // coverage spread must NOT hijack the nuclear peak (passes Poisson-window mass-mode,
        // fails per-integer mass-mode where one 10k-copy k-mer beats a single spread-out bin).
        bool ok_sat = true;
        {
            const char ab[4] = {'A','C','G','T'};
            uint64_t rng = 0x123456789abcdef0ULL;
            auto nxt = [&]() { rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27; return rng * 2685821657736338717ULL; };
            std::string nuc(40000, 'A');
            for (size_t i = 0; i < nuc.size(); ++i) {
                char c = ab[nxt() & 3];
                if (i && c == nuc[i - 1]) c = ab[((nxt() & 3) + 1) & 3];
                nuc[i] = c;
            }
            std::string sat_u(37, 'A');
            for (size_t i = 0; i < sat_u.size(); ++i) {
                char c = ab[nxt() & 3];
                if (i && c == sat_u[i - 1]) c = ab[((nxt() & 3) + 1) & 3];
                sat_u[i] = c;
            }
            if (sat_u.back() == sat_u.front()) sat_u.back() = ab[(nxt() & 1) + 1];
            std::string sat_read;
            for (int r = 0; r < 100; ++r) sat_read += sat_u; // 3,700 bp tandem read
            carina::v10::HpcSpectrumAccumulator sa(0ULL);
            // ~30x Poisson shotgun reads of length 500 bp across 40 kb nuclear (2,400 reads = 1.2 Mb)
            for (int r = 0; r < 2400; ++r) {
                const size_t pos = (size_t)(nxt() % (nuc.size() - 500));
                sa.add_seq(nuc.data() + pos, 500);
            }
            // Add 60 satellite reads (~222 kb; each of 37 k-mers at ~6,000x, total mass ~222k << 1.2M)
            for (int r = 0; r < 60; ++r) sa.add_seq(sat_read.data(), sat_read.size());
            const auto ss = sa.finalize();
            ok_sat = (ss.ok && ss.modal_cov >= 15 && ss.modal_cov <= 45);
        }
        ok_spec &= ok_sat;
        std::cout << "[kmer_spectrum_rc_tiny_ultra] rc=" << ok_rc << " tiny=" << ok_tiny
                  << "(u=" << stiny.samp_uniq << ",eps=" << stiny.emp_eps_hpc << ")"
                  << " ultra=" << ok_ultra << "(mode=" << u_min << ".." << u_max << ")"
                  << " org=" << ok_org << "(mode=" << sc_org.modal_cov << ")"
                  << " nopeak=" << ok_np << " sat=" << ok_sat << " -> " << (ok_spec ? "PASS" : "FAIL") << "\n";
    }

    // POA canonical tie-break (28 A+ + 4 B+ + 4 B- = 36 > kMaxPoaReads=32, plus exact-dup tie):
    // must give identical consensus under allrc=false and allrc=true (no pneg comparator).
    bool ok_poa_rc = true;
    {
        const size_t L = 4000, mid = 2000;
        const std::string hA = rand_hpfree(L, 12345);
        std::string hB = hA;
        mutate_hpc_snp(hB, mid);
        std::string draft = hA;
        mutate_hpc_snp(draft, mid + 10);
        auto run_once = [&](bool allrc, bool dup_hash) -> std::string {
            carina_ext::PackedReadStore rs;
            if (!rs.open_for_write(tdir + "/poa_allrc.2bit", true)) return "ERR";
            std::vector<uint32_t> bc; std::vector<uint8_t> bq;
            uint64_t sid = 1;
            auto add = [&](const std::string& seq, bool orig_pneg) {
                std::string s = seq, rc = carina::revcomp_keep_n(s);
                bool flip = false;
                if (rc < s) { s.swap(rc); flip = true; }
                bool rflip = (flip ^ orig_pneg ^ allrc);
                auto h = carina_ext::fast_hash_seq128(s);
                if (!dup_hash) h.h1 ^= (sid++) * 0x9e3779b97f4a7c15ULL;
                rs.append_seq(s, 0.0f, 0u, rflip, h, 0u);
                bc.push_back(0u); bq.push_back(255u);
            };
            for (int i = 0; i < 4; ++i) {
                add(hA.substr(0, mid - 200), false);
                add(hA.substr(mid + 200, L - (mid + 200)), false);
            }
            const std::string& sA = (hA < hB) ? hA : hB;
            const std::string& sB = (hA < hB) ? hB : hA;
            for (int i = 0; i < 28; ++i) add(sA, false);
            for (int i = 0; i < 4; ++i) add(sB, false);
            for (int i = 0; i < 4; ++i) add(sB, true);
            if (!rs.finalize_and_mmap(false)) return "ERR2";
            std::vector<carina::v10::ContigRecord> ctgs(1);
            ctgs[0].seq = draft; ctgs[0].is_circular = false;
            settle(ctgs, rs, 1, 0.002);
            return carina::canonicalize_contig(ctgs[0].seq, false);
        };
        const bool ok_u = (run_once(false, false) == run_once(true, false));
        const bool ok_d = (run_once(false, true) == run_once(true, true));
        ok_poa_rc = (ok_u && ok_d);
        // 64-span cap no-split: 60 A + 4 B+ + 4 B- (68 > kMaxKeepPerWin=64) across 4 store orders
        auto run_dup_n = [&](int nA, int nB, bool rev_order, bool allrc) -> std::string {
            carina_ext::PackedReadStore rs;
            if (!rs.open_for_write(tdir + "/poa_68.2bit", true)) return "ERR";
            std::vector<uint32_t> bc; std::vector<uint8_t> bq;
            struct Item { std::string seq; bool pneg; bool is_b; };
            std::vector<Item> items;
            const std::string sA = hA;
            const std::string sB = hB;
            for (int i = 0; i < nA; ++i) items.push_back({sA, (i >= nA / 2), false});
            for (int i = 0; i < nB; ++i) items.push_back({sB, (i >= nB / 2), true});
            if (rev_order) std::reverse(items.begin(), items.end());
            auto add = [&](const std::string& seq, bool orig_pneg, uint64_t h1_fixed) {
                std::string s = seq, rc = carina::revcomp_keep_n(s);
                bool flip = false;
                if (rc < s) { s.swap(rc); flip = true; }
                bool rflip = (flip ^ orig_pneg ^ allrc);
                carina::Hash128 h{h1_fixed, 1ULL};
                rs.append_seq(s, 0.0f, 0u, rflip, h, 0u);
                bc.push_back(0u); bq.push_back(255u);
            };
            for (int i = 0; i < 4; ++i) {
                add(hA.substr(0, mid - 200), false, 100ULL + (uint64_t)i);
                add(hA.substr(mid + 200, L - (mid + 200)), false, 200ULL + (uint64_t)i);
            }
            for (const auto& it : items) add(it.seq, it.pneg, it.is_b ? 2000ULL : 1000ULL);
            if (!rs.finalize_and_mmap(false)) return "ERR2";
            std::vector<carina::v10::ContigRecord> ctgs(1);
            ctgs[0].seq = draft; ctgs[0].is_circular = false;
            settle(ctgs, rs, 1, 0.002);
            return carina::canonicalize_contig(ctgs[0].seq, false);
        };
        const std::string r00 = run_dup_n(60, 8, false, false);
        const std::string canonB = carina::canonicalize_contig(hB, false);
        const bool ok_64 = (r00 == run_dup_n(60, 8, true, false) && r00 == run_dup_n(60, 8, false, true) && r00 == run_dup_n(60, 8, true, true));
        const bool ok_m64 = (run_dup_n(10, 65, false, false) == canonB &&
                             run_dup_n(20, 50, false, false) == canonB &&
                             run_dup_n(3, 200, false, false) == canonB);
        ok_poa_rc &= (ok_64 && ok_m64);
        std::cout << "[poa_allrc_tiebreak] uniq=" << ok_u << " dup=" << ok_d << " cap64=" << ok_64 << " maj64=" << ok_m64
                  << " -> " << (ok_poa_rc ? "PASS" : "FAIL") << "\n";
    }

    // Static memory-limit helpers: MemTotal line-by-line (with 2-token HugePages), nested cgroup v2/v1.
    bool ok_mem = true;
    {
        std::istringstream mi("HugePages_Total:       0\nHugePages_Free:        0\nMemTotal:       16777216 kB\nMemAvailable:    1000 kB\n");
        const bool ok_mt = (mem_detail::parse_memtotal_bytes(mi) == 16777216ULL * 1024ULL);
        std::istringstream cg("12:pids:/kubepods/p1\n4:cpu,memory:/job/slice1\n0::/user.slice/user-1000.slice/job.scope\n");
        const std::string cg_s = cg.str();
        std::istringstream c2(cg_s), c1(cg_s);
        const bool ok_p2 = (mem_detail::parse_cgroup_v2_relpath(c2) == "/user.slice/user-1000.slice/job.scope");
        const bool ok_p1 = (mem_detail::parse_cgroup_v1_mem_relpath(c1) == "/job/slice1");
        const std::string croot = tdir + "/cgroot";
        std::filesystem::create_directories(croot + "/a/b/c");
        { std::ofstream f(croot + "/memory.max"); f << "max\n"; }
        { std::ofstream f(croot + "/a/memory.max"); f << "8589934592\n"; }
        { std::ofstream f(croot + "/a/b/memory.max"); f << "17179869184\n"; }
        { std::ofstream f(croot + "/a/b/c/memory.max"); f << "max\n"; }
        const bool ok_w2 = (mem_detail::walk_cgroup_limit(croot, "/a/b/c", "memory.max") == 8589934592ULL);
        { std::ofstream f(croot + "/a/memory.limit_in_bytes"); f << "9223372036854771712\n"; } // sentinel
        const bool ok_w1 = (mem_detail::walk_cgroup_limit(croot, "/a/b", "memory.limit_in_bytes") == 0ULL);
        const bool ok_dot = (mem_detail::walk_cgroup_limit(croot, "/a/../a/b", "memory.max") == 0ULL);
        { std::ofstream f(croot + "/memory.max"); f << "17179869184\n"; }
        const bool ok_dot_root = (mem_detail::walk_cgroup_limit(croot, "/a/../a/b", "memory.max") == 17179869184ULL);
        std::filesystem::remove(croot + "/memory.max");
        std::istringstream mi_ovf("MemTotal: 18014398509481985 kB\n");
        const bool ok_ovf = (mem_detail::parse_memtotal_bytes(mi_ovf) == 0ULL) && ok_dot_root;
        { std::ofstream f(croot + "/a/b/c/memory.limit_in_bytes"); f << "-18446744073709551615\n"; }
        const bool ok_neg = (mem_detail::walk_cgroup_limit(croot, "/a/b/c", "memory.limit_in_bytes") == 0ULL);
        const bool ok_live = (mem_detail::fixed_memory_limit_bytes() > 0ULL);
        ok_mem = (ok_mt && ok_p2 && ok_p1 && ok_w2 && ok_w1 && ok_dot && ok_ovf && ok_neg && ok_live);
        std::cout << "[fixed_mem_limit_parsers] mt=" << ok_mt << " p2=" << ok_p2 << " p1=" << ok_p1
                  << " w2=" << ok_w2 << " w1=" << ok_w1 << " dot=" << ok_dot << " ovf=" << ok_ovf << " neg=" << ok_neg << " live=" << ok_live
                  << " -> " << (ok_mem ? "PASS" : "FAIL") << "\n";
    }


    // Permanent test: lock-free bucket-parallel load_trio_yaks parity below, at and above FAST_BITS,
    // plus shared c=1 exclusion, zero-count filtering, truncated-file rejection, and mismatched-header rejection.
    bool ok_yak = false;
    {
        auto write_yak = [](const std::string& p, uint32_t k, uint32_t pre, uint32_t cbits,
                            const std::vector<std::vector<uint64_t>>& bkts) {
            FILE* f = std::fopen(p.c_str(), "wb");
            if (!f) return false;
            const char mg[4] = {'Y', 'A', 'K', '\2'};
            const uint32_t hdr[3] = {k, pre, cbits};
            std::fwrite(mg, 1, 4, f);
            std::fwrite(hdr, 4, 3, f);
            for (const auto& v : bkts) {
                const uint32_t bh[2] = {0u, (uint32_t)v.size()};
                std::fwrite(bh, 4, 2, f);
                if (!v.empty()) std::fwrite(v.data(), 8, v.size(), f);
            }
            std::fclose(f);
            return true;
        };
        auto check_pre = [&](uint32_t pre) -> bool {
            const uint32_t k = 21, cbits = 10;
            const size_t nb = (size_t)1ULL << pre;
            std::vector<std::vector<uint64_t>> b1(nb), b2(nb);
            std::mt19937_64 rng(70000ULL + pre);
            std::vector<std::vector<uint64_t>> ref_fb(carina_ext::TrioYakFilter::FAST_BKTS);
            uint64_t ref_n1 = 0, ref_n2 = 0;
            const size_t n_keys = 4096;
            // Populate deterministic non-duplicate keys across both files (incl. shared c=1 and c=0 slots).
            for (size_t i = 0; i < n_keys; ++i) {
                const uint64_t h = (uint64_t)i * 2654435761ULL + 17ULL;
                const uint64_t b = h & ((1ULL << pre) - 1ULL);
                const uint64_t hi = (h >> pre) & ((1ULL << (2 * k - pre)) - 1ULL);
                const int kind = (int)(i % 5);
                if (kind == 0) {
                    b1[b].push_back((hi << cbits) | 3ULL);
                    b1[b].push_back((hi << cbits) | 0ULL); // empty/zero slot
                    const uint64_t x = (hi << pre) | b;
                    ref_fb[(size_t)(x & carina_ext::TrioYakFilter::FAST_MASK)].push_back(((x >> carina_ext::TrioYakFilter::FAST_BITS) << 1) | 0ULL);
                    ++ref_n1;
                } else if (kind == 1) {
                    b2[b].push_back((hi << cbits) | 3ULL);
                    const uint64_t x = (hi << pre) | b;
                    ref_fb[(size_t)(x & carina_ext::TrioYakFilter::FAST_MASK)].push_back(((x >> carina_ext::TrioYakFilter::FAST_BITS) << 1) | 1ULL);
                    ++ref_n2;
                } else if (kind == 2) {
                    // Shared with c=1 in parent 2 -> must be excluded from parent 1.
                    b1[b].push_back((hi << cbits) | 3ULL);
                    b2[b].push_back((hi << cbits) | 1ULL);
                } else if (kind == 3) {
                    b1[b].push_back((hi << cbits) | 1ULL);
                    b2[b].push_back((hi << cbits) | 3ULL);
                } else {
                    b1[b].push_back((hi << cbits) | 3ULL);
                    b2[b].push_back((hi << cbits) | 3ULL);
                }
            }
            for (auto& v : b1) std::shuffle(v.begin(), v.end(), rng);
            for (auto& v : b2) std::shuffle(v.begin(), v.end(), rng);
            for (auto& v : ref_fb) std::sort(v.begin(), v.end());
            const std::string p1 = tdir + "/fy_" + std::to_string(pre) + "_1.yak";
            const std::string p2 = tdir + "/fy_" + std::to_string(pre) + "_2.yak";
            if (!write_yak(p1, k, pre, cbits, b1) || !write_yak(p2, k, pre, cbits, b2)) return false;
            carina_ext::TrioYakFilter f1, f4;
            if (!f1.load_trio_yaks(p1, p2, 1) || !f4.load_trio_yaks(p1, p2, 4)) return false;
            const bool eq14 = (f1.n_hap1_kmers == f4.n_hap1_kmers && f1.n_hap2_kmers == f4.n_hap2_kmers && parent_rows::unpack(f1) == parent_rows::unpack(f4));
            const bool eqref = (f4.n_hap1_kmers == ref_n1 && f4.n_hap2_kmers == ref_n2 && parent_rows::unpack(f4) == ref_fb);
            return eq14 && eqref;
        };
        const bool p0 = check_pre(0), p10 = check_pre(10), p12 = check_pre(12);
        const bool p16 = check_pre(16), p17 = check_pre(17);
        // Truncated & mismatched-header rejection
        const std::string pt = tdir + "/fy_trunc.yak";
        { std::ofstream f(pt, std::ios::binary); f.write("YAK\2", 4); }
        carina_ext::TrioYakFilter ft, fm;
        const bool rej_trunc = !ft.load_trio_yaks(pt, tdir + "/fy_10_2.yak", 2) && !ft.active;
        const bool rej_mis = !fm.load_trio_yaks(tdir + "/fy_10_1.yak", tdir + "/fy_12_2.yak", 2) && !fm.active;
        ok_yak = (p0 && p10 && p12 && p16 && p17 && rej_trunc && rej_mis);
        std::cout << "[fast_yak_parallel_parity] p0=" << p0 << " p10=" << p10 << " p12=" << p12
                  << " p16=" << p16 << " p17=" << p17
                  << " trunc=" << rej_trunc << " mis=" << rej_mis
                  << " -> " << (ok_yak ? "PASS" : "FAIL") << "\n";
    }


    bool ok_spec_par = false;
    {
        using carina::v10::HpcSpectrumAccumulator;
        using carina::v10::estimate_hpc_spectrum_from_store;
        // 1. Direct UINT32_MAX saturation + sorted merge parity (commutative & associative).
        std::vector<std::pair<uint64_t, uint32_t>> a{{1ULL, UINT32_MAX - 5u}, {3ULL, UINT32_MAX}, {5ULL, 7u}};
        std::vector<std::pair<uint64_t, uint32_t>> b{{1ULL, 10u}, {2ULL, 4u}, {3ULL, UINT32_MAX}};
        HpcSpectrumAccumulator::merge_sorted_counts(a, b);
        const bool ok_sat = b.empty() && a.size() == 4 &&
            a[0].first == 1ULL && a[0].second == UINT32_MAX &&
            a[1].first == 2ULL && a[1].second == 4u &&
            a[2].first == 3ULL && a[2].second == UINT32_MAX &&
            a[3].first == 5ULL && a[3].second == 7u;

        // 2. Multi-flush merge_from parity with tiny init_flush_count = 16 vs single-accumulator.
        const std::string motif = "ACGTACGTTAGCGATCGATACGATCGTAGCTAGCGATCGAT";
        HpcSpectrumAccumulator ref(0ULL, 16), p0(0ULL, 16), p1(0ULL, 16);
        for (int i = 0; i < 40; ++i) {
            ref.add_seq(motif.data(), motif.size());
            if (i < 13) p0.add_seq(motif.data(), motif.size());
            else p1.add_seq(motif.data(), motif.size());
        }
        p0.merge_from(p1);
        const auto sr = ref.finalize();
        const auto sp = p0.finalize();
        const bool ok_mf = (sr.total_acgt == sp.total_acgt && sr.total_rle == sp.total_rle &&
                            sr.n_reads == sp.n_reads && sr.samp_occ == sp.samp_occ &&
                            sr.samp_uniq == sp.samp_uniq && sr.modal_cov == sp.modal_cov &&
                            sr.valley_cov == sp.valley_cov && sr.f_err == sp.f_err &&
                            sr.emp_eps_hpc == sp.emp_eps_hpc);

        // 3. Bit-exact store parity across t = 1, 2, 4 (with duplicate keys straddling threads + short/empty reads).
        const std::string p_2bit = (std::filesystem::temp_directory_path() / "carina_test_spec_par.2bit").string();
        carina_ext::PackedReadStore st;
        if (st.open_for_write(p_2bit, true)) {
            std::mt19937_64 rng(20261221ULL);
            const char B[4] = {'A', 'C', 'G', 'T'};
            auto push_s = [&](const std::string& s) {
                std::vector<uint8_t> pk;
                uint32_t rl = carina_ext::pack_dna_2bit(s, pk);
                st.append_packed(pk.data(), pk.size(), (uint32_t)s.size(), rl, 0.0f, 0, false, carina_ext::fast_hash_seq128(s), 0);
            };
            std::string genome(4000, 'A');
            for (char& c : genome) c = B[rng() & 3ULL];
            push_s("ACGT"); // tiny (< kSpecK)
            for (int i = 0; i < 160; ++i) {
                size_t pos = (size_t)(i % 32) * 100;
                std::string rd = genome.substr(pos, std::min<size_t>(400, genome.size() - pos));
                if (i % 7 == 0 && rd.size() > 50) rd[50] = B[(carina::v10::spec_detail::base_code_spec(rd[50]) + 1) & 3];
                push_s(rd);
            }
            // Also include a >=64k RLE read (70,000 bp non-HP) to verify >uint16_t RLE spectrum parity.
            {
                std::string big_r(70000, 'A');
                for (size_t j = 0; j < big_r.size(); ++j) big_r[j] = B[j & 3];
                push_s(big_r);
            }
            push_s("TGCAT");
            st.finalize_and_mmap(false);
            const auto s1 = estimate_hpc_spectrum_from_store(st, 1);
            const auto s2 = estimate_hpc_spectrum_from_store(st, 2);
            const auto s4 = estimate_hpc_spectrum_from_store(st, 4);
            const auto s99 = estimate_hpc_spectrum_from_store(st, 99);
            auto eq = [](const carina::v10::HpcSpectrum& x, const carina::v10::HpcSpectrum& y) {
                return x.ok == y.ok && x.total_acgt == y.total_acgt && x.total_rle == y.total_rle &&
                       x.n_reads == y.n_reads && x.n_reads_long == y.n_reads_long && x.samp_occ == y.samp_occ && x.samp_uniq == y.samp_uniq &&
                       x.modal_cov == y.modal_cov && x.valley_cov == y.valley_cov &&
                       x.f_err == y.f_err && x.emp_eps_hpc == y.emp_eps_hpc;
            };
            const bool ok_t = s1.ok && s1.n_reads_long > 0 && s1.n_reads_long < s1.n_reads && s1.total_rle >= 70000ULL && eq(s1, s2) && eq(s1, s4) && eq(s1, s99);
            // Empty store (N == 0) guard
            const std::string p_emp = (std::filesystem::temp_directory_path() / "carina_test_spec_emp.2bit").string();
            carina_ext::PackedReadStore se;
            bool ok_emp = false;
            if (se.open_for_write(p_emp, true)) {
                se.finalize_and_mmap(false);
                const auto se1 = estimate_hpc_spectrum_from_store(se, 1);
                const auto se4 = estimate_hpc_spectrum_from_store(se, 4);
                ok_emp = eq(se1, se4) && se1.n_reads == 0;
                se.close_mapping();
            }
            std::error_code ec; std::filesystem::remove(p_emp, ec);
            st.close_mapping();
            std::filesystem::remove(p_2bit, ec);
            ok_spec_par = ok_sat && ok_mf && ok_t && ok_emp;
            std::cout << "[test_hpc_spectrum_parallel_parity] sat=" << ok_sat << " mf=" << ok_mf
                      << " t=" << ok_t << " emp=" << ok_emp << " -> " << (ok_spec_par ? "PASS" : "FAIL") << "\n";
        }
    }



    // Permanent test: exact mirror-symmetry of connected k-mer cluster counts (rc1, rc2) under revcomp,
    // covering single-SNP overlapping clusters (rc=1), multi-locus clusters (rc>=2), palindromes,
    // homopolymer masking, and randomized sequences.
    bool ok_cl = false;
    {
        auto rc_dna = [](const std::string& s) {
            std::string r(s.size(), 'N');
            for (size_t i = 0; i < s.size(); ++i) {
                char c = s[s.size() - 1 - i];
                r[i] = (c=='A')?'T':(c=='T')?'A':(c=='C')?'G':(c=='G')?'C':'N';
            }
            return r;
        };
        carina_ext::TrioYakFilter tf;
        tf.k = 15;
        tf.k_mask = (1ULL << (2 * tf.k)) - 1ULL;
        parent_rows::Rows parent_data(carina_ext::TrioYakFilter::FAST_BKTS);
        tf.active = true;
        auto add_kmer = [&](const std::string& km, uint64_t hap_bit) {
            uint64_t xf = 0, xr = 0;
            const int sh = (tf.k - 1) * 2;
            for (int j = 0; j < tf.k; ++j) {
                uint64_t b = (km[j]=='A')?0:(km[j]=='C')?1:(km[j]=='G')?2:3;
                xf = ((xf << 2) | b) & tf.k_mask;
                xr = (xr >> 2) | ((3ULL - b) << sh);
            }
            uint64_t y = (xf < xr) ? xf : xr;
            uint64_t x = carina_ext::TrioYakFilter::yak_hash64(y, tf.k_mask);
            parent_data[(size_t)(x & carina_ext::TrioYakFilter::FAST_MASK)].push_back(((x >> carina_ext::TrioYakFilter::FAST_BITS) << 1) | hap_bit);
        };
        std::mt19937_64 rng(55123ULL);
        const char* bases = "ACGT";
        std::string seq(400, 'A');
        for (size_t i = 0; i < seq.size(); ++i) seq[i] = bases[rng() & 3u];
        for (size_t i = 180; i < 191; ++i) seq[i] = 'A';
        // Single-SNP overlapping cluster (9 consecutive k-mers -> rc1 = 1)
        for (size_t p = 40; p <= 48; ++p) add_kmer(seq.substr(p, 15), 0ULL);
        // Second spaced PAT cluster (gap 10 < 15 merges p=80,90 into one cluster -> total rc1 = 2)
        add_kmer(seq.substr(80, 15), 0ULL);
        add_kmer(seq.substr(90, 15), 0ULL);
        // Masked PAT hit spanning 11-bp HP -> excluded from r1/rc1
        add_kmer(seq.substr(178, 15), 0ULL);
        // Three spaced MAT clusters -> rc2 = 3
        add_kmer(seq.substr(120, 15), 1ULL);
        add_kmer(seq.substr(240, 15), 1ULL);
        add_kmer(seq.substr(245, 15), 1ULL);
        add_kmer(seq.substr(310, 15), 1ULL);
        // Exact single-SNP sequence with step=4 sampling (must give rc1=1, r1>=2)
        std::string s1(120, 'C');
        for (size_t i = 0; i < s1.size(); ++i) s1[i] = bases[rng() & 3u];
        for (size_t p = 30; p <= 44; ++p) add_kmer(s1.substr(p, 15), 0ULL);
        // Exact palindrome DNA string
        std::string half(100, 'A');
        for (size_t i = 0; i < half.size(); ++i) half[i] = bases[rng() & 3u];
        std::string pal = half + rc_dna(half);
        add_kmer(pal.substr(20, 15), 0ULL);
        add_kmer(pal.substr(165, 15), 0ULL);
        parent_rows::freeze(parent_data, tf);
        auto d1 = tf.count_seq_dual(seq, 11, 1);
        auto d2 = tf.count_seq_dual(rc_dna(seq), 11, 1);
        auto ds4 = tf.count_seq_dual(s1, 11, 4);
        auto dp1 = tf.count_seq_dual(pal, 11, 1);
        auto dp2 = tf.count_seq_dual(rc_dna(pal), 11, 1);
        bool ok_rand = true;
        for (int t = 0; t < 20; ++t) {
            std::string rs(260, 'A');
            for (size_t i = 0; i < rs.size(); ++i) rs[i] = bases[rng() & 3u];
            // Embed segments from seq so random strings carry real hits
            rs.replace(20, 40, seq.substr(35, 40));
            rs.replace(140, 40, seq.substr(235, 40));
            auto a = tf.count_seq_dual(rs, 11, 1);
            auto b = tf.count_seq_dual(rc_dna(rs), 11, 1);
            if (a.a1 != b.a1 || a.a2 != b.a2 || a.r1 != b.r1 || a.r2 != b.r2 || a.rc1 != b.rc1 || a.rc2 != b.rc2) ok_rand = false;
        }
        const bool ok_cnt = (d1.rc1 == 2 && d1.rc2 == 3 && d1.r1 == 11 && d1.r2 == 4 && d1.a1 == 12 && d1.a2 == 4);
        const bool ok_sym = (d1.a1 == d2.a1 && d1.a2 == d2.a2 && d1.r1 == d2.r1 && d1.r2 == d2.r2 && d1.rc1 == d2.rc1 && d1.rc2 == d2.rc2);
        const bool ok_s4 = (ds4.rc1 == 1 && ds4.r1 >= 3 && ds4.rc2 == 0);
        const bool ok_pal = (dp1.rc1 == 2 && dp1.rc1 == dp2.rc1 && dp1.r1 == dp2.r1);
        ok_cl = ok_cnt && ok_sym && ok_s4 && ok_pal && ok_rand;
        std::cout << "[trio_cluster_mirror_sym] cnt=" << ok_cnt << " sym=" << ok_sym
                  << " s4=" << ok_s4 << " pal=" << ok_pal << " rand=" << ok_rand
                  << " -> " << (ok_cl ? "PASS" : "FAIL") << "\n";
    }

    // Few reads: (a) two true reads outvote a third with an error; (b) two reads that agree, or a single read, replace
    // a base that no read shows; (c) of two reads that disagree one is taken, the same on either strand.
    bool ok_poa_m3 = false;
    {
        auto run_m3_case = [&](const std::string& draft_in, const std::vector<std::string>& reads, bool do_rc) -> std::pair<uint64_t, std::string> {
            const std::string p_2b = tdir + "/carina_test_poa_m3.2bit";
            carina_ext::PackedReadStore st;
            if (!st.open_for_write(p_2b, true)) return {UINT64_MAX, ""};
            for (size_t i = 0; i < reads.size(); ++i) {
                std::string rs = do_rc ? carina::revcomp_keep_n(reads[i]) : reads[i];
                carina::Hash128 h = carina_ext::fast_hash_seq128(rs);
                h.h1 ^= (uint64_t)(i + 1) * 0x9e3779b97f4a7c15ULL;
                st.append_seq(rs, 30.0f, 0u, false, h, 0u);
            }
            if (!st.finalize_and_mmap(false)) return {UINT64_MAX, ""};
            std::vector<carina::v10::ContigRecord> ct(1);
            ct[0].seq = do_rc ? carina::revcomp_keep_n(draft_in) : draft_in;
            ct[0].is_circular = false;
            std::vector<uint32_t> bc(reads.size(), 0u);
            std::vector<uint8_t> br(reads.size(), 255u);
            const uint64_t chg = settle(ct, st, 2, 0.0005);
            st.close_mapping();
            std::error_code ec; std::filesystem::remove(p_2b, ec);
            return {chg, ct[0].seq};
        };

        const std::string base_seq = rand_hpfree(1800, 9101);
        std::string draft_err = base_seq;
        mutate_hpc_snp(draft_err, 900); // zero_before = 31 unsupported 31-mers in draft
        const std::string want_base = carina::canonicalize_contig(base_seq, false);

        // 1-read single-base SNP error and 1-bp deletion error inside core window (away from 900)
        std::string r_snp = base_seq;
        mutate_hpc_snp(r_snp, 905);
        std::string r_del = base_seq;
        r_del.erase(905, 1);

        // (a1) 3-read (2 true + 1 SNP err): fixes draft_err -> base_seq exactly, fwd == rc!
        auto [c3s_f, s3s_f] = run_m3_case(draft_err, {base_seq, base_seq, r_snp}, false);
        auto [c3s_r, s3s_r] = run_m3_case(draft_err, {base_seq, base_seq, r_snp}, true);
        const bool ok_3s = (c3s_f > 0ULL && s3s_f == want_base && s3s_r == want_base && c3s_f == c3s_r);

        // (a2) 3-read (2 true + 1 del err): fixes draft_err -> base_seq exactly, fwd == rc!
        auto [c3d_f, s3d_f] = run_m3_case(draft_err, {base_seq, base_seq, r_del}, false);
        auto [c3d_r, s3d_r] = run_m3_case(draft_err, {base_seq, base_seq, r_del}, true);
        const bool ok_3d = (c3d_f > 0ULL && s3d_f == want_base && s3d_r == want_base && c3d_f == c3d_r);

        auto either_strand = [](const std::string& s) { return carina::canonicalize_contig(s, false); };
        auto [c2t_f, s2t_f] = run_m3_case(draft_err, {base_seq, base_seq}, false);
        auto [c1_f, s1_f] = run_m3_case(draft_err, {base_seq}, false);
        const bool ok_few = c2t_f > 0ULL && either_strand(s2t_f) == want_base && c1_f > 0ULL && either_strand(s1_f) == want_base;
        bool ok_two = true;
        for (const std::string& other : {r_snp, r_del}) {
            const std::string f = either_strand(run_m3_case(draft_err, {base_seq, other}, false).second), r = either_strand(run_m3_case(draft_err, {base_seq, other}, true).second);
            ok_two = ok_two && f == r && (f == want_base || f == either_strand(other));
        }
        ok_poa_m3 = ok_3s && ok_3d && ok_few && ok_two;
        std::cout << "[few_reads] r3_snp=" << ok_3s << " r3_del=" << ok_3d
                  << " agree=" << ok_few << " disagree=" << ok_two
                  << " -> " << (ok_poa_m3 ? "PASS" : "FAIL") << "\n";
    }

    // A long contig is indexed in pieces: the index holds exactly the seeds of the whole contig, each once, for contigs
    // shorter than a window, around the length of a piece and beyond, with repeats across the seams and any thread count.
    bool ok_pieces = true;
    {
        std::mt19937_64 irng(77);
        auto rle_random = [&](size_t n) { std::string s; char last = 'N'; while (s.size() < n) { const char c = "ACGT"[irng() & 3u]; if (c != last) { s += c; last = c; } } return s; };
        std::vector<std::string> v;
        for (size_t n : {30u, 60u, 104u, 105u, 5000u, (1u << 20) + 60u, (1u << 20) + 105u, (2u << 20) + 700u}) v.push_back(rle_random(n));
        const std::string unit = rle_random(900);
        for (size_t at = (1u << 20) - 3000; at < (1u << 20) + 2000; at += unit.size()) v.back().replace(at, unit.size(), unit); // a tandem repeat over the seam
        for (int nt : {1, 4}) for (int w : {37, 55}) {
            HpcIndex idx;
            idx.build_from_contigs(v, 51, w, nt);
            size_t n = 0;
            for (uint32_t c = 0; c < v.size(); ++c) {
                std::vector<HpcMin> mins;
                idx.extract_minimizers(v[c], mins);
                n += mins.size();
                for (const auto& m : mins) {
                    const auto* ke = idx.find_span(m.key, m.hash);
                    size_t hit = 0;
                    for (uint32_t j = 0; ke && j < ke->len; ++j) hit += idx.postings[(size_t)(ke->beg + j)] == HpcIndex::pack_val(c, m.ori, m.pos);
                    ok_pieces = ok_pieces && hit == 1;
                }
            }
            ok_pieces = ok_pieces && idx.postings.size() == n;
        }
        std::cout << "[contig_index_in_pieces] " << (ok_pieces ? "PASS" : "FAIL") << "\n";
    }

    // Homopolymer lengths. (a) Reads that lose bases of long runs more often than they gain some, and more so the longer
    // the run: the model learned from them, without the truth, makes far fewer errors than the median. (b) The calls do
    // not depend on the strand called forward, on the number of threads or on the order of the runs. (c) One stray
    // observation counts for nothing. (d) Equal-sequence haplotypes pool their reads without a preference for the reads
    // laid out on them, on either strand and in any order. (e) The length that the contig has already helps as far as it
    // is reliable, and one that is wrong half of the time does no harm.
    bool ok_hp_6d = false;
    {
        std::mt19937_64 hrng(1212);
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        struct Run { uint8_t base; int len; std::vector<RunObservation> seen; int now = 0; };
        std::vector<Run> runs;
        for (int i = 0; i < 150000; ++i) { // a genome in which half of the runs have one base, a quarter two, ...
            Run r{(uint8_t)(hrng() & 3u), 1, {}, 0};
            while (hrng() & 1u) ++r.len;
            if (i % 10 == 0) for (r.len = 8; uni(hrng) < 0.85; ) ++r.len; // and long ones are common enough to be learned
            std::map<int, uint32_t> n;
            const double loss = std::min(0.4, 0.0002 * std::pow((double)r.len, 2.4)), gain = 0.35 * loss;
            for (int k = 0; k < 14; ++k) {
                int l = r.len;
                while (l > 1 && uni(hrng) < loss) --l;
                if (l == r.len) while (uni(hrng) < gain) ++l;
                n[l] += 16u;
            }
            for (const auto& [l, w] : n) r.seen.push_back({l, w});
            r.now = r.len - (int)(r.len > 1 && uni(hrng) < 0.3 * loss); // corrected with the help of other reads
            runs.push_back(std::move(r));
        }
        auto learn = [](const std::vector<Run>& v, int nt) {
            RunLengthModel m;
            constexpr uint64_t block = RunLengthModel::kBlock;
            m.learn((v.size() + block - 1) / block, [&](uint64_t k, const auto& wanted, const auto& visit) {
                for (uint64_t i = k * block; i < std::min<uint64_t>(v.size(), (k + 1) * block); ++i) if (wanted(i)) visit(i, v[(size_t)i].base, v[(size_t)i].seen, v[(size_t)i].now);
            }, nt);
            return m;
        };
        auto errors = [](const RunLengthModel& m, const std::vector<Run>& v) { int k = 0; for (const auto& r : v) k += m.call(r.base, r.seen, r.now) != r.len; return k; };
        const RunLengthModel model = learn(runs, 4);
        auto silent = runs, coin = runs;
        for (auto& r : silent) r.now = 1; // says nothing about the length
        for (auto& r : coin) r.now = r.len + (int)(hrng() & 1u);
        const int wrong_with = errors(model, runs), wrong = errors(learn(silent, 4), silent), wrong_coin = errors(learn(coin, 4), coin);
        int wrong_median = 0;
        for (const auto& r : runs) {
            uint32_t all = 0, acc = 0;
            int med = 0;
            for (const auto& o : r.seen) all += o.weight;
            for (const auto& o : r.seen) if ((acc += o.weight) * 2u >= all) { med = o.len; break; }
            wrong_median += med != r.len;
        }
        const bool ok_better = wrong * 2 < wrong_median && wrong_with * 4 < wrong * 3;
        const bool ok_coin = wrong_coin * 20 < wrong * 21;

        auto other_strand = runs;
        for (auto& r : other_strand) r.base = (uint8_t)(3u - r.base);
        std::reverse(other_strand.begin(), other_strand.end());
        const RunLengthModel mirrored = learn(other_strand, 1);
        bool ok_same = true;
        for (size_t i = 0; i < runs.size(); ++i) ok_same = ok_same && model.call(runs[i].base, runs[i].seen, runs[i].now) == mirrored.call(other_strand[runs.size() - 1 - i].base, other_strand[runs.size() - 1 - i].seen, runs[i].now);
        const bool ok_stray = model.call(0u, {{3, 160u}, {40, 16u}}, 0) == 3;

        // (d) End-to-end 6D_nolay test: two equal-sequence diploid contigs h1 == h2 carrying C*5,
        //     where 2 erroneous C*4 reads are in h1's layout and 9 true C*5 reads are in h2's layout.
        //     With is_layout += 2.0 removed, h1 pools all 11 reads symmetrically and preserves C*5
        //     (instead of letting 2 layout reads at 14:2 outvote 9 reads), with exact RC & shuffle parity!
        const std::string fl_6d = rand_hpfree(1200, 7701);
        const std::string fr_6d = rand_hpfree(1200, 7702);
        const std::string true_c5 = fl_6d + "CCCCC" + fr_6d;
        const std::string err_c4  = fl_6d + "CCCC"  + fr_6d;
        auto run_nolay = [&](bool do_rc, bool rev_order) -> std::string {
            const std::string p_2b = tdir + "/carina_test_nolay.2bit";
            carina_ext::PackedReadStore st;
            if (!st.open_for_write(p_2b, true)) return "";
            std::vector<std::pair<std::string, int>> rlist; // (seq, layout_cid)
            for (int i = 0; i < 2; ++i) rlist.emplace_back(err_c4, 0);  // 2 err reads on h1 layout
            for (int i = 0; i < 9; ++i) rlist.emplace_back(true_c5, 1); // 9 true reads on h2 layout
            if (rev_order) std::reverse(rlist.begin(), rlist.end());
            std::vector<ContigLayout> lays(2);
            for (size_t i = 0; i < rlist.size(); ++i) {
                std::string rs = do_rc ? carina::revcomp_keep_n(rlist[i].first) : rlist[i].first;
                carina::Hash128 h = carina_ext::fast_hash_seq128(rs);
                h.h1 ^= (uint64_t)(i + 1) * 0x9e3779b97f4a7c15ULL;
                st.append_seq(rs, 30.0f, 0u, (i & 1u) != 0u, h, 0u);
                lays[(size_t)rlist[i].second].reads.push_back(LayoutRead{(uint32_t)i, 0, (int)rs.size(), 0u, 0u, {0, 0}});
            }
            if (!st.finalize_and_mmap(false)) return "";
            std::vector<carina::v10::ContigRecord> ct(2);
            ct[0].seq = do_rc ? carina::revcomp_keep_n(err_c4) : err_c4; // start h1 at C*4 so it MUST repair to C*5!
            ct[1].seq = do_rc ? carina::revcomp_keep_n(err_c4) : err_c4; // equal-sequence homologs h1 == h2!
            ct[0].is_circular = false; ct[1].is_circular = false;
            std::vector<uint8_t> ch = {1u, 2u};
            polish_contigs(ct, st, 2, 0.0005, &ch, &lays, nullptr);
            st.close_mapping();
            std::error_code ec; std::filesystem::remove(p_2b, ec);
            return ct[0].seq;
        };
        const std::string want_c5 = carina::canonicalize_contig(true_c5, false);
        const std::string s_fwd = run_nolay(false, false);
        const std::string s_rc  = run_nolay(true,  false);
        const std::string s_shf = run_nolay(false, true);
        const bool ok_nolay = (s_fwd == want_c5 && s_rc == want_c5 && s_shf == want_c5);

        ok_hp_6d = ok_better && ok_same && ok_stray && ok_nolay && ok_coin;
        std::cout << "[run_lengths] wrong=" << wrong << " with_contig=" << wrong_with << " with_doubtful_contig=" << wrong_coin << " median=" << wrong_median << " strand_threads_order=" << ok_same
                  << " stray=" << ok_stray << " pooled=" << ok_nolay << " -> " << (ok_hp_6d ? "PASS" : "FAIL") << "\n";
    }

    // (1) End-to-end unequal-posterior POA regression test across all 4 strand layouts (48 cases):
    //     2 true sister-assigned reads (prec_q=55) + 1 confident erroneous read (prec_q=255) across
    //     low & normal depth x {shadow-SNP, shadow-1bp-del, HP-del} x {fwd, rc} x 4 strand layouts.
    //     With the single-read majority cap (w_i <= S - w_i - 1), 0/48 injections & 48/48 exact repairs.
    bool ok_poa_unequal = false;
    {
        std::string bseq = rand_hpfree(2000, 4242);
        bseq.replace(960, 6, "AAAAAA");
        if (bseq[959] == 'A') bseq[959] = 'C';
        if (bseq[966] == 'A') bseq[966] = 'G';
        std::string dseq = bseq;
        mutate_hpc_snp(dseq, 900);
        mutate_hpc_snp(dseq, 935);
        std::string r_snp = bseq; mutate_hpc_snp(r_snp, 918);
        std::string r_del = bseq; r_del.erase(918, 1);
        std::string r_hp  = bseq; r_hp.erase(960, 1);
        const std::string bg = rand_hpfree(2000, 9999);
        const std::string want_ok = carina::canonicalize_contig(bseq, false);

        int n_inj = 0, n_fix = 0, n_tot = 0;
        for (bool normal_cov : {false, true}) {
            for (int kind = 0; kind < 3; ++kind) {
                const std::string& rerr = (kind == 0) ? r_snp : (kind == 1 ? r_del : r_hp);
                const std::string want_err = carina::canonicalize_contig(rerr, false);
                for (bool do_rc : {false, true}) {
                    for (int smask = 0; smask < 4; ++smask) {
                        ++n_tot;
                        const std::string p_2b = tdir + "/carina_test_unequal.2bit";
                        carina_ext::PackedReadStore st;
                        if (!st.open_for_write(p_2b, true)) { n_inj = 999; break; }
                        auto add = [&](const std::string& sq, uint64_t salt, bool pneg) {
                            std::string x = do_rc ? carina::revcomp_keep_n(sq) : sq;
                            auto h = carina_ext::fast_hash_seq128(x);
                            h.h1 ^= salt * 0x9e3779b97f4a7c15ULL;
                            st.append_seq(x, 30.0f, 0u, pneg, h, 0u);
                        };
                        add(bseq, 1, (smask & 1) != 0);
                        add(bseq, 2, (smask & 2) != 0);
                        add(rerr, 3, false);
                        std::vector<uint32_t> bc = {1u, 1u, 0u};
                        std::vector<uint8_t>  br = {200u, 200u, 255u};
                        if (normal_cov) {
                            for (int k = 0; k < 40; ++k) { add(bg, 100 + (uint64_t)k, (k & 1) != 0); bc.push_back(1u); br.push_back(255u); }
                        }
                        if (!st.finalize_and_mmap(false)) { n_inj = 999; break; }
                        std::vector<carina::v10::ContigRecord> ct(2);
                        ct[0].seq = do_rc ? carina::revcomp_keep_n(dseq) : dseq; ct[0].is_circular = false;
                        ct[1].seq = do_rc ? carina::revcomp_keep_n(bg) : bg; ct[1].is_circular = false;
                        settle(ct, st, 2, 0.002);
                        st.close_mapping();
                        std::error_code ec; std::filesystem::remove(p_2b, ec);
                        if (ct[0].seq == want_err) ++n_inj;
                        if (ct[0].seq == want_ok)  ++n_fix;
                    }
                }
            }
        }
        ok_poa_unequal = (n_inj == 0 && n_fix == n_tot);
        std::cout << "[test_poa_unequal_posterior_majority] inj=" << n_inj << "/" << n_tot
                  << " fix=" << n_fix << "/" << n_tot << " -> " << (ok_poa_unequal ? "PASS" : "FAIL") << "\n";
    }

    // (2) HP+2 10-own vs 14-sister (bq=186 -> prec_q 186 vs 69) diploid haplotype-preservation test:
    //     Two homologs differ ONLY by a +2 homopolymer (A*8 vs A*10, invisible in HPC space!).
    //     Draft on h1 carries an unsupported error near the HP; 10 own reads (bq=186) vs 14 sister
    //     reads (bq=186 on h2 -> prec_q=69 on h1) span the window. Raw prec_q/255 with the majority
    //     cap preserves 2.7:1 haplotype separation (10*186 > 14*69), repairing h1 to own A*8 (whereas
    //     a 0.5 affine weight floor compresses the ratio to 1.36:1 and overwrites h1 with sister A*10!).
    bool ok_poa_hp2_10v14 = false;
    {
        std::string fl = rand_hpfree(920, 8801);
        std::string fr = rand_hpfree(920, 8802);
        if (fl.back() == 'A') fl.back() = 'C';
        if (fr.front() == 'A') fr.front() = 'G';
        const std::string h1_true = fl + "AAAAAAAA" + fr;   // A*8 (own)
        const std::string h2_true = fl + "AAAAAAAAAA" + fr; // A*10 (+2 HP sister!)
        std::string h1_draft = h1_true;
        mutate_hpc_snp(h1_draft, 912); // unsupported draft error right beside the HP!
        const std::string want_h1 = carina::canonicalize_contig(h1_true, false);

        bool all_ok = true;
        for (bool do_rc : {false, true}) {
            const std::string p_2b = tdir + "/carina_test_hp2_10v14.2bit";
            carina_ext::PackedReadStore st;
            if (!st.open_for_write(p_2b, true)) { all_ok = false; break; }
            std::vector<uint32_t> bc;
            std::vector<uint8_t>  br;
            auto add = [&](const std::string& sq, uint64_t salt, uint32_t cid, uint8_t bq, bool pneg) {
                std::string x = do_rc ? carina::revcomp_keep_n(sq) : sq;
                auto h = carina_ext::fast_hash_seq128(x);
                h.h1 ^= salt * 0x9e3779b97f4a7c15ULL;
                st.append_seq(x, 30.0f, 0u, pneg, h, 0u);
                bc.push_back(cid);
                br.push_back(bq);
            };
            for (int k = 0; k < 10; ++k) add(h1_true, 10 + (uint64_t)k, 0u, 186u, (k & 1) != 0);
            for (int k = 0; k < 14; ++k) add(h2_true, 50 + (uint64_t)k, 1u, 186u, (k & 1) != 0);
            if (!st.finalize_and_mmap(false)) { all_ok = false; break; }
            std::vector<carina::v10::ContigRecord> ct(2);
            ct[0].seq = do_rc ? carina::revcomp_keep_n(h1_draft) : h1_draft; ct[0].is_circular = false;
            ct[1].seq = do_rc ? carina::revcomp_keep_n(h2_true)  : h2_true;  ct[1].is_circular = false;
            settle(ct, st, 2, 0.002);
            st.close_mapping();
            std::error_code ec; std::filesystem::remove(p_2b, ec);
            if (ct[0].seq != want_h1) all_ok = false;
        }
        ok_poa_hp2_10v14 = all_ok;
        std::cout << "[test_poa_hp2_het_10v14_preserved] ok=" << ok_poa_hp2_10v14
                  << " -> " << (ok_poa_hp2_10v14 ? "PASS" : "FAIL") << "\n";
    }


    // Of a read that shares an internal repeat with more others than can be compared with it (72 with 8 kb of 12) the overlaps
    // with those reads are found that stay in the graph as it does, however short, from either strand.
    bool ok_ovl_evict = false;
    {
        std::mt19937_64 rng(99127ULL);
        const char* bases = "ACGT";
        auto rand_seq = [&](size_t len) {
            std::string s(len, 'A');
            for (size_t i = 0; i < len; ++i) s[i] = bases[rng() & 3u];
            return s;
        };
        const std::string R = rand_seq(16000);
        const std::string uniqL = rand_seq(1000);
        const std::string uniqR = rand_seq(3500);
        const std::string uniqS = rand_seq(5800);
        const std::string focal     = uniqL + R.substr(0, 11000);          // 12,000 bp (0)
        const std::string long_dov  = R.substr(7500, 8500) + uniqR;        // 12,000 bp (1): 3.5 kb
        const std::string short_dov = R.substr(9800, 6200) + uniqS;        // 12,000 bp (2): 1.2 kb
        // Top-score_w high-overlap dovetail (shares 9.0 kb of R[2k..11k] + 3 kb flank): sits inside [0, cap_b)
        const std::string top_dov   = R.substr(2000, 9000) + rand_seq(3000); // 12,000 bp (3)

        std::vector<std::string> seqs;
        seqs.push_back(focal);     // 0
        seqs.push_back(long_dov);  // 1
        seqs.push_back(short_dov); // 2
        seqs.push_back(top_dov);   // 3
        // 6 genuine spanning reads across each of focal/long_dov/short_dov
        for (int i = 0; i < 6; ++i) {
            seqs.push_back(focal.substr((size_t)(100 + i * 40), 11500));
            seqs.push_back(long_dov.substr((size_t)(100 + i * 40), 11500));
            seqs.push_back(short_dov.substr((size_t)(100 + i * 40), 11500));
            seqs.push_back(top_dov.substr((size_t)(100 + i * 40), 11500));
        }
        // 72 partial-clip paralogs sharing R[2000..10000] (8 kb) crowding focal's bkt[1] > cap_b=64
        for (int i = 0; i < 72; ++i) {
            seqs.push_back(rand_seq(2000) + R.substr(2000, 8000) + rand_seq(2000));
        }
        // 72 partial-clip paralogs sharing R[8000..16000] (8 kb) crowding long_dov/short_dov's bkt[2] > cap_b=64
        for (int i = 0; i < 72; ++i) {
            seqs.push_back(rand_seq(2000) + R.substr(8000, 8000) + rand_seq(2000));
        }

        auto check_edges = [&](const std::vector<std::string>& in_seqs, const char* tag) {
            const std::string p2 = tdir + "/" + tag + ".2bit";
            const std::string td = tdir + "/" + tag + "_tmp";
            std::filesystem::create_directories(td);
            carina_ext::PackedReadStore st;
            if (!st.open_for_write(p2, true)) return std::tuple<bool, bool, bool>(false, true, false);
            for (const auto& raw_s : in_seqs) {
                std::string cs = raw_s;
                std::string rcs = carina::revcomp_keep_n(raw_s);
                bool fl = (rcs < cs);
                if (fl) cs = std::move(rcs);
                auto hh = carina_ext::fast_hash_seq128(cs);
                st.append_seq(cs, 30.0f, 0u, fl, hh, 0u);
            }
            if (!st.finalize_and_mmap(false)) return std::tuple<bool, bool, bool>(false, true, false);
            carina::v10::OvlGraph ovl = carina::v10::discover_overlaps(st, td, 1, 1e-4);
            st.close_mapping();
            std::remove(p2.c_str());
            std::filesystem::remove_all(td);
            bool has_long = false, has_short = false, keeps_top = false;
            for (const auto& e : ovl.dovetails) {
                uint32_t a = std::min(e.u, e.v), b = std::max(e.u, e.v);
                if (a == 0 && b == 1) has_long = true;
                if (a == 0 && b == 2) has_short = true;
                if (a == 0 && b == 3) keeps_top = true;
            }
            return std::tuple<bool, bool, bool>(has_long, has_short, keeps_top);
        };
        auto [hl_f, hs_f, kt_f] = check_edges(seqs, "ovl_fwd");
        std::vector<std::string> rc_seqs;
        rc_seqs.reserve(seqs.size());
        for (const auto& s : seqs) rc_seqs.push_back(carina::revcomp_keep_n(s));
        auto [hl_r, hs_r, kt_r] = check_edges(rc_seqs, "ovl_rc");
        ok_ovl_evict = hl_f && hs_f && kt_f && hl_r && hs_r && kt_r;
        std::cout << "[test_ovl_zero_eviction] long=" << (hl_f && hl_r)
                  << " short=" << (hs_f && hs_r)
                  << " keeps_top=" << (kt_f && kt_r)
                  << " rc=" << (hl_f == hl_r && hs_f == hs_r && kt_f == kt_r)
                  << (ok_ovl_evict ? " -> PASS" : " -> FAIL") << "\n";
    }


    // Thinned-read 2-read spanning containment (exact 0-diff + Myers triangle identity)
    // closes high-copy plasmids beside 30x chromosomes (1t==2t, shuffled, all-RC invariant)
    // without collapsing distinct PSV paralogs or shifted tandem repeat spans.
    bool ok_span_cont = false;
    {
        auto mk_dna = [](size_t len, uint64_t seed) {
            std::mt19937_64 g(seed);
            static const char B[4] = {'A', 'C', 'G', 'T'};
            std::string s(len, 'A');
            for (size_t i = 0; i < len; ++i) s[i] = B[g() & 3u];
            return s;
        };
        auto mut_dna = [](const std::string& s, double rate, uint64_t seed) {
            std::mt19937_64 g(seed);
            static const char B[4] = {'A', 'C', 'G', 'T'};
            std::string out = s;
            for (size_t i = 0; i < out.size(); ++i) {
                if ((double)(g() & 0xFFFFFFu) / (double)0x1000000u < rate) {
                    char c;
                    do { c = B[g() & 3u]; } while (c == out[i]);
                    out[i] = c;
                }
            }
            return out;
        };
        auto run_sg = [&](const std::vector<std::string>& reads, int nt, const std::string& tag) {
            const std::string td = tdir + "/span_var_" + tag;
            std::filesystem::create_directories(td);
            carina_ext::PackedReadStore st;
            st.open_for_write(td + "/r.2bit", true);
            for (const auto& s : reads) {
                std::string rcs = carina::revcomp_keep_n(s);
                const bool flip = (rcs < s);
                const std::string& canon = flip ? rcs : s;
                auto h = carina_ext::fast_hash_seq128(canon);
                st.append_seq(canon, 35.0f, 0u, flip, h, 0u);
            }
            st.finalize_and_mmap(true);
            auto ovl = discover_overlaps(st, td, nt, 0.0005);
            auto sg = assemble_string_graph(st, ovl, carina_ext::TrioYakFilter{}, nt);
            st.close_mapping();
            return sg;
        };
        // (A) 150 kb chr @ 30x (4.5 Mb) + 8 kb plasmid @ 300x (2.4 Mb, 6 kb reads) -> chr is mode (soft_keep~64),
        //     closes cleanly into 2/2 exact circles (1t==2t, shuffled, all-RC invariant).
        const std::string g_chr = mk_dna(150000, 11301);
        const std::string g_pls = mk_dna(8000,   11302);
        const std::string gc2 = g_chr + g_chr, gp2 = g_pls + g_pls;
        std::vector<std::string> reads;
        std::mt19937_64 rng(11303);
        for (int i = 0; i < 375; ++i) reads.push_back(gc2.substr(rng() % g_chr.size(), 12000));
        for (int i = 0; i < 400; ++i) reads.push_back(gp2.substr(rng() % g_pls.size(), 6000));
        auto sg2 = run_sg(reads, 2, "2t");
        auto sg1 = run_sg(reads, 1, "1t");
        std::vector<std::string> r_shuf = reads;
        std::shuffle(r_shuf.begin(), r_shuf.end(), std::mt19937_64(99));
        auto sg_sh = run_sg(r_shuf, 2, "shuf");
        std::vector<std::string> r_rc;
        r_rc.reserve(reads.size());
        for (const auto& s : reads) r_rc.push_back(carina::revcomp_keep_n(s));
        auto sg_rc = run_sg(r_rc, 2, "rc");

        auto ok2circ = [](const auto& sg) {
            if (sg.all_contigs.size() != 2) return false;
            std::vector<size_t> ls = {sg.all_contigs[0].seq.size(), sg.all_contigs[1].seq.size()};
            std::sort(ls.begin(), ls.end());
            return sg.all_contigs[0].is_circular && sg.all_contigs[1].is_circular &&
                   std::abs((long)ls[0] - 8000) <= 50 && std::abs((long)ls[1] - 150000) <= 50;
        };
        const bool ok_a = ok2circ(sg2) && ok2circ(sg1) && ok2circ(sg_sh) && ok2circ(sg_rc) &&
                          (sg2.all_contigs[0].seq == sg1.all_contigs[0].seq) &&
                          (sg2.all_contigs[1].seq == sg1.all_contigs[1].seq);

        // (B) Distinct PSV paralog protection (guard: no differences): 240x copy1 + 20x copy2 (1.5% PSVs) -> BOTH preserved!
        const std::string g_pls2 = mut_dna(g_pls, 0.015, 11309);
        const std::string gp2_2 = g_pls2 + g_pls2;
        std::vector<std::string> reads_psv;
        for (int i = 0; i < 375; ++i) reads_psv.push_back(gc2.substr(rng() % g_chr.size(), 12000));
        for (int i = 0; i < 320; ++i) reads_psv.push_back(gp2.substr(rng() % g_pls.size(), 6000));
        for (int i = 0; i < 30;  ++i) reads_psv.push_back(gp2_2.substr(rng() % g_pls2.size(), 6000));
        auto sg_psv = run_sg(reads_psv, 2, "psv");
        const std::string probe2 = g_pls2.substr(2000, 1000);
        const std::string probe2_rc = carina::revcomp_keep_n(probe2);
        bool has_p2 = false;
        for (const auto& c : sg_psv.all_contigs) {
            if (c.seq.find(probe2) != std::string::npos || c.seq.find(probe2_rc) != std::string::npos) has_p2 = true;
        }
        const bool ok_b = has_p2 && sg_psv.all_contigs.size() == 3;

        // (C) Shifted tandem repeat protection (Myers triangle guard): 2 exact tandem 2 kb monomers
        //     flanked by unique 15 kb arms at 180x (shifted monomer edge ex_12 != ex_1 + ex_2) -> full 34 kb preserved!
        const std::string mono = mk_dna(2000, 11315);
        const std::string g_tan = mk_dna(15000, 11316) + mono + mono + mk_dna(15000, 11317);
        std::vector<std::string> reads_tan;
        for (int i = 0; i < 650; ++i) {
            size_t p = rng() % (g_tan.size() - 9000);
            reads_tan.push_back(g_tan.substr(p, 9000));
        }
        auto sg_tan = run_sg(reads_tan, 2, "tan");
        const bool ok_c = (sg_tan.all_contigs.size() == 1 &&
                           std::abs((long)sg_tan.all_contigs[0].seq.size() - (long)g_tan.size()) <= 300);

        ok_span_cont = ok_a && ok_b && ok_c;
        std::cout << "[test_thinned_2read_span_containment] ok_a=" << ok_a
                  << " ok_b=" << ok_b << " ok_c=" << ok_c
                  << " n_a=" << sg2.all_contigs.size() << " n_psv=" << sg_psv.all_contigs.size()
                  << " tan_len=" << (sg_tan.all_contigs.empty() ? 0 : sg_tan.all_contigs[0].seq.size())
                  << (ok_span_cont ? " -> PASS" : " -> FAIL") << "\n";
    }


    // Unit-exact RLE-boundary circular seam polishing removes a planted 6-bp duplication
    // right at canonical pos 0 (5006 -> 5000 exact, 1t==2t, fw==rc) and handles L=0,1,2,3,5,250,999,4999,5000.
    bool ok_circ_pol = false;
    {
        auto mk_dna = [](size_t len, uint64_t seed) {
            std::mt19937_64 g(seed);
            static const char B[4] = {'A', 'C', 'G', 'T'};
            std::string s(len, 'A');
            for (size_t i = 0; i < len; ++i) s[i] = B[g() & 3u];
            return s;
        };
        // Edge lengths including empty, 1-bp, 2-bp, pure homopolymer "AAAAA" (rle_len=1 < 2), and odd lengths:
        bool ok_edge = true;
        {
            std::vector<carina::v10::ContigRecord> edge_c;
            std::vector<std::string> seqs = {"", "A", "AC", "ACG", "AAAAA", mk_dna(250, 61), mk_dna(999, 62), mk_dna(4999, 63)};
            for (const auto& s : seqs) {
                carina::v10::ContigRecord c;
                c.seq = s;
                c.is_circular = true;
                edge_c.push_back(std::move(c));
            }
            const std::string pe_2b = "circ_pol_edge.2b";
            carina_ext::PackedReadStore ne_st;
            bool ne_ok = ne_st.open_for_write(pe_2b, true);
            if (ne_ok) {
                std::string dummy = mk_dna(2500, 116099);
                ne_st.append_seq(dummy, 30.0f, 0u, false, carina_ext::fast_hash_seq128(dummy), 0u);
                ne_ok = ne_st.finalize_and_mmap(false);
            }
            if (ne_ok) {
                carina::v10::polish_contigs(edge_c, ne_st, 2, 0.001);
                ne_st.close_mapping();
            }
            std::error_code ece; std::filesystem::remove(pe_2b, ece);
            ok_edge = ne_ok && (edge_c.size() == seqs.size() && edge_c[0].seq.empty() && edge_c[4].seq == "AAAAA");
        }
        // Planted 6-bp seam duplication at canonical pos 0 of a 5,000-bp circle:
        std::string truth = carina::canonicalize_contig("AAAAAAAAC" + mk_dna(4991, 116001), true);
        std::string broken = truth.substr(0, 9) + truth; // 5009 bp, duplicated 9 bp (AAAAAAAAC) right at canonical pos 0
        auto run_pol = [&](int nt, bool flip_rc) {
            const std::string p_2b = "circ_pol_test.2b";
            carina_ext::PackedReadStore st;
            if (!st.open_for_write(p_2b, true)) return std::string();
            std::mt19937_64 g(116002);
            const std::string t2 = truth + truth;
            for (int i = 0; i < 60; ++i) {
                size_t p = (size_t)(g() % 5000u);
                std::string r = t2.substr(p, 2500);
                const bool is_rc = (flip_rc ^ ((g() & 1u) != 0u));
                if (is_rc) r = carina::revcomp(r);
                st.append_seq(r, 30.0f, 0u, is_rc, carina_ext::fast_hash_seq128(r), 0u);
            }
            if (!st.finalize_and_mmap(false)) return std::string();
            std::vector<carina::v10::ContigRecord> cs(1);
            cs[0].seq = broken;
            cs[0].is_circular = true;
            carina::v10::polish_contigs(cs, st, nt, 0.0004);
            st.close_mapping();
            std::error_code ec; std::filesystem::remove(p_2b, ec);
            return cs[0].seq;
        };
        // Also plant a 6-bp duplication at the RLE half-way point (rle_half) covered by two-frame opposite-cut circular polishing.
        size_t rle_tot = 0; char pv = 0;
        for (char ch : truth) { if (ch != pv) { ++rle_tot; pv = ch; } }
        size_t bp_half = 0, r_i = 0; pv = 0;
        for (size_t i = 0; i < truth.size(); ++i) {
            if (truth[i] != pv) { if (r_i == rle_tot / 2) { bp_half = i; break; } ++r_i; pv = truth[i]; }
        }
        std::string broken_half = truth.substr(0, bp_half) + truth.substr(bp_half, 6) + truth.substr(bp_half);
        auto run_pol_seq = [&](const std::string& draft, int nt, bool flip_rc) {
            const std::string p_2b = "circ_pol_test.2b";
            carina_ext::PackedReadStore st;
            if (!st.open_for_write(p_2b, true)) return std::string();
            std::mt19937_64 g(116002);
            const std::string t2 = truth + truth;
            for (int i = 0; i < 60; ++i) {
                size_t p = (size_t)(g() % 5000u);
                std::string r = t2.substr(p, 2500);
                const bool is_rc = (flip_rc ^ ((g() & 1u) != 0u));
                if (is_rc) r = carina::revcomp(r);
                st.append_seq(r, 30.0f, 0u, is_rc, carina_ext::fast_hash_seq128(r), 0u);
            }
            if (!st.finalize_and_mmap(false)) return std::string();
            std::vector<carina::v10::ContigRecord> cs(1);
            cs[0].seq = draft;
            cs[0].is_circular = true;
            carina::v10::polish_contigs(cs, st, nt, 0.0004);
            st.close_mapping();
            std::error_code ec; std::filesystem::remove(p_2b, ec);
            return cs[0].seq;
        };
        std::string s1 = run_pol(1, false);
        std::string s2 = run_pol(2, false);
        std::string sr = run_pol(2, true);
        std::string sh = run_pol_seq(broken_half, 2, false);
        ok_circ_pol = ok_edge && (s1 == truth) && (s1 == s2) && (s1 == sr) && (sh == truth);
        std::cout << "[test_circular_seam_polishing] edge=" << (int)ok_edge
                  << " len1=" << s1.size() << " eq_truth=" << (int)(s1 == truth)
                  << " eq_2t=" << (int)(s1 == s2) << " eq_rc=" << (int)(s1 == sr)
                  << " half_len=" << sh.size() << " half_eq=" << (int)(sh == truth)
                  << " -> " << (ok_circ_pol ? "PASS" : "FAIL") << "\n";
    }


    // Consecutive identical-key runs exceeding soft_keep collapse to exact RC-symmetric
    // {first, last} boundaries (O(L) on 100 kb STRs), while short microsatellites stay untouched.
    bool ok_str_collapse = false;
    {
        carina::v10::HpcIndex idx;
        idx.K = 51;
        idx.W = 17;
        idx.soft_keep = 64;
        idx.sketch_mask = 0ULL;
        auto mk_rep = [](const std::string& unit, size_t target_len) {
            std::string s;
            s.reserve(target_len + unit.size());
            while (s.size() < target_len) s += unit;
            s.resize(target_len);
            return s;
        };
        auto diff_w = [](size_t a, size_t b) { return a > b ? a - b : b - a; };
        std::vector<carina::v10::HpcMin> mf, mr;
        bool all_ok = true;
        size_t max_em = 0;
        for (const std::string& unit : {std::string("AT"), std::string("GAA"), std::string("TTAGGG")}) {
            std::string seq = mk_rep(unit, 100000);
            carina::RLESeq rf = carina::rle_encode(seq);
            carina::RLESeq rr = carina::rle_encode(carina::revcomp(seq));
            idx.extract_minimizers(rf.bases, mf);
            idx.extract_minimizers(rr.bases, mr);
            max_em = std::max(max_em, mf.size());
            const size_t n_rle = rf.bases.size();
            const bool ok_u = (mf.size() == 2 && mr.size() == 2) &&
                (mf[0].key == mf[1].key) && (mf[0].key == mr[0].key) && (mr[0].key == mr[1].key) &&
                (diff_w(mf[0].pos + mr[1].pos + (size_t)idx.K, n_rle) <= (size_t)idx.W) &&
                (diff_w(mf[1].pos + mr[0].pos + (size_t)idx.K, n_rle) <= (size_t)idx.W);
            if (!ok_u) all_ok = false;
        }
        std::string short_ms = mk_rep("CA", 90);
        carina::RLESeq rs = carina::rle_encode(short_ms);
        idx.extract_minimizers(rs.bases, mf);
        if (mf.size() <= 2 || mf.size() > (size_t)idx.soft_keep) all_ok = false;
        ok_str_collapse = all_ok;
        std::cout << "[test_str_linear_time] max_em=" << max_em << " short_em=" << mf.size()
                  << " ok=" << (int)ok_str_collapse << " -> " << (ok_str_collapse ? "PASS" : "FAIL") << "\n";
    }


    // Regression test: ShardedSpill keeps named spill files alive until close/release (safe on FUSE/NFS),
    // unlinks every shard cleanly on release/destruction, and fails closed (throws) on read/seek I/O error.
    bool ok_spill_fail_closed = false;
    {
        const std::string sdir = (std::filesystem::temp_directory_path() / ("carina_spill_test_" + std::to_string((long)::getpid()))).string();
        std::filesystem::remove_all(sdir);
        std::filesystem::create_directories(sdir);
        bool named_alive = false, rt_exact = false, unlinked_after = false, threw_on_err = false;
        {
            carina::v10::ovl_detail::ShardedSpill<uint64_t, 4> sp;
            sp.init(sdir, "unit", true);
            named_alive = sp.on_disk && !sp.paths[0].empty() && std::filesystem::exists(sp.paths[0]);
            std::vector<uint64_t> in_v = {11ULL, 22ULL, 33ULL, 44ULL};
            sp.append(0, in_v);
            std::vector<uint64_t> out_v;
            sp.read_and_release(0, out_v);
            rt_exact = (out_v == in_v);
            unlinked_after = sp.paths[0].empty();
            // Inject I/O error on shard 1 (closed fd with nonzero count -> must throw, never return empty!)
            sp.append(1, in_v);
            ::close(sp.fds[1]);
            try {
                sp.read_and_release(1, out_v);
            } catch (const std::runtime_error&) {
                threw_on_err = true;
            }
        }
        size_t leftover = 0;
        for (const auto& _e : std::filesystem::directory_iterator(sdir)) { (void)_e; ++leftover; }
        std::filesystem::remove_all(sdir);
        ok_spill_fail_closed = named_alive && rt_exact && unlinked_after && threw_on_err && (leftover == 0);
        std::cout << "[test_ovl_spill_raii_cleanup_and_fail_closed] alive=" << (int)named_alive
                  << " rt=" << (int)rt_exact << " unlinked=" << (int)unlinked_after
                  << " threw=" << (int)threw_on_err << " leftover=" << leftover
                  << " -> " << (ok_spill_fail_closed ? "PASS" : "FAIL") << "\n";
    }

    return (ok_pieces && ok1 && ok2 && ok_drop && ok_short && ok_poa && ok_dip && ok_shadow && ok_same_dup && ok_flip2 && ok_lowcov && ok_tie3 && ok_per_read && ok_unif && ok_rc_sym && ok_decoy && ok_rbud && ok_rec_post && ok_compact && ok_nsplit && ok_spec && ok_poa_rc && ok_mem && ok_yak && ok_spec_par && ok_cl && ok_poa_m3 && ok_hp_6d && ok_poa_unequal && ok_poa_hp2_10v14 && ok_ovl_evict && ok_span_cont && ok_circ_pol && ok_str_collapse && test_packed_read_store_mmap_vs_pread_bit_exact() && test_shown_versions_kLongest48_and_bg_diff_mol_llr() && ok_spill_fail_closed && test_polish_spill_is_exact_and_fails_closed() && test_checkpoint_vector_is_bounded()) ? 0 : 1;
}
