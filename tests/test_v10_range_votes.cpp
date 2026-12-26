#include "carina/v10/polish.hpp"
#include "carina/v10/polish_ranges.hpp"
#include <cstdlib>

#include <algorithm>
#include <filesystem>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <tuple>
#include <vector>

using namespace carina::v10::detail;
using Run = std::tuple<size_t, unsigned, unsigned, unsigned>;
using Ins = std::tuple<size_t, unsigned, unsigned, std::string, std::vector<uint16_t>>;

struct Alignment {
    int u_beg, u_end, v_beg;
    std::vector<uint32_t> cigar;
};

int main() {
    const size_t n = 2 * kVoteTile + 37;
    std::mt19937 rng(13);
    carina::RLESeq ref;
    for (size_t i = 0; i < n; ++i) {
        ref.bases += carina::code2base((uint8_t)(rng() % 4));
        ref.runs.push_back((i % 97 == 0) ? 65000 : 1 + rng() % 11);
    }
    std::vector<ColVote> expected(n);
    std::vector<uint8_t> cov((n + 15) / 16);
    std::vector<Ins> ins, received;
    std::vector<Run> longs, observed;
    std::vector<VoteMap> workers(7);
    const size_t origin = 3;

    // Plain scalar reference: visit every aligned token, never represent defaults.
    auto emit = [&](const Alignment& a, const carina::RLESeq& read, uint8_t neg, uint8_t w) {
        route_votes(workers[rng() % workers.size()], origin, ref, read, a, neg, w, 128);
        for (int b = a.u_beg / 16; b <= (a.u_end - 1) / 16; ++b)
            cov[b] = (uint8_t)std::min(8, 1 + cov[b]);
        if (!w) return;
        auto count = [w](uint16_t& x) { x = (uint16_t)std::min(65000, x + w); };
        size_t i = a.u_beg, j = a.v_beg;
        for (auto op : a.cigar) {
            const size_t len = op >> 2;
            if ((op & 3) == 1) {
                if (i && i < n && len && len <= 128 && j >= 2 && j + len + 2 <= read.bases.size()) {
                    std::vector<uint16_t> runs(read.runs.begin() + j, read.runs.begin() + j + len);
                    ins.emplace_back(i, neg, w, read.bases.substr(j, len), runs);
                }
                j += len;
            } else if ((op & 3) == 2) {
                for (size_t k = 0; k < len; ++k, ++i)
                    count(neg ? expected[i].del_n : expected[i].del_p);
            } else {
                for (size_t k = 0; k < len; ++k, ++i, ++j) {
                    if (j < 2 || j + 2 >= read.bases.size()) continue;
                    const uint8_t b = carina::base2code(read.bases[j]);
                    auto& v = expected[i];
                    count((neg ? v.bn : v.bp)[b]);
                    if (read.bases[j] == ref.bases[i]) {
                        const uint16_t rl = read.runs[j];
                        const int bin = std::min<int>(11, rl) - 1;
                        if (!rl || bin < 0 || bin >= 11) throw std::logic_error("test histogram index");
                        count((neg ? v.rhn : v.rhp)[bin]);
                        if (rl >= 11) longs.emplace_back(i, std::min<int>(rl, 65000), neg, w);
                    }
                }
            }
        }
        if (i != (size_t)a.u_end) throw std::logic_error("test CIGAR span");
    };

    emit({0, (int)n, 0, {(uint32_t)n << 2}}, ref, 1, 9);
    for (int k = 0; k < 14000; ++k) {
        const size_t left = k < 10000 ? kVoteTile - 19 : rng() % (n - 140);
        const unsigned gap = rng() % 3, ins_len = 1 + rng() % 130;
        Alignment a{(int)left, (int)(left + 19 + gap + 64), 0,
                    {19u << 2, (ins_len << 2) | 1u, (gap << 2) | 2u, 64u << 2, 5}};
        carina::RLESeq read;
        auto copy = [&](size_t p) {
            const unsigned r = rng() % 16;
            read.bases += r != 0 ? ref.bases[p] : carina::code2base(rng() % 4);
            read.runs.push_back(r > 2 ? ref.runs[p] : (uint16_t)(1 + rng() % 65535));
        };
        for (size_t i = 0; i < 19; ++i) copy(left + i);
        for (unsigned i = 0; i < ins_len; ++i) copy(i);
        for (size_t i = 0; i < 64; ++i) copy(left + 19 + gap + i);
        for (unsigned i = 0; i < 1 + (unsigned)(k & 3); ++i) copy(i);
        emit(a, read, k & 1, k < 10000 ? 16 : (uint8_t)(rng() % 17));
    }
    // The last base before the boundary and a trailing insertion on the far
    // side are handled by separate tiles. Zero-weight alignments count in depth.
    emit({(int)kVoteTile - 8, (int)kVoteTile, 2, {32, 5}}, ref, 0, 13);
    emit({(int)n - 4, (int)n, 0, {16}}, ref, 0, 0);
    VoteSweep s;
    for (size_t offset = 0; offset < n; offset += kVoteTile) {
        s.reset(std::min<size_t>(kVoteTile, n - offset), true);
        for (auto it = workers.rbegin(); it != workers.rend(); ++it)
            if (auto found = it->find(origin + offset / kVoteTile); found != it->end())
                s.merge(found->second, ref, offset);
        s.sweep(ref, offset);
        for (size_t i = 0; i < s.votes.size(); ++i) {
            const auto& x = s.votes[i];
            const auto& y = expected[offset + i];
            if (std::memcmp(&x, &y, sizeof(x)) != 0 || s.raw_cov[i / 16] != cov[(offset + i) / 16]) {
                std::cerr << "vote mismatch at token " << offset + i << '\n';
                return 1;
            }
        }
        for (const auto& v : s.long_runs) observed.emplace_back(v.pos_key, v.rl, v.pneg, v.wq);
        for (const auto& x : s.ins.obs) {
            std::string bases;
            for (size_t i = 0; i < x.len; ++i) bases += carina::code2base(s.ins.bases[x.tok_off + i]);
            auto first = s.ins.runs.begin() + x.tok_off;
            received.emplace_back(x.pos_key, x.pneg, x.wq, bases, std::vector<uint16_t>(first, first + x.len));
        }
    }
    std::sort(longs.begin(), longs.end()); std::sort(observed.begin(), observed.end());
    std::sort(ins.begin(), ins.end()); std::sort(received.begin(), received.end());
    if (longs != observed || ins != received) throw std::runtime_error("range event mismatch");
    std::cout << n << " columns, " << ins.size() << " insertions, " << longs.size() << " long runs: exact\n";

    // Multi-group routing & cid_hint_valid invalidation regression test (forced 20,000-token groups
    // with intentional orientation-flipping edge edits across rounds, verified at 1t and 2t!).
    {
        const char* env_tmp = std::getenv("CARINA_TEST_TMP");
        std::string tmp_base = env_tmp ? std::string(env_tmp) : std::string("/tmp");
        std::string store_p = tmp_base + "/rv_multigroup.2b";
        std::mt19937_64 mrng(20261224ULL);
        auto mk_seq = [&](size_t len) {
            static const char B[] = "ACGT";
            std::string s(len, 'A');
            for (size_t k = 0; k < len; ++k) s[k] = B[mrng() & 3u];
            return s;
        };
        // Two 36 kb contigs (2 groups under max_group_rle=18000):
        // - Shared 8 kb region [14000..22000]: truth[0] differs from shared_blk by 12 SNPs; truth[1] equals shared_blk.
        // - Draft[0] starts with shared_blk (0 SNPs vs shared_blk!) + end-flip AAAA -> Round 1 fixes Draft[0] to
        //   truth[0] (12 SNPs away) and flips canonical orientation (setting cid_hint_valid[0] = 0).
        // - Draft[1] starts with shared_blk + 3 SNPs at [16500, 18000, 19500], and its ONLY coverage over
        //   [15000..21000] comes from 12x short (3 kb) shared_blk reads that match Draft[0] with 0 mismatches in
        //   Round 1 (so they hint to cid=0 in Round 1 and MUST drop that hint & migrate to cid=1 in Round 2!).
        // - Draft[1] also has a 2-step edit on [30000..30100] (a second SNP fixed only in Round 2 by cid=1-hinted
        //   reads), catching always-set routed[rid]=1 in Group 0!
        std::vector<std::string> truths(2);
        std::vector<carina::v10::ContigRecord> draft(2);
        auto mut_b = [](char c) { return "ACGT"[((carina::base2code(c) + 1) & 3)]; };
        std::string shared_blk = mk_seq(8000);
        for (int c = 0; c < 2; ++c) {
            std::string t = mk_seq(36000);
            if (c == 0) {
                // Make first 40 bp palindromic with last 40 bp so a single interior SNP at pos 40
                // controls lexical canonicality: draft[0] has 'A' at pos 40 (< 'G' in RC -> non-flipped),
                // truth[0] has 'T' at pos 40 (> 'G' in RC -> Round 1 FLIPS cid=0 & sets cid_hint_valid[0]=0!).
                std::string end40 = mk_seq(40);
                t.replace(0, 40, end40);
                t.replace(t.size() - 40, 40, carina::revcomp(end40));
                t[40] = 'T';
                t[t.size() - 41] = 'C'; // RC[40] = 'G' < 'T', while draft[40] = 'A' < 'G'!
            } else {
                // Ensure Contig 1 stays strictly canonical (starts with AAAA, ends with AAAA -> RC starts TTTT)
                // so cid_hint_valid[1] stays 1 across rounds!
                for (int k = 0; k < 8; ++k) { t[k] = 'A'; t[t.size() - 1 - k] = 'A'; }
            }
            std::string blk = shared_blk;
            if (c == 0) {
                for (size_t k = 0; k < 12; ++k) blk[800 + k * 550] = mut_b(blk[800 + k * 550]);
            }
            t.replace(14000, 8000, blk);
            truths[c] = t;
            std::string d = t;
            if (c == 0) {
                d[40] = 'A';
                d.replace(14000, 8000, shared_blk); // matches shared_blk with 0 mismatches in Round 1!
            } else {
                // 3 SNPs inside shared_blk (only fixable in Round 2 once migrating reads drop stale cid=0 hint!)
                d[16500] = mut_b(d[16500]);
                d[18000] = mut_b(d[18000]);
                d[19500] = mut_b(d[19500]);
                // Dense edits + 6-bp del at 28000 on Contig 1 (needs Round 2 cid=1 hinted reads!)
                for (size_t k = 0; k < 18; ++k) d[28000 + k * 9] = mut_b(d[28000 + k * 9]);
                d.erase(28080, 6);
            }
            draft[c].name = "mg_c" + std::to_string(c);
            draft[c].seq = d;
            draft[c].is_circular = false;
            draft[c].dosage = 1;
        }
        carina_ext::PackedReadStore st;
        if (!st.open_for_write(store_p, true)) throw std::runtime_error("store open failed");
        uint64_t rid = 0;
        auto emit_rd = [&](const std::string& r) {
            st.append_seq((rid & 1u) ? carina::revcomp(r) : r, 30.0f, 0u, false, {rid + 1, rid + 100}, 0u);
            ++rid;
        };
        // Contig 0 reads: dense 28x across all of truth[0] (fixes Draft[0] from shared_blk -> truth[0] in Round 1!)
        for (int r = 0; r < 10; ++r) {
            emit_rd(truths[0].substr(0, 6000));
            emit_rd(truths[0].substr(truths[0].size() - 6000, 6000));
        }
        for (size_t p = 0; p + 6000 <= truths[0].size(); p += 220) emit_rd(truths[0].substr(p, 6000));
        // Contig 1 reads: OUTSIDE [15500..20500] cover flanks + 28000 densely; INSIDE [15500..20500] ONLY emit
        // 3.5 kb interior shared_blk reads that have 0 mismatches to Draft[0] vs 3 mismatches to Draft[1] in Round 1!
        for (int r = 0; r < 10; ++r) {
            emit_rd(truths[1].substr(0, 6000));
            emit_rd(truths[1].substr(truths[1].size() - 6000, 6000));
        }
        for (size_t p = 0; p + 5000 <= 15500; p += 300) emit_rd(truths[1].substr(p, 5000));
        for (size_t p = 20500; p + 5000 <= truths[1].size(); p += 300) emit_rd(truths[1].substr(p, 5000));
        // 7 cid=1-hinted reads spanning unique left flank [12000..14000] into shared_blk [14000..17600]
        // (anchored to Contig 1 -> hint_cid=1, chv[1]=1 -> routed ONCE in Group 1; carry truth[1] at 17000!).
        for (int r = 0; r < 8; ++r) emit_rd(truths[1].substr(12200 + (size_t)r * 40u, 5600));
        // 5 migrating shared_blk reads carrying competing alt base at pos 17000 (and truth at 16500/18000/19500):
        // - Correct: 5 alt < 8 truth -> keeps truth at 17000, fixes 16500/18000/19500!
        // - never_routed: migrating reads routed TWICE (10 alt > 8 truth -> flips 17000 -> KILLED!)
        // - always_routed: cid=1-hinted reads dropped in Group 0 (0 truth vs 5 alt -> flips 17000 -> KILLED!)
        // - del_hint_reset: migrating reads stuck on cid=0 (18000/19500 unfixed -> KILLED!)
        for (int r = 0; r < 5; ++r) {
            std::string rd = truths[1].substr(14500 + (size_t)r * 100u, 5800);
            size_t rel = 17000 - (14500 + (size_t)r * 100u);
            rd[rel] = mut_b(rd[rel]);
            emit_rd(rd);
        }
        // Additional migrating reads covering 18000 & 19500 (not 17000!)
        for (int rep = 0; rep < 3; ++rep) {
            for (size_t p = 17200; p + 4000 <= 21500; p += 500) emit_rd(truths[1].substr(p, 4000));
        }
        st.finalize_and_mmap(false);
        auto c_single = draft;
        auto c_multi1 = draft;
        auto c_multi2 = draft;
        const uint64_t chg_s  = carina::v10::polish_contigs(c_single, st, 1, 0.002, nullptr, nullptr, nullptr, 0ULL);
        const uint64_t chg_m1 = carina::v10::polish_contigs(c_multi1, st, 1, 0.002, nullptr, nullptr, nullptr, 18000ULL);
        const uint64_t chg_m2 = carina::v10::polish_contigs(c_multi2, st, 2, 0.002, nullptr, nullptr, nullptr, 18000ULL);
        if (chg_s == 0ULL || chg_m1 != chg_s || chg_m2 != chg_s) {
            throw std::runtime_error("multi-group change count mismatch: s=" + std::to_string(chg_s) +
                                     " m1=" + std::to_string(chg_m1) + " m2=" + std::to_string(chg_m2));
        }
        for (int c = 0; c < 2; ++c) {
            if (c_multi1[c].seq != c_single[c].seq || c_multi2[c].seq != c_single[c].seq) {
                throw std::runtime_error("multi-group sequence mismatch on contig " + std::to_string(c));
            }
        }
        st.close_mapping();
        std::remove(store_p.c_str());
        std::cout << "multi-group routing (cap=18000 vs single-group, 1t==2t, chg=" << chg_s << "): exact\n";
    }
}
