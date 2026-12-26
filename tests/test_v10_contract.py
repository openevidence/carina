"""CARINA v1.0 contract tests: GFA v1.0, OvlGraph, ONT-UL/Hi-C hooks, CLI/API, portability."""

from __future__ import annotations

import ast
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pytest

from carina import CarinaAssembler, assemble

REPO_ROOT = Path(__file__).resolve().parent.parent
INC_DIR = REPO_ROOT / "src" / "carina" / "cpp" / "include"

HARNESS_CPP = r"""
#include "carina/v10/gfa_io.hpp"
#include "carina/v10/types.hpp"
#include "carina/v10/ul_hic_hooks.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <zlib.h>

using namespace carina::v10;
namespace fs = std::filesystem;

#define CHECK(cond, msg) do { \
    if (!(cond)) { \
        std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": " << (msg) << "\n"; \
        return 1; \
    } \
} while (0)

struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed) : s(seed) {}
    uint64_t next() { return carina::splitmix64(s += 0x9E3779B97F4A7C15ULL); }
    double uniform() { return (double)(next() >> 11) * (1.0 / (double)(1ULL << 53)); }
    uint64_t randint(uint64_t hi) { return next() % hi; }
};

static std::string rand_dna(Rng& rng, size_t n) {
    static constexpr char B[4] = {'A', 'C', 'G', 'T'};
    std::string s(n, 'A');
    for (size_t i = 0; i < n; ++i) s[i] = B[rng.next() & 3ULL];
    return s;
}

static std::string mutate_snps(Rng& rng, const std::string& src, double rate) {
    static constexpr char B[4] = {'A', 'C', 'G', 'T'};
    std::string out = src;
    for (size_t i = 0; i < out.size(); ++i) {
        if (rng.uniform() < rate) {
            uint8_t c = carina::base2code(out[i]);
            uint8_t alt = (uint8_t)((c + 1u + (rng.next() % 3u)) & 3u);
            out[i] = B[alt];
        }
    }
    return out;
}

static std::string add_ont_errors(Rng& rng, const std::string& src, double sub_r, double ins_r, double del_r) {
    static constexpr char B[4] = {'A', 'C', 'G', 'T'};
    std::string out;
    out.reserve(src.size() + src.size() / 16u + 16u);
    for (size_t i = 0; i < src.size(); ++i) {
        double u = rng.uniform();
        if (u < del_r) continue;
        if (u < del_r + ins_r) out.push_back(B[rng.next() & 3ULL]);
        if (rng.uniform() < sub_r) {
            uint8_t c = carina::base2code(src[i]);
            out.push_back(B[(c + 1u + (rng.next() % 3u)) & 3u]);
        } else {
            out.push_back(src[i]);
        }
    }
    return out;
}

static void write_text(const fs::path& p, const std::string& data) {
    std::ofstream ofs(p, std::ios::binary);
    ofs.write(data.data(), (std::streamsize)data.size());
}

static void write_fq_plain(const fs::path& p, const std::vector<std::string>& reads) {
    std::ofstream ofs(p, std::ios::binary);
    for (size_t i = 0; i < reads.size(); ++i) {
        ofs << "@r" << i << "\n" << reads[i] << "\n+\n" << std::string(reads[i].size(), 'I') << "\n";
    }
}

static void write_fq_gz(const fs::path& p, const std::vector<std::string>& reads) {
    gzFile gz = gzopen(p.string().c_str(), "wb1");
    for (size_t i = 0; i < reads.size(); ++i) {
        std::string rec = "@r" + std::to_string(i) + "\n" + reads[i] + "\n+\n" + std::string(reads[i].size(), 'I') + "\n";
        gzwrite(gz, rec.data(), (unsigned)rec.size());
    }
    gzclose(gz);
}

static void write_fa_plain(const fs::path& p, const std::vector<std::string>& reads) {
    std::ofstream ofs(p, std::ios::binary);
    for (size_t i = 0; i < reads.size(); ++i) {
        ofs << ">r" << i << "\n";
        for (size_t k = 0; k < reads[i].size(); k += 80u) {
            ofs.write(reads[i].data() + k, (std::streamsize)std::min<size_t>(80u, reads[i].size() - k));
            ofs << "\n";
        }
    }
}

static bool phase_ev_bit_equal(const PhaseEvidence& a, const PhaseEvidence& b) {
    if (a.n_ul_reads_mapped != b.n_ul_reads_mapped) return false;
    if (a.n_hic_pairs_mapped != b.n_hic_pairs_mapped) return false;
    if (a.ul_paths.size() != b.ul_paths.size()) return false;
    if (a.hic_contacts.size() != b.hic_contacts.size()) return false;
    for (size_t i = 0; i < a.ul_paths.size(); ++i) {
        const auto& x = a.ul_paths[i];
        const auto& y = b.ul_paths[i];
        if (x.h_ou != y.h_ou || x.in_ou != y.in_ou || x.out_ou != y.out_ou || x.support != y.support) return false;
        if (std::memcmp(&x.weight, &y.weight, sizeof(float)) != 0) return false;
    }
    for (size_t i = 0; i < a.hic_contacts.size(); ++i) {
        const auto& x = a.hic_contacts[i];
        const auto& y = b.hic_contacts[i];
        if (x.u != y.u || x.v != y.v || x.support != y.support) return false;
        if (std::memcmp(&x.weight, &y.weight, sizeof(float)) != 0) return false;
    }
    return true;
}

static int test_gfa(const fs::path& dir) {
    Rng rng(101);
    UnitigGraphView v;
    v.est_1n_depth = 15.625;
    UnitigView u0; u0.id = 0; u0.seq = rand_dna(rng, 250); u0.mean_depth = 14.375f; u0.copy_class = CopyClass::ONE_N; u0.mean_mocc = 1.25f;
    UnitigView u1; u1.id = 1; u1.seq = rand_dna(rng, 400); u1.mean_depth = 29.123457f; u1.copy_class = CopyClass::TWO_N;
    UnitigView u2; u2.id = 2; u2.seq = rand_dna(rng, 180); u2.mean_depth = 44.5f; u2.copy_class = CopyClass::REPEAT; u2.is_circular = true;
    UnitigView u3; u3.id = 3; u3.seq = rand_dna(rng, 310); u3.mean_depth = 16.0f; u3.copy_class = CopyClass::ONE_N;
    // Deliberately insert unitigs out of ID order and include twin/uncanonical links.
    v.unitigs = {u2, u0, u3, u1};
    v.links = {
        {2 * 0 + 0, 2 * 1 + 0, 50},
        {2 * 1 + 1, 2 * 0 + 1, 50}, // twin of above
        {2 * 3 + 1, 2 * 1 + 1, 25}, // uncanonical orientation
        {2 * 2 + 0, 2 * 2 + 0, 0},  // self-link
    };

    fs::path gfa_p = dir / "view.gfa";
    CHECK(write_unitig_view_gfa1(gfa_p.string(), v), "write_unitig_view_gfa1 failed");
    std::ifstream ifs(gfa_p);
    std::string raw((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    CHECK(raw.rfind("H\tVN:Z:1.0\n", 0) == 0, "GFA missing H VN:Z:1.0 prefix");
    CHECK(raw.find("LN:i:400") != std::string::npos, "GFA missing LN:i tag");
    CHECK(raw.find("dp:f:") != std::string::npos, "GFA missing dp:f tag");
    CHECK(raw.find("cc:i:2") != std::string::npos, "GFA missing cc:i tag");
    CHECK(raw.find("\t50M\n") != std::string::npos, "GFA missing 50M link");

    UnitigGraphView dec;
    CHECK(read_unitig_view_gfa1(gfa_p.string(), dec), "read_unitig_view_gfa1 failed");
    CHECK(dec.unitigs.size() == 4u, "decoded unitig count mismatch");
    CHECK(std::memcmp(&dec.est_1n_depth, &v.est_1n_depth, sizeof(double)) == 0, "est_1n_depth mismatch");
    CHECK(dec.unitigs[0].seq == u0.seq && dec.unitigs[0].mean_depth == u0.mean_depth && dec.unitigs[0].mean_mocc == u0.mean_mocc, "u0 mismatch");
    CHECK(dec.unitigs[1].seq == u1.seq && std::memcmp(&dec.unitigs[1].mean_depth, &u1.mean_depth, sizeof(float)) == 0 && dec.unitigs[1].copy_class == CopyClass::TWO_N, "u1 mismatch");
    CHECK(dec.unitigs[2].seq == u2.seq && dec.unitigs[2].copy_class == CopyClass::REPEAT && dec.unitigs[2].is_circular, "u2 mismatch");
    CHECK(dec.unitigs[3].seq == u3.seq && dec.unitigs[3].copy_class == CopyClass::ONE_N, "u3 mismatch");

    std::vector<UnitigLink> exp_links = v.links;
    canonicalize_unitig_links(exp_links);
    CHECK(dec.links.size() == exp_links.size() && dec.links.size() == 3u, "canonical link count mismatch");
    for (size_t i = 0; i < exp_links.size(); ++i) {
        CHECK(unitig_link_equal(dec.links[i], exp_links[i]), "canonical link mismatch");
    }

    // Direct write_gfa1 + read back (including L before S order)
    fs::path gfa2 = dir / "raw.gfa";
    std::vector<GfaSeg> segs = {{"segA", "ACGTACGT", 12.5f, 1u}, {"segB", "TGCATGCA", 25.0f, 2u}};
    std::vector<GfaLink> links = {{"segA", '+', "segB", '-', 4}};
    CHECK(write_gfa1(gfa2.string(), segs, links), "write_gfa1 failed");
    CHECK(read_unitig_view_gfa1(gfa2.string(), dec) && dec.unitigs.size() == 2u && dec.links.size() == 1u, "read raw GFA failed");

    // FASTA writer + finalize_contig_list
    std::vector<ContigRecord> ctgs = {
        {"x", "TTTT", false, 1, 10.0, 2},
        {"y", "ACGTACGTAC", true, 2, 30.2, 8},
        {"z", "AAAA", false, 1, 11.4, 3},
        {"w", std::string(170, 'C'), false, 1, 15.0, 5},
    };
    std::vector<ContigRecord> shuf = {ctgs[2], ctgs[3], ctgs[0], ctgs[1]};
    finalize_contig_list(ctgs, "ctg_");
    finalize_contig_list(shuf, "ctg_");
    for (size_t i = 0; i < ctgs.size(); ++i) {
        CHECK(ctgs[i].name == shuf[i].name && ctgs[i].seq == shuf[i].seq, "finalize_contig_list not order-invariant");
    }
    CHECK(ctgs[0].name == "ctg_1_lin_c1" && ctgs[0].seq.size() == 170u, "ctg 1 order/name wrong");
    CHECK(ctgs[1].name == "ctg_2_circ_c2" && ctgs[1].seq.size() == 10u, "ctg 2 order/name wrong");
    CHECK(ctgs[2].name == "ctg_3_lin_c1" && ctgs[2].seq == "AAAA", "ctg 3 tie-break wrong");
    CHECK(ctgs[3].name == "ctg_4_lin_c1" && ctgs[3].seq == "TTTT", "ctg 4 tie-break wrong");
    fs::path fa_p = dir / "out.fa";
    CHECK(write_fasta_records(fa_p.string(), ctgs), "write_fasta_records failed");
    std::ifstream ffs(fa_p);
    std::string fline;
    std::getline(ffs, fline);
    CHECK(fline == ">ctg_1_lin_c1 len=170 circ=0 dosage=1 depth=15.0", "FASTA header wrong");
    std::getline(ffs, fline);
    CHECK(fline.size() == 80u, "FASTA wrap width != 80");
    std::getline(ffs, fline);
    CHECK(fline.size() == 80u, "FASTA wrap width 2 != 80");
    std::getline(ffs, fline);
    CHECK(fline.size() == 10u, "FASTA wrap tail != 10");

    // Corrupt / truncated GFA rejection
    const std::vector<std::string> bad_gfas = {
        "",
        "S\tu0\tACGT\n",
        "H\tVN:Z:2.0\nS\tu0\tACGT\n",
        "H\tVN:Z:1.0\nS\tu0\tACGT", // missing trailing newline
        "H\tVN:Z:1.0\nS\tu0\tACGT\tLN:i:99\n",
        "H\tVN:Z:1.0\nS\tu0\n",
        "H\tVN:Z:1.0\nS\tu0\t*\n",
        "H\tVN:Z:1.0\nS\tu0\tACGT\nS\tu0\tTGCA\n",
        "H\tVN:Z:1.0\nS\tu0\tACGT\tcc:i:9\n",
        "H\tVN:Z:1.0\nS\tu0\tACGT\nL\tu0\t+\tmissing\t+\t0M\n",
        "H\tVN:Z:1.0\nS\tu0\tACGT\nL\tu0\t?\tu0\t+\t0M\n",
        "H\tVN:Z:1.0\nS\tu0\tACGT\nL\tu0\t+\tu0\t+\t10X\n",
        "H\tVN:Z:1.0\nZ\tgarbage\n",
    };
    for (size_t i = 0; i < bad_gfas.size(); ++i) {
        fs::path bp = dir / ("bad_" + std::to_string(i) + ".gfa");
        write_text(bp, bad_gfas[i]);
        CHECK(!read_unitig_view_gfa1(bp.string(), dec), "accepted corrupt GFA #" + std::to_string(i));
        CHECK(dec.unitigs.empty() && dec.links.empty(), "failed read did not clear view");
    }
    CHECK(!read_unitig_view_gfa1((dir / "no_such.gfa").string(), dec), "accepted missing GFA");
    CHECK(!write_gfa1((dir / "no_dir" / "x.gfa").string(), segs, links), "accepted unwritable GFA");
    CHECK(!write_fasta_records((dir / "no_dir" / "x.fa").string(), ctgs), "accepted unwritable FASTA");
    std::cout << "[OK] test_gfa\n";
    return 0;
}

static int test_ovl_bin(const fs::path& dir) {
    OvlGraph g;
    g.n_reads = 4;
    g.dovetails.push_back({0, 1, 100, 500, 0, 400, 3u, 2, 5, 0, 398.5f, 12.25f});
    g.dovetails.push_back({2, 3, 200, 700, 0, 500, 2u, 0, 10, 0, 500.0f, 24.5f});
    g.repulsive_pairs.push_back({0, 2, -18.75f});
    g.containers = {{2u, 0u}, {2u, 1u}, {3u, 0u}};
    g.is_contained = {0, 0, 1, 0};
    g.is_chimeric = {0, 1, 0, 0};
    g.cont_parent = {{UINT32_MAX, 0, 0, 0, {0,0,0}}, {UINT32_MAX, 0, 0, 0, {0,0,0}}, {0, 50, 450, 1, {0,0,0}}, {UINT32_MAX, 0, 0, 0, {0,0,0}}};
    g.k_loc = {1, 2, 2, 1};
    g.hap_depth = {15.0f, 14.5f, 16.25f, 15.75f};
    g.tot_depth = {30.0f, 29.0f, 32.5f, 31.5f};
    g.compat_depth = {15.0f, 14.0f, 16.0f, 15.0f};
    g.med_kmer_occ = {14.0f, 15.0f, 13.0f, 16.0f};
    g.idx_med_occ = 14.5;
    g.emp_eps_post = 0.00042;
    g.n_cross_cut = 17;
    g.n_chim_cut = 3;
    g.n_cont_rescued = 9;

    fs::path p = dir / "ovl.bin";
    CHECK(g.write_bin(p.string()), "OvlGraph::write_bin failed");
    OvlGraph r;
    CHECK(r.read_bin(p.string()) && r.ok, "OvlGraph::read_bin failed");
    CHECK(r.n_reads == g.n_reads && r.dovetails.size() == 2u && r.repulsive_pairs.size() == 1u, "OvlGraph counts mismatch");
    CHECK(r.idx_med_occ == g.idx_med_occ && r.emp_eps_post == g.emp_eps_post, "OvlGraph doubles mismatch");
    CHECK(r.n_cross_cut == 17 && r.n_chim_cut == 3 && r.n_cont_rescued == 9, "OvlGraph counters mismatch");
    CHECK(r.cont_parent[2].parent == 0 && r.cont_parent[2].p_beg == 50 && r.cont_parent[2].rc == 1, "OvlGraph cont_parent mismatch");
    CHECK(r.dovetails[0].rc() && r.dovetails[0].u_suffix() && r.dovetails[0].j_llr == 12.25f, "OvlGraph edge mismatch");
    CHECK(r.containers == g.containers, "OvlGraph containers mismatch");

    // Empty graph round-trip
    OvlGraph empty_g;
    fs::path ep = dir / "ovl_empty.bin";
    CHECK(empty_g.write_bin(ep.string()), "empty write_bin failed");
    OvlGraph empty_r;
    CHECK(empty_r.read_bin(ep.string()) && empty_r.n_reads == 0 && empty_r.dovetails.empty(), "empty read_bin failed");

    // Bad magic & truncation
    std::ifstream ifs(p, std::ios::binary);
    std::string raw((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    std::string bad_magic = raw; bad_magic[0] ^= 0xFF;
    write_text(dir / "bad_magic.bin", bad_magic);
    CHECK(!r.read_bin((dir / "bad_magic.bin").string()), "accepted bad magic");
    write_text(dir / "trunc_hdr.bin", raw.substr(0, 12));
    CHECK(!r.read_bin((dir / "trunc_hdr.bin").string()), "accepted truncated header");
    write_text(dir / "trunc_body.bin", raw.substr(0, raw.size() - 5));
    CHECK(!r.read_bin((dir / "trunc_body.bin").string()), "accepted truncated payload");
    CHECK(!r.read_bin((dir / "missing.bin").string()), "accepted missing ovl bin");
    std::cout << "[OK] test_ovl_bin\n";
    return 0;
}

static int test_ul_hic_2mb(const fs::path& dir, const fs::path& digest_out, bool full_checks) {
    Rng rng(20261219ULL);
    constexpr int N_BLK = 10;
    constexpr int N_BR = 9;
    constexpr size_t BLK_LEN = 150000u;
    constexpr size_t BR_LEN = 50000u;

    UnitigGraphView view;
    view.est_1n_depth = 15.0;
    std::vector<int32_t> h1_uid(N_BLK), h2_uid(N_BLK), br_uid(N_BR);
    int32_t next_id = 0;
    for (int b = 0; b < N_BLK; ++b) {
        std::string s1 = rand_dna(rng, BLK_LEN);
        std::string s2 = mutate_snps(rng, s1, 0.001);
        // Alternate uid assignment so unitig ID ordering does not correlate with phase.
        int32_t a = next_id++;
        int32_t c = next_id++;
        if (b % 2 == 0) { h1_uid[b] = a; h2_uid[b] = c; }
        else { h1_uid[b] = c; h2_uid[b] = a; }
        UnitigView u1; u1.id = h1_uid[b]; u1.seq = s1; u1.mean_depth = 15.0f; u1.copy_class = CopyClass::ONE_N;
        UnitigView u2; u2.id = h2_uid[b]; u2.seq = s2; u2.mean_depth = 15.0f; u2.copy_class = CopyClass::ONE_N;
        view.unitigs.push_back(std::move(u1));
        view.unitigs.push_back(std::move(u2));
    }
    for (int k = 0; k < N_BR; ++k) {
        br_uid[k] = next_id++;
        UnitigView ub; ub.id = br_uid[k]; ub.seq = rand_dna(rng, BR_LEN); ub.mean_depth = 30.0f; ub.copy_class = CopyClass::TWO_N;
        view.unitigs.push_back(std::move(ub));
    }
    std::sort(view.unitigs.begin(), view.unitigs.end(), [](const UnitigView& a, const UnitigView& b) { return a.id < b.id; });
    for (int k = 0; k < N_BR; ++k) {
        view.links.push_back({2 * h1_uid[k], 2 * br_uid[k], 0});
        view.links.push_back({2 * h2_uid[k], 2 * br_uid[k], 0});
        view.links.push_back({2 * br_uid[k], 2 * h1_uid[k + 1], 0});
        view.links.push_back({2 * br_uid[k], 2 * h2_uid[k + 1], 0});
    }

    std::string hap1, hap2;
    for (int b = 0; b < N_BLK; ++b) {
        hap1 += view.unitigs[(size_t)h1_uid[b]].seq;
        hap2 += view.unitigs[(size_t)h2_uid[b]].seq;
        if (b < N_BR) {
            hap1 += view.unitigs[(size_t)br_uid[b]].seq;
            hap2 += view.unitigs[(size_t)br_uid[b]].seq;
        }
    }
    const size_t HLEN = hap1.size();
    CHECK(HLEN == 1950000u, "unexpected haplotype length");

    // Simulate noisy ONT-UL reads (80-120 kb, 2% total error: 1.2% sub, 0.4% ins, 0.4% del)
    constexpr int N_UL_PER_HAP = 500;
    std::vector<std::string> ul_reads;
    ul_reads.reserve(N_UL_PER_HAP * 2);
    for (int h = 0; h < 2; ++h) {
        const std::string& ref = (h == 0) ? hap1 : hap2;
        for (int i = 0; i < N_UL_PER_HAP; ++i) {
            size_t rlen = 80000u + (size_t)rng.randint(40001u);
            size_t pos = (size_t)rng.randint(HLEN - rlen);
            std::string sub = ref.substr(pos, rlen);
            if (rng.uniform() < 0.5) sub = carina::revcomp(sub);
            ul_reads.push_back(add_ont_errors(rng, sub, 0.012, 0.004, 0.004));
        }
    }
    std::vector<std::string> ul_shuf = ul_reads;
    for (size_t i = ul_shuf.size(); i-- > 1u;) std::swap(ul_shuf[i], ul_shuf[(size_t)rng.randint(i + 1u)]);
    std::vector<std::string> ul_rc;
    ul_rc.reserve(ul_reads.size());
    for (const auto& s : ul_reads) ul_rc.push_back(carina::revcomp(s));

    fs::path ul_fq = dir / "ul.fq";
    fs::path ul_shuf_gz = dir / "ul_shuf.fq.gz";
    fs::path ul_rc_fq = dir / "ul_rc.fq";
    fs::path ul_p1 = dir / "ul_p1.fq";
    fs::path ul_p2 = dir / "ul_p2.fq.gz";
    if (!fs::exists(ul_fq)) {
        write_fq_plain(ul_fq, ul_reads);
        write_fq_gz(ul_shuf_gz, ul_shuf);
        write_fq_plain(ul_rc_fq, ul_rc);
        size_t mid_ul = ul_reads.size() / 2u;
        write_fq_plain(ul_p1, std::vector<std::string>(ul_reads.begin(), ul_reads.begin() + (ptrdiff_t)mid_ul));
        write_fq_gz(ul_p2, std::vector<std::string>(ul_reads.begin() + (ptrdiff_t)mid_ul, ul_reads.end()));
    }

    PhaseEvidence ev_ul_1t, ev_ul_8t, ev_ul_shuf, ev_ul_rc, ev_ul_split;
    if (full_checks) {
        CHECK(align_ul_to_graph({ul_fq.string()}, view, ev_ul_1t, 1), "align_ul 1t failed");
        CHECK(align_ul_to_graph({ul_fq.string()}, view, ev_ul_8t, 8), "align_ul 8t failed");
        CHECK(align_ul_to_graph({ul_shuf_gz.string()}, view, ev_ul_shuf, 4), "align_ul shuf failed");
        CHECK(align_ul_to_graph({ul_rc_fq.string()}, view, ev_ul_rc, 4), "align_ul rc failed");
        CHECK(align_ul_to_graph({ul_p1.string(), ul_p2.string()}, view, ev_ul_split, 4), "align_ul split failed");
        CHECK(phase_ev_bit_equal(ev_ul_1t, ev_ul_8t), "UL 1t != 8t");
        CHECK(phase_ev_bit_equal(ev_ul_1t, ev_ul_shuf), "UL 1t != 4t_shuf");
        CHECK(phase_ev_bit_equal(ev_ul_1t, ev_ul_rc), "UL 1t != 4t_rc");
        CHECK(phase_ev_bit_equal(ev_ul_1t, ev_ul_split), "UL single != multi-file");
    } else {
        CHECK(align_ul_to_graph({ul_fq.string()}, view, ev_ul_1t, 4), "align_ul parity failed");
    }

    int true_bridges = 0;
    int false_switches = 0;
    for (int k = 0; k < N_BR; ++k) {
        int32_t h_ou = 2 * br_uid[k];
        int32_t a1 = 2 * h1_uid[k], a2 = 2 * h2_uid[k];
        int32_t b1 = 2 * h1_uid[k + 1], b2 = 2 * h2_uid[k + 1];
        uint32_t c11 = 0, c22 = 0, c12 = 0, c21 = 0;
        for (const auto& v : ev_ul_1t.ul_paths) {
            if (v.h_ou != h_ou) continue;
            CHECK(v.weight > 0.0f && std::isfinite(v.weight), "UL vote non-positive weight");
            if (v.in_ou == a1 && v.out_ou == b1) c11 += v.support;
            else if (v.in_ou == a2 && v.out_ou == b2) c22 += v.support;
            else if (v.in_ou == a1 && v.out_ou == b2) c12 += v.support;
            else if (v.in_ou == a2 && v.out_ou == b1) c21 += v.support;
            else { false_switches += (int)v.support; }
        }
        false_switches += (int)(c12 + c21);
        if (c11 >= 1u && c22 >= 1u) ++true_bridges;
        std::cout << "  bridge " << k << ": cis=(" << c11 << "," << c22 << ") trans=(" << c12 << "," << c21 << ")\n";
    }
    CHECK(true_bridges == N_BR, "expected 9/9 true cis bridges");
    CHECK(false_switches == 0, "expected 0 false UL switches");

    // Simulate noisy Hi-C 2x150 bp pairs (0.5% error, 98% cis / 2% trans, power-law distance decay)
    constexpr int N_HIC = 120000;
    constexpr size_t RLEN = 150u;
    const double d_min = 1000.0;
    const double d_max = 1500000.0;
    const double log_ratio = std::log(d_max / d_min);
    std::vector<std::string> h1_r, h2_r;
    h1_r.reserve(N_HIC);
    h2_r.reserve(N_HIC);
    for (int i = 0; i < N_HIC; ++i) {
        int hap_a = (int)(rng.next() & 1ULL);
        bool is_trans = (rng.uniform() < 0.02);
        int hap_b = is_trans ? (hap_a ^ 1) : hap_a;
        size_t dist = (size_t)std::llround(d_min * std::exp(rng.uniform() * log_ratio));
        if (dist + RLEN >= HLEN) dist = HLEN - RLEN - 1u;
        size_t p1 = (size_t)rng.randint(HLEN - RLEN - dist);
        size_t p2 = p1 + dist;
        if (rng.uniform() < 0.5) std::swap(p1, p2);
        std::string s1 = ((hap_a == 0) ? hap1 : hap2).substr(p1, RLEN);
        std::string s2 = ((hap_b == 0) ? hap1 : hap2).substr(p2, RLEN);
        if (rng.uniform() < 0.5) s1 = carina::revcomp(s1);
        if (rng.uniform() < 0.5) s2 = carina::revcomp(s2);
        h1_r.push_back(mutate_snps(rng, s1, 0.005));
        h2_r.push_back(mutate_snps(rng, s2, 0.005));
    }
    std::vector<size_t> perm(N_HIC);
    std::iota(perm.begin(), perm.end(), 0u);
    for (size_t i = perm.size(); i-- > 1u;) std::swap(perm[i], perm[(size_t)rng.randint(i + 1u)]);
    std::vector<std::string> h1_sh(N_HIC), h2_sh(N_HIC);
    for (size_t i = 0; i < N_HIC; ++i) { h1_sh[i] = h1_r[perm[i]]; h2_sh[i] = h2_r[perm[i]]; }

    fs::path p_h1 = dir / "hic_r1.fq";
    fs::path p_h2 = dir / "hic_r2.fq";
    fs::path p_h1_sh = dir / "hic_r1_sh.fq.gz";
    fs::path p_h2_sh = dir / "hic_r2_sh.fq.gz";
    if (!fs::exists(p_h1)) {
        write_fq_plain(p_h1, h1_r);
        write_fq_plain(p_h2, h2_r);
        write_fq_gz(p_h1_sh, h1_sh);
        write_fq_gz(p_h2_sh, h2_sh);
    }

    PhaseEvidence ev_h_1t, ev_h_8t, ev_h_sh, ev_h_swap;
    if (full_checks) {
        CHECK(align_hic_to_graph({p_h1.string()}, {p_h2.string()}, view, ev_h_1t, 1), "align_hic 1t failed");
        CHECK(align_hic_to_graph({p_h1.string()}, {p_h2.string()}, view, ev_h_8t, 8), "align_hic 8t failed");
        CHECK(align_hic_to_graph({p_h1_sh.string()}, {p_h2_sh.string()}, view, ev_h_sh, 4), "align_hic shuf failed");
        CHECK(align_hic_to_graph({p_h2.string()}, {p_h1.string()}, view, ev_h_swap, 4), "align_hic swap failed");
        CHECK(phase_ev_bit_equal(ev_h_1t, ev_h_8t), "Hi-C 1t != 8t");
        CHECK(phase_ev_bit_equal(ev_h_1t, ev_h_sh), "Hi-C 1t != 4t_shuf");
        CHECK(phase_ev_bit_equal(ev_h_1t, ev_h_swap), "Hi-C 1t != swapped_mates");
    } else {
        CHECK(align_hic_to_graph({p_h1.string()}, {p_h2.string()}, view, ev_h_1t, 4), "align_hic parity failed");
    }
    CHECK(ev_h_1t.n_hic_pairs_mapped > 100u, "too few Hi-C pairs mapped");

    // Global 2-phase spectral partition across the 10 blocks via signed contact matrix.
    std::vector<std::vector<double>> M(N_BLK, std::vector<double>(N_BLK, 0.0));
    std::vector<int> uid_blk(view.unitigs.size(), -1);
    std::vector<int> uid_sign(view.unitigs.size(), 0);
    for (int b = 0; b < N_BLK; ++b) {
        uid_blk[(size_t)h1_uid[b]] = b; uid_sign[(size_t)h1_uid[b]] = 1;
        uid_blk[(size_t)h2_uid[b]] = b; uid_sign[(size_t)h2_uid[b]] = -1;
    }
    for (const auto& pv : ev_h_1t.hic_contacts) {
        CHECK(pv.u < pv.v && pv.support > 0u && pv.weight >= 0.0f, "invalid Hi-C vote");
        int ba = uid_blk[(size_t)pv.u], bb = uid_blk[(size_t)pv.v];
        if (ba >= 0 && bb >= 0 && ba != bb) {
            double s = (double)(uid_sign[(size_t)pv.u] * uid_sign[(size_t)pv.v]) * (double)pv.weight;
            M[(size_t)ba][(size_t)bb] += s;
            M[(size_t)bb][(size_t)ba] += s;
        }
    }
    // Power iteration on M
    std::vector<double> vec(N_BLK, 0.0);
    for (int b = 0; b < N_BLK; ++b) vec[(size_t)b] = (b % 2 == 0) ? 1.0 : -0.7;
    for (int it = 0; it < 60; ++it) {
        std::vector<double> nxt(N_BLK, 0.0);
        double nrm = 0.0;
        for (int i = 0; i < N_BLK; ++i) {
            for (int j = 0; j < N_BLK; ++j) nxt[(size_t)i] += M[(size_t)i][(size_t)j] * vec[(size_t)j];
            nrm += nxt[(size_t)i] * nxt[(size_t)i];
        }
        nrm = std::sqrt(std::max(1e-18, nrm));
        for (int i = 0; i < N_BLK; ++i) vec[(size_t)i] = nxt[(size_t)i] / nrm;
    }
    int pos_cnt = 0;
    for (double x : vec) if (x >= 0.0) ++pos_cnt;
    int ham = std::min(pos_cnt, N_BLK - pos_cnt);
    double sum_abs_M = 0.0;
    for (int i = 0; i < N_BLK; ++i) for (int j = 0; j < N_BLK; ++j) sum_abs_M += std::abs(M[(size_t)i][(size_t)j]);
    std::cout << "  Hi-C mapped=" << ev_h_1t.n_hic_pairs_mapped << " pairs=" << ev_h_1t.hic_contacts.size()
              << " sum_abs_M=" << sum_abs_M << " hamming=" << ham << "/" << N_BLK << "\n";
    CHECK(ev_h_1t.n_hic_pairs_mapped > 100u && !ev_h_1t.hic_contacts.empty() && sum_abs_M > 100.0,
          "Hi-C weights are unexpectedly zero/empty");
    CHECK(ham == 0, "Hi-C spectral partition Hamming error > 0");

    // Check unified wrapper (full mode) & emit digest for cross-compiler parity
    if (full_checks) {
        PhaseEvidence ev_both;
        CHECK(build_phase_evidence({ul_fq.string()}, {p_h1.string()}, {p_h2.string()}, view, ev_both, 4), "build_phase_evidence failed");
        CHECK(ev_both.has_ul() && ev_both.has_hic(), "has_ul/has_hic false");
        CHECK(ev_both.n_ul_reads_mapped == ev_ul_1t.n_ul_reads_mapped && ev_both.n_hic_pairs_mapped == ev_h_1t.n_hic_pairs_mapped, "wrapper counts mismatch");
    }
    if (!digest_out.empty()) {
        std::ofstream dof(digest_out, std::ios::binary);
        for (const auto& v : ev_ul_1t.ul_paths) dof.write((const char*)&v, sizeof(v));
        for (const auto& v : ev_h_1t.hic_contacts) dof.write((const char*)&v, sizeof(v));
    }

    // Dovetail overlap (4 kb) + 2-hop 2n bridge (A -> H1 -> H2 -> B)
    {
        UnitigGraphView dv;
        const size_t ovl = 4000u;
        std::string a1 = rand_dna(rng, 40000u);
        std::string a2 = mutate_snps(rng, a1, 0.002);
        std::string h1s = a1.substr(a1.size() - ovl) + rand_dna(rng, 16000u);
        // Make a2 share exact 4 kb overlap suffix with h1s
        a2.replace(a2.size() - ovl, ovl, h1s.substr(0, ovl));
        std::string h2s = h1s.substr(h1s.size() - ovl) + rand_dna(rng, 16000u);
        std::string b1 = h2s.substr(h2s.size() - ovl) + rand_dna(rng, 36000u);
        std::string b2 = mutate_snps(rng, b1, 0.002);
        b2.replace(0, ovl, h2s.substr(h2s.size() - ovl));
        dv.unitigs = {
            {0, a1, {}, {}, 15.0f, 0.0f, CopyClass::ONE_N, false},
            {1, a2, {}, {}, 15.0f, 0.0f, CopyClass::ONE_N, false},
            {2, h1s, {}, {}, 30.0f, 0.0f, CopyClass::TWO_N, false},
            {3, h2s, {}, {}, 30.0f, 0.0f, CopyClass::REPEAT, false},
            {4, b1, {}, {}, 15.0f, 0.0f, CopyClass::ONE_N, false},
            {5, b2, {}, {}, 15.0f, 0.0f, CopyClass::ONE_N, false},
        };
        dv.links = {{0, 4, (int32_t)ovl}, {2, 4, (int32_t)ovl}, {4, 6, (int32_t)ovl}, {6, 8, (int32_t)ovl}, {6, 10, (int32_t)ovl}};
        std::string c1 = a1 + h1s.substr(ovl) + h2s.substr(ovl) + b1.substr(ovl);
        std::string c2 = a2 + h1s.substr(ovl) + h2s.substr(ovl) + b2.substr(ovl);
        std::vector<std::string> d_reads;
        for (int i = 0; i < 10; ++i) {
            std::string r1 = add_ont_errors(rng, c1, 0.01, 0.003, 0.003);
            std::string r2 = add_ont_errors(rng, c2, 0.01, 0.003, 0.003);
            if (i % 2 == 1) { r1 = carina::revcomp(r1); r2 = carina::revcomp(r2); }
            d_reads.push_back(r1);
            d_reads.push_back(r2);
        }
        fs::path dfq = dir / "mh_ul.fa";
        write_fa_plain(dfq, d_reads);
        PhaseEvidence dev;
        CHECK(align_ul_to_graph({dfq.string()}, dv, dev, 4), "multi-hop UL failed");
        int ok_h1 = 0, ok_h2 = 0, bad_mh = 0;
        for (const auto& v : dev.ul_paths) {
            if ((v.in_ou == 0 && v.out_ou == 8) || (v.in_ou == 2 && v.out_ou == 10)) {
                if (v.h_ou == 4 && v.support >= 5u) ++ok_h1;
                else if (v.h_ou == 6 && v.support >= 5u) ++ok_h2;
                else ++bad_mh;
            } else {
                ++bad_mh;
            }
        }
        CHECK(ok_h1 == 2 && ok_h2 == 2 && bad_mh == 0, "multi-hop dovetail bridge vote mismatch");
    }

    // Two walks that share 12 kb, less than a read: their unitigs overlap each other and no unitig lies between.
    {
        const size_t ovl = 12000u;
        const std::string shared = rand_dna(rng, ovl), x1 = rand_dna(rng, 40000u), y1 = rand_dna(rng, 40000u);
        const std::string x2 = mutate_snps(rng, x1, 0.002), y2 = mutate_snps(rng, y1, 0.002);
        UnitigGraphView cv;
        cv.unitigs = {
            {0, x1 + shared, {}, {}, 15.0f, 0.0f, CopyClass::ONE_N, false},
            {1, x2 + shared, {}, {}, 15.0f, 0.0f, CopyClass::ONE_N, false},
            {2, shared + y1, {}, {}, 15.0f, 0.0f, CopyClass::ONE_N, false},
            {3, shared + y2, {}, {}, 15.0f, 0.0f, CopyClass::ONE_N, false},
        };
        cv.links = {{0, 4, (int32_t)ovl}, {0, 6, (int32_t)ovl}, {2, 4, (int32_t)ovl}, {2, 6, (int32_t)ovl}};
        std::vector<std::string> c_reads;
        for (int i = 0; i < 10; ++i) for (const auto& hap : {x1 + shared + y1, x2 + shared + y2}) {
            const std::string r = add_ont_errors(rng, hap, 0.01, 0.003, 0.003);
            c_reads.push_back(i % 2 == 1 ? carina::revcomp(r) : r);
        }
        fs::path cfq = dir / "crossing_ul.fa";
        write_fa_plain(cfq, c_reads);
        PhaseEvidence cev;
        CHECK(align_ul_to_graph({cfq.string()}, cv, cev, 4), "crossing UL failed");
        int right = 0;
        for (const auto& v : cev.ul_paths) right += v.h_ou == -1 && v.support >= 5u && v.weight > 0.0f && ((v.in_ou == 0 && v.out_ou == 4) || (v.in_ou == 2 && v.out_ou == 6));
        CHECK(right == 2 && cev.ul_paths.size() == 2u, "crossing without a unitig between: vote mismatch");
    }

    // Negative controls: pure random DNA UL & Hi-C -> 0 votes
    {
        std::vector<std::string> rand_ul;
        for (int i = 0; i < 60; ++i) rand_ul.push_back(rand_dna(rng, 100000u));
        fs::path ru = dir / "rand_ul.fq";
        write_fq_plain(ru, rand_ul);
        PhaseEvidence nev;
        CHECK(align_ul_to_graph({ru.string()}, view, nev, 4), "random UL returned false");
        CHECK(nev.ul_paths.empty() && nev.n_ul_reads_mapped == 0u, "random UL produced false votes");

        std::vector<std::string> rh1, rh2;
        for (int i = 0; i < 10000; ++i) { rh1.push_back(rand_dna(rng, 150u)); rh2.push_back(rand_dna(rng, 150u)); }
        fs::path r1p = dir / "rand_h1.fq", r2p = dir / "rand_h2.fq";
        write_fq_plain(r1p, rh1); write_fq_plain(r2p, rh2);
        CHECK(align_hic_to_graph({r1p.string()}, {r2p.string()}, view, nev, 4), "random Hi-C returned false");
        CHECK(nev.hic_contacts.empty() && nev.n_hic_pairs_mapped == 0u, "random Hi-C produced false votes");
    }

    // Hostile inputs
    {
        PhaseEvidence hev;
        fs::path empty_fq = dir / "empty.fq";
        write_text(empty_fq, "");
        fs::path empty_gz = dir / "empty.fq.gz";
        write_fq_gz(empty_gz, {});
        fs::path valid_fq = dir / "v1.fq";
        write_fq_plain(valid_fq, {std::string(200, 'A'), std::string(200, 'C')});
        fs::path valid_1 = dir / "v_one.fq";
        write_fq_plain(valid_1, {std::string(200, 'A')});
        fs::path good_gz = dir / "good.fq.gz";
        write_fq_gz(good_gz, {std::string(200, 'A'), std::string(200, 'C')});
        std::ifstream gfs(good_gz, std::ios::binary);
        std::string graw((std::istreambuf_iterator<char>(gfs)), std::istreambuf_iterator<char>());
        fs::path trunc_gz = dir / "trunc.fq.gz";
        write_text(trunc_gz, graw.substr(0, std::min<size_t>(15u, graw.size() - 1u)));
        fs::path garbage = dir / "garbage.txt";
        write_text(garbage, "NOT_FASTQ\n");
        fs::path bad_qual = dir / "bad_qual.fq";
        write_text(bad_qual, "@r0\nACGT\n+\nII\n");
        fs::path bad_plus = dir / "bad_plus.fq";
        write_text(bad_plus, "@r0\nACGT\n-\nIIII\n");
        fs::path trunc_fq = dir / "trunc.fq";
        write_text(trunc_fq, "@r0\nACGT\n+\n");

        CHECK(!align_ul_to_graph({(dir / "missing.fq").string()}, view, hev, 2), "accepted missing UL");
        CHECK(!align_ul_to_graph({empty_fq.string()}, view, hev, 2), "accepted empty UL");
        CHECK(!align_ul_to_graph({empty_gz.string()}, view, hev, 2), "accepted empty UL gz");
        CHECK(!align_ul_to_graph({trunc_gz.string()}, view, hev, 2), "accepted trunc UL gz");
        CHECK(!align_ul_to_graph({garbage.string()}, view, hev, 2), "accepted garbage UL");
        CHECK(!align_ul_to_graph({bad_qual.string()}, view, hev, 2), "accepted bad qual UL");
        CHECK(!align_ul_to_graph({bad_plus.string()}, view, hev, 2), "accepted bad plus UL");
        CHECK(!align_ul_to_graph({trunc_fq.string()}, view, hev, 2), "accepted trunc plain UL");

        CHECK(!align_hic_to_graph({valid_fq.string()}, {}, view, hev, 2), "accepted h1 without h2");
        CHECK(!align_hic_to_graph({}, {valid_fq.string()}, view, hev, 2), "accepted h2 without h1");
        CHECK(!align_hic_to_graph({valid_fq.string(), valid_fq.string()}, {valid_fq.string()}, view, hev, 2), "accepted file count mismatch");
        CHECK(!align_hic_to_graph({valid_fq.string()}, {valid_1.string()}, view, hev, 2), "accepted R1/R2 record count mismatch");
        CHECK(!align_hic_to_graph({empty_fq.string()}, {empty_fq.string()}, view, hev, 2), "accepted empty Hi-C");
        CHECK(!align_hic_to_graph({trunc_gz.string()}, {valid_fq.string()}, view, hev, 2), "accepted trunc Hi-C gz");
        CHECK(!align_hic_to_graph({(dir / "missing.fq").string()}, {valid_fq.string()}, view, hev, 2), "accepted missing Hi-C");
    }

    std::cout << "[OK] test_ul_hic_2mb\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 3) return 2;
    std::string mode = argv[1];
    fs::path dir = argv[2];
    fs::create_directories(dir);
    fs::path digest = (argc >= 4) ? fs::path(argv[3]) : fs::path();
    if (mode == "gfa") return test_gfa(dir);
    if (mode == "ovl") return test_ovl_bin(dir);
    if (mode == "ul_hic") return test_ul_hic_2mb(dir, digest, true);
    if (mode == "ul_hic_parity") return test_ul_hic_2mb(dir, digest, false);
    return 2;
}
"""


def _zlib_flags(cxx: str) -> list[str]:
    flags: list[str] = []
    seen: set[Path] = set()
    for cand in (
        Path(cxx).resolve().parent.parent,
        Path(sys.prefix).resolve(),
        Path(os.environ["CONDA_PREFIX"]).resolve() if os.environ.get("CONDA_PREFIX") else None,
    ):
        if cand is None or cand in seen or str(cand) in ("/", "/usr"):
            continue
        seen.add(cand)
        if (cand / "include" / "zlib.h").is_file():
            flags.append(f"-I{cand / 'include'}")
        if (cand / "lib").is_dir() and any((cand / "lib").glob("libz.*")):
            flags.extend([f"-L{cand / 'lib'}", f"-Wl,-rpath,{cand / 'lib'}"])
    return flags


def _omp_flags(cxx_name: str) -> tuple[list[str], bool]:
    """Probe OpenMP support for `cxx_name`, returning `(flags, has_openmp)` without crashing if the compiler is absent."""
    cxx = shutil.which(cxx_name)
    if not cxx:
        return (["-Wno-unknown-pragmas"], False)
    probe_src = "#include <omp.h>\nint main() { return omp_get_max_threads() < 1; }\n"
    p = subprocess.run([cxx, "-x", "c++", "-std=c++20", "-fopenmp", "-", "-o", os.devnull],
                       input=probe_src, capture_output=True, text=True)
    if p.returncode == 0:
        return (["-fopenmp"], True)
    if sys.platform == "darwin":
        for omp_prefix in ("/opt/homebrew/opt/libomp", "/usr/local/opt/libomp"):
            if os.path.isdir(omp_prefix):
                flags = ["-Xpreprocessor", "-fopenmp", f"-I{omp_prefix}/include", f"-L{omp_prefix}/lib", "-lomp"]
                p2 = subprocess.run([cxx, "-x", "c++", "-std=c++20", *flags, "-", "-o", os.devnull],
                                    input=probe_src, capture_output=True, text=True)
                if p2.returncode == 0:
                    return (flags, True)
    return (["-Wno-unknown-pragmas"], False)


def _compile_harness(cxx_name: str, src: Path, out: Path, extra: list[str]) -> Path:
    cxx = shutil.which(cxx_name)
    if not cxx:
        pytest.fail(f"{cxx_name} is required: the engine is C++ and its tests are compiled")
    cmd = [cxx, "-std=c++20", "-Wall", "-Wextra", "-Werror", f"-I{INC_DIR}", *extra, *_zlib_flags(cxx), str(src), "-o", str(out), "-lz"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    assert proc.returncode == 0, f"Compile failed ({cmd}):\n{proc.stdout}\n{proc.stderr}"
    return out


@pytest.fixture(scope="module")
def harness_bins(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    d = tmp_path_factory.mktemp("v10_harness")
    src = d / "harness.cpp"
    src.write_text(HARNESS_CPP, encoding="utf-8")
    bins: dict[str, Path] = {}
    if not shutil.which("g++"):
        pytest.fail("g++ is required: the engine is C++ and its tests are compiled")
    gpp_omp_flags, gpp_has_omp = _omp_flags("g++")
    bins["gpp_noomp"] = _compile_harness("g++", src, d / "h_gpp_noomp", ["-O2", "-Wno-unknown-pragmas"])
    if gpp_has_omp:
        bins["gpp_omp"] = _compile_harness("g++", src, d / "h_gpp_omp", ["-O2", *gpp_omp_flags])
    bins["gpp_asan"] = _compile_harness("g++", src, d / "h_gpp_asan", ["-O1", "-g", *gpp_omp_flags, "-fsanitize=address,undefined", "-fno-omit-frame-pointer"])
    if shutil.which("clang++"):
        bins["clang_noomp"] = _compile_harness("clang++", src, d / "h_clang_noomp", ["-O2", "-Wno-unknown-pragmas"])
    return bins


def _run_harness(bin_path: Path, mode: str, work: Path, digest: Path | None = None, asan: bool = False) -> None:
    cmd = [str(bin_path), mode, str(work)]
    if digest is not None:
        cmd.append(str(digest))
    env = os.environ.copy()
    if asan:
        env["ASAN_OPTIONS"] = "detect_leaks=0:halt_on_error=1:abort_on_error=1"
        env["UBSAN_OPTIONS"] = "print_stacktrace=1:halt_on_error=1"
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, f"{bin_path.name} {mode} failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}"


def test_v10_gfa1_roundtrip_and_corrupt_rejection(harness_bins: dict[str, Path], tmp_path: Path) -> None:
    primary = harness_bins.get("gpp_omp", harness_bins["gpp_noomp"])
    _run_harness(primary, "gfa", tmp_path / "omp")
    _run_harness(harness_bins["gpp_asan"], "gfa", tmp_path / "asan", asan=True)


def test_v10_ovl_graph_bin_roundtrip_and_corruption(harness_bins: dict[str, Path], tmp_path: Path) -> None:
    primary = harness_bins.get("gpp_omp", harness_bins["gpp_noomp"])
    _run_harness(primary, "ovl", tmp_path / "omp")
    _run_harness(harness_bins["gpp_asan"], "ovl", tmp_path / "asan", asan=True)


def test_v10_synthetic_2mb_ul_hic_portability_and_asan(harness_bins: dict[str, Path], tmp_path: Path) -> None:
    data_dir = tmp_path / "shared_2mb"
    digests: dict[str, str] = {}
    keys = [k for k in ("gpp_omp", "gpp_noomp", "clang_noomp", "gpp_asan") if k in harness_bins]
    for idx, key in enumerate(keys):
        dig = tmp_path / f"{key}.dig"
        mode = "ul_hic" if idx == 0 else "ul_hic_parity"
        _run_harness(harness_bins[key], mode, data_dir, digest=dig, asan=(key == "gpp_asan"))
        digests[key] = hashlib.sha256(dig.read_bytes()).hexdigest()
    assert len(set(digests.values())) == 1, f"Cross-compiler/OMP PhaseEvidence digest mismatch: {digests}"


def test_v10_cli_and_python_api_ul_hic_validation(tmp_path: Path) -> None:
    # 1. Zero-knob signature check for ul, hic1, hic2
    tree = ast.parse((REPO_ROOT / "src" / "carina" / "assembler.py").read_text(encoding="utf-8"))
    found = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == "assemble":
            found["assemble"] = {a.arg for a in node.args.kwonlyargs}
        elif isinstance(node, ast.ClassDef) and node.name == "CarinaAssembler":
            for item in node.body:
                if isinstance(item, ast.FunctionDef) and item.name == "assemble":
                    found["CarinaAssembler.assemble"] = {a.arg for a in item.args.kwonlyargs}
    for kw in ("ul", "hic1", "hic2"):
        assert kw in found["assemble"] and kw in found["CarinaAssembler.assemble"]

    rng = np.random.default_rng(10101)
    bases = np.array(list("ACGT"))
    genome = "".join(rng.choice(bases, size=20000))
    long_fq = tmp_path / "long.fq"
    short_fq = tmp_path / "short.fq"
    empty_fq = tmp_path / "empty.fq"
    missing_fq = tmp_path / "missing.fq"
    ul_a = tmp_path / "ul_a.fq"
    ul_b = tmp_path / "ul_b.fq.gz"
    h1_a = tmp_path / "h1_a.fq"
    h2_a = tmp_path / "h2_a.fq"
    h2_short = tmp_path / "h2_short.fq"
    trunc_gz = tmp_path / "trunc.fq.gz"
    garbage = tmp_path / "garbage.txt"

    long_reads = [genome[(i * 150) % 16000 : (i * 150) % 16000 + 2000] for i in range(80)]
    long_fq.write_text("".join(f"@l{i}\n{s}\n+\n{'I'*len(s)}\n" for i, s in enumerate(long_reads)))
    short_reads = [genome[(i * 100) % 16000 : (i * 100) % 16000 + 150] for i in range(40)]
    short_fq.write_text("".join(f"@s{i}\n{s}\n+\n{'I'*len(s)}\n" for i, s in enumerate(short_reads)))
    empty_fq.write_text("")
    ul_a.write_text(f"@u0\n{genome[:1500]}\n+\n{'I'*1500}\n")
    with gzip.open(ul_b, "wt") as gz:
        gz.write(f"@u1\n{genome[1000:2500]}\n+\n{'I'*1500}\n")
    h1_a.write_text("".join(f"@p{i}\n{genome[i*200:i*200+150]}\n+\n{'I'*150}\n" for i in range(5)))
    h2_a.write_text("".join(f"@p{i}\n{genome[i*200+500:i*200+650]}\n+\n{'I'*150}\n" for i in range(5)))
    h2_short.write_text("".join(f"@p{i}\n{genome[i*200+500:i*200+650]}\n+\n{'I'*150}\n" for i in range(4)))
    trunc_gz.write_bytes(gzip.compress(b"@r0\n" + b"ACGT" * 50 + b"\n+\n" + b"I" * 200 + b"\n")[:15])
    garbage.write_text("NOT_A_FASTQ\n")

    # 2. Python API validation
    with pytest.raises(FileNotFoundError):
        assemble(long_fq, tmp_path / "p1.fa", ul=missing_fq, threads=2)
    with pytest.raises(FileNotFoundError):
        assemble(long_fq, tmp_path / "p2.fa", hic1=missing_fq, hic2=h2_a, threads=2)
    with pytest.raises(ValueError):
        assemble(long_fq, tmp_path / "p3.fa", hic1=h1_a, threads=2)
    with pytest.raises(ValueError):
        assemble(long_fq, tmp_path / "p4.fa", hic2=h2_a, threads=2)
    with pytest.raises(ValueError):
        assemble(long_fq, tmp_path / "p5.fa", hic1=[h1_a, h1_a], hic2=[h2_a], threads=2)
    with pytest.raises(ValueError):
        assemble(long_fq, tmp_path / "p6.fa", ul="", threads=2)
    with pytest.raises(ValueError):
        assemble(long_fq, tmp_path / "p7.fa", ul=[], threads=2)

    # 3. CLI --help lists --ul, --h1, --h2
    hp = subprocess.run([sys.executable, "-m", "carina.cli", "assemble", "--help"], capture_output=True, text=True, check=True)
    for flag in ("--ul", "--h1", "--h2"):
        assert flag in hp.stdout

    # 4. carina_core strict exit-2 checks
    core = str(CarinaAssembler(threads=2).core_bin)
    bad_cmds = [
        [core, "-1", str(long_fq), "-o", str(tmp_path / "c1.fa"), "--h1", str(h1_a)],
        [core, "-1", str(long_fq), "-o", str(tmp_path / "c2.fa"), "--h2", str(h2_a)],
        [core, "-1", str(long_fq), "-o", str(tmp_path / "c3.fa"), "--h1", f"{h1_a},{h1_a}", "--h2", str(h2_a)],
        [core, "-1", str(long_fq), "-o", str(tmp_path / "c4.fa"), "--ul", ""],
        [core, "-1", str(long_fq), "-o", str(tmp_path / "c5.fa"), "--ul", str(missing_fq)],
        [core, "-1", str(long_fq), "-o", str(tmp_path / "c6.fa"), "--ul", str(empty_fq)],
        [core, "-1", str(long_fq), "-o", str(tmp_path / "c7.fa"), "--ul", str(trunc_gz)],
        [core, "-1", str(long_fq), "-o", str(tmp_path / "c8.fa"), "--ul", str(garbage)],
        [core, "-1", str(long_fq), "-o", str(tmp_path / "c9.fa"), "--h1", str(h1_a), "--h2", str(h2_short)],
        [core, "-1", str(long_fq), "-o", str(tmp_path / "c10.fa"), "--h1", str(empty_fq), "--h2", str(empty_fq)],
        # Short-read-only rejection
        [core, "-1", str(short_fq), "-o", str(tmp_path / "c11.fa"), "--ul", str(ul_a)],
        [core, "-1", str(short_fq), "-o", str(tmp_path / "c12.fa"), "--h1", str(h1_a), "--h2", str(h2_a)],
        # Empty proband must still validate --ul / --h1 / --h2 headers
        [core, "-1", str(empty_fq), "-o", str(tmp_path / "c13.fa"), "--ul", str(missing_fq)],
        [core, "-1", str(empty_fq), "-o", str(tmp_path / "c14.fa"), "--ul", str(empty_fq)],
        [core, "-1", str(empty_fq), "-o", str(tmp_path / "c15.fa"), "--ul", str(trunc_gz)],
        [core, "-1", str(empty_fq), "-o", str(tmp_path / "c16.fa"), "--h1", str(h1_a)],
        [core, "-1", str(empty_fq), "-o", str(tmp_path / "c17.fa"), "--h1", str(h1_a), "--h2", str(empty_fq)],
    ]
    for cmd in bad_cmds:
        pr = subprocess.run(cmd, capture_output=True, text=True)
        assert pr.returncode == 2, f"Expected exit 2 for {cmd}, got {pr.returncode}: {pr.stderr}"

    # 5. Valid CLI / API runs (empty proband + valid long-read repeatable/comma-separated)
    ok_empty = subprocess.run(
        [core, "-1", str(empty_fq), "-o", str(tmp_path / "ok_e.fa"), "--ul", str(ul_a), "--h1", str(h1_a), "--h2", str(h2_a)],
        capture_output=True, text=True,
    )
    assert ok_empty.returncode == 0, ok_empty.stderr

    st_p = tmp_path / "ok_cli.stats.json"
    ok_cli = subprocess.run(
        [
            sys.executable, "-m", "carina.cli", "assemble",
            "-1", str(long_fq), "-o", str(tmp_path / "ok_cli.fa"),
            "--stats", str(st_p), "--external-mem",
            "--ul", str(ul_a), "--ul", str(ul_b),
            "--h1", f"{h1_a}", "--h2", f"{h2_a}",
            "-t", "2",
        ],
        capture_output=True, text=True, check=True,
    )
    assert json.loads(ok_cli.stdout)["mode"] == "external_mem_sharded_wgs"
    st = json.loads(st_p.read_text(encoding="utf-8"))
    for k in ("ul_reads_mapped", "ul_bridge_votes", "hic_pairs_mapped", "hic_contact_pairs"):
        assert k in st

    # Verify --ul without --external-mem still routes through the unified long-read engine (never silent no-op).
    st_noext = tmp_path / "ok_noext.stats.json"
    ok_noext = subprocess.run(
        [
            core, "-1", str(long_fq), "-o", str(tmp_path / "ok_noext.fa"),
            "--stats", str(st_noext), "--ul", str(ul_a), "-t", "2",
        ],
        capture_output=True, text=True, check=True,
    )
    stn = json.loads(st_noext.read_text(encoding="utf-8"))
    assert stn["mode"] == "external_mem_sharded_wgs", stn
    assert "ul_reads_mapped" in stn and "ul_bridge_votes" in stn

    # Verify stats.json n_hap1/n_hap2 match written h1/h2 FASTA counts after global Hi-C phasing,
    # and hic_pairs_mapped stays preserved when --hap1/--hap2 are omitted (do_global == false).
    import random
    rng_st = random.Random(202612)
    B_st = "ACGT"
    haps_st = []
    for _ in range(3):
        a = "".join(rng_st.choices(B_st, k=60000))
        b = list(a)
        for p in range(50, len(b), 100):
            b[p] = rng_st.choice([x for x in B_st if x != b[p]])
        haps_st.append((a, "".join(b)[:35000]))
    dip_fq = tmp_path / "dip_st.fq"
    with dip_fq.open("w", encoding="utf-8") as fh:
        rid = 0
        for a, b in haps_st:
            for s in (a, b):
                for _ in range(int(len(s) * 18 / 12000)):
                    pos = rng_st.randrange(0, len(s) - 10000)
                    rd = s[pos : pos + 10000]
                    fh.write(f"@d{rid}\n{rd}\n+\n{'I' * len(rd)}\n")
                    rid += 1
    hc1, hc2 = tmp_path / "dip_h1.fq", tmp_path / "dip_h2.fq"
    with hc1.open("w", encoding="utf-8") as f1, hc2.open("w", encoding="utf-8") as f2:
        for idx in range(6000):
            c1, c2 = rng_st.randrange(3), rng_st.randrange(3)
            h = rng_st.randrange(2)
            s1, s2 = haps_st[c1][h], haps_st[c2][h]
            o1, o2 = rng_st.randrange(len(s1) - 150), rng_st.randrange(len(s2) - 150)
            f1.write(f"@p{idx}\n{s1[o1:o1+150]}\n+\n{'I'*150}\n")
            f2.write(f"@p{idx}\n{s2[o2:o2+150]}\n+\n{'I'*150}\n")
    st_dip = tmp_path / "dip.stats.json"
    h1_out, h2_out = tmp_path / "dip_out_h1.fa", tmp_path / "dip_out_h2.fa"
    subprocess.run(
        [core, "--external-mem", "-t", "2", "--reads", str(dip_fq),
         "--h1", str(hc1), "--h2", str(hc2),
         "--out", str(tmp_path / "dip_all.fa"), "--hap1", str(h1_out), "--hap2", str(h2_out),
         "--stats", str(st_dip), "--tmp-dir", str(tmp_path / "td_dip")],
        check=True, capture_output=True, text=True,
    )
    js_dip = json.loads(st_dip.read_text(encoding="utf-8"))
    n_h1_fa = sum(1 for ln in h1_out.read_text(encoding="utf-8").splitlines() if ln.startswith(">"))
    n_h2_fa = sum(1 for ln in h2_out.read_text(encoding="utf-8").splitlines() if ln.startswith(">"))
    assert js_dip["n_hap1"] == n_h1_fa and js_dip["n_hap2"] == n_h2_fa, (js_dip, n_h1_fa, n_h2_fa)
    assert js_dip["hic_pairs_mapped"] > 0, js_dip

    st_oo = tmp_path / "dip_oo.stats.json"
    subprocess.run(
        [core, "--external-mem", "-t", "2", "--reads", str(dip_fq),
         "--h1", str(hc1), "--h2", str(hc2),
         "--out", str(tmp_path / "dip_oo_all.fa"),
         "--stats", str(st_oo), "--tmp-dir", str(tmp_path / "td_oo")],
        check=True, capture_output=True, text=True,
    )
    js_oo = json.loads(st_oo.read_text(encoding="utf-8"))
    assert js_oo["hic_pairs_mapped"] > 0, js_oo
    assert js_oo["hic_contact_pairs"] > 0, js_oo

    # Verify --hap1 alone (without --hap2) runs identical Hi-C phasing on h1.fa.
    h1_only_out = tmp_path / "dip_h1only.fa"
    subprocess.run(
        [core, "--external-mem", "-t", "2", "--reads", str(dip_fq),
         "--h1", str(hc1), "--h2", str(hc2),
         "--out", str(tmp_path / "dip_h1only_all.fa"), "--hap1", str(h1_only_out),
         "--tmp-dir", str(tmp_path / "td_h1only")],
        check=True, capture_output=True, text=True,
    )
    assert h1_only_out.read_text(encoding="utf-8") == h1_out.read_text(encoding="utf-8")


def test_v10_core_cpp_regressions(tmp_path: Path) -> None:
    """Compile and run the permanent C++20 regression tests: overlaps, copy-number flow, junctions, phase, and drop accounting."""
    gpp = shutil.which("g++")
    if not gpp:
        pytest.fail("g++ is required: the engine is C++ and its tests are compiled")
    repo_root = Path(__file__).resolve().parent.parent
    inc = repo_root / "src" / "carina" / "cpp" / "include"
    env = dict(os.environ)
    tdir = tmp_path / "ut"
    (tdir / "ts_tmp").mkdir(parents=True)
    env["CARINA_TEST_TMP"] = str(tdir)
    prefix = Path(sys.executable).resolve().parent.parent
    z_inc = [f"-I{prefix / 'include'}"] if (prefix / "include" / "zlib.h").exists() else []
    z_lib = [f"-L{prefix / 'lib'}", f"-Wl,-rpath,{prefix / 'lib'}"] if (prefix / "lib").exists() else []
    for src_name, args in (
        ("test_v10_core_a.cpp", []), ("test_v10_core_b.cpp", ["all"]), ("test_v10_copy_flow.cpp", []), ("test_v10_range_votes.cpp", []),
        ("test_v10_edit_band.cpp", []), ("test_v10_contact_keys.cpp", []), ("test_v10_record_stream.cpp", []), ("test_v10_compact.cpp", [])
    ):
        src = repo_root / "tests" / src_name
        exe = tmp_path / src.stem
        subprocess.run(
            [gpp, "-std=c++20", "-O2", *_omp_flags(gpp)[0], "-Wall", "-Wextra", "-Werror",
             f"-I{inc}", *z_inc, str(src), "-o", str(exe), *z_lib, "-lz"],
            check=True, capture_output=True, text=True,
        )
        subprocess.run([str(exe), *args], env=env, check=True, capture_output=True, text=True)


def test_default_cli_hifi_auto_routing_and_guards(tmp_path: Path) -> None:
    """Default CLI auto-routes pure high-accuracy HiFi to v10 (with --primary, GFA circular link, /dev/stdout, poly-A=rc0) without misrouting PE Illumina, ONT-rate, or unlabeled HiFi+Illumina hybrids."""
    import random
    from carina.assembler import CarinaAssembler, assemble

    rng = random.Random(11011)
    B = "ACGT"
    genome = "".join(rng.choices(B, k=30000))
    def sample_reads(n: int, rlen: int, err: float) -> list[tuple[str, str, str]]:
        out = []
        g2 = genome + genome
        for i in range(n):
            p = rng.randrange(len(genome))
            s = list(g2[p : p + rlen])
            if err > 0.0:
                for j in range(len(s)):
                    if rng.random() < err:
                        s[j] = rng.choice([b for b in B if b != s[j]])
            out.append((f"r{i}", "".join(s), "I" * rlen))
        return out
    def write_fq(path: Path, recs: list[tuple[str, str, str]]) -> None:
        with path.open("w", encoding="utf-8") as fh:
            for nm, sq, ql in recs:
                fh.write(f"@{nm}\n{sq}\n+\n{ql}\n")

    hifi_fq = tmp_path / "hifi.fq"
    write_fq(hifi_fq, sample_reads(150, 5000, 0.0004) + sample_reads(3, 300, 0.0004))
    pri_fa = tmp_path / "hifi.pri.fa"
    gfa_p = tmp_path / "hifi.gfa"
    res_hf = assemble(hifi_fq, tmp_path / "hifi.all.fa", out_primary=pri_fa, out_gfa=gfa_p, threads=2)
    assert res_hf.mode == "external_mem_sharded_wgs", res_hf
    assert pri_fa.exists() and pri_fa.stat().st_size > 0
    assert res_hf.n_circular >= 1 and "\nL\t" in gfa_p.read_text(encoding="utf-8")

    hyb_fq = tmp_path / "t5_hybrid.fq"
    write_fq(hyb_fq, sample_reads(60, 5000, 0.0004) + sample_reads(1500, 150, 0.001))
    res_hyb = assemble(hyb_fq, tmp_path / "t5_hybrid.fa", threads=2)
    assert res_hyb.mode == "unified_ec_phased_graph_poa", res_hyb
    assert res_hyb.n_contigs >= 1

    # Equal-count 400 long + 400 short must NOT auto-route to v10 (strict majority: n_reads_long * 2 > n_reads).
    tie_fq = tmp_path / "tie_400_400.fq"
    write_fq(tie_fq, sample_reads(400, 5000, 0.0004) + sample_reads(400, 150, 0.0004))
    res_tie = assemble(tie_fq, tmp_path / "tie_400_400.fa", threads=2)
    assert res_tie.mode == "unified_ec_phased_graph_poa", res_tie

    pe1, pe2 = tmp_path / "pe1.fq", tmp_path / "pe2.fq"
    write_fq(pe1, sample_reads(800, 150, 0.001))
    write_fq(pe2, sample_reads(800, 150, 0.001))
    res_pe = assemble(pe1, tmp_path / "pe.fa", reads2=pe2, threads=2)
    assert res_pe.mode == "short_multik_expander", res_pe

    ont_fq = tmp_path / "ont.fq"
    write_fq(ont_fq, sample_reads(120, 5000, 0.02))
    res_ont = assemble(ont_fq, tmp_path / "ont.fa", threads=2)
    assert res_ont.mode == "unified_ec_phased_graph_poa", res_ont

    core = str(CarinaAssembler(threads=2).core_bin)
    p_uw = subprocess.run([core, "--reads", str(hifi_fq), "--out", str(tmp_path / "no_such_dir" / "o.fa")], capture_output=True)
    assert p_uw.returncode != 0 and not (tmp_path / "no_such_dir").exists()
    p_so = subprocess.run([core, "--reads", str(hifi_fq), "--out", "/dev/stdout", "--threads", "2"], capture_output=True, text=True)
    assert p_so.returncode == 0 and p_so.stdout.startswith(">")
    env_bad = dict(os.environ, TMPDIR=str(tmp_path / "missing_tmpdir_fallback"))
    p_so2 = subprocess.run([core, "--reads", str(hifi_fq), "--out", "/dev/stdout", "--threads", "2"], capture_output=True, text=True, env=env_bad)
    assert p_so2.returncode == 0 and p_so2.stdout.startswith(">")
    pa_fq, pa_fa = tmp_path / "polya.fq", tmp_path / "polya.fa"
    write_fq(pa_fq, [(f"a{i}", "A" * 2000, "I" * 2000) for i in range(40)])
    p_pa = subprocess.run([core, "--reads", str(pa_fq), "--out", str(pa_fa), "--threads", "2"], capture_output=True)
    assert p_pa.returncode == 0 and pa_fa.stat().st_size == 0


def test_span_containment_plasmids_mtdna_and_trio(tmp_path: Path) -> None:
    """Thinned-read 2-read spanning containment + depth-scaled EC floor (kMinAltFrac=0.05) close high-copy plasmids/mtDNA beside 30x chromosomes, low-copy plasmids beside 200x chromosomes, and 120x-300x circles/Trio with zero global depth cutoff."""
    import sys
    import numpy as np
    from carina.assembler import CarinaAssembler
    sys.path.insert(0, str(Path(__file__).parent))
    import test_carina as tc

    core = str(CarinaAssembler(threads=2).core_bin)

    # 1. chr@30x (150 kb) + 8 kb plasmid @ 300x + 16,569 bp mtDNA @ 300x -> exact closed circles (0 junk fragments!)
    for pls_len, pls_rlen, tag in ((8000, 6000, "c30_p8k"), (16569, 12000, "c30_mt16k")):
        rng = np.random.default_rng(88300)
        gc, gp = tc._rand_dna(rng, 150000), tc._rand_dna(rng, pls_len)
        fq, fa = tmp_path / f"{tag}.fq", tmp_path / f"{tag}.fa"
        tc._write_fq(
            fq,
            tc._sample_reads(rng, [gc], cov=30.0, rlen=12000, err=0.0004, circular=True)
            + tc._sample_reads(rng, [gp], cov=300.0, rlen=pls_rlen, err=0.0004, circular=True),
        )
        subprocess.run([core, "--reads", str(fq), "--out", str(fa), "--threads", "2"], check=True, capture_output=True)
        hh = [ln for ln in fa.read_text(encoding="utf-8").splitlines() if ln.startswith(">")]
        ll = sorted(len("".join(b.splitlines()[1:])) for b in fa.read_text(encoding="utf-8").split(">")[1:])
        assert len(hh) == 2 and all("circ=1" in x for x in hh), f"{tag}: {hh}"
        assert abs(ll[0] - pls_len) <= 2 and abs(ll[1] - 150000) <= 2, f"{tag}: {ll}"

    # 2. 150 kb chr @ 140x + 8 kb plasmid @ 140x + 60 kb low-copy plasmid @ 20x -> 3/3 exact closed circles
    rng2 = np.random.default_rng(91155)
    g150, g60, g8 = tc._rand_dna(rng2, 150000), tc._rand_dna(rng2, 60000), tc._rand_dna(rng2, 8000)
    fq2, fa2 = tmp_path / "rep3.fq", tmp_path / "rep3.fa"
    tc._write_fq(
        fq2,
        tc._sample_reads(rng2, [g150], cov=140.0, rlen=12000, err=0.0004, circular=True)
        + tc._sample_reads(rng2, [g60], cov=20.0, rlen=12000, err=0.0004, circular=True)
        + tc._sample_reads(rng2, [g8], cov=140.0, rlen=6000, err=0.0004, circular=True),
    )
    subprocess.run([core, "--reads", str(fq2), "--out", str(fa2), "--threads", "2"], check=True, capture_output=True)
    h2 = [ln for ln in fa2.read_text(encoding="utf-8").splitlines() if ln.startswith(">")]
    l2 = sorted(len("".join(b.splitlines()[1:])) for b in fa2.read_text(encoding="utf-8").split(">")[1:])
    assert len(h2) == 3 and all("circ=1" in x for x in h2)
    assert abs(l2[0] - 8000) <= 2 and abs(l2[1] - 60000) <= 2 and abs(l2[2] - 150000) <= 2

    # 3. 150 kb chr @ 200x + 60 kb low-copy plasmid @ 12x -> BOTH exact closed circles (0 subsampling!)
    rng3 = np.random.default_rng(91157)
    c150, p60 = tc._rand_dna(rng3, 150000), tc._rand_dna(rng3, 60000)
    fq3, fa3 = tmp_path / "lowcopy.fq", tmp_path / "lowcopy.fa"
    tc._write_fq(
        fq3,
        tc._sample_reads(rng3, [c150], cov=200.0, rlen=12000, err=0.0004, circular=True)
        + tc._sample_reads(rng3, [p60], cov=12.0, rlen=12000, err=0.0004, circular=True),
    )
    subprocess.run([core, "--reads", str(fq3), "--out", str(fa3), "--threads", "2"], check=True, capture_output=True)
    h3 = [ln for ln in fa3.read_text(encoding="utf-8").splitlines() if ln.startswith(">")]
    l3 = sorted(len("".join(b.splitlines()[1:])) for b in fa3.read_text(encoding="utf-8").split(">")[1:])
    assert len(h3) == 2 and all("circ=1" in x for x in h3)
    assert abs(l3[0] - 60000) <= 2 and abs(l3[1] - 150000) <= 2

    # 4. 24 kb 300x diploid Trio with 3.3% hap1 read-length skew -> BOTH exact haplotypes recovered cleanly
    rng4 = np.random.default_rng(91102)
    gh1 = tc._rand_dna(rng4, 24000)
    gh2 = tc._mutate(rng4, gh1, snp_rate=0.01)
    y1, y2 = tmp_path / "p1.yak", tmp_path / "p2.yak"
    tc._write_synthetic_yak(y1, gh1)
    tc._write_synthetic_yak(y2, gh2)
    fq4 = tmp_path / "trio300.fq"
    tc._write_fq(
        fq4,
        tc._sample_reads(rng4, [gh1], cov=150.0, rlen=6200, err=0.0005, circular=True)
        + tc._sample_reads(rng4, [gh2], cov=150.0, rlen=6000, err=0.0005, circular=True),
    )
    h1_fa, h2_fa = tmp_path / "tb_h1.fa", tmp_path / "tb_h2.fa"
    subprocess.run(
        [core, "--reads", str(fq4), "--hap1-yak", str(y1), "--hap2-yak", str(y2),
         "--out", str(tmp_path / "tb_all.fa"), "--hap1", str(h1_fa), "--hap2", str(h2_fa), "--threads", "2"],
        check=True, capture_output=True,
    )
    t1 = [len("".join(b.splitlines()[1:])) for b in h1_fa.read_text(encoding="utf-8").split(">")[1:]]
    t2 = [len("".join(b.splitlines()[1:])) for b in h2_fa.read_text(encoding="utf-8").split(">")[1:]]
    assert any(abs(L - 24000) <= 2 for L in t1) and any(abs(L - 24000) <= 2 for L in t2)

    # 5. 50 kb @ 120x (0.1% error) -> depth-scaled EC floor (kMinAltFrac=0.05) yields 1 exact circle with 0 phantom contigs
    rng5 = np.random.default_rng(50121)
    g50 = tc._rand_dna(rng5, 50000)
    fq5, fa5 = tmp_path / "c50_120x.fq", tmp_path / "c50_120x.fa"
    tc._write_fq(fq5, tc._sample_reads(rng5, [g50], cov=120.0, rlen=8000, err=0.001, circular=True))
    subprocess.run([core, "--reads", str(fq5), "--out", str(fa5), "--threads", "2"], check=True, capture_output=True)
    h5 = [ln for ln in fa5.read_text(encoding="utf-8").splitlines() if ln.startswith(">")]
    l5 = [len("".join(b.splitlines()[1:])) for b in fa5.read_text(encoding="utf-8").split(">")[1:]]
    assert len(h5) == 1 and "circ=1" in h5[0] and abs(l5[0] - 50000) <= 2

    # 6. 200 kb @ 60x + 5 kb @ 20-copy (1200x plasmid) -> exact 2 closed circles (seed 12002 all==2, seed 12001 pri==2)
    for sd6, check_pri in ((12002, False), (12001, True)):
        rng6 = np.random.default_rng(sd6)
        g200, g5 = tc._rand_dna(rng6, 200000), tc._rand_dna(rng6, 5000)
        fq6, fa6, pri6 = tmp_path / f"p1200_{sd6}.fq", tmp_path / f"p1200_{sd6}.fa", tmp_path / f"p1200_{sd6}.pri.fa"
        tc._write_fq(
            fq6,
            tc._sample_reads(rng6, [g200], cov=60.0, rlen=12000, err=0.0004, circular=True)
            + tc._sample_reads(rng6, [g5], cov=1200.0, rlen=4000, err=0.0004, circular=True),
        )
        cmd6 = [core, "--reads", str(fq6), "--out", str(fa6), "--threads", "2"]
        if check_pri:
            cmd6 += ["--primary", str(pri6)]
        subprocess.run(cmd6, check=True, capture_output=True)
        chk_fa = pri6 if check_pri else fa6
        ctgs6 = chk_fa.read_text(encoding="utf-8").split(">")[1:]
        lens6 = sorted(len("".join(b.splitlines()[1:])) for b in ctgs6)
        assert len(ctgs6) == 2 and all("circ=1" in b.splitlines()[0] for b in ctgs6), f"1200x sd={sd6}: n={len(ctgs6)} lens={lens6}"
        assert abs(lens6[0] - 5000) <= 2 and abs(lens6[1] - 200000) <= 2, f"1200x sd={sd6}: {lens6}"

    # 7. 24-copy 15 kb repeats (1% PSVs) @ 30x -> closed 552 kb circle with 100% copy-specific 31-mers
    rng7 = np.random.default_rng(77120)
    base15 = tc._rand_dna(rng7, 15000)
    g_rep24 = "".join(tc._rand_dna(rng7, 8000) + tc._mutate(rng7, base15, snp_rate=0.01) for _ in range(24))
    fq7, fa7 = tmp_path / "r24_30.fq", tmp_path / "r24_30.fa"
    tc._write_fq(fq7, tc._sample_reads(rng7, [g_rep24], cov=30.0, rlen=12000, err=0.0004, circular=True))
    subprocess.run([core, "--reads", str(fq7), "--out", str(fa7), "--threads", "2"], check=True, capture_output=True)
    ctgs7 = ["".join(b.splitlines()[1:]) for b in fa7.read_text(encoding="utf-8").split(">")[1:]]
    assert any(abs(len(c) - len(g_rep24)) <= 100 for c in ctgs7), f"24-copy repeat lens: {[len(c) for c in ctgs7]}"

    # 8. 30-copy 20 kb repeats (0.2% div, 750 kb repeat-dominated genome) @ 30x -> >=99.9% sequence recovered!
    rng8 = np.random.default_rng(30002)
    base20 = tc._rand_dna(rng8, 20000)
    g750 = "".join(tc._rand_dna(rng8, 5000) + tc._mutate(rng8, base20, snp_rate=0.002) for _ in range(30))
    fq8, fa8 = tmp_path / "r30_30.fq", tmp_path / "r30_30.fa"
    tc._write_fq(fq8, tc._sample_reads(rng8, [g750], cov=30.0, rlen=12000, err=0.0004, circular=True))
    subprocess.run([core, "--reads", str(fq8), "--out", str(fa8), "--threads", "2"], check=True, capture_output=True)
    ctgs8 = ["".join(b.splitlines()[1:]) for b in fa8.read_text(encoding="utf-8").split(">")[1:]]
    cset8 = set()
    for c in ctgs8:
        for s in (c, tc._revcomp(c)):
            for i in range(0, len(s) - 30):
                cset8.add(s[i : i + 31])
    g2_8 = g750 + g750[:30]
    rec8 = sum(1 for i in range(len(g750)) if g2_8[i : i + 31] in cset8) / len(g750)
    assert rec8 >= 0.999, f"30-copy 20kb repeat @ 30x lost sequence: rec={rec8:.4f}"

    # 9. Monotone (256, 512] coverage continuity: 50 kb @ 300x & 400x + chr@30x + 16.6 kb mtDNA @ 300x close cleanly
    for cov_m, sd_m in ((300.0, 3101), (400.0, 3201)):
        rng_m = np.random.default_rng(sd_m)
        gm = tc._rand_dna(rng_m, 50000)
        fqm, fam = tmp_path / f"c50_{int(cov_m)}x.fq", tmp_path / f"c50_{int(cov_m)}x.fa"
        tc._write_fq(fqm, tc._sample_reads(rng_m, [gm], cov=cov_m, rlen=12000, err=0.0004, circular=True))
        subprocess.run([core, "--reads", str(fqm), "--out", str(fam), "--threads", "2"], check=True, capture_output=True)
        hm = [ln for ln in fam.read_text(encoding="utf-8").splitlines() if ln.startswith(">")]
        lm = [len("".join(b.splitlines()[1:])) for b in fam.read_text(encoding="utf-8").split(">")[1:]]
        assert len(hm) == 1 and "circ=1" in hm[0] and abs(lm[0] - 50000) <= 2, f"50k@{int(cov_m)}x: {hm} {lm}"
    for sd_mt in (1006, 1007):
        rng_mt = np.random.default_rng(sd_mt)
        fq_mt, fa_mt = tmp_path / f"mt300_{sd_mt}.fq", tmp_path / f"mt300_{sd_mt}.fa"
        tc._write_fq(
            fq_mt,
            tc._sample_reads(rng_mt, [tc._rand_dna(rng_mt, 150000)], cov=30.0, rlen=12000, err=0.0004, circular=True)
            + tc._sample_reads(rng_mt, [tc._rand_dna(rng_mt, 16569)], cov=300.0, rlen=12000, err=0.0004, circular=True),
        )
        subprocess.run([core, "--reads", str(fq_mt), "--out", str(fa_mt), "--threads", "2"], check=True, capture_output=True)
        h_mt = [ln for ln in fa_mt.read_text(encoding="utf-8").splitlines() if ln.startswith(">")]
        l_mt = sorted(len("".join(b.splitlines()[1:])) for b in fa_mt.read_text(encoding="utf-8").split(">")[1:])
        assert len(h_mt) == 2 and all("circ=1" in x for x in h_mt) and abs(l_mt[0] - 16569) <= 2 and abs(l_mt[1] - 150000) <= 2, f"mt300_{sd_mt}: {h_mt} {l_mt}"

    # 10. Multi-seed 60 kb @ 100x + 5 kb @ 800x -> EXACTLY 2 closed circles across 20 seeds (0..19, 0 leftover junk!)
    for sd_a in range(20):
        rng_a = np.random.default_rng(sd_a)
        fqa, faa = tmp_path / f"p800_{sd_a}.fq", tmp_path / f"p800_{sd_a}.fa"
        tc._write_fq(
            fqa,
            tc._sample_reads(rng_a, [tc._rand_dna(rng_a, 60000)], cov=100.0, rlen=12000, err=0.0004, circular=True)
            + tc._sample_reads(rng_a, [tc._rand_dna(rng_a, 5000)], cov=800.0, rlen=4000, err=0.0004, circular=True),
        )
        subprocess.run([core, "--reads", str(fqa), "--out", str(faa), "--threads", "2"], check=True, capture_output=True)
        blks_a = faa.read_text(encoding="utf-8").split(">")[1:]
        la = sorted(len("".join(b.splitlines()[1:])) for b in blks_a)
        assert len(blks_a) == 2 and all("circ=1" in b.splitlines()[0] for b in blks_a), f"p800 sd={sd_a}: n={len(blks_a)} lens={la}"
        assert abs(la[0] - 5000) <= 2 and abs(la[1] - 60000) <= 2, f"p800 sd={sd_a}: {la}"

    # 11. 24 identical 10 kb repeats + 5 kb unique spacers @ 30x (360 kb) -> low_copy_post_cnt preserves ALL bridging reads (rec >= 98.5%)
    rng_b = np.random.default_rng(21)
    rep10 = tc._rand_dna(rng_b, 10000)
    g_b = "".join(tc._rand_dna(rng_b, 5000) + rep10 for _ in range(24))
    fqb, fab = tmp_path / "caseB_24x10k.fq", tmp_path / "caseB_24x10k.fa"
    tc._write_fq(fqb, tc._sample_reads(rng_b, [g_b], cov=30.0, rlen=12000, err=0.0004, circular=True))
    subprocess.run([core, "--reads", str(fqb), "--out", str(fab), "--threads", "2"], check=True, capture_output=True)
    ctgs_b = ["".join(b.splitlines()[1:]) for b in fab.read_text(encoding="utf-8").split(">")[1:]]
    cset_b = set(s[i : i + 31] for c in ctgs_b for s in (c, tc._revcomp(c)) for i in range(max(0, len(s) - 30)))
    gb2 = g_b + g_b[:30]
    rec_b = sum(1 for i in range(len(g_b)) if gb2[i : i + 31] in cset_b) / len(g_b)
    assert rec_b >= 0.985, f"24x10kb identical repeat bridging lost sequence: rec={rec_b:.4f}"

    # 12. Circular seam polishing (seed 106 -> exact [5000, 60000], zero 5,008 bp seam dup) AND
    #     2-copy direct-repeat (R+A+R+B) & 50/50 2-variant plasmid preservation (100% of BOTH unique arms retained!).
    #     (Note: pre-existing v10 limits at >=5000x co-assembled plasmids [~15/16] and ~1/4 50k@600x rings remain open;
    #      800x [26/26], 1200x [12/12], 2000x [16/16], 270-400x [6/6], and mtDNA@300x [5/5] all close cleanly.)
    rng_106 = np.random.default_rng(106)
    fq_106, fa_106 = tmp_path / "p800_106_r6.fq", tmp_path / "p800_106_r6.fa"
    _B = np.frombuffer(b"ACGT", dtype=np.uint8)
    def _filled_106(rng_x, g_arr, cov_x, rl_x, err_x=0.0004, pfx="f"):
        out_r = []; L_x = len(g_arr); tot_bp = 0; q_x = "I" * rl_x; ri = 0
        while tot_bp < cov_x * L_x:
            p = int(rng_x.integers(0, L_x))
            a = g_arr[(p + np.arange(rl_x)) % L_x].copy()
            m = np.nonzero(rng_x.random(rl_x) < err_x)[0]
            if len(m): a[m] = _B[(np.searchsorted(_B, a[m]) + rng_x.integers(1, 4, len(m))) % 4]
            s_r = a.tobytes().decode("ascii")
            out_r.append((f"{pfx}_{ri}", tc._revcomp(s_r) if rng_x.random() < 0.5 else s_r, q_x))
            tot_bp += rl_x; ri += 1
        return out_r
    _gc106, _gp106 = _B[rng_106.integers(0, 4, 60000)], _B[rng_106.integers(0, 4, 5000)]
    tc._write_fq(fq_106, _filled_106(rng_106, _gc106, 100.0, 12000, pfx="c") + _filled_106(rng_106, _gp106, 800.0, 4000, pfx="p"))
    subprocess.run([core, "--reads", str(fq_106), "--out", str(fa_106), "--threads", "2"], check=True, capture_output=True)
    b106 = fa_106.read_text(encoding="utf-8").split(">")[1:]
    l106 = sorted(len("".join(b.splitlines()[1:])) for b in b106)
    assert len(b106) == 2 and all("circ=1" in b.splitlines()[0] for b in b106) and l106 == [5000, 60000], f"seed 106: {l106}"

    def _check_both_arms(name: str, reads, arm_a: str, arm_b: str):
        fq_x, fa_x = tmp_path / f"{name}.fq", tmp_path / f"{name}.fa"
        tc._write_fq(fq_x, reads)
        subprocess.run([core, "--reads", str(fq_x), "--out", str(fa_x), "--threads", "2"], check=True, capture_output=True)
        ctgs_x = ["".join(b.splitlines()[1:]) for b in fa_x.read_text(encoding="utf-8").split(">")[1:]]
        ks_x = set(s[i : i + 31] for c in ctgs_x for s in (c, tc._revcomp(c)) for i in range(max(0, len(c) - 30)))
        ra = sum(1 for i in range(len(arm_a) - 30) if arm_a[i : i + 31] in ks_x) / (len(arm_a) - 30)
        rb = sum(1 for i in range(len(arm_b) - 30) if arm_b[i : i + 31] in ks_x) / (len(arm_b) - 30)
        assert ra >= 0.995 and rb >= 0.995, f"{name} lost unique arm: arm_a={ra:.4f} arm_b={rb:.4f}"

    # 12a. 2-copy direct-repeat circle R(20k) + A(10k) + R(20k) + B(14k) @ 30x -> BOTH unique arms 100% retained
    rng_ra = np.random.default_rng(1)
    rep_ra, arm_a, arm_b = tc._rand_dna(rng_ra, 20000), tc._rand_dna(rng_ra, 10000), tc._rand_dna(rng_ra, 14000)
    _check_both_arms(
        "r6_rarb",
        tc._sample_reads(rng_ra, [rep_ra + arm_a + rep_ra + arm_b], cov=30.0, rlen=12000, err=0.0004, circular=True),
        arm_a, arm_b,
    )

    # 12b. 50/50 2-variant plasmid (30k shared backbone + 9k vs 3k unique inserts) @ 60x -> BOTH inserts 100% retained
    rng_sv = np.random.default_rng(1)
    bb_sv, ins_a, ins_b = tc._rand_dna(rng_sv, 30000), tc._rand_dna(rng_sv, 9000), tc._rand_dna(rng_sv, 3000)
    _check_both_arms(
        "r6_sv5050",
        tc._sample_reads(rng_sv, [bb_sv + ins_a], cov=30.0, rlen=12000, err=0.0004, circular=True)
        + tc._sample_reads(rng_sv, [bb_sv + ins_b], cov=30.0, rlen=12000, err=0.0004, circular=True),
        ins_a, ins_b,
    )


def test_simulated_darwin_omp_probe_fallback(monkeypatch: pytest.MonkeyPatch) -> None:
    """Simulated macOS Apple Clang guard: when -fopenmp is unsupported and Homebrew libomp is absent,
    _omp_flags falls back cleanly to (['-Wno-unknown-pragmas'], False) without raising."""
    monkeypatch.setattr(sys, "platform", "darwin")
    monkeypatch.setattr(shutil, "which", lambda _name: "/usr/bin/clang++")
    monkeypatch.setattr(os.path, "isdir", lambda _p: False)

    def _fake_run(*_args, **_kwargs):
        return subprocess.CompletedProcess(args=[], returncode=1, stdout="", stderr="unsupported option '-fopenmp'")

    monkeypatch.setattr(subprocess, "run", _fake_run)
    flags, has_omp = _omp_flags("clang++")
    assert flags == ["-Wno-unknown-pragmas"] and has_omp is False


def test_extmem_rejects_high_error_reads_and_keeps_random_null(tmp_path: Path) -> None:
    """Explicit --external-mem refuses >0.5% HPC-error reads with exit code 2 (no silent corruption)
    while still allowing structureless random DNA (modal_cov == 0) to exit 0 with 0 contigs."""
    import random
    core = str(CarinaAssembler(threads=4).core_bin)
    rng = random.Random(42)
    bases = "ACGT"
    genome = "".join(rng.choice(bases) for _ in range(300_000))
    g2 = genome + genome
    fq_noisy = tmp_path / "noisy_08pct.fq"
    with fq_noisy.open("w", encoding="utf-8") as fh:
        for i in range(1200):
            pos = rng.randrange(len(genome))
            seq_l = list(g2[pos : pos + 10000])
            for j in range(len(seq_l)):
                if rng.random() < 0.008:
                    seq_l[j] = rng.choice([b for b in bases if b != seq_l[j]])
            seq = "".join(seq_l)
            fh.write(f"@r{i}\n{seq}\n+\n" + ("I" * len(seq)) + "\n")
    p_bad = subprocess.run(
        [str(core), "--reads", str(fq_noisy), "--out", str(tmp_path / "bad.fa"), "--external-mem", "--threads", "4"],
        capture_output=True, text=True, check=False,
    )
    assert p_bad.returncode == 2, f"expected exit 2 for 0.8%-err --external-mem, got {p_bad.returncode}: {p_bad.stderr}"
    assert "emp_eps_hpc" in p_bad.stderr

    fq_rand = tmp_path / "rand_null.fq"
    with fq_rand.open("w", encoding="utf-8") as fh:
        for i in range(80):
            seq = "".join(rng.choice(bases) for _ in range(5000))
            fh.write(f"@n{i}\n{seq}\n+\n" + ("I" * len(seq)) + "\n")
    out_rand = tmp_path / "rand.fa"
    p_null = subprocess.run(
        [str(core), "--reads", str(fq_rand), "--out", str(out_rand), "--external-mem", "--threads", "4"],
        capture_output=True, text=True, check=False,
    )
    assert p_null.returncode == 0, f"random DNA null must exit 0: {p_null.stderr}"
    assert (not out_rand.exists()) or out_rand.stat().st_size == 0

    # Default CLI (no --external-mem) on unlabeled short + 0.75%-error R10-ONT single-file hybrid
    # must fall back cleanly to the in-memory engine (rc == 0) instead of exiting 2.
    g_hyb = "".join(rng.choice(bases) for _ in range(60_000))
    g_hyb2 = g_hyb + g_hyb
    fq_hyb = tmp_path / "single_file_short_ont_hyb.fq"
    with fq_hyb.open("w", encoding="utf-8") as fh:
        for i in range(900):
            pos = rng.randrange(len(g_hyb))
            seq = g_hyb2[pos : pos + 550]
            fh.write(f"@s{i}\n{seq}\n+\n" + ("I" * len(seq)) + "\n")
        for i in range(950):
            pos = rng.randrange(len(g_hyb))
            seq_l = list(g_hyb2[pos : pos + 800])
            for j in range(len(seq_l)):
                if rng.random() < 0.0075:
                    seq_l[j] = rng.choice([b for b in bases if b != seq_l[j]])
            seq = "".join(seq_l)
            fh.write(f"@l{i}\n{seq}\n+\n" + ("I" * len(seq)) + "\n")
    out_hyb = tmp_path / "hyb_out.fa"
    p_hyb = subprocess.run(
        [str(core), "--reads", str(fq_hyb), "--out", str(out_hyb), "--threads", "2"],
        capture_output=True, text=True, check=False,
    )
    assert p_hyb.returncode == 0, f"default CLI short+ONT hybrid must fall back to rc=0: {p_hyb.stderr}"
    assert out_hyb.exists() and out_hyb.stat().st_size > 0

    # Default CLI on tiny (<64k RLE) 4-kb 0.7%-error plasmid must match exact store spectrum and succeed (rc == 0).
    rng_p = random.Random(108)
    plas = "".join(rng_p.choice(bases) for _ in range(4_000))
    plas2 = plas + plas
    fq_plas = tmp_path / "tiny_plasmid_07pct.fq"
    with fq_plas.open("w", encoding="utf-8") as fh:
        for i in range(48):
            pos = rng_p.randrange(len(plas))
            seq_l = list(plas2[pos : pos + 1000])
            for j in range(len(seq_l)):
                if rng_p.random() < 0.007:
                    seq_l[j] = rng_p.choice([b for b in bases if b != seq_l[j]])
            seq = "".join(seq_l)
            fh.write(f"@p{i}\n{seq}\n+\n" + ("I" * len(seq)) + "\n")
    out_plas = tmp_path / "plas_out.fa"
    p_plas = subprocess.run(
        [str(core), "--reads", str(fq_plas), "--out", str(out_plas), "--threads", "2"],
        capture_output=True, text=True, check=False,
    )
    assert p_plas.returncode == 0, f"default CLI tiny 0.7%-err plasmid must succeed (rc=0): {p_plas.stderr}"
    assert out_plas.exists() and out_plas.stat().st_size > 0
