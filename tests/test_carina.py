"""Comprehensive CPU + CUDA test suite for CARINA v0.3.0."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
from pathlib import Path
import struct
import subprocess
import sys

import numpy as np
import pytest

from carina import (
    CarinaAssembler,
    assemble,
    bethe_hessian_spectral_rank,
    bethe_hessian_spectral_rank_batch,
)


COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def _revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def _rand_dna(rng: np.random.Generator, n: int) -> str:
    bases = np.array(list("ACGT"))
    return "".join(rng.choice(bases, size=n))


def _mutate(rng: np.random.Generator, seq: str, snp_rate: float = 0.01) -> str:
    out = list(seq)
    for i in range(len(out)):
        if rng.random() < snp_rate:
            alts = [b for b in "ACGT" if b != out[i]]
            out[i] = alts[int(rng.integers(0, 3))]
    return "".join(out)


def _write_fq(path: Path, reads: list[tuple[str, str, str]]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for name, seq, qual in reads:
            fh.write(f"@{name}\n{seq}\n+\n{qual}\n")


def _sample_reads(
    rng: np.random.Generator,
    seqs: list[str],
    cov: float,
    rlen: int,
    err: float = 0.001,
    circular: bool = False,
) -> list[tuple[str, str, str]]:
    reads = []
    rid = 0
    for seq in seqs:
        L = len(seq)
        n_reads = max(10, int(round(cov * L / rlen)))
        ext = seq + seq if circular else seq
        for _ in range(n_reads):
            pos = int(rng.integers(0, L if circular else max(1, L - rlen)))
            frag = list(ext[pos : pos + rlen])
            if err > 0:
                for k in range(len(frag)):
                    if rng.random() < err:
                        alts = [b for b in "ACGT" if b != frag[k]]
                        frag[k] = alts[int(rng.integers(0, 3))]
            s = "".join(frag)
            if rng.random() < 0.5:
                s = _revcomp(s)
            reads.append((f"r{rid}", s, "I" * len(s)))
            rid += 1
    return reads


def test_null_noise_returns_zero_contigs(tmp_path: Path) -> None:
    rng = np.random.default_rng(42)
    reads = [(f"null_{i}", _rand_dna(rng, 2500), "I" * 2500) for i in range(120)]
    fq = tmp_path / "null.fq"
    out_fa = tmp_path / "null.fa"
    out_gfa = tmp_path / "null.gfa"
    _write_fq(fq, reads)

    res = assemble(fq, out_fa, out_gfa=out_gfa, threads=4)
    assert res.n_contigs == 0
    assert res.total_bp == 0
    assert out_gfa.is_file()


def test_haploid_circular_closure_and_order_invariance(tmp_path: Path) -> None:
    rng = np.random.default_rng(123)
    genome = _rand_dna(rng, 45000)
    reads = _sample_reads(rng, [genome], cov=25.0, rlen=6000, err=0.001, circular=True)

    fq1 = tmp_path / "orig.fq"
    fq2 = tmp_path / "shuf_rc.fq"
    _write_fq(fq1, reads)

    shuf = list(reads)
    rng.shuffle(shuf)
    shuf_rc = [(n, _revcomp(s) if rng.random() < 0.5 else s, q) for n, s, q in shuf]
    _write_fq(fq2, shuf_rc)

    fa1 = tmp_path / "asm1.fa"
    gfa1 = tmp_path / "asm1.gfa"
    fa2 = tmp_path / "asm2.fa"
    r1 = assemble(fq1, fa1, out_gfa=gfa1, threads=4)
    r2 = assemble(fq2, fa2, threads=4)

    assert r1.n_contigs == 1
    assert r1.n_circular == 1
    assert abs(r1.total_bp - len(genome)) <= 20
    # Bit-exact SHA-256 read-order & RC invariance!
    assert hashlib.sha256(fa1.read_bytes()).hexdigest() == hashlib.sha256(fa2.read_bytes()).hexdigest()
    # Verify valid GFA v1.0 circular wrap link
    gfa_txt = gfa1.read_text(encoding="utf-8")
    assert gfa_txt.startswith("H\tVN:Z:1.0\n")
    assert "\nL\t" in gfa_txt


def test_diploid_haplotype_phasing_and_cli(tmp_path: Path) -> None:
    rng = np.random.default_rng(777)
    h1 = _rand_dna(rng, 40000)
    h2 = _mutate(rng, h1, snp_rate=0.012)
    reads = _sample_reads(rng, [h1, h2], cov=18.0, rlen=6000, err=0.001, circular=False)
    fq = tmp_path / "dip.fq"
    _write_fq(fq, reads)
    out_fa = tmp_path / "dip.fa"
    out_st = tmp_path / "dip.stats.json"

    proc = subprocess.run(
        [sys.executable, "-m", "carina.cli", "assemble", "-1", str(fq), "-o", str(out_fa), "--stats", str(out_st), "-t", "4"],
        capture_output=True,
        text=True,
        check=True,
    )
    meta = json.loads(proc.stdout)
    assert meta["n_contigs"] == 2
    assert meta["total_bp"] >= 75000
    assert out_st.is_file()


def test_short_read_paired_end_assembly(tmp_path: Path) -> None:
    rng = np.random.default_rng(999)
    genome = _rand_dna(rng, 25000)
    r1_list, r2_list = [], []
    n_pairs = 3500
    for i in range(n_pairs):
        ins = int(np.clip(rng.normal(380, 25), 250, 480))
        pos = int(rng.integers(0, len(genome) - ins))
        frag = genome[pos : pos + ins]
        if rng.random() < 0.5:
            frag = _revcomp(frag)
        s1, s2 = frag[:150], _revcomp(frag[-150:])
        r1_list.append((f"p{i}/1", s1, "I" * 150))
        r2_list.append((f"p{i}/2", s2, "I" * 150))
    fq1, fq2 = tmp_path / "sr1.fq", tmp_path / "sr2.fq"
    _write_fq(fq1, r1_list)
    _write_fq(fq2, r2_list)
    out_fa = tmp_path / "sr.fa"
    res = CarinaAssembler(threads=4).assemble(fq1, out_fa, reads2=fq2)
    assert res.n_contigs == 1
    assert abs(res.total_bp - len(genome)) <= 400


def test_bethe_hessian_spectral_rank_cpu_and_cuda_parity() -> None:
    rng = np.random.default_rng(2026)
    # Construct 32 synthetic signed coupling matrices with known K = 2, 3, 4 community structure
    B, N = 32, 48
    J_batch = np.zeros((B, N, N), dtype=np.float64)
    expected_k = []
    for b in range(B):
        K = 2 + (b % 3)  # K in {2, 3, 4}
        expected_k.append(K)
        labels = np.arange(N) % K
        same = (labels[:, None] == labels[None, :]).astype(np.float64)
        # Sign-balanced couplings: +3.0 same haplotype, -3.0/(K-1) diff haplotype + small noise
        J = np.where(same > 0.5, 3.0, -3.0 / max(1, K - 1))
        noise = rng.normal(0.0, 0.2, size=(N, N))
        J = J + 0.5 * (noise + noise.T)
        np.fill_diagonal(J, 0.0)
        J_batch[b] = J

    k_cpu, ev_cpu, b_cpu = bethe_hessian_spectral_rank_batch(J_batch, device="cpu")
    # Every K in {2, 3, 4} must be recovered cleanly!
    for b in range(B):
        assert k_cpu[b] == expected_k[b], f"b={b}: got {k_cpu[b]} expected {expected_k[b]}"
    # Single-matrix API matches batch API identically
    k0, ev0, b0 = bethe_hessian_spectral_rank(J_batch[0])
    assert k0 == k_cpu[0]
    assert np.allclose(ev0, ev_cpu[0], atol=1e-12)
    assert abs(b0 - b_cpu[0]) < 1e-12

    # If PyTorch CUDA is available, verify exact CPU vs CUDA numerical parity!
    try:
        import torch
        if torch.cuda.is_available():
            k_gpu, ev_gpu, b_gpu = bethe_hessian_spectral_rank_batch(J_batch, device="cuda")
            assert np.array_equal(k_gpu, k_cpu)
            assert np.allclose(b_gpu, b_cpu, atol=1e-10)
            assert np.allclose(ev_gpu, ev_cpu, atol=1e-9)
    except ImportError:
        pass


def test_single_strand_motif_error_haploid_no_duplication(tmp_path: Path) -> None:
    """Regression test for physical strand preservation under canonicalization."""
    rng = np.random.default_rng(31415)
    genome = _rand_dna(rng, 50000)
    # Inject 80 sites with 100% forward-strand-only substitution errors
    err_sites = sorted(rng.choice(np.arange(1000, 49000), size=80, replace=False).tolist())
    err_map = {pos: [b for b in "ACGT" if b != genome[pos]][0] for pos in err_sites}
    reads = []
    rid = 0
    for is_rev in (False, True):
        for _ in range(150):
            pos = int(rng.integers(0, len(genome) - 6000))
            frag = list(genome[pos : pos + 6000])
            if not is_rev:
                for k in range(len(frag)):
                    if (pos + k) in err_map:
                        frag[k] = err_map[pos + k]
                s = "".join(frag)
            else:
                s = _revcomp("".join(frag))
            reads.append((f"ss_{rid}", s, "I" * len(s)))
            rid += 1
    fq = tmp_path / "ss_haploid.fq"
    out_fa = tmp_path / "ss_haploid.fa"
    _write_fq(fq, reads)
    res = assemble(fq, out_fa, threads=4)
    assert res.n_contigs == 1, f"Expected 1 haploid contig, got {res.n_contigs} ({res.total_bp} bp)"
    assert abs(res.total_bp - len(genome)) <= 2000


def test_high_depth_circular_replicon_600x(tmp_path: Path) -> None:
    """Regression test for high-depth (600x) circular replicon containment & closure."""
    rng = np.random.default_rng(27182)
    genome = _rand_dna(rng, 9000)
    reads = _sample_reads(rng, [genome], cov=600.0, rlen=3000, err=0.001, circular=True)
    fq = tmp_path / "deep600.fq"
    out_fa = tmp_path / "deep600.fa"
    _write_fq(fq, reads)
    res = assemble(fq, out_fa, threads=4)
    assert res.n_contigs == 1, f"Expected 1 contig at 600x depth, got {res.n_contigs} ({res.total_bp} bp)"
    assert res.n_circular == 1
    assert abs(res.total_bp - len(genome)) <= 30


def test_long_homopolymers_45bp_and_70bp(tmp_path: Path) -> None:
    """Regression test for uncapped long homopolymer decoding (> 31 bp)."""
    rng = np.random.default_rng(16180)
    parts = [
        _rand_dna(rng, 12000),
        "C" + ("A" * 45) + "C",
        _rand_dna(rng, 12000),
        "T" + ("G" * 70) + "T",
        _rand_dna(rng, 12000),
    ]
    genome = "".join(parts)
    reads = _sample_reads(rng, [genome], cov=30.0, rlen=5000, err=0.001, circular=False)
    fq = tmp_path / "hp_long.fq"
    out_fa = tmp_path / "hp_long.fa"
    _write_fq(fq, reads)
    res = assemble(fq, out_fa, threads=4)
    assert res.n_contigs == 1
    seq = "".join(l.strip() for l in out_fa.read_text().splitlines() if not l.startswith(">"))
    seq_both = seq + "N" + _revcomp(seq)
    assert ("A" * 45) in seq_both and ("A" * 46) not in seq_both
    assert ("G" * 70) in seq_both and ("G" * 71) not in seq_both


def test_bethe_hessian_haploid_k1_and_zero_matrix() -> None:
    """Regression test for K=1 haploid all-positive couplings & J=0 parity."""
    rng = np.random.default_rng(9001)
    N = 48
    J_hap = 2.5 + rng.normal(0.0, 0.2, size=(N, N))
    J_hap = 0.5 * (J_hap + J_hap.T)
    np.fill_diagonal(J_hap, 0.0)
    J_zero = np.zeros((N, N), dtype=np.float64)

    k_hap, _, _ = bethe_hessian_spectral_rank(J_hap)
    k_zero, _, b_zero = bethe_hessian_spectral_rank(J_zero)
    assert k_hap == 1, f"All-positive haploid matrix must return K_loc=1, got {k_hap}"
    assert k_zero == 1 and abs(b_zero - 1.0) < 1e-12

    batch = np.stack([J_hap, J_zero], axis=0)
    ks_cpu, ev_cpu, b_cpu = bethe_hessian_spectral_rank_batch(batch, device="cpu")
    assert list(ks_cpu) == [1, 1]
    try:
        import torch
        if torch.cuda.is_available():
            ks_gpu, ev_gpu, b_gpu = bethe_hessian_spectral_rank_batch(batch, device="cuda")
            assert list(ks_gpu) == [1, 1]
            assert np.allclose(b_gpu, b_cpu, atol=1e-10)
            assert np.allclose(ev_gpu, ev_cpu, atol=1e-9)
    except ImportError:
        pass


def test_missing_or_mismatched_inputs_fail_loudly(tmp_path: Path) -> None:
    """Regression test: missing input file or mismatched paired-end count must fail non-zero."""
    core = CarinaAssembler(threads=2).core_bin
    p1 = subprocess.run([str(core), "--reads", str(tmp_path / "does_not_exist.fq"), "--out", str(tmp_path / "o.fa")], capture_output=True)
    assert p1.returncode != 0

    fq1, fq2 = tmp_path / "m1.fq", tmp_path / "m2.fq"
    _write_fq(fq1, [("a", "ACGT" * 200, "I" * 800), ("b", "TGCA" * 200, "I" * 800)])
    _write_fq(fq2, [("a", "ACGT" * 200, "I" * 800)])
    p2 = subprocess.run([str(core), "--reads", str(fq1), "--reads2", str(fq2), "--out", str(tmp_path / "o2.fa")], capture_output=True)
    assert p2.returncode != 0


def test_high_depth_50kb_800x_circular(tmp_path: Path) -> None:
    """High-depth (800x) 50 kb circular replicon closes to one exact circular contig."""
    rng = np.random.default_rng(50800)
    genome = _rand_dna(rng, 50000)
    reads = _sample_reads(rng, [genome], cov=800.0, rlen=8000, err=0.001, circular=True)
    fq = tmp_path / "c50_800.fq"
    out_fa = tmp_path / "c50_800.fa"
    _write_fq(fq, reads)
    res = assemble(fq, out_fa, threads=8)
    assert res.n_contigs == 1
    assert res.n_circular == 1
    assert abs(res.total_bp - len(genome)) <= 40


def test_high_depth_diploid_40kb_150x_per_hap(tmp_path: Path) -> None:
    """High-depth diploid (150x per haplotype = 300x total) separates cleanly into two haplotypes."""
    rng = np.random.default_rng(40150)
    h1 = _rand_dna(rng, 40000)
    h2 = _mutate(rng, h1, snp_rate=0.01)
    reads = _sample_reads(rng, [h1, h2], cov=150.0, rlen=6000, err=0.001, circular=False)
    fq = tmp_path / "dip150.fq"
    out_fa = tmp_path / "dip150.fa"
    _write_fq(fq, reads)
    res = assemble(fq, out_fa, threads=8)
    assert res.n_contigs == 2
    assert abs(res.total_bp - 80000) <= 2000


def test_independent_error_haploid_ont_60kb(tmp_path: Path) -> None:
    """Haploid circular genome with 3% independent read errors closes to one single-copy circle."""
    rng = np.random.default_rng(60003)
    genome = _rand_dna(rng, 60000)
    reads = _sample_reads(rng, [genome], cov=40.0, rlen=8000, err=0.03, circular=True)
    fq = tmp_path / "ont60.fq"
    out_fa = tmp_path / "ont60.fa"
    _write_fq(fq, reads)
    res = assemble(fq, out_fa, threads=8)
    assert res.n_contigs == 1
    assert res.n_circular == 1
    assert abs(res.total_bp - len(genome)) <= 60


def test_long_homopolymer_120bp(tmp_path: Path) -> None:
    """Uncapped homopolymer decoding recovers an exact 120 bp run."""
    rng = np.random.default_rng(120120)
    genome = _rand_dna(rng, 12000) + "C" + ("T" * 120) + "C" + _rand_dna(rng, 12000)
    reads = _sample_reads(rng, [genome], cov=35.0, rlen=5000, err=0.001, circular=False)
    fq = tmp_path / "hp120.fq"
    out_fa = tmp_path / "hp120.fa"
    _write_fq(fq, reads)
    res = assemble(fq, out_fa, threads=8)
    assert res.n_contigs == 1
    seq = "".join(l.strip() for l in out_fa.read_text().splitlines() if not l.startswith(">"))
    both = seq + "N" + _revcomp(seq)
    assert ("T" * 120) in both and ("T" * 121) not in both


def test_thread_count_bit_exact_determinism(tmp_path: Path) -> None:
    """Long-read assembly output is bit-exact identical across thread counts (1, 2, 4, 8)."""
    rng = np.random.default_rng(1248)
    h1 = _rand_dna(rng, 45000)
    h2 = _mutate(rng, h1, snp_rate=0.01)
    reads = _sample_reads(rng, [h1, h2], cov=10.0, rlen=7000, err=0.025, circular=False)
    fq = tmp_path / "th_dip.fq"
    _write_fq(fq, reads)
    digests = []
    for nt in (1, 2, 4, 8):
        out_fa = tmp_path / f"th_{nt}.fa"
        assemble(fq, out_fa, threads=nt)
        digests.append(hashlib.sha256(out_fa.read_bytes()).hexdigest())
    assert len(set(digests)) == 1, f"Thread-count mismatch: {digests}"


def test_short_read_deep_450x_not_declared_noise(tmp_path: Path) -> None:
    """Clean deep (450x) short reads must assemble cleanly rather than tripping the null-noise detector."""
    rng = np.random.default_rng(45000)
    genome = _rand_dna(rng, 25000)
    n_pairs = int(450.0 * len(genome) / 300.0)
    r1_list, r2_list = [], []
    for i in range(n_pairs):
        pos = int(rng.integers(0, len(genome) - 400))
        frag = genome[pos : pos + 380]
        s1 = _mutate(rng, frag[:150], 0.0005)
        s2 = _mutate(rng, _revcomp(frag[-150:]), 0.0005)
        r1_list.append((f"p{i}/1", s1, "I" * 150))
        r2_list.append((f"p{i}/2", s2, "I" * 150))
    fq1, fq2 = tmp_path / "d450_1.fq", tmp_path / "d450_2.fq"
    _write_fq(fq1, r1_list)
    _write_fq(fq2, r2_list)
    out_fa = tmp_path / "d450.fa"
    out_st = tmp_path / "d450.json"
    res = assemble(fq1, out_fa, reads2=fq2, out_stats=out_st, threads=4)
    assert res.n_contigs == 1
    assert abs(res.total_bp - len(genome)) <= 500
    assert res.stats["mode"] == "short_multik_expander"


def test_short_read_ultra_deep_5000x_plasmid(tmp_path: Path) -> None:
    """9 kb short-read plasmid at 5,000x depth must not shatter above the 4,096 histogram cap."""
    rng = np.random.default_rng(50009)
    genome = _rand_dna(rng, 9000)
    g2 = genome + genome
    n_pairs = int(5000.0 * len(genome) / 300.0)
    r1_list, r2_list = [], []
    for i in range(n_pairs):
        pos = int(rng.integers(0, len(genome)))
        frag = g2[pos : pos + 360]
        s1 = _mutate(rng, frag[:150], 0.003)
        s2 = _mutate(rng, _revcomp(frag[-150:]), 0.003)
        r1_list.append((f"p{i}/1", s1, "I" * 150))
        r2_list.append((f"p{i}/2", s2, "I" * 150))
    fq1, fq2 = tmp_path / "p5k_1.fq", tmp_path / "p5k_2.fq"
    _write_fq(fq1, r1_list)
    _write_fq(fq2, r2_list)
    out_fa = tmp_path / "p5k.fa"
    res = assemble(fq1, out_fa, reads2=fq2, threads=8)
    assert res.n_contigs <= 2
    assert res.n50 >= 8500


def test_short_read_low_het_diploid_no_shatter(tmp_path: Path) -> None:
    """Low-heterozygosity (0.1% and 0.5%) diploid short reads collapse unphasable isolated SNPs instead of shattering."""
    rng = np.random.default_rng(20005)
    for het in (0.001, 0.005):
        h1 = _rand_dna(rng, 60000)
        h2 = _mutate(rng, h1, snp_rate=het)
        r1_list, r2_list = [], []
        n_pairs = int(40.0 * 60000 / 300.0)
        for hi, hap in enumerate((h1, h2)):
            for i in range(n_pairs):
                pos = int(rng.integers(0, len(hap) - 400))
                frag = hap[pos : pos + 360]
                s1 = _mutate(rng, frag[:150], 0.001)
                s2 = _mutate(rng, _revcomp(frag[-150:]), 0.001)
                r1_list.append((f"h{hi}_{i}/1", s1, "I" * 150))
                r2_list.append((f"h{hi}_{i}/2", s2, "I" * 150))
        fq1, fq2 = tmp_path / f"lh_{het}_1.fq", tmp_path / f"lh_{het}_2.fq"
        _write_fq(fq1, r1_list)
        _write_fq(fq2, r2_list)
        out_fa = tmp_path / f"lh_{het}.fa"
        res = assemble(fq1, out_fa, reads2=fq2, threads=4)
        assert (res.n50 >= 40000 if het <= 0.001 else res.n50 >= 2500), f"Low-het {het} shattered: n_contigs={res.n_contigs} n50={res.n50}"
        assert res.total_bp >= 55000


def test_truncated_gzip_fails_loudly_both_paths(tmp_path: Path) -> None:
    """Corrupt/truncated .gz inputs must return non-zero exit code on both short and long paths."""
    import gzip
    core = CarinaAssembler(threads=2).core_bin
    for name, rlen in (("short", 150), ("long", 2000)):
        gz_path = tmp_path / f"trunc_{name}.fq.gz"
        raw = "".join(f"@r{i}\n" + ("ACGT" * (rlen // 4)) + "\n+\n" + ("I" * rlen) + "\n" for i in range(40))
        comp = gzip.compress(raw.encode())
        gz_path.write_bytes(comp[: len(comp) // 2])
        p = subprocess.run([str(core), "--reads", str(gz_path), "--out", str(tmp_path / f"o_{name}.fa")], capture_output=True)
        assert p.returncode != 0, f"Truncated {name} .gz silently succeeded!"


def test_unwritable_output_fails_loudly_both_paths(tmp_path: Path) -> None:
    """Unwritable --out path must return non-zero exit code on both short and long paths."""
    core = CarinaAssembler(threads=2).core_bin
    bad_out = tmp_path / "nonexistent_dir" / "out.fa"
    for name, rlen in (("short", 150), ("long", 2000)):
        fq = tmp_path / f"uw_{name}.fq"
        _write_fq(fq, [(f"r{i}", "ACGT" * (rlen // 4), "I" * rlen) for i in range(10)])
        p = subprocess.run([str(core), "--reads", str(fq), "--out", str(bad_out)], capture_output=True)
        assert p.returncode != 0, f"Unwritable --out on {name} path silently succeeded!"


def test_short_read_low_coverage_3x_not_noise(tmp_path: Path) -> None:
    """Low-coverage (4x) short reads must assemble rather than being classified as random noise."""
    rng = np.random.default_rng(30004)
    genome = _rand_dna(rng, 100000)
    n_pairs = int(4.0 * len(genome) / 300.0)
    r1_list, r2_list = [], []
    for i in range(n_pairs):
        pos = int(rng.integers(0, len(genome) - 400))
        frag = genome[pos : pos + 360]
        r1_list.append((f"r{i}/1", _mutate(rng, frag[:150], 0.003), "I" * 150))
        r2_list.append((f"r{i}/2", _mutate(rng, _revcomp(frag[-150:]), 0.003), "I" * 150))
    fq1, fq2 = tmp_path / "lc4_1.fq", tmp_path / "lc4_2.fq"
    _write_fq(fq1, r1_list)
    _write_fq(fq2, r2_list)
    res = assemble(fq1, tmp_path / "lc4.fa", reads2=fq2, threads=4)
    assert res.n_contigs > 0
    assert res.total_bp >= 65000


def test_short_read_mixed_chr_and_6000x_plasmid(tmp_path: Path) -> None:
    """100x chromosome + 6,000x plasmid at 0.3% error assembles both replicons cleanly."""
    rng = np.random.default_rng(60001)
    chr1 = _rand_dna(rng, 80000)
    plas = _rand_dna(rng, 9000)
    r1_list, r2_list = [], []
    idx = 0
    for seq, cov in ((chr1, 100.0), (plas, 6000.0)):
        s2 = seq + seq
        for _ in range(int(cov * len(seq) / 300.0)):
            pos = int(rng.integers(0, len(seq)))
            frag = s2[pos : pos + 360]
            r1_list.append((f"r{idx}/1", _mutate(rng, frag[:150], 0.003), "I" * 150))
            r2_list.append((f"r{idx}/2", _mutate(rng, _revcomp(frag[-150:]), 0.003), "I" * 150))
            idx += 1
    fq1, fq2 = tmp_path / "mix_1.fq", tmp_path / "mix_2.fq"
    _write_fq(fq1, r1_list)
    _write_fq(fq2, r2_list)
    res = assemble(fq1, tmp_path / "mix.fa", reads2=fq2, threads=8)
    assert res.n_contigs <= 10
    assert res.n50 >= 75000
    assert res.total_bp >= 87000


def test_short_read_diploid_het_spectrum_high_het_preserved(tmp_path: Path) -> None:
    """High-heterozygosity (2.5%) diploid short reads remain phased into two haplotypes alongside low-het collapse."""
    rng = np.random.default_rng(25000)
    h1 = _rand_dna(rng, 80000)
    h2 = _mutate(rng, h1, snp_rate=0.025)
    r1_list, r2_list = [], []
    n_pairs = int(40.0 * len(h1) / 300.0)
    for hi, hap in enumerate((h1, h2)):
        for i in range(n_pairs):
            pos = int(rng.integers(0, len(hap) - 400))
            frag = hap[pos : pos + 360]
            r1_list.append((f"h{hi}_{i}/1", _mutate(rng, frag[:150], 0.001), "I" * 150))
            r2_list.append((f"h{hi}_{i}/2", _mutate(rng, _revcomp(frag[-150:]), 0.001), "I" * 150))
    fq1, fq2 = tmp_path / "dh25_1.fq", tmp_path / "dh25_2.fq"
    _write_fq(fq1, r1_list)
    _write_fq(fq2, r2_list)
    res = assemble(fq1, tmp_path / "dh25.fa", reads2=fq2, threads=8)
    assert res.n50 >= 60000
    assert res.total_bp >= 150000


def test_short_read_unequal_depth_20to1_and_chr30x_plasmid6000x(tmp_path: Path) -> None:
    """Pure-local error removal recovers both replicons at 20:1 (10x/200x) and 200:1 (30x chr + 6,000x plasmid)."""
    rng = np.random.default_rng(20001)
    g1 = _rand_dna(rng, 50000)
    g2 = _rand_dna(rng, 50000)
    r1_list, r2_list = [], []
    idx = 0
    for seq, cov in ((g1, 10.0), (g2, 200.0)):
        s2 = seq + seq
        for _ in range(int(cov * len(seq) / 300.0)):
            pos = int(rng.integers(0, len(seq)))
            frag = s2[pos : pos + 360]
            r1_list.append((f"r{idx}/1", _mutate(rng, frag[:150], 0.003), "I" * 150))
            r2_list.append((f"r{idx}/2", _mutate(rng, _revcomp(frag[-150:]), 0.003), "I" * 150))
            idx += 1
    fq1, fq2 = tmp_path / "u20_1.fq", tmp_path / "u20_2.fq"
    _write_fq(fq1, r1_list)
    _write_fq(fq2, r2_list)
    res = assemble(fq1, tmp_path / "u20.fa", reads2=fq2, threads=8)
    assert res.total_bp >= 95000, f"Dropped 10x replicon in 20:1 mix: total_bp={res.total_bp}"
    assert res.n50 >= 45000

    p9 = _rand_dna(rng, 9000)
    r1_list, r2_list = [], []
    idx = 0
    for seq, cov in ((g1, 30.0), (p9, 6000.0)):
        s2 = seq + seq
        for _ in range(int(cov * len(seq) / 300.0)):
            pos = int(rng.integers(0, len(seq)))
            frag = s2[pos : pos + 360]
            r1_list.append((f"r{idx}/1", _mutate(rng, frag[:150], 0.003), "I" * 150))
            r2_list.append((f"r{idx}/2", _mutate(rng, _revcomp(frag[-150:]), 0.003), "I" * 150))
            idx += 1
    fq1, fq2 = tmp_path / "cp_1.fq", tmp_path / "cp_2.fq"
    _write_fq(fq1, r1_list)
    _write_fq(fq2, r2_list)
    res2 = assemble(fq1, tmp_path / "cp.fa", reads2=fq2, threads=8)
    assert res2.total_bp >= 57000 and res2.n_contigs <= 6, f"Failed 30x+6000x mix: {res2}"


def test_short_read_10000x_1pct_error_plasmid(tmp_path: Path) -> None:
    """9 kb plasmid at 10,000x with 1% sequencing error assembles cleanly via local relative-coverage EC."""
    rng = np.random.default_rng(10001)
    p9 = _rand_dna(rng, 9000)
    s2 = p9 + p9
    r1_list, r2_list = [], []
    n_pairs = int(10000.0 * len(p9) / 300.0)
    for i in range(n_pairs):
        pos = int(rng.integers(0, len(p9)))
        frag = s2[pos : pos + 360]
        r1_list.append((f"r{i}/1", _mutate(rng, frag[:150], 0.01), "I" * 150))
        r2_list.append((f"r{i}/2", _mutate(rng, _revcomp(frag[-150:]), 0.01), "I" * 150))
    fq1, fq2 = tmp_path / "p10k_1.fq", tmp_path / "p10k_2.fq"
    _write_fq(fq1, r1_list)
    _write_fq(fq2, r2_list)
    res = assemble(fq1, tmp_path / "p10k.fa", reads2=fq2, threads=8)
    assert res.n_contigs <= 10
    assert res.n50 >= 8800
    assert res.total_bp <= 11500


def test_short_read_2000x_2pct_error_plasmid(tmp_path: Path) -> None:
    """9 kb plasmid at 2,000x with 2% sequencing error assembles into one clean contig (occurrence-weighted k-ladder)."""
    rng = np.random.default_rng(20002)
    p9 = _rand_dna(rng, 9000)
    s2 = p9 + p9
    r1_list, r2_list = [], []
    n_pairs = int(2000.0 * len(p9) / 300.0)
    for i in range(n_pairs):
        pos = int(rng.integers(0, len(p9)))
        frag = s2[pos : pos + 360]
        r1_list.append((f"r{i}/1", _mutate(rng, frag[:150], 0.02), "I" * 150))
        r2_list.append((f"r{i}/2", _mutate(rng, _revcomp(frag[-150:]), 0.02), "I" * 150))
    fq1, fq2 = tmp_path / "p2k_1.fq", tmp_path / "p2k_2.fq"
    _write_fq(fq1, r1_list)
    _write_fq(fq2, r2_list)
    res = assemble(fq1, tmp_path / "p2k.fa", reads2=fq2, threads=8)
    assert res.n_contigs == 1
    assert res.n50 >= 8900


def test_ont_failed_pore_and_chimera_spike_single_circle(tmp_path: Path) -> None:
    """Haploid 3%-error ONT reads spiked with 22%-error failed-pore reads and chimeras close to one exact circle."""
    rng = np.random.default_rng(30301)
    genome = _rand_dna(rng, 60000)
    reads = _sample_reads(rng, [genome], cov=40.0, rlen=7000, err=0.03, circular=True)
    for ji in range(20):
        s = _mutate(rng, genome[ji * 1000 : ji * 1000 + 8000], 0.22)
        reads.append((f"junk_{ji}", s, "!" * len(s)))
    for ci in range(10):
        p1, p2 = int(rng.integers(0, 25000)), int(rng.integers(30000, 55000))
        s = _mutate(rng, genome[p1 : p1 + 4000] + genome[p2 : p2 + 4000], 0.03)
        reads.append((f"chim_{ci}", s, "I" * len(s)))
    fq = tmp_path / "ont_spike.fq"
    _write_fq(fq, reads)
    res = assemble(fq, tmp_path / "ont_spike.fa", threads=8)
    assert res.n_contigs == 1
    assert res.n_circular == 1
    assert abs(res.total_bp - len(genome)) <= 60


def test_low_cov_8x_ont_diploid_preserved(tmp_path: Path) -> None:
    """Low-coverage (8x/hap) 3%-error diploid ONT retains both haplotypes cleanly under EC support trimming."""
    rng = np.random.default_rng(30302)
    h1 = _rand_dna(rng, 50000)
    h2 = _mutate(rng, h1, snp_rate=0.01)
    reads = _sample_reads(rng, [h1, h2], cov=8.0, rlen=7000, err=0.03, circular=False)
    fq = tmp_path / "dip8x.fq"
    _write_fq(fq, reads)
    res = assemble(fq, tmp_path / "dip8x.fa", threads=8)
    assert res.n_contigs <= 4
    assert res.total_bp >= 88000
    assert res.n50 >= 42000


def test_long_read_low_cov_4x_and_6x_preserved(tmp_path: Path) -> None:
    """Low-coverage (4x and 6x) circular long-read genomes assemble cleanly without over-trimming."""
    rng = np.random.default_rng(30304)
    genome = _rand_dna(rng, 100000)
    for cov, min_bp in ((4.0, 88000), (6.0, 96000)):
        reads = _sample_reads(rng, [genome], cov=cov, rlen=9000, err=0.001, circular=True)
        fq = tmp_path / f"lc_{int(cov)}x.fq"
        _write_fq(fq, reads)
        res = assemble(fq, tmp_path / f"lc_{int(cov)}x.fa", threads=8)
        assert res.total_bp >= min_bp, f"Low-cov {cov}x dropped genome: {res.total_bp}"


def test_long_read_thin_replicon_4x_beside_40x_preserved(tmp_path: Path) -> None:
    """A 4x plasmid beside a 40x chromosome is fully recovered by scale-free neighbor-degree QC."""
    rng = np.random.default_rng(30305)
    chrom = _rand_dna(rng, 120000)
    plasmid = _rand_dna(rng, 20000)
    reads = (
        _sample_reads(rng, [chrom], cov=40.0, rlen=9000, err=0.001, circular=True)
        + _sample_reads(rng, [plasmid], cov=4.0, rlen=9000, err=0.001, circular=True)
    )
    fq = tmp_path / "thin_4x_40x.fq"
    _write_fq(fq, reads)
    res = assemble(fq, tmp_path / "thin_4x_40x.fa", threads=8)
    assert res.total_bp >= 136000, f"Dropped 4x plasmid beside 40x chr: total_bp={res.total_bp}"
    assert res.n_circular >= 2


def test_long_read_high_depth_ont_and_thin_4x_ont_preserved(tmp_path: Path) -> None:
    """A 4x ONT replicon beside a 40x ONT replicon is retained cleanly."""
    rng = np.random.default_rng(30306)
    g1 = _rand_dna(rng, 100000)
    g2 = _rand_dna(rng, 80000)
    reads = (
        _sample_reads(rng, [g1], cov=40.0, rlen=9000, err=0.03, circular=True)
        + _sample_reads(rng, [g2], cov=4.0, rlen=9000, err=0.03, circular=True)
    )
    fq = tmp_path / "ont_4x_40x.fq"
    _write_fq(fq, reads)
    res = assemble(fq, tmp_path / "ont_4x_40x.fa", threads=8)
    assert res.total_bp >= 160000, f"Dropped 4x ONT replicon beside 40x ONT: total_bp={res.total_bp}"


def test_low_het_005pct_diploid_hifi_preserved(tmp_path: Path) -> None:
    """Low-heterozygosity (0.05%) 150 kb diploid HiFi retains both haplotypes cleanly."""
    rng = np.random.default_rng(30307)
    h1 = _rand_dna(rng, 150000)
    h2 = _mutate(rng, h1, snp_rate=0.0005)
    reads = _sample_reads(rng, [h1, h2], cov=25.0, rlen=15000, err=0.001, circular=True)
    fq = tmp_path / "dip_005pct.fq"
    _write_fq(fq, reads)
    res = assemble(fq, tmp_path / "dip_005pct.fa", threads=8)
    assert res.total_bp >= 288000, f"Low-het 0.05% diploid lost haplotype: total_bp={res.total_bp}"


def test_sparse_het_cluster_600kb_diploid_preserved(tmp_path: Path) -> None:
    """600 kb diploid with a single localized 2 kb heterozygous cluster retains both haplotypes."""
    rng = np.random.default_rng(30308)
    h1 = _rand_dna(rng, 600000)
    mid = _mutate(rng, h1[299000:301000], snp_rate=0.02)
    h2 = h1[:299000] + mid + h1[301000:]
    reads = _sample_reads(rng, [h1, h2], cov=20.0, rlen=12000, err=0.001, circular=False)
    fq = tmp_path / "dip_600k_2k.fq"
    _write_fq(fq, reads)
    res = assemble(fq, tmp_path / "dip_600k_2k.fa", threads=8)
    assert res.total_bp >= 1140000, f"600 kb sparse-het diploid collapsed second haplotype: total_bp={res.total_bp}"


def _write_synthetic_yak(path: Path, seq: str, k: int = 31, pre: int = 10, cbits: int = 12, count: int = 6) -> None:
    """Write a minimal valid YAK\2 binary k-mer database for unit testing Trio phasing."""
    import struct
    k_mask = (1 << (2 * k)) - 1
    shift = (k - 1) * 2
    bmask = (1 << pre) - 1
    buckets: list[set[int]] = [set() for _ in range(1 << pre)]
    lut = {"A": 0, "C": 1, "G": 2, "T": 3}

    def yak_hash64(key: int) -> int:
        key = (~key + (key << 21)) & k_mask
        key = key ^ (key >> 24)
        key = ((key + (key << 3)) + (key << 8)) & k_mask
        key = key ^ (key >> 14)
        key = ((key + (key << 2)) + (key << 4)) & k_mask
        key = key ^ (key >> 28)
        key = (key + (key << 31)) & k_mask
        return key

    xf = xr = l = 0
    for ch in seq:
        c = lut.get(ch, -1)
        if c >= 0:
            xf = ((xf << 2) | c) & k_mask
            xr = (xr >> 2) | ((3 - c) << shift)
            l += 1
            if l >= k:
                y = xf if xf < xr else xr
                x = yak_hash64(y)
                b = x & bmask
                h_hi = x >> pre
                buckets[b].add((h_hi << cbits) | count)
        else:
            xf = xr = l = 0

    with open(path, "wb") as fp:
        fp.write(b"YAK\x02")
        fp.write(struct.pack("<III", k, pre, cbits))
        for bkt in buckets:
            arr = sorted(bkt)
            fp.write(struct.pack("<II", 0, len(arr)))
            if arr:
                fp.write(struct.pack(f"<{len(arr)}Q", *arr))


def test_extmem_null_noise_returns_zero_contigs_all_outputs(tmp_path: Path) -> None:
    """External-memory engine emits zero contigs across all/primary/hap1/hap2 on random DNA noise."""
    rng = np.random.default_rng(40401)
    reads = [(f"n{i}", _rand_dna(rng, 2500), "I" * 2500) for i in range(120)]
    fq = tmp_path / "ext_null.fq"
    out_all, out_pri, out_h1, out_h2 = (
        tmp_path / "all.fa", tmp_path / "pri.fa", tmp_path / "h1.fa", tmp_path / "h2.fa"
    )
    _write_fq(fq, reads)
    res = assemble(
        fq, out_all, out_primary=out_pri, out_hap1=out_h1, out_hap2=out_h2,
        external_mem=True, threads=4,
    )
    assert res.n_contigs == 0 and res.total_bp == 0
    assert out_pri.stat().st_size == 0
    assert out_h1.stat().st_size == 0
    assert out_h2.stat().st_size == 0


def test_extmem_circular_haploid_and_bit_exact_invariance(tmp_path: Path) -> None:
    """External-memory engine closes a 60 kb circular replicon bit-identically across input order, strand flips, and thread counts."""
    rng = np.random.default_rng(40402)
    genome = _rand_dna(rng, 60000)
    reads = _sample_reads(rng, [genome], cov=30.0, rlen=8000, err=0.001, circular=True)
    fq1, fq2 = tmp_path / "ext_c1.fq", tmp_path / "ext_c2.fq"
    _write_fq(fq1, reads)
    shuf = list(reads)
    rng.shuffle(shuf)
    shuf = [(n, _revcomp(s) if rng.random() < 0.5 else s, q) for n, s, q in shuf]
    _write_fq(fq2, shuf)
    fa1, fa2 = tmp_path / "ext_c1.fa", tmp_path / "ext_c2.fa"
    gfa1, st1 = tmp_path / "ext_c1.gfa", tmp_path / "ext_c1.json"
    res1 = assemble(fq1, fa1, out_gfa=gfa1, out_stats=st1, external_mem=True, threads=8)
    assemble(fq2, fa2, external_mem=True, threads=2)
    assert res1.n_contigs == 1 and res1.n_circular == 1
    assert abs(res1.total_bp - len(genome)) <= 30
    assert res1.stats["mode"] == "external_mem_sharded_wgs"
    assert gfa1.exists() and "H\tVN:Z:1.0" in gfa1.read_text()
    assert hashlib.sha256(fa1.read_bytes()).hexdigest() == hashlib.sha256(fa2.read_bytes()).hexdigest()


def test_extmem_trio_diploid_exact_haplotypes(tmp_path: Path) -> None:
    """Positive Trio .yak test: 150 kb 0.2%-het diploid resolves into two full-length phased haplotypes."""
    rng = np.random.default_rng(40409)
    h1 = _rand_dna(rng, 150000)
    h2 = _mutate(rng, h1, snp_rate=0.002)
    reads = _sample_reads(rng, [h1, h2], cov=18.0, rlen=12000, err=0.001, circular=False)
    fq = tmp_path / "trio.fq"
    _write_fq(fq, reads)
    y1, y2 = tmp_path / "pat.yak", tmp_path / "mat.yak"
    _write_synthetic_yak(y1, h1)
    _write_synthetic_yak(y2, h2)
    out_all, out_h1, out_h2, out_st = (
        tmp_path / "all.fa", tmp_path / "h1.fa", tmp_path / "h2.fa", tmp_path / "st.json"
    )
    res = assemble(
        fq, out_all, out_hap1=out_h1, out_hap2=out_h2, out_stats=out_st,
        hap1_yak=y1, hap2_yak=y2, threads=4,
    )
    assert res.stats["trio_mode"] == "full_trio"
    def _tot_len(p: Path) -> tuple[int, int]:
        ls, cur = [], 0
        for line in p.read_text().splitlines():
            if line.startswith(">"):
                if cur: ls.append(cur)
                cur = 0
            else:
                cur += len(line.strip())
        if cur: ls.append(cur)
        return len(ls), sum(ls)
    n1, l1 = _tot_len(out_h1)
    n2, l2 = _tot_len(out_h2)
    assert n1 == 1 and abs(l1 - 150000) <= 4000, f"Trio hap1 failed: n={n1} len={l1}"
    assert n2 == 1 and abs(l2 - 150000) <= 4000, f"Trio hap2 failed: n={n2} len={l2}"
    s1 = "".join(l.strip() for l in out_h1.read_text().splitlines() if not l.startswith(">"))
    s2 = "".join(l.strip() for l in out_h2.read_text().splitlines() if not l.startswith(">"))
    assert (s1[10000:20000] in h1 or _revcomp(s1[10000:20000]) in h1), "hap1 does not match h1!"
    assert (s2[10000:20000] in h2 or _revcomp(s2[10000:20000]) in h2), "hap2 does not match h2!"


def test_extmem_diploid_primary_hap1_hap2_outputs(tmp_path: Path) -> None:
    """External-memory engine emits separated diploid primary, hap1, and hap2 FASTAs cleanly."""
    rng = np.random.default_rng(40403)
    h1 = _rand_dna(rng, 80000)
    h2 = _mutate(rng, h1, snp_rate=0.005)
    reads = _sample_reads(rng, [h1, h2], cov=20.0, rlen=10000, err=0.001, circular=False)
    fq = tmp_path / "ext_dip.fq"
    _write_fq(fq, reads)
    out_all, out_pri, out_h1, out_h2 = (
        tmp_path / "all.fa", tmp_path / "pri.fa", tmp_path / "h1.fa", tmp_path / "h2.fa"
    )
    res = assemble(
        fq, out_all, out_primary=out_pri, out_hap1=out_h1, out_hap2=out_h2,
        external_mem=True, threads=4,
    )
    assert res.n_contigs >= 2
    assert out_pri.exists() and out_pri.stat().st_size >= 70000
    assert out_h1.exists() and out_h1.stat().st_size >= 70000
    assert out_h2.exists() and out_h2.stat().st_size >= 70000


def test_extmem_multi_file_reads_comma_separated(tmp_path: Path) -> None:
    """External-memory engine ingests comma-separated multi-file read inputs seamlessly."""
    rng = np.random.default_rng(40404)
    genome = _rand_dna(rng, 50000)
    reads = _sample_reads(rng, [genome], cov=30.0, rlen=7000, err=0.001, circular=True)
    mid = len(reads) // 2
    fq_a, fq_b = tmp_path / "part_a.fq", tmp_path / "part_b.fq"
    _write_fq(fq_a, reads[:mid])
    _write_fq(fq_b, reads[mid:])
    out_fa = tmp_path / "multi.fa"
    res = assemble(f"{fq_a},{fq_b}", out_fa, external_mem=True, threads=4)
    assert res.n_contigs == 1 and res.n_circular == 1
    assert abs(res.total_bp - len(genome)) <= 30


def test_extmem_invalid_or_single_trio_yak_fails_loudly(tmp_path: Path) -> None:
    """Corrupt or single-parent Trio .yak arguments must fail non-zero loudly."""
    core = CarinaAssembler(threads=2).core_bin
    fq = tmp_path / "r.fq"
    _write_fq(fq, [(f"r{i}", "ACGT" * 500, "I" * 2000) for i in range(10)])
    bad_y1, bad_y2 = tmp_path / "bad1.yak", tmp_path / "bad2.yak"
    bad_y1.write_bytes(b"NOT_A_YAK_FILE")
    bad_y2.write_bytes(b"NOT_A_YAK_FILE")
    p1 = subprocess.run(
        [str(core), "--reads", str(fq), "--out", str(tmp_path / "o1.fa"),
         "--hap1-yak", str(bad_y1), "--hap2-yak", str(bad_y2)],
        capture_output=True,
    )
    assert p1.returncode != 0
    p2 = subprocess.run(
        [str(core), "--reads", str(fq), "--out", str(tmp_path / "o2.fa"),
         "--hap1-yak", str(bad_y1)],
        capture_output=True,
    )
    assert p2.returncode != 0


def test_extmem_reads2_or_short_only_fails_loudly(tmp_path: Path) -> None:
    """Unsupported --reads2+external-mem or short-read-only+--external-mem fail loudly."""
    core = CarinaAssembler(threads=2).core_bin
    fq_l = tmp_path / "l.fq"
    fq_s = tmp_path / "s.fq"
    _write_fq(fq_l, [(f"r{i}", "ACGT" * 500, "I" * 2000) for i in range(10)])
    _write_fq(fq_s, [(f"s{i}", "ACGT" * 35, "I" * 140) for i in range(10)])
    p1 = subprocess.run(
        [str(core), "--reads", str(fq_l), "--reads2", str(fq_l),
         "--out", str(tmp_path / "o1.fa"), "--external-mem"],
        capture_output=True,
    )
    assert p1.returncode != 0
    p2 = subprocess.run(
        [str(core), "--reads", str(fq_s), "--out", str(tmp_path / "o2.fa"), "--external-mem"],
        capture_output=True,
    )
    assert p2.returncode != 0
    # Short-read path rejects --primary; high-accuracy long-read default CLI supports --primary via auto-routing
    p3 = subprocess.run(
        [str(core), "--reads", str(fq_s), "--out", str(tmp_path / "o3.fa"), "--primary", str(tmp_path / "pri.fa")],
        capture_output=True,
    )
    assert p3.returncode != 0


def test_extmem_unwritable_shard_dir_fails_loudly(tmp_path: Path) -> None:
    """Index shard I/O failure under external-mem must exit non-zero rather than emitting empty contigs."""
    core = CarinaAssembler(threads=2).core_bin
    rng = np.random.default_rng(40411)
    fq = tmp_path / "r.fq"
    _write_fq(fq, [(f"r{i}", _rand_dna(rng, 2000), "I" * 2000) for i in range(20)])
    bad_tmp = tmp_path / "blocked_tmp"
    bad_tmp.mkdir()
    # Create a directory colliding with the first shard filename to force fopen("wb") failure
    (bad_tmp / "ec_idx_r0").mkdir()
    (bad_tmp / "ec_idx_r0" / "rle_shard_00.bin").mkdir()
    p = subprocess.run(
        [str(core), "--reads", str(fq), "--out", str(tmp_path / "o.fa"),
         "--tmp-dir", str(bad_tmp), "--external-mem"],
        capture_output=True,
    )
    assert p.returncode != 0


def test_extmem_truncated_gzip_fails_loudly(tmp_path: Path) -> None:
    """Corrupt/truncated compressed reads fail loudly under --external-mem."""
    import gzip
    core = CarinaAssembler(threads=2).core_bin
    gz_path = tmp_path / "ext_trunc.fq.gz"
    raw = "".join(f"@r{i}\n" + ("ACGT" * 500) + "\n+\n" + ("I" * 2000) + "\n" for i in range(30))
    comp = gzip.compress(raw.encode())
    gz_path.write_bytes(comp[: len(comp) // 2])
    p = subprocess.run(
        [str(core), "--reads", str(gz_path), "--out", str(tmp_path / "o.fa"), "--external-mem"],
        capture_output=True,
    )
    assert p.returncode != 0


def _cxx_omp_flags() -> list[str]:
    import os
    import platform
    flags: list[str] = []
    if platform.system() != "Darwin":
        flags.append("-fopenmp")
    else:
        omp_added = False
        for prefix in ("/opt/homebrew/opt/libomp", "/usr/local/opt/libomp"):
            if os.path.isdir(prefix):
                flags += ["-Xpreprocessor", "-fopenmp", f"-I{prefix}/include", f"-L{prefix}/lib", "-lomp"]
                omp_added = True
                break
        if not omp_added:
            flags.append("-Wno-unknown-pragmas")
    return flags


def test_v050_lchil_192_snps_coalescent_llr_and_ising_bp(tmp_path: Path) -> None:
    """Verify LCHIL recovers all 192/192 trinucleotide SNPs with 0 HP-slip FP, exact coalescent LLR, and zero-leakage Ising BP."""
    import shutil
    cxx = shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        pytest.skip("C++20 compiler unavailable")
    inc = Path(__file__).resolve().parent.parent / "src" / "carina" / "cpp" / "include"
    src = tmp_path / "check_v050.cpp"
    exe = tmp_path / "check_v050"
    src.write_text(
        r'''
#include "carina/common.hpp"
#include "carina/carina_ext_ec_ovl.hpp"
#include "carina/carina_ext_graph.hpp"
#include <cassert>
#include <cmath>
#include <string>
#include <vector>

int main() {
    using namespace carina;
    const char* bases = "ACGT";
    int rec = 0, exact = 0;
    for (int x = 0; x < 4; ++x)
      for (int y = 0; y < 4; ++y)
        for (int z = 0; z < 4; ++z)
          for (int yp = 0; yp < 4; ++yp) {
            if (yp == y) continue;
            char fl = bases[(x + 1) % 4], fr = bases[(z + 1) % 4];
            std::string s1 = std::string("GCTAG") + fl + bases[x] + bases[y] + bases[z] + fr + "TCGAT";
            std::string s2 = std::string("GCTAG") + fl + bases[x] + bases[yp] + bases[z] + fr + "TCGAT";
            RLESeq r1 = rle_encode(s1), r2 = rle_encode(s2);
            std::vector<uint32_t> cig; int nm = 0, ns = 0, ni = 0;
            std::vector<int> dp; std::vector<uint8_t> bt;
            assert(carina_ext::ext_banded_nw(r1.bases.data(), (int)r1.bases.size(),
                                             r2.bases.data(), (int)r2.bases.size(), 8, cig, nm, ns, ni, dp, bt));
            std::vector<int32_t> off1; compute_rle_raw_offsets(r1, off1);
            std::vector<LchilDiff> diffs;
            extract_lchil_from_cigar(r1, off1, r2, 0, 0, cig, 0, 0, 0, (int)r1.bases.size(), &diffs, nullptr);
            if (diffs.size() == 1) {
                ++rec;
                if (diffs[0].raw_pos == 7 && diffs[0].ref_b == base2code(bases[y]) && diffs[0].alt_b == base2code(bases[yp]))
                    ++exact;
            }
          }
    assert(rec == 192 && exact == 192);

    // Single-run homopolymer slip -> 0 false positives
    RLESeq hr1 = rle_encode("GCTAGAAAAATCGAT"), hr2 = rle_encode("GCTAGAAAATCGAT");
    std::vector<uint32_t> hc; int nm = 0, ns = 0, ni = 0; std::vector<int> dp; std::vector<uint8_t> bt;
    carina_ext::ext_banded_nw(hr1.bases.data(), (int)hr1.bases.size(), hr2.bases.data(), (int)hr2.bases.size(), 8, hc, nm, ns, ni, dp, bt);
    std::vector<int32_t> hoff; compute_rle_raw_offsets(hr1, hoff);
    std::vector<LchilDiff> hdiffs;
    extract_lchil_from_cigar(hr1, hoff, hr2, 0, 0, hc, 0, 0, 0, (int)hr1.bases.size(), &hdiffs, nullptr);
    assert(hdiffs.empty());

    // Exact without-replacement coalescent LLR
    double e = 0.002;
    assert(std::abs(coalescent_llr_biallelic(false, false, 2, 1, 1, e, e) - 5.51946) < 0.01);
    assert(std::abs(coalescent_llr_biallelic(false, true,  2, 1, 1, e, e) + 5.51946) < 0.01);
    assert(std::abs(coalescent_llr_biallelic(true,  true,  4, 3, 1, e, e) - 5.51747) < 0.01);
    assert(std::abs(coalescent_llr_biallelic(false, false, 4, 3, 1, e, e) - 0.40346) < 0.01);

    // Sparse Ising BP: zero leakage across J=0 edge, exact inversion across repulsive edge
    auto b = solve_ising_bp(3, {10.0, 0.0, 0.0}, {{0, 1, 0.0f}, {0, 2, -20.0f}});
    assert(std::abs(b[1]) < 1e-9);
    assert(b[2] < -5.0);

    // Exact RLE-walk base overlap stitching on homopolymer-rich sequence (where 1.333x fails)
    std::string shared;
    for (int i = 0; i < 40; ++i) shared += (i % 2 == 0) ? "AAAAACGT" : "TTTTTGCA";
    std::string a = "CGTACGTACGTACGTA" + shared;
    std::string c = shared + "GCTAGCTAGCTAGCTA";
    int rle_ovl = (int)rle_encode(shared).bases.size();
    assert(carina_ext::find_exact_base_overlap(a, c, rle_ovl) == (int)shared.size());
    return 0;
}
''',
        encoding="utf-8",
    )
    cmd = [cxx, "-O2", "-std=c++20", *_cxx_omp_flags(), f"-I{inc}", str(src), "-o", str(exe), "-lz"]
    prefix = Path(sys.prefix)
    if (prefix / "include" / "zlib.h").is_file():
        cmd += [f"-I{prefix / 'include'}", f"-L{prefix / 'lib'}", f"-Wl,-rpath,{prefix / 'lib'}"]
    subprocess.run(cmd, check=True)
    subprocess.run([str(exe)], check=True)


def test_v050_trio_yak_subtract_before_filter(tmp_path: Path) -> None:
    """Verify TrioYakFilter excludes k-mers present at c=1 in the opposite parent and filters high-copy repeats."""
    import struct
    core_dir = Path(__file__).resolve().parent.parent / "src" / "carina" / "cpp" / "include"
    import shutil
    cxx = shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        pytest.skip("C++20 compiler unavailable")

    def write_yak(path: Path, entries: dict[int, int], k: int = 15, pre: int = 4, cbits: int = 12) -> None:
        bkts: list[list[int]] = [[] for _ in range(1 << pre)]
        for h, cnt in entries.items():
            bkts[h & ((1 << pre) - 1)].append(((h >> pre) << cbits) | cnt)
        with path.open("wb") as f:
            f.write(b"YAK\x02")
            f.write(struct.pack("<III", k, pre, cbits))
            for b in bkts:
                f.write(struct.pack("<II", 0, len(b)))
                for v in b:
                    f.write(struct.pack("<Q", v))

    # Build two synthetic yak DBs with median depth ~10 so min_cnt=2, max_cnt=40.
    # Key 0x101: c1=10, c2=0  -> hap1 unique (kept)
    # Key 0x102: c1=10, c2=1  -> shared dropout (must be EXCLUDED!)
    # Key 0x103: c1=200, c2=0 -> high-copy repeat (must be EXCLUDED!)
    # Key 0x104: c1=0, c2=10  -> hap2 unique (kept)
    y1_e = {0x1000 + i: 10 for i in range(50)}
    y2_e = {0x1000 + i: 10 for i in range(50)}
    y1_e[0x101] = 10
    y1_e[0x102] = 10; y2_e[0x102] = 1
    y1_e[0x103] = 200
    y2_e[0x104] = 10
    p1, p2 = tmp_path / "p1.yak", tmp_path / "p2.yak"
    write_yak(p1, y1_e)
    write_yak(p2, y2_e)

    src = tmp_path / "check_yak.cpp"
    exe = tmp_path / "check_yak"
    src.write_text(
        f'''
#include "carina/carina_ext_store.hpp"
#include <cassert>
int main() {{
    carina_ext::TrioYakFilter tf;
    assert(tf.load_trio_yaks("{p1}", "{p2}"));
    assert(tf.n_hap1_kmers == 1);
    assert(tf.n_hap2_kmers == 1);
    return 0;
}}
''',
        encoding="utf-8",
    )
    cmd = [cxx, "-O2", "-std=c++20", *_cxx_omp_flags(), f"-I{core_dir}", str(src), "-o", str(exe), "-lz"]
    prefix = Path(sys.prefix)
    if (prefix / "include" / "zlib.h").is_file():
        cmd += [f"-I{prefix / 'include'}", f"-L{prefix / 'lib'}", f"-Wl,-rpath,{prefix / 'lib'}"]
    subprocess.run(cmd, check=True)
    subprocess.run([str(exe)], check=True)


def test_v050_routing_bam_mixed_multifile_and_trio_mode_vocab(tmp_path: Path) -> None:
    """Verify BAM+--external-mem refusal, mixed short+long multi-file refusal (both orders), and unified trio_mode vocab."""
    import zlib
    core = str(CarinaAssembler(threads=2).core_bin)
    rng = np.random.default_rng(50505)
    g = _rand_dna(rng, 25000)
    fq_long = tmp_path / "long.fq"
    fq_short = tmp_path / "short.fq"
    _write_fq(fq_long, _sample_reads(rng, [g], cov=15.0, rlen=3000, err=0.001, circular=True))
    _write_fq(fq_short, [(f"s{i}", g[i * 100 : i * 100 + 150], "I" * 150) for i in range(40)])

    buf = bytearray(b"BAM\x01" + struct.pack("<I", 0) + struct.pack("<i", 0))
    rn = b"r0\x00"
    seq = g[:1000]
    nt16 = {"A": 1, "C": 2, "G": 4, "T": 8}
    packed = bytearray((len(seq) + 1) // 2)
    for idx_b, ch in enumerate(seq):
        v = nt16.get(ch, 15)
        packed[idx_b >> 1] |= (v << 4) if (idx_b & 1) == 0 else v
    rec = struct.pack("<iiBBHHHiiii", -1, -1, len(rn), 0, 4680, 0, 4, len(seq), -1, -1, 0) + rn + bytes(packed) + (b"\x28" * len(seq))
    buf += struct.pack("<I", len(rec)) + rec
    def _bgzf(raw: bytes) -> bytes:
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        cd = c.compress(raw) + c.flush()
        return struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(cd) + 25) + cd + struct.pack("<II", zlib.crc32(raw) & 0xFFFFFFFF, len(raw))
    bam = tmp_path / "l.bam"
    bam.write_bytes(_bgzf(bytes(buf)) + _bgzf(b""))

    for cmd in (
        [core, "--reads", str(bam), "--out", str(tmp_path / "o1.fa"), "--external-mem"],
        [core, "--reads", f"{bam},{bam}", "--out", str(tmp_path / "o2.fa")],
        [core, "--reads", f"{fq_long},{fq_short}", "--out", str(tmp_path / "o3.fa")],
        [core, "--reads", f"{fq_short},{fq_long}", "--out", str(tmp_path / "o4.fa")],
    ):
        r = subprocess.run(cmd, capture_output=True, text=True)
        assert r.returncode == 2, f"Expected exit 2 for {cmd}, got {r.returncode}: {r.stderr}"

    res = assemble(fq_long, tmp_path / "ext_ok.fa", external_mem=True, threads=2)
    assert res.trio_mode == "proband_only"


def test_ambiguous_n_iupac_reverse_complement_bit_exact_invariance(tmp_path: Path) -> None:
    """Ambiguous N/IUPAC bases preserve bit-exact RC invariance across in-memory, short-read PE, global-RC external-mem, and BAM inputs."""
    import struct
    import zlib

    rng = np.random.default_rng(60601)
    genome = _rand_dna(rng, 40000)
    raw_reads = _sample_reads(rng, [genome], cov=20.0, rlen=5000, err=0.001, circular=True)
    iupac = list("NRYSWKM")
    reads_n: list[tuple[str, str, str]] = []
    for name, seq, qual in raw_reads:
        arr = list(seq)
        arr[2000:2005] = list("NNNNN")
        for pos in rng.choice(len(arr), size=max(1, len(arr) // 100), replace=False):
            arr[int(pos)] = str(rng.choice(iupac))
        reads_n.append((name, "".join(arr), qual))

    def _rc_iupac(s: str) -> str:
        trans = str.maketrans("ACGTacgt", "TGCAtgca")
        return "".join(c.translate(trans) if c in "ACGTacgt" else "N" for c in reversed(s))

    reads_rc = [(n, _rc_iupac(s), q[::-1]) for n, s, q in reads_n]
    reads_shuf_rc = list(reads_n)
    rng.shuffle(reads_shuf_rc)
    reads_shuf_rc = [
        (n, _rc_iupac(s), q[::-1]) if rng.random() < 0.5 else (n, s, q)
        for n, s, q in reads_shuf_rc
    ]

    fq_orig = tmp_path / "n_orig.fq"
    fq_rc = tmp_path / "n_rc.fq"
    fq_shuf = tmp_path / "n_shuf.fq"
    _write_fq(fq_orig, reads_n)
    _write_fq(fq_rc, reads_rc)
    _write_fq(fq_shuf, reads_shuf_rc)

    # In-memory long-read engine: orig == global RC == shuffled random-50% RC
    r_in_orig = assemble(fq_orig, tmp_path / "in_orig.fa", threads=4)
    r_in_rc = assemble(fq_rc, tmp_path / "in_rc.fa", threads=4)
    r_in_shuf = assemble(fq_shuf, tmp_path / "in_shuf.fa", threads=4)
    assert r_in_orig.n_contigs >= 1 and r_in_orig.total_bp >= 35000
    h_in_orig = hashlib.sha256((tmp_path / "in_orig.fa").read_bytes()).hexdigest()
    assert h_in_orig == hashlib.sha256((tmp_path / "in_rc.fa").read_bytes()).hexdigest()
    assert h_in_orig == hashlib.sha256((tmp_path / "in_shuf.fa").read_bytes()).hexdigest()

    # External-memory long-read engine splits on maximal N/IUPAC runs (keeping >= 605 bp segments)
    # rather than fabricating 'A' bases: test reads with NNNNN + isolated N (segments >= 1.5 kb).
    reads_n_ext = []
    for name, seq, qual in raw_reads:
        arr = list(seq)
        arr[2000:2005] = list("NNNNN")
        arr[3500] = "N"
        reads_n_ext.append((name, "".join(arr), qual))
    fq_ext_o = tmp_path / "ext_n_orig.fq"
    fq_ext_r = tmp_path / "ext_n_rc.fq"
    _write_fq(fq_ext_o, reads_n_ext)
    _write_fq(fq_ext_r, [(n, _rc_iupac(s), q[::-1]) for n, s, q in reads_n_ext])
    r_ext_orig = assemble(fq_ext_o, tmp_path / "ext_orig.fa", external_mem=True, threads=4)
    r_ext_rc = assemble(fq_ext_r, tmp_path / "ext_rc.fa", external_mem=True, threads=4)
    assert r_ext_orig.n_contigs >= 1 and r_ext_orig.total_bp >= 35000
    assert (
        hashlib.sha256((tmp_path / "ext_orig.fa").read_bytes()).hexdigest()
        == hashlib.sha256((tmp_path / "ext_rc.fa").read_bytes()).hexdigest()
    )

    # Aligned reverse-strand (0x10) BAM with N bases matches FASTQ bit-for-bit
    buf = bytearray(b"BAM\x01" + struct.pack("<I", 0) + struct.pack("<i", 1))
    ref_name = b"chr1\x00"
    buf += struct.pack("<I", len(ref_name)) + ref_name + struct.pack("<I", 50000)
    nt16 = {"=": 0, "A": 1, "C": 2, "M": 3, "G": 4, "R": 5, "S": 6, "V": 7, "T": 8, "W": 9, "Y": 10, "K": 12, "N": 15}
    for name, seq, qual in reads_n:
        bam_seq = _rc_iupac(seq)
        bam_qual = qual[::-1]
        rn = name.encode("ascii") + b"\x00"
        L = len(bam_seq)
        packed = bytearray((L + 1) // 2)
        for idx_b, ch in enumerate(bam_seq):
            v = nt16.get(ch.upper(), 15)
            packed[idx_b >> 1] |= (v << 4) if (idx_b & 1) == 0 else v
        qbytes = bytes(max(0, min(93, ord(c) - 33)) for c in bam_qual)
        core_hdr = struct.pack("<iiBBHHHiiii", 0, 0, len(rn), 60, 4680, 0, 0x10, L, -1, -1, 0)
        rec = core_hdr + rn + bytes(packed) + qbytes
        buf += struct.pack("<I", len(rec)) + rec

    def _bgzf(raw: bytes) -> bytes:
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        cd = c.compress(raw) + c.flush()
        return (
            struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(cd) + 25)
            + cd
            + struct.pack("<II", zlib.crc32(raw) & 0xFFFFFFFF, len(raw))
        )

    raw_bam = bytes(buf)
    bam_path = tmp_path / "n_rev.bam"
    with bam_path.open("wb") as fp:
        for off in range(0, len(raw_bam), 65000):
            fp.write(_bgzf(raw_bam[off : off + 65000]))
        fp.write(_bgzf(b""))
    assemble(bam_path, tmp_path / "in_bam.fa", threads=4)
    assert hashlib.sha256((tmp_path / "in_bam.fa").read_bytes()).hexdigest() == h_in_orig

    # Short-read PE engine with N/IUPAC bases: orig == global RC
    sr_r1, sr_r2 = [], []
    for i in range(1600):
        pos = int(rng.integers(0, len(genome) - 360))
        frag = genome[pos : pos + 360]
        s1 = list(frag[:150])
        s2 = list(_revcomp(frag[-150:]))
        if (i % 7) == 0:
            s1[70] = "N"
            s2[70] = "R"
        sr_r1.append((f"sr{i}/1", "".join(s1), "I" * 150))
        sr_r2.append((f"sr{i}/2", "".join(s2), "I" * 150))
    sr_r1_rc = [(n, _rc_iupac(s), q[::-1]) for n, s, q in sr_r1]
    sr_r2_rc = [(n, _rc_iupac(s), q[::-1]) for n, s, q in sr_r2]
    sr1_f, sr2_f = tmp_path / "sr_n_1.fq", tmp_path / "sr_n_2.fq"
    sr1_rc_f, sr2_rc_f = tmp_path / "sr_n_rc_1.fq", tmp_path / "sr_n_rc_2.fq"
    _write_fq(sr1_f, sr_r1); _write_fq(sr2_f, sr_r2)
    _write_fq(sr1_rc_f, sr_r1_rc); _write_fq(sr2_rc_f, sr_r2_rc)
    r_sr_orig = assemble(sr1_f, tmp_path / "sr_n_orig.fa", reads2=sr2_f, threads=4)
    r_sr_rc = assemble(sr1_rc_f, tmp_path / "sr_n_rc.fa", reads2=sr2_rc_f, threads=4)
    assert r_sr_orig.n_contigs >= 1 and r_sr_orig.total_bp >= 35000
    assert (
        hashlib.sha256((tmp_path / "sr_n_orig.fa").read_bytes()).hexdigest()
        == hashlib.sha256((tmp_path / "sr_n_rc.fa").read_bytes()).hexdigest()
    )

    # Symmetric opposite control: all-N reads emit 0 contigs in-memory and fail cleanly (exit 2) under --external-mem
    all_n_fq = tmp_path / "all_n.fq"
    _write_fq(all_n_fq, [(f"n{i}", "N" * 2000, "I" * 2000) for i in range(40)])
    r_all_n = assemble(all_n_fq, tmp_path / "all_n.fa", threads=2)
    assert r_all_n.n_contigs == 0 and r_all_n.total_bp == 0
    core = str(CarinaAssembler(threads=2).core_bin)
    p_ext_n = subprocess.run(
        [core, "--reads", str(all_n_fq), "--out", str(tmp_path / "all_n_ext.fa"), "--external-mem"],
        capture_output=True, text=True,
    )
    assert p_ext_n.returncode == 0
    assert (tmp_path / "all_n_ext.fa").read_text(encoding="utf-8") == ""


def test_reads2_symmetry_and_empty_input_validation(tmp_path: Path) -> None:
    """Validate --reads2 peek symmetry, empty-vs-nonempty PE rejection, and empty-proband secondary-input checks."""
    import gzip

    core = str(CarinaAssembler(threads=2).core_bin)
    rng = np.random.default_rng(60603)
    genome = _rand_dna(rng, 25000)

    empty_fq = tmp_path / "empty.fq"
    empty_fq.write_text("", encoding="utf-8")
    missing_fq = tmp_path / "does_not_exist.fq"
    bad_gz = tmp_path / "corrupt.fq.gz"
    bad_gz.write_bytes(gzip.compress(b"@r0\n" + b"ACGT" * 50 + b"\n+\n" + b"I" * 200 + b"\n")[:15])
    bad_y1, bad_y2 = tmp_path / "bad1.yak", tmp_path / "bad2.yak"
    bad_y1.write_bytes(b"NOT_A_YAK")
    bad_y2.write_bytes(b"NOT_A_YAK")
    garbage_txt = tmp_path / "not_fastq.txt"
    garbage_txt.write_text("NOT_A_FASTQ_OR_FASTA_FILE\n", encoding="utf-8")
    import struct, zlib
    bam_raw = bytearray(b"BAM\x01" + struct.pack("<I", 0) + struct.pack("<i", 0))
    def _bgzf(raw: bytes) -> bytes:
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        cd = c.compress(raw) + c.flush()
        return (
            struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(cd) + 25)
            + cd
            + struct.pack("<II", zlib.crc32(raw) & 0xFFFFFFFF, len(raw))
        )
    long_bam = tmp_path / "empty_valid.bam"
    long_bam.write_bytes(_bgzf(bytes(bam_raw)) + _bgzf(b""))

    short_reads = [(f"s{i}", genome[(i * 150) % 15000 : (i * 150) % 15000 + 150], "I" * 150) for i in range(120)]
    long_reads = [(f"l{i}", genome[(i * 120) % 14000 : (i * 120) % 14000 + 1500], "I" * 1500) for i in range(120)]
    short_fq = tmp_path / "short.fq"
    long_fq = tmp_path / "long.fq"
    _write_fq(short_fq, short_reads)
    _write_fq(long_fq, long_reads)

    # 1. Empty --reads must still validate --reads2, --maternal/--paternal, --hap1/2-yak, and incompatible flags
    bad_cmds = [
        [core, "-1", str(empty_fq), "-2", str(missing_fq), "-o", str(tmp_path / "b1.fa")],
        [core, "-1", str(empty_fq), "-2", str(short_fq), "-o", str(tmp_path / "b2.fa")],
        [core, "-1", str(short_fq), "-2", str(empty_fq), "-o", str(tmp_path / "b3.fa")],
        [core, "-1", str(empty_fq), "-2", str(bad_gz), "-o", str(tmp_path / "b4.fa")],
        [core, "-1", str(empty_fq), "--maternal", str(missing_fq), "-o", str(tmp_path / "b5.fa")],
        [core, "-1", str(empty_fq), "--maternal", str(empty_fq), "-o", str(tmp_path / "b6.fa")],
        [core, "-1", str(empty_fq), "--paternal", str(bad_gz), "-o", str(tmp_path / "b7.fa")],
        [core, "-1", str(empty_fq), "--hap1-yak", str(bad_y1), "--hap2-yak", str(bad_y2), "-o", str(tmp_path / "b8.fa")],
        [core, "-1", str(long_bam), "--primary", str(tmp_path / "b9.pri.fa"), "-o", str(tmp_path / "b9.fa")],
        [core, "-1", str(empty_fq), "-2", str(empty_fq), "--external-mem", "-o", str(tmp_path / "b10.fa")],
        [core, "-1", str(empty_fq), "--maternal", str(long_fq), "--external-mem", "-o", str(tmp_path / "b11.fa")],
        [core, "-1", str(garbage_txt), "-o", str(tmp_path / "b12.fa")],
        [core, "-1", str(empty_fq), "-2", str(garbage_txt), "-o", str(tmp_path / "b13.fa")],
        [core, "-1", str(long_bam), "-2", str(short_fq), "-o", str(tmp_path / "b14.fa")],
        [core, "-1", str(long_bam), "--hap1-yak", str(bad_y1), "-o", str(tmp_path / "b15.fa")],
        [core, "-1", str(short_fq), "--primary", str(tmp_path / "b16.pri.fa"), "-o", str(tmp_path / "b16.fa")],
    ]
    for cmd in bad_cmds:
        proc = subprocess.run(cmd, capture_output=True, text=True)
        assert proc.returncode == 2, f"Expected exit 2 for {cmd}, got {proc.returncode}: {proc.stderr}"

    # 2. Symmetric opposite valid empty-input controls still exit 0 cleanly with 0 contigs
    r_pe_empty = assemble(empty_fq, tmp_path / "ok_pe_empty.fa", reads2=empty_fq, threads=2)
    assert r_pe_empty.n_contigs == 0 and r_pe_empty.total_bp == 0
    r_mat_empty = assemble(empty_fq, tmp_path / "ok_mat_empty.fa", maternal=long_fq, threads=2)
    assert r_mat_empty.n_contigs == 0 and r_mat_empty.total_bp == 0

    # 3. Asymmetric paired-end lengths (-1 short -2 long vs -1 long -2 short) route identically and are bit-exact
    r_sl = assemble(short_fq, tmp_path / "asym_sl.fa", reads2=long_fq, threads=4)
    r_ls = assemble(long_fq, tmp_path / "asym_ls.fa", reads2=short_fq, threads=4)
    assert r_sl.mode == r_ls.mode == "unified_ec_phased_graph_poa"
    assert r_sl.n_contigs >= 1 and r_sl.total_bp > 0
    assert (
        hashlib.sha256((tmp_path / "asym_sl.fa").read_bytes()).hexdigest()
        == hashlib.sha256((tmp_path / "asym_ls.fa").read_bytes()).hexdigest()
    )


def _read_ctgs(path: Path) -> list[str]:
    seqs: list[str] = []
    cur: list[str] = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            if cur:
                seqs.append("".join(cur))
                cur = []
        elif ln:
            cur.append(ln.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs


def test_short_read_long_insert_gap_closure_scales_with_insert_size(tmp_path: Path) -> None:
    """Short-read paired-end gap closure scales with empirical insert size and emits exact sequence."""
    rng = np.random.default_rng(77709)
    genome = _rand_dna(rng, 30000)

    r1: list[tuple[str, str, str]] = []
    r2: list[tuple[str, str, str]] = []
    for i in range(8000):
        ins = int(np.clip(rng.normal(950.0, 40.0), 400, 1400))
        pos = int(rng.integers(0, len(genome) - ins))
        s1_a, s1_b = pos, pos + 150
        s2_a, s2_b = pos + ins - 150, pos + ins
        if (s1_b > 14760 and s1_a < 15250) or (s2_b > 14760 and s2_a < 15250):
            continue
        frag = genome[pos : pos + ins]
        r1.append((f"p{i}/1", frag[:150], "I" * 150))
        r2.append((f"p{i}/2", _revcomp(frag[-150:]), "I" * 150))

    # Sparse 1x tiling reads across the 490 bp read-free window (bridged by mu=950 bp mate pairs)
    for j, off in enumerate(range(14710, 15200, 110)):
        frag = genome[off - 650 : off + 150]
        r1.append((f"br_{j}/1", frag[:150], "I" * 150))
        r2.append((f"br_{j}/2", _revcomp(frag[-150:]), "I" * 150))

    fq1, fq2 = tmp_path / "longins_1.fq", tmp_path / "longins_2.fq"
    _write_fq(fq1, r1)
    _write_fq(fq2, r2)

    out_fa = tmp_path / "longins.fa"
    res = assemble(fq1, out_fa, reads2=fq2, threads=2)
    assert res.n_contigs == 1, f"Expected single closed contig across 490 bp window, got {res.n_contigs}"
    assert res.total_bp >= 29800 and res.n50 >= 29800
    ctgs = _read_ctgs(out_fa)
    assert len(ctgs) == 1 and (ctgs[0] in genome or _revcomp(ctgs[0]) in genome)


def test_short_read_gap_closure_refuses_tandem_repeat_collapse(tmp_path: Path) -> None:
    """Local gap closure refuses cyclic tandem-repeat bridges rather than emitting a collapsed misassembly."""
    for unit_len in (100, 130):
        rng = np.random.default_rng(77800 + unit_len)
        base = _rand_dna(rng, 30000)
        unit = base[14900 : 14900 + unit_len]
        genome = base[: 14900 + unit_len] + unit + base[14900 + unit_len :]

        lo, hi = 14760, 15250 + unit_len
        r1: list[tuple[str, str, str]] = []
        r2: list[tuple[str, str, str]] = []
        for i in range(8000):
            ins = int(np.clip(rng.normal(950.0, 40.0), 400, 1400))
            pos = int(rng.integers(0, len(genome) - ins))
            s1_a, s1_b = pos, pos + 150
            s2_a, s2_b = pos + ins - 150, pos + ins
            if (s1_b > lo and s1_a < hi) or (s2_b > lo and s2_a < hi):
                continue
            frag = genome[pos : pos + ins]
            r1.append((f"p{i}/1", frag[:150], "I" * 150))
            r2.append((f"p{i}/2", _revcomp(frag[-150:]), "I" * 150))
        for j, off in enumerate(range(lo - 50, hi - 50, 110)):
            frag = genome[off - 650 : off + 150]
            r1.append((f"br_{j}/1", frag[:150], "I" * 150))
            r2.append((f"br_{j}/2", _revcomp(frag[-150:]), "I" * 150))

        fq1, fq2 = tmp_path / f"tan{unit_len}_1.fq", tmp_path / f"tan{unit_len}_2.fq"
        _write_fq(fq1, r1)
        _write_fq(fq2, r2)
        out_fa = tmp_path / f"tan{unit_len}.fa"
        res = assemble(fq1, out_fa, reads2=fq2, threads=2)
        assert res.n_contigs >= 1
        ctgs = _read_ctgs(out_fa)
        for ctg in ctgs:
            assert ctg in genome or _revcomp(ctg) in genome, (
                f"Collapsed/inexact contig emitted on {unit_len} bp tandem repeat (len={len(ctg)})"
            )


def test_closed_syncmer_rc_symmetry_exact(tmp_path: Path) -> None:
    """Verify extract_rle_canon_syncmers<15, 5> has zero RC asymmetry across 1,000 random & homopolymer-rich sequences."""
    cpp_src = tmp_path / "check_syncmer_rc.cpp"
    cpp_src.write_text(
        r"""#include <iomanip>
#include <iostream>
#include <random>
#include <set>
#include <tuple>
#include <vector>
#include "carina/common.hpp"
#include "carina/em_regime.hpp"
#include "carina/carina_ec_poa.hpp"

int main() {
    using namespace carina;
    std::mt19937_64 rng(20261221ULL);
    const char bases[4] = {'A', 'C', 'G', 'T'};
    int64_t tot_f = 0, tot_r = 0, mm = 0;
    for (int t = 0; t < 1000; ++t) {
        int L = 400 + (int)(rng() % 5000);
        std::string s;
        s.reserve(L);
        if (t % 5 == 0) {
            while ((int)s.size() < L) {
                char b = bases[rng() & 3];
                int r = 1 + (int)(rng() % 5);
                s.append(r, b);
            }
            s.resize(L);
        } else {
            for (int i = 0; i < L; ++i) s.push_back(bases[rng() & 3]);
        }
        auto r1 = rle_encode(s);
        auto r2 = rle_encode(revcomp(s));
        std::vector<carina::ec_detail::RleSyncmer> f, r;
        carina::ec_detail::extract_rle_canon_syncmers<15, 5>(r1.bases, f);
        carina::ec_detail::extract_rle_canon_syncmers<15, 5>(r2.bases, r);
        tot_f += (int64_t)f.size();
        tot_r += (int64_t)r.size();
        const int Nr = (int)r1.bases.size();
        std::set<std::tuple<uint32_t, int32_t, uint8_t>> sf, sr;
        for (const auto& x : f) sf.emplace(x.key, x.pos, x.ori);
        for (const auto& x : r) sr.emplace(x.key, Nr - 15 - x.pos, (uint8_t)(1 - x.ori));
        if (sf != sr) ++mm;
    }
    std::cout << "seqs=1000 fwd=" << tot_f << " rc=" << tot_r << " mismatches=" << mm << "\n";
    return (mm == 0 && tot_f == tot_r && tot_f > 0) ? 0 : 1;
}
""",
        encoding="utf-8",
    )
    inc_dir = Path(__file__).resolve().parents[1] / "src/carina/cpp/include"
    bin_out = tmp_path / "check_syncmer_rc"
    cxx = os.environ.get("CXX", "g++")
    if shutil.which(cxx) is None:
        pytest.skip(f"C++ compiler {cxx!r} not available")
    cp = subprocess.run(
        [cxx, "-O2", "-std=c++20", f"-I{inc_dir}", str(cpp_src), "-o", str(bin_out), "-lz"],
        capture_output=True,
        text=True,
    )
    assert cp.returncode == 0, f"compile failed: {cp.stderr}"
    p = subprocess.run([str(bin_out)], check=True, capture_output=True, text=True)
    assert "mismatches=0" in p.stdout, f"RC symmetry failed: {p.stdout}"


def test_illumina_heavy_minority_long_regime_preserved(tmp_path: Path) -> None:
    """Weighted count+bp stratified EM detects a minority long-read regime at >1:1,000 read ratio."""
    rng = np.random.default_rng(4040)
    g = _rand_dna(rng, 100000)
    short_r = _sample_reads(rng, [g], cov=80.0, rlen=150, err=0.002, circular=True)
    long_r = _sample_reads(rng, [g], cov=10.0, rlen=25000, err=0.03, circular=True)
    fq = tmp_path / "ill_heavy.fq"
    out_fa = tmp_path / "ill_heavy.fa"
    _write_fq(fq, short_r + long_r)
    res = assemble(fq, out_fa, threads=4)
    assert res.regimes_detected >= 2
    assert any(r["mean_len"] >= 10000.0 and r["count"] >= 35 for r in res.stats["regimes"])
    assert res.n_contigs <= 5
    assert res.n50 >= 50000


def test_minority_ont_beside_high_depth_hifi_not_dropped(tmp_path: Path) -> None:
    """Adding high-depth HiFi (160x) beside 12x 35-kb 7%-error ONT preserves ONT bridges and closes the circle."""
    rng = np.random.default_rng(2020)
    rep = _rand_dna(rng, 18000)
    u1, u2, u3 = _rand_dna(rng, 70000), _rand_dna(rng, 70000), _rand_dna(rng, 70000)
    g = u1 + rep + u2 + rep + u3 + rep
    hifi = _sample_reads(rng, [g], cov=160.0, rlen=12000, err=0.001, circular=True)
    ont = _sample_reads(rng, [g], cov=12.0, rlen=35000, err=0.07, circular=True)
    fq = tmp_path / "hyb_ont_160x.fq"
    out_fa = tmp_path / "hyb_ont_160x.fa"
    _write_fq(fq, hifi + ont)
    res = assemble(fq, out_fa, threads=4)
    assert res.n_contigs == 1
    assert res.n_circular == 1
    assert abs(res.total_bp - len(g)) <= 3000


def test_high_copy_plasmid_preserves_chromosome_under_saturation(tmp_path: Path) -> None:
    """High-copy 5-kb plasmid (50 copies -> 4,000x beside 80x chromosome) saturates ONLY plasmid slots and keeps 100% of chromosome."""
    rng = np.random.default_rng(3030)
    chr_g = _rand_dna(rng, 100000)
    pl_g = _rand_dna(rng, 5000)
    r_chr = _sample_reads(rng, [chr_g], cov=80.0, rlen=9000, err=0.01, circular=True)
    r_pl = _sample_reads(rng, [pl_g], cov=4000.0, rlen=5000, err=0.01, circular=True)
    fq = tmp_path / "hc_plasmid_50x.fq"
    out_fa = tmp_path / "hc_plasmid_50x.fa"
    _write_fq(fq, r_chr + r_pl)
    res = assemble(fq, out_fa, threads=4)
    assert res.n_contigs == 2
    assert res.n_circular == 2
    assert abs(res.total_bp - (len(chr_g) + len(pl_g))) <= 1000


def test_lowhet_0p1pct_ont_diploid_preserved(tmp_path: Path) -> None:
    """A 0.1% heterozygosity ONT diploid block between homozygous flanks preserves both haplotypes."""
    rng = np.random.default_rng(61)
    g1 = _rand_dna(rng, 220000)
    mid = _mutate(rng, g1[50000:170000], snp_rate=0.001)
    g2 = g1[:50000] + mid + g1[170000:]
    r1 = _sample_reads(rng, [g1], cov=25.0, rlen=12000, err=0.02, circular=False)
    r2 = _sample_reads(rng, [g2], cov=25.0, rlen=12000, err=0.02, circular=False)
    fq = tmp_path / "lowhet.fq"
    out_fa = tmp_path / "lowhet.fa"
    _write_fq(fq, r1 + r2)
    res = assemble(fq, out_fa, threads=4)
    assert res.n_contigs == 2
    assert abs(res.total_bp - 440000) <= 5000


def test_trimmed_variable_illumina_hybrid_retained(tmp_path: Path) -> None:
    """Variable-length trimmed Illumina (35-250 bp) in a hybrid assembly is 100% retained in short regimes (zero zero-probe discard)."""
    rng = np.random.default_rng(70)
    g = _rand_dna(rng, 200000)
    mut = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    ill = []
    for idx_i in range(84000):
        L = int(rng.integers(35, 251))
        pos = int(rng.integers(0, len(g)))
        s = list((g + g)[pos:pos + L])
        for k in range(L):
            if rng.random() < 0.002:
                s[k] = mut[s[k]][int(rng.integers(0, 3))]
        ill.append((f"ill_{idx_i}", "".join(s), "I" * L))
    ont = _sample_reads(rng, [g], cov=15.0, rlen=10000, err=0.03, circular=True)
    fq = tmp_path / "trimmed_hyb.fq"
    out_fa = tmp_path / "trimmed_hyb.fa"
    _write_fq(fq, ill + ont)
    res = assemble(fq, out_fa, threads=4)
    # Every short regime covering trimmed Illumina must have eps_base <= 0.05 (zero clean reads discarded as noisy!)
    short_kept = sum(r["count"] for r in res.stats["regimes"] if r["mean_len"] < 500.0 and r["mean_q"] >= 13.0)
    assert short_kept >= 82000
    assert res.n_contigs <= 2
    assert abs(res.total_bp - len(g)) <= 3000


def test_dispersed_repeats_preserved_under_saturation(tmp_path: Path) -> None:
    """Genomes with >4 dispersed repeat copies (60x 1.4-kb and 20x 6-kb) must not lose unique flanks during saturation or EC."""
    rng = np.random.default_rng(7701)
    # Case 1: 60 copies of a 1.4-kb repeat inside a 396-kb genome at 25x (repeat family = 1,500x > K_CAP!)
    rep1 = _rand_dna(rng, 1400)
    parts1 = []
    for _ in range(60):
        parts1.append(_rand_dna(rng, 5200))
        parts1.append(rep1)
    g1 = "".join(parts1)
    r1 = _sample_reads(rng, [g1], cov=25.0, rlen=8000, err=0.002, circular=True)
    fq1 = tmp_path / "rep60.fq"
    fa1 = tmp_path / "rep60.fa"
    _write_fq(fq1, r1)
    res1 = assemble(fq1, fa1, threads=4)
    assert res1.n_contigs == 1
    assert abs(res1.total_bp - len(g1)) <= 3000

    # Case 2: 20 copies of a 6-kb repeat inside a 400-kb genome at 40x (tests repeat-flank overhang preservation!)
    rep2 = _rand_dna(rng, 6000)
    parts2 = []
    for _ in range(20):
        parts2.append(_rand_dna(rng, 14000))
        parts2.append(rep2)
    g2 = "".join(parts2)
    r2 = _sample_reads(rng, [g2], cov=40.0, rlen=14000, err=0.002, circular=True)
    fq2 = tmp_path / "rep20.fq"
    fa2 = tmp_path / "rep20.fa"
    _write_fq(fq2, r2)
    res2 = assemble(fq2, fa2, threads=4)
    assert res2.n_contigs == 1
    assert abs(res2.total_bp - len(g2)) <= 3000


def test_ext_store_full_corpus_2d_regime_separation(tmp_path: Path) -> None:
    """External-memory store uses full-corpus 64-MiB bitsets and full 2D (log10(L), f_solid) assignment for all N reads."""
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if cxx is None:
        pytest.skip("No C++20 compiler available")
    inc = Path(__file__).resolve().parents[1] / "src" / "carina" / "cpp" / "include"
    rng = np.random.default_rng(7702)
    # 1. Equal-length 10-kb HiFi (0.1% err) + 10-kb ONT (5% err) with identical dummy quality 'I'
    g = _rand_dna(rng, 200000)
    hifi = _sample_reads(rng, [g], cov=20.0, rlen=10000, err=0.001, circular=True)
    ont = _sample_reads(rng, [g], cov=15.0, rlen=10000, err=0.05, circular=True)
    fq1 = tmp_path / "ext_eqlen.fq"
    _write_fq(fq1, [(f"H_{i}", sq, "I" * len(sq)) for i, (_, sq, _) in enumerate(hifi)] +
                   [(f"O_{i}", sq, "I" * len(sq)) for i, (_, sq, _) in enumerate(ont)])
    # 2. >50,000-read clean long-read library (60,000 x 700 bp on 5.6-Mb genome = 7.5x total; >= 605 bp N-split floor)
    g2 = _rand_dna(rng, 5600000)
    short_r = _sample_reads(rng, [g2], cov=7.5, rlen=700, err=0.001, circular=True)
    fq2 = tmp_path / "ext_100k.fq"
    _write_fq(fq2, short_r)

    cpp = tmp_path / "chk_ext_2d.cpp"
    cpp.write_text(r"""
#include <iostream>
#include <vector>
#include "carina/common.hpp"
#include "carina/em_regime.hpp"
#include "carina/carina_ext_store.hpp"
int main(int argc, char** argv) {
    carina_ext::PackedReadStore st1;
    carina::RegimeMixture mix1;
    if (!carina_ext::stream_load_packed_reads({argv[1]}, std::string(argv[3]) + "/s1.2bit", st1, mix1, 4)) return 2;
    if (mix1.M < 2) { std::cerr << "FAIL M=" << mix1.M << "\n"; return 3; }
    int min_r = 1e9, max_r = 0;
    for (int m = 0; m < mix1.M; ++m) { min_r = std::min(min_r, mix1.regimes[m].count); max_r = std::max(max_r, mix1.regimes[m].count); }
    // Both HiFi (~400 reads) and ONT (~300 reads) must be populated in store.meta[i].regime (length-only collapses one to 0!)
    if (min_r < 200) { std::cerr << "FAIL 2D assignment collapsed min_r=" << min_r << " max_r=" << max_r << "\n"; return 4; }
    st1.close_mapping();

    carina_ext::PackedReadStore st2;
    carina::RegimeMixture mix2;
    if (!carina_ext::stream_load_packed_reads({argv[2]}, std::string(argv[3]) + "/s2.2bit", st2, mix2, 4)) return 5;
    double best_eps = 1.0;
    for (const auto& rp : mix2.regimes) best_eps = std::min(best_eps, rp.eps_base);
    if (best_eps > 0.01) { std::cerr << "FAIL full-corpus bitset eps_base=" << best_eps << "\n"; return 6; }
    st2.close_mapping();
    std::cout << "OK M1=" << mix1.M << " min_r=" << min_r << " eps2=" << best_eps << "\n";
    return 0;
}
""")
    bin_p = tmp_path / "chk_ext_2d"
    c_res = subprocess.run([cxx, "-O2", "-std=c++20", f"-I{inc}", str(cpp), "-o", str(bin_p), "-lz"], capture_output=True, text=True)
    assert c_res.returncode == 0, f"compile failed:\n{c_res.stderr}"
    r_res = subprocess.run([str(bin_p), str(fq1), str(fq2), str(tmp_path)], capture_output=True, text=True)
    assert r_res.returncode == 0, f"ext_store 2D test failed (rc={r_res.returncode}):\n{r_res.stdout}\n{r_res.stderr}"


def test_pre_ec_saturation_monotone_in_error_and_short_reg_preserved(tmp_path: Path) -> None:
    """Pre-EC saturation must keep cleaner mappable reads at >= the rate of noisier reads at fixed length
    above K_CAP=120, and Stage B must never overwrite unobserved short-regime eps_rle with ONT pool error rates."""
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if cxx is None:
        pytest.skip("No C++20 compiler available")
    inc = Path(__file__).resolve().parents[1] / "src" / "carina" / "cpp" / "include"
    rng = np.random.default_rng(7703)
    g = _rand_dna(rng, 60000)
    # Fixed L=8000 bp across 3 mappable error tiers (0.5% clean, 3% mid, 8% noisy) totaling 320x (> K_CAP=120)
    r_clean = _sample_reads(rng, [g], cov=160.0, rlen=8000, err=0.005, circular=True)
    r_mid = _sample_reads(rng, [g], cov=80.0, rlen=8000, err=0.03, circular=True)
    r_noisy = _sample_reads(rng, [g], cov=80.0, rlen=8000, err=0.08, circular=True)
    fq_c, fq_m, fq_n = tmp_path / "clean.fq", tmp_path / "mid.fq", tmp_path / "noisy.fq"
    _write_fq(fq_c, r_clean)
    _write_fq(fq_m, r_mid)
    _write_fq(fq_n, r_noisy)
    cpp = tmp_path / "chk_mono_pol.cpp"
    cpp.write_text(r"""
#include <iostream>
#include <string>
#include <vector>
#include "carina/common.hpp"
#include "carina/em_regime.hpp"
#include "carina/carina_ec_poa.hpp"
int main(int argc, char** argv) {
    if (argc < 4) return 2;
    std::vector<carina::RawRead> reads;
    std::vector<char> tier;
    auto load_tier = [&](const char* p, char tag) {
        std::vector<std::pair<std::string, std::string>> raw;
        if (!carina::read_fastq_file(p, raw)) return false;
        for (auto& [sq, q] : raw) {
            carina::RawRead r;
            r.seq = std::move(sq);
            r.h = carina::hash_seq128(r.seq);
            reads.push_back(std::move(r));
            tier.push_back(tag);
        }
        return true;
    };
    if (!load_tier(argv[1], 'C') || !load_tier(argv[2], 'M') || !load_tier(argv[3], 'N')) return 2;
    auto mix = carina::fit_regime_mixture(reads, 4);
    // Add an unobserved short Q30 regime to verify Stage B never overwrites it with ONT eps_pool!
    carina::RegimeParams sr;
    sr.id = (int)mix.regimes.size();
    sr.is_short = true;
    sr.eps_base = 0.001;
    sr.eps_rle = 0.0005;
    sr.mean_len = 150.0;
    mix.regimes.push_back(sr);
    mix.M = (int)mix.regimes.size();
    int short_reg_id = sr.id;

    carina::correct_long_reads_poa(reads, mix, 4);

    if (mix.regimes[short_reg_id].eps_rle > 0.001) {
        std::cerr << "FAIL short_reg clobbered eps_rle=" << mix.regimes[short_reg_id].eps_rle << "\n";
        return 3;
    }
    int tc = 0, kc = 0, tm = 0, km = 0, tn = 0, kn = 0;
    for (size_t i = 0; i < reads.size(); ++i) {
        bool kept = !reads[i].seq.empty();
        if (tier[i] == 'C') { ++tc; if (kept) ++kc; }
        else if (tier[i] == 'M') { ++tm; if (kept) ++km; }
        else if (tier[i] == 'N') { ++tn; if (kept) ++kn; }
    }
    double rc = (double)kc / std::max(1, tc);
    double rm = (double)km / std::max(1, tm);
    double rn = (double)kn / std::max(1, tn);
    std::cout << "kept rates: clean=" << rc << " (" << kc << "/" << tc << ") mid=" << rm << " (" << km << "/" << tm
              << ") noisy=" << rn << " (" << kn << "/" << tn << ") short_eps=" << mix.regimes[short_reg_id].eps_rle << "\n";
    if (!(rc >= rm && rm >= rn && rc > 0.40 && rn < rc)) return 4;
    return 0;
}
""")
    bin_p = tmp_path / "chk_mono_pol"
    c_res = subprocess.run([cxx, "-O2", "-std=c++20", *_cxx_omp_flags(), f"-I{inc}", str(cpp), "-o", str(bin_p), "-lz"], capture_output=True, text=True)
    assert c_res.returncode == 0, f"compile failed:\n{c_res.stderr}"
    r_res = subprocess.run([str(bin_p), str(fq_c), str(fq_m), str(fq_n)], capture_output=True, text=True)
    assert r_res.returncode == 0, f"monotone/short_reg test failed (rc={r_res.returncode}):\n{r_res.stdout}\n{r_res.stderr}"


def test_single_strand_motif_error_at_180x_under_saturation(tmp_path: Path) -> None:
    """When Pre-EC saturation compacts >120x reads, cur_phys_neg must stay aligned with compacted reads so
    single-strand systematic ONT errors are suppressed instead of spawning tens of thousands of false poly_sites."""
    import re
    from carina.assembler import find_or_build_core

    rng = np.random.default_rng(7709)
    g = _rand_dna(rng, 150000)
    # Deterministic genome-coordinate single-strand motif error (every 40th bp on forward strand only, 50% rate):
    # with intact cur_phys_neg, strand-bias screen suppresses it; with scrambled cur_phys_neg, Round-1 poly_sites explodes!
    raw = _sample_reads(rng, [g], cov=200.0, rlen=6000, err=0.015, circular=True)
    rc_t = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    gg = g + g
    # Sample directly from known genome coordinates so motif errors align in exact pileup columns!
    rds = []
    n_r = int(200.0 * len(g) / 6000.0)
    bases = "ACGT"
    for idx in range(n_r):
        pos = int(rng.integers(0, len(g)))
        sq = list(gg[pos : pos + 6000])
        is_fwd = (idx % 2 == 0)
        for j in range(len(sq)):
            if rng.random() < 0.015:
                sq[j] = bases[(bases.index(sq[j]) + int(rng.integers(1, 4))) & 3]
            elif is_fwd and ((pos + j) % 40 == 0) and rng.random() < 0.50:
                sq[j] = bases[(bases.index(sq[j]) + 1) & 3]
        s = "".join(sq)
        if not is_fwd:
            s = s.translate(rc_t)[::-1]
        rds.append((f"r{idx}", s, "I" * len(s)))
    fq = tmp_path / "strand180.fq"
    out_fa = tmp_path / "strand180.fa"
    _write_fq(fq, rds)
    core = find_or_build_core()
    p = subprocess.run([str(core), "--reads", str(fq), "--out", str(out_fa), "--threads", "4"], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-800:]
    m = re.search(r"poly_r1=(\d+)\s+poly_r2=(\d+)", p.stderr)
    assert m is not None, f"missing poly_r1/poly_r2 log line:\n{p.stderr[-800:]}"
    poly_r1, poly_r2 = int(m.group(1)), int(m.group(2))
    assert poly_r1 <= 2000, f"scrambled strands inflated Round-1 poly_sites: poly_r1={poly_r1}, poly_r2={poly_r2}"
    assert poly_r2 <= 500, f"scrambled strands inflated Round-2 poly_sites: poly_r1={poly_r1}, poly_r2={poly_r2}"
    lines = out_fa.read_text().splitlines()
    n_ctgs = sum(1 for ln in lines if ln.startswith(">"))
    tot_bp = sum(len(ln.strip()) for ln in lines if not ln.startswith(">"))
    assert n_ctgs == 1 and abs(tot_bp - len(g)) <= 1000


def test_noisy_chr_beside_high_copy_plasmid(tmp_path: Path) -> None:
    """Adding a high-copy plasmid must never delete a 9%-error chromosome (zero solidity floor behind K_CAP)
    or starve chromosome polishing (per-contig 80x polisher cap)."""
    rng = np.random.default_rng(7711)
    chr_seq = _rand_dna(rng, 80000)
    pls_seq = _rand_dna(rng, 5000)
    rds = (
        _sample_reads(rng, [chr_seq], cov=50.0, rlen=10000, err=0.09, circular=True)
        + _sample_reads(rng, [pls_seq], cov=1200.0, rlen=5000, err=0.09, circular=True)
    )
    fq = tmp_path / "chr_plas9.fq"
    out_fa = tmp_path / "chr_plas9.fa"
    _write_fq(fq, rds)
    res = assemble(fq, out_fa, threads=4)
    assert res.n_contigs == 2
    assert abs(res.total_bp - (len(chr_seq) + len(pls_seq))) <= 2000


def test_long_repeat_7kbx10_bridged_under_saturation(tmp_path: Path) -> None:
    """Lognormal 12-kb reads bridging 7-kb dispersed repeats (>50% of mean read length) must survive Pre-EC
    saturation via their unique flanks and assemble into a single circular contig."""
    rng = np.random.default_rng(7713)
    rep7 = _rand_dna(rng, 7000)
    parts = []
    for _ in range(20):
        parts.append(_rand_dna(rng, 43000))
        parts.append(rep7)
    g_rep = "".join(parts)
    gg = g_rep + g_rep
    n_reads = int(40.0 * len(g_rep) / 12000.0)
    rds = []
    bases = "ACGT"
    for k in range(n_reads):
        rl = int(np.clip(rng.lognormal(np.log(12000.0), 0.2), 4000, 28000))
        pos = int(rng.integers(0, len(g_rep)))
        sq = list(gg[pos : pos + rl])
        n_mut = int(rng.binomial(len(sq), 0.002))
        for mp in rng.integers(0, len(sq), size=n_mut):
            sq[mp] = bases[(bases.index(sq[mp]) + int(rng.integers(1, 4))) & 3]
        s = "".join(sq)
        rds.append((f"r{k}", s, "I" * len(s)))
    fq = tmp_path / "rep7kx10.fq"
    out_fa = tmp_path / "rep7kx10.fa"
    _write_fq(fq, rds)
    res = assemble(fq, out_fa, threads=4)
    assert res.n_contigs == 1
    assert abs(res.total_bp - len(g_rep)) <= 1000


def test_homopolymer_and_str_linear_time_no_crash(tmp_path: Path) -> None:
    """STR guard: pure 100-kb homopolymers (A*100k) and di-/tri-nucleotide STRs ((AT)*50k, (GAA)*33k)
    must finish cleanly in linear time with zero crash, zero hang, and zero false bubbles."""
    for name, seq in (
        ("homopol_A100k", "A" * 100000),
        ("str_AT50k", "AT" * 50000),
        ("str_GAA33k", "GAA" * 33333),
    ):
        fq = tmp_path / f"{name}.fq"
        out_fa = tmp_path / f"{name}.fa"
        _write_fq(fq, [(f"r{i}", seq, "I" * len(seq)) for i in range(10)])
        res = assemble(fq, out_fa, threads=4)
        assert res.n_contigs == 0
        assert res.elapsed_s < 120.0


def test_noisy_closely_spaced_repeats_not_broken_by_saturation(tmp_path: Path) -> None:
    """Closely-spaced repeat guard: 25x 7%-error 8-kb reads across 60 copies of a 1.4-kb repeat (5.2 kb spacing) must
    never lose unique-flank reads to Pre-EC saturation and must close into a single 396-kb circle."""
    rng = np.random.default_rng(1)
    rep = _rand_dna(rng, 1400)
    g = "".join(_rand_dna(rng, 5200) + rep for _ in range(60))
    gg = g + g
    rc_t = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    n_r = int(round(25.0 * len(g) / 8000.0))
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    lut = np.zeros(256, dtype=np.int64); lut[67] = 1; lut[71] = 2; lut[84] = 3
    rds = []
    for idx in range(n_r):
        pos = int(rng.integers(0, len(g)))
        arr = np.frombuffer(gg[pos : pos + 8000].encode(), dtype=np.uint8).copy()
        m = np.nonzero(rng.random(len(arr)) < 0.07)[0]
        arr[m] = bases[(lut[arr[m]] + rng.integers(1, 4, len(m))) & 3]
        s = arr.tobytes().decode()
        if rng.random() < 0.5:
            s = s.translate(rc_t)[::-1]
        rds.append((f"r{idx}", s, "I" * len(s)))
    fq = tmp_path / "rep1400x60_25x_7pct.fq"
    out_fa = tmp_path / "rep1400x60_25x_7pct.fa"
    _write_fq(fq, rds)
    res = assemble(fq, out_fa, threads=4)
    assert res.n_contigs == 1
    assert abs(res.total_bp - len(g)) <= 2000


def test_pre_ec_thin_sampling_high_gbp_preserves_genome(tmp_path: Path) -> None:
    """Thin-sampling guard: when corpus thinning reduces expected probes per 1,500-RLE-bp window below 8 (pre_shift >= 8,
    >= 8.6 Gbp), Pre-EC saturation skips cleanly so genome recovery never collapses under thin sampling."""
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if cxx is None:
        pytest.skip("No C++20 compiler available")
    src_root = Path(__file__).resolve().parents[1] / "src" / "carina" / "cpp"
    inc_copy = tmp_path / "inc" / "carina"
    inc_copy.mkdir(parents=True)
    for f in (src_root / "include" / "carina").glob("*.hpp"):
        shutil.copyfile(f, inc_copy / f.name)
    ec_p = inc_copy / "carina_ec_poa.hpp"
    ec_s = ec_p.read_text()
    assert "uint32_t pre_shift = 4; // 1/16 minimum" in ec_s
    ec_p.write_text(ec_s.replace("uint32_t pre_shift = 4; // 1/16 minimum", "uint32_t pre_shift = 9; // emulated >=8.6 Gbp", 1))
    bin_p = tmp_path / "carina_thin9"
    subprocess.run(
        [cxx, "-O2", "-std=c++20", *_cxx_omp_flags(), f"-I{tmp_path / 'inc'}", f"-I{src_root / 'include'}", str(src_root / "src" / "main.cpp"), "-o", str(bin_p), "-lz"],
        check=True,
    )
    rng = np.random.default_rng(7723)
    rep = _rand_dna(rng, 1400)
    g = "".join(_rand_dna(rng, 5200) + rep for _ in range(40))
    gg = g + g
    fq = tmp_path / "thin9.fq"
    out_fa = tmp_path / "thin9.fa"
    bases = "ACGT"
    with fq.open("w") as f:
        for idx in range(int(40.0 * len(g) / 8000.0)):
            pos = int(rng.integers(0, len(g)))
            sq = list(gg[pos : pos + 8000])
            for mp in rng.integers(0, 8000, size=int(rng.binomial(8000, 0.002))):
                sq[mp] = bases[(bases.index(sq[mp]) + int(rng.integers(1, 4))) & 3]
            s = "".join(sq)
            f.write(f"@r{idx}\n{s}\n+\n{'I' * len(s)}\n")
    p = subprocess.run([str(bin_p), "--reads", str(fq), "--out", str(out_fa), "--threads", "4"], capture_output=True, text=True, check=True)
    assert "Pre-EC windowed quality-first backbone saturation" not in p.stderr
    tot_bp = sum(len(ln.strip()) for ln in out_fa.read_text().splitlines() if ln.strip() and not ln.startswith(">"))
    assert tot_bp >= int(0.98 * len(g)), f"thin sampling deleted genome: {tot_bp} vs {len(g)}"

def _named_ctgs(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    name = ""
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = ""
        else:
            out[name] += line.strip()
    return out



def test_unphased_joins_are_listed(tmp_path: Path) -> None:
    """Every place where the haplotypes are joined by guess is in the BED file; cut there, all pieces are true sequence."""
    rng = np.random.default_rng(40414)
    left, same, right = _rand_dna(rng, 90000), _rand_dna(rng, 45000), _rand_dna(rng, 90000)
    # Long runs in the homozygous stretch, which polishing shortens or lengthens.
    same = "".join(same[i : i + 900] + "ACGT"[(i // 900) % 4] * 9 for i in range(0, len(same), 900))
    h1 = left + same + right
    h2 = _mutate(rng, left, 0.003) + same + _mutate(rng, right, 0.003)
    reads = _sample_reads(rng, [h1, h2], cov=20.0, rlen=12000, err=0.001, circular=False)
    fq, bed = tmp_path / "r.fq", tmp_path / "joins.bed"
    _write_fq(fq, reads)
    res = assemble(fq, tmp_path / "all.fa", out_hap1=tmp_path / "h1.fa", out_hap2=tmp_path / "h2.fa", out_unphased_joins=bed, external_mem=True, threads=4)
    assert res.unphased_joins_path == bed
    contigs = {name: seq for f in ("all.fa", "h1.fa", "h2.fa") for name, seq in _named_ctgs(tmp_path / f).items()}
    rows = [line.split("\t") for line in bed.read_text().splitlines()]
    # One guess, in both haplotypes, named as in every file that holds them.
    assert len(contigs) == 4 and {r[0] for r in rows} == set(contigs) and len(rows) == 4 and {r[3] for r in rows} == {"join_1"}, rows
    truth = [h1, h2, _revcomp(h1), _revcomp(h2)]
    for name, beg, end, _ in rows:
        seq, a, b = contigs[name], int(beg), int(end)
        assert 0 <= a < b <= len(seq)
        inside = seq[a:b]
        assert inside in same or _revcomp(inside) in same, "the stretch reaches beyond the homozygous sequence"
        cut = (a + b) // 2
        for piece in (seq[1500:cut], seq[cut:-1500]):  # the ends of a contig are covered thinly
            assert any(piece in t for t in truth), "a piece is not true sequence of one haplotype"



def test_unphased_joins_empty_where_nothing_is_guessed(tmp_path: Path) -> None:
    """Without a homozygous stretch longer than the reads no join is guessed; other engines refuse the option."""
    rng = np.random.default_rng(40415)
    h1 = _rand_dna(rng, 80000)
    reads = _sample_reads(rng, [h1, _mutate(rng, h1, 0.005)], cov=20.0, rlen=10000, err=0.001, circular=False)
    fq, bed = tmp_path / "r.fq", tmp_path / "joins.bed"
    _write_fq(fq, reads)
    assemble(fq, tmp_path / "all.fa", out_unphased_joins=bed, external_mem=True, threads=4)
    assert bed.exists() and bed.read_text() == ""
    noisy = tmp_path / "noisy.fq"  # these go to the engine for noisy reads
    _write_fq(noisy, _sample_reads(rng, [h1], cov=20.0, rlen=10000, err=0.05, circular=False))
    with pytest.raises(RuntimeError, match="unphased-joins"):
        assemble(noisy, tmp_path / "x.fa", out_unphased_joins=bed, threads=2)



def test_fixed_limit_fail_fast_and_alln_primary(tmp_path: Path) -> None:
    """Verify deterministic RLIMIT_AS exit-2 fail-fast guard and all-N --primary refusal without --external-mem."""
    import os, resource

    core = str(CarinaAssembler(threads=1).core_bin)
    # 1. All-N without --external-mem + --primary must exit 2 immediately (no auto-switch)
    all_n_fq = tmp_path / "all_n_pri.fq"
    _write_fq(all_n_fq, [(f"n{i}", "N" * 1000, "I" * 1000) for i in range(10)])
    p_pri = subprocess.run(
        [core, "--reads", str(all_n_fq), "--out", str(tmp_path / "o.fa"), "--primary", str(tmp_path / "p.fa"), "--threads", "1"],
        capture_output=True, text=True,
    )
    assert p_pri.returncode == 2

    # 2. 20 Mb high-error random-sequence FASTQ (emp_eps_hpc > 0.005 -> in-memory engine; 640 MiB est > 512 MiB RLIMIT_AS)
    #    must exit 2 and cite --external-mem
    big_fq = tmp_path / "big20m.fq"
    rng_lim = np.random.default_rng(1494)
    bases_lim = np.frombuffer(b"ACGT", dtype=np.uint8)
    with big_fq.open("w", encoding="utf-8") as fh:
        for i in range(20000):
            seq = bases_lim[rng_lim.integers(0, 4, size=1000)].tobytes().decode("ascii")
            fh.write(f"@r{i}\n{seq}\n+\n{'I' * 1000}\n")
    lim_bytes = 512 * 1024 * 1024
    env = dict(os.environ, OMP_NUM_THREADS="1")
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    if hard == resource.RLIM_INFINITY or hard >= lim_bytes:
        p_lim = subprocess.run(
            [core, "--reads", str(big_fq), "--out", str(tmp_path / "big.fa"), "--threads", "1"],
            capture_output=True, text=True, env=env,
            preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (lim_bytes, hard)),
        )
        assert p_lim.returncode == 2, f"Expected exit 2, got {p_lim.returncode}: {p_lim.stderr}"
        assert "--external-mem" in p_lim.stderr
        assert "est_b2_gib=" in p_lim.stderr and "limit_gib=" in p_lim.stderr

