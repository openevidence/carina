"""Faults that came from one number standing for all of a sample, or from a rule with an edge: each case failed once.

The simulated genomes are small and every truth is known, so all cases compare the output with the sequences sampled.
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

from carina import bethe_hessian_spectral_rank, find_or_build_core

BASES = np.frombuffer(b"ACGT", dtype=np.uint8)
COMPLEMENT = str.maketrans("ACGT", "TGCA")
K = 31


def _revcomp(s: str) -> str:
    return s.translate(COMPLEMENT)[::-1]


def _dna(rng: np.random.Generator, n: int) -> str:
    return BASES[rng.integers(0, 4, size=n)].tobytes().decode()


def _with_snps(rng: np.random.Generator, seq: str, rate: float) -> str:
    """Every base is another one with this probability."""
    a = np.frombuffer(seq.encode(), dtype=np.uint8)
    code = np.searchsorted(BASES, a)
    hit = rng.random(len(a)) < rate
    code = np.where(hit, (code + rng.integers(1, 4, size=len(a))) % 4, code)
    return BASES[code].tobytes().decode()


def _long_reads(rng: np.random.Generator, seq: str, cov: float, err: float = 0.0005, rlen: int = 4000, circular: bool = False) -> list[str]:
    ring = seq + seq[:rlen] if circular else seq
    reads = []
    for _ in range(round(len(seq) * cov / rlen)):
        at = int(rng.integers(0, len(ring) - rlen + 1))
        s = _with_snps(rng, ring[at : at + rlen], err)
        reads.append(s if rng.random() < 0.5 else _revcomp(s))
    return reads


def _pairs(rng: np.random.Generator, seq: str, cov: float, err: float, rlen: int = 150, span: int = 350) -> tuple[list[str], list[str]]:
    ring = seq + seq[:span]
    first, second = [], []
    for _ in range(round(len(seq) * cov / (2 * rlen))):
        at = int(rng.integers(0, len(seq)))
        s = ring[at : at + span]
        if rng.random() < 0.5:
            s = _revcomp(s)
        first.append(_with_snps(rng, s[:rlen], err))
        second.append(_with_snps(rng, _revcomp(s[-rlen:]), err))
    return first, second


def _write(path: Path, seqs: list[str]) -> Path:
    path.write_text("".join(f">r{i}\n{s}\n" for i, s in enumerate(seqs)), encoding="ascii")
    return path


def _read(path: Path) -> list[str]:
    return ["".join(rec.split("\n")[1:]) for rec in path.read_text(encoding="ascii").split(">")[1:]]


def _run(tmp_path: Path, name: str, reads: Path, *more: str | Path) -> tuple[int, list[str], str]:
    out = tmp_path / f"{name}.fa"
    cmd = [str(find_or_build_core()), "--reads", str(reads), "--out", str(out), "--threads", "2", *map(str, more)]
    done = subprocess.run(cmd, capture_output=True, text=True)
    return done.returncode, _read(out) if out.exists() else [], done.stderr


def _words(seqs: list[str]) -> set[str]:
    return {s[i : i + K] for seq in seqs for s in (seq, _revcomp(seq)) for i in range(len(s) - K + 1)}


def _held(contigs: list[str], truth: str) -> float:
    """The part of the 31-mers of a sequence that contigs have."""
    have, want = _words(contigs), [truth[i : i + K] for i in range(len(truth) - K + 1)]
    return sum(w in have for w in want) / len(want)


def _second_haplotype(rng: np.random.Generator, first: str, arm: int, bridge: int) -> str:
    """Differs in stretches of `arm` bases; the `bridge` bases between them are the same on both."""
    parts, at, differs = [], 0, True
    while at < len(first):
        n = arm if differs else bridge
        parts.append(_with_snps(rng, first[at : at + n], 0.005) if differs else first[at : at + n])
        at, differs = at + n, not differs
    return "".join(parts)


@pytest.mark.parametrize("depths", [(15, 60), (60, 15), (15, 30)])
def test_each_chromosome_has_its_own_depth(tmp_path: Path, depths: tuple[int, int]) -> None:
    """Two diploid chromosomes, one read several times as often as the other: both haplotypes of both are whole, and the primary
    contigs hold each chromosome once. What is there once and twice was told by one depth for all."""
    rng = np.random.default_rng(99)
    pairs = []
    for length in (60000, 60000):
        first = _dna(rng, length)
        pairs.append((first, _second_haplotype(rng, first, 15000, 12000)))
    child = [r for (a, b), d in zip(pairs, depths) for h in (a, b) for r in _long_reads(rng, h, d)]
    parents = [_write(tmp_path / f"p{h}.fa", [r for p in pairs for r in _long_reads(rng, p[h], 20)]) for h in (0, 1)]
    out = {k: tmp_path / f"{k}.fa" for k in ("primary", "hap1", "hap2")}
    code, contigs, _ = _run(tmp_path, "all", _write(tmp_path / "child.fa", child), "--paternal", parents[0], "--maternal", parents[1],
                            "--primary", out["primary"], "--hap1", out["hap1"], "--hap2", out["hap2"])
    assert code == 0 and len(contigs) == 4, [len(c) for c in contigs]
    primary = _read(out["primary"])
    assert abs(sum(map(len, primary)) - 120000) < 6000, [len(c) for c in primary]
    for h, name in enumerate(("hap1", "hap2")):
        for p in pairs:
            assert _held(_read(out[name]), p[h][1000:-1000]) > 0.99, (name, depths)


def test_no_replicon_goes_because_there_are_more_like_it(tmp_path: Path) -> None:
    """One plasmid at 10x beside a replicon at 250x, and two: neither depends on how many others there are."""
    rng = np.random.default_rng(42)
    deep, plasmids = _dna(rng, 26000), [_dna(rng, 10000) for _ in range(2)]
    base = _long_reads(rng, deep, 250, circular=True)
    of_each = [_long_reads(rng, p, 10, circular=True) for p in plasmids]
    for n in (1, 2):
        code, contigs, _ = _run(tmp_path, f"n{n}", _write(tmp_path / f"n{n}.reads.fa", base + sum(of_each[:n], [])))
        assert code == 0 and len(contigs) == n + 1, (n, [len(c) for c in contigs])
        for truth in [deep, *plasmids[:n]]:
            assert _held(contigs, truth) > 0.99, n


@pytest.mark.parametrize("shared", [0, 5000, 20000])
def test_a_duplication_on_one_haplotype_is_no_allele(tmp_path: Path, shared: int) -> None:
    """Two contigs of one haplotype have a sequence in common that the other haplotype has in other versions: contacts put them
    together. Thousands of 31-mers of one duplication outvoted hundreds of read pairs."""
    rng = np.random.default_rng(202)
    twice = _dna(rng, shared)
    one, two = [], []
    for _ in range(2):
        left, right = _dna(rng, 20000), _dna(rng, 20000)
        one.append(left + twice + right)
        two.append(_with_snps(rng, left, 0.005) + _with_snps(rng, twice, 0.04) + _with_snps(rng, right, 0.005))
    reads = [r for h in (one, two) for s in h for r in _long_reads(rng, s, 16)]
    gap = _dna(rng, 10000)
    mates: tuple[list[str], list[str]] = ([], [])
    for h in (one, two):
        chromosome = h[0] + gap + h[1]
        for _ in range(3000):
            at = int(rng.integers(0, len(chromosome) - 150))
            step = int(max(200, rng.exponential(20000.0))) * (1 if rng.random() < 0.5 else -1)
            to = min(max(0, at + step), len(chromosome) - 150)
            ends = [chromosome[at : at + 150], _revcomp(chromosome[to : to + 150])]
            for side, s in zip(mates, ends if rng.random() < 0.5 else ends[::-1]):
                side.append(s)
    out = [tmp_path / "h1.fa", tmp_path / "h2.fa"]
    code, _, _ = _run(tmp_path, "all", _write(tmp_path / "reads.fa", reads), "--h1", _write(tmp_path / "c1.fa", mates[0]), "--h2", _write(tmp_path / "c2.fa", mates[1]),
                      "--hap1", out[0], "--hap2", out[1])
    assert code == 0
    ends = [(one[0][:18000], one[1][-18000:]), (two[0][:18000], two[1][-18000:])]
    for path in out:
        contigs = _read(path)
        held = [[_held(contigs, s) for s in h] for h in ends]
        assert (held[0][0] > held[1][0]) == (held[0][1] > held[1][1]), (path.name, held)


def test_one_long_read_does_not_decide_how_short_reads_are_assembled(tmp_path: Path) -> None:
    """Read pairs at 50x, alone and with one read of 605 bases, of any sequence or of one base only: the same genome. With a genome's
    worth of random reads, and one long one, there is nothing."""
    rng = np.random.default_rng(7)
    genome = _dna(rng, 30000)
    first, second = _pairs(rng, genome, 50, 0.001)
    results = []
    for name, more in (("alone", []), ("any", [_dna(rng, 605)]), ("one_base", ["A" * 605])):
        a, b = _write(tmp_path / f"{name}.1.fa", first + more), _write(tmp_path / f"{name}.2.fa", second + [_dna(rng, 150) for _ in more])
        code, contigs, _ = _run(tmp_path, name, a, "--reads2", b)
        assert code == 0 and _held(contigs, genome) > 0.99, (name, [len(c) for c in contigs])
        results.append(sorted(contigs))
    assert results[0] == results[1] == results[2]
    noise = [[_dna(rng, 150) for _ in range(3000)] for _ in range(2)]
    code, contigs, _ = _run(tmp_path, "noise", _write(tmp_path / "n1.fa", noise[0] + [_dna(rng, 605)]), "--reads2", _write(tmp_path / "n2.fa", noise[1] + [_dna(rng, 150)]))
    assert code == 0 and contigs == []
    # What needs long reads is refused here as it is for short reads alone, rather than answered with an empty file.
    code, _, said = _run(tmp_path, "primary", tmp_path / "any.1.fa", "--reads2", tmp_path / "any.2.fa", "--primary", tmp_path / "p.fa")
    assert code == 2 and "--primary" in said


@pytest.mark.parametrize("depths", [(170, 30), (150, 50)])
def test_a_rare_strain_is_no_sequencing_error(tmp_path: Path, depths: tuple[int, int]) -> None:
    """Read pairs of two strains that differ at one base in 200: both are there, and the more abundant one is as whole as alone."""
    rng = np.random.default_rng(44)
    major = _dna(rng, 30000)
    minor = _with_snps(rng, major, 0.005)
    of = [_pairs(rng, s, d, 0.002) for s, d in zip((major, minor), depths)]
    code, contigs, _ = _run(tmp_path, "both", _write(tmp_path / "1.fa", of[0][0] + of[1][0]), "--reads2", _write(tmp_path / "2.fa", of[0][1] + of[1][1]))
    assert code == 0
    own = _words([minor]) - _words([major])
    assert len(own & _words(contigs)) >= 0.95 * len(own)
    assert _held(contigs, major) > 0.99 and max(map(len, contigs)) > 29000
    assert _words(contigs) <= _words([major + major[:400], minor + minor[:400]])
    code, contigs, _ = _run(tmp_path, "one", _write(tmp_path / "3.fa", of[0][0]), "--reads2", _write(tmp_path / "4.fa", of[0][1]))
    assert code == 0 and len(contigs) == 1


def _banded(n_haplotypes: int, n: int, width: float) -> np.ndarray:
    """Overlaps along a chromosome: contigs of one haplotype agree, those of two contradict each other, far ones do not meet."""
    of, at = np.repeat(np.arange(n_haplotypes), n), np.tile(np.linspace(0.0, 1.0, n), n_haplotypes)
    J = np.where(of[:, None] == of[None, :], 1.0, -1.0) * (np.abs(at[:, None] - at[None, :]) <= width)
    np.fill_diagonal(J, 0.0)
    return J


def test_the_number_of_haplotypes_depends_on_neither_scale_nor_length() -> None:
    weak = np.full((40, 40), -0.2)
    weak[:30, :30], weak[30:, 30:] = 1.0, 0.1
    np.fill_diagonal(weak, 0.0)
    cases = [(weak, 2)] + [(_banded(k, 30, width), k) for k in (1, 2, 3) for width in (0.12, 0.2, 0.35, 0.5, 1.0)]
    for J, k in cases:
        for scale in (1.0, 0.24, 1e-6, 1e6):
            assert bethe_hessian_spectral_rank(scale * J)[0] == k, (k, scale)
    rng = np.random.default_rng(5)
    for _ in range(20):
        noise = np.triu(rng.normal(size=(48, 48)), 1)
        assert bethe_hessian_spectral_rank(noise + noise.T)[0] == 1


def test_a_deep_plasmid_does_not_hide_the_chromosome_from_the_spectrum(tmp_path: Path) -> None:
    """The k-mers of a chromosome at 20x are no errors because a plasmid beside it is there at 250x: nearly the same error rate, and the
    same k-mer length for correction to one step of 2, as without the plasmid; and what is taken for errors ends below half its depth."""
    rng = np.random.default_rng(505)
    chromosome, plasmid = _dna(rng, 120000), _dna(rng, 30000)
    reads = _long_reads(rng, chromosome, 20, 0.005, circular=True)
    seen = []
    for name, more in (("alone", []), ("both", _long_reads(rng, plasmid, 250, 0.005, circular=True))):
        code, _, said = _run(tmp_path, name, _write(tmp_path / f"{name}.reads.fa", reads + more))
        assert code == 0
        spectrum = re.search(r"valley=(\d+) eps_hpc=(\S+)", said)
        seen.append((int(spectrum[1]), float(spectrum[2]), int(re.search(r"R1 idx .*?\(K=(\d+)", said)[1])))
    (valley, _, k), (valley_both, eps_both, k_both) = seen
    assert valley <= 10 and valley_both <= 10 and 0.7 < eps_both / seen[0][1] < 1.4 and abs(k - k_both) <= 2, seen


def test_a_child_without_markers_of_a_parent_is_no_mixed_up_sample(tmp_path: Path) -> None:
    """Both parents have all of the child's sequence, and more of their own: a stretch identical by descent, an inbred child, or a son's
    X. It is assembled, with a warning. Where the paternal reads are of somebody else, that is still an error."""
    rng = np.random.default_rng(303)
    shared, stranger = _dna(rng, 60000), _dna(rng, 80000)
    parents = [_write(tmp_path / f"{who}.fa", _long_reads(rng, shared, 20) + _long_reads(rng, _dna(rng, 20000), 20)) for who in ("pat", "mat")]
    child = _write(tmp_path / "child.fa", _long_reads(rng, shared, 30))
    haps = [tmp_path / "h1.fa", tmp_path / "h2.fa"]
    code, contigs, said = _run(tmp_path, "ibd", child, "--paternal", parents[0], "--maternal", parents[1], "--hap1", haps[0], "--hap2", haps[1])
    assert code == 0 and "[WARNING]" in said and _held(contigs, shared[1000:-1000]) > 0.99
    assert all(_held(_read(h), shared[1000:-1000]) > 0.99 for h in haps)
    wrong = _write(tmp_path / "wrong.fa", _long_reads(rng, stranger, 20))
    for pair in ((wrong, parents[1]), (parents[0], wrong)):
        code, contigs, said = _run(tmp_path, "mixed_up", child, "--paternal", pair[0], "--maternal", pair[1])
        assert code == 2 and contigs == [] and "right sample" in said


def test_odd_length_rc50_invariance_td343(tmp_path: Path) -> None:
    """TD-343: 50%-RC bit-exact invariance on an odd-length (L % 961 != 0) circular replicon."""
    rng = np.random.default_rng(343)
    L = 40001  # L % 961 == 600 != 0
    seq = _dna(rng, L)
    reads_a = _long_reads(rng, seq, cov=25.0, err=0.0005, rlen=5000, circular=True)
    flip = np.random.default_rng(34301)
    reads_b = [_revcomp(r) if flip.random() < 0.5 else r for r in reads_a]
    fq_a = _write(tmp_path / "fwd.fq", reads_a)
    fq_b = _write(tmp_path / "rc50.fq", reads_b)
    rc_a, ctgs_a, err_a = _run(tmp_path, "td343_a", fq_a)
    rc_b, ctgs_b, err_b = _run(tmp_path, "td343_b", fq_b)
    assert rc_a == 0, err_a
    assert rc_b == 0, err_b
    assert len(ctgs_a) == 1 and len(ctgs_a[0]) >= 39000
    assert ctgs_a == ctgs_b


def test_ultra_deep_chromosome_preserves_shallow_plasmid(tmp_path: Path) -> None:
    """Per-read depth-capped thinning preserves shallow plasmids beside an ultra-deep (>250x) chromosome."""
    rng = np.random.default_rng(14001)
    chrom = _dna(rng, 60000)
    plasmid = _dna(rng, 8000)
    reads = _long_reads(rng, chrom, cov=500.0, err=0.001, rlen=4000, circular=True)
    reads += _long_reads(rng, plasmid, cov=6.0, err=0.001, rlen=4000, circular=True)
    fq = _write(tmp_path / "deep_chr_shallow_pl.fq", reads)
    rc, ctgs, err = _run(tmp_path, "thin_pl", fq)
    assert rc == 0, err
    assert _held(ctgs, chrom) >= 0.99, f"chrom lost: {_held(ctgs, chrom)}"
    assert _held(ctgs, plasmid) >= 0.95, f"shallow 8x plasmid lost under >300x chromosome thinning: {_held(ctgs, plasmid)}"
