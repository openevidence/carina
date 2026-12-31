"""CARINA-H1 polyploid (3n / 4n / 6n) data-driven ploidy inference and P-state Potts phasing contracts."""
from __future__ import annotations

import hashlib
import json
import os
import random
import subprocess
from pathlib import Path

import pytest

from carina import assemble
from carina.assembler import find_or_build_core

_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def _revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _read_fasta(path: Path) -> list[tuple[str, str]]:
    recs: list[tuple[str, str]] = []
    name: str | None = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(chunks)))
                name = s[1:].split()[0]
                chunks = []
            else:
                chunks.append(s.upper())
    if name is not None:
        recs.append((name, "".join(chunks)))
    return recs


def _canon_fasta_sha(path: Path) -> str:
    seqs = sorted(min(s, _revcomp(s)) for _, s in _read_fasta(path))
    h = hashlib.sha256()
    for s in seqs:
        h.update(s.encode("ascii"))
        h.update(b"\n")
    return h.hexdigest()[:16]


def _kmer_set(seqs: list[str], k: int = 21) -> set[str]:
    # Content-invariant canonical k-mer sketch (100% shift- and RC-invariant!).
    out: set[str] = set()
    for s in seqs:
        for i in range(0, len(s) - k + 1):
            w = s[i : i + k]
            rc = _revcomp(w)
            c = w if w < rc else rc
            if c.startswith("AA"):
                out.add(c)
    return out


def _sim_hifi_reads(
    haps: list[str],
    depth_per_hap: float,
    seed: int,
    read_len_mu: int = 12_000,
    err_rate: float = 0.0005,
    flip_half: bool = False,
) -> list[str]:
    rng = random.Random(seed)
    reads: list[str] = []
    for s in haps:
        L = len(s)
        n_reads = int(depth_per_hap * L / float(read_len_mu))
        for _ in range(n_reads):
            rl = max(5_000, min(18_000, int(rng.gauss(read_len_mu, 1_500))))
            if rl >= L:
                rl = L - 1
            pos = rng.randrange(0, L - rl)
            arr = list(s[pos : pos + rl])
            for j in range(rl):
                if rng.random() < err_rate:
                    arr[j] = rng.choice([b for b in "ACGT" if b != arr[j]])
            seq_r = "".join(arr)
            if rng.random() < 0.5:
                seq_r = _revcomp(seq_r)
            reads.append(seq_r)
    rng.shuffle(reads)
    if flip_half:
        rng_f = random.Random(seed + 99991)
        reads = [_revcomp(r) if rng_f.random() < 0.5 else r for r in reads]
    return reads


def _write_fq(path: Path, reads: list[str]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for i, r in enumerate(reads):
            fh.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")


def _mutate(base: list[str], div: float, rng: random.Random) -> list[str]:
    out = list(base)
    for i in range(len(out)):
        if rng.random() < div:
            out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
    return out


def _assign_and_check_haplotypes(truth_haps: list[str], hap_files: list[Path], min_recall: float = 0.95) -> None:
    """Verify exact 1-to-1 bijection between P emitted hap*.fa files and P ground-truth haplotypes."""
    P = len(truth_haps)
    assert len(hap_files) == P, f"Expected {P} haplotype files, got {len(hap_files)}"
    truth_sets = [_kmer_set([h]) for h in truth_haps]
    # Unique k-mers per haplotype distinguish true phasing from haplotype collapse!
    all_counts: dict[str, int] = {}
    for ts in truth_sets:
        for w in ts:
            all_counts[w] = all_counts.get(w, 0) + 1
    uniq_sets = [{w for w in ts if all_counts[w] == 1} for ts in truth_sets]

    emitted_sets = []
    for hf in hap_files:
        assert hf.exists() and hf.stat().st_size > 0, f"Missing/empty {hf}"
        emitted_sets.append(_kmer_set([s for _, s in _read_fasta(hf)]))

    # Match each emitted file to its best ground-truth haplotype via unique k-mer recall; must be a bijection!
    matched_truth: set[int] = set()
    for ei, es in enumerate(emitted_sets):
        best_t = -1
        best_u_rec = -1.0
        for ti in range(P):
            u_rec = len(es & uniq_sets[ti]) / max(1, len(uniq_sets[ti]))
            if u_rec > best_u_rec:
                best_u_rec = u_rec
                best_t = ti
        full_rec = len(es & truth_sets[best_t]) / max(1, len(truth_sets[best_t]))
        # Also verify low contamination from other haplotypes' unique k-mers (< 5% switch/leakage!)
        other_uniq = sum(len(es & uniq_sets[oi]) for oi in range(P) if oi != best_t)
        contam = other_uniq / max(1, len(es & uniq_sets[best_t]) + other_uniq)
        assert full_rec >= min_recall, f"hap{ei+1} full recall {full_rec:.3f} < {min_recall} on truth hap{best_t+1}"
        assert best_u_rec >= 0.90, f"hap{ei+1} unique-allele recall {best_u_rec:.3f} < 0.90 on truth hap{best_t+1}"
        assert contam <= 0.05, f"hap{ei+1} cross-haplotype leakage {contam:.3f} > 0.05"
        matched_truth.add(best_t)
    assert len(matched_truth) == P, f"Bijection failed: only {len(matched_truth)}/{P} distinct truth haplotypes covered"


def test_polyploid_3n_triploid_with_shared_2n_block_gfa_rc50_and_thread_det(tmp_path: Path) -> None:
    """3n triploid chromosome (with shared 2n block) recovers all 3 haplotypes cleanly, tags GFA hp:i:1..3, and is 1t==4t & 50%-RC bit-exact."""
    rng = random.Random(3103)
    L = 160_000
    base = [rng.choice("ACGT") for _ in range(L)]
    h1 = _mutate(base, 0.01, rng)
    h2 = _mutate(base, 0.01, rng)
    h3 = _mutate(base, 0.01, rng)
    # 10 kb internal shared 2n block (h1 == h2 != h3) at [75kb..85kb] (resolvable by 12-18 kb HiFi reads)
    for i in range(75_000, 85_000):
        h2[i] = h1[i]
    haps = ["".join(h1), "".join(h2), "".join(h3)]
    reads = _sim_hifi_reads(haps, depth_per_hap=20.0, seed=3103)
    fq = tmp_path / "tri.fq"
    _write_fq(fq, reads)

    hdir = tmp_path / "haps_4t"
    gfa_p = tmp_path / "tri.gfa"
    stats_p = tmp_path / "stats.json"
    res = assemble(
        fq,
        tmp_path / "all.fa",
        out_gfa=gfa_p,
        out_stats=stats_p,
        haplotypes_dir=hdir,
        threads=4,
        quiet=True,
    )
    assert res.inferred_ploidy == 3, f"Expected inferred_ploidy=3, got {res.inferred_ploidy}"
    st = json.loads(stats_p.read_text())
    assert st["inferred_ploidy"] == 3
    hap_files = [hdir / f"hap{i}.fa" for i in range(1, 4)]
    _assign_and_check_haplotypes(haps, hap_files, min_recall=0.95)

    # Verify GFA S-lines emit hp:i:1, hp:i:2, AND hp:i:3!
    gfa_hp_tags = set()
    for ln in gfa_p.read_text().splitlines():
        if ln.startswith("S\t"):
            for tok in ln.split("\t")[3:]:
                if tok.startswith("hp:i:"):
                    gfa_hp_tags.add(int(tok.split(":")[2]))
    assert {1, 2, 3}.issubset(gfa_hp_tags), f"GFA missing 3n hp:i:1..3 tags: {gfa_hp_tags}"

    # Verify 1t == 4t bit-exact across ALL 3 haplotypes!
    hdir_1t = tmp_path / "haps_1t"
    assemble(fq, tmp_path / "all_1t.fa", haplotypes_dir=hdir_1t, threads=1, quiet=True)
    for i in range(1, 4):
        assert _canon_fasta_sha(hdir / f"hap{i}.fa") == _canon_fasta_sha(hdir_1t / f"hap{i}.fa")

    # Verify 50%-RC invariance across ALL 3 haplotypes!
    fq_rc = tmp_path / "tri_rc50.fq"
    _write_fq(fq_rc, _sim_hifi_reads(haps, depth_per_hap=20.0, seed=3103, flip_half=True))
    hdir_rc = tmp_path / "haps_rc50"
    assemble(fq_rc, tmp_path / "all_rc50.fa", haplotypes_dir=hdir_rc, threads=4, quiet=True)
    assert sorted(_canon_fasta_sha(hdir / f"hap{i}.fa") for i in range(1, 4)) == sorted(
        _canon_fasta_sha(hdir_rc / f"hap{i}.fa") for i in range(1, 4)
    )


def test_polyploid_4n_autotetraploid_with_2_2_and_3_1_dosage_bubbles(tmp_path: Path) -> None:
    """4n autotetraploid chromosome with both 2:2 and 3:1 dosage blocks recovers all 4 distinct haplotypes cleanly."""
    rng = random.Random(4104)
    L = 160_000
    base = [rng.choice("ACGT") for _ in range(L)]
    h1 = _mutate(base, 0.01, rng)
    h2 = _mutate(base, 0.01, rng)
    h3 = _mutate(base, 0.01, rng)
    h4 = _mutate(base, 0.01, rng)
    # 2:2 dosage block at [0..22kb] (h1==h2, h3==h4) and 3:1 dosage block at [138kb..160kb] (h1==h2==h3 != h4)
    for i in range(22_000):
        h2[i] = h1[i]
        h4[i] = h3[i]
    for i in range(138_000, L):
        h2[i] = h1[i]
        h3[i] = h1[i]
    haps = ["".join(h1), "".join(h2), "".join(h3), "".join(h4)]
    fq = tmp_path / "tetra.fq"
    _write_fq(fq, _sim_hifi_reads(haps, depth_per_hap=20.0, seed=4104))

    hdir = tmp_path / "haps_4n"
    res = assemble(fq, tmp_path / "all.fa", haplotypes_dir=hdir, threads=4, quiet=True)
    assert res.inferred_ploidy == 4, f"Expected inferred_ploidy=4, got {res.inferred_ploidy}"
    _assign_and_check_haplotypes(haps, [hdir / f"hap{i}.fa" for i in range(1, 5)], min_recall=0.95)


def test_polyploid_6n_hexaploid_subgenomes_phasing(tmp_path: Path) -> None:
    """6n hexaploid chromosome (3 diverged subgenomes A/B/D x 2 homologs each) recovers all 6 distinct haplotypes cleanly."""
    rng = random.Random(6106)
    L = 140_000
    base = [rng.choice("ACGT") for _ in range(L)]
    # A/B/D subgenomes ~2% diverged, each with 2 homologs ~0.8% diverged -> 6 distinct haplotypes!
    sub_a = _mutate(base, 0.012, rng)
    sub_b = _mutate(base, 0.012, rng)
    sub_d = _mutate(base, 0.012, rng)
    haps = [
        "".join(_mutate(sub_a, 0.005, rng)),
        "".join(_mutate(sub_a, 0.005, rng)),
        "".join(_mutate(sub_b, 0.005, rng)),
        "".join(_mutate(sub_b, 0.005, rng)),
        "".join(_mutate(sub_d, 0.005, rng)),
        "".join(_mutate(sub_d, 0.005, rng)),
    ]
    fq = tmp_path / "hexa.fq"
    _write_fq(fq, _sim_hifi_reads(haps, depth_per_hap=20.0, seed=6106))

    hdir = tmp_path / "haps_6n"
    res = assemble(fq, tmp_path / "all.fa", haplotypes_dir=hdir, threads=4, quiet=True)
    assert res.inferred_ploidy == 6, f"Expected inferred_ploidy=6, got {res.inferred_ploidy}"
    _assign_and_check_haplotypes(haps, [hdir / f"hap{i}.fa" for i in range(1, 7)], min_recall=0.95)


def test_polyploid_non_regression_1n_2n_and_noise_null(tmp_path: Path) -> None:
    """Zero false polyploid inflation on 1n haploid and 2n diploid inputs, and 0 false contigs on pure structureless noise."""
    rng = random.Random(1200)
    L = 140_000
    base = [rng.choice("ACGT") for _ in range(L)]

    # 1. Haploid 1n -> inferred_ploidy == 1
    fq1 = tmp_path / "hap1n.fq"
    _write_fq(fq1, _sim_hifi_reads(["".join(base)], depth_per_hap=25.0, seed=1201))
    r1 = assemble(fq1, tmp_path / "a1.fa", haplotypes_dir=tmp_path / "hd1", threads=4, quiet=True)
    assert r1.inferred_ploidy == 1, f"False inflation on 1n haploid: {r1.inferred_ploidy}"
    assert (tmp_path / "hd1/hap1.fa").exists() and not (tmp_path / "hd1/hap2.fa").exists()

    # 2. Diploid 2n -> inferred_ploidy == 2
    h1 = _mutate(base, 0.008, rng)
    h2 = _mutate(base, 0.008, rng)
    fq2 = tmp_path / "dip2n.fq"
    _write_fq(fq2, _sim_hifi_reads(["".join(h1), "".join(h2)], depth_per_hap=20.0, seed=1202))
    r2 = assemble(fq2, tmp_path / "a2.fa", haplotypes_dir=tmp_path / "hd2", threads=4, quiet=True)
    assert r2.inferred_ploidy == 2, f"False inflation on 2n diploid: {r2.inferred_ploidy}"
    assert (tmp_path / "hd2/hap1.fa").exists() and (tmp_path / "hd2/hap2.fa").exists() and not (tmp_path / "hd2/hap3.fa").exists()

    # 3. Structureless random noise -> 0 false contigs
    fq_n = tmp_path / "noise.fq"
    _write_fq(fq_n, ["".join(rng.choice("ACGT") for _ in range(4_000)) for _ in range(120)])
    rn = assemble(fq_n, tmp_path / "noise.fa", haplotypes_dir=tmp_path / "hdn", threads=4, quiet=True)
    assert rn.n_contigs == 0, f"False contigs on noise null: {rn.n_contigs}"


def test_polyploid_3n_shared_3n_homozygous_region_and_dosage(tmp_path: Path) -> None:
    """3n triploid chromosome with a 35 kb 3n homozygous region recovers all 3 haplotypes with full 3n homozygous coverage in every haplotype."""
    rng = random.Random(3133)
    L = 160_000
    base = [rng.choice("ACGT") for _ in range(L)]
    h1 = _mutate(base, 0.01, rng)
    h2 = _mutate(base, 0.01, rng)
    h3 = _mutate(base, 0.01, rng)
    # 35 kb 3n homozygous region (> max read length!) at [0..35kb]
    for i in range(35_000):
        h2[i] = h1[i]
        h3[i] = h1[i]
    haps = ["".join(h1), "".join(h2), "".join(h3)]
    fq = tmp_path / "tri_hom.fq"
    _write_fq(fq, _sim_hifi_reads(haps, depth_per_hap=20.0, seed=3133))

    hdir = tmp_path / "haps_3n_hom"
    res = assemble(fq, tmp_path / "all.fa", haplotypes_dir=hdir, threads=4, quiet=True)
    assert res.inferred_ploidy == 3, f"Expected inferred_ploidy=3, got {res.inferred_ploidy}"
    _assign_and_check_haplotypes(haps, [hdir / f"hap{i}.fa" for i in range(1, 4)], min_recall=0.95)


def _two_chromosomes(ploidy: int, seed: int) -> list[list[str]]:
    """One [chromosome A, chromosome B] for each haplotype: only contacts tell which A goes with which B."""
    rng = random.Random(seed)
    bases = [[rng.choice("ACGT") for _ in range(n)] for n in (80_000, 75_000)]
    return [["".join(_mutate(b, 0.008, rng)) for b in bases] for _ in range(ploidy)]


def _write_hic(tmp_path: Path, haps: list[list[str]], n_per_hap: int, seed: int) -> tuple[Path, Path]:
    """Pairs whose mates lie anywhere on the two chromosomes of one haplotype."""
    rng = random.Random(seed)
    mates: tuple[list[str], list[str]] = ([], [])
    for chroms in haps:
        for _ in range(n_per_hap):
            for side, out in enumerate(mates):
                c = rng.choice(chroms)
                p = rng.randrange(len(c) - 150)
                out.append(c[p : p + 150] if side == 0 else _revcomp(c[p : p + 150]))
    paths = tmp_path / "hic_R1.fq", tmp_path / "hic_R2.fq"
    for path, reads in zip(paths, mates):
        _write_fq(path, reads)
    return paths


def test_2n_hic_phases_haplotypes_dir_with_no_other_haplotype_output(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """--haplotypes-dir alone gets the contacts' phase across chromosomes, the same as --hap1/--hap2 do."""
    haps = _two_chromosomes(2, seed=2206)
    fq = tmp_path / "dip.fq"
    _write_fq(fq, _sim_hifi_reads([c for h in haps for c in h], depth_per_hap=20.0, seed=2206))
    r1, r2 = _write_hic(tmp_path, haps, 3_000, seed=2206)

    hdir = tmp_path / "haps"
    res = assemble(fq, tmp_path / "a.fa", hic1=r1, hic2=r2, haplotypes_dir=hdir, threads=4)
    err = capsys.readouterr().err
    assert res.inferred_ploidy == 2 and res.haplotype_paths == (hdir / "hap1.fa", hdir / "hap2.fa")
    truth = ["N".join(h) for h in haps]
    _assign_and_check_haplotypes(truth, list(res.haplotype_paths), min_recall=0.90)  # few reads reach the four ends
    uniq = [_kmer_set([t]) for t in truth]
    for path in res.haplotype_paths:  # not one word of the other haplotype
        got = _kmer_set([s for _, s in _read_fasta(path)])
        assert min(len(got & (uniq[0] - uniq[1])), len(got & (uniq[1] - uniq[0]))) == 0
    assert "[CARINA-HIC-PHASE]" in err

    h1, h2 = tmp_path / "h1.fa", tmp_path / "h2.fa"
    both = tmp_path / "haps_both"
    assemble(fq, tmp_path / "b.fa", hic1=r1, hic2=r2, out_hap1=h1, out_hap2=h2, haplotypes_dir=both, threads=4, quiet=True)
    for i, flag in ((1, h1), (2, h2)):
        assert (hdir / f"hap{i}.fa").read_bytes() == flag.read_bytes() == (both / f"hap{i}.fa").read_bytes()


def test_3n_hic_hap1_and_hap2_are_the_first_two_of_haplotypes_dir(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """The choice between two haplotypes is not made for two of three: every output names the same haplotype 1 and 2."""
    haps = _two_chromosomes(3, seed=3303)
    fq = tmp_path / "tri.fq"
    _write_fq(fq, _sim_hifi_reads([c for h in haps for c in h], depth_per_hap=20.0, seed=3303))
    r1, r2 = _write_hic(tmp_path, haps, 3_000, seed=3303)

    h1, h2, hdir = tmp_path / "h1.fa", tmp_path / "h2.fa", tmp_path / "haps"
    res = assemble(fq, tmp_path / "a.fa", hic1=r1, hic2=r2, out_hap1=h1, out_hap2=h2, haplotypes_dir=hdir, threads=4)
    err = capsys.readouterr().err
    assert res.inferred_ploidy == 3 and res.haplotype_paths == tuple(hdir / f"hap{i}.fa" for i in (1, 2, 3))
    assert h1.read_bytes() == (hdir / "hap1.fa").read_bytes() and h2.read_bytes() == (hdir / "hap2.fa").read_bytes()
    assert "[CARINA-HIC-PHASE]" not in err

    # A graph of one haplotype has its contigs when it is the only haplotype output, too.
    g1 = tmp_path / "h1.gfa"
    assemble(fq, tmp_path / "b.fa", hic1=r1, hic2=r2, out_gfa_hap1=g1, threads=4, quiet=True)
    segments = [tuple(ln.split("\t")[1:3]) for ln in g1.read_text().splitlines() if ln.startswith("S\t")]
    assert segments == _read_fasta(h1)


@pytest.mark.parametrize("reads", ["noise", "empty"])
def test_haplotypes_dir_that_cannot_be_written_is_an_error_without_contigs(tmp_path: Path, reads: str) -> None:
    rng = random.Random(77)
    fq = tmp_path / "r.fq"
    _write_fq(fq, ["".join(rng.choice("ACGT") for _ in range(4_000)) for _ in range(60 if reads == "noise" else 0)])

    def run(hdir: Path) -> tuple[subprocess.CompletedProcess[str], dict[str, object]]:
        stats = tmp_path / "s.json"
        p = subprocess.run([str(find_or_build_core()), "--reads", str(fq), "--out", str(tmp_path / "o.fa"), "--stats", str(stats),
                            "--haplotypes-dir", str(hdir), "--threads", "4"], capture_output=True, text=True, check=False)
        return p, json.loads(stats.read_text()) if p.returncode == 0 else {}

    good = tmp_path / "good" / "haps"
    p, st = run(good)
    assert p.returncode == 0, p.stderr
    assert st["n_contigs"] == 0 and st["inferred_ploidy"] == 0
    assert good.is_dir() and not list(good.iterdir())

    file = tmp_path / "file"
    file.write_text("kept")
    read_only = tmp_path / "read_only"
    read_only.mkdir()
    read_only.chmod(0o555)
    bad = [file, file / "haps"]
    if not os.access(read_only, os.W_OK):  # root writes there all the same
        bad += [read_only, read_only / "haps"]
    try:
        for hdir in bad:
            p, _ = run(hdir)
            assert p.returncode == 2 and "[ERROR]" in p.stderr, (hdir, p.returncode, p.stderr[-500:])
    finally:
        read_only.chmod(0o755)
    assert file.read_text() == "kept"


def test_reused_haplotypes_dir_holds_this_run_only(tmp_path: Path) -> None:
    """2n, then 1n, into one directory: no haplotype of the first run is left or listed, and other files stay."""
    haps = [h[0] for h in _two_chromosomes(2, seed=2404)]
    hdir = tmp_path / "haps"
    for n in (2, 1):
        fq = tmp_path / f"{n}.fq"
        _write_fq(fq, _sim_hifi_reads(haps[:n], depth_per_hap=20.0, seed=2404))
        res = assemble(fq, tmp_path / f"{n}.fa", haplotypes_dir=hdir, threads=4, quiet=True)
        assert res.inferred_ploidy == n
        assert res.haplotype_paths == tuple(hdir / f"hap{i}.fa" for i in range(1, n + 1))
        others = {"hap1.fa.fai", "hap2.bed", "haplotypes.fa", "hap_x.fa", "my_hap2.fa"}
        assert {p.name for p in hdir.iterdir()} == {p.name for p in res.haplotype_paths} | (others if n == 1 else set())
        if n == 2:
            for name in others | {"hap3.fa", "hap10.fa.gz"}:
                (hdir / name).write_text("before")

    res = assemble(tmp_path / "1.fq", tmp_path / "1.fa.gz", haplotypes_dir=hdir, threads=4, quiet=True)
    assert res.haplotype_paths == (hdir / "hap1.fa.gz",) and res.haplotype_paths[0].exists() and not (hdir / "hap1.fa").exists()

    # Hybrid short-reads-win fallback must fail closed when --haplotypes-dir is requested, leaving existing files untouched.
    rng_hyb = random.Random(2405)
    g_hyb = "".join(rng_hyb.choice("ACGT") for _ in range(36_000))
    r1_hyb, r2_hyb = [], []
    for _ in range(6_000):
        pos = rng_hyb.randrange(0, len(g_hyb) - 350)
        r1_hyb.append(g_hyb[pos:pos + 150])
        r2_hyb.append(g_hyb[pos + 200:pos + 350].translate(str.maketrans("ACGT", "TGCA"))[::-1])
    stray_long = "".join(rng_hyb.choice("ACGT") for _ in range(605))
    fq_hyb_l, fq_hyb_1, fq_hyb_2 = tmp_path / "hyb_l.fq", tmp_path / "hyb_1.fq", tmp_path / "hyb_2.fq"
    _write_fq(fq_hyb_l, [stray_long])
    _write_fq(fq_hyb_1, r1_hyb)
    _write_fq(fq_hyb_2, r2_hyb)
    p_hyb = subprocess.run(
        [str(find_or_build_core()), "--reads", f"{fq_hyb_l},{fq_hyb_1},{fq_hyb_2}",
         "--out", str(tmp_path / "hyb.fa"), "--haplotypes-dir", str(hdir), "--threads", "4"],
        capture_output=True, text=True, check=False,
    )
    assert p_hyb.returncode == 2 and "--haplotypes-dir" in p_hyb.stderr and "[ERROR]" in p_hyb.stderr, p_hyb.stderr[-500:]
    assert (hdir / "hap1.fa.gz").exists()
