"""Permanent regression tests for CARINA v1.6.1 hardening fixes (P0-1, P0-5, P1-3, P1-4, P2-3)."""
from __future__ import annotations

import gzip
import json
import random
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from carina import (
    CarinaAssembler,
    assemble,
    bethe_hessian_spectral_rank,
    bethe_hessian_spectral_rank_batch,
    evaluate_assembly_against_pbx,
    find_or_build_core,
)
from carina.cli import main as cli_main

_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_RC_TABLE)[::-1]


def _make_genome(length: int, seed: int, homopolymer_every: int = 0) -> str:
    rng = random.Random(seed)
    bases = list(rng.choices("ACGT", k=length))
    if homopolymer_every > 0:
        for at in range(400, length - 400, homopolymer_every):
            bases[at : at + 6] = [bases[at]] * 6
    return "".join(bases)


def _mutate_snp(seq: str, rate: float, seed: int) -> str:
    rng = random.Random(seed)
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    out = list(seq)
    for i, c in enumerate(out):
        if rng.random() < rate:
            out[i] = rng.choice(alts[c])
    return "".join(out)


def _write_fastq(path: Path, records: list[tuple[str, str, str]]) -> None:
    is_gz = str(path).lower().endswith(".gz")
    opener = (lambda p: gzip.open(p, "wt", encoding="utf-8")) if is_gz else (lambda p: p.open("w", encoding="utf-8"))
    with opener(path) as fh:
        for name, seq, qual in records:
            fh.write(f"@{name}\n{seq}\n+\n{qual}\n")


def _parse_fasta(text: str) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    cur = None
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        elif cur is not None:
            seqs[cur].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def _assert_real_gzip(path: Path) -> bytes:
    assert path.is_file(), f"Missing output file: {path}"
    raw = path.read_bytes()
    assert len(raw) >= 20, f"Too short to be a valid gzip stream ({len(raw)} B): {path}"
    assert raw[:2] == b"\x1f\x8b", f"Not RFC-1952 gzip magic ({raw[:16]!r}): {path}"
    return gzip.decompress(raw)


def _sim_hifi_diploid(length: int = 40000, rlen: int = 4000, depth: int = 24, seed: int = 1611) -> tuple[str, str, list[tuple[str, str, str]]]:
    rng = random.Random(seed)
    h1 = _make_genome(length, seed=seed + 1, homopolymer_every=36)
    h2 = _mutate_snp(h1, rate=0.012, seed=seed + 2)
    reads: list[tuple[str, str, str]] = []
    for hi, hap in enumerate((h1, h2), start=1):
        n_reads = max(20, (depth * length) // rlen)
        for ri in range(n_reads):
            at = rng.randrange(0, length - rlen + 1)
            seq = hap[at : at + rlen]
            seq = "".join(c if rng.random() > 0.0015 else rng.choice("ACGT") for c in seq)
            if rng.random() < 0.5:
                seq = _revcomp(seq)
            if ri % 17 == 0:
                seq = seq[:40] + "N" * 70 + seq[110:]
            reads.append((f"my_custom_read_{hi}_{ri}", seq, "I" * len(seq)))
    return h1, h2, reads


def test_p0_1_gfa_a_line_dna_coordinates_and_read_names(tmp_path: Path) -> None:
    """P0-1: GFA A lines use exact DNA-space coordinates covering full LN:i: and preserve input read names."""
    _, _, reads = _sim_hifi_diploid(length=40000, rlen=4000, depth=24, seed=1611)
    # Also add a 22 kb circular contig to test circular rotation + A-line wrap bounds.
    circ = _make_genome(22000, seed=1619, homopolymer_every=40)
    rng = random.Random(1620)
    for ri in range(110):
        at = rng.randrange(len(circ))
        seq = (circ + circ)[at : at + 4000]
        seq = "".join(c if rng.random() > 0.0015 else rng.choice("ACGT") for c in seq)
        if rng.random() < 0.5:
            seq = _revcomp(seq)
        reads.append((f"my_custom_read_circ_{ri}", seq, "I" * len(seq)))

    fq = tmp_path / "reads.fq.gz"
    _write_fastq(fq, [(f"{n} extra=1", s, q) for n, s, q in reads])

    out_fa = tmp_path / "all.fa"
    out_gfa = tmp_path / "all.gfa"
    out_h1_gfa = tmp_path / "h1.gfa"
    out_h2_gfa = tmp_path / "h2.gfa"
    assemble(
        fq,
        out_fa,
        out_gfa=out_gfa,
        out_gfa_hap1=out_h1_gfa,
        out_gfa_hap2=out_h2_gfa,
        threads=4,
        quiet=True,
    )

    by_name = {n: s for n, s, _ in reads}
    for gfa_path in (out_gfa, out_h1_gfa, out_h2_gfa):
        segs: dict[str, str] = {}
        circular: set[str] = set()
        aligns: list[tuple[str, int, str, str, int, int]] = []
        for ln in gfa_path.read_text(encoding="utf-8").splitlines():
            f = ln.split("\t")
            if f[0] == "S":
                segs[f[1]] = f[2]
            elif f[0] == "L" and f[1] == f[3]:
                circular.add(f[1])
            elif f[0] == "A":
                assert len(f) == 7
                aligns.append((f[1], int(f[2]), f[3], f[4], int(f[5]), int(f[6])))

        assert segs, f"No S segments in {gfa_path}"
        assert aligns, f"No A lines in {gfa_path}"

        cov_max: dict[str, int] = {k: 0 for k in segs}
        r_spans: list[int] = []
        for seg, pos, ori, rname, rbeg, rend in aligns:
            assert rname in by_name, f"Synthetic or unknown read name on A line: {rname}"
            assert not rname.startswith("read_"), f"Fake read_<idx> emitted: {rname}"
            assert ori in ("+", "-")
            sub = by_name[rname][rbeg:rend]
            assert len(sub) == rend - rbeg >= 605
            r_spans.append(len(sub))
            if ori == "-":
                sub = _revcomp(sub)
            cseq = segs[seg]
            clen = len(cseq)
            assert 0 <= pos < clen, (seg, pos, clen)
            if seg in circular:
                there = (cseq + cseq)[pos : pos + len(sub)]
            else:
                assert pos + len(sub) <= clen + 64, (seg, pos, len(sub), clen)
                there = cseq[pos : pos + len(sub)]
            assert len(there) >= int(0.95 * len(sub))
            same = sum(a == b for a, b in zip(sub, there))
            assert same >= 0.96 * len(there), (gfa_path.name, seg, pos, rname, same / max(1, len(there)))
            cov_max[seg] = max(cov_max[seg], min(clen, pos + len(sub)))

        # DNA-space read lengths (~4,000 bp, NOT ~2,950 RLE!)
        med_span = sorted(r_spans)[len(r_spans) // 2]
        assert med_span >= 3600, f"Median A-line read span looks RLE-shrunk: {med_span}"
        # Full DNA contig length covered (>= 95% of LN:i: on every >= 20 kb contig!)
        for seg, cseq in segs.items():
            if len(cseq) >= 20000:
                frac = cov_max[seg] / len(cseq)
                assert frac >= 0.95, f"{gfa_path.name} {seg}: A-line max end {cov_max[seg]} / {len(cseq)} ({frac:.3f})"


def test_p0_1_short_read_gfa_per_contig_depth(tmp_path: Path) -> None:
    """P0-1: Short-read GFA emits per-contig dp:f:, rd:i:, KC:i: distinguishing 10x plasmid from chromosome."""
    rng = random.Random(1625)
    chrom = _make_genome(45000, seed=1626)
    plasmid = _make_genome(5000, seed=1627)
    r1: list[tuple[str, str, str]] = []
    r2: list[tuple[str, str, str]] = []
    for genome, depth in ((chrom, 35), (plasmid, 350)):
        for _ in range((depth * len(genome)) // 300):
            at = rng.randrange(len(genome) - 380)
            frag = genome[at : at + 380]
            if rng.random() < 0.5:
                frag = _revcomp(frag)
            idx = len(r1)
            r1.append((f"pe_{idx}/1", frag[:150], "I" * 150))
            r2.append((f"pe_{idx}/2", _revcomp(frag[-150:]), "I" * 150))

    f1, f2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    _write_fastq(f1, r1)
    _write_fastq(f2, r2)
    gfa = tmp_path / "short.gfa.gz"
    rc = cli_main(["assemble", "-1", str(f1), "-2", str(f2), "-o", str(tmp_path / "short.fa"), "--gfa", str(gfa), "-t", "4", "--quiet"])
    assert rc == 0
    gfa_txt = _assert_real_gzip(gfa).decode("utf-8")
    dps_chrom, dps_plasmid = [], []
    for ln in gfa_txt.splitlines():
        f = ln.split("\t")
        if f[0] != "S" or len(f[2]) < 1500:
            continue
        tags = {t[:5]: float(t[5:]) for t in f[3:]}
        dp = tags["dp:f:"]
        assert abs(tags["rd:i:"] - dp) <= 0.5 + 1e-6
        assert abs(tags["KC:i:"] - dp * len(f[2])) <= 0.01 * len(f[2]) + 1.0
        probe = f[2][400:460]
        if probe in plasmid or probe in _revcomp(plasmid):
            dps_plasmid.append(dp)
        else:
            dps_chrom.append(dp)
    assert dps_chrom and dps_plasmid
    assert max(dps_plasmid) >= 5.0 * max(dps_chrom), (dps_chrom, dps_plasmid)


def test_p0_5_real_gfa_gz_compression_all_modes(tmp_path: Path) -> None:
    """P0-5: .gfa.gz / .GFA.GZ writes genuine RFC-1952 gzip across long-read, short-read, and empty modes."""
    # 1. Long-read all GFA flags (.gfa.gz + uppercase .GFA.GZ)
    rng = random.Random(1631)
    g = _make_genome(16000, seed=1632)
    reads = []
    for i in range(110):
        at = rng.randrange(len(g))
        s = (g + g)[at : at + 3000]
        reads.append((f"lr_{i}", s, "I" * len(s)))
    fq = tmp_path / "lr.fq"
    _write_fastq(fq, reads)
    lr_gfas = [
        tmp_path / "all.gfa.gz",
        tmp_path / "noseq.GFA.GZ",
        tmp_path / "h1.gfa.gz",
        tmp_path / "h2.GFA.GZ",
    ]
    assemble(
        fq,
        tmp_path / "lr.fa.gz",
        out_gfa=lr_gfas[0],
        out_gfa_noseq=lr_gfas[1],
        out_gfa_hap1=lr_gfas[2],
        out_gfa_hap2=lr_gfas[3],
        threads=2,
        quiet=True,
    )
    for gp in lr_gfas:
        txt = _assert_real_gzip(gp).decode("utf-8")
        assert txt.startswith("H\tVN:Z:1.0\n"), (gp, txt[:60])

    # 2. Short-read GFA flags
    sr1, sr2 = [], []
    sg = _make_genome(14000, seed=1633)
    for i in range(1600):
        at = rng.randrange(len(sg) - 350)
        frag = sg[at : at + 350]
        sr1.append((f"s{i}/1", frag[:150], "I" * 150))
        sr2.append((f"s{i}/2", _revcomp(frag[-150:]), "I" * 150))
    f1, f2 = tmp_path / "sr1.fq", tmp_path / "sr2.fq"
    _write_fastq(f1, sr1)
    _write_fastq(f2, sr2)
    sr_gfas = [
        tmp_path / "sr.gfa.gz",
        tmp_path / "sr.noseq.GFA.GZ",
        tmp_path / "sr.h1.gfa.gz",
        tmp_path / "sr.h2.gfa.gz",
    ]
    assemble(
        f1,
        tmp_path / "sr.fa.gz",
        reads2=f2,
        out_gfa=sr_gfas[0],
        out_gfa_noseq=sr_gfas[1],
        out_gfa_hap1=sr_gfas[2],
        out_gfa_hap2=sr_gfas[3],
        threads=2,
        quiet=True,
    )
    for gp in sr_gfas:
        txt = _assert_real_gzip(gp).decode("utf-8")
        assert txt.startswith("H\tVN:Z:1.0\n"), (gp, txt[:60])

    # 3. Empty input GFA
    empty_fq = tmp_path / "empty.fq"
    empty_fq.write_text("", encoding="utf-8")
    empty_gfa = tmp_path / "empty.gfa.gz"
    assemble(empty_fq, tmp_path / "empty.fa", out_gfa=empty_gfa, threads=2, quiet=True)
    assert _assert_real_gzip(empty_gfa).decode("utf-8") == "H\tVN:Z:1.0\n"


def test_p0_5_stdout_output_dash_and_dev_stdout(tmp_path: Path) -> None:
    """P0-5: -o - and -o /dev/stdout stream real FASTA to stdout, put JSON on stderr, and never create ./-."""
    rng = random.Random(1641)
    g = _make_genome(16000, seed=1642)
    reads = [(f"st_{i}", (g + g)[rng.randrange(len(g)) :][:3000], "I" * 3000) for i in range(110)]
    fq = tmp_path / "r.fq"
    _write_fastq(fq, reads)
    run_cwd = tmp_path / "cwd"
    run_cwd.mkdir()

    for target in ("-", "/dev/stdout"):
        p = subprocess.run(
            [sys.executable, "-m", "carina.cli", "assemble", "--reads", str(fq), "-o", target, "-t", "2", "--quiet"],
            cwd=str(run_cwd),
            capture_output=True,
            text=True,
            check=False,
            timeout=120,
        )
        assert p.returncode == 0, (target, p.stderr)
        assert not (run_cwd / "-").exists(), f"Literal '-' file created for -o {target}"
        fa = _parse_fasta(p.stdout)
        assert fa and sum(len(v) for v in fa.values()) >= 14000, (target, p.stdout[:200])
        meta = json.loads(p.stderr)
        assert meta["fasta"] == target and meta["n_contigs"] >= 1

    # Normal file output must keep JSON on stdout unchanged.
    normal_fa = tmp_path / "normal.fa"
    p_norm = subprocess.run(
        [sys.executable, "-m", "carina.cli", "assemble", "--reads", str(fq), "-o", str(normal_fa), "-t", "2", "--quiet"],
        cwd=str(run_cwd),
        capture_output=True,
        text=True,
        check=False,
        timeout=120,
    )
    assert p_norm.returncode == 0, p_norm.stderr
    norm_meta = json.loads(p_norm.stdout)
    assert norm_meta["fasta"] == str(normal_fa) and norm_meta["n_contigs"] >= 1


def test_p0_5_uppercase_fa_gz_haplotypes_dir(tmp_path: Path) -> None:
    """P0-5 / P1-4: --out upper.FA.GZ --haplotypes-dir haps writes real gzipped haps/hap1.fa.gz .. hapP.fa.gz."""
    _, _, reads = _sim_hifi_diploid(length=22000, rlen=3500, depth=22, seed=1651)
    fq = tmp_path / "dip.fq"
    _write_fastq(fq, reads)
    out_fa = tmp_path / "upper.FA.GZ"
    hdir = tmp_path / "haps"
    p = subprocess.run(
        [
            sys.executable, "-m", "carina.cli", "assemble",
            "--reads", str(fq), "--out", str(out_fa),
            "--haplotypes-dir", str(hdir), "-t", "2", "--quiet",
        ],
        capture_output=True,
        text=True,
        check=False,
        timeout=120,
    )
    assert p.returncode == 0, p.stderr
    payload = json.loads(p.stdout)
    assert payload["inferred_ploidy"] == 2
    assert payload["haplotypes_dir"] == str(hdir)
    assert len(payload["haplotype_paths"]) == 2
    _assert_real_gzip(out_fa)
    for hp in payload["haplotype_paths"]:
        assert hp.endswith(".fa.gz"), hp
        txt = _assert_real_gzip(Path(hp)).decode("utf-8")
        assert txt.startswith(">"), hp


def test_p1_3_upfront_validation_and_carina_core_help(tmp_path: Path) -> None:
    """P1-3 & P2-3: Fail closed upfront on dir outputs, bad yak, 0-byte .gz, non-IUPAC, threads<=0; --help rc=0."""
    fq = tmp_path / "tiny.fq"
    _write_fastq(fq, [("r0", "ACGT" * 200, "I" * 800)])
    existing_dir = tmp_path / "adir"
    existing_dir.mkdir()

    # 1. Output path pointing to existing directory -> immediate rc=2 / ValueError
    for flag in ("--out", "--primary", "--gfa", "--gfa-noseq", "--hap1", "--hap2"):
        out_arg = str(existing_dir) if flag == "--out" else str(tmp_path / "ok.fa")
        cmd = ["assemble", "--reads", str(fq), "--out", out_arg, "-t", "2", "--quiet"]
        if flag != "--out":
            cmd += [flag, str(existing_dir)]
        assert cli_main(cmd) == 2, f"Expected rc=2 for {flag} <dir>"

    core = str(find_or_build_core())
    p_dir = subprocess.run([core, "--reads", str(fq), "--out", str(existing_dir)], capture_output=True, text=True)
    assert p_dir.returncode == 2 and "[CARINA-EXT] Loaded" not in p_dir.stderr

    # 2. Missing or corrupt --hap1-yak / --hap2-yak -> upfront rc=2
    missing_y1, missing_y2 = tmp_path / "no1.yak", tmp_path / "no2.yak"
    assert cli_main(["assemble", "--reads", str(fq), "-o", str(tmp_path / "o.fa"), "--hap1-yak", str(missing_y1), "--hap2-yak", str(missing_y2)]) == 2
    bad_y1, bad_y2 = tmp_path / "bad1.yak", tmp_path / "bad2.yak"
    bad_y1.write_bytes(b"NOT_A_YAK_FILE_0123456789")
    bad_y2.write_bytes(b"NOT_A_YAK_FILE_0123456789")
    assert cli_main(["assemble", "--reads", str(fq), "-o", str(tmp_path / "o.fa"), "--hap1-yak", str(bad_y1), "--hap2-yak", str(bad_y2)]) == 2
    p_yak = subprocess.run([core, "--reads", str(fq), "--out", str(tmp_path / "o.fa"), "--hap1-yak", str(bad_y1), "--hap2-yak", str(bad_y2)], capture_output=True, text=True)
    assert p_yak.returncode == 2 and "[CARINA-EXT] Loaded" not in p_yak.stderr

    # 3. 0-byte .fq.gz and .fa.gz -> fail closed rc=2 (while valid 20-byte empty .fq.gz succeeds!)
    for name in ("zero.fq.gz", "zero.FA.GZ"):
        zp = tmp_path / name
        zp.write_bytes(b"")
        assert cli_main(["assemble", "--reads", str(zp), "-o", str(tmp_path / f"out_{name}.fa"), "-t", "2", "--quiet"]) == 2
    valid_empty_gz = tmp_path / "valid_empty.fq.gz"
    with gzip.open(valid_empty_gz, "wb"):
        pass
    assert cli_main(["assemble", "--reads", str(valid_empty_gz), "-o", str(tmp_path / "out_valid_empty.fa"), "-t", "2", "--quiet"]) == 0

    # 4. Non-IUPAC garbage bytes -> fail closed rc=2; standard IUPAC accepted
    bad_fq = tmp_path / "garbage.fq"
    _write_fastq(bad_fq, [("bad", "ACGT1234567890!@#$ACGT" * 40, "I" * (22 * 40))])
    assert cli_main(["assemble", "--reads", str(bad_fq), "-o", str(tmp_path / "bad_fq.fa"), "-t", "2", "--quiet"]) == 2

    bad_fa = tmp_path / "garbage.fa"
    bad_fa.write_text(">bad\nACGT1234!@#$\n", encoding="utf-8")
    assert cli_main(["assemble", "--reads", str(bad_fa), "-o", str(tmp_path / "bad_fa.fa"), "-t", "2", "--quiet"]) == 2

    iupac_fq = tmp_path / "iupac.fq"
    iupac_seq = "ACGTURYSWKMBDHVNacgturyswkmbdhvn" * 4
    _write_fastq(iupac_fq, [("ok_iupac", iupac_seq, "I" * len(iupac_seq))])
    assert cli_main(["assemble", "--reads", str(iupac_fq), "-o", str(tmp_path / "iupac.fa"), "-t", "2", "--quiet"]) == 0

    # 5. -t <= 0 / threads <= 0 -> rc=2 / ValueError
    for bad_t in (0, -3):
        with pytest.raises(ValueError):
            CarinaAssembler(threads=bad_t)
        assert cli_main(["assemble", "--reads", str(fq), "-o", str(tmp_path / "t.fa"), f"--threads={bad_t}"]) == 2
        p_cli = subprocess.run([sys.executable, "-m", "carina.cli", "assemble", "--reads", str(fq), "-o", str(tmp_path / "t.fa"), "-t", str(bad_t)], capture_output=True, text=True)
        assert p_cli.returncode == 2
        pt = subprocess.run([core, "--reads", str(fq), "--out", str(tmp_path / "t.fa"), "-t", str(bad_t)], capture_output=True, text=True)
        assert pt.returncode == 2

    # 6. carina_core --help / -h -> rc=0
    for hflag in ("--help", "-h"):
        ph = subprocess.run([core, hflag], capture_output=True, text=True)
        assert ph.returncode == 0 and "Usage:" in ph.stdout, (hflag, ph.returncode, ph.stdout, ph.stderr)


def test_p1_4_cli_help_json_schema_gpu_bethe_and_pbx_qc_validation(tmp_path: Path) -> None:
    """P1-4: Fix --primary help text, expose ploidy/haplotypes/checkpoint in CLI JSON, validate gpu_bethe & pbx_qc."""
    # 1. --primary help text must not say "(external-memory mode)"
    p_help = subprocess.run([sys.executable, "-m", "carina.cli", "assemble", "--help"], capture_output=True, text=True)
    assert p_help.returncode == 0
    for line in p_help.stdout.splitlines():
        if "--primary" in line:
            assert "external-memory mode" not in line, line

    # 2. CLI JSON stdout includes inferred_ploidy, haplotypes_dir, haplotype_paths, checkpoint_dir
    empty_fq = tmp_path / "empty.fq"
    empty_fq.write_text("", encoding="utf-8")
    ckpt = tmp_path / "ckpt"
    p_json = subprocess.run(
        [sys.executable, "-m", "carina.cli", "assemble", "--reads", str(empty_fq), "-o", str(tmp_path / "e.fa"), "--checkpoint-dir", str(ckpt), "-t", "1", "--quiet"],
        capture_output=True,
        text=True,
    )
    assert p_json.returncode == 0, p_json.stderr
    data = json.loads(p_json.stdout)
    for key in ("inferred_ploidy", "haplotypes_dir", "haplotype_paths", "checkpoint_dir"):
        assert key in data, (key, data.keys())
    assert data["checkpoint_dir"] == str(ckpt)

    # 3. gpu_bethe: reject Inf, NaN, asymmetric, non-square with ValueError and zero RuntimeWarning
    J_inf = np.array([[0.0, np.inf, 1.0, 1.0], [np.inf, 0.0, 1.0, 1.0], [1.0, 1.0, 0.0, 1.0], [1.0, 1.0, 1.0, 0.0]])
    J_nan = np.array([[0.0, np.nan, 1.0, 1.0], [np.nan, 0.0, 1.0, 1.0], [1.0, 1.0, 0.0, 1.0], [1.0, 1.0, 1.0, 0.0]])
    J_asym = np.array([[0.0, 1.0, -1.0, 0.0], [-1.0, 0.0, 0.0, 1.0], [-1.0, 0.0, 0.0, 1.0], [0.0, 1.0, 1.0, 0.0]])
    J_rect = np.zeros((3, 4))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for bad_J in (J_inf, J_nan, J_asym, J_rect):
            with pytest.raises(ValueError):
                bethe_hessian_spectral_rank(bad_J)
        for bad_batch in (J_inf[None, :, :], J_nan[None, :, :], J_asym[None, :, :]):
            with pytest.raises(ValueError):
                bethe_hessian_spectral_rank_batch(bad_batch, device="cpu")

    # 4. pbx_qc: reject NaN / Inf / out-of-range min_kmer_frac with ValueError
    dummy_fa = tmp_path / "asm.fa"
    dummy_fa.write_text(">c1\n" + "ACGT" * 20 + "\n", encoding="utf-8")
    dummy_pbx = tmp_path / "missing.pbx"
    for bad_frac in (float("nan"), float("inf"), float("-inf"), -0.1, 1.5, True):
        with pytest.raises(ValueError):
            evaluate_assembly_against_pbx(dummy_fa, dummy_pbx, min_kmer_frac=bad_frac)  # type: ignore[arg-type]
def test_cli_stdout_short_hap_yak_and_parent_peek_regressions(tmp_path):
    """Regression coverage for upfront stdout --pbx-qc checks, direct short-read stdout+haplotypes, printable YAK\\2 errors, and upfront parental peek."""
    core = str(find_or_build_core())

    def _w_fq(path: Path, recs: list[tuple[str, str, str]]) -> None:
        with path.open("w") as fh:
            for nm, seq, qual in recs:
                fh.write(f"@{nm}\n{seq}\n+\n{qual}\n")

    # 1. CLI: -o - and -o /dev/stdout with --pbx-qc (without --primary) fail upfront with 0 stdout bytes
    g = _make_genome(12000, 991)
    fq = tmp_path / "r.fq"
    _w_fq(fq, [(f"r{i}", g[(i * 100) % 9000:(i * 100) % 9000 + 3000], "I" * 3000) for i in range(60)])
    for out_spec in ("-", "/dev/stdout"):
        r_pbx = subprocess.run(
            [sys.executable, "-m", "carina.cli", "assemble", "--reads", str(fq), "-o", out_spec, "--pbx-qc", str(tmp_path / "missing.pbx"), "-t", "2", "--quiet"],
            capture_output=True, text=True,
        )
        assert r_pbx.returncode == 2
        assert r_pbx.stdout == "", f"Wrote stdout before failing ({out_spec}): {r_pbx.stdout[:120]}"
        assert "--pbx-qc" in r_pbx.stderr

    # 2. Direct carina_core short-read --out - and --out /dev/stdout with --hap1 (WITHOUT --tmp-dir) + 0-contig noise
    sg = _make_genome(16000, 992)
    r1 = tmp_path / "sr1.fq"
    r2 = tmp_path / "sr2.fq"
    recs1, recs2 = [], []
    rng = random.Random(992)
    for i in range(1800):
        st = rng.randrange(0, len(sg) - 420)
        recs1.append((f"sr{i}/1", sg[st:st + 150], "I" * 150))
        recs2.append((f"sr{i}/2", _revcomp(sg[st + 270:st + 420]), "I" * 150))
    _w_fq(r1, recs1)
    _w_fq(r2, recs2)
    for tag, out_spec in (("dash", "-"), ("devstdout", "/dev/stdout")):
        dh1 = tmp_path / f"direct_{tag}_h1.fa"
        r_sr = subprocess.run(
            [core, "--reads", str(r1), "--reads2", str(r2), "--out", out_spec, "--hap1", str(dh1), "--threads", "2"],
            capture_output=True, text=True, timeout=30,
        )
        assert r_sr.returncode == 0, (tag, r_sr.stderr)
        assert r_sr.stdout.startswith(">") and dh1.is_file() and dh1.read_text().startswith(">")

    # 2b. 0-contig pure-noise short reads with --out - --hap1 (without --tmp-dir) exits rc == 0 cleanly
    n1 = tmp_path / "noise1.fq"
    n2 = tmp_path / "noise2.fq"
    nrng = random.Random(993)
    _w_fq(n1, [(f"n{i}/1", "".join(nrng.choices("ACGT", k=150)), "I" * 150) for i in range(200)])
    _w_fq(n2, [(f"n{i}/2", "".join(nrng.choices("ACGT", k=150)), "I" * 150) for i in range(200)])
    nh1 = tmp_path / "noise_h1.fa"
    r_ns = subprocess.run(
        [core, "--reads", str(n1), "--reads2", str(n2), "--out", "-", "--hap1", str(nh1), "--threads", "2"],
        capture_output=True, text=True, timeout=30,
    )
    assert r_ns.returncode == 0, r_ns.stderr
    assert r_ns.stdout == "" and nh1.is_file()

    # 3. Printable YAK\2 in error message (no raw 0x02 STX control byte)
    bad_yak = tmp_path / "bad.yak"
    bad_yak.write_bytes(b"NOPE1234567890123456")
    r_yk = subprocess.run(
        [sys.executable, "-m", "carina.cli", "assemble", "--reads", str(fq), "--hap1-yak", str(bad_yak), "--hap2-yak", str(bad_yak), "-o", str(tmp_path / "yk.fa"), "-t", "2", "--quiet"],
        capture_output=True,
    )
    assert r_yk.returncode == 2
    assert b"\x02" not in r_yk.stderr and b"YAK\\2" in r_yk.stderr

    # 4. Upfront fail on 0-byte --maternal .fq.gz BEFORE loading proband reads
    zmat = tmp_path / "zero_mat.fq.gz"
    zmat.write_bytes(b"")
    r_mat = subprocess.run(
        [core, "--reads", str(fq), "--maternal", str(zmat), "--paternal", str(fq), "--out", str(tmp_path / "tm.fa"), "--tmp-dir", str(tmp_path / "mtmp"), "--threads", "2"],
        capture_output=True, text=True,
    )
    assert r_mat.returncode == 2
    assert "Loaded " not in r_mat.stderr
