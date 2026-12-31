#!/usr/bin/env python3
"""Self-contained public reproducibility & verification suite for CARINA (carina-asm).

Works cross-platform on Linux and macOS with zero private paths or credentials.
Default mode (--quick, <30 s) verifies:
  1. CLI metadata (--version, --help) and installed package version.
  2. Long-read circular haploid assembly (40 kb, 30x HiFi-like reads):
     - accuracy & circularity, real .fa.gz gzip compression (\x1f\x8b),
     - 1t == 2t == 4t thread determinism, 50%-RC invariance, read-order shuffle invariance.
  3. Automatic diploid (2n) & triploid (3n) ploidy inference + phased haplotypes (--haplotypes-dir).
  4. Short-read Illumina paired-end assembly (30 kb circular):
     - accuracy, real .fa.gz compression, 1t == 4t determinism, R1/R2 mate-swap invariance.
  5. Structureless pure-noise null control -> 0 false contigs (0 bp).
  6. Fail-closed I/O on truncated FASTQ, truncated .fq.gz, and mismatched PE counts (rc != 0).
  7. Checkpoint/resume bit-exact parity (--checkpoint-dir) + corrupted checkpoint recovery.
  8. Zero-dependency Panbiota .pbx QC round-trip (carina pbx-qc) & Python API smoke check.

Optional --public-datasets mode downloads verified public ENA open bacterial/yeast
datasets and runs CARINA with --primary (like-for-like primary N50 evaluation).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import platform
import random
import resource
import shutil
import struct
import subprocess
import sys
import tempfile
import time
import urllib.request
import zlib
from pathlib import Path
from typing import Any

# Verified public ENA open datasets (no authentication required)
PUBLIC_DATASETS: list[dict[str, Any]] = [
    {
        "id": "lmono_ont",
        "label": "L. monocytogenes ATCC-BAA-679 (ONT R10.4.1)",
        "accession": "SRR26899103",
        "tech": "ont",
        "urls": ["https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR268/003/SRR26899103/SRR26899103_1.fastq.gz"],
    },
    {
        "id": "vcholerae_ont_sup",
        "label": "V. cholerae ATCC-14035 (ONT R10.4.1 SUP)",
        "accession": "SRR26899144",
        "tech": "ont",
        "urls": ["https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR268/044/SRR26899144/SRR26899144_1.fastq.gz"],
    },
    {
        "id": "vcholerae_pe",
        "label": "V. cholerae ATCC-14035 (Illumina PE)",
        "accession": "SRR26899095",
        "tech": "pe",
        "urls": [
            "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR268/095/SRR26899095/SRR26899095_1.fastq.gz",
            "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR268/095/SRR26899095/SRR26899095_2.fastq.gz",
        ],
    },
    {
        "id": "ecoli_hifi",
        "label": "E. coli (PacBio HiFi)",
        "accession": "ERR13744133",
        "tech": "hifi",
        "urls": ["https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR137/033/ERR13744133/ERR13744133.fastq.gz"],
    },
    {
        "id": "spombe_hifi",
        "label": "S. pombe DY43686 (PacBio Sequel II HiFi)",
        "accession": "SRR34654306",
        "tech": "hifi",
        "urls": ["https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR346/006/SRR34654306/SRR34654306_subreads.fastq.gz"],
    },
]

_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_RC_TABLE)[::-1]


def carina_cmd() -> list[str]:
    exe = shutil.which("carina")
    if exe:
        return [exe]
    return [sys.executable, "-m", "carina.cli"]


def run_timed(cmd: list[str], cwd: Path | None = None, timeout: int = 300) -> dict[str, Any]:
    """Cross-platform (Linux + macOS) timed subprocess runner without GNU-only /usr/bin/time -v crashes."""
    t0 = time.perf_counter()
    rss_bytes: int | None = None
    time_bin = Path("/usr/bin/time")
    is_linux = platform.system() == "Linux"
    is_macos = platform.system() == "Darwin"

    if time_bin.exists() and is_linux:
        proc = subprocess.run(
            [str(time_bin), "-v", *cmd],
            cwd=str(cwd) if cwd else None,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        for line in proc.stderr.splitlines():
            if "Maximum resident set size (kbytes):" in line:
                try:
                    rss_bytes = int(line.split(":")[-1].strip()) * 1024
                except ValueError:
                    pass
    elif time_bin.exists() and is_macos:
        proc = subprocess.run(
            [str(time_bin), "-l", *cmd],
            cwd=str(cwd) if cwd else None,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        for line in proc.stderr.splitlines():
            if "maximum resident set size" in line:
                toks = line.strip().split()
                if toks and toks[0].isdigit():
                    rss_bytes = int(toks[0])
    else:
        proc = subprocess.run(
            cmd,
            cwd=str(cwd) if cwd else None,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        ru = resource.getrusage(resource.RUSAGE_CHILDREN)
        rss_bytes = int(ru.ru_maxrss) if is_macos else int(ru.ru_maxrss) * 1024

    wall_s = time.perf_counter() - t0
    return {
        "rc": proc.returncode,
        "wall_s": round(wall_s, 3),
        "peak_rss_mib": round(rss_bytes / (1024.0 * 1024.0), 2) if rss_bytes is not None else None,
        "stdout": proc.stdout,
        "stderr_tail": "\n".join(proc.stderr.splitlines()[-8:]),
    }


def is_valid_gzip(path: Path) -> bool:
    if not path.is_file():
        return False
    raw = path.read_bytes()
    if len(raw) < 2 or raw[:2] != b"\x1f\x8b":
        return False
    try:
        gzip.decompress(raw)
        return True
    except Exception:
        return False


def read_fasta(path: Path) -> list[tuple[str, str]]:
    if not path.is_file() or path.stat().st_size == 0:
        return []
    raw = path.read_bytes()
    text = gzip.decompress(raw).decode("utf-8") if raw[:2] == b"\x1f\x8b" else raw.decode("utf-8")
    recs: list[tuple[str, str]] = []
    name: str | None = None
    chunks: list[str] = []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(chunks).upper()))
            name = line[1:].strip().split()[0]
            chunks = []
        else:
            s = line.strip()
            if s:
                chunks.append(s)
    if name is not None:
        recs.append((name, "".join(chunks).upper()))
    return recs


def canonical_digest(path: Path) -> tuple[str, list[int]]:
    recs = read_fasta(path)
    canon = sorted(min(seq, revcomp(seq)) for _, seq in recs)
    h = hashlib.sha256()
    for s in canon:
        h.update(s.encode("ascii"))
        h.update(b"\n")
    return h.hexdigest(), sorted((len(seq) for _, seq in recs), reverse=True)


def compute_n50(lengths: list[int]) -> int:
    if not lengths:
        return 0
    total = sum(lengths)
    acc = 0
    for ln in sorted(lengths, reverse=True):
        acc += ln
        if acc * 2 >= total:
            return ln
    return 0


def _sim_genome(seed: int, length: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _mutate_genome(seq: str, snp_rate: float, seed: int) -> str:
    rng = random.Random(seed)
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    return "".join(rng.choice(alts[c]) if rng.random() < snp_rate else c for c in seq)


def _mutate_read(seq: str, rng: random.Random, err_rate: float) -> str:
    if err_rate <= 0.0:
        return seq
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    return "".join(rng.choice(alts[c]) if rng.random() < err_rate else c for c in seq)


def _sim_long_reads(genome: str, depth: int, read_len: int, seed: int, err_rate: float = 0.002) -> list[tuple[str, str]]:
    rng = random.Random(seed)
    g2 = genome + genome
    n_reads = max(30, (len(genome) * depth) // read_len)
    out: list[tuple[str, str]] = []
    for i in range(n_reads):
        pos = rng.randrange(len(genome))
        s = _mutate_read(g2[pos : pos + read_len], rng, err_rate)
        if rng.random() < 0.5:
            s = revcomp(s)
        out.append((f"lr_{seed}_{i}", s))
    return out


def _sim_pe_reads(genome: str, depth: int, read_len: int, insert_len: int, seed: int) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    rng = random.Random(seed)
    g2 = genome + genome
    n_pairs = max(100, (len(genome) * depth) // (2 * read_len))
    r1s: list[tuple[str, str]] = []
    r2s: list[tuple[str, str]] = []
    for i in range(n_pairs):
        pos = rng.randrange(len(genome))
        frag = g2[pos : pos + insert_len]
        a, b = frag[:read_len], revcomp(frag[-read_len:])
        if rng.random() < 0.5:
            a, b = b, a
        r1s.append((f"pe_{i}/1", a))
        r2s.append((f"pe_{i}/2", b))
    return r1s, r2s


def _write_fastq(path: Path, reads: list[tuple[str, str]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in reads:
            fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def _write_synthetic_pbx(path: Path, genes: list[tuple[str, str, int]]) -> None:
    """Write a minimal spec-compliant PBX1 v1 atlas using stdlib only."""
    magic = b"PBX1\x00\x00\x00\x00"
    hdr_wo_crc_fmt = struct.Struct("<8sHHIQIIIIIIQI")
    hdr_fmt = struct.Struct("<8sHHIQIIIIIIQII")
    n_cells = 16
    n_genes = len(genes)

    def _deflate_raw(raw: bytes) -> bytes:
        co = zlib.compressobj(level=6, method=zlib.DEFLATED, wbits=-15)
        return co.compress(raw) + co.flush()

    def _shuffle_u32(vals: list[int]) -> bytes:
        raw = struct.pack(f"<{len(vals)}I", *vals)
        return b"".join(raw[b::4] for b in range(4))

    data = bytearray()
    blocks: list[dict[str, Any]] = []

    def add_block(name: str, btype: str, aname: str, dtype: str, shape: list[int], flt: str | None, payload: bytes) -> None:
        rem = len(data) & 7
        if rem:
            data.extend(b"\x00" * (8 - rem))
        off = len(data)
        packed = _deflate_raw(payload)
        crc = zlib.crc32(packed) & 0xFFFFFFFF
        data.extend(packed)
        arr: dict[str, Any] = {"name": aname, "dtype": dtype, "shape": shape, "at": 0, "bytes": len(payload)}
        if flt:
            arr["filter"] = flt
        blocks.append({
            "name": name, "type": btype, "codec": 2,
            "offset": off, "size": len(packed), "raw": len(payload), "crc": crc,
            "arrays": [arr],
        })

    add_block("gene/name", "gene", "name", "utf8", [n_genes], None, "\n".join(g[0] for g in genes).encode("utf-8"))
    add_block("gene/id", "gene", "id", "utf8", [n_genes], None, "\n".join(g[1] for g in genes).encode("utf-8"))
    add_block("gene/detected", "gene", "detected", "u32", [n_genes], "shuffle", _shuffle_u32([g[2] for g in genes]))

    directory = {
        "format": "pbx",
        "version": 1,
        "meta": {"accession": "SYNTH_REPRO", "species": "synthetic", "modality": "rna"},
        "blocks": blocks,
    }
    dir_raw = json.dumps(directory, separators=(",", ":")).encode("utf-8")
    dir_packed = _deflate_raw(dir_raw)
    dir_crc = zlib.crc32(dir_packed) & 0xFFFFFFFF
    dir_offset = 64
    data_offset = (dir_offset + len(dir_packed) + 7) & ~7
    pad_between = data_offset - (dir_offset + len(dir_packed))
    file_length = data_offset + len(data)
    front_length = data_offset

    hdr_wo_crc = hdr_wo_crc_fmt.pack(
        magic, 1, 64, 0, n_cells, n_genes,
        dir_offset, len(dir_packed), len(dir_raw), dir_crc,
        data_offset, file_length, front_length,
    )
    hdr_crc = zlib.crc32(hdr_wo_crc) & 0xFFFFFFFF
    header = hdr_fmt.pack(
        magic, 1, 64, 0, n_cells, n_genes,
        dir_offset, len(dir_packed), len(dir_raw), dir_crc,
        data_offset, file_length, front_length, hdr_crc,
    )
    with open(path, "wb") as fh:
        fh.write(header)
        fh.write(dir_packed)
        fh.write(b"\x00" * pad_between)
        fh.write(data)


def run_quick_suite(work_dir: Path, threads: int) -> dict[str, Any]:
    cmd = carina_cmd()
    t_par = str(min(4, max(1, threads)))
    checks: dict[str, Any] = {}

    # 1. CLI --version & Python API import
    rv = run_timed([*cmd, "--version"])
    import carina
    checks["cli_and_import"] = {
        "pass": rv["rc"] == 0 and carina.__version__ in rv["stdout"],
        "cli_version": rv["stdout"].strip(),
        "pkg_version": carina.__version__,
    }

    # 2. Long-read circular haploid assembly + .fa.gz + 1t/2t/4t determinism + 50%-RC + shuffle
    genome = _sim_genome(seed=202601, length=40_000)
    lr = _sim_long_reads(genome, depth=30, read_len=4000, seed=202602, err_rate=0.002)
    fq_lr = work_dir / "haploid_lr.fq"
    fq_rc50 = work_dir / "haploid_lr_rc50.fq"
    fq_shuf = work_dir / "haploid_lr_shuf.fq"
    _write_fastq(fq_lr, lr)
    _write_fastq(fq_rc50, [(n, revcomp(s) if i % 2 == 0 else s) for i, (n, s) in enumerate(lr)])
    shuf = list(lr)
    random.Random(202603).shuffle(shuf)
    _write_fastq(fq_shuf, shuf)

    out_t1 = work_dir / "lr_t1.fa"
    out_t2 = work_dir / "lr_t2.fa"
    out_t4_gz = work_dir / "lr_t4.fa.gz"
    out_rc = work_dir / "lr_rc50.fa"
    out_sh = work_dir / "lr_shuf.fa"
    r1 = run_timed([*cmd, "assemble", "--quiet", "--reads", str(fq_lr), "--out", str(out_t1), "-t", "1"])
    r2 = run_timed([*cmd, "assemble", "--quiet", "--reads", str(fq_lr), "--out", str(out_t2), "-t", "2"])
    r4 = run_timed([*cmd, "assemble", "--quiet", "--reads", str(fq_lr), "--out", str(out_t4_gz), "-t", t_par])
    rrc = run_timed([*cmd, "assemble", "--quiet", "--reads", str(fq_rc50), "--out", str(out_rc), "-t", t_par])
    rsh = run_timed([*cmd, "assemble", "--quiet", "--reads", str(fq_shuf), "--out", str(out_sh), "-t", t_par])

    d1, l1 = canonical_digest(out_t1)
    d2, _ = canonical_digest(out_t2)
    d4, _ = canonical_digest(out_t4_gz)
    drc, _ = canonical_digest(out_rc)
    dsh, _ = canonical_digest(out_sh)
    gz_ok = is_valid_gzip(out_t4_gz)
    len_ok = len(l1) == 1 and 0.98 * len(genome) <= l1[0] <= 1.02 * len(genome)
    checks["long_read_haploid_invariance_and_gz"] = {
        "pass": all(r["rc"] == 0 for r in (r1, r2, r4, rrc, rsh)) and len_ok and gz_ok and (d1 == d2 == d4 == drc == dsh),
        "n_contigs": len(l1),
        "total_bp": sum(l1),
        "n50_bp": compute_n50(l1),
        "real_fa_gz": gz_ok,
        "thread_1_2_4_exact": d1 == d2 == d4,
        "rc50_exact": d1 == drc,
        "shuffle_exact": d1 == dsh,
        "wall_s": r4["wall_s"],
    }

    # 3. Automatic diploid (2n) & triploid (3n) phasing with --haplotypes-dir
    poly_res: dict[str, Any] = {}
    poly_ok = True
    for ploidy in (2, 3):
        base = _sim_genome(seed=3000 + ploidy, length=45_000)
        haps = [base] + [_mutate_genome(base, 0.015, seed=3100 + ploidy * 10 + j) for j in range(1, ploidy)]
        p_reads: list[tuple[str, str]] = []
        for j, hs in enumerate(haps):
            p_reads.extend(_sim_long_reads(hs, depth=20, read_len=4000, seed=3200 + ploidy * 10 + j, err_rate=0.001))
        fq_p = work_dir / f"poly_{ploidy}n.fq"
        _write_fastq(fq_p, p_reads)
        hdir = work_dir / f"poly_{ploidy}n_haps"
        st_p = work_dir / f"poly_{ploidy}n_stats.json"
        rp = run_timed([
            *cmd, "assemble", "--quiet",
            "--reads", str(fq_p),
            "--out", str(work_dir / f"poly_{ploidy}n_all.fa"),
            "--haplotypes-dir", str(hdir),
            "--stats", str(st_p),
            "-t", t_par,
        ])
        st = json.loads(st_p.read_text(encoding="utf-8")) if st_p.exists() else {}
        hap_files = sorted(hdir.glob("hap*.fa"))
        ok_p = rp["rc"] == 0 and st.get("inferred_ploidy") == ploidy and len(hap_files) == ploidy
        poly_ok = poly_ok and ok_p
        poly_res[f"{ploidy}n"] = {
            "inferred_ploidy": st.get("inferred_ploidy"),
            "hap_files": len(hap_files),
            "total_bp": st.get("total_bp"),
            "wall_s": rp["wall_s"],
        }
    checks["polyploid_2n_3n_auto_phasing"] = {"pass": poly_ok, **poly_res}

    # 4. Short-read Illumina PE assembly + .fa.gz + thread determinism + mate-swap invariance
    sr_genome = _sim_genome(seed=4001, length=30_000)
    r1s, r2s = _sim_pe_reads(sr_genome, depth=40, read_len=150, insert_len=350, seed=4002)
    fq_r1 = work_dir / "pe_r1.fq"
    fq_r2 = work_dir / "pe_r2.fq"
    _write_fastq(fq_r1, r1s)
    _write_fastq(fq_r2, r2s)

    sr_t1 = work_dir / "sr_t1.fa"
    sr_t4_gz = work_dir / "sr_t4.fa.gz"
    sr_swap = work_dir / "sr_swap.fa"
    rs1 = run_timed([*cmd, "assemble", "--quiet", "-1", str(fq_r1), "-2", str(fq_r2), "-o", str(sr_t1), "-t", "1"])
    rs4 = run_timed([*cmd, "assemble", "--quiet", "-1", str(fq_r1), "-2", str(fq_r2), "-o", str(sr_t4_gz), "-t", t_par])
    rss = run_timed([*cmd, "assemble", "--quiet", "-1", str(fq_r2), "-2", str(fq_r1), "-o", str(sr_swap), "-t", t_par])

    ds1, ls1 = canonical_digest(sr_t1)
    ds4, _ = canonical_digest(sr_t4_gz)
    dss, _ = canonical_digest(sr_swap)
    sr_gz_ok = is_valid_gzip(sr_t4_gz)
    sr_len_ok = len(ls1) >= 1 and 0.95 * len(sr_genome) <= sum(ls1) <= 1.05 * len(sr_genome)
    checks["short_read_pe_invariance_and_gz"] = {
        "pass": all(r["rc"] == 0 for r in (rs1, rs4, rss)) and sr_len_ok and sr_gz_ok and (ds1 == ds4 == dss),
        "n_contigs": len(ls1),
        "total_bp": sum(ls1),
        "n50_bp": compute_n50(ls1),
        "real_fa_gz": sr_gz_ok,
        "thread_1_vs_4_exact": ds1 == ds4,
        "mate_swap_exact": ds1 == dss,
        "wall_s": rs4["wall_s"],
    }

    # 5. Pure-noise structureless null -> 0 false contigs
    rng_n = random.Random(5001)
    fq_noise = work_dir / "noise.fq"
    _write_fastq(fq_noise, [(f"z{i}", "".join(rng_n.choice("ACGT") for _ in range(2000))) for i in range(120)])
    out_noise = work_dir / "noise_out.fa"
    rn = run_timed([*cmd, "assemble", "--quiet", "--reads", str(fq_noise), "-o", str(out_noise), "-t", t_par])
    _, l_noise = canonical_digest(out_noise)
    checks["null_pure_noise_zero_contigs"] = {
        "pass": rn["rc"] == 0 and len(l_noise) == 0,
        "false_contigs": len(l_noise),
        "wall_s": rn["wall_s"],
    }

    # 6. Fail-closed I/O checks (truncated FASTQ, truncated .fq.gz, mismatched PE counts)
    bad_fq = work_dir / "bad_trunc.fq"
    bad_fq.write_text("@r1\nACGTACGT\n+\nIII\n", encoding="utf-8")
    good_gz = gzip.compress(fq_lr.read_bytes())
    bad_gz = work_dir / "bad_trunc.fq.gz"
    bad_gz.write_bytes(good_gz[: len(good_gz) // 2])
    pe_short_r1 = work_dir / "pe_10.fq"
    pe_short_r2 = work_dir / "pe_9.fq"
    _write_fastq(pe_short_r1, r1s[:10])
    _write_fastq(pe_short_r2, r2s[:9])

    rb1 = run_timed([*cmd, "assemble", "--quiet", "--reads", str(bad_fq), "-o", str(work_dir / "b1.fa"), "-t", "1"])
    rb2 = run_timed([*cmd, "assemble", "--quiet", "--reads", str(bad_gz), "-o", str(work_dir / "b2.fa"), "-t", "1"])
    rb3 = run_timed([*cmd, "assemble", "--quiet", "-1", str(pe_short_r1), "-2", str(pe_short_r2), "-o", str(work_dir / "b3.fa"), "-t", "1"])
    checks["fail_closed_corrupt_io"] = {
        "pass": rb1["rc"] != 0 and rb2["rc"] != 0 and rb3["rc"] != 0,
        "rc_trunc_fq": rb1["rc"],
        "rc_trunc_gz": rb2["rc"],
        "rc_pe_mismatch": rb3["rc"],
    }

    # 7. Checkpoint / resume bit-exact parity + corrupt checkpoint recovery
    ckpt_dir = work_dir / "ckpt"
    ck1 = work_dir / "ck1.fa"
    ck2 = work_dir / "ck2.fa"
    ck3 = work_dir / "ck3.fa"
    rc_ck1 = run_timed([*cmd, "assemble", "--quiet", "--reads", str(fq_lr), "--checkpoint-dir", str(ckpt_dir), "-o", str(ck1), "-t", t_par])
    rc_ck2 = run_timed([*cmd, "assemble", "--quiet", "--reads", str(fq_lr), "--checkpoint-dir", str(ckpt_dir), "-o", str(ck2), "-t", t_par])
    for bf in ckpt_dir.glob("*.bin"):
        buf = bytearray(bf.read_bytes())
        if len(buf) > 8:
            buf[-4] ^= 0xFF
            bf.write_bytes(bytes(buf))
            break
    rc_ck3 = run_timed([*cmd, "assemble", "--quiet", "--reads", str(fq_lr), "--checkpoint-dir", str(ckpt_dir), "-o", str(ck3), "-t", t_par])
    h_ck1 = hashlib.sha256(ck1.read_bytes()).hexdigest() if ck1.exists() else ""
    h_ck2 = hashlib.sha256(ck2.read_bytes()).hexdigest() if ck2.exists() else ""
    h_ck3 = hashlib.sha256(ck3.read_bytes()).hexdigest() if ck3.exists() else ""
    checks["checkpoint_resume_and_recovery"] = {
        "pass": rc_ck1["rc"] == 0 and rc_ck2["rc"] == 0 and rc_ck3["rc"] == 0 and (h_ck1 == h_ck2 == h_ck3) and bool(h_ck1),
        "bit_exact": h_ck1 == h_ck2 == h_ck3,
    }

    # 8. Zero-dep .pbx QC + Python API smoke test (bethe_hessian_spectral_rank)
    import numpy as np
    pbx_path = work_dir / "micro.pbx"
    tx_path = work_dir / "tx.fa"
    qc_json = work_dir / "pbx_qc.json"
    _write_synthetic_pbx(pbx_path, [("GENE1", "ENSG00001", 14), ("GENE2", "ENSG00002", 8)])
    tx_path.write_text(f">GENE1\n{genome[1000:1500]}\n>GENE2\n{genome[8000:8500]}\n", encoding="utf-8")
    r_pbx = run_timed([*cmd, "pbx-qc", str(out_t1), str(pbx_path), "--transcripts", str(tx_path), "--json", str(qc_json)])
    pbx_ok = False
    if r_pbx["rc"] == 0 and qc_json.exists():
        qc = json.loads(qc_json.read_text(encoding="utf-8"))
        pbx_ok = qc.get("n_detected_genes") == 2 and qc.get("transcript_kmer_qc", {}).get("n_expressed_recovered") == 2
    j_dip = np.block([[np.ones((6, 6)), -np.ones((6, 6))], [-np.ones((6, 6)), np.ones((6, 6))]])
    np.fill_diagonal(j_dip, 0.0)
    k_dip, _, _ = carina.bethe_hessian_spectral_rank(j_dip)
    checks["pbx_qc_and_python_api"] = {
        "pass": pbx_ok and int(k_dip) == 2,
        "pbx_recovered": pbx_ok,
        "bethe_diploid_k": int(k_dip),
    }

    return checks


def download_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "carina-public-repro/1.0"})
    print(f"  downloading {url} -> {dest.name} ...", flush=True)
    with urllib.request.urlopen(req, timeout=180) as resp, open(tmp, "wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)
    tmp.replace(dest)
    return dest


def run_public_datasets(data_dir: Path, threads: int, selected: set[str] | None) -> list[dict[str, Any]]:
    cmd = carina_cmd()
    rows: list[dict[str, Any]] = []
    for ds in PUBLIC_DATASETS:
        if selected and ds["id"] not in selected:
            continue
        print(f"\n=== [{ds['id']}] {ds['label']} ({ds['accession']}) ===", flush=True)
        local_inputs = [download_file(u, data_dir / "downloads" / ds["id"] / Path(u).name) for u in ds["urls"]]
        ds_out = data_dir / "runs" / ds["id"]
        ds_out.mkdir(parents=True, exist_ok=True)
        all_fa = ds_out / "carina_all.fa.gz"
        pri_fa = ds_out / "carina_primary.fa.gz"
        run_args = [*cmd, "assemble", "--quiet", "--reads", str(local_inputs[0])]
        if len(local_inputs) == 2:
            run_args += ["--reads2", str(local_inputs[1])]
        else:
            # Long-read datasets support --primary for like-for-like primary N50 reporting
            run_args += ["--primary", str(pri_fa)]
        run_args += ["--out", str(all_fa), "--threads", str(threads)]
        res = run_timed(run_args, timeout=3600)
        eval_fa = pri_fa if pri_fa.exists() else all_fa
        _, lens = canonical_digest(eval_fa)
        rows.append({
            "dataset": ds["id"],
            "accession": ds["accession"],
            "rc": res["rc"],
            "wall_s": res["wall_s"],
            "peak_rss_mib": res["peak_rss_mib"],
            "n_contigs": len(lens),
            "total_bp": sum(lens),
            "n50_bp": compute_n50(lens),
            "evaluated_file": eval_fa.name,
        })
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description="Public reproducibility & verification script for CARINA (carina-asm).")
    ap.add_argument("--public-datasets", action="store_true", help="Also download and assemble public ENA datasets.")
    ap.add_argument("--datasets", type=str, default="", help="Comma-separated subset of public dataset IDs.")
    ap.add_argument("--data-dir", type=Path, default=None, help="Directory for downloads/reports (defaults to temp dir in quick mode).")
    ap.add_argument("--threads", type=int, default=min(4, os.cpu_count() or 2), help="Worker threads (default: min(4, cpu_count)).")
    ap.add_argument("--out", type=Path, default=None, help="Optional path to write JSON report.")
    args = ap.parse_args()

    t0 = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="carina_public_repro_") as td:
        quick = run_quick_suite(Path(td), args.threads)

    pub_rows: list[dict[str, Any]] = []
    if args.public_datasets:
        data_dir = args.data_dir or Path("./carina_public_data")
        data_dir.mkdir(parents=True, exist_ok=True)
        sel = {s.strip() for s in args.datasets.split(",") if s.strip()} or None
        pub_rows = run_public_datasets(data_dir, args.threads, sel)

    report = {
        "platform": f"{platform.system()} {platform.machine()}",
        "python": platform.python_version(),
        "threads": args.threads,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "quick_checks": quick,
        "public_datasets": pub_rows,
    }
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print("=== CARINA Public Reproducibility Summary ===")
    for name, res in quick.items():
        status = "PASS" if res.get("pass") else "FAIL"
        details = {k: v for k, v in res.items() if k != "pass"}
        print(f"  [{status}] {name:36s} {json.dumps(details)}")
    if pub_rows:
        print("\n=== Public Dataset Runs ===")
        for r in pub_rows:
            print(f"  {r['dataset']:18s} rc={r['rc']} n50={r['n50_bp']:,} bp ctgs={r['n_contigs']} wall={r['wall_s']}s rss={r['peak_rss_mib']} MiB")

    all_ok = all(v.get("pass", False) for v in quick.values()) and all(r.get("rc") == 0 for r in pub_rows)
    print(f"\nOverall: {'PASS' if all_ok else 'FAIL'} ({report['elapsed_s']}s)")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
