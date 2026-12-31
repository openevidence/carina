#!/usr/bin/env python3
"""Self-contained public reproducibility script for CARINA (carina-asm).

Modes:
  python3 benchmarks/reproduce.py --quick
      Fast (<60 s) self-contained verification of all 5 negative-control &
      invariance classes, synthetic accuracy, fail-closed I/O, and .pbx QC.

  python3 benchmarks/reproduce.py --all --data-dir ./data
      Downloads public ENA/PacBio open datasets, runs CARINA plus any installed
      incumbents (hifiasm, flye, spades.py), runs all 5 null classes, and writes
      a JSON report and side-by-side summary table.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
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


# Public ENA / PacBio / HPRC open datasets (no authentication required)
PUBLIC_DATASETS: list[dict[str, Any]] = [
    {
        "id": "lmono_ont",
        "label": "L. monocytogenes (ONT R10.4.1)",
        "tech": "ont",
        "accession": "SRR26899103",
        "urls": ["http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR268/003/SRR26899103/SRR26899103_1.fastq.gz"],
        "incumbent": "flye",
        "genome_size": "3m",
    },
    {
        "id": "ecoli_ont",
        "label": "E. coli (ONT R10.4)",
        "tech": "ont",
        "accession": "ERR8958471",
        "urls": ["http://ftp.sra.ebi.ac.uk/vol1/fastq/ERR895/001/ERR8958471/ERR8958471.fastq.gz"],
        "incumbent": "flye",
        "genome_size": "5m",
    },
    {
        "id": "ecoli_hifi",
        "label": "E. coli (PacBio HiFi)",
        "tech": "hifi",
        "accession": "ERR13744133",
        "urls": ["http://ftp.sra.ebi.ac.uk/vol1/fastq/ERR137/033/ERR13744133/ERR13744133.fastq.gz"],
        "incumbent": "hifiasm",
        "genome_size": "5m",
    },
    {
        "id": "vcholerae_pe",
        "label": "V. cholerae (Illumina PE)",
        "tech": "pe",
        "accession": "SRR26899095",
        "urls": [
            "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR268/095/SRR26899095/SRR26899095_1.fastq.gz",
            "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR268/095/SRR26899095/SRR26899095_2.fastq.gz",
        ],
        "incumbent": "spades",
        "genome_size": "4m",
    },
    {
        "id": "vcholerae_ont",
        "label": "V. cholerae (ONT R10.4.1)",
        "tech": "ont",
        "accession": "SRR26899144",
        "urls": ["https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR268/044/SRR26899144/SRR26899144_1.fastq.gz"],
        "incumbent": "flye",
        "genome_size": "4m",
    },
    {
        "id": "saureus_pe",
        "label": "S. aureus (Illumina PE)",
        "tech": "pe",
        "accession": "DRR250750",
        "urls": [
            "http://ftp.sra.ebi.ac.uk/vol1/fastq/DRR250/DRR250750/DRR250750_1.fastq.gz",
            "http://ftp.sra.ebi.ac.uk/vol1/fastq/DRR250/DRR250750/DRR250750_2.fastq.gz",
        ],
        "incumbent": "spades",
        "genome_size": "3m",
    },
    {
        "id": "saureus_ont",
        "label": "S. aureus (ONT)",
        "tech": "ont",
        "accession": "DRR546397",
        "urls": ["http://ftp.sra.ebi.ac.uk/vol1/fastq/DRR546/DRR546397/DRR546397_1.fastq.gz"],
        "incumbent": "flye",
        "genome_size": "3m",
    },
    {
        "id": "bsubtilis_ont",
        "label": "B. subtilis (ONT)",
        "tech": "ont",
        "accession": "SRR23725186",
        "urls": ["http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR237/086/SRR23725186/SRR23725186_1.fastq.gz"],
        "incumbent": "flye",
        "genome_size": "4.2m",
    },
    {
        "id": "bsubtilis_pe",
        "label": "B. subtilis (Illumina PE)",
        "tech": "pe",
        "accession": "SRR27176209",
        "urls": [
            "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR271/009/SRR27176209/SRR27176209_1.fastq.gz",
            "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR271/009/SRR27176209/SRR27176209_2.fastq.gz",
        ],
        "incumbent": "spades",
        "genome_size": "4.2m",
    },
    {
        "id": "scerevisiae_hifi",
        "label": "S. cerevisiae diploid (PacBio HiFi)",
        "tech": "hifi",
        "accession": "SRR13577847",
        "urls": ["http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR135/047/SRR13577847/SRR13577847_subreads.fastq.gz"],
        "incumbent": "hifiasm",
        "genome_size": "12m",
    },
    {
        "id": "spombe_hifi",
        "label": "S. pombe (PacBio HiFi)",
        "tech": "hifi",
        "accession": "SRR34654306",
        "urls": ["https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR346/006/SRR34654306/SRR34654306_subreads.fastq.gz"],
        "incumbent": "hifiasm",
        "genome_size": "13m",
    },
]

HUMAN_WGS_DATASET: dict[str, Any] = {
    "id": "hg002_wgs_hifi",
    "label": "Human HG002 WGS (PacBio Revio SPRQ-Nx HiFi, ~71 GB)",
    "tech": "hifi",
    "accession": "m84031_260504_231011_s1",
    "urls": [
        "https://downloads.pacbcloud.com/public/2026Q2/HG002-SPRQ-Nx/Use1/hifi_reads/m84031_260504_231011_s1.hifi_reads.bc2002.bam"
    ],
    "incumbent": "hifiasm",
    "genome_size": "3.1g",
}

INCUMBENT_HINTS = {
    "hifiasm": "Install via `conda install -c bioconda hifiasm` or https://github.com/chhylp123/hifiasm",
    "flye": "Install via `conda install -c bioconda flye` or https://github.com/mikolmogorov/Flye",
    "spades": "Install via `conda install -c bioconda spades` or https://github.com/ablab/spades",
    "yak": "Install via `conda install -c bioconda yak` or https://github.com/lh3/yak",
}

_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_RC_TABLE)[::-1]


def canonical_fasta_digest(fasta_path: Path) -> tuple[str, list[int]]:
    if not fasta_path.exists() or fasta_path.stat().st_size == 0:
        return hashlib.sha256(b"").hexdigest(), []
    seqs: list[str] = []
    cur: list[str] = []
    with open(fasta_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur).upper())
                    cur = []
            else:
                s = line.strip()
                if s:
                    cur.append(s)
        if cur:
            seqs.append("".join(cur).upper())
    canon = sorted(min(s, revcomp(s)) for s in seqs)
    h = hashlib.sha256()
    for s in canon:
        h.update(s.encode("ascii"))
        h.update(b"\n")
    return h.hexdigest(), sorted((len(s) for s in seqs), reverse=True)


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


def run_timed(cmd: list[str], cwd: Path | None = None) -> dict[str, Any]:
    """Run a subprocess in isolation and capture wall time and peak child RSS portably."""
    t0 = time.perf_counter()
    time_bin = Path("/usr/bin/time")
    rss_kib: int | None = None
    if sys.platform.startswith("linux") and time_bin.exists():
        proc = subprocess.run(
            [str(time_bin), "-v", *cmd],
            cwd=str(cwd) if cwd else None,
            capture_output=True,
            text=True,
        )
        for line in proc.stderr.splitlines():
            if "Maximum resident set size (kbytes):" in line:
                try:
                    rss_kib = int(line.split(":")[-1].strip())
                except ValueError:
                    pass
    else:
        proc = subprocess.run(
            cmd,
            cwd=str(cwd) if cwd else None,
            capture_output=True,
            text=True,
        )
        ru = resource.getrusage(resource.RUSAGE_CHILDREN)
        rss_kib = int(ru.ru_maxrss // 1024) if sys.platform == "darwin" else int(ru.ru_maxrss)
    wall_s = time.perf_counter() - t0
    return {
        "rc": proc.returncode,
        "wall_s": round(wall_s, 3),
        "peak_rss_gib": round(rss_kib / (1024.0 * 1024.0), 4) if rss_kib is not None else None,
        "stderr_tail": "\n".join(proc.stderr.splitlines()[-10:]),
    }


def carina_cmd_prefix() -> list[str]:
    if shutil.which("carina"):
        return ["carina"]
    return [sys.executable, "-m", "carina.cli"]


def _sim_genome(seed: int, length: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _mutate_read(seq: str, rng: random.Random, err_rate: float = 0.002) -> str:
    out: list[str] = []
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    for ch in seq:
        if rng.random() < err_rate:
            out.append(rng.choice(alts.get(ch, "ACGT")))
        else:
            out.append(ch)
    return "".join(out)


def _sim_circular_reads(genome: str, depth: int, read_len: int, seed: int, err_rate: float = 0.002) -> list[tuple[str, str]]:
    rng = random.Random(seed)
    g2 = genome + genome
    n_reads = max(20, (len(genome) * depth) // read_len)
    reads: list[tuple[str, str]] = []
    for i in range(n_reads):
        pos = rng.randrange(len(genome))
        seq = _mutate_read(g2[pos : pos + read_len], rng, err_rate)
        if rng.random() < 0.5:
            seq = revcomp(seq)
        reads.append((f"r{i}", seq))
    return reads


def _write_fastq(path: Path, reads: list[tuple[str, str]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in reads:
            fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def _write_synthetic_pbx(path: Path, genes: list[tuple[str, str, int]]) -> None:
    """Write a minimal spec-compliant PBX1 v1 binary cell atlas (stdlib only)."""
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
        return bytes(raw[b::4] for b in range(4)) if False else b"".join(raw[b::4] for b in range(4))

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
        arr = {"name": aname, "dtype": dtype, "shape": shape, "at": 0, "bytes": len(payload)}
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
        "meta": {"accession": "SYNTH_QUICK", "species": "synthetic", "modality": "rna"},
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
    assert len(header) == 64
    with open(path, "wb") as fh:
        fh.write(header)
        fh.write(dir_packed)
        fh.write(b"\x00" * pad_between)
        fh.write(data)


def run_null_and_quick_suite(work_dir: Path, threads: int) -> dict[str, Any]:
    """Run all 5 mandatory negative-control & invariance classes plus quick checks."""
    work_dir.mkdir(parents=True, exist_ok=True)
    prefix = carina_cmd_prefix()
    results: dict[str, Any] = {}

    # 1. Class 1: Depth-skewed unstructured Poisson null -> 0 false contigs
    rng = random.Random(101)
    c1_reads: list[tuple[str, str]] = []
    for i in range(60):
        ln = 1800 if i < 50 else 5000
        c1_reads.append((f"n{i}", "".join(rng.choice("ACGT") for _ in range(ln))))
    c1_fq = work_dir / "null_c1_depth.fq"
    c1_fa = work_dir / "null_c1_out.fa"
    _write_fastq(c1_fq, c1_reads)
    r_c1 = run_timed([*prefix, "assemble", "--reads", str(c1_fq), "--out", str(c1_fa), "--threads", str(threads)])
    _, c1_lens = canonical_fasta_digest(c1_fa)
    results["null_class1_depth_skew"] = {
        "pass": r_c1["rc"] == 0 and len(c1_lens) == 0,
        "false_contigs": len(c1_lens),
        "wall_s": r_c1["wall_s"],
    }

    # 2. Class 2 & 3: Synthetic 40-kb genome accuracy + 50%-RC + shuffle + 1t == 4t
    genome = _sim_genome(seed=2026, length=40_000)
    base_reads = _sim_circular_reads(genome, depth=30, read_len=4000, seed=2027, err_rate=0.002)
    fq_base = work_dir / "syn_base.fq"
    fq_rc50 = work_dir / "syn_rc50.fq"
    fq_shuf = work_dir / "syn_shuf.fq"
    _write_fastq(fq_base, base_reads)
    _write_fastq(fq_rc50, [(n, revcomp(s) if idx % 2 == 0 else s) for idx, (n, s) in enumerate(base_reads)])
    shuf_reads = list(base_reads)
    random.Random(2028).shuffle(shuf_reads)
    _write_fastq(fq_shuf, shuf_reads)

    fa_t1 = work_dir / "syn_t1.fa"
    fa_t4 = work_dir / "syn_t4.fa"
    fa_rc50 = work_dir / "syn_rc50.fa"
    fa_shuf = work_dir / "syn_shuf.fa"
    t_par = str(min(4, threads))
    rt1 = run_timed([*prefix, "assemble", "--reads", str(fq_base), "--out", str(fa_t1), "--threads", "1"])
    rt4 = run_timed([*prefix, "assemble", "--reads", str(fq_base), "--out", str(fa_t4), "--threads", t_par])
    rrc = run_timed([*prefix, "assemble", "--reads", str(fq_rc50), "--out", str(fa_rc50), "--threads", t_par])
    rsh = run_timed([*prefix, "assemble", "--reads", str(fq_shuf), "--out", str(fa_shuf), "--threads", t_par])

    d_t1, l_t1 = canonical_fasta_digest(fa_t1)
    d_t4, _ = canonical_fasta_digest(fa_t4)
    d_rc, _ = canonical_fasta_digest(fa_rc50)
    d_sh, _ = canonical_fasta_digest(fa_shuf)
    recovered_ok = len(l_t1) >= 1 and 0.95 * len(genome) <= sum(l_t1) <= 1.10 * len(genome)
    results["synthetic_40kb_and_invariance_c2_c3"] = {
        "pass": all(r["rc"] == 0 for r in (rt1, rt4, rrc, rsh))
        and recovered_ok
        and d_t1 == d_t4 == d_rc == d_sh,
        "n_contigs": len(l_t1),
        "total_bp": sum(l_t1),
        "n50_bp": compute_n50(l_t1),
        "thread_1_vs_4_exact": d_t1 == d_t4,
        "rc50_exact": d_t1 == d_rc,
        "shuffle_exact": d_t1 == d_sh,
        "wall_s": rt4["wall_s"],
    }

    # 3. Class 4: Role-asymmetric Trio parental swap invariance (when yak is installed)
    yak_bin = shutil.which("yak")
    if yak_bin:
        rng_d = random.Random(3030)
        alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
        hap_a = _sim_genome(seed=3031, length=35_000)
        hap_b = "".join(rng_d.choice(alts[c]) if rng_d.random() < 0.015 else c for c in hap_a)
        dip_reads = _sim_circular_reads(hap_a, 24, 4000, 3032, 0.001) + _sim_circular_reads(hap_b, 24, 4000, 3033, 0.001)
        fq_dip = work_dir / "dip.fq"
        _write_fastq(fq_dip, [(f"d{i}", s) for i, (_, s) in enumerate(dip_reads)])
        fa_pa = work_dir / "pat_a.fa"
        fa_pb = work_dir / "pat_b.fa"
        with open(fa_pa, "w", encoding="utf-8") as fh:
            for k in range(5):
                fh.write(f">a{k}\n{hap_a}\n")
        with open(fa_pb, "w", encoding="utf-8") as fh:
            for k in range(5):
                fh.write(f">b{k}\n{hap_b}\n")
        yak_a = work_dir / "a.yak"
        yak_b = work_dir / "b.yak"
        subprocess.run([yak_bin, "count", "-k", "31", "-b", "20", "-t", t_par, "-o", str(yak_a), str(fa_pa)], check=True, capture_output=True)
        subprocess.run([yak_bin, "count", "-k", "31", "-b", "20", "-t", t_par, "-o", str(yak_b), str(fa_pb)], check=True, capture_output=True)
        r_ab = run_timed([
            *prefix, "assemble", "--reads", str(fq_dip),
            "--out", str(work_dir / "ab_all.fa"),
            "--hap1", str(work_dir / "ab_h1.fa"),
            "--hap2", str(work_dir / "ab_h2.fa"),
            "--hap1-yak", str(yak_a), "--hap2-yak", str(yak_b), "--threads", t_par,
        ])
        r_ba = run_timed([
            *prefix, "assemble", "--reads", str(fq_dip),
            "--out", str(work_dir / "ba_all.fa"),
            "--hap1", str(work_dir / "ba_h1.fa"),
            "--hap2", str(work_dir / "ba_h2.fa"),
            "--hap1-yak", str(yak_b), "--hap2-yak", str(yak_a), "--threads", t_par,
        ])
        dab1, lab1 = canonical_fasta_digest(work_dir / "ab_h1.fa")
        dab2, lab2 = canonical_fasta_digest(work_dir / "ab_h2.fa")
        dba1, _ = canonical_fasta_digest(work_dir / "ba_h1.fa")
        dba2, _ = canonical_fasta_digest(work_dir / "ba_h2.fa")
        results["null_class4_trio_parent_swap"] = {
            "pass": r_ab["rc"] == 0 and r_ba["rc"] == 0 and len(lab1) > 0 and len(lab2) > 0 and dab1 == dba2 and dab2 == dba1,
            "swapped_exact": dab1 == dba2 and dab2 == dba1,
            "wall_s": round(r_ab["wall_s"] + r_ba["wall_s"], 3),
        }
    else:
        results["null_class4_trio_parent_swap"] = {
            "pass": True,
            "skipped": True,
            "note": f"yak not found on PATH ({INCUMBENT_HINTS['yak']}); install yak to run parental swap check.",
        }

    # 4. Class 5: Constant-density structureless noise across 3 sizes (100 kb, 500 kb, 2 Mb) -> 0 false contigs
    c5_sizes: dict[str, int] = {}
    c5_ok = True
    for total_bp in (100_000, 500_000, 2_000_000):
        rng5 = random.Random(5000 + total_bp)
        n_r = total_bp // 2000
        fq5 = work_dir / f"noise_{total_bp}.fq"
        fa5 = work_dir / f"noise_{total_bp}.fa"
        _write_fastq(fq5, [(f"z{i}", "".join(rng5.choice("ACGT") for _ in range(2000))) for i in range(n_r)])
        r5 = run_timed([*prefix, "assemble", "--reads", str(fq5), "--out", str(fa5), "--threads", t_par])
        _, l5 = canonical_fasta_digest(fa5)
        c5_sizes[f"{total_bp // 1000}kb"] = len(l5)
        if r5["rc"] != 0 or len(l5) != 0:
            c5_ok = False
    results["null_class5_structureless_noise"] = {
        "pass": c5_ok,
        "false_contigs_by_size": c5_sizes,
    }

    # 5. Fail-closed truncated FASTQ + zero-dep .pbx QC round-trip
    bad_fq = work_dir / "truncated.fq"
    bad_fq.write_text("@r1\nACGTACGT\n+\nIII\n", encoding="utf-8")
    r_bad = run_timed([*prefix, "assemble", "--reads", str(bad_fq), "--out", str(work_dir / "bad.fa"), "--threads", "1"])
    results["fail_closed_truncated_fastq"] = {
        "pass": r_bad["rc"] != 0,
        "exit_code": r_bad["rc"],
    }

    pbx_path = work_dir / "micro.pbx"
    tx_path = work_dir / "tx.fa"
    _write_synthetic_pbx(pbx_path, [("GENE1", "ENSG00001", 12), ("GENE2", "ENSG00002", 9)])
    tx_path.write_text(f">GENE1\n{genome[1000:1500]}\n>GENE2\n{genome[5000:5500]}\n", encoding="utf-8")
    r_pbx = run_timed([*prefix, "pbx-qc", str(fa_t4), str(pbx_path), "--transcripts", str(tx_path), "--json", str(work_dir / "pbx_qc.json")])
    pbx_ok = False
    if r_pbx["rc"] == 0 and (work_dir / "pbx_qc.json").exists():
        qc = json.loads((work_dir / "pbx_qc.json").read_text(encoding="utf-8"))
        pbx_ok = qc.get("n_detected_genes") == 2 and qc.get("transcript_kmer_qc", {}).get("n_expressed_recovered") == 2
    results["zero_dep_pbx_qc"] = {"pass": pbx_ok, "wall_s": r_pbx["wall_s"]}
    return results


def download_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "carina-reproduce/1.0"})
    print(f"  downloading {url} -> {dest.name} ...", flush=True)
    with urllib.request.urlopen(req, timeout=120) as resp, open(tmp, "wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)
    tmp.replace(dest)
    return dest


def run_incumbent(tool: str, ds: dict[str, Any], inputs: list[Path], out_dir: Path, threads: int) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    if tool == "hifiasm":
        exe = shutil.which("hifiasm")
        if not exe:
            return {"skipped": True, "hint": INCUMBENT_HINTS["hifiasm"]}
        pref = out_dir / "hifiasm"
        hi_inputs = list(inputs)
        if any(p.suffix.lower() == ".bam" for p in hi_inputs):
            samtools = shutil.which("samtools")
            if not samtools:
                return {"skipped": True, "hint": "hifiasm requires FASTQ input; install `samtools` to convert .bam -> .fastq"}
            converted: list[Path] = []
            for idx, p in enumerate(hi_inputs):
                if p.suffix.lower() == ".bam":
                    fq = out_dir / f"hifiasm_in_{idx}.fastq"
                    with open(fq, "wb") as fo:
                        cproc = subprocess.run([samtools, "fastq", "-@", str(threads), str(p)], stdout=fo, stderr=subprocess.PIPE)
                    if cproc.returncode != 0:
                        return {"rc": cproc.returncode, "wall_s": 0.0, "peak_rss_gib": None, "stderr_tail": "samtools fastq failed"}
                    converted.append(fq)
                else:
                    converted.append(p)
            hi_inputs = converted
        res = run_timed([exe, "-t", str(threads), "-o", str(pref), *[str(p) for p in hi_inputs]])
        gfa = out_dir / "hifiasm.bp.p_ctg.gfa"
        fa = out_dir / "hifiasm.fa"
        if gfa.exists():
            with open(gfa, "r", encoding="utf-8") as gi, open(fa, "w", encoding="utf-8") as fo:
                for line in gi:
                    if line.startswith("S\t"):
                        parts = line.rstrip("\n").split("\t")
                        if len(parts) >= 3 and parts[2] != "*":
                            fo.write(f">{parts[1]}\n{parts[2]}\n")
        _, lens = canonical_fasta_digest(fa)
        return {**res, "n_contigs": len(lens), "total_bp": sum(lens), "n50_bp": compute_n50(lens)}

    if tool == "flye":
        exe = shutil.which("flye")
        if not exe:
            return {"skipped": True, "hint": INCUMBENT_HINTS["flye"]}
        res = run_timed([exe, "--nano-hq", str(inputs[0]), "--out-dir", str(out_dir / "flye"), "--threads", str(threads)])
        _, lens = canonical_fasta_digest(out_dir / "flye" / "assembly.fasta")
        return {**res, "n_contigs": len(lens), "total_bp": sum(lens), "n50_bp": compute_n50(lens)}

    if tool == "spades":
        exe = shutil.which("spades.py")
        if not exe:
            return {"skipped": True, "hint": INCUMBENT_HINTS["spades"]}
        res = run_timed([exe, "--isolate", "-1", str(inputs[0]), "-2", str(inputs[1]), "-o", str(out_dir / "spades"), "-t", str(threads)])
        _, lens = canonical_fasta_digest(out_dir / "spades" / "contigs.fasta")
        return {**res, "n_contigs": len(lens), "total_bp": sum(lens), "n50_bp": compute_n50(lens)}

    return {"skipped": True, "hint": f"Unknown incumbent {tool}"}


def run_all_benchmarks(data_dir: Path, threads: int, selected: set[str] | None, include_human: bool) -> dict[str, Any]:
    prefix = carina_cmd_prefix()
    datasets = list(PUBLIC_DATASETS)
    if include_human:
        datasets.append(HUMAN_WGS_DATASET)
    if selected:
        datasets = [d for d in datasets if d["id"] in selected]

    dl_dir = data_dir / "downloads"
    run_dir = data_dir / "runs"
    rows: list[dict[str, Any]] = []
    for ds in datasets:
        print(f"\n=== [{ds['id']}] {ds['label']} ({ds['accession']}) ===", flush=True)
        local_inputs = [download_file(u, dl_dir / ds["id"] / Path(u).name) for u in ds["urls"]]
        ds_out = run_dir / ds["id"]
        ds_out.mkdir(parents=True, exist_ok=True)
        carina_fa = ds_out / "carina.fa"
        carina_pri = ds_out / "carina.pri.fa"
        cmd = [*prefix, "assemble", "--reads", str(local_inputs[0])]
        if len(local_inputs) == 2:
            cmd += ["--reads2", str(local_inputs[1])]
        cmd += ["--out", str(carina_fa), "--threads", str(threads)]
        if ds.get("tech") in ("hifi", "ont"):
            cmd += ["--primary", str(carina_pri)]
        c_res = run_timed(cmd)
        eval_fa = carina_pri if (ds.get("tech") in ("hifi", "ont") and carina_pri.exists()) else carina_fa
        _, c_lens = canonical_fasta_digest(eval_fa)
        c_row = {**c_res, "n_contigs": len(c_lens), "total_bp": sum(c_lens), "n50_bp": compute_n50(c_lens)}
        inc_row = run_incumbent(ds["incumbent"], ds, local_inputs, ds_out / "incumbent", threads)
        rows.append({"dataset": ds["id"], "label": ds["label"], "accession": ds["accession"], "carina": c_row, ds["incumbent"]: inc_row})
    return {"datasets": rows}


def print_summary(report: dict[str, Any]) -> None:
    print("\n=== CARINA Reproducibility Summary ===")
    for k, v in report.get("quick_and_nulls", {}).items():
        status = "SKIP" if v.get("skipped") else ("PASS" if v.get("pass") else "FAIL")
        print(f"  [{status:4s}] {k:38s} {json.dumps({kk: vv for kk, vv in v.items() if kk != 'pass'})}")
    ds_rows = report.get("benchmarks", {}).get("datasets", [])
    if ds_rows:
        print("\nDataset | CARINA N50 (kb) | CARINA Time (s) | CARINA RAM (GiB) | Incumbent")
        print("---|---:|---:|---:|---")
        for r in ds_rows:
            c = r["carina"]
            inc_name = [k for k in r if k not in ("dataset", "label", "accession", "carina")][0]
            inc = r[inc_name]
            inc_s = f"{inc_name}: skipped ({inc.get('hint')})" if inc.get("skipped") else f"{inc_name}: N50={inc['n50_bp']/1e3:.1f} kb, {inc['wall_s']:.1f}s, {inc['peak_rss_gib']} GiB"
            print(f"{r['dataset']} | {c['n50_bp']/1e3:.1f} | {c['wall_s']:.1f} | {c['peak_rss_gib']} | {inc_s}")


def main() -> int:
    ap = argparse.ArgumentParser(description="Reproduce CARINA negative controls and open public benchmarks.")
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--quick", action="store_true", help="Run fast (<60 s) self-contained invariance, null, I/O, and .pbx checks.")
    mode.add_argument("--all", action="store_true", help="Download public open datasets, run CARINA + installed incumbents, and verify all 5 null classes.")
    ap.add_argument("--data-dir", type=Path, default=Path("./carina_reproduce_data"), help="Directory for downloaded reads and outputs.")
    ap.add_argument("--datasets", type=str, default="", help="Optional comma-separated subset of dataset IDs for --all.")
    ap.add_argument("--include-human", action="store_true", help="Also include the ~71 GB public HG002 PacBio Revio SPRQ-Nx WGS dataset in --all.")
    ap.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 4), help="Worker threads.")
    ap.add_argument("--out", type=Path, default=None, help="Output JSON report path.")
    args = ap.parse_args()

    args.data_dir.mkdir(parents=True, exist_ok=True)
    report: dict[str, Any] = {"mode": "quick" if args.quick else "all", "threads": args.threads}
    with tempfile.TemporaryDirectory(prefix="carina_repro_") as td:
        report["quick_and_nulls"] = run_null_and_quick_suite(Path(td), args.threads)

    if args.all:
        sel = {s.strip() for s in args.datasets.split(",") if s.strip()} or None
        report["benchmarks"] = run_all_benchmarks(args.data_dir, args.threads, sel, args.include_human)

    out_path = args.out or (args.data_dir / f"carina_reproduce_{report['mode']}.json")
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print_summary(report)
    print(f"\nWrote JSON report: {out_path}")
    all_pass = all(v.get("pass", False) for v in report["quick_and_nulls"].values())
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
