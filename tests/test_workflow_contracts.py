"""Workflow-blocker (P0-W1..P0-W5) and table-stakes (P1-W1..P1-W3) contracts for CARINA."""
from __future__ import annotations

import gzip
import hashlib
import io
import os
import random
import resource
import shutil
import signal
import struct
import subprocess
import sys
import threading
import time
import zlib
from pathlib import Path

import pytest

from carina.assembler import CarinaAssembler, _fasta_stats, assemble, find_or_build_core
from carina.cli import main as cli_main


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def _make_genome(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _write_bgzf_block(payload: bytes) -> bytes:
    """Wrap raw bytes in a standard RFC-1952 BGZF block (BC subfield)."""
    comp = zlib.compressobj(level=6, method=zlib.DEFLATED, wbits=-15)
    cdata = comp.compress(payload) + comp.flush()
    bsize = 18 + 8 + len(cdata) + 8 - 1
    hdr = struct.pack(
        "<BBBBIBBHBBHH",
        0x1F, 0x8B, 0x08, 0x04,  # magic, deflate, FEXTRA
        0, 0, 255,               # mtime, xfl, os
        6,                       # XLEN = 6
        ord("B"), ord("C"), 2,   # SI1, SI2, SLEN
        bsize,                   # BSIZE
    )
    crc = zlib.crc32(payload) & 0xFFFFFFFF
    trl = struct.pack("<II", crc, len(payload) & 0xFFFFFFFF)
    return hdr + cdata + trl


def _write_ubam(path: Path, reads: list[tuple[str, str, str]]) -> None:
    """Write a minimal valid BGZF unmapped BAM (uBAM) file with zero external tools."""
    nt_map = {"=": 0, "A": 1, "C": 2, "M": 3, "G": 4, "R": 5, "S": 6, "V": 7,
              "T": 8, "W": 9, "Y": 10, "H": 11, "K": 12, "D": 13, "B": 14, "N": 15}
    sam_hdr = b"@HD\tVN:1.6\tSO:unknown\n"
    raw = bytearray()
    raw += b"BAM\x01" + struct.pack("<I", len(sam_hdr)) + sam_hdr + struct.pack("<I", 0)
    for name, seq, qual in reads:
        qname = name.encode("ascii") + b"\x00"
        l_seq = len(seq)
        seq_b = bytearray((l_seq + 1) // 2)
        for i, ch in enumerate(seq.upper()):
            code = nt_map.get(ch, 15)
            if (i & 1) == 0:
                seq_b[i >> 1] = code << 4
            else:
                seq_b[i >> 1] |= code
        q_b = bytes(max(0, ord(c) - 33) for c in qual)
        body = (
            struct.pack(
                "<iiBBHHHIiii",
                -1, -1,             # refID, pos (unmapped)
                len(qname), 0,      # l_read_name, mapq
                4680, 0,            # bin, n_cigar_op
                4,                  # flag = unmapped
                l_seq, -1, -1, 0,   # l_seq, next_refID, next_pos, tlen
            )
            + qname
            + bytes(seq_b)
            + q_b
        )
        raw += struct.pack("<I", len(body)) + body
    # Emit in <=60 KiB BGZF blocks + standard 28-byte BGZF EOF block
    out = bytearray()
    for i in range(0, len(raw), 60000):
        out += _write_bgzf_block(bytes(raw[i : i + 60000]))
    out += _write_bgzf_block(b"")
    path.write_bytes(bytes(out))


def _read_fasta_dict(path: Path) -> dict[str, str]:
    opener = (lambda p: gzip.open(p, "rt", encoding="utf-8")) if str(path).endswith(".gz") else (lambda p: p.open("r", encoding="utf-8"))
    out: dict[str, str] = {}
    name = ""
    buf: list[str] = []
    with opener(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name:
                    out[name] = "".join(buf)
                name = ln[1:].strip().split()[0]
                buf = []
            else:
                buf.append(ln.strip())
    if name:
        out[name] = "".join(buf)
    return out


def _sim_long_reads(seqs: list[str], *, depth: int, rlen: int, err_rate: float, seed: int) -> list[tuple[str, str, str]]:
    rng = random.Random(seed)
    bases = "ACGT"
    reads: list[tuple[str, str, str]] = []
    rid = 0
    for seq in seqs:
        L = len(seq)
        n = max(6, int(round(depth * L / rlen)))
        for i in range(n):
            pos = int((i * (L - rlen)) / max(1, n - 1)) if L > rlen else 0
            s = list(seq[pos : pos + rlen])
            if err_rate > 0:
                for j in range(len(s)):
                    if rng.random() < err_rate:
                        s[j] = rng.choice([b for b in bases if b != s[j]])
            ss = "".join(s)
            if rng.random() < 0.5:
                ss = _revcomp(ss)
            reads.append((f"r{rid}", ss, "I" * len(ss)))
            rid += 1
    rng.shuffle(reads)
    return reads


def _write_fastq(path: Path, reads: list[tuple[str, str, str]], *, bgzf: bool = False) -> None:
    lines = "".join(f"@{n}\n{s}\n+\n{q}\n" for n, s, q in reads).encode("ascii")
    if bgzf:
        out = bytearray()
        for i in range(0, len(lines), 40000):
            out += _write_bgzf_block(lines[i : i + 40000])
        out += _write_bgzf_block(b"")
        path.write_bytes(bytes(out))
    elif str(path).endswith(".gz"):
        with gzip.open(path, "wb") as gz:
            gz.write(lines)
    else:
        path.write_bytes(lines)


def _sim_hic_pairs(seqs: list[str], n_per_hap: int, seed: int) -> tuple[list[tuple[str, str, str]], list[tuple[str, str, str]]]:
    rng = random.Random(seed)
    r1: list[tuple[str, str, str]] = []
    r2: list[tuple[str, str, str]] = []
    pid = 0
    for seq in seqs:
        L = len(seq)
        for _ in range(n_per_hap):
            p1 = rng.randint(0, L - 160)
            p2 = rng.randint(0, L - 160)
            s1 = seq[p1 : p1 + 150]
            s2 = _revcomp(seq[p2 : p2 + 150])
            r1.append((f"hic_{pid}/1", s1, "I" * len(s1)))
            r2.append((f"hic_{pid}/2", s2, "I" * len(s2)))
            pid += 1
    return r1, r2


def test_p0_w1_and_w2_post_polish_gfa_standard_tags_noseq_haplotype_and_tiling(tmp_path: Path) -> None:
    """P0-W1 + P0-W2: GFA is emitted AFTER polishing & Hi-C, matches FASTA 100%, has rd:i:/KC:i:/hp:i:, noseq, hap1/hap2 GFA, and A tiling lines."""
    base = _make_genome(24000, seed=101)
    # Plant homopolymer runs so Stage D polishing acts meaningfully + 1% diploid SNPs between H1 & H2.
    h1 = list(base)
    h2 = list(base)
    rng = random.Random(102)
    for pos in range(200, len(h2) - 200, 120):
        h2[pos] = rng.choice([b for b in "ACGT" if b != h2[pos]])
    h1_s, h2_s = "".join(h1), "".join(h2)

    reads = _sim_long_reads([h1_s, h2_s], depth=18, rlen=4000, err_rate=0.002, seed=103)
    hic1, hic2 = _sim_hic_pairs([h1_s, h2_s], n_per_hap=120, seed=104)
    fq = tmp_path / "hifi.fq.gz"
    h1_fq, h2_fq = tmp_path / "hic1.fq.gz", tmp_path / "hic2.fq.gz"
    _write_fastq(fq, reads)
    _write_fastq(h1_fq, hic1)
    _write_fastq(h2_fq, hic2)

    out_fa = tmp_path / "asm.fa"
    out_h1 = tmp_path / "hap1.fa"
    out_h2 = tmp_path / "hap2.fa"
    out_gfa = tmp_path / "asm.gfa"
    out_gfa_ns = tmp_path / "asm.noseq.gfa"
    out_gfa_h1 = tmp_path / "hap1.gfa"
    out_gfa_h2 = tmp_path / "hap2.gfa"

    res = assemble(
        fq,
        out_fa,
        out_hap1=out_h1,
        out_hap2=out_h2,
        hic1=h1_fq,
        hic2=h2_fq,
        out_gfa=out_gfa,
        out_gfa_noseq=out_gfa_ns,
        out_gfa_hap1=out_gfa_h1,
        out_gfa_hap2=out_gfa_h2,
        threads=4,
        quiet=True,
    )
    assert res.n_contigs >= 2
    fa_all = _read_fasta_dict(out_fa)
    fa_h1 = _read_fasta_dict(out_h1)
    fa_h2 = _read_fasta_dict(out_h2)

    # Parse main GFA: exact 0-diff parity with polished all.fa + rd:i:, KC:i:, hp:i:, and A tiling lines!
    gfa_seqs: dict[str, str] = {}
    s_lines = 0
    a_lines = 0
    for ln in out_gfa.read_text(encoding="utf-8").splitlines():
        parts = ln.split("\t")
        if parts[0] == "S":
            s_lines += 1
            name, seq = parts[1], parts[2]
            tags = {t[:5]: t[5:] for t in parts[3:]}
            assert "LN:i:" in tags and int(tags["LN:i:"]) == len(seq)
            assert "rd:i:" in tags and int(tags["rd:i:"]) >= 1
            assert "KC:i:" in tags and int(tags["KC:i:"]) >= len(seq)
            assert "dp:f:" in tags and "cc:i:" in tags and "hp:i:" in tags
            assert int(tags["hp:i:"]) in (0, 1, 2)
            gfa_seqs[name] = seq
        elif parts[0] == "A":
            assert len(parts) == 7
            assert parts[3] in ("+", "-") and parts[4] in {n for n, _, _ in reads}
            a_lines += 1
    assert s_lines == len(fa_all)
    assert gfa_seqs == fa_all  # P0-W1: ZERO base/homopolymer diffs vs polished FASTA!
    assert a_lines > 0         # P0-W2: A read-tiling lines emitted!

    # --gfa-noseq writes '*' sequences with exact LN:i:/rd:i:/KC:i: tags!
    ns_count = 0
    for ln in out_gfa_ns.read_text(encoding="utf-8").splitlines():
        parts = ln.split("\t")
        if parts[0] == "S":
            ns_count += 1
            assert parts[2] == "*"
            tags = {t[:5]: t[5:] for t in parts[3:]}
            assert int(tags["LN:i:"]) == len(fa_all[parts[1]])
            assert "rd:i:" in tags and "KC:i:" in tags
    assert ns_count == len(fa_all)

    # Per-haplotype GFA matches polished hap1.fa / hap2.fa with 0 base diffs!
    for gp, fdict, exp_hp in ((out_gfa_h1, fa_h1, 1), (out_gfa_h2, fa_h2, 2)):
        h_seqs = {}
        for ln in gp.read_text(encoding="utf-8").splitlines():
            parts = ln.split("\t")
            if parts[0] == "S":
                tags = {t[:5]: t[5:] for t in parts[3:]}
                assert int(tags["hp:i:"]) == exp_hp
                h_seqs[parts[1]] = parts[2]
        assert h_seqs == fdict


def test_p0_w3_and_p1_w1_native_ubam_and_bgzf_for_ul_and_hic(tmp_path: Path) -> None:
    """P0-W3 + P1-W1: Native BAM/uBAM and parallel BGZF ingestion for --reads, --ul, --h1, --h2."""
    g = _make_genome(22000, seed=201)
    h2 = list(g)
    for pos in range(250, len(h2) - 250, 150):
        h2[pos] = "T" if h2[pos] != "T" else "A"
    g2 = "".join(h2)

    hifi_reads = _sim_long_reads([g, g2], depth=16, rlen=3500, err_rate=0.001, seed=202)
    ul_reads = _sim_long_reads([g, g2], depth=4, rlen=7000, err_rate=0.005, seed=203)
    hic1, hic2 = _sim_hic_pairs([g, g2], n_per_hap=120, seed=204)

    hifi_ubam = tmp_path / "hifi.ubam"
    ul_ubam = tmp_path / "ont_ul.ubam"
    h1_ubam = tmp_path / "hic_r1.ubam"
    h2_ubam = tmp_path / "hic_r2.ubam"
    _write_ubam(hifi_ubam, hifi_reads)
    _write_ubam(ul_ubam, ul_reads)
    _write_ubam(h1_ubam, hic1)
    _write_ubam(h2_ubam, hic2)

    out_fa = tmp_path / "asm.fa"
    out_st = tmp_path / "stats.json"
    res = assemble(
        hifi_ubam,
        out_fa,
        ul=ul_ubam,
        hic1=h1_ubam,
        hic2=h2_ubam,
        out_hap1=tmp_path / "h1.fa",
        out_hap2=tmp_path / "h2.fa",
        out_stats=out_st,
        threads=4,
        quiet=True,
    )
    assert res.n_contigs >= 2
    assert res.stats.get("ul_reads_mapped", 0) > 0
    assert res.stats.get("hic_pairs_mapped", 0) > 0

    # Also verify parallel BGZF .fastq.gz Hi-C/UL ingestion works identically!
    ul_bgz = tmp_path / "ont_ul.fq.gz"
    h1_bgz = tmp_path / "hic1.fq.gz"
    h2_bgz = tmp_path / "hic2.fq.gz"
    _write_fastq(ul_bgz, ul_reads, bgzf=True)
    _write_fastq(h1_bgz, hic1, bgzf=True)
    _write_fastq(h2_bgz, hic2, bgzf=True)
    res_bgz = assemble(
        hifi_ubam,
        tmp_path / "asm_bgz.fa",
        ul=ul_bgz,
        hic1=h1_bgz,
        hic2=h2_bgz,
        out_hap1=tmp_path / "h1_bgz.fa",
        out_hap2=tmp_path / "h2_bgz.fa",
        threads=4,
        quiet=True,
    )
    assert res_bgz.stats.get("ul_reads_mapped", 0) > 0
    assert res_bgz.stats.get("hic_pairs_mapped", 0) > 0


def test_p0_w4_checkpoint_resume_bit_exact_and_skips_ec_ovl(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """P0-W4: --checkpoint-dir saves Stage B+C, skips EC & OVL on resume, stays 100% bit-exact, and cuts wall time >= 60%."""
    g = _make_genome(30000, seed=301)
    reads = _sim_long_reads([g], depth=24, rlen=4500, err_rate=0.005, seed=302)
    fq = tmp_path / "reads.fq.gz"
    _write_fastq(fq, reads)
    ckpt = tmp_path / "ckpt"

    t0 = time.monotonic()
    r_cold = assemble(fq, tmp_path / "cold.fa", checkpoint_dir=ckpt, threads=4, quiet=False)
    cold_s = time.monotonic() - t0
    err_cold = capsys.readouterr().err
    assert "[CARINA-CKPT] Saved Stage B (EC)" in err_cold
    assert "[CARINA-CKPT] Saved Stage C (OVL)" in err_cold
    assert (ckpt / "ec_state.bin").is_file()
    assert (ckpt / "ovl_state.bin").is_file()
    assert (ckpt / "validated.2bit").is_file()

    t1 = time.monotonic()
    r_warm = assemble(fq, tmp_path / "warm.fa", checkpoint_dir=ckpt, threads=4, quiet=False)
    warm_s = time.monotonic() - t1
    err_warm = capsys.readouterr().err
    assert "[CARINA-CKPT] Resumed Stage B (EC)" in err_warm
    assert "[CARINA-CKPT] Resumed Stage C (OVL)" in err_warm
    assert hashlib.sha256((tmp_path / "cold.fa").read_bytes()).hexdigest() == hashlib.sha256((tmp_path / "warm.fa").read_bytes()).hexdigest()
    assert r_warm.total_bp == r_cold.total_bp
    assert warm_s <= cold_s * 0.45, f"Expected >=55% speedup from checkpoint resume, got cold={cold_s:.2f}s warm={warm_s:.2f}s"

    # Mutating input file must invalidate stale checkpoint cleanly!
    time.sleep(0.05)
    reads2 = _sim_long_reads([_make_genome(20000, seed=399)], depth=18, rlen=3500, err_rate=0.002, seed=398)
    _write_fastq(fq, reads2)
    assemble(fq, tmp_path / "fresh.fa", checkpoint_dir=ckpt, threads=4, quiet=False)
    err_fresh = capsys.readouterr().err
    assert "[CARINA-CKPT] Resumed Stage B (EC)" not in err_fresh
    assert "[CARINA-CKPT] Saved Stage B (EC)" in err_fresh


def test_p0_w5_unbounded_default_threads_and_live_stderr_streaming(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]) -> None:
    """P0-W5: Default threads never cap at 16 (uses full affinity/CPU count) and stderr streams live via Popen."""
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: set(range(64)), raising=False)
    asm = CarinaAssembler(threads=None)
    assert asm.threads == 64

    # Verify live streaming to sys.stderr when quiet=False and silence when quiet=True!
    g = _make_genome(15000, seed=401)
    fq = tmp_path / "r.fq"
    _write_fastq(fq, _sim_long_reads([g], depth=15, rlen=3000, err_rate=0.001, seed=402))
    assemble(fq, tmp_path / "live.fa", threads=2, quiet=False)
    live_err = capsys.readouterr().err
    assert "[CARINA-EXT]" in live_err
    assemble(fq, tmp_path / "silent.fa", threads=2, quiet=True)
    quiet_err = capsys.readouterr().err
    assert "[CARINA-EXT]" not in quiet_err


def test_p1_w2_native_gzipped_fasta_output_and_zero_reread_stats(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """P1-W2: -o asm.fa.gz writes real RFC-1952 gzip passing `gzip -t`, and AssemblyResult reads stats from stats.json without re-parsing FASTA."""
    g = _make_genome(18000, seed=501)
    fq = tmp_path / "r.fq.gz"
    _write_fastq(fq, _sim_long_reads([g], depth=18, rlen=3500, err_rate=0.001, seed=502))
    out_gz = tmp_path / "asm.fa.gz"
    h1_gz = tmp_path / "h1.fa.gz"
    h2_gz = tmp_path / "h2.fa.gz"

    # Prove _fasta_stats is NOT called when stats.json supplies n_contigs/total_bp/n50!
    called = {"n": 0}
    real_fs = _fasta_stats
    def spy_fs(p: Path):
        called["n"] += 1
        return real_fs(p)
    monkeypatch.setattr("carina.assembler._fasta_stats", spy_fs)

    res = assemble(fq, out_gz, out_hap1=h1_gz, out_hap2=h2_gz, threads=4, quiet=True)
    assert called["n"] == 0, "Expected zero Python FASTA re-read when stats.json reports n_contigs/total_bp/n50"
    assert res.n_contigs >= 1 and res.total_bp >= 17000 and res.n50 >= 17000
    for gz_p in (out_gz, h1_gz, h2_gz):
        raw = gz_p.read_bytes()
        assert raw[:2] == b"\x1f\x8b", f"{gz_p.name} is not gzip-compressed!"
        assert subprocess.run(["gzip", "-t", str(gz_p)], check=False).returncode == 0
    assert real_fs(out_gz) == (res.n_contigs, res.total_bp, res.n50)


def test_p1_w3_multilane_illumina_pe_and_fifo_input(tmp_path: Path) -> None:
    """P1-W3: Multi-lane Illumina PE (-1 L1_R1,L2_R1 -2 L1_R2,L2_R2) + .fa.gz short-read output + FIFO / <(...) process substitution."""
    g = _make_genome(20000, seed=601)
    rng = random.Random(602)
    r1_a, r2_a, r1_b, r2_b = [], [], [], []
    n_pairs = 2400
    for i in range(n_pairs):
        ins = rng.randint(360, 440)
        pos = rng.randint(0, len(g) - ins)
        frag = g[pos : pos + ins]
        if rng.random() < 0.5:
            frag = _revcomp(frag)
        rec1 = (f"pe{i}/1", frag[:150], "I" * 150)
        rec2 = (f"pe{i}/2", _revcomp(frag[-150:]), "I" * 150)
        if i % 2 == 0:
            r1_a.append(rec1); r2_a.append(rec2)
        else:
            r1_b.append(rec1); r2_b.append(rec2)

    l1_r1, l2_r1 = tmp_path / "L001_R1.fq.gz", tmp_path / "L002_R1.fq.gz"
    l1_r2, l2_r2 = tmp_path / "L001_R2.fq.gz", tmp_path / "L002_R2.fq.gz"
    _write_fastq(l1_r1, r1_a); _write_fastq(l2_r1, r1_b)
    _write_fastq(l1_r2, r2_a); _write_fastq(l2_r2, r2_b)

    out_sr_gz = tmp_path / "pe_multilane.fa.gz"
    out_sr_gfa = tmp_path / "pe_multilane.gfa"
    out_sr_ns = tmp_path / "pe_multilane.noseq.gfa"
    rc = cli_main([
        "assemble",
        "-1", f"{l1_r1},{l2_r1}",
        "-2", f"{l1_r2},{l2_r2}",
        "-o", str(out_sr_gz),
        "--gfa", str(out_sr_gfa),
        "--gfa-noseq", str(out_sr_ns),
        "-t", "4",
        "--quiet",
    ])
    assert rc == 0
    assert out_sr_gz.read_bytes()[:2] == b"\x1f\x8b"
    assert subprocess.run(["gzip", "-t", str(out_sr_gz)], check=False).returncode == 0
    n_c, tot_b, _ = _fasta_stats(out_sr_gz)
    assert n_c >= 1 and tot_b >= 18000
    gfa_txt = out_sr_gfa.read_text(encoding="utf-8")
    assert "rd:i:" in gfa_txt and "KC:i:" in gfa_txt
    assert "\t*\tLN:i:" in out_sr_ns.read_text(encoding="utf-8")

    # FIFO (process substitution <(...)) must NOT be rejected by Path.is_file()!
    fifo_p = tmp_path / "pipe_reads.fq"
    os.mkfifo(fifo_p)
    # Feed FIFO from background thread (carina_core opens once to peek, once to load — use a 2-pass feeder!)
    g_short = _make_genome(12000, seed=603)
    fq_bytes = "".join(f"@{n}\n{s}\n+\n{q}\n" for n, s, q in _sim_long_reads([g_short], depth=14, rlen=2500, err_rate=0.001, seed=604)).encode("ascii")
    stop_evt = threading.Event()
    def feed_fifo():
        # True ONE-SHOT pipe feed (exactly like bash `<(samtools fastq in.bam)`)!
        try:
            with open(fifo_p, "wb") as wf:
                wf.write(fq_bytes)
        except (BrokenPipeError, OSError):
            pass
    th = threading.Thread(target=feed_fifo, daemon=True)
    th.start()
    try:
        res_fifo = assemble(fifo_p, tmp_path / "fifo_out.fa", threads=2, quiet=True)
        assert res_fifo.n_contigs >= 1 and res_fifo.total_bp >= 10000
    finally:
        stop_evt.set()
        # Drain if writer blocked on last open
        try:
            fd = os.open(fifo_p, os.O_RDONLY | os.O_NONBLOCK)
            os.close(fd)
        except OSError:
            pass
        th.join(timeout=2.0)


def _core(*args: object, **kw: object) -> subprocess.CompletedProcess[str]:
    return subprocess.run([str(find_or_build_core()), *map(str, args), "--threads", "4"], capture_output=True, text=True, check=False, **kw)


def _with_snps(seq: str, every: int, seed: int) -> str:
    rng = random.Random(seed)
    out = list(seq)
    for pos in range(every // 2, len(out), every):
        out[pos] = rng.choice([b for b in "ACGT" if b != out[pos]])
    return "".join(out)


def _sim_pairs(g: str, n: int, seed: int) -> tuple[list[tuple[str, str, str]], list[tuple[str, str, str]]]:
    rng = random.Random(seed)
    r1, r2 = [], []
    for i in range(n):
        ins = rng.randint(360, 440)
        pos = rng.randint(0, len(g) - ins)
        frag = g[pos : pos + ins] if rng.random() < 0.5 else _revcomp(g[pos : pos + ins])
        r1.append((f"p{i}/1", frag[:150], "I" * 150))
        r2.append((f"p{i}/2", _revcomp(frag[-150:]), "I" * 150))
    return r1, r2


def _gunzips(path: Path) -> bool:
    return subprocess.run(["gzip", "-t", str(path)], check=False, capture_output=True).returncode == 0


def _gfa_segments(path: Path) -> dict[str, tuple[str, dict[str, str]]]:
    rows = [ln.split("\t") for ln in path.read_text(encoding="utf-8").splitlines() if ln.startswith("S\t")]
    return {r[1]: (r[2], {t[:5]: t[5:] for t in r[3:]}) for r in rows}


def test_checkpoint_of_a_trio_depends_on_the_parents(tmp_path: Path) -> None:
    """A checkpoint of the child alone, or of other parents, is not used for a trio, and one that ends after correction resumes to the same contigs."""
    h1 = _make_genome(30000, seed=701)
    h2 = _with_snps(h1, 400, seed=702)
    child, pat, mat = tmp_path / "child.fq", tmp_path / "pat.fq", tmp_path / "mat.fq"
    _write_fastq(child, _sim_long_reads([h1, h2], depth=20, rlen=5000, err_rate=0.015, seed=703))
    _write_fastq(pat, _sim_long_reads([h1], depth=30, rlen=5000, err_rate=0.001, seed=704))
    _write_fastq(mat, _sim_long_reads([h2], depth=30, rlen=5000, err_rate=0.001, seed=705))
    ckpt = tmp_path / "ckpt"

    def run(name: str, *extra: object, parents: tuple[Path, ...] = (pat, mat)) -> tuple[list[bytes], str]:
        outs = [tmp_path / f"{name}.{x}.fa" for x in ("all", "h1", "h2")]
        args = ["--paternal", parents[0], "--maternal", parents[1]] if parents else []
        p = _core("--reads", child, "--out", outs[0], "--hap1", outs[1], "--hap2", outs[2], *args, *extra)
        assert p.returncode == 0, p.stderr
        return [o.read_bytes() for o in outs], p.stderr

    fresh, _ = run("fresh")
    run("alone", "--checkpoint-dir", ckpt, parents=())
    after_alone, err = run("after_alone", "--checkpoint-dir", ckpt)
    assert "Resumed Stage B" not in err
    assert after_alone == fresh
    (ckpt / "ovl_state.bin").unlink()
    half, err = run("half", "--checkpoint-dir", ckpt)
    assert "Resumed Stage B" in err and "Resumed Stage C" not in err
    assert half == fresh
    whole, err = run("whole", "--checkpoint-dir", ckpt)
    assert "Resumed Stage B" in err and "Resumed Stage C" in err
    assert whole == fresh
    _, err = run("swapped", "--checkpoint-dir", ckpt, parents=(mat, pat))
    assert "Resumed Stage B" not in err


def test_checkpoint_of_one_parent_depends_on_which_one(tmp_path: Path) -> None:
    h1 = _make_genome(30000, seed=711)
    h2 = _with_snps(h1, 300, seed=712)
    child, parent, ckpt = tmp_path / "child.fq", tmp_path / "parent.fq", tmp_path / "ckpt"
    _write_fastq(child, _sim_long_reads([h1, h2], depth=20, rlen=4000, err_rate=0.002, seed=713))
    _write_fastq(parent, _sim_long_reads([h1], depth=30, rlen=4000, err_rate=0.001, seed=714))
    for role in ("--paternal", "--maternal"):
        p = _core("--reads", child, "--out", tmp_path / "o.fa", role, parent, "--checkpoint-dir", ckpt)
        assert p.returncode == 0, p.stderr
        assert "Resumed" not in p.stderr


@pytest.mark.parametrize("damage", ["ec_length", "ovl_length", "ec_byte", "ovl_byte", "ec_longer", "zero_raw", "zero_validated", "flip_validated", "short_validated"])
def test_damaged_checkpoint_is_rebuilt(tmp_path: Path, damage: str) -> None:
    """Whatever has happened to a checkpoint, the result is that of a run without one."""
    fq, ckpt = tmp_path / "r.fq", tmp_path / "ckpt"
    _write_fastq(fq, _sim_long_reads([_make_genome(16000, seed=721)], depth=16, rlen=3000, err_rate=0.003, seed=722))
    first = _core("--reads", fq, "--out", tmp_path / "a.fa", "--checkpoint-dir", ckpt)
    assert first.returncode == 0, first.stderr
    ec, ovl, raw, val = (ckpt / n for n in ("ec_state.bin", "ovl_state.bin", "raw_reads.2bit", "validated.2bit"))
    huge = struct.pack("<Q", 0x00FFFFFFFFFFFFFF)

    def put(path: Path, at: int, new: bytes) -> None:
        data = bytearray(path.read_bytes())
        data[at : at + len(new)] = new
        path.write_bytes(bytes(data))

    if damage == "ec_length":
        put(ec, 169, huge)
    elif damage == "ovl_length":
        put(ovl, 24, huge)
    elif damage in ("ec_byte", "ovl_byte"):
        path = ec if damage == "ec_byte" else ovl
        at = path.stat().st_size // 2
        put(path, at, bytes([path.read_bytes()[at] ^ 0x10]))
    elif damage == "ec_longer":
        ec.write_bytes(ec.read_bytes() + b"\0" * 64)
    elif damage in ("zero_raw", "zero_validated"):
        path = raw if damage == "zero_raw" else val
        path.write_bytes(b"\0" * path.stat().st_size)
    elif damage == "flip_validated":
        put(val, val.stat().st_size // 2, bytes([val.read_bytes()[val.stat().st_size // 2] ^ 0x01]))
    else:
        val.write_bytes(val.read_bytes()[:-1])
    again = _core("--reads", fq, "--out", tmp_path / "b.fa", "--checkpoint-dir", ckpt)
    assert again.returncode == 0, (again.returncode, again.stderr[-500:])
    assert f"Resumed Stage {'C' if damage.startswith('ovl') else 'B'}" not in again.stderr
    assert (tmp_path / "b.fa").read_bytes() == (tmp_path / "a.fa").read_bytes()
    assert not list(tmp_path.glob("*.carina_tmp.*"))
    third = _core("--reads", fq, "--out", tmp_path / "c.fa", "--checkpoint-dir", ckpt)
    assert "Resumed Stage B" in third.stderr and "Resumed Stage C" in third.stderr


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX file size limits")
def test_disk_failure_is_an_error_and_leaves_nothing(tmp_path: Path) -> None:
    """An exception from a failed write ends the core with exit code 2, not with an abort, and its scratch directory is removed."""
    fa = tmp_path / "r.fa"
    read = _make_genome(20000, seed=731)
    fa.write_text("".join(f">r{i}\n{read}\n" for i in range(1000)), encoding="ascii")

    def limit() -> None:
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (1 << 20, 1 << 20))

    p = _core("--reads", fa, "--out", tmp_path / "o.fa", preexec_fn=limit)
    assert p.returncode == 2, (p.returncode, p.stderr[-500:])
    assert "[ERROR]" in p.stderr
    assert not list(tmp_path.glob("*.carina_tmp.*"))


def test_checkpoint_resumes_a_thinned_library(tmp_path: Path) -> None:
    fq, ckpt = tmp_path / "deep.fq", tmp_path / "ckpt"
    _write_fastq(fq, _sim_long_reads([_make_genome(20000, seed=741)], depth=320, rlen=4000, err_rate=0.002, seed=742))
    cold = _core("--reads", fq, "--out", tmp_path / "cold.fa", "--checkpoint-dir", ckpt)
    assert cold.returncode == 0, cold.stderr
    assert "thinning retained" in cold.stderr
    warm = _core("--reads", fq, "--out", tmp_path / "warm.fa", "--checkpoint-dir", ckpt)
    assert warm.returncode == 0, warm.stderr
    assert "Resumed Stage B" in warm.stderr and "Resumed Stage C" in warm.stderr
    assert "thinning retained" not in warm.stderr
    assert (tmp_path / "warm.fa").read_bytes() == (tmp_path / "cold.fa").read_bytes()


def _two_lanes(tmp_path: Path, g: str, n: int, seed: int) -> tuple[list[Path], list[Path]]:
    r1, r2 = _sim_pairs(g, 2 * n, seed)
    firsts, seconds = [], []
    for lane in range(2):
        firsts.append(tmp_path / f"L{lane}_R1.fq")
        seconds.append(tmp_path / f"L{lane}_R2.fq")
        _write_fastq(firsts[-1], r1[lane * n : (lane + 1) * n])
        _write_fastq(seconds[-1], r2[lane * n : (lane + 1) * n])
    return firsts, seconds


def test_every_lane_of_second_mates_is_read_beside_long_reads(tmp_path: Path) -> None:
    g = _make_genome(20000, seed=751)
    long_fq = tmp_path / "long.fq"
    _write_fastq(long_fq, _sim_long_reads([g], depth=15, rlen=3000, err_rate=0.002, seed=752))
    r1, r2 = _two_lanes(tmp_path, g, 300, seed=753)
    res = assemble([long_fq, *r1], tmp_path / "o.fa", reads2=r2, threads=4, quiet=True)
    assert res.stats["n_short_reads"] == 1200
    # Lanes of unequal size are not paired across, whichever of them is the odd one, although the totals agree.
    _write_fastq(r2[0], [("x", g[:150], "I" * 150)] * 299)
    _write_fastq(r2[1], [("x", g[:150], "I" * 150)] * 301)
    p = _core("--reads", ",".join(map(str, [long_fq, *r1])), "--reads2", ",".join(map(str, r2)), "--out", tmp_path / "bad.fa")
    assert p.returncode == 2 and "[ERROR] Paired-end input mismatch" in p.stderr
    p = _core("--reads", long_fq, "--reads2", ",".join(map(str, r2)), "--out", tmp_path / "bad.fa")
    assert p.returncode == 2 and "[ERROR] Paired-end lane mismatch" in p.stderr
    assert not list(tmp_path.glob("*.carina_tmp.*"))


def test_a_long_read_in_any_lane_of_second_mates_is_seen(tmp_path: Path) -> None:
    g = _make_genome(20000, seed=761)
    r1, r2 = _two_lanes(tmp_path, g, 1200, seed=762)
    with r2[1].open("a", encoding="ascii") as fh:
        fh.write(f"@long\n{g[:3000]}\n+\n{'I' * 3000}\n")
    with r1[1].open("a", encoding="ascii") as fh:
        fh.write(f"@long\n{g[:150]}\n+\n{'I' * 150}\n")
    p = _core("--reads", ",".join(map(str, r1)), "--reads2", ",".join(map(str, r2)), "--out", tmp_path / "o.fa")
    assert p.returncode == 0, p.stderr
    assert "Loaded 1 long and 4801 short reads" in p.stderr or "assembled by themselves" in p.stderr


def _short_outputs(tmp_path: Path) -> dict[str, Path]:
    names = {"--out": "o.fa.gz", "--hap1": "h1.fa.gz", "--hap2": "h2.fa.gz", "--gfa": "o.gfa", "--gfa-noseq": "ns.gfa", "--gfa-hap1": "h1.gfa", "--gfa-hap2": "h2.gfa"}
    return {flag: tmp_path / name for flag, name in names.items()}


def _check_short_outputs(out: dict[str, Path]) -> None:
    assert all(_gunzips(out[f]) for f in ("--out", "--hap1", "--hap2"))
    contigs = _read_fasta_dict(out["--out"])
    assert sum(map(len, contigs.values())) >= 18000
    segments = _gfa_segments(out["--gfa"])
    assert {n: s for n, (s, _) in segments.items()} == contigs
    assert {n: (s, int(t["LN:i:"])) for n, (s, t) in _gfa_segments(out["--gfa-noseq"]).items()} == {n: ("*", len(s)) for n, s in contigs.items()}
    depth = {t["rd:i:"] for _, t in segments.values()}
    for h in ("1", "2"):
        haplotype = _gfa_segments(out[f"--gfa-hap{h}"])
        assert haplotype and {n: s for n, (s, _) in haplotype.items()} == _read_fasta_dict(out[f"--hap{h}"])
        for s, t in haplotype.values():
            assert t["hp:i:"] == h and int(t["LN:i:"]) == len(s) and t["rd:i:"] in depth and "KC:i:" in t and "dp:f:" in t


@pytest.mark.parametrize("one_long_read", [False, True])
def test_short_reads_write_every_output_asked_for(tmp_path: Path, one_long_read: bool) -> None:
    g = _make_genome(20000, seed=771)
    r1, r2 = _two_lanes(tmp_path, g, 1200, seed=772)
    reads = [*r1]
    if one_long_read:
        reads.insert(0, tmp_path / "long.fq")
        _write_fastq(reads[0], [("long", g[:900], "I" * 900)])
    out = _short_outputs(tmp_path)
    p = _core("--reads", ",".join(map(str, reads)), "--reads2", ",".join(map(str, r2)), *(x for kv in out.items() for x in kv))
    assert p.returncode == 0, p.stderr
    assert ("assembled by themselves" in p.stderr) == one_long_read
    _check_short_outputs(out)
    # The pairs are those of the lanes: nearly all contigs come out in one piece.
    assert len(_read_fasta_dict(out["--out"])) <= 3
    for flag in out:
        p = _core("--reads", ",".join(map(str, reads)), "--reads2", ",".join(map(str, r2)), "--out", tmp_path / "x.fa", flag, tmp_path / "missing" / out[flag].name)
        assert p.returncode == 2 and "[ERROR]" in p.stderr, flag


@pytest.mark.parametrize("reads", ["", "@r\n" + "A" * 700 + "\n+\n" + "I" * 700 + "\n"])
def test_nothing_to_assemble_writes_every_output_asked_for(tmp_path: Path, reads: str) -> None:
    fq = tmp_path / "r.fq"
    fq.write_text(reads, encoding="ascii")
    out = _short_outputs(tmp_path) | {"--primary": tmp_path / "p.fa.gz"}
    p = _core("--reads", fq, *(x for kv in out.items() for x in kv))
    assert p.returncode == 0, p.stderr
    for flag, path in out.items():
        if path.suffix == ".gz":
            assert _gunzips(path) and gzip.decompress(path.read_bytes()) == b""
        else:
            assert path.read_text(encoding="ascii") == "H\tVN:Z:1.0\n", flag
    for flag, path in out.items():
        p = _core("--reads", fq, "--out", tmp_path / "x.fa", flag, tmp_path / "missing" / path.name)
        assert p.returncode == 2 and "[ERROR]" in p.stderr, flag


class _Pipes:
    """Named pipes that give their content once, as <(...) does."""

    def __init__(self, directory: Path) -> None:
        self.directory, self.threads = directory, []

    def __call__(self, source: Path) -> Path:
        path = self.directory / f"{source.stem}.pipe"
        os.mkfifo(path)

        def feed() -> None:
            try:
                with path.open("wb") as fh:
                    fh.write(source.read_bytes())
            except OSError:
                pass

        self.threads.append((path, threading.Thread(target=feed, daemon=True)))
        self.threads[-1][1].start()
        return path

    def __enter__(self) -> "_Pipes":
        return self

    def __exit__(self, *_: object) -> None:
        for path, thread in self.threads:
            if thread.is_alive():
                os.close(os.open(path, os.O_RDONLY | os.O_NONBLOCK))
            thread.join(timeout=5.0)


def test_pipes_for_every_input(tmp_path: Path) -> None:
    """Every input can be a pipe: it is kept in --tmp-dir, nothing of it stays there, and no checkpoint is made of it."""
    h1 = _make_genome(30000, seed=781)
    h2 = _with_snps(h1, 300, seed=782)
    files = {n: tmp_path / f"{n}.fq" for n in ("reads", "ul", "h1", "h2", "paternal", "maternal")}
    _write_fastq(files["reads"], _sim_long_reads([h1, h2], depth=16, rlen=4000, err_rate=0.002, seed=783))
    _write_fastq(files["ul"], _sim_long_reads([h1, h2], depth=4, rlen=9000, err_rate=0.005, seed=784))
    for name, rows in zip(("h1", "h2"), _sim_hic_pairs([h1, h2], n_per_hap=120, seed=785)):
        _write_fastq(files[name], rows)
    _write_fastq(files["paternal"], _sim_long_reads([h1], depth=30, rlen=4000, err_rate=0.001, seed=786))
    _write_fastq(files["maternal"], _sim_long_reads([h2], depth=30, rlen=4000, err_rate=0.001, seed=787))
    plain = _core(*(x for n, f in files.items() for x in (f"--{n}", f)), "--out", tmp_path / "plain.fa")
    assert plain.returncode == 0, plain.stderr
    # The limit on what is kept elsewhere shows that --tmp-dir is used.
    scratch, elsewhere = tmp_path / "scratch" / "new", tmp_path / "not_there"
    with _Pipes(tmp_path) as pipe:
        piped = _core(*(x for n, f in files.items() for x in (f"--{n}", pipe(f))), "--out", tmp_path / "piped.fa", "--tmp-dir", scratch,
                      "--checkpoint-dir", tmp_path / "ckpt", env={**os.environ, "TMPDIR": str(elsewhere)}, timeout=300)
    assert piped.returncode == 0, piped.stderr
    assert (tmp_path / "piped.fa").read_bytes() == (tmp_path / "plain.fa").read_bytes()
    assert scratch.is_dir() and not list(scratch.iterdir())
    assert "[CARINA-CKPT] Input from a pipe" in piped.stderr and "Saved Stage" not in piped.stderr
    assert not (tmp_path / "ckpt" / "ec_state.bin").exists()


@pytest.mark.skipif(shutil.which("bash") is None, reason="bash is needed")
def test_process_substitution_on_the_command_line(tmp_path: Path) -> None:
    fq = tmp_path / "r.fq"
    _write_fastq(fq, _sim_long_reads([_make_genome(12000, seed=791)], depth=14, rlen=2500, err_rate=0.001, seed=792))
    src = str(Path(sys.modules["carina"].__file__).resolve().parents[1])
    env = {**os.environ, "PYTHONPATH": src, "CARINA_CORE_BIN": str(find_or_build_core())}
    p = subprocess.run(["bash", "-c", '"$0" -m carina.cli assemble -1 <(cat "$1") -o "$2" -t 2 --quiet', sys.executable, str(fq), str(tmp_path / "o.fa")],
                       env=env, capture_output=True, text=True, check=False, timeout=120)
    assert p.returncode == 0, p.stderr
    assert _fasta_stats(tmp_path / "o.fa")[1] >= 10000


def test_thread_count_is_at_least_one() -> None:
    for bad in (0, -3, False):
        with pytest.raises(ValueError):
            CarinaAssembler(threads=bad)
    assert [CarinaAssembler(threads=n).threads for n in (1, 5)] == [1, 5]


def test_v17_gfa_a_lines_name_input_reads_at_exact_contig_bases(tmp_path: Path) -> None:
    """A lines hold what the FASTQ calls each read and the bases of the finished contig that it covers, on a line and on a circle."""
    rng = random.Random(1701)
    line, circle = _make_genome(60000, seed=1702), _make_genome(30000, seed=1703)
    # Homopolymers make places in runs and places in bases differ by far.
    for g in (0, 1):
        s = list(line if g == 0 else circle)
        for at in range(500, len(s) - 500, 40):
            s[at:at + 6] = s[at] * 6
        if g == 0:
            line = "".join(s)
        else:
            circle = "".join(s)
    reads = []
    for genome, closed, n in ((line, False, 300), (circle, True, 150)):
        for i in range(n):
            length = rng.randrange(4000, 7000)
            at = rng.randrange(len(genome) if closed else len(genome) - length)
            s = (genome + genome)[at:at + length]
            s = "".join(c if rng.random() > 0.002 else rng.choice("ACGT") for c in s)
            if rng.random() < 0.5:
                s = _revcomp(s)
            if i % 10 == 0:
                s = s[:50] + "N" * 80 + s[130:]  # what comes before is a read too short to keep
            reads.append((f"m84/{len(reads)}/ccs", s, "I" * len(s)))
    fq = tmp_path / "in.fq.gz"
    _write_fastq(fq, [(f"{n} np:i:9", s, q) for n, s, q in reads])
    gfa = tmp_path / "out.gfa"
    assemble(fq, tmp_path / "out.fa", out_gfa=gfa, threads=4, quiet=True)
    by_name = {n: s for n, s, _ in reads}
    contigs: dict[str, str] = {}
    circular = set()
    checked = 0
    for ln in gfa.read_text().splitlines():
        f = ln.split("\t")
        if f[0] == "S":
            contigs[f[1]] = f[2]
        elif f[0] == "L":
            circular.add(f[1])
    assert len(circular) == 1 and len(contigs) == 2
    for ln in gfa.read_text().splitlines():
        f = ln.split("\t")
        if f[0] != "A":
            continue
        pos, beg, end = int(f[2]), int(f[5]), int(f[6])
        read = by_name[f[4]][beg:end]
        assert len(read) == end - beg >= 605
        if f[3] == "-":
            read = _revcomp(read)
        contig = contigs[f[1]]
        there = (contig + contig if f[1] in circular else contig)[pos:pos + len(read)]
        assert len(there) == len(read)
        same = sum(a == b for a, b in zip(read, there))
        assert same >= 0.98 * len(read), (f, same / len(read))
        checked += 1
    assert checked >= 20


def test_v17_short_read_gfa_states_the_coverage_of_every_contig(tmp_path: Path) -> None:
    """A plasmid that is read ten times as often as the chromosome says so in dp:f:, rd:i: and KC:i:."""
    rng = random.Random(1711)
    chromosome, plasmid = _make_genome(80000, seed=1712), _make_genome(6000, seed=1713)
    r1, r2 = [], []
    for genome, depth in ((chromosome, 40), (plasmid, 400)):
        for _ in range(depth * len(genome) // 300):
            at = rng.randrange(len(genome) - 400)
            frag = genome[at:at + 400]
            if rng.random() < 0.5:
                frag = _revcomp(frag)
            r1.append((f"p{len(r1)}/1", frag[:150], "I" * 150))
            r2.append((f"p{len(r2)}/2", _revcomp(frag[-150:]), "I" * 150))
    f1, f2, gfa = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz", tmp_path / "s.gfa"
    _write_fastq(f1, r1)
    _write_fastq(f2, r2)
    assert cli_main(["assemble", "-1", str(f1), "-2", str(f2), "-o", str(tmp_path / "s.fa"), "--gfa", str(gfa), "-t", "4", "--quiet"]) == 0
    seen = 0
    for ln in gfa.read_text().splitlines():
        f = ln.split("\t")
        if f[0] != "S" or len(f[2]) < 1000:
            continue
        tags = {x[:5]: float(x[5:]) for x in f[3:]}
        want = 400 if f[2][500:560] in plasmid + _revcomp(plasmid) else 40
        assert 0.8 * want <= tags["dp:f:"] <= 1.2 * want, (len(f[2]), tags)
        assert abs(tags["rd:i:"] - tags["dp:f:"]) <= 0.5 + 1e-6 and abs(tags["KC:i:"] - tags["dp:f:"] * len(f[2])) <= 0.01 * len(f[2]) + 1
        seen += want == 400
    assert seen >= 1
