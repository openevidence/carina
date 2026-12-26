"""Regression tests: truncated or misframed FASTQ/FASTA must fail closed instead of silently dropping reads."""

from __future__ import annotations

import gzip
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import carina
from carina.assembler import find_or_build_core


def _reads(n: int, length: int) -> list[tuple[str, str]]:
    rng = random.Random(7)
    genome = "".join(rng.choice("ACGT") for _ in range(4 * length))
    starts = [rng.randrange(len(genome) - length) for _ in range(n)]
    return [(genome[s : s + length], "I" * length) for s in starts]


def _fq(reads: list[tuple[str, str]]) -> str:
    return "".join(f"@r\n{s}\n+\n{q}\n" for s, q in reads)


def _fa(reads: list[tuple[str, str]]) -> str:
    return "".join(f">r\n{s}\n" for s, _ in reads)


def _malformed(reads: list[tuple[str, str]]) -> dict[str, str]:
    k = len(reads) // 2
    head, (seq, qual), tail = _fq(reads[:k]), reads[k], _fq(reads[k + 1 :])
    return {
        "trunc_seq": head + f"@r\n{seq[:-9]}",
        "trunc_plus": head + f"@r\n{seq}\n+\n",
        "trunc_qual": head + f"@r\n{seq}\n+\n{qual[:-9]}",
        "missing_plus": head + f"@r\n{seq}\n{qual}\n" + tail,
        "missing_header": head + f"{seq}\n+\n{qual}\n" + tail,
        "fasta_then_fastq": _fa(reads[:k]) + tail,
        "fastq_then_fasta": head + _fa(reads[k:]),
    }


def _run(tmp_path: Path, text: str, *extra: str, gz: bool = False) -> subprocess.CompletedProcess[str]:
    src = tmp_path / ("in.fastx.gz" if gz else "in.fastx")
    if gz:
        with gzip.open(src, "wb") as fh:
            fh.write(text.encode("ascii"))
    else:
        src.write_text(text, encoding="ascii")
    out = tmp_path / "out.fa"
    out.unlink(missing_ok=True)
    cmd = [str(find_or_build_core()), "--reads", str(src), "--out", str(out), "-t", "1", *extra]
    return subprocess.run(cmd, capture_output=True, text=True, timeout=120)


CASES = [
    "trunc_seq",
    "trunc_plus",
    "trunc_qual",
    "missing_plus",
    "missing_header",
    "fasta_then_fastq",
    "fastq_then_fasta",
]


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("length,extra", [(150, ()), (2000, ()), (2000, ("--external-mem",))], ids=["short", "long_default", "ext"])
def test_malformed_fastx_fails_closed(tmp_path: Path, case: str, length: int, extra: tuple[str, ...]) -> None:
    proc = _run(tmp_path, _malformed(_reads(40, length))[case], *extra)
    assert proc.returncode == 2 and "truncated input" in proc.stderr, proc.stderr
    assert not (tmp_path / "out.fa").exists()


@pytest.mark.parametrize(
    "text",
    ["@r", "@r\nACGT", "@r\nACGT\n+\n", "@r\nACGT\n+\nII", "@r\nACGT\nIIII\n"],
    ids=["header_only", "seq_only", "missing_qual", "short_qual", "missing_plus"],
)
def test_single_record_truncated_fastq_fails_closed(tmp_path: Path, text: str) -> None:
    proc = _run(tmp_path, text)
    assert proc.returncode == 2 and "truncated input" in proc.stderr, proc.stderr
    assert not (tmp_path / "out.fa").exists()


@pytest.mark.parametrize("case", ["trunc_qual", "fasta_then_fastq", "fastq_then_fasta"])
@pytest.mark.parametrize("length,extra", [(150, ()), (2000, ()), (2000, ("--external-mem",))], ids=["short", "long_default", "ext"])
def test_gzipped_malformed_fastx_fails_closed(tmp_path: Path, case: str, length: int, extra: tuple[str, ...]) -> None:
    proc = _run(tmp_path, _malformed(_reads(40, length))[case], *extra, gz=True)
    assert proc.returncode == 2 and "truncated input" in proc.stderr, proc.stderr
    assert not (tmp_path / "out.fa").exists()


@pytest.mark.parametrize("case", ["trunc_qual", "fastq_then_fasta", "single_trunc"])
def test_malformed_paired_and_parental_fail_closed(tmp_path: Path, case: str) -> None:
    core = str(find_or_build_core())
    short_reads = _reads(40, 150)
    long_reads = _reads(40, 2000)
    bad_short = "@r\nACGT\n+\n" if case == "single_trunc" else _malformed(short_reads)[case]

    # Paired-end: valid R1, malformed R2
    r1, r2, out_pe = tmp_path / "r1.fq", tmp_path / "r2.fq", tmp_path / "pe.fa"
    r1.write_text(_fq(short_reads), encoding="ascii")
    r2.write_text(bad_short, encoding="ascii")
    proc_pe = subprocess.run([core, "-1", str(r1), "-2", str(r2), "-o", str(out_pe), "-t", "1"], capture_output=True, text=True, timeout=120)
    assert proc_pe.returncode == 2 and "truncated" in proc_pe.stderr.lower() and not out_pe.exists(), proc_pe.stderr

    # Parental with non-empty long-read proband (exercises trio_hapmer -> read_fastq_file)
    child, par, out_trio = tmp_path / "child.fq", tmp_path / "par.fq", tmp_path / "trio.fa"
    child.write_text(_fq(long_reads), encoding="ascii")
    par.write_text(bad_short, encoding="ascii")
    for flag in ("--maternal", "--paternal"):
        proc_p = subprocess.run([core, "-1", str(child), flag, str(par), "-o", str(out_trio), "-t", "1"], capture_output=True, text=True, timeout=120)
        assert proc_p.returncode == 2 and "truncated input" in proc_p.stderr and not out_trio.exists(), proc_p.stderr

    # Parental with empty proband (exercises main.cpp empty-proband peek_seq_file check)
    empty = tmp_path / "empty.fq"
    empty.write_text("", encoding="ascii")
    proc_ep = subprocess.run([core, "-1", str(empty), "--maternal", str(par), "-o", str(out_trio), "-t", "1"], capture_output=True, text=True, timeout=120)
    assert proc_ep.returncode == 2 and "maternal input" in proc_ep.stderr and not out_trio.exists(), proc_ep.stderr


def test_malformed_ul_fasta_then_fastq_fails_closed(tmp_path: Path) -> None:
    """Two valid FASTA records clear upfront peek_seq_file(rp, 1), then SeqStream::next must reject trailing FASTQ."""
    core = str(find_or_build_core())
    long_reads = _reads(40, 2000)
    proband = tmp_path / "proband.fq"
    ul = tmp_path / "ul_mixed.fa"
    out = tmp_path / "out.fa"
    proband.write_text(_fq(long_reads), encoding="ascii")
    ul.write_text(_fa(long_reads[:2]) + _fq(long_reads[2:4]), encoding="ascii")
    proc = subprocess.run([core, "-1", str(proband), "--ul", str(ul), "-o", str(out), "-t", "1"], capture_output=True, text=True, timeout=120)
    assert proc.returncode == 2 and "ONT-UL" in proc.stderr and not out.exists(), proc.stderr


@pytest.mark.parametrize("length,extra", [(150, ()), (2000, ()), (2000, ("--external-mem",))], ids=["short", "long_default", "ext"])
def test_wellformed_fastx_variants_match(tmp_path: Path, length: int, extra: tuple[str, ...]) -> None:
    reads = _reads(40, length)
    text = _fq(reads)
    outs = set()
    for variant in (text, text[:-1], text.replace("\n", "\r\n"), text + "\n", text + "@empty\n\n+\n"):
        proc = _run(tmp_path, variant, *extra)
        assert proc.returncode == 0, proc.stderr
        data = (tmp_path / "out.fa").read_bytes()
        assert data.startswith(b">") and len(data) > 100
        outs.add(data)
    assert len(outs) == 1

    # Valid Phred+33 quality strings containing "@", "+", and ">" must be accepted across all loaders
    special_q = "".join("@+>"[i % 3] for i in range(length))
    proc_q = _run(tmp_path, _fq([(s, special_q) for s, _ in reads]), *extra)
    assert proc_q.returncode == 0, proc_q.stderr
    assert (tmp_path / "out.fa").read_bytes().startswith(b">")

    # Multi-line wrapped FASTA must match single-line FASTA with non-empty output
    fa_single = _fa(reads)
    fa_wrapped = "".join(">r\n" + "\n".join(s[i : i + 60] for i in range(0, len(s), 60)) + "\n" for s, _ in reads)
    p1 = _run(tmp_path, fa_single, *extra)
    assert p1.returncode == 0, p1.stderr
    d1 = (tmp_path / "out.fa").read_bytes()
    p2 = _run(tmp_path, fa_wrapped, *extra)
    assert p2.returncode == 0, p2.stderr
    d2 = (tmp_path / "out.fa").read_bytes()
    assert d1 == d2 and d1.startswith(b">") and len(d1) > 100


def _build_direct_readers_probe(tmp_path: Path) -> Path:
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        pytest.skip("C++20 compiler not available for direct reader probe")
    inc_dir = Path(carina.__file__).resolve().parent / "cpp" / "include"
    src, exe = tmp_path / "probe_fastx_readers.cpp", tmp_path / "probe_fastx_readers"
    src.write_text(
        r"""#include "carina/carina_short_multik.hpp"
#include "carina/common.hpp"
#include "carina/v10/kmer_spectrum.hpp"
#include "carina/v10/ul_hic_hooks.hpp"
#include <iostream>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 3) return 99;
    std::string mode = argv[1];
    std::string path = argv[2];
    if (mode == "short") {
        std::vector<uint8_t> bases;
        std::vector<uint64_t> offsets{0};
        bool ok = carina_short::detail::load_single_seqfile(path, bases, offsets);
        std::cout << (ok ? "OK" : "FAIL") << " " << (offsets.size() - 1) << "\n";
        return ok ? 0 : 1;
    }
    if (mode == "inmem") {
        std::vector<std::pair<std::string, std::string>> recs;
        bool ok = carina::read_fastq_file(path, recs);
        std::cout << (ok ? "OK" : "FAIL") << " " << recs.size() << "\n";
        return ok ? 0 : 1;
    }
    if (mode == "spectrum") {
        auto sp = carina::v10::estimate_hpc_spectrum_from_file(path);
        std::cout << (sp.ok ? "OK" : "FAIL") << " " << sp.n_reads << " " << sp.total_acgt << "\n";
        return sp.ok ? 0 : 1;
    }
    if (mode == "seqstream") {
        carina::v10::hook_detail::SeqStream ss;
        if (!ss.open(path)) {
            std::cout << "FAIL 0\n";
            return 1;
        }
        std::string seq;
        size_t non_empty = 0;
        while (ss.next(seq)) {
            if (!seq.empty()) ++non_empty;
        }
        bool ok = ss.close();
        std::cout << (ok ? "OK" : "FAIL") << " " << non_empty << "\n";
        return ok ? 0 : 1;
    }
    return 98;
}
""",
        encoding="utf-8",
    )
    cmd = [cxx, "-O2", "-std=c++20", "-Wno-unknown-pragmas", f"-I{inc_dir}"]
    prefix = Path(sys.prefix)
    inc, lib = prefix / "include", prefix / "lib"
    if (inc / "zlib.h").is_file():
        cmd += [f"-I{inc}", f"-L{lib}", f"-Wl,-rpath,{lib}"]
    subprocess.run(cmd + [str(src), "-o", str(exe), "-lz"], check=True, capture_output=True, text=True)
    return exe


@pytest.mark.parametrize("mode", ["short", "inmem", "spectrum", "seqstream"])
def test_direct_readers_framing(tmp_path: Path, mode: str) -> None:
    """Exercise load_single_seqfile, read_fastq_file, estimate_hpc_spectrum_from_file, and SeqStream directly."""
    probe = _build_direct_readers_probe(tmp_path)
    reads = _reads(40, 150)
    bad_cases = dict(_malformed(reads))
    bad_cases["leading_stray"] = "#comment\n" + _fq(reads)
    bad_cases["single_trunc"] = "@r\nACGT\n+\n"
    for name, text in bad_cases.items():
        src = tmp_path / f"{mode}_{name}.fastx"
        src.write_text(text, encoding="ascii")
        proc = subprocess.run([str(probe), mode, str(src)], capture_output=True, text=True, timeout=30)
        assert proc.returncode == 1 and proc.stdout.startswith("FAIL"), (mode, name, proc.stdout, proc.stderr)

    # Valid FASTQ with @/+/> in quality strings and trailing zero-length FASTQ record both succeed
    special_q = "".join("@+>"[i % 3] for i in range(150))
    ok_fq = tmp_path / f"{mode}_ok_special.fq"
    ok_fq.write_text(_fq([(s, special_q) for s, _ in reads]) + "@empty\n\n+\n", encoding="ascii")
    proc_fq = subprocess.run([str(probe), mode, str(ok_fq)], capture_output=True, text=True, timeout=30)
    exp_fq = "OK 41" if mode == "short" else ("OK 40 6000" if mode == "spectrum" else "OK 40")
    assert proc_fq.returncode == 0 and proc_fq.stdout.strip() == exp_fq, (mode, proc_fq.stdout, proc_fq.stderr)

    # Multi-line wrapped FASTA matches single-line FASTA
    ok_fa_s = tmp_path / f"{mode}_ok_single.fa"
    ok_fa_w = tmp_path / f"{mode}_ok_wrap.fa"
    ok_fa_s.write_text(_fa(reads), encoding="ascii")
    ok_fa_w.write_text("".join(">r\n" + "\n".join(s[i : i + 60] for i in range(0, len(s), 60)) + "\n" for s, _ in reads), encoding="ascii")
    p_s = subprocess.run([str(probe), mode, str(ok_fa_s)], capture_output=True, text=True, timeout=30)
    p_w = subprocess.run([str(probe), mode, str(ok_fa_w)], capture_output=True, text=True, timeout=30)
    exp_fa = "OK 40 6000" if mode == "spectrum" else "OK 40"
    assert p_s.returncode == 0 and p_w.returncode == 0 and p_s.stdout.strip() == p_w.stdout.strip() == exp_fa, (mode, p_s.stdout, p_w.stdout)
