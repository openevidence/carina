"""Regression tests for corrupt BAM header integer-overflow, OOM, and record-geometry bounds."""
from __future__ import annotations

import os
import resource
import shutil
import struct
import subprocess
import sys
import zlib
from pathlib import Path

import pytest

import carina
from carina.assembler import find_or_build_core


def _bgzf_block(payload: bytes) -> bytes:
    co = zlib.compressobj(6, zlib.DEFLATED, -15)
    cdata = co.compress(payload) + co.flush()
    hdr = b"\x1f\x8b\x08\x04" + b"\x00" * 6 + struct.pack("<H", 6) + b"BC" + struct.pack("<HH", 2, len(cdata) + 25)
    ftr = struct.pack("<II", zlib.crc32(payload) & 0xFFFFFFFF, len(payload) & 0xFFFFFFFF)
    return hdr + cdata + ftr


def _write_bgzf(path: Path, raw: bytes) -> Path:
    chunks = [raw[i : i + 65000] for i in range(0, len(raw), 65000)] or [b""]
    path.write_bytes(b"".join(_bgzf_block(c) for c in chunks) + _bgzf_block(b""))
    return path


def _make_valid_bam_rec(seq: str, name: bytes = b"r1") -> bytes:
    l_seq = len(seq)
    lut = {"A": 1, "C": 2, "G": 4, "T": 8}
    enc = bytearray((l_seq + 1) // 2)
    for i, ch in enumerate(seq):
        enc[i // 2] |= lut.get(ch, 15) << (4 if i % 2 == 0 else 0)
    rname = name + b"\x00"
    body = struct.pack("<iiBBBBHHiiii", -1, -1, len(rname), 0, 0, 0, 0, 0x4, l_seq, -1, -1, 0)
    rec = body + rname + bytes(enc) + bytes([30] * l_seq)
    return struct.pack("<I", len(rec)) + rec


def _limit_as() -> None:
    if sys.platform.startswith("linux"):
        lim = 512 * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (lim, lim))


def _build_visit_bam_probe(tmp_path: Path) -> Path:
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        pytest.skip("C++20 compiler not available for direct visit_bam probe")
    repo_inc = Path(__file__).resolve().parent.parent / "src" / "carina" / "cpp" / "include"
    inc_dir = repo_inc if repo_inc.is_dir() else Path(carina.__file__).resolve().parent / "cpp" / "include"
    src, exe = tmp_path / "probe_visit_bam.cpp", tmp_path / "probe_visit_bam"
    src.write_text(
        r"""#include "carina/common.hpp"
#include <iostream>
#include <new>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 2) return 99;
    std::vector<std::pair<std::string, std::string>> reads;
    try {
        bool ok = carina::visit_bam(argv[1], [&](std::string&& s, std::string&& q) { reads.emplace_back(std::move(s), std::move(q)); return true; });
        std::cout << (ok ? "OK" : "FAIL") << " " << reads.size() << "\n";
        return ok ? 0 : 1;
    } catch (const std::bad_alloc&) {
        std::cerr << "bad_alloc\n";
        return 3;
    }
}
""",
        encoding="utf-8",
    )
    cmd = [cxx, "-O2", "-std=c++20", f"-I{inc_dir}"]
    prefix = Path(sys.prefix)
    if (prefix / "include" / "zlib.h").is_file():
        cmd += [f"-I{prefix / 'include'}", f"-L{prefix / 'lib'}", f"-Wl,-rpath,{prefix / 'lib'}"]
    subprocess.run(cmd + [str(src), "-o", str(exe), "-lz"], check=True, capture_output=True, text=True)
    return exe


def test_bam_u32_l_name_wraparound_fails_cleanly_without_4gb_alloc(tmp_path: Path) -> None:
    core, out = str(find_or_build_core()), tmp_path / "out.fa"
    # l_name = 0xFFFFFFFD wraps (uint32_t)(l_name + 4) to 1 in the reader, then allocates ~4 GiB in visit_bam.
    bam = _write_bgzf(tmp_path / "wrap.bam", b"BAM\x01" + struct.pack("<IiI", 0, 1, 0xFFFFFFFD) + b"X")
    proc = subprocess.run([core, "--reads", str(bam), "--out", str(out), "--threads", "1"],
                          capture_output=True, text=True, timeout=15, preexec_fn=_limit_as)
    assert proc.returncode == 2 and "corrupt/truncated input" in proc.stderr and not out.exists(), proc.stderr


def test_bam_corrupt_record_after_long_read_fails_closed(tmp_path: Path) -> None:
    core, out = str(find_or_build_core()), tmp_path / "out.fa"
    # First read >= 2 kb triggers early exit in the reader; second record has truncated l_seq > block_size.
    rec1 = _make_valid_bam_rec(("ACGTACGTGCATGCTAGCTAGCATGC" * 90)[:2200], b"long1")
    bad_body = struct.pack("<iiBBBBHHiiii", -1, -1, 2, 0, 0, 0, 0, 0x4, 1000, -1, -1, 0) + b"b\x00\x00\x00"
    bam = _write_bgzf(tmp_path / "bad_rec2.bam", b"BAM\x01" + struct.pack("<Ii", 0, 0) + rec1 + struct.pack("<I", len(bad_body)) + bad_body)
    proc = subprocess.run([core, "--reads", str(bam), "--out", str(out), "--threads", "1"],
                          capture_output=True, text=True, timeout=15)
    assert proc.returncode == 2 and "Cannot open or read" in proc.stderr and not out.exists(), proc.stderr


def test_bam_4gb_l_text_header_fails_cleanly_without_oom(tmp_path: Path) -> None:
    core, out = str(find_or_build_core()), tmp_path / "out.fa"
    bam = _write_bgzf(tmp_path / "huge_l_text.bam", b"BAM\x01" + struct.pack("<I", 0xFFFFFFF0) + b"header")
    proc = subprocess.run([core, "--reads", str(bam), "--out", str(out), "--threads", "1"],
                          capture_output=True, text=True, timeout=15, preexec_fn=_limit_as)
    assert proc.returncode == 2 and "corrupt/truncated input" in proc.stderr and "bad_alloc" not in proc.stderr and not out.exists(), proc.stderr


def test_bam_negative_n_ref_fails_cleanly(tmp_path: Path) -> None:
    core, out = str(find_or_build_core()), tmp_path / "out.fa"
    bam = _write_bgzf(tmp_path / "neg_nref.bam", b"BAM\x01" + struct.pack("<Ii", 0, -5))
    proc = subprocess.run([core, "--reads", str(bam), "--out", str(out), "--threads", "1"],
                          capture_output=True, text=True, timeout=15, preexec_fn=_limit_as)
    assert proc.returncode == 2 and "corrupt/truncated input" in proc.stderr and not out.exists(), proc.stderr


def test_visit_bam_direct_rejects_huge_l_text_negative_n_ref_and_corrupt_records(tmp_path: Path) -> None:
    probe = _build_visit_bam_probe(tmp_path)
    valid_bam = _write_bgzf(tmp_path / "valid.bam", b"BAM\x01" + struct.pack("<Ii", 0, 0) + _make_valid_bam_rec("ACGTACGTACGT"))
    ok_res = subprocess.run([str(probe), str(valid_bam)], capture_output=True, text=True, timeout=15)
    assert ok_res.returncode == 0 and ok_res.stdout.strip() == "OK 1", (ok_res.returncode, ok_res.stdout, ok_res.stderr)

    bad_body = struct.pack("<iiBBBBHHiiii", -1, -1, 2, 0, 0, 0, 0, 0x4, 1000, -1, -1, 0) + b"b\x00\x00\x00"
    cases = [
        _write_bgzf(tmp_path / "direct_huge_l_text.bam", b"BAM\x01" + struct.pack("<I", 0xFFFFFFF0) + b"header"),
        _write_bgzf(tmp_path / "direct_neg_nref.bam", b"BAM\x01" + struct.pack("<Ii", 0, -5)),
        _write_bgzf(tmp_path / "direct_huge_l_name.bam", b"BAM\x01" + struct.pack("<IiI", 0, 1, 0xFFFFFFFD) + b"X"),
        _write_bgzf(tmp_path / "direct_bad_rec.bam", b"BAM\x01" + struct.pack("<Ii", 0, 0) + struct.pack("<I", len(bad_body)) + bad_body),
    ]
    for bam in cases:
        res = subprocess.run([str(probe), str(bam)], capture_output=True, text=True, timeout=15, preexec_fn=_limit_as)
        assert res.returncode == 1 and res.stdout.strip() == "FAIL 0" and "bad_alloc" not in res.stderr, (
            bam.name, res.returncode, res.stdout, res.stderr
        )
