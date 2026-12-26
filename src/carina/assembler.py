"""Python interface and native C++20/OpenMP driver for CARINA."""

from __future__ import annotations

from dataclasses import dataclass, field
import json
import os
import platform
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Any, Sequence


@dataclass
class AssemblyResult:
    """Structured output of a CARINA de novo genome assembly run."""

    fasta_path: Path
    gfa_path: Path | None
    stats_path: Path | None
    n_contigs: int
    total_bp: int
    n50: int
    n_circular: int
    regimes_detected: int
    mode: str
    elapsed_s: float
    stats: dict[str, Any] = field(default_factory=dict)
    hap1_fasta_path: Path | None = None
    hap2_fasta_path: Path | None = None
    primary_fasta_path: Path | None = None
    trio_mode: str = "proband_only"
    unphased_joins_path: Path | None = None


def _pkg_dir() -> Path:
    return Path(__file__).resolve().parent


def _supports_openmp(cxx: str) -> bool:
    """Return True if the selected C++20 compiler links OpenMP cleanly."""
    proc = subprocess.run(
        [cxx, "-x", "c++", "-std=c++20", "-fopenmp", "-", "-o", os.devnull],
        input="#include <omp.h>\nint main() { return omp_get_max_threads() < 1; }\n",
        capture_output=True,
        text=True,
    )
    return proc.returncode == 0


def _normalize_input_paths(
    value: str | os.PathLike[str] | Sequence[str | os.PathLike[str]] | None,
    label: str,
) -> list[str]:
    """Normalize an optional single path, comma-separated string, or sequence of paths."""
    if value is None:
        return []
    raw_items = [value] if isinstance(value, (str, os.PathLike)) else list(value)
    if not raw_items:
        raise ValueError(f"No {label} files provided")
    parts: list[str] = []
    for item in raw_items:
        s = str(item)
        if not s.strip():
            raise ValueError(f"Empty {label} file path provided")
        for tok in s.split(","):
            t = tok.strip()
            if not t:
                raise ValueError(f"Empty {label} file path in comma-separated list: {s}")
            parts.append(t)
    for rp in parts:
        if not Path(rp).is_file():
            raise FileNotFoundError(f"{label} file not found: {rp}")
    return parts


def find_or_build_core(force_rebuild: bool = False) -> Path:
    """Locate the compiled `carina_core` C++20/OpenMP binary, compiling on demand if needed."""
    env_bin = os.environ.get("CARINA_CORE_BIN")
    if env_bin and not force_rebuild and os.path.isfile(env_bin) and os.access(env_bin, os.X_OK):
        return Path(env_bin)

    bundled = _pkg_dir() / "_bin" / "carina_core"
    if bundled.is_file() and os.access(bundled, os.X_OK) and not force_rebuild:
        return bundled

    cache_bin = Path(os.environ.get("CARINA_CACHE_DIR", Path.home() / ".cache" / "carina")) / "carina_core"
    if cache_bin.is_file() and os.access(cache_bin, os.X_OK) and not force_rebuild:
        return cache_bin

    src_main = _pkg_dir() / "cpp" / "src" / "main.cpp"
    inc_dir = _pkg_dir() / "cpp" / "include"
    if not src_main.is_file():
        raise FileNotFoundError(f"CARINA C++ source not found at {src_main}")

    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        raise RuntimeError("No C++20 compiler (g++ or clang++) found to build carina_core.")

    target = bundled if os.access(bundled.parent if bundled.parent.exists() else _pkg_dir(), os.W_OK) else cache_bin
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp_out = target.with_suffix(f".{os.getpid()}.tmp")

    cmd = [cxx, "-O3", "-std=c++20", "-ffp-contract=off", f"-I{inc_dir}"]
    if platform.system() != "Darwin":
        if _supports_openmp(cxx):
            cmd.append("-fopenmp")
        else:
            cmd.append("-Wno-unknown-pragmas")
    else:
        omp_added = False
        for omp_prefix in ("/opt/homebrew/opt/libomp", "/usr/local/opt/libomp"):
            if os.path.isdir(omp_prefix):
                cmd += ["-Xpreprocessor", "-fopenmp", f"-I{omp_prefix}/include", f"-L{omp_prefix}/lib", "-lomp"]
                omp_added = True
                break
        if not omp_added:
            cmd.append("-Wno-unknown-pragmas")
    prefix = Path(sys.prefix)
    if (prefix / "include" / "zlib.h").is_file():
        cmd += [f"-I{prefix / 'include'}", f"-L{prefix / 'lib'}", f"-Wl,-rpath,{prefix / 'lib'}"]
    cmd += [str(src_main), "-o", str(tmp_out), "-lz"]
    subprocess.run(cmd, check=True)
    tmp_out.replace(target)
    return target


def _fasta_stats(fasta_path: Path) -> tuple[int, int, int]:
    lens: list[int] = []
    cur = 0
    if not fasta_path.is_file() or fasta_path.stat().st_size == 0:
        return 0, 0, 0
    with fasta_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur > 0:
                    lens.append(cur)
                cur = 0
            else:
                cur += len(line.strip())
    if cur > 0:
        lens.append(cur)
    if not lens:
        return 0, 0, 0
    lens.sort(reverse=True)
    tot = sum(lens)
    acc = 0
    n50 = 0
    for l in lens:
        acc += l
        if acc * 2 >= tot:
            n50 = l
            break
    return len(lens), tot, n50


class CarinaAssembler:
    """Zero-tuning, haplotype-resolved de novo genome assembler."""

    def __init__(self, threads: int | None = None) -> None:
        self.threads = int(threads or min(16, os.cpu_count() or 4))
        self.core_bin = find_or_build_core()

    def assemble(
        self,
        reads: str | os.PathLike[str] | Sequence[str | os.PathLike[str]],
        out_fasta: str | os.PathLike[str],
        *,
        reads2: str | os.PathLike[str] | None = None,
        maternal: str | os.PathLike[str] | None = None,
        paternal: str | os.PathLike[str] | None = None,
        out_primary: str | os.PathLike[str] | None = None,
        out_hap1: str | os.PathLike[str] | None = None,
        out_hap2: str | os.PathLike[str] | None = None,
        hap1_yak: str | os.PathLike[str] | None = None,
        hap2_yak: str | os.PathLike[str] | None = None,
        ul: str | os.PathLike[str] | Sequence[str | os.PathLike[str]] | None = None,
        hic1: str | os.PathLike[str] | Sequence[str | os.PathLike[str]] | None = None,
        hic2: str | os.PathLike[str] | Sequence[str | os.PathLike[str]] | None = None,
        tmp_dir: str | os.PathLike[str] | None = None,
        external_mem: bool = False,
        out_gfa: str | os.PathLike[str] | None = None,
        out_stats: str | os.PathLike[str] | None = None,
        out_unphased_joins: str | os.PathLike[str] | None = None,
    ) -> AssemblyResult:
        """Assemble raw FASTQ/FASTA/uBAM reads into phased contigs."""
        raw_items = [reads] if isinstance(reads, (str, os.PathLike)) else list(reads)
        read_parts = [p.strip() for item in raw_items for p in str(item).split(",") if p.strip()]
        if not read_parts:
            raise FileNotFoundError("No input read files provided")
        for rp in read_parts:
            if not Path(rp).is_file():
                raise FileNotFoundError(f"Input read file not found: {rp}")
        r1 = ",".join(read_parts)
        r2 = Path(reads2) if reads2 is not None else None
        if r2 is not None and not r2.is_file():
            raise FileNotFoundError(f"Second paired-end read file not found: {r2}")
        mat_p = Path(maternal) if maternal is not None else None
        if mat_p is not None and not mat_p.is_file():
            raise FileNotFoundError(f"Maternal read file not found: {mat_p}")
        pat_p = Path(paternal) if paternal is not None else None
        if pat_p is not None and not pat_p.is_file():
            raise FileNotFoundError(f"Paternal read file not found: {pat_p}")
        if (hap1_yak is None) != (hap2_yak is None):
            raise ValueError("Both hap1_yak and hap2_yak must be provided together for Trio .yak mode")
        ul_parts = _normalize_input_paths(ul, "ONT-UL")
        if (hic1 is None) != (hic2 is None):
            raise ValueError("Both hic1 and hic2 must be provided together for Hi-C phasing")
        hic1_parts = _normalize_input_paths(hic1, "Hi-C R1")
        hic2_parts = _normalize_input_paths(hic2, "Hi-C R2")
        if len(hic1_parts) != len(hic2_parts):
            raise ValueError(
                f"hic1 and hic2 must list the same number of paired files ({len(hic1_parts)} vs {len(hic2_parts)})"
            )

        out_fa = Path(out_fasta)
        out_fa.parent.mkdir(parents=True, exist_ok=True)
        pri_p = Path(out_primary) if out_primary is not None else None
        if pri_p is not None:
            pri_p.parent.mkdir(parents=True, exist_ok=True)
        h1_p = Path(out_hap1) if out_hap1 is not None else None
        if h1_p is not None:
            h1_p.parent.mkdir(parents=True, exist_ok=True)
        h2_p = Path(out_hap2) if out_hap2 is not None else None
        if h2_p is not None:
            h2_p.parent.mkdir(parents=True, exist_ok=True)
        gfa_p = Path(out_gfa) if out_gfa is not None else None
        if gfa_p is not None:
            gfa_p.parent.mkdir(parents=True, exist_ok=True)
        joins_p = Path(out_unphased_joins) if out_unphased_joins is not None else None
        if joins_p is not None:
            joins_p.parent.mkdir(parents=True, exist_ok=True)

        cleanup_stats = False
        if out_stats is not None:
            st_p = Path(out_stats)
            st_p.parent.mkdir(parents=True, exist_ok=True)
        else:
            fd, tmp_name = tempfile.mkstemp(prefix="carina_stats_", suffix=".json")
            os.close(fd)
            st_p = Path(tmp_name)
            cleanup_stats = True

        cmd = [
            str(self.core_bin),
            "--reads",
            str(r1),
            "--out",
            str(out_fa),
            "--stats",
            str(st_p),
            "--threads",
            str(self.threads),
        ]
        if r2 is not None:
            cmd += ["--reads2", str(r2)]
        if mat_p is not None:
            cmd += ["--maternal", str(mat_p)]
        if pat_p is not None:
            cmd += ["--paternal", str(pat_p)]
        if pri_p is not None:
            cmd += ["--primary", str(pri_p)]
        if h1_p is not None:
            cmd += ["--out-hap1", str(h1_p)]
        if h2_p is not None:
            cmd += ["--out-hap2", str(h2_p)]
        if hap1_yak is not None and hap2_yak is not None:
            cmd += ["--hap1-yak", str(hap1_yak), "--hap2-yak", str(hap2_yak)]
        for up in ul_parts:
            cmd += ["--ul", up]
        for h1p in hic1_parts:
            cmd += ["--h1", h1p]
        for h2p in hic2_parts:
            cmd += ["--h2", h2p]
        if tmp_dir is not None:
            cmd += ["--tmp-dir", str(tmp_dir)]
        if external_mem:
            cmd += ["--external-mem"]
        if gfa_p is not None:
            cmd += ["--gfa", str(gfa_p)]
        if joins_p is not None:
            cmd += ["--unphased-joins", str(joins_p)]

        t0 = time.perf_counter()
        proc = subprocess.run(cmd, capture_output=True, text=True)
        elapsed = time.perf_counter() - t0
        if proc.returncode != 0:
            if cleanup_stats and st_p.exists():
                st_p.unlink()
            raise RuntimeError(
                f"carina_core exited with code {proc.returncode}:\n{proc.stderr[-1000:]}"
            )

        stats: dict[str, Any] = {}
        if st_p.is_file() and st_p.stat().st_size > 0:
            stats = json.loads(st_p.read_text(encoding="utf-8"))
        if cleanup_stats and st_p.exists():
            st_p.unlink()

        n_ctgs, tot_bp, n50 = _fasta_stats(out_fa)
        return AssemblyResult(
            fasta_path=out_fa,
            gfa_path=gfa_p,
            stats_path=None if cleanup_stats else st_p,
            n_contigs=n_ctgs,
            total_bp=tot_bp,
            n50=n50,
            n_circular=int(stats.get("n_circular", 0)),
            regimes_detected=int(stats.get("regimes_M", 0)),
            mode=str(stats.get("mode", "unknown")),
            elapsed_s=round(elapsed, 3),
            stats=stats,
            hap1_fasta_path=h1_p,
            hap2_fasta_path=h2_p,
            primary_fasta_path=pri_p,
            unphased_joins_path=joins_p,
            trio_mode=("full_trio" if stats.get("trio_mode") is True else ("proband_only" if stats.get("trio_mode") is False else str(stats.get("trio_mode", "full_trio" if hap1_yak is not None else "proband_only")))),
        )


def assemble(
    reads: str | os.PathLike[str] | Sequence[str | os.PathLike[str]],
    out_fasta: str | os.PathLike[str],
    *,
    reads2: str | os.PathLike[str] | None = None,
    maternal: str | os.PathLike[str] | None = None,
    paternal: str | os.PathLike[str] | None = None,
    out_primary: str | os.PathLike[str] | None = None,
    out_hap1: str | os.PathLike[str] | None = None,
    out_hap2: str | os.PathLike[str] | None = None,
    hap1_yak: str | os.PathLike[str] | None = None,
    hap2_yak: str | os.PathLike[str] | None = None,
    ul: str | os.PathLike[str] | Sequence[str | os.PathLike[str]] | None = None,
    hic1: str | os.PathLike[str] | Sequence[str | os.PathLike[str]] | None = None,
    hic2: str | os.PathLike[str] | Sequence[str | os.PathLike[str]] | None = None,
    tmp_dir: str | os.PathLike[str] | None = None,
    external_mem: bool = False,
    out_gfa: str | os.PathLike[str] | None = None,
    out_stats: str | os.PathLike[str] | None = None,
    out_unphased_joins: str | os.PathLike[str] | None = None,
    threads: int | None = None,
) -> AssemblyResult:
    """One-call convenience wrapper for CARINA zero-tuning de novo & trio assembly."""
    return CarinaAssembler(threads=threads).assemble(
        reads=reads,
        out_fasta=out_fasta,
        reads2=reads2,
        maternal=maternal,
        paternal=paternal,
        out_primary=out_primary,
        out_hap1=out_hap1,
        out_hap2=out_hap2,
        hap1_yak=hap1_yak,
        hap2_yak=hap2_yak,
        ul=ul,
        hic1=hic1,
        hic2=hic2,
        tmp_dir=tmp_dir,
        external_mem=external_mem,
        out_gfa=out_gfa,
        out_stats=out_stats,
        out_unphased_joins=out_unphased_joins,
    )
