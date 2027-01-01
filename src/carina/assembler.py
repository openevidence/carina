"""Python interface and native C++20/OpenMP driver for CARINA."""

from __future__ import annotations

from dataclasses import dataclass, field
import gzip
import json
import os
import platform
import re
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile
import time
import warnings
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
    gfa_noseq_path: Path | None = None
    gfa_hap1_path: Path | None = None
    gfa_hap2_path: Path | None = None
    checkpoint_dir: Path | None = None
    haplotypes_dir: Path | None = None
    inferred_ploidy: int = 0
    haplotype_paths: tuple[Path, ...] = ()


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
        if not (Path(rp).exists() and not Path(rp).is_dir()):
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
            warnings.warn(
                "OpenMP support not detected in compiler; building carina_core single-threaded.",
                RuntimeWarning,
                stacklevel=2,
            )
            cmd.append("-Wno-unknown-pragmas")
    else:
        omp_added = False
        for omp_prefix in ("/opt/homebrew/opt/libomp", "/usr/local/opt/libomp"):
            if os.path.isdir(omp_prefix):
                cmd += [
                    "-Xpreprocessor",
                    "-fopenmp",
                    f"-I{omp_prefix}/include",
                    f"-L{omp_prefix}/lib",
                    f"-Wl,-rpath,{omp_prefix}/lib",
                    "-lomp",
                ]
                omp_added = True
                break
        if not omp_added:
            warnings.warn(
                "Homebrew libomp not found; building carina_core single-threaded. "
                "Install OpenMP with `brew install libomp` for multi-threaded assembly.",
                RuntimeWarning,
                stacklevel=2,
            )
            cmd.append("-Wno-unknown-pragmas")
    prefix = Path(sys.prefix)
    if (prefix / "include" / "zlib.h").is_file():
        cmd += [f"-I{prefix / 'include'}", f"-L{prefix / 'lib'}", f"-Wl,-rpath,{prefix / 'lib'}"]
    cmd += [str(src_main), "-o", str(tmp_out), "-lz"]
    subprocess.run(cmd, check=True)
    tmp_out.replace(target)
    return target


def _default_threads() -> int:
    try:
        aff = os.sched_getaffinity(0)  # type: ignore[attr-defined]
        if aff:
            return max(1, len(aff))
    except (AttributeError, OSError):
        pass
    return max(1, os.cpu_count() or 4)


def _fasta_stats(fasta_path: Path) -> tuple[int, int, int]:
    lens: list[int] = []
    cur = 0
    if not fasta_path.is_file() or fasta_path.stat().st_size == 0:
        return 0, 0, 0
    is_gz = str(fasta_path).lower().endswith(".gz")
    opener = (lambda p: gzip.open(p, "rt", encoding="utf-8")) if is_gz else (lambda p: p.open("r", encoding="utf-8"))
    with opener(fasta_path) as fh:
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


def _check_output_file_path(path: Path | None, label: str) -> None:
    if path is None:
        return
    if path.exists() and path.is_dir():
        raise ValueError(f"Output path for {label} is an existing directory: {path}")


def _check_output_dir_path(path: Path | None, label: str) -> None:
    if path is None:
        return
    if path.exists() and not path.is_dir():
        raise ValueError(f"Directory path for {label} exists and is not a directory: {path}")


def _validate_yak_file(path: str | os.PathLike[str], label: str) -> Path:
    yp = Path(path)
    if not (yp.exists() and not yp.is_dir()):
        raise FileNotFoundError(f"{label} file not found: {yp}")
    st = yp.stat()
    if stat.S_ISREG(st.st_mode):
        if st.st_size < 16:
            raise ValueError(f"Invalid or truncated {label} file (expected YAK\\2 binary): {yp}")
        with yp.open("rb") as fh:
            magic = fh.read(4)
        if magic != b"YAK\x02":
            raise ValueError(f"Invalid {label} file (expected YAK\\2 magic): {yp}")
    return yp


class CarinaAssembler:
    """Zero-tuning, haplotype-resolved de novo genome assembler."""

    def __init__(self, threads: int | None = None) -> None:
        if threads is not None:
            if isinstance(threads, bool):
                raise ValueError(f"threads must be a positive integer (>= 1), got {threads!r}")
            t_val = int(threads)
            if t_val <= 0:
                raise ValueError(f"threads must be a positive integer (>= 1), got {threads!r}")
            self.threads = t_val
        else:
            self.threads = _default_threads()
        self.core_bin = find_or_build_core()

    def assemble(
        self,
        reads: str | os.PathLike[str] | Sequence[str | os.PathLike[str]],
        out_fasta: str | os.PathLike[str],
        *,
        reads2: str | os.PathLike[str] | Sequence[str | os.PathLike[str]] | None = None,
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
        checkpoint_dir: str | os.PathLike[str] | None = None,
        external_mem: bool = False,
        out_gfa: str | os.PathLike[str] | None = None,
        out_gfa_noseq: str | os.PathLike[str] | None = None,
        out_gfa_hap1: str | os.PathLike[str] | None = None,
        out_gfa_hap2: str | os.PathLike[str] | None = None,
        out_stats: str | os.PathLike[str] | None = None,
        out_unphased_joins: str | os.PathLike[str] | None = None,
        haplotypes_dir: str | os.PathLike[str] | None = None,
        quiet: bool = False,
    ) -> AssemblyResult:
        """Assemble raw FASTQ/FASTA/uBAM reads into phased contigs."""
        raw_items = [reads] if isinstance(reads, (str, os.PathLike)) else list(reads)
        read_parts = [p.strip() for item in raw_items for p in str(item).split(",") if p.strip()]
        if not read_parts:
            raise FileNotFoundError("No input read files provided")
        for rp in read_parts:
            if not (Path(rp).exists() and not Path(rp).is_dir()):
                raise FileNotFoundError(f"Input read file not found: {rp}")
        r1 = ",".join(read_parts)
        r2_parts = _normalize_input_paths(reads2, "Second paired-end read")
        r2_str = ",".join(r2_parts) if r2_parts else None
        mat_p = Path(maternal) if maternal is not None else None
        if mat_p is not None and not (mat_p.exists() and not mat_p.is_dir()):
            raise FileNotFoundError(f"Maternal read file not found: {mat_p}")
        pat_p = Path(paternal) if paternal is not None else None
        if pat_p is not None and not (pat_p.exists() and not pat_p.is_dir()):
            raise FileNotFoundError(f"Paternal read file not found: {pat_p}")
        if (hap1_yak is None) != (hap2_yak is None):
            raise ValueError("Both hap1_yak and hap2_yak must be provided together for Trio .yak mode")
        if hap1_yak is not None and hap2_yak is not None:
            _validate_yak_file(hap1_yak, "hap1_yak")
            _validate_yak_file(hap2_yak, "hap2_yak")
        ul_parts = _normalize_input_paths(ul, "ONT-UL")
        if (hic1 is None) != (hic2 is None):
            raise ValueError("Both hic1 and hic2 must be provided together for Hi-C phasing")
        hic1_parts = _normalize_input_paths(hic1, "Hi-C R1")
        hic2_parts = _normalize_input_paths(hic2, "Hi-C R2")
        if len(hic1_parts) != len(hic2_parts):
            raise ValueError(
                f"hic1 and hic2 must list the same number of paired files ({len(hic1_parts)} vs {len(hic2_parts)})"
            )

        out_fa_str = os.fspath(out_fasta)
        stdout_mode = out_fa_str in ("-", "/dev/stdout")
        out_fa = Path(out_fa_str)
        if not stdout_mode:
            _check_output_file_path(out_fa, "--out")
        pri_p = Path(out_primary) if out_primary is not None else None
        h1_p = Path(out_hap1) if out_hap1 is not None else None
        h2_p = Path(out_hap2) if out_hap2 is not None else None
        gfa_p = Path(out_gfa) if out_gfa is not None else None
        gfa_ns_p = Path(out_gfa_noseq) if out_gfa_noseq is not None else None
        gfa_h1_p = Path(out_gfa_hap1) if out_gfa_hap1 is not None else None
        gfa_h2_p = Path(out_gfa_hap2) if out_gfa_hap2 is not None else None
        ckpt_p = Path(checkpoint_dir) if checkpoint_dir is not None else None
        hdir_p = Path(haplotypes_dir) if haplotypes_dir is not None else None
        joins_p = Path(out_unphased_joins) if out_unphased_joins is not None else None
        st_opt_p = Path(out_stats) if out_stats is not None else None

        _check_output_file_path(pri_p, "--primary")
        _check_output_file_path(h1_p, "--out-hap1")
        _check_output_file_path(h2_p, "--out-hap2")
        _check_output_file_path(gfa_p, "--gfa")
        _check_output_file_path(gfa_ns_p, "--gfa-noseq")
        _check_output_file_path(gfa_h1_p, "--gfa-hap1")
        _check_output_file_path(gfa_h2_p, "--gfa-hap2")
        _check_output_file_path(joins_p, "--unphased-joins")
        _check_output_file_path(st_opt_p, "--stats")
        _check_output_dir_path(ckpt_p, "--checkpoint-dir")
        _check_output_dir_path(hdir_p, "--haplotypes-dir")

        if not stdout_mode:
            out_fa.parent.mkdir(parents=True, exist_ok=True)
        for p in (pri_p, h1_p, h2_p, gfa_p, gfa_ns_p, gfa_h1_p, gfa_h2_p, joins_p):
            if p is not None:
                p.parent.mkdir(parents=True, exist_ok=True)
        if ckpt_p is not None:
            ckpt_p.mkdir(parents=True, exist_ok=True)
        if hdir_p is not None:
            hdir_p.mkdir(parents=True, exist_ok=True)

        cleanup_stats = False
        if st_opt_p is not None:
            st_p = st_opt_p
            st_p.parent.mkdir(parents=True, exist_ok=True)
        else:
            fd, tmp_name = tempfile.mkstemp(prefix="carina_stats_", suffix=".json")
            os.close(fd)
            st_p = Path(tmp_name)
            cleanup_stats = True

        tmp_stdout_fa: Path | None = None
        if stdout_mode:
            fd_fa, tmp_fa_name = tempfile.mkstemp(prefix="carina_stdout_", suffix=".fa")
            os.close(fd_fa)
            tmp_stdout_fa = Path(tmp_fa_name)
            core_out_fa = tmp_stdout_fa
        else:
            core_out_fa = out_fa

        cmd = [
            str(self.core_bin),
            "--reads",
            str(r1),
            "--out",
            str(core_out_fa),
            "--stats",
            str(st_p),
            "--threads",
            str(self.threads),
        ]
        if r2_str is not None:
            cmd += ["--reads2", r2_str]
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
        if ckpt_p is not None:
            cmd += ["--checkpoint-dir", str(ckpt_p)]
        if hdir_p is not None:
            cmd += ["--haplotypes-dir", str(hdir_p)]
        if gfa_p is not None:
            cmd += ["--gfa", str(gfa_p)]
        if gfa_ns_p is not None:
            cmd += ["--gfa-noseq", str(gfa_ns_p)]
        if gfa_h1_p is not None:
            cmd += ["--gfa-hap1", str(gfa_h1_p)]
        if gfa_h2_p is not None:
            cmd += ["--gfa-hap2", str(gfa_h2_p)]
        if joins_p is not None:
            cmd += ["--unphased-joins", str(joins_p)]

        # What the shell names for <(...) is a descriptor of this process: the core has to inherit it.
        named = [re.fullmatch(r"/(?:dev|proc/self)/fd/(\d+)", part) for arg in cmd[1:] for part in arg.split(",")]
        inherited = sorted({int(m.group(1)) for m in named if m})

        t0 = time.perf_counter()
        stderr_lines: list[str] = []
        try:
            with subprocess.Popen(
                cmd,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
                bufsize=1,
                pass_fds=inherited,
            ) as proc:
                assert proc.stderr is not None
                for line in proc.stderr:
                    stderr_lines.append(line)
                    if not quiet:
                        sys.stderr.write(line)
                        sys.stderr.flush()
                proc.wait()
                returncode = proc.returncode
            elapsed = time.perf_counter() - t0
            stderr_text = "".join(stderr_lines)
            if returncode != 0:
                raise RuntimeError(
                    f"carina_core exited with code {returncode}:\n{stderr_text[-1000:]}"
                )

            for line in stderr_lines:
                sline = line.rstrip("\r\n")
                if sline.startswith("[WARNING] "):
                    warnings.warn(sline.removeprefix("[WARNING] "), RuntimeWarning, stacklevel=2)

            stats: dict[str, Any] = {}
            if st_p.is_file() and st_p.stat().st_size > 0:
                stats = json.loads(st_p.read_text(encoding="utf-8"))

            if "n_contigs" in stats and ("total_bp" in stats or "total_len" in stats) and "n50" in stats:
                n_ctgs = int(stats["n_contigs"])
                tot_bp = int(stats.get("total_len", stats.get("total_bp", 0)))
                n50 = int(stats["n50"])
            else:
                n_ctgs, tot_bp, n50 = _fasta_stats(core_out_fa)

            if stdout_mode and tmp_stdout_fa is not None:
                if hasattr(sys.stdout, "buffer"):
                    sys.stdout.flush()
                    with tmp_stdout_fa.open("rb") as fh_out:
                        shutil.copyfileobj(fh_out, sys.stdout.buffer)
                    sys.stdout.buffer.flush()
                else:
                    with tmp_stdout_fa.open("r", encoding="utf-8") as fh_out:
                        shutil.copyfileobj(fh_out, sys.stdout)
                    sys.stdout.flush()
        finally:
            if cleanup_stats and st_p.exists():
                st_p.unlink()
            if tmp_stdout_fa is not None and tmp_stdout_fa.exists():
                tmp_stdout_fa.unlink()

        hap_ext = ".fa.gz" if (not stdout_mode and out_fa_str.lower().endswith(".gz")) else ".fa"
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
            gfa_noseq_path=gfa_ns_p,
            gfa_hap1_path=gfa_h1_p,
            gfa_hap2_path=gfa_h2_p,
            checkpoint_dir=ckpt_p,
            haplotypes_dir=hdir_p,
            inferred_ploidy=int(stats.get("inferred_ploidy", 0)),
            haplotype_paths=tuple(
                hdir_p / f"hap{i}{hap_ext}"
                for i in range(1, int(stats.get("inferred_ploidy", 0)) + 1)
            ) if hdir_p is not None else (),
            trio_mode=("full_trio" if stats.get("trio_mode") is True else ("proband_only" if stats.get("trio_mode") is False else str(stats.get("trio_mode", "full_trio" if hap1_yak is not None else "proband_only")))),
        )


def assemble(
    reads: str | os.PathLike[str] | Sequence[str | os.PathLike[str]],
    out_fasta: str | os.PathLike[str],
    *,
    reads2: str | os.PathLike[str] | Sequence[str | os.PathLike[str]] | None = None,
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
    checkpoint_dir: str | os.PathLike[str] | None = None,
    external_mem: bool = False,
    out_gfa: str | os.PathLike[str] | None = None,
    out_gfa_noseq: str | os.PathLike[str] | None = None,
    out_gfa_hap1: str | os.PathLike[str] | None = None,
    out_gfa_hap2: str | os.PathLike[str] | None = None,
    out_stats: str | os.PathLike[str] | None = None,
    out_unphased_joins: str | os.PathLike[str] | None = None,
    haplotypes_dir: str | os.PathLike[str] | None = None,
    quiet: bool = False,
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
        checkpoint_dir=checkpoint_dir,
        external_mem=external_mem,
        out_gfa=out_gfa,
        out_gfa_noseq=out_gfa_noseq,
        out_gfa_hap1=out_gfa_hap1,
        out_gfa_hap2=out_gfa_hap2,
        out_stats=out_stats,
        out_unphased_joins=out_unphased_joins,
        haplotypes_dir=haplotypes_dir,
        quiet=quiet,
    )
