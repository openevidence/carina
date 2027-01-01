from __future__ import annotations

import os
import platform
import shutil
import subprocess
import sys
import warnings
from pathlib import Path
from setuptools import Distribution, setup
from setuptools.command.build_py import build_py as _build_py
from wheel.bdist_wheel import bdist_wheel as _bdist_wheel


class BuildCarinaCore(_build_py):
    """Compile the C++20/OpenMP carina_core binary into carina/_bin/ during wheel builds."""

    def run(self) -> None:
        super().run()
        if os.environ.get("CARINA_SKIP_NATIVE_BUILD") == "1":
            return
        src_cpp = Path("src/carina/cpp/src/main.cpp").resolve()
        inc_dir = Path("src/carina/cpp/include").resolve()
        out_bin = Path(self.build_lib) / "carina" / "_bin" / "carina_core"
        out_bin.parent.mkdir(parents=True, exist_ok=True)
        cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
        if not cxx:
            raise RuntimeError("A C++20 compiler (g++ or clang++) is required to build carina-asm wheels.")
        cmd = [cxx, "-O3", "-std=c++20", "-ffp-contract=off", f"-I{inc_dir}"]
        if sys.platform.startswith("linux"):
            cmd.extend(["-fPIE", "-pie"])
        if platform.system() != "Darwin":
            omp_probe = subprocess.run(
                [cxx, "-x", "c++", "-std=c++20", "-fopenmp", "-", "-o", os.devnull],
                input="#include <omp.h>\nint main() { return omp_get_max_threads() < 1; }\n",
                capture_output=True,
                text=True,
            )
            if omp_probe.returncode == 0:
                cmd.append("-fopenmp")
            else:
                warnings.warn(
                    "OpenMP support not detected in C++ compiler; building carina_core single-threaded.",
                    RuntimeWarning,
                    stacklevel=2,
                )
                cmd.append("-Wno-unknown-pragmas")
        else:
            for prefix in ("/opt/homebrew/opt/libomp", "/usr/local/opt/libomp"):
                if os.path.isdir(prefix):
                    cmd.extend([
                        "-Xpreprocessor",
                        "-fopenmp",
                        f"-I{prefix}/include",
                        f"-L{prefix}/lib",
                        f"-Wl,-rpath,{prefix}/lib",
                        "-lomp",
                    ])
                    break
            else:
                warnings.warn(
                    "Homebrew libomp not found; building carina_core single-threaded. "
                    "Install OpenMP with `brew install libomp` for multi-threaded assembly.",
                    RuntimeWarning,
                    stacklevel=2,
                )
                cmd.append("-Wno-unknown-pragmas")
        if os.environ.get("CIBUILDWHEEL") != "1":
            seen_p: set[Path] = set()
            for cand in (
                Path(cxx).resolve().parent.parent,
                Path(sys.prefix).resolve(),
                Path(os.environ.get("CONDA_PREFIX", "")) if os.environ.get("CONDA_PREFIX") else None,
            ):
                if cand is None or cand in seen_p or str(cand) in ("/", "/usr"):
                    continue
                seen_p.add(cand)
                if (cand / "include" / "zlib.h").is_file():
                    cmd.append(f"-I{cand / 'include'}")
                if (cand / "lib").is_dir() and any((cand / "lib").glob("libz.*")):
                    cmd.append(f"-L{cand / 'lib'}")
                    if platform.system() != "Darwin":
                        cmd.append(f"-Wl,-rpath,{cand / 'lib'}")
        cmd.extend([str(src_cpp), "-o", str(out_bin), "-lz"])
        subprocess.run(cmd, check=True)
        strip_bin = shutil.which("strip")
        if strip_bin:
            strip_args = [strip_bin, "-x", str(out_bin)] if platform.system() == "Darwin" else [strip_bin, "--strip-all", str(out_bin)]
            subprocess.run(strip_args, check=True)
        os.chmod(out_bin, 0o755)


class PlatformWheel(_bdist_wheel):
    def finalize_options(self) -> None:
        super().finalize_options()
        self.root_is_pure = False

    def get_tag(self) -> tuple[str, str, str]:
        _py, _abi, plat = super().get_tag()
        return ("py3", "none", plat)


class BinaryDistribution(Distribution):
    def has_ext_modules(self) -> bool:
        return True


setup(
    distclass=BinaryDistribution,
    cmdclass={"build_py": BuildCarinaCore, "bdist_wheel": PlatformWheel},
)
