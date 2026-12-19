import os
import shutil
import subprocess
import sys
from pathlib import Path
from setuptools import Distribution, setup
from setuptools.command.build_py import build_py as _build_py


class BinaryDistribution(Distribution):
    """Ensure wheels carrying the compiled native C++20 binary carry a platform tag (never py3-none-any)."""
    def has_ext_modules(self):
        return True


def _find_cxx() -> str:
    env_cxx = os.environ.get("CXX")
    if env_cxx and shutil.which(env_cxx):
        return env_cxx
    for cand in ("x86_64-conda-linux-gnu-g++", "g++", "clang++", "c++"):
        path = shutil.which(cand)
        if path:
            return path
    raise RuntimeError("No C++20 compiler found (tried $CXX, g++, clang++, c++).")


def _compile_core(src_dir: Path, out_bin: Path) -> None:
    out_bin.parent.mkdir(parents=True, exist_ok=True)
    cxx = _find_cxx()
    main_cpp = src_dir / "main.cpp"
    flags = ["-O3", "-std=c++20", "-Wall", "-Wextra"]
    if sys.platform.startswith("linux"):
        flags.extend(["-fPIE", "-pie"])
    if os.environ.get("SCANSION_NATIVE", "0") == "1":
        flags.append("-march=native")
    cmd_omp = [cxx, *flags, "-fopenmp", str(main_cpp), "-o", str(out_bin), "-lm"]
    p = subprocess.run(cmd_omp, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if p.returncode != 0:
        cmd_no_omp = [cxx, *flags, str(main_cpp), "-o", str(out_bin), "-lm"]
        p2 = subprocess.run(cmd_no_omp, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if p2.returncode != 0:
            raise RuntimeError(f"Failed to compile scansion-core:\n{p.stderr}\n{p2.stderr}")


class BuildPyWithCore(_build_py):
    def run(self):
        super().run()
        src_core = Path(__file__).resolve().parent / "src" / "scansion" / "_core"
        build_bin = Path(self.build_lib) / "scansion" / "bin" / "scansion-core"
        _compile_core(src_core, build_bin)
        local_bin = Path(__file__).resolve().parent / "src" / "scansion" / "bin" / "scansion-core"
        local_bin.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(build_bin, local_bin)


setup(distclass=BinaryDistribution, cmdclass={"build_py": BuildPyWithCore})
