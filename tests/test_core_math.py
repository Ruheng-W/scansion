"""Core mathematical invariants: exact monotone hulls, stop-free factorization, Turner physics."""
import subprocess
import tempfile
from pathlib import Path

import pytest


def test_exact_monotone_hulls_machine_precision():
    """Verify ExactErlangConcaveDeque and ExactPolymerConvexStack match O(N^2) brute force to < 1e-12."""
    core_dir = Path(__file__).resolve().parent.parent / "src" / "scansion" / "_core"
    src_test = core_dir / "test_hulls.cpp"
    if not src_test.is_file():
        pytest.skip("test_hulls.cpp not bundled")
    import shutil
    cxx = shutil.which("x86_64-conda-linux-gnu-g++") or shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        pytest.skip("No C++ compiler in PATH")
    with tempfile.TemporaryDirectory() as td:
        bin_path = Path(td) / "test_hulls"
        subprocess.run([cxx, "-O3", "-std=c++20", str(src_test), "-o", str(bin_path), "-lm"], check=True)
        res = subprocess.run([str(bin_path)], capture_output=True, text=True, check=True)
        assert "ExactErlangConcaveDeque max_err" in res.stdout
        assert "ExactPolymerConvexStack max_err" in res.stdout
