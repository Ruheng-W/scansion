"""Regression tests verifying termination_reason is preserved in Python API and CLI --diag-json."""

from __future__ import annotations

import dataclasses
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import scansion
from scansion.api import _locate_core_binary


def _make_coding_fasta(path: Path, n_genes: int = 40, seed: int = 123) -> None:
    rng = np.random.default_rng(seed)
    bases = np.array(list("ACGT"))
    good_codons = [
        "GCT", "GCC", "GAT", "GAC", "GAA", "GAG", "GGT", "GGC", "ATT", "ATC",
        "CTG", "AAA", "AAG", "TTC", "CCG", "CAG", "CGT", "CGC", "TCT", "ACC",
        "GTT", "GTC", "TAC", "AAC",
    ]
    parts = []
    for _ in range(n_genes):
        parts.append("".join(rng.choice(bases, size=80)))
        cods = [good_codons[i] for i in rng.integers(0, len(good_codons), size=350)]
        parts.append("ATG" + "".join(cods) + "TAA")
    seq = "".join(parts)
    lines = [">syn_chr"] + [seq[i : i + 80] for i in range(0, len(seq), 80)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _make_short_fasta(path: Path) -> None:
    path.write_text(">s\nACGTACGTACGT\n", encoding="utf-8")


def _make_null_fasta(path: Path) -> None:
    rng = np.random.default_rng(77)
    null_seq = rng.choice(np.frombuffer(b"ACGT", dtype="S1"), size=200_000).tobytes().decode("ascii")
    path.write_text(">n\n" + null_seq + "\n", encoding="utf-8")


def test_annotation_diagnostics_default_is_unknown() -> None:
    assert scansion.AnnotationDiagnostics().termination_reason == "unknown"


def test_annotation_diagnostics_matches_core_diag_keys(tmp_path: Path) -> None:
    short_fa = tmp_path / "short.fa"
    _make_short_fasta(short_fa)
    core_diag_path = tmp_path / "core_diag.json"
    core_bin = _locate_core_binary()
    subprocess.run(
        [str(core_bin), "-i", str(short_fa), "-o", str(tmp_path / "core.gff3"), "--diag", str(core_diag_path), "-t", "1"],
        check=True,
        capture_output=True,
        text=True,
        timeout=60,
    )
    core_keys = set(json.loads(core_diag_path.read_text(encoding="utf-8")).keys())
    py_keys = {f.name for f in dataclasses.fields(scansion.AnnotationDiagnostics)}
    assert core_keys == py_keys


@pytest.mark.parametrize(
    ("case", "builder", "threads", "expect_nonzero", "expected_exact"),
    [
        ("short", _make_short_fasta, 1, False, "short_input"),
        ("null", _make_null_fasta, 2, False, None),
        ("coding", _make_coding_fasta, 2, True, "ok"),
    ],
)
def test_termination_reason_propagated_api_and_cli(
    tmp_path: Path,
    case: str,
    builder,
    threads: int,
    expect_nonzero: bool,
    expected_exact: str | None,
) -> None:
    fa = tmp_path / f"{case}.fa"
    builder(fa)

    res = scansion.annotate(fa, threads=threads, model="ab-initio")
    if expect_nonzero:
        assert res.diagnostics.n_genes_final > 0
    else:
        assert res.diagnostics.n_genes_final == 0
    if expected_exact is not None:
        assert res.diagnostics.termination_reason == expected_exact
    else:
        assert res.diagnostics.termination_reason not in ("ok", "unknown", "")

    cli_diag = tmp_path / f"{case}_cli.diag.json"
    subprocess.run(
        [
            sys.executable,
            "-m",
            "scansion.cli",
            "predict", "--model", "ab-initio",
            str(fa),
            "-o",
            str(tmp_path / f"{case}_cli.gff3"),
            "--diag-json",
            str(cli_diag),
            "-t",
            str(threads),
        ],
        check=True,
        capture_output=True,
        text=True,
        timeout=60,
    )
    diag_json = json.loads(cli_diag.read_text(encoding="utf-8"))
    assert diag_json["termination_reason"] == res.diagnostics.termination_reason
