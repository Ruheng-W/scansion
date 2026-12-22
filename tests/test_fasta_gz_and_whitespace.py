"""Regression tests for case-insensitive .gz FASTA and sequence whitespace parity."""
from __future__ import annotations

import gzip
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import scansion
import scansion.io as sio


def _make_bact_contig(seed: int, n_genes: int = 25, strand: str = "+") -> str:
    rng = np.random.default_rng(seed)
    codons = ["GCT", "GAA", "CTG", "AAA", "GGT", "ATC", "CCG", "CGT", "TTC", "GAC"]
    parts = ["ATATAT" * 40]
    for _ in range(n_genes):
        g = "AGGAGGAATTATA" + "ATG" + "".join(rng.choice(codons, size=200)) + "TAA"
        if strand == "-":
            g = sio.revcomp(g)
        parts.append(g + "ATATAT" * 30)
    return "".join(parts)


def _wrap_seq(seq: str, width: int = 60) -> list[str]:
    return [seq[i : i + width] for i in range(0, len(seq), width)]


def _parse_faa(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur: str | None = None
    buf: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if cur is not None:
                records.append((cur, "".join(buf)))
            cur = line[1:].split()[0]
            buf = []
        elif line.strip():
            buf.append(line.strip())
    if cur is not None:
        records.append((cur, "".join(buf)))
    return records


def _assert_clean_proteins(res: scansion.AnnotationResult, faa_path: Path) -> None:
    prots = _parse_faa(faa_path)
    assert len(prots) == len(res.genes)
    by_id = dict(prots)
    for g in res.genes:
        pep = by_id[g.gene_id]
        cds_bp = sum(e - s + 1 for s, e in g.exons)
        assert len(pep) == cds_bp // 3 - 1
        assert "*" not in pep
        assert "X" not in pep
        assert pep[0] in ("M", "V", "L", "I")


@pytest.fixture(scope="module")
def _gz_baseline(tmp_path_factory: pytest.TempPathFactory) -> tuple[str, bytes, bytes, bytes, int]:
    """Uncompressed reference outputs (scansion-core outputs do not embed input paths)."""
    td = tmp_path_factory.mktemp("gz_baseline")
    c1 = _make_bact_contig(101, 25, "+")
    c2 = _make_bact_contig(202, 25, "-")
    raw_text = f">chr_plus\n{c1}\n>chr_minus\n{c2}\n"
    plain_fa = td / "genome.fa"
    plain_fa.write_text(raw_text, encoding="utf-8")
    plain_gff = td / "plain.gff3"
    plain_gtf = td / "plain.gtf"
    plain_faa = td / "plain.faa"
    plain_res = scansion.annotate(
        plain_fa,
        plain_gff,
        output_gtf=plain_gtf,
        output_proteins=plain_faa,
        threads=4, model="ab-initio"
    )
    assert len(plain_res.genes) >= 40
    assert {g.chrom for g in plain_res.genes} == {"chr_plus", "chr_minus"}
    return (
        raw_text,
        plain_gff.read_bytes(),
        plain_gtf.read_bytes(),
        plain_faa.read_bytes(),
        len(plain_res.genes),
    )


@pytest.mark.parametrize("ext", [".fa.gz", ".FA.GZ", ".fna.GZ", ".fasta.Gz"])
def test_annotate_handles_case_insensitive_gz_suffix(
    tmp_path: Path,
    _gz_baseline: tuple[str, bytes, bytes, bytes, int],
    ext: str,
):
    """scansion.annotate must decompress .gz inputs regardless of extension case."""
    raw_text, plain_gff_b, plain_gtf_b, plain_faa_b, n_plain = _gz_baseline
    gz_fa = tmp_path / f"genome{ext}"
    with gzip.open(gz_fa, "wt", encoding="utf-8") as fh:
        fh.write(raw_text)
    gz_gff = tmp_path / "gz.gff3"
    gz_gtf = tmp_path / "gz.gtf"
    gz_faa = tmp_path / "gz.faa"
    gz_res = scansion.annotate(
        gz_fa,
        gz_gff,
        output_gtf=gz_gtf,
        output_proteins=gz_faa,
        threads=4, model="ab-initio"
    )
    assert len(gz_res.genes) == n_plain
    assert gz_gff.read_bytes() == plain_gff_b
    assert gz_gtf.read_bytes() == plain_gtf_b
    assert gz_faa.read_bytes() == plain_faa_b
    _assert_clean_proteins(gz_res, gz_faa)


def test_cli_predict_uppercase_fa_gz(tmp_path: Path):
    """CLI predict path must match uncompressed output on .FA.GZ input."""
    c1 = _make_bact_contig(303, 25, "+")
    raw_text = f">chr1\n{c1}\n"

    plain_fa = tmp_path / "ref.fa"
    plain_fa.write_text(raw_text, encoding="utf-8")
    plain_gff = tmp_path / "ref.gff3"
    plain_faa = tmp_path / "ref.faa"
    plain_res = scansion.annotate(plain_fa, plain_gff, output_proteins=plain_faa, threads=4, model="ab-initio")
    assert len(plain_res.genes) >= 20

    gz_fa = tmp_path / "ref.FA.GZ"
    with gzip.open(gz_fa, "wt", encoding="utf-8") as fh:
        fh.write(raw_text)
    cli_gff = tmp_path / "cli.gff3"
    cli_faa = tmp_path / "cli.faa"
    subprocess.run(
        [
            sys.executable, "-m", "scansion.cli", "predict", "--model", "ab-initio",
            str(gz_fa), "-o", str(cli_gff), "--faa", str(cli_faa), "-t", "4",
        ],
        check=True,
    )
    assert cli_gff.read_bytes() == plain_gff.read_bytes()
    assert cli_faa.read_bytes() == plain_faa.read_bytes()


def test_leading_spaces_only_isolated_in_core(tmp_path: Path):
    """Leading/trailing spaces without whitespace-only lines must not shift scansion-core coordinates."""
    c1 = _make_bact_contig(66, 25, "+")
    clean_fa = tmp_path / "clean_shift.fa"
    padded_fa = tmp_path / "padded_shift.fa"
    clean_fa.write_text(f">chr1\n{c1}\n", encoding="utf-8")
    padded_fa.write_text(f">chr1\n   {c1}  \n", encoding="utf-8")

    # Python io.read_fasta already strips this line; failures isolate main.cpp coordinate shifting.
    assert sio.read_fasta(padded_fa) == sio.read_fasta(clean_fa)

    clean_gff = tmp_path / "clean_shift.gff3"
    clean_faa = tmp_path / "clean_shift.faa"
    clean_res = scansion.annotate(clean_fa, clean_gff, output_proteins=clean_faa, threads=4, model="ab-initio")
    assert len(clean_res.genes) >= 20

    padded_gff = tmp_path / "padded_shift.gff3"
    padded_faa = tmp_path / "padded_shift.faa"
    padded_res = scansion.annotate(padded_fa, padded_gff, output_proteins=padded_faa, threads=4, model="ab-initio")
    assert padded_res.diagnostics.total_bp == len(c1)
    assert len(padded_res.genes) == len(clean_res.genes)
    assert padded_gff.read_bytes() == clean_gff.read_bytes()
    assert padded_faa.read_bytes() == clean_faa.read_bytes()
    _assert_clean_proteins(padded_res, padded_faa)


def test_fasta_sequence_whitespace_matches_clean_coordinates(tmp_path: Path):
    """Leading/trailing ASCII whitespace and whitespace-only lines must match clean FASTA coordinates."""
    c1 = _make_bact_contig(11, 25, "+")
    c2 = _make_bact_contig(22, 25, "-")

    clean_lines = [">chr_plus", *_wrap_seq(c1, 60), ">chr_minus", *_wrap_seq(c2, 60)]
    clean_fa = tmp_path / "clean.fa"
    clean_fa.write_text("\n".join(clean_lines) + "\n", encoding="utf-8")

    # Vary leading/trailing ASCII whitespace (spaces, tabs, \v, \f, extra \r) and blank-whitespace lines.
    pads = [
        ("   ", "  "),
        ("\t", "\t "),
        (" \t ", "\v\f"),
        ("    ", "\r\r"),
    ]
    padded_lines: list[str] = ["   \t  "]
    padded_lines.append(">chr_plus")
    padded_lines.append("  \t ")
    for idx, chunk in enumerate(_wrap_seq(c1, 60)):
        pre, post = pads[idx % len(pads)]
        padded_lines.append(f"{pre}{chunk}{post}")
        if idx == 5:
            padded_lines.append("     ")
    padded_lines.append(">chr_minus")
    for idx, chunk in enumerate(_wrap_seq(c2, 60)):
        pre, post = pads[(idx + 1) % len(pads)]
        padded_lines.append(f"{pre}{chunk}{post}")
    padded_bytes = ("\n".join(padded_lines) + "\n").encode("utf-8")

    padded_fa = tmp_path / "padded.fa"
    padded_fa.write_bytes(padded_bytes)

    assert sio.read_fasta(padded_fa) == sio.read_fasta(clean_fa)
    assert list(sio.read_fasta(padded_fa).keys()) == ["chr_plus", "chr_minus"]

    clean_gff = tmp_path / "clean.gff3"
    clean_gtf = tmp_path / "clean.gtf"
    clean_faa = tmp_path / "clean.faa"
    clean_res = scansion.annotate(
        clean_fa, clean_gff, output_gtf=clean_gtf, output_proteins=clean_faa, threads=4, model="ab-initio"
    )
    assert len(clean_res.genes) >= 40

    padded_gff = tmp_path / "padded.gff3"
    padded_gtf = tmp_path / "padded.gtf"
    padded_faa = tmp_path / "padded.faa"
    padded_res = scansion.annotate(
        padded_fa, padded_gff, output_gtf=padded_gtf, output_proteins=padded_faa, threads=4, model="ab-initio"
    )
    assert len(padded_res.genes) == len(clean_res.genes)
    assert padded_gff.read_bytes() == clean_gff.read_bytes()
    assert padded_gtf.read_bytes() == clean_gtf.read_bytes()
    assert padded_faa.read_bytes() == clean_faa.read_bytes()
    _assert_clean_proteins(padded_res, padded_faa)

    # Combined path: uppercase .FA.GZ plus padded sequence lines.
    padded_gz = tmp_path / "padded.FA.GZ"
    with gzip.open(padded_gz, "wb") as fh:
        fh.write(padded_bytes)
    pgz_gff = tmp_path / "padded_gz.gff3"
    pgz_faa = tmp_path / "padded_gz.faa"
    pgz_res = scansion.annotate(padded_gz, pgz_gff, output_proteins=pgz_faa, threads=4, model="ab-initio")
    assert pgz_gff.read_bytes() == clean_gff.read_bytes()
    assert pgz_faa.read_bytes() == clean_faa.read_bytes()
    _assert_clean_proteins(pgz_res, pgz_faa)


def test_whitespace_only_lines_with_empty_and_missing_headers(tmp_path: Path):
    """Whitespace-only lines must not invent empty contig_1 entries or shift contig numbering."""
    c1 = _make_bact_contig(44, 25, "+")
    wrapped = "\n".join(f"  {chunk}\t" for chunk in _wrap_seq(c1, 60))

    empty_hdr = tmp_path / "ws_empty_hdr.fa"
    empty_hdr.write_text(f"   \t \n>   \n  \v \n{wrapped}\n", encoding="utf-8")
    assert sio.read_fasta(empty_hdr) == {"contig_1": c1}

    headerless = tmp_path / "ws_headerless.fa"
    headerless.write_text(f"  \t  \n{wrapped}\n", encoding="utf-8")
    assert sio.read_fasta(headerless) == {"contig_1": c1}

    clean = tmp_path / "clean_single.fa"
    clean.write_text(f">contig_1\n{c1}\n", encoding="utf-8")
    clean_gff = tmp_path / "clean_single.gff3"
    clean_faa = tmp_path / "clean_single.faa"
    clean_res = scansion.annotate(clean, clean_gff, output_proteins=clean_faa, threads=4, model="ab-initio")
    assert len(clean_res.genes) >= 20

    for fa in (empty_hdr, headerless):
        out_gff = tmp_path / f"{fa.stem}.gff3"
        out_faa = tmp_path / f"{fa.stem}.faa"
        res = scansion.annotate(fa, out_gff, output_proteins=out_faa, threads=4, model="ab-initio")
        assert {g.chrom for g in res.genes} == {"contig_1"}
        assert out_gff.read_bytes() == clean_gff.read_bytes()
        assert out_faa.read_bytes() == clean_faa.read_bytes()
        _assert_clean_proteins(res, out_faa)


def test_whitespace_only_line_preserves_empty_named_contig_and_clean_control(tmp_path: Path):
    """Empty named contigs stay empty without absorbing whitespace, and clean multi-contig FASTAs stay identical."""
    c1 = _make_bact_contig(55, 25, "+")
    wrapped = "\n".join(f"  {chunk}\t" for chunk in _wrap_seq(c1, 60))
    fa = tmp_path / "empty_and_clean.fa"
    fa.write_text(f"  \t \n>empty_contig\n   \f \n>seq\n{wrapped}\n", encoding="utf-8")
    clean_fa = tmp_path / "clean_ctrl.fa"
    clean_fa.write_text(f">empty_contig\n\n>seq\n{c1}\n", encoding="utf-8")
    assert sio.read_fasta(fa) == {"empty_contig": "", "seq": c1}
    assert sio.read_fasta(clean_fa) == sio.read_fasta(fa)

    gff = tmp_path / "empty_and_clean.gff3"
    clean_gff = tmp_path / "clean_ctrl.gff3"
    res = scansion.annotate(fa, gff, threads=4, model="ab-initio")
    clean_res = scansion.annotate(clean_fa, clean_gff, threads=4, model="ab-initio")
    assert len(res.genes) >= 20
    assert {g.chrom for g in res.genes} == {"seq"}
    assert gff.read_bytes() == clean_gff.read_bytes()
    assert len(res.genes) == len(clean_res.genes)
