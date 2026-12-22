"""Regression tests for universal-newline (CR / CR-CR-LF) parity between Python and scansion-core."""
from __future__ import annotations

import gzip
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
        if g.start > 3:
            assert pep[0] in ("M", "V", "L", "I")


def _diag_no_wall(diag: scansion.AnnotationDiagnostics) -> dict[str, object]:
    d = dict(diag.__dict__)
    d.pop("wall_sec", None)
    return d


@pytest.fixture(scope="module")
def _two_contig_baseline(
    tmp_path_factory: pytest.TempPathFactory,
) -> tuple[str, str, bytes, bytes, bytes, dict[str, object], int]:
    td = tmp_path_factory.mktemp("cr_baseline")
    c1 = _make_bact_contig(401, 25, "+")
    c2 = _make_bact_contig(402, 25, "-")
    clean_fa = td / "clean.fa"
    clean_fa.write_bytes(f">chr_plus\n{c1}\n>chr_minus\n{c2}\n".encode("utf-8"))
    gff = td / "clean.gff3"
    gtf = td / "clean.gtf"
    faa = td / "clean.faa"
    res = scansion.annotate(
        clean_fa,
        gff,
        output_gtf=gtf,
        output_proteins=faa,
        threads=4, model="ab-initio"
    )
    assert len(res.genes) >= 40
    assert {g.chrom for g in res.genes} == {"chr_plus", "chr_minus"}
    return (
        c1,
        c2,
        gff.read_bytes(),
        gtf.read_bytes(),
        faa.read_bytes(),
        _diag_no_wall(res.diagnostics),
        len(res.genes),
    )


def test_lone_cr_inside_sequence_line_matches_clean(
    tmp_path: Path,
    _two_contig_baseline: tuple[str, str, bytes, bytes, bytes, dict[str, object], int],
):
    """Lone CR characters inside wrapped or whitespace-padded sequence lines must act as line breaks."""
    c1, c2, gff_b, gtf_b, faa_b, diag_ref, n_genes = _two_contig_baseline
    # Join adjacent chunks with lone CR (no LF) so std::getline keeps them in one line.
    c1_chunks = _wrap_seq(c1, 60)
    c1_body = "\n".join(
        f"  {c1_chunks[i]}  \r  {c1_chunks[i + 1]}  "
        if i + 1 < len(c1_chunks)
        else c1_chunks[i]
        for i in range(0, len(c1_chunks), 2)
    )
    c2_chunks = _wrap_seq(c2, 60)
    c2_body = "\r".join(c2_chunks) + "\n"
    raw = (
        f">chr_plus\n   \r{c1_body}\n"
        f">chr_minus\n{c2_body}"
    ).encode("utf-8")

    fa = tmp_path / "lone_cr_seq.fa"
    fa.write_bytes(raw)
    assert sio.read_fasta(fa) == {"chr_plus": c1, "chr_minus": c2}

    gff = tmp_path / "out.gff3"
    gtf = tmp_path / "out.gtf"
    faa = tmp_path / "out.faa"
    res = scansion.annotate(fa, gff, output_gtf=gtf, output_proteins=faa, threads=4, model="ab-initio")
    assert res.diagnostics.total_bp == len(c1) + len(c2)
    assert len(res.genes) == n_genes
    assert gff.read_bytes() == gff_b
    assert gtf.read_bytes() == gtf_b
    assert faa.read_bytes() == faa_b
    assert _diag_no_wall(res.diagnostics) == diag_ref
    _assert_clean_proteins(res, faa)


@pytest.mark.parametrize(
    "header_bytes",
    [
        b">chr_plus\r\r\n",
        b">chr_plus   \r\r\n",
        b">chr_plus desc\r\r\n",
        b">chr_plus\r\r\r\n",
    ],
)
def test_header_double_cr_lf_matches_clean(
    tmp_path: Path,
    _two_contig_baseline: tuple[str, str, bytes, bytes, bytes, dict[str, object], int],
    header_bytes: bytes,
):
    """Repeated CR before LF on headers must not leak a trailing CR into contig names."""
    c1, c2, gff_b, gtf_b, faa_b, diag_ref, n_genes = _two_contig_baseline
    raw = header_bytes + f"{c1}\n".encode("utf-8") + b">chr_minus\r\r\n" + f"{c2}\r\r\n".encode("utf-8")
    fa = tmp_path / "hdr_crcrlf.fa"
    fa.write_bytes(raw)
    assert sio.read_fasta(fa) == {"chr_plus": c1, "chr_minus": c2}

    gff = tmp_path / "out.gff3"
    gtf = tmp_path / "out.gtf"
    faa = tmp_path / "out.faa"
    res = scansion.annotate(fa, gff, output_gtf=gtf, output_proteins=faa, threads=4, model="ab-initio")
    assert {g.chrom for g in res.genes} == {"chr_plus", "chr_minus"}
    assert len(res.genes) == n_genes
    assert gff.read_bytes() == gff_b
    assert gtf.read_bytes() == gtf_b
    assert faa.read_bytes() == faa_b
    assert _diag_no_wall(res.diagnostics) == diag_ref
    _assert_clean_proteins(res, faa)


@pytest.mark.parametrize("empty_hdr", [b">\r\r\n", b">   \r\r\n", b">\r\r", b">  \t \r"])
def test_empty_and_whitespace_headers_with_cr_resolve_to_contig_1(tmp_path: Path, empty_hdr: bytes):
    """Empty or whitespace-only headers terminated by CR/CR-CR-LF must resolve to contig_1."""
    c1 = _make_bact_contig(403, 25, "+")
    clean_fa = tmp_path / "clean.fa"
    clean_fa.write_bytes(f">contig_1\n{c1}\n".encode("utf-8"))
    clean_gff = tmp_path / "clean.gff3"
    clean_faa = tmp_path / "clean.faa"
    clean_res = scansion.annotate(clean_fa, clean_gff, output_proteins=clean_faa, threads=4, model="ab-initio")
    assert len(clean_res.genes) >= 20

    fa = tmp_path / "empty_cr.fa"
    fa.write_bytes(empty_hdr + f"{c1}\r".encode("utf-8"))
    assert sio.read_fasta(fa) == {"contig_1": c1}

    gff = tmp_path / "out.gff3"
    faa = tmp_path / "out.faa"
    res = scansion.annotate(fa, gff, output_proteins=faa, threads=4, model="ab-initio")
    assert {g.chrom for g in res.genes} == {"contig_1"}
    assert len(res.genes) == len(clean_res.genes)
    assert gff.read_bytes() == clean_gff.read_bytes()
    assert faa.read_bytes() == clean_faa.read_bytes()
    _assert_clean_proteins(res, faa)


@pytest.mark.parametrize("trailing_cr", [False, True])
def test_cr_only_fasta_classic_mac_endings(
    tmp_path: Path,
    _two_contig_baseline: tuple[str, str, bytes, bytes, bytes, dict[str, object], int],
    trailing_cr: bool,
):
    """CR-only FASTAs (with or without trailing CR) must match LF output byte for byte."""
    c1, c2, gff_b, gtf_b, faa_b, diag_ref, n_genes = _two_contig_baseline
    lines = [">chr_plus", *_wrap_seq(c1, 60), ">chr_minus", *_wrap_seq(c2, 60)]
    raw = ("\r".join(lines) + ("\r" if trailing_cr else "")).encode("utf-8")
    fa = tmp_path / "mac_cr.fa"
    fa.write_bytes(raw)
    assert sio.read_fasta(fa) == {"chr_plus": c1, "chr_minus": c2}

    gff = tmp_path / "out.gff3"
    gtf = tmp_path / "out.gtf"
    faa = tmp_path / "out.faa"
    res = scansion.annotate(fa, gff, output_gtf=gtf, output_proteins=faa, threads=4, model="ab-initio")
    assert len(res.genes) == n_genes
    assert gff.read_bytes() == gff_b
    assert gtf.read_bytes() == gtf_b
    assert faa.read_bytes() == faa_b
    assert _diag_no_wall(res.diagnostics) == diag_ref
    _assert_clean_proteins(res, faa)


def test_headerless_cr_split_before_second_contig(tmp_path: Path):
    """Headerless sequence followed by lone CR and >seq2 must split into contig_1 and seq2."""
    c1 = _make_bact_contig(404, 25, "+")
    c2 = _make_bact_contig(405, 25, "-")
    clean_fa = tmp_path / "clean.fa"
    clean_fa.write_bytes(f">contig_1\n{c1}\n>seq2\n{c2}\n".encode("utf-8"))
    clean_gff = tmp_path / "clean.gff3"
    clean_faa = tmp_path / "clean.faa"
    clean_res = scansion.annotate(clean_fa, clean_gff, output_proteins=clean_faa, threads=4, model="ab-initio")
    assert {g.chrom for g in clean_res.genes} == {"contig_1", "seq2"}

    # Mirrors the "ACGT\r>seq2\rTGCA" shape with full coding contigs.
    raw = f"  \t \r{c1}\r>seq2\r{c2}".encode("utf-8")
    fa = tmp_path / "headerless_cr.fa"
    fa.write_bytes(raw)
    assert sio.read_fasta(fa) == {"contig_1": c1, "seq2": c2}

    gff = tmp_path / "out.gff3"
    faa = tmp_path / "out.faa"
    res = scansion.annotate(fa, gff, output_proteins=faa, threads=4, model="ab-initio")
    assert res.diagnostics.total_bp == len(c1) + len(c2)
    assert {g.chrom for g in res.genes} == {"contig_1", "seq2"}
    assert gff.read_bytes() == clean_gff.read_bytes()
    assert faa.read_bytes() == clean_faa.read_bytes()
    _assert_clean_proteins(res, faa)


@pytest.mark.parametrize("ext", [".fa", ".fa.gz", ".FA.GZ"])
def test_mixed_line_endings_and_gzip_parity(
    tmp_path: Path,
    _two_contig_baseline: tuple[str, str, bytes, bytes, bytes, dict[str, object], int],
    ext: str,
):
    """Mixed LF, CRLF, lone CR, repeated CR, and empty EOF contigs must match an equivalent 4-contig LF baseline."""
    c1, c2, _gff_b, _gtf_b, _faa_b, _diag_ref, n_genes = _two_contig_baseline
    parts = [
        b"   \t \r",
        b">empty_contig\r\r\n",
        b"   \f \r",
        b">chr_plus\r\r\n",
    ]
    c1_chunks = _wrap_seq(c1, 60)
    terms = [b"\n", b"\r\n", b"\r", b"\r\r", b"\r\r\r\n", b"\n\r"]
    for idx, ch in enumerate(c1_chunks):
        parts.append(f" {ch} ".encode("utf-8") + terms[idx % len(terms)])
    parts.append(b">chr_minus\r\r\n")
    c2_chunks = _wrap_seq(c2, 60)
    for idx, ch in enumerate(c2_chunks):
        parts.append(ch.encode("utf-8") + terms[(idx + 2) % len(terms)])
    parts.append(b">empty_eof\r")
    raw = b"".join(parts)

    fa = tmp_path / f"mixed{ext}"
    if ext.lower().endswith(".gz"):
        with gzip.open(fa, "wb") as fh:
            fh.write(raw)
    else:
        fa.write_bytes(raw)

    assert sio.read_fasta(fa) == {
        "empty_contig": "",
        "chr_plus": c1,
        "chr_minus": c2,
        "empty_eof": "",
    }

    # Compare all outputs and diagnostics against an equivalent 4-contig clean LF FASTA
    # because decoy shuffling seeds incorporate the contig index (ds.ci in engine.hpp).
    clean_4_fa = tmp_path / "clean_4.fa"
    clean_4_fa.write_bytes(
        f">empty_contig\n\n>chr_plus\n{c1}\n>chr_minus\n{c2}\n>empty_eof\n".encode("utf-8")
    )
    clean_4_gff = tmp_path / "clean_4.gff3"
    clean_4_gtf = tmp_path / "clean_4.gtf"
    clean_4_faa = tmp_path / "clean_4.faa"
    clean_4_res = scansion.annotate(
        clean_4_fa,
        clean_4_gff,
        output_gtf=clean_4_gtf,
        output_proteins=clean_4_faa,
        threads=4, model="ab-initio"
    )

    gff = tmp_path / "out.gff3"
    gtf = tmp_path / "out.gtf"
    faa = tmp_path / "out.faa"
    res = scansion.annotate(fa, gff, output_gtf=gtf, output_proteins=faa, threads=4, model="ab-initio")
    assert res.diagnostics.total_bp == len(c1) + len(c2)
    assert len(res.genes) == n_genes == len(clean_4_res.genes)
    assert gff.read_bytes() == clean_4_gff.read_bytes()
    assert gtf.read_bytes() == clean_4_gtf.read_bytes()
    assert faa.read_bytes() == clean_4_faa.read_bytes()
    assert _diag_no_wall(res.diagnostics) == _diag_no_wall(clean_4_res.diagnostics)
    _assert_clean_proteins(res, faa)


def test_short_exact_cr_cases_total_bp_smoke(tmp_path: Path):
    """Smoke test: short CR variants match io.read_fasta total_bp in plain and .FA.GZ files.

    diag.json does not expose contig count or names; name/contig parity is asserted on coding contigs above.
    """
    cases = [
        ("seq_cr", b"ACGT\rTGCA\n", {"contig_1": "ACGTTGCA"}),
        ("seq_cr_hdr", b"ACGT\r>seq2\rTGCA", {"contig_1": "ACGT", "seq2": "TGCA"}),
        ("hdr_crcrlf", b">name\r\r\nACGT\n", {"name": "ACGT"}),
        ("hdr_cr_desc", b">a\rdesc\nACGT\n", {"a": "DESCACGT"}),
        ("hdr_cr_hdr", b">a\r>b\r\nACGT\r", {"a": "", "b": "ACGT"}),
        ("lf_cr_empty", b">a\n\rACGT\r\r", {"a": "ACGT"}),
        ("only_cr", b"\r\r\n\r", {}),
        ("ws_cr", b"   \r\t\r", {}),
    ]
    for label, raw, expected in cases:
        for ext in (".fa", ".FA.GZ"):
            fa = tmp_path / f"{label}{ext}"
            if ext.lower().endswith(".gz"):
                with gzip.open(fa, "wb") as fh:
                    fh.write(raw)
            else:
                fa.write_bytes(raw)
            py_seqs = sio.read_fasta(fa)
            assert py_seqs == expected, (label, ext, py_seqs, expected)
            res = scansion.annotate(fa, tmp_path / f"{label}.gff3", threads=4, model="ab-initio")
            assert res.diagnostics.total_bp == sum(len(v) for v in expected.values()), (label, ext)


def test_duplicate_header_names_with_mixed_cr(tmp_path: Path):
    """Duplicate header names with CR-CR-LF and LF must deduplicate and map identically to clean LF."""
    c1 = _make_bact_contig(406, 25, "+")
    c2 = _make_bact_contig(407, 25, "-")
    raw = f">dup\r\r\n{c1}\r>dup\r\n{c2}\r".encode("utf-8")
    clean_raw = f">dup\n{c1}\n>dup\n{c2}\n".encode("utf-8")
    fa = tmp_path / "dup_cr.fa"
    clean_fa = tmp_path / "dup_clean.fa"
    fa.write_bytes(raw)
    clean_fa.write_bytes(clean_raw)
    py_seqs = sio.read_fasta(fa)
    assert py_seqs == sio.read_fasta(clean_fa)
    assert list(py_seqs.keys()) == ["dup", "dup_dup2"]

    gff = tmp_path / "out.gff3"
    faa = tmp_path / "out.faa"
    clean_gff = tmp_path / "clean.gff3"
    clean_faa = tmp_path / "clean.faa"
    res = scansion.annotate(fa, gff, output_proteins=faa, threads=4, model="ab-initio")
    clean_res = scansion.annotate(clean_fa, clean_gff, output_proteins=clean_faa, threads=4, model="ab-initio")
    assert {g.chrom for g in res.genes} == {"dup", "dup_dup2"}
    assert {g.strand for g in res.genes if g.chrom == "dup"} == {"+"}
    assert {g.strand for g in res.genes if g.chrom == "dup_dup2"} == {"-"}
    assert res.diagnostics.total_bp == len(c1) + len(c2)
    assert gff.read_bytes() == clean_gff.read_bytes()
    assert faa.read_bytes() == clean_faa.read_bytes()
    assert _diag_no_wall(res.diagnostics) == _diag_no_wall(clean_res.diagnostics)
    _assert_clean_proteins(res, faa)


def test_non_first_empty_header_and_vt_ff_not_linebreaks(tmp_path: Path):
    """Non-first empty headers keep contig_2 numbering, and VT/FF inside headers are not treated as line breaks."""
    c1 = _make_bact_contig(409, 25, "+")
    empty_fa = tmp_path / "second_empty.fa"
    empty_fa.write_bytes(f">a\r\n>\r\r\n{c1}\r".encode("utf-8"))
    assert list(sio.read_fasta(empty_fa).keys()) == ["a", "contig_2"]
    empty_res = scansion.annotate(empty_fa, tmp_path / "second_empty.gff3", threads=4, model="ab-initio")
    assert {g.chrom for g in empty_res.genes} == {"contig_2"}

    # Python TextIOWrapper(newline=None) does not split on \v or \f (unlike str.splitlines()).
    vtff_fa = tmp_path / "vt_ff_hdr.fa"
    vtff_fa.write_bytes(f">a\vb\fc\r{c1}\r".encode("utf-8"))
    assert list(sio.read_fasta(vtff_fa).keys()) == ["a\vb\fc"]
    vtff_res = scansion.annotate(vtff_fa, tmp_path / "vt_ff_hdr.gff3", threads=4, model="ab-initio")
    assert {g.chrom for g in vtff_res.genes} == {"a\vb\fc"}
    assert vtff_res.diagnostics.total_bp == len(c1)


@pytest.mark.parametrize(
    "boundary_offset",
    [65534, 65535, 65536, 65537],
)
def test_universal_newline_buffer_boundaries(tmp_path: Path, boundary_offset: int):
    """Lines and terminators straddling the 65536-byte read buffer must join cleanly across chunks."""
    c_main = _make_bact_contig(408, 25, "+")
    header = b">pad\n"
    pad_len = boundary_offset - len(header)
    pad_seq = ("ACGT" * ((pad_len // 4) + 1))[:pad_len]
    # Sweep lone CR position across 65534..65537 so both terminators and the >target header straddle 65536.
    raw = header + pad_seq.encode("utf-8") + b"\r>target\r" + c_main.encode("utf-8") + b"\r"
    clean_raw = header + pad_seq.encode("utf-8") + b"\n>target\n" + c_main.encode("utf-8") + b"\n"

    fa = tmp_path / "boundary.fa"
    clean_fa = tmp_path / "clean.fa"
    fa.write_bytes(raw)
    clean_fa.write_bytes(clean_raw)
    assert sio.read_fasta(fa) == sio.read_fasta(clean_fa)

    gff = tmp_path / "out.gff3"
    faa = tmp_path / "out.faa"
    clean_gff = tmp_path / "clean.gff3"
    clean_faa = tmp_path / "clean.faa"
    res = scansion.annotate(fa, gff, output_proteins=faa, threads=4, model="ab-initio")
    clean_res = scansion.annotate(clean_fa, clean_gff, output_proteins=clean_faa, threads=4, model="ab-initio")
    assert res.diagnostics.total_bp == clean_res.diagnostics.total_bp
    assert {g.chrom for g in res.genes} == {"target"}
    assert gff.read_bytes() == clean_gff.read_bytes()
    assert faa.read_bytes() == clean_faa.read_bytes()
    assert _diag_no_wall(res.diagnostics) == _diag_no_wall(clean_res.diagnostics)
    _assert_clean_proteins(res, faa)


def test_long_unwrapped_line_spanning_two_read_buffers(tmp_path: Path):
    """A single unwrapped contig line exceeding 128 KiB (two 64 KiB read buffers) must match LF exactly."""
    # ~141 KiB single unwrapped line (175 genes x ~800 bp).
    long_c = _make_bact_contig(410, 175, "+")
    assert len(long_c) > 2 * (1 << 16)
    cr_fa = tmp_path / "long_cr.fa"
    lf_fa = tmp_path / "long_lf.fa"
    cr_fa.write_bytes(f">long_contig\r\r\n{long_c}\r".encode("utf-8"))
    lf_fa.write_bytes(f">long_contig\n{long_c}\n".encode("utf-8"))
    assert sio.read_fasta(cr_fa) == sio.read_fasta(lf_fa)

    cr_gff = tmp_path / "cr.gff3"
    cr_faa = tmp_path / "cr.faa"
    lf_gff = tmp_path / "lf.gff3"
    lf_faa = tmp_path / "lf.faa"
    cr_res = scansion.annotate(cr_fa, cr_gff, output_proteins=cr_faa, threads=4, model="ab-initio")
    lf_res = scansion.annotate(lf_fa, lf_gff, output_proteins=lf_faa, threads=4, model="ab-initio")
    assert cr_res.diagnostics.total_bp == len(long_c)
    assert cr_gff.read_bytes() == lf_gff.read_bytes()
    assert cr_faa.read_bytes() == lf_faa.read_bytes()
    assert _diag_no_wall(cr_res.diagnostics) == _diag_no_wall(lf_res.diagnostics)
    _assert_clean_proteins(cr_res, cr_faa)


@pytest.mark.parametrize("eol", [b"\n", b"\r\n"])
def test_clean_lf_and_crlf_control(
    tmp_path: Path,
    _two_contig_baseline: tuple[str, str, bytes, bytes, bytes, dict[str, object], int],
    eol: bytes,
):
    """Normal LF and CRLF FASTAs must produce byte-identical outputs and diagnostics."""
    c1, c2, gff_b, gtf_b, faa_b, diag_ref, n_genes = _two_contig_baseline
    lines = [">chr_plus", *_wrap_seq(c1, 60), ">chr_minus", *_wrap_seq(c2, 60)]
    raw = eol.join(line.encode("utf-8") for line in lines) + eol
    fa = tmp_path / "ctrl.fa"
    fa.write_bytes(raw)
    assert sio.read_fasta(fa) == {"chr_plus": c1, "chr_minus": c2}

    gff = tmp_path / "out.gff3"
    gtf = tmp_path / "out.gtf"
    faa = tmp_path / "out.faa"
    res = scansion.annotate(fa, gff, output_gtf=gtf, output_proteins=faa, threads=4, model="ab-initio")
    assert len(res.genes) == n_genes
    assert gff.read_bytes() == gff_b
    assert gtf.read_bytes() == gtf_b
    assert faa.read_bytes() == faa_b
    assert _diag_no_wall(res.diagnostics) == diag_ref
    _assert_clean_proteins(res, faa)
