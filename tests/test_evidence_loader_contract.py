"""Tests for case-insensitive GTF/GFF3 detection and CRLF handling in evidence loaders."""
from pathlib import Path
import numpy as np

import scansion


def _build_spliced_fixture(tmp_path: Path):
    rng = np.random.default_rng(77)
    codons = ["GCT", "GAA", "CTG", "AAA", "GGT", "ATC", "CCG", "CGT", "TTC", "GAC"]
    parts = ["ATATAT" * 60]
    cur = len(parts[0])
    coords = []
    for _ in range(60):
        ex1 = "ATG" + "".join(rng.choice(codons, size=120)) + "CAG"
        intr = "GTAAGT" + ("TTAT" * 16) + "TTTTTTTCAG"
        ex2 = "".join(rng.choice(codons, size=120)) + "TAA"
        coords.append(
            (cur + 1, cur + len(ex1), cur + len(ex1) + len(intr) + 1, cur + len(ex1) + len(intr) + len(ex2))
        )
        sp = "ATATTTAT" * 40
        parts.append(ex1 + intr + ex2 + sp)
        cur += len(ex1) + len(intr) + len(ex2) + len(sp)
    fa = tmp_path / "spliced.fa"
    fa.write_text(">c1\n" + "".join(parts) + "\n", encoding="utf-8")
    return fa, coords


def test_rna_evidence_uppercase_ext_and_crlf_decoupled(tmp_path: Path):
    """RNA GTF and junction TSV loaders must accept uppercase extensions and CRLF line endings."""
    fa, coords = _build_spliced_fixture(tmp_path)

    gtf_lines = []
    tsv_lines = []
    for i, (gs, d1, a2, ge) in enumerate(coords):
        gtf_lines.append(f'c1\tWEFT\texon\t{gs}\t{d1}\t.\t+\t.\tgene_id "g{i}"; transcript_id "t{i}"; cov "25.0";')
        gtf_lines.append(f'c1\tWEFT\texon\t{a2}\t{ge}\t.\t+\t.\tgene_id "g{i}"; transcript_id "t{i}"; cov "25.0";')
        tsv_lines.append(f"c1\t{d1 + 1}\t{a2 - 1}\t+")

    # Distinct stems so case-insensitive filesystems (macOS APFS, Windows) never collide
    gtf_lc_lf = tmp_path / "rna_lc_lf.gtf"
    gtf_uc_lf = tmp_path / "rna_uc_lf.GTF"
    gtf_lc_crlf = tmp_path / "rna_lc_crlf.gtf"
    gtf_lc_lf.write_bytes(("\n".join(gtf_lines) + "\n").encode("utf-8"))
    gtf_uc_lf.write_bytes(("\n".join(gtf_lines) + "\n").encode("utf-8"))
    gtf_lc_crlf.write_bytes(("\r\n".join(gtf_lines) + "\r\n").encode("utf-8"))

    tsv_lf = tmp_path / "junc_lf.tsv"
    tsv_crlf = tmp_path / "junc_crlf.tsv"
    tsv_lf.write_bytes(("\n".join(tsv_lines) + "\n").encode("utf-8"))
    tsv_crlf.write_bytes(("\r\n".join(tsv_lines) + "\r\n").encode("utf-8"))

    out_ab = tmp_path / "ab.gff3"
    out_lc_lf = tmp_path / "gtf_lc_lf.gff3"
    out_uc_lf = tmp_path / "gtf_uc_lf.gff3"
    out_lc_crlf = tmp_path / "gtf_lc_crlf.gff3"
    out_tsv_lf = tmp_path / "tsv_lf.gff3"
    out_tsv_crlf = tmp_path / "tsv_crlf.gff3"

    scansion.annotate(fa, out_ab, threads=4, model="ab-initio")
    scansion.annotate(fa, out_lc_lf, rna=gtf_lc_lf, threads=4, model="ab-initio")
    scansion.annotate(fa, out_uc_lf, rna=gtf_uc_lf, threads=4, model="ab-initio")
    scansion.annotate(fa, out_lc_crlf, rna=gtf_lc_crlf, threads=4, model="ab-initio")
    scansion.annotate(fa, out_tsv_lf, rna=tsv_lf, threads=4, model="ab-initio")
    scansion.annotate(fa, out_tsv_crlf, rna=tsv_crlf, threads=4, model="ab-initio")

    assert out_lc_lf.read_bytes() != out_ab.read_bytes()
    assert out_uc_lf.read_bytes() == out_lc_lf.read_bytes()
    assert out_lc_crlf.read_bytes() == out_lc_lf.read_bytes()
    assert out_tsv_lf.read_bytes() != out_ab.read_bytes()
    assert out_tsv_crlf.read_bytes() == out_tsv_lf.read_bytes()


def test_protein_evidence_uppercase_ext_and_crlf_decoupled(tmp_path: Path):
    """Protein GFF3 loader must accept uppercase extensions and CRLF line endings independently."""
    fa, coords = _build_spliced_fixture(tmp_path)

    prot_lines = []
    for i, (gs, d1, a2, ge) in enumerate(coords[:40]):
        prot_lines.append(f"c1\tPROT\tCDS\t{gs}\t{d1}\t.\t+\t0\tParent=P{i}")
        prot_lines.append(f"c1\tPROT\tCDS\t{a2}\t{ge}\t.\t+\t0\tParent=P{i}")

    p_lc_lf = tmp_path / "prot_lc_lf.gff3"
    p_uc_lf = tmp_path / "prot_uc_lf.GFF3"
    p_lc_crlf = tmp_path / "prot_lc_crlf.gff3"
    p_lc_lf.write_bytes(("\n".join(prot_lines) + "\n").encode("utf-8"))
    p_uc_lf.write_bytes(("\n".join(prot_lines) + "\n").encode("utf-8"))
    p_lc_crlf.write_bytes(("\r\n".join(prot_lines) + "\r\n").encode("utf-8"))

    out_ab = tmp_path / "p_ab.gff3"
    out_lc_lf = tmp_path / "p_lc_lf.gff3"
    out_uc_lf = tmp_path / "p_uc_lf.gff3"
    out_lc_crlf = tmp_path / "p_lc_crlf.gff3"

    scansion.annotate(fa, out_ab, threads=4, model="ab-initio")
    scansion.annotate(fa, out_lc_lf, proteins=p_lc_lf, threads=4, model="ab-initio")
    scansion.annotate(fa, out_uc_lf, proteins=p_uc_lf, threads=4, model="ab-initio")
    scansion.annotate(fa, out_lc_crlf, proteins=p_lc_crlf, threads=4, model="ab-initio")

    assert out_lc_lf.read_bytes() != out_ab.read_bytes()
    assert out_uc_lf.read_bytes() == out_lc_lf.read_bytes()
    assert out_lc_crlf.read_bytes() == out_lc_lf.read_bytes()
