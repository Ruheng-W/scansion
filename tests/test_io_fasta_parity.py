"""Tests for Python FASTA/protein I/O parity with scansion-core."""
from pathlib import Path
import numpy as np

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


def _parse_faa_strict(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur: str | None = None
    buf: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if cur is not None:
                records.append((cur, "".join(buf)))
            cur = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if cur is not None:
        records.append((cur, "".join(buf)))
    return records


def test_read_fasta_matches_core_naming_contract(tmp_path: Path):
    """Python read_fasta must match main.cpp contig naming across duplicates, empty headers, and spaces."""
    c1 = _make_bact_contig(1, 25, "+")
    c2 = _make_bact_contig(2, 25, "-")
    c3 = _make_bact_contig(3, 25, "+")
    c4 = _make_bact_contig(4, 25, "-")
    c5 = _make_bact_contig(5, 25, "+")

    fa = tmp_path / "adversarial_names.fa"
    fa.write_bytes(
        (
            f">dup\r\n{c1}\r\n"
            f">dup\r\n{c2}\r\n"
            f">dup_dup2\r\n{c3}\r\n"
            f">   \r\n{c4}\r\n"
            f">  spaced_name desc\r\n{c5}\r\n"
        ).encode("utf-8")
    )

    py_seqs = sio.read_fasta(fa)
    assert list(py_seqs.keys()) == [
        "dup",
        "dup_dup2",
        "dup_dup2_dup2",
        "contig_4",
        "spaced_name",
    ]

    out_faa = tmp_path / "adversarial_names.faa"
    res = scansion.annotate(fa, tmp_path / "adversarial_names.gff3", output_proteins=out_faa, threads=4)
    core_chroms = {g.chrom for g in res.genes}
    assert core_chroms == set(py_seqs.keys())

    prots = _parse_faa_strict(out_faa)
    prot_ids = [pid for pid, _ in prots]
    assert len(prot_ids) == len(set(prot_ids)) == len(res.genes)
    by_id = dict(prots)
    for g in res.genes:
        pep = by_id[g.gene_id]
        cds_bp = sum(e - s + 1 for s, e in g.exons)
        assert len(pep) == cds_bp // 3 - 1
        assert "*" not in pep
        assert "X" not in pep
        assert pep[0] in ("M", "V", "L", "I")


def test_empty_header_and_headerless_fasta_faa(tmp_path: Path):
    """Empty '>' headers and headerless FASTAs must resolve to contig_1 without crashing."""
    c1 = _make_bact_contig(11, 25, "+")

    for label, content in [
        ("empty_hdr", f">\n{c1}\n"),
        ("headerless", f"{c1}\n"),
    ]:
        fa = tmp_path / f"{label}.fa"
        fa.write_text(content, encoding="utf-8")
        faa = tmp_path / f"{label}.faa"
        res = scansion.annotate(fa, tmp_path / f"{label}.gff3", output_proteins=faa, threads=4)
        assert len(res.genes) >= 20
        assert {g.chrom for g in res.genes} == {"contig_1"}
        prots = _parse_faa_strict(faa)
        assert len(prots) == len(res.genes)
        assert all("*" not in p and "X" not in p for _, p in prots)


def test_uracil_and_iupac_protein_translation_parity(tmp_path: Path):
    """Uracil (U/u) FASTA must produce byte-identical FAA to thymine FASTA on both strands."""
    both = _make_bact_contig(11, 25, "+") + _make_bact_contig(22, 25, "-")
    t_fa = tmp_path / "seq_t.fa"
    u_fa = tmp_path / "seq_u.fa"
    t_fa.write_text(f">seq\n{both}\n", encoding="utf-8")
    u_fa.write_text(">seq\n" + both.replace("T", "U") + "\n", encoding="utf-8")

    t_faa = tmp_path / "seq_t.faa"
    u_faa = tmp_path / "seq_u.faa"
    scansion.annotate(t_fa, tmp_path / "seq_t.gff3", output_proteins=t_faa, threads=4)
    scansion.annotate(u_fa, tmp_path / "seq_u.gff3", output_proteins=u_faa, threads=4)
    assert u_faa.read_text(encoding="utf-8") == t_faa.read_text(encoding="utf-8")
    assert sio.revcomp("AURYSWKMBDHVN") == "NBDHVKMWSRYAT"
    assert sio.revcomp("auryswkmbdhvn") == "nbdhvkmwsryat"
