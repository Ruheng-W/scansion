"""Permanent exact strand-orientation and contig-order symmetry property tests for SCANSION v1.4.5.
Zero tolerance: every predicted gene (contig, strand, exact exon coordinates) must match identically
under reverse-complementation, contig reversal, mixed selective-RC + permutation, active --rna
(5-column 1-based junction TSV), active --proteins (BLAST6 TSV), and a multi-slice heterogeneous-GC
assembly that fails on v1.4.4.
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import scansion

_RC = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def _rc(s: str) -> str:
    return s.translate(_RC)[::-1]


def _make_multi_contig_spliced(seed: int = 20261220) -> list[tuple[str, str]]:
    rng = np.random.default_rng(seed)
    codons = [
        "GCT", "GAA", "CTG", "AAA", "GGT", "TCC", "CAG", "ATC", "TTC", "GAC",
        "CCG", "GTG", "TAC", "AAC", "CGT", "ACC", "GCG", "GAT", "CTC", "AAG",
    ]
    bases = np.array(list("ACGT"))
    contigs = []
    for ci, n_genes in enumerate((26, 22, 18)):
        parts = ["".join(rng.choice(bases, size=500 + ci * 137))]
        for gi in range(n_genes):
            ex1 = "GCCACCATG" + "".join(rng.choice(codons, size=120 + int(rng.integers(0, 35))))
            mid = "".join(rng.choice(bases, size=40))
            intron = "GTAAGT" + mid + "CTAAC" + "TTTTTTTTCCTTT" + "CAG"
            ex2 = "".join(rng.choice(codons, size=140 + int(rng.integers(0, 35)))) + "TAA"
            gene = ex1 + intron + ex2
            if gi % 2 == 1:
                gene = _rc(gene)
            parts.append(gene + "".join(rng.choice(bases, size=420 + int(rng.integers(0, 150)))))
        contigs.append((f"ctg_{ci}", "".join(parts)))
    return contigs


def _make_heterogeneous_gc_multi_slice(seed: int = 20261225) -> list[tuple[str, str]]:
    """Multi-contig 1.8 Mb spliced genome with a strong 35%->65% GC gradient crossing SLICE_LEN (500 kb),
    so v1.4.4 breaks strand & contig-order symmetry while v1.4.5 achieves exact 1.000000 (0 diffs).
    """
    rng = np.random.default_rng(seed)
    at_codons = ["GCT", "GAA", "TTA", "AAA", "GGT", "TCT", "CAA", "ATT", "TTT", "GAT", "CCA", "GTT", "TAT", "AAT", "AGA", "ACT"]
    gc_codons = ["GCG", "GAG", "CTG", "AAG", "GGC", "TCC", "CAG", "ATC", "TTC", "GAC", "CCG", "GTG", "TAC", "AAC", "CGC", "ACC"]
    contigs = []
    for ci, (n_genes, p_gc) in enumerate(((120, 0.36), (110, 0.50), (100, 0.64))):
        # Asymmetric GC ramp inside each contig (low-GC 5' end -> high-GC 3' end) to exercise >500 kb probe folds!
        bg_at = np.array(list("AAATTTGC"))
        bg_gc = np.array(list("GGGCCCAT"))
        parts = ["".join(rng.choice(bg_at, size=2400))]
        for gi in range(n_genes):
            frac = gi / max(1, n_genes - 1)
            cods = gc_codons if (frac * 0.7 + (p_gc - 0.35)) > 0.50 else at_codons
            ex1 = "GCCACCATG" + "".join(rng.choice(cods, size=90 + int(rng.integers(0, 45))))
            int_bg = bg_gc if frac > 0.5 else bg_at
            intron = "GTAAGT" + "".join(rng.choice(int_bg, size=55 + int(rng.integers(0, 40)))) + "CTAAC" + "TTTTTTTTCCTTT" + "CAG"
            ex2 = "".join(rng.choice(cods, size=110 + int(rng.integers(0, 50)))) + "TAA"
            gene = ex1 + intron + ex2
            if gi % 3 == 1:
                gene = _rc(gene)
            ig_bg = bg_gc if frac > 0.55 else bg_at
            parts.append(gene + "".join(rng.choice(ig_bg, size=4200 + int(rng.integers(0, 800)))))
        contigs.append((f"grad_ctg_{ci}", "".join(parts)))
    return contigs


def _write_fa(recs: list[tuple[str, str]], path: Path) -> None:
    with open(path, "w") as fh:
        for name, seq in recs:
            fh.write(f">{name}\n{seq}\n")


def _gene_set(res, lens: dict[str, int], is_rc: bool = False) -> set:
    out = set()
    for g in res.genes:
        L = lens[g.chrom]
        if not is_rc:
            out.add((g.chrom, g.strand, tuple((s, e) for s, e in g.exons)))
        else:
            nst = "-" if g.strand == "+" else "+"
            exs = tuple((L - e + 1, L - s + 1) for s, e in reversed(g.exons))
            out.add((g.chrom, nst, exs))
    return out


def test_exact_strand_and_contig_order_symmetry_spliced(tmp_path: Path):
    """Exact gene-by-gene equality (Jaccard == 1.0, 0 diffs) under RC, reverse order, and selective-RC permutation."""
    recs = _make_multi_contig_spliced(seed=20261220)
    lens = {c: len(s) for c, s in recs}
    fa_fwd = tmp_path / "fwd.fa"
    fa_rc  = tmp_path / "rc.fa"
    fa_rev = tmp_path / "rev.fa"
    fa_mix = tmp_path / "mix.fa"
    _write_fa(recs, fa_fwd)
    _write_fa([(c, _rc(s)) for c, s in recs], fa_rc)
    _write_fa(list(reversed(recs)), fa_rev)
    _write_fa([(recs[1][0], _rc(recs[1][1])), recs[2], (recs[0][0], _rc(recs[0][1]))], fa_mix)

    r_fwd = scansion.annotate(str(fa_fwd), threads=4, model="ab-initio")
    r_rc  = scansion.annotate(str(fa_rc),  threads=4, model="ab-initio")
    r_rev = scansion.annotate(str(fa_rev), threads=4, model="ab-initio")
    r_mix = scansion.annotate(str(fa_mix), threads=4, model="ab-initio")

    assert len(r_fwd.genes) >= 30
    sf = _gene_set(r_fwd, lens, is_rc=False)
    sr = _gene_set(r_rc,  lens, is_rc=True)
    so = _gene_set(r_rev, lens, is_rc=False)
    assert sf == sr, f"RC mismatch: {len(sf ^ sr)} differing genes"
    assert sf == so, f"Contig-order mismatch: {len(sf ^ so)} differing genes"
    assert r_fwd.diagnostics.splicing_enabled == r_rc.diagnostics.splicing_enabled == r_rev.diagnostics.splicing_enabled
    flipped = {recs[0][0], recs[1][0]}
    sm = set()
    for g in r_mix.genes:
        L = lens[g.chrom]
        if g.chrom not in flipped:
            sm.add((g.chrom, g.strand, tuple((s, e) for s, e in g.exons)))
        else:
            nst = "-" if g.strand == "+" else "+"
            sm.add((g.chrom, nst, tuple((L - e + 1, L - s + 1) for s, e in reversed(g.exons))))
    assert sf == sm, f"Mixed selective-RC + permutation mismatch: {len(sf ^ sm)} differing genes"


def test_v145_fixes_v144_heterogeneous_gc_rc_asymmetry(tmp_path: Path):
    """Multi-slice (~1.8 Mb) heterogeneous-GC genome that fails RC/order symmetry on v1.4.4 and hits 0 diffs on v1.4.5."""
    recs = _make_heterogeneous_gc_multi_slice(seed=20261225)
    lens = {c: len(s) for c, s in recs}
    fa_fwd = tmp_path / "grad_fwd.fa"
    fa_rc  = tmp_path / "grad_rc.fa"
    fa_rev = tmp_path / "grad_rev.fa"
    _write_fa(recs, fa_fwd)
    _write_fa([(c, _rc(s)) for c, s in recs], fa_rc)
    _write_fa(list(reversed(recs)), fa_rev)

    r_fwd = scansion.annotate(str(fa_fwd), threads=4, model="ab-initio")
    r_rc  = scansion.annotate(str(fa_rc),  threads=4, model="ab-initio")
    r_rev = scansion.annotate(str(fa_rev), threads=4, model="ab-initio")
    sf = _gene_set(r_fwd, lens, is_rc=False)
    sr = _gene_set(r_rc,  lens, is_rc=True)
    so = _gene_set(r_rev, lens, is_rc=False)
    assert len(sf) >= 200
    assert sf == sr, f"Heterogeneous-GC RC mismatch: {len(sf ^ sr)} differing genes"
    assert sf == so, f"Heterogeneous-GC contig-order mismatch: {len(sf ^ so)} differing genes"


def test_exact_strand_symmetry_with_rna_evidence(tmp_path: Path):
    """Verify active --rna 5-col 1-based junction TSV shifts predictions vs ab initio AND hits 0 diffs under RC."""
    recs = _make_multi_contig_spliced(seed=20261221)
    lens = {c: len(s) for c, s in recs}
    fa_fwd = tmp_path / "fwd.fa"
    fa_rc  = tmp_path / "rc.fa"
    _write_fa(recs, fa_fwd)
    _write_fa([(c, _rc(s)) for c, s in recs], fa_rc)

    # Valid 5-column 1-based inclusive intron TSV (chrom, start1, end1, strand, count) read by load_rna_evidence!
    # Include both true introns AND novel shifted GT..AG junctions so --rna demonstrably changes calls vs ab initio!
    tsv_fwd = tmp_path / "rna_fwd.tsv"
    tsv_rc  = tmp_path / "rna_rc.tsv"
    juncs_f, juncs_r = [], []
    for c, s in recs:
        L = len(s)
        pos = s.find("GT")
        n_added = 0
        while pos != -1 and pos + 140 < L and n_added < 90:
            ag = s.find("AG", pos + 55, pos + 135)
            if ag != -1:
                s1 = pos + 1          # 1-based inclusive start of GT
                e1 = ag + 2           # 1-based inclusive end of AG
                juncs_f.append(f"{c}\t{s1}\t{e1}\t+\t40\n")
                juncs_r.append(f"{c}\t{L - e1 + 1}\t{L - s1 + 1}\t-\t40\n")
                n_added += 1
            pos = s.find("GT", pos + 260)
    tsv_fwd.write_text("".join(juncs_f))
    tsv_rc.write_text("".join(juncs_r))

    r_ab  = scansion.annotate(str(fa_fwd), threads=4, model="ab-initio")
    r_fwd = scansion.annotate(str(fa_fwd), rna=str(tsv_fwd), threads=4, model="ab-initio")
    r_rc  = scansion.annotate(str(fa_rc),  rna=str(tsv_rc),  threads=4, model="ab-initio")
    sab = _gene_set(r_ab,  lens, is_rc=False)
    sf  = _gene_set(r_fwd, lens, is_rc=False)
    sr  = _gene_set(r_rc,  lens, is_rc=True)
    assert len(sf) >= 30
    assert sf != sab, "RNA junctions had zero effect vs ab initio (test would be vacuous!)"
    assert sf == sr, f"RNA-guided RC mismatch: {len(sf ^ sr)} differing genes"


def test_exact_strand_symmetry_with_protein_evidence(tmp_path: Path):
    """Verify active --proteins BLAST6 TSV shifts predictions vs ab initio AND hits 0 diffs under RC."""
    recs = _make_multi_contig_spliced(seed=20261222)
    lens = {c: len(s) for c, s in recs}
    fa_fwd = tmp_path / "fwd.fa"
    fa_rc  = tmp_path / "rc.fa"
    _write_fa(recs, fa_fwd)
    _write_fa([(c, _rc(s)) for c, s in recs], fa_rc)

    tsv_fwd = tmp_path / "prot_fwd.tsv"
    tsv_rc  = tmp_path / "prot_rc.tsv"
    hf, hr = [], []
    for c, s in recs:
        L = len(s)
        pos = s.find("GCCACCATG")
        idx = 0
        while pos != -1 and pos + 360 < L:
            s1 = pos + 7
            e1 = pos + 360
            hf.append(f"{c}\tprot_{c}_{idx}\t92.0\t118\t8\t0\t{s1}\t{e1}\t1\t118\t1e-40\t210.0\n")
            hr.append(f"{c}\tprot_{c}_{idx}\t92.0\t118\t8\t0\t{L - s1 + 1}\t{L - e1 + 1}\t1\t118\t1e-40\t210.0\n")
            pos = s.find("GCCACCATG", pos + 500)
            idx += 1
    tsv_fwd.write_text("".join(hf))
    tsv_rc.write_text("".join(hr))

    r_ab  = scansion.annotate(str(fa_fwd), threads=4, model="ab-initio")
    r_fwd = scansion.annotate(str(fa_fwd), proteins=str(tsv_fwd), threads=4, model="ab-initio")
    r_rc  = scansion.annotate(str(fa_rc),  proteins=str(tsv_rc),  threads=4, model="ab-initio")
    sab = _gene_set(r_ab,  lens, is_rc=False)
    sf  = _gene_set(r_fwd, lens, is_rc=False)
    sr  = _gene_set(r_rc,  lens, is_rc=True)
    assert len(sf) >= 30
    assert sf != sab, "Protein hints had zero effect vs ab initio!"
    assert sf == sr, f"Protein-guided RC mismatch: {len(sf ^ sr)} differing genes"

