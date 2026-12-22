"""Null-calibration, determinism, and invariance tests for SCANSION."""
import numpy as np
import pytest

import scansion
from scansion.io import revcomp


def _random_dna(length: int, gc: float, seed: int) -> str:
    rng = np.random.default_rng(seed)
    p_gc = gc / 2.0
    p_at = (1.0 - gc) / 2.0
    bases = np.array(list("ACGT"))
    return "".join(rng.choice(bases, size=length, p=[p_at, p_gc, p_gc, p_at]))


@pytest.mark.parametrize("gc,seed", [(0.30, 101), (0.50, 202), (0.68, 303)])
def test_random_dna_zero_hallucinations(gc: float, seed: int):
    """Random DNA across GC regimes (30%, 50%, 68%) MUST yield 0 hallucinated genes."""
    seq = _random_dna(250_000, gc=gc, seed=seed)
    res = scansion.predict_genes({"rand_contig": seq}, threads=4, model="ab-initio")
    assert res.diagnostics.n_genes_final == 0
    assert len(res.genes) == 0


def test_tandem_microsatellite_zero_hallucinations():
    """Trinucleotide & hexanucleotide microsatellite arrays MUST yield 0 hallucinated genes."""
    seq = ("CAGCAGCAG" * 5000) + ("AATTCC" * 5000) + _random_dna(100_000, 0.50, 404)
    res = scansion.predict_genes({"microsat": seq}, threads=4, model="ab-initio")
    assert len(res.genes) == 0


def test_deterministic_across_threads():
    """Single-threaded (-t 1) and multi-threaded (-t 4) runs must produce identical predictions."""
    # Construct a synthetic multi-gene bacterial-like contig with strong codon bias + RBS
    rng = np.random.default_rng(7)
    sense_codons = ["GCT", "GAA", "CTG", "AAA", "GGT", "ATC", "CCG", "CGT", "TTC", "GAC", "ACG", "GTG"]
    parts = [_random_dna(2000, 0.40, 1)]
    for i in range(40):
        # Upstream Shine-Dalgarno AGGAGG + 7 bp spacer + ATG + 250 biased sense codons + TAA
        body = "".join(rng.choice(sense_codons, size=250))
        parts.append("AGGAGGAATTATA" + "ATG" + body + "TAA")
        parts.append(_random_dna(400, 0.40, 10 + i))
    contig = "".join(parts)

    r1 = scansion.predict_genes({"c1": contig}, threads=1, model="ab-initio")
    r4 = scansion.predict_genes({"c1": contig}, threads=4, model="ab-initio")
    assert len(r1.genes) >= 35
    sig1 = [(g.chrom, g.strand, tuple(g.exons)) for g in r1.genes]
    sig4 = [(g.chrom, g.strand, tuple(g.exons)) for g in r4.genes]
    assert sig1 == sig4


def test_contig_permutation_and_rc_invariance():
    """Permuting contig order yields identical calls; reverse-complementing yields mirrored calls."""
    rng = np.random.default_rng(19)
    sense_codons = ["GCT", "GAA", "CTG", "AAA", "GGT", "ATC", "CCG", "CGT", "TTC", "GAC"]
    def make_contig(seed_off: int) -> str:
        p = [_random_dna(1500, 0.38, seed_off)]
        for i in range(25):
            p.append("AGGAGGAATTATA" + "ATG" + "".join(rng.choice(sense_codons, size=220)) + "TAA")
            p.append(_random_dna(350, 0.38, seed_off + i + 1))
        return "".join(p)

    c1 = make_contig(100)
    c2 = make_contig(500)
    rf = scansion.predict_genes({"c1": c1, "c2": c2}, threads=4, model="ab-initio")
    rr = scansion.predict_genes({"c2": c2, "c1": c1}, threads=4, model="ab-initio")
    sf = {(g.chrom, g.strand, tuple(g.exons)) for g in rf.genes}
    sr = {(g.chrom, g.strand, tuple(g.exons)) for g in rr.genes}
    assert sf == sr

    # Reverse-complement invariance check
    L1 = len(c1)
    r_orig = scansion.predict_genes({"c1": c1}, threads=4, model="ab-initio")
    r_rc = scansion.predict_genes({"c1": revcomp(c1)}, threads=4, model="ab-initio")
    s_orig = {(g.strand, tuple(g.exons)) for g in r_orig.genes}
    s_rc_mir = {
        ("-" if g.strand == "+" else "+", tuple(sorted((L1 - e + 1, L1 - s + 1) for s, e in g.exons)))
        for g in r_rc.genes
    }
    jaccard = len(s_orig & s_rc_mir) / max(1, len(s_orig | s_rc_mir))
    assert jaccard >= 0.95
