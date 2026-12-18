"""FASTA, GFF3, GTF, and protein translation I/O utilities for SCANSION."""

from __future__ import annotations

from dataclasses import dataclass
import gzip
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")

GENETIC_CODE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def revcomp(seq: str) -> str:
    return seq.translate(RC_TABLE)[::-1]


def read_fasta(path: str | Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    cur: str | None = None
    buf: List[str] = []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf).upper()
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur is not None:
            seqs[cur] = "".join(buf).upper()
    return seqs


def translate_cds(dna: str, genetic_code: int = 1) -> str:
    dna = dna.upper()
    aa: List[str] = []
    for i in range(0, len(dna) - 2, 3):
        c = dna[i : i + 3]
        if genetic_code == 4 and c == "TGA":
            aa.append("W")
        elif genetic_code == 6 and c in ("TAA", "TAG"):
            aa.append("Q")
        else:
            aa.append(GENETIC_CODE.get(c, "X"))
    if aa and aa[-1] == "*":
        aa.pop()
    return "".join(aa)


def write_proteins_fasta(
    genes: Sequence["GenePrediction"],
    genome_fasta: str | Path,
    out_faa: str | Path,
    genetic_code: int = 1,
) -> int:
    seqs = read_fasta(genome_fasta)
    written = 0
    with open(out_faa, "w", encoding="utf-8") as fh:
        for g in genes:
            seq = seqs.get(g.chrom)
            if seq is None or not g.exons:
                continue
            spliced = "".join(seq[s - 1 : e] for s, e in g.exons)
            if g.strand == "-":
                spliced = revcomp(spliced)
            pep = translate_cds(spliced, genetic_code=genetic_code)
            if pep:
                fh.write(f">{g.gene_id} {g.chrom}:{g.start}-{g.end}({g.strand}) score={g.score:.2f}\n")
                for i in range(0, len(pep), 80):
                    fh.write(pep[i : i + 80] + "\n")
                written += 1
    return written


def write_gtf(genes: Sequence["GenePrediction"], out_gtf: str | Path) -> None:
    with open(out_gtf, "w", encoding="utf-8") as fh:
        for g in genes:
            if not g.exons:
                continue
            tid = f"{g.gene_id}.t1"
            attrs = f'gene_id "{g.gene_id}"; transcript_id "{tid}";'
            fh.write(
                f"{g.chrom}\tSCANSION\ttranscript\t{g.start}\t{g.end}\t{g.score:.2f}\t{g.strand}\t.\t{attrs}\n"
            )
            phases = [0] * len(g.exons)
            cum = 0
            order = range(len(g.exons)) if g.strand == "+" else range(len(g.exons) - 1, -1, -1)
            for k in order:
                phases[k] = (3 - (cum % 3)) % 3
                s, e = g.exons[k]
                cum += e - s + 1
            for (s, e), ph in zip(g.exons, phases):
                fh.write(
                    f"{g.chrom}\tSCANSION\texon\t{s}\t{e}\t{g.score:.2f}\t{g.strand}\t.\t{attrs}\n"
                )
                fh.write(
                    f"{g.chrom}\tSCANSION\tCDS\t{s}\t{e}\t{g.score:.2f}\t{g.strand}\t{ph}\t{attrs}\n"
                )
