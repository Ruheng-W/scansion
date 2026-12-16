# SCANSION

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/scansion/blob/main/paper/SCANSION.pdf)

**Zero-retrain eukaryotic and prokaryotic gene prediction with zero tuning knobs.**

SCANSION annotates protein-coding genes directly from raw genomic FASTA with a single C++20/OpenMP statistical core that self-calibrates on the input genome itself—requiring no species presets, no pretrained clade HMMs, and no manual retraining. Optional RNA-seq splice junctions/transcripts (GTF/GFF3/TSV) and cross-species protein alignments (BLAST6 TSV or spliced GFF3) enter the same unified inference model.

---

## Architecture

![SCANSION Unified Architecture & Invariants](figures/fig3_architecture_and_invariants.png)

SCANSION runs the same six-step pipeline across bacteria, archaea, fungi, invertebrates, plants, and vertebrates:

1. **Dispersed-repeat & local-composition modeling:** A direct-indexed 4-bit canonical 15-mer counter (512 MB, freed after mask construction) flags dispersed repeats *de novo* without external repeat libraries, paired with a short-period tandem-repeat predictor and continuous 256-bp local-GC and CpG O/E background tilting.
2. **Stop-conditioned coding model:** 3-periodic Context-Tree-Weighted (CTW) sense-codon/dicodon log-likelihoods factored against stop-free background survival, stored as O(L) prefix sums with zero cross-boundary smearing.
3. **Biophysical + multi-scale boundary potentials:** Universal Turner (2004) RNA duplex stacking affinities (U1, U11, U2 branchpoint, 16S anti-Shine-Dalgarno RBS), position-specific Weight Array Models (WAM), and 10 kb dyadic bidirectional IIR boundary step-gradients (streamed in 256 kb tiles) calibrated via 2-fold spatially cross-fitted IRLS-logistic regression with Kraft partition normalization.
4. **Exact sparse event-space decoding:** Dynamic programming over sparse start, stop, donor, and acceptor events with separate major (U2: `GT`/`GC`–`AG`) and minor (U12: `AT`–`AC`) spliceosome banks, 6 split-codon phase states (including phase-2 `TA|GT` recovery), exact O(K|V|) curvature-dual monotone hulls for shifted Hyper-Erlang + polymer-loop intron lengths, prokaryotic same-strand operon overlaps, and a competing spliced non-coding (`lncRNA`) track.
5. **Out-of-fold regime selection & shuffled-decoy score calibration:** A two-fold spatially held-out description-length test with Miller–Madow finite-sample KL correction decides whether the genome splices; Altschul–Erickson local dinucleotide-shuffled decoys calibrate the final gene score cutoff.
6. **Standard outputs:** Emits valid GFF3, GTF, and translated protein FASTA (`.faa`) with exact reading frames and zero internal stop codons.

---

## Installation

Requires Python >= 3.10 and a C++20 compiler (`g++` or `clang++`; OpenMP optional for multi-threading). Pure CPU—no GPU required.

```bash
pip install scansion
# or from source:
git clone <repository-url> && cd scansion
pip install .
```

## Quick Start

### Command Line

```bash
# Mode A: Ab initio (zero species flags, zero retraining)
scansion predict genome.fa -o genes.gff3 --gtf genes.gtf --faa proteins.faa -t 16

# Mode B: + RNA-seq evidence (assembled GTF/GFF3 or 5-column junction TSV)
scansion predict genome.fa --rna transcripts.gtf -o genes.gff3 -t 16

# Mode C: + Cross-species protein evidence (BLAST6 blastx/tblastn TSV or spliced GFF3)
scansion predict genome.fa --proteins hits.tsv -o genes.gff3 -t 16

# Mode B+C: RNA-seq + cross-species protein evidence combined
scansion predict genome.fa --rna junctions.tsv --proteins hits.gff3 -o genes.gff3 -t 16
```

### Python API

```python
import scansion

result = scansion.annotate(
    "genome.fa",
    output_gff3="genes.gff3",
    rna="transcripts.gtf",          # optional
    proteins="protein_hits.tsv",    # optional
    output_proteins="proteins.faa", # optional
    threads=16,
)
print(f"Predicted {len(result.genes)} genes in {result.diagnostics.wall_sec:.1f}s")
```

---

## Benchmarks

All numbers below were generated with the packaged portable `scansion-core` binary (v1.0.0) and read programmatically from verified JSON provenance.

### Cross-Kingdom *Ab Initio*, Prokaryote GC Sweep, Null Calibration & Scaling

![Cross-Kingdom Ab Initio, Prokaryote GC Panel, Null Controls & Scaling](figures/fig1_cross_kingdom_and_nulls.png)

#### Public Multi-Kingdom Reference Panel (Development / Tuning Set — *Ab Initio*)

| Genome | Size | SCANSION nt / ex / int / gene F1 | AUGUSTUS (species model) nt / ex / int / gene F1 | GlimmerHMM (species model) ex / int F1 | Prodigal nt / gene F1 | SCANSION Wall (16t) |
|---|---:|---:|---:|---:|---:|---:|
| *E. coli* K-12 | 4.6 Mb | **96.5 / 85.3 / — / 85.3** | — | — | 98.3 / 90.3 | 6.3 s |
| *S. cerevisiae* | 12.2 Mb | **95.2 / 72.2 / 32.2 / 75.3** | 98.5 / 84.0 / 46.7 / 85.8 | — | 96.7 / 72.3 | 10.6 s |
| *S. pombe* | 12.6 Mb | **97.6 / 81.8 / 84.8 / 75.8** | 98.6 / 87.8 / 91.0 / 82.4 | — | 92.2 / 32.0 | 15.1 s |
| *C. elegans* (I+III) | 28.9 Mb | **92.2 / 79.1 / 84.7 / 45.0** | 93.5 / 82.9 / 86.8 / 52.3 | 44.2 / 44.1 | 53.8 / 0.3 | 22.2 s |
| *D. melanogaster* (2L) | 24.9 Mb | **88.0 / 64.5 / 72.0 / 37.7** | 91.9 / 73.6 / 77.2 / 53.6 | — | 49.5 / 2.9 | 23.2 s |
| *A. thaliana* (chr1+2) | 49.0 Mb | **86.5 / 71.7 / 81.9 / 35.4** | 88.5 / 78.2 / 83.1 / 57.5 | 74.2 / 78.7 | 58.6 / 5.4 | 44.8 s |
| *H. sapiens* chr22 | 50.8 Mb | **57.8 / 29.0 / 30.4 / 2.1** | 73.9 / 62.4 / 61.8 / 16.0 | — | 2.7 / 0.1 | 38.5 s |
| *M. musculus* chr19† | 61.4 Mb | **58.8 / 37.0 / 37.4 / 5.7** | 62.8 / 63.2 / 61.4 / 12.2 | — | 5.5 / 0.3 | 53.4 s |

*†AUGUSTUS has no separate mouse model and uses `--species=human`.* Whole-genome *A. thaliana* (119.7 Mb, all 5 nuclear chromosomes): **62.9 s**, **11.9 GB RAM** (32 threads), **ntF1 85.8 / exF1 71.5 / intF1 81.6 / geneF1 35.6**.

#### Adversarial Null Controls (0% Expected Coding)

| Null Control | SCANSION | AUGUSTUS (human) | AUGUSTUS (arabidopsis) | Prodigal |
|---|---:|---:|---:|---:|
| Random DNA (6.0 Mb, 30/50/65% GC) | **0 genes (0.0000% bp)** | 490 (3.65%) | 566 (33.32%) | 8,686 (37.68%) |
| Dinucleotide-shuffled genomes (11.0 Mb) | **0 genes (0.0000% bp)** | 285 (1.20%) | 1,006 (24.83%) | 9,466 (20.98%) |
| Real human + plant intergenic DNA (6.5 Mb) | **0 genes (0.0000% bp)** | 43 (0.46%) | 992 (26.96%) | 7,968 (31.80%) |
| Real intergenic DNA + 1 RNA junction line | **0 genes (0.0000% bp)** | — | — | — |

---

### Unified Evidence Modes & Strictly Sealed Blind Held-Out Evaluation

![Unified Evidence Modes & Blind Held-Out Evaluation](figures/fig2_unified_evidence_and_blind_holdout.png)

#### Strictly Sealed Blind Held-Out Genomes (Never Used During Development)

| Blind Genome | SCANSION *ab initio* (ex / int / gene F1) | SCANSION + Cross-Species Protein (nt / ex / int / gene F1) | `miniprot` alone (nt / ex / int / gene F1) | AUGUSTUS best related species (ex / gene F1) | AUGUSTUS species model (nt / ex / int / gene F1) |
|---|---:|---:|---:|---:|---:|
| *N. crassa* LG I‡ (+ *S. pombe* prot) | 9.8 / 15.1 / 2.6 | **83.1 / 42.8 / 51.4 / 25.2** | 39.1 / 11.8 / 28.7 / 0.8 | 71.8 / 58.2 (*A. nidulans*) | 96.6 / 77.3 / 81.8 / 65.6 |
| *O. sativa* chr12 (+ *A. thaliana* prot) | 27.9 / 36.9 / 3.1 | **67.8 / 50.1 / 62.1 / 15.0** | 70.5 / 35.9 / 62.4 / 3.7 | 49.3 / 22.4 (wheat) | 54.6 / 47.4 / 50.2 / 19.7 |
| *D. rerio* chr25 (+ *H. sapiens* prot) | 51.0 / 56.9 / 3.9 | **74.6 / 64.4 / 70.4 / 16.5** | 78.5 / 44.2 / 64.6 / 14.0 | 64.0 / 14.3 (chicken) | 70.8 / 68.4 / 69.3 / 17.5 |
| *H. sapiens* chr21 (+ *M. musculus* prot) | 0.3 / 0.0 / 0.2 | **62.0 / 55.0 / 61.0 / 16.8** | 54.3 / 36.5 / 51.5 / 6.2 | 51.8 / 7.1 (chicken) | 62.8 / 52.8 / 50.7 / 8.3 |

*‡*N. crassa* *ab initio* is sensitive to perturbation (exon F1 10–39 across single-base deletions; see Limitations below).*

- **Real Illumina RNA-seq (`SRR24726866`, 4,546 junctions on *S. pombe*):** lifts SCANSION to **ntF1 98.1 / exF1 88.7 / intF1 93.2 / geneF1 83.2** (**micro-exons 81.8%**); adding cross-species *S. cerevisiae* proteins reaches **98.2 / 89.2 / 93.4 / 84.0** (**micro-exons 82.6%**).
- **Spliced `lncRNA` resistance:** Feeding 963 real multi-exon Ensembl GRCh38 chr22 `lncRNA`s at 50x depth causes only **5/963 (0.52%)** new false protein-coding calls.
- **Structural integrity:** **0 internal stop codons** and **0 hybrid U2/U12 (`GT-AC`/`AT-AG`) introns** across all 12 benchmarked eukaryotic and prokaryotic genomes.

---

## Honest Limitations & Constant Audit

1. **Ab initio accuracy is uneven and can fail outright.** On four held-out genomes, *ab initio* exon F1 was 51.0 (zebrafish chr25), 27.9 (rice chr12), 9.8 (*N. crassa*) and 0.3 (human chr21). On *N. crassa* the *ab initio* outcome is unstable: removing a single base moved exon F1 between 10 and 39. On sparse mammalian chromosomes like human chr21, *ab initio* output alone is unusable. Check `intron_median_bp`, gene count, and decoy count in `--diag-json` before trusting an *ab initio* run, and prefer protein or RNA evidence (held-out +protein exon F1: 43–64).
2. **AUGUSTUS with a species model, or with a closely related species model, is more accurate than SCANSION *ab initio* on every held-out genome tested.** SCANSION's primary niche is clades with no related pretrained model, or fast unified annotation with RNA-seq and/or cross-species protein evidence.
3. **Prokaryotes:** Correct intronless regime on 23 of 23 prokaryotic and archaeal genomes tested (32%–72% GC, including *Streptomyces*, *Halobacterium*, *Mycobacterium*, *Bacteroides*, and *Synechocystis*), but exact-gene F1 is 1–22 points below Prodigal on 21 of 22 standard-code genomes. Standard genetic code (table 1) only: *Mycoplasma genitalium* (code 4) gives gene F1 15.8.
4. **Evidence does not override the genome-wide splicing decision.** RNA or spliced-protein evidence adds to the score of the spliced model inside the two-fold out-of-fold test but cannot switch splicing on by itself: stray junctions on a prokaryote are ignored (23 of 23 prokaryotes unchanged with up to 500 stray junctions), and a eukaryotic input below roughly 0.3 Mb is decoded without introns even when real junctions are supplied.
5. **Minimum input size.** Nothing is reported unless roughly 20 genes score above shuffled decoys: prokaryotic input under ~30–100 kb returns 0 genes. Eukaryotic input under ~0.2–0.5 Mb is decoded without introns; gene-level accuracy continues improving up to ~4 Mb.
6. **The score cutoff is a shuffled-decoy cutoff, not a calibrated false-discovery rate.** Share of predicted genes overlapping no annotated CDS on their strand: *E. coli* 2.8%, *S. cerevisiae* 1.7%, *S. pombe* 3.0%, *C. elegans* 13.9%, *Drosophila* 19.9%, *Arabidopsis* 22.6%, mouse chr19 29.5%, human chr22 30.9%; held-out rice chr12 60.6%, zebrafish chr25 53.1%, human chr21 80.6%.
7. **Evidence is trusted.** Random DNA gives 0 genes *ab initio* and with up to 500 junction lines or 20 protein hits, whereas 300 fabricated high-identity protein hits on random DNA can seed false genes, and a single protein hit spanning an entire contig suppresses predictions on it.
8. **Scope of the model:** One coding transcript per locus; coding sequence only (no UTRs or alternative isoforms); no introns inside start or stop codons; non-canonical introns other than `GC–AG` and `AT–AC` are not predicted; U12 (`AT–AC`) phase-2 introns after an exon ending in `TA` or `TG` cannot be predicted by construction; any non-ACGT base breaks an exon.
9. **Size and memory:** Tested end to end up to 210 Mb; the exact 15-mer repeat counter is collision-free up to ~4 Gb of unique sequence and saturates above ~5 Gb; contigs above 4.29 Gb are unsupported (`uint32_t` coordinates). Peak memory on 119.7 Mb *A. thaliana* was 11.9 GB at 32 threads (3.39 GB at 8 threads on 50.8 Mb human chr22). Runtime caps: 64 Mb exon-seed scan, 8 Mb regime probe, 16 x 256 kb M-step decoys, 65 Mb Stage-3 decoy cap, 4 Mb + 300 kb decode tiles, 256 kb IIR tiles.
10. **Reproducibility:** Byte-identical across CPU thread counts (1 vs 16 threads); minor differences (<= 0.3% of genes) across compiler optimization flags; 95.0% reverse-complement Jaccard agreement; adding large amounts of unrelated padding sequence changes self-trained gene models.
11. **Pure CPU core:** `scansion.cuda_accel` provides an optional, separately tested PyTorch CUDA tiled-IIR routine (CPU/GPU parity `< 1e-5`), but the main `scansion` CLI/API pipeline runs strictly on CPU.
12. **"Zero tuning knobs", not "parameter-free":** The statistical core includes fixed biophysical parameters (Turner 2004 stacking energies, U1/U2/U11/16S rRNA motifs, dyadic scales $3^s$, KT prior 30.5) as well as fixed empirical constants chosen during development on the 8 public genomes (`--fdr`, `-t`, and `--no-partial` are the only user controls).
13. **Junction TSV format:** 5-column tab-separated `contig, 1-based intron start, 1-based intron end, +/-, count` (STAR numeric strand codes are not read).

---

## Citation & License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See `LICENSE` and `CITATION.cff`.
