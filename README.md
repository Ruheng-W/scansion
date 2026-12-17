# SCANSION

[![Paper](https://img.shields.io/badge/Paper-SCANSION.pdf-b31b1b.svg)](https://github.com/openevidence/scansion/blob/main/paper/SCANSION.pdf)


https://github.com/user-attachments/assets/f36435a8-17f2-445b-a9f9-dca5d7b4a711

**Zero-retrain eukaryotic and prokaryotic gene prediction with zero tuning knobs.**

SCANSION annotates protein-coding genes directly from raw genomic FASTA with a single C++20/OpenMP statistical core that self-calibrates on the input genome itself—requiring no species presets, no pretrained clade HMMs, and no manual retraining. Optional RNA-seq splice junctions/transcripts (GTF/GFF3/TSV) and cross-species protein alignments (BLAST6 TSV or spliced GFF3) enter the same unified inference model.

### What's New in v1.1.0
- **Canonical U2 snRNA branchpoint probe:** Fixed `U2_BP_3TO5` to exact canonical U2 snRNA `3'-AUGAUG-5'` (complementary to `TACTAAC`/`CTAAC`/`YURAY` flanking the bulged branch-point adenosine) and removed an unreachable U1 `+3` branch.
- **Unified exon-definition & heavy-tailed vertebrate intron physics:** Replaced the two-Erlang intron model with a unified Erlang-2 + exact O(1) Geometric (r=1) + 3D polymer-loop (alpha in [1.05, 1.55]) mixture and replaced the discontinuous `< 30 bp` exon step with a smooth non-positive Log-Normal internal-exon length potential fitted in EM.
- **Matched-isochore splice negative sampling & both-strand M-step calibration:** Splice-site WAMs and IRLS-logistic boundary models sample local intronic/gene-window decoys at matched local GC, eliminating vertebrate GC-isochore confounding (lifting *H. sapiens* chr21 *ab initio* exon F1 **0.3 → 17.8**, chr22 **29.0 → 43.1**, mouse chr19 **37.0 → 43.4**, and stabilizing *N. crassa* to **42.6–46.3** across 8 prefix trims of 0–100 bp vs 9.8–39.2 in v1.0.0; minor 0.7–1.4 pt trade-offs occurred on *S. cerevisiae* and *S. pombe* *ab initio* exon F1).
- **Stronger Mode C (`+ cross-species protein`) vertebrate chaining:** Calibrated protein-intron Bayes factors and 400 kb tile overlaps lift Mode C on *M. musculus* chr19 (`>20 kb` recall **53.3% → 61.1%**, exon/gene F1 **80.9 / 37.4**), *D. rerio* chr25 (`>20 kb` recall **29.0% → 51.6%**, exon/gene F1 **68.3 / 20.8**), and *H. sapiens* chr21 (exon/gene F1 **55.0/16.8 → 67.0 / 25.4**).
- **Robustness & red-team fixes:** Isolated 1–3 bp IUPAC ambiguity codes (`R/Y/S/W/K/M/B/D/H/V`) now marginalize cleanly to `0.0` LLR rather than breaking ORFs (only `>= 4` contiguous non-ACGT scaffold gaps break exons); exact Bayesian start-codon log-odds reduce high-GC `GTG` over-calling (lifting high-GC prokaryote exon/gene F1 by +1.4 to +2.3 points); a stratified 12 Mb dinucleotide-shuffled OOF control spread across non-gap ACGT blocks suppresses Stage-0 selection-bias false positives (`0/4` benchmark nulls and `0/20` fresh 2–32 Mb random and 11 Mb-gap stress files in `numbers_v110.json`).

---

## Architecture

![SCANSION Unified Architecture & Invariants](figures/fig3_architecture_and_invariants.png)

SCANSION runs the same six-step pipeline across bacteria, archaea, fungi, invertebrates, plants, and vertebrates:

1. **Dispersed-repeat & local-composition modeling:** A direct-indexed 4-bit canonical 15-mer counter (512 MB, freed after mask construction) flags dispersed repeats *de novo* without external repeat libraries, paired with a short-period tandem-repeat predictor and continuous 256-bp local-GC and CpG O/E background tilting.
2. **Stop-conditioned coding model:** 3-periodic Context-Tree-Weighted (CTW) sense-codon/dicodon log-likelihoods factored against stop-free background survival, stored as O(L) prefix sums with zero cross-boundary smearing.
3. **Biophysical + multi-scale boundary potentials:** Universal Turner (2004) RNA duplex stacking affinities (U1, U11, canonical U2 `3'-AUGAUG-5'` branchpoint, 16S anti-Shine-Dalgarno RBS), position-specific Weight Array Models (WAM), and 10 kb dyadic bidirectional IIR boundary step-gradients (streamed in 256 kb tiles) calibrated via 2-fold spatially cross-fitted IRLS-logistic regression with matched-isochore local negatives and Kraft partition normalization.
4. **Sparse event-space decoding:** Dynamic programming over sparse start, stop, donor, and acceptor events with separate major (U2: `GT`/`GC`–`AG`) and minor (U12: `AT`–`AC`) spliceosome banks, 6 split-codon phase states (including phase-2 `TA|GT` recovery), exact O(K|V|) curvature-dual monotone hulls for intron lengths (Erlang-2 concave deque + Geometric r=1 running max + polymer-loop convex stack), smooth non-positive Log-Normal internal-exon length scoring (evaluated greedily at donors using the active path's last acceptor), prokaryotic same-strand operon overlaps, and a competing spliced non-coding (`lncRNA`) track.
5. **Out-of-fold regime selection & shuffled-decoy score calibration:** A two-fold spatially held-out description-length test with Miller–Madow finite-sample KL correction decides whether the genome splices; shuffled-control OOF coding calibration and local dinucleotide-shuffled decoys calibrate the final gene score cutoff.
6. **Standard outputs:** Emits valid GFF3, GTF, and translated protein FASTA (`.faa`) with exact reading frames and zero internal stop codons.

---

## Installation

Requires Python >= 3.10 and a C++20 compiler (`g++` or `clang++`; OpenMP optional for multi-threading). Pure CPU—no GPU required.

```bash
pip install scansion
# or from source:
git clone https://github.com/openevidence/scansion.git && cd scansion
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

## Benchmarks (v1.1.0)

All numbers below were generated with the packaged portable `scansion-core` binary (v1.1.0) and read programmatically from verified JSON provenance.

### Cross-Kingdom *Ab Initio*, Prokaryote GC Sweep, Null Calibration & Scaling

![Cross-Kingdom Ab Initio, Prokaryote GC Panel, Null Controls & Scaling](figures/fig1_cross_kingdom_and_nulls.png)

#### Public Multi-Kingdom Reference Panel (Development / Tuning Set — *Ab Initio*)

| Genome | Size | SCANSION v1.1.0 nt / ex / int / gene F1 | AUGUSTUS (species model) nt / ex / int / gene F1 | GlimmerHMM (species model) ex / int F1 | Prodigal nt / gene F1 | SCANSION Wall (16t) |
|---|---:|---:|---:|---:|---:|---:|
| *E. coli* K-12 | 4.6 Mb | **96.5 / 85.0 / — / 85.0** | — | — | 98.3 / 90.3 | 8.0 s |
| *S. cerevisiae* | 12.2 Mb | **95.2 / 70.8 / 29.2 / 74.1** | 98.5 / 84.0 / 46.7 / 85.8 | — | 96.7 / 72.3 | 17.1 s |
| *S. pombe* | 12.6 Mb | **97.5 / 81.0 / 83.7 / 75.5** | 98.6 / 87.8 / 91.0 / 82.4 | — | 92.2 / 32.0 | 17.2 s |
| *C. elegans* (I+III) | 28.9 Mb | **92.2 / 79.0 / 84.6 / 45.2** | 93.5 / 82.9 / 86.8 / 52.3 | 44.2 / 44.1 | 53.8 / 0.3 | 26.0 s |
| *D. melanogaster* (2L) | 24.9 Mb | **88.5 / 66.4 / 73.5 / 40.9** | 91.9 / 73.6 / 77.2 / 53.6 | — | 49.5 / 2.9 | 25.9 s |
| *A. thaliana* (chr1+2) | 49.0 Mb | **86.7 / 72.1 / 82.0 / 36.8** | 88.5 / 78.2 / 83.1 / 57.5 | 74.2 / 78.7 | 58.6 / 5.4 | 47.2 s |
| *H. sapiens* chr22 | 50.8 Mb | **63.1 / 43.1 / 43.0 / 5.7** | 73.9 / 62.4 / 61.8 / 16.0 | — | 2.7 / 0.1 | 39.6 s |
| *M. musculus* chr19† | 61.4 Mb | **60.2 / 43.4 / 43.5 / 9.8** | 62.8 / 63.2 / 61.4 / 12.2 | — | 5.5 / 0.3 | 55.6 s |

*†AUGUSTUS has no separate mouse model and uses `--species=human`.* Whole-genome *A. thaliana* (119.7 Mb, all 5 nuclear chromosomes): **66.3 s**, **12.2 GB RAM** (32 threads), **ntF1 85.6 / exF1 70.7 / intF1 81.0 / geneF1 35.4**.

#### Adversarial Null Controls (0% Expected Coding)

| Null Control | SCANSION v1.1.0 | AUGUSTUS (human) | AUGUSTUS (arabidopsis) | Prodigal |
|---|---:|---:|---:|---:|
| Random DNA (6.0 Mb, 30/50/65% GC) | **0 genes (0.0000% bp)** | 490 (3.65%) | 566 (33.32%) | 8,686 (37.68%) |
| Dinucleotide-shuffled genomes (11.0 Mb) | **0 genes (0.0000% bp)** | 285 (1.20%) | 1,006 (24.83%) | 9,466 (20.98%) |
| Real human + plant intergenic DNA (6.5 Mb) | **0 genes (0.0000% bp)** | 43 (0.46%) | 992 (26.96%) | 7,968 (31.80%) |
| Real intergenic DNA + 1 RNA junction line | **0 genes (0.0000% bp)** | — | — | — |
| 20 fresh 2–32 Mb random & 11 Mb-gap stress files (35–68% GC) | **0 / 20 files (0 genes)** | — | — | — |

---

### Unified Evidence Modes & Held-Out / Untouched Evaluation

![Unified Evidence Modes & Blind Held-Out Evaluation](figures/fig2_unified_evidence_and_blind_holdout.png)

#### v1.0 Held-Out Genomes (Sealed in v1.0.0; Visible During v1.1.0 Development)

| Genome | SCANSION v1.1.0 *ab initio* (nt / ex / int / gene F1) | SCANSION v1.1.0 + Protein (nt / ex / int / gene F1) | `miniprot` alone (nt / ex / int / gene F1) | AUGUSTUS best related (ex / gene F1) | AUGUSTUS species model (nt / ex / int / gene F1) |
|---|---:|---:|---:|---:|---:|
| *N. crassa* LG I (+ *S. pombe*) | 85.1 / 45.4 / 52.3 / 29.1 | **86.6 / 50.7 / 58.7 / 33.3** | 39.1 / 11.8 / 28.7 / 0.8 | 71.8 / 58.2 (*A. nidulans*) | 96.6 / 77.3 / 81.8 / 65.6 |
| *O. sativa* chr12 (+ *A. thaliana*) | 59.4 / 33.0 / 41.2 / 3.9 | **67.9 / 50.6 / 62.6 / 15.8** | 70.5 / 35.9 / 62.4 / 3.7 | 49.3 / 22.4 (wheat) | 54.6 / 47.4 / 50.2 / 19.7 |
| *D. rerio* chr25 (+ *H. sapiens*) | 67.3 / 54.1 / 61.1 / 4.6 | **77.2 / 68.3 / 74.5 / 20.8** | 78.5 / 44.2 / 64.6 / 14.0 | 64.0 / 14.3 (chicken) | 70.8 / 68.4 / 69.3 / 17.5 |
| *H. sapiens* chr21 (+ *M. musculus*) | 38.2 / 17.8 / 16.1 / 1.4 | **72.6 / 67.0 / 72.2 / 25.4** | 54.3 / 36.5 / 51.5 / 6.2 | 51.8 / 7.1 (chicken) | 62.8 / 52.8 / 50.7 / 8.3 |

#### Additional v1.1.0 Evaluation Set (Evaluated at First v1.1.0 Freeze and Re-Evaluated After Post-Audit Fixes; *H. sapiens* chr20 & *M. musculus* chr18 Are New Chromosomes of Development Species; *A. fumigatus* Is a New Species)

| Untouched Genome | SCANSION v1.1.0 *ab initio* (nt / ex / int / gene F1) | SCANSION v1.1.0 + Protein (nt / ex / int / gene F1) | `miniprot` alone (nt / ex / int / gene F1) | AUGUSTUS related (nt / ex / int / gene F1) | AUGUSTUS species model (nt / ex / int / gene F1) |
|---|---:|---:|---:|---:|---:|
| *H. sapiens* chr20 (64.4 Mb, + *M. musculus*) | 57.1 / 36.5 / 36.1 / 4.0 | **84.4 / 76.7 / 81.3 / 37.3** | 69.4 / 47.4 / 62.3 / 13.1 | 61.9 / 59.0 / 59.5 / 12.2 (chicken) | 74.5 / 62.4 / 59.9 / 17.1 |
| *M. musculus* chr18 (90.7 Mb, + *H. sapiens*) | 50.5 / 21.5 / 19.7 / 2.5 | **85.1 / 76.7 / 82.3 / 26.8** | 67.8 / 40.0 / 58.7 / 8.4 | 34.1 / 45.8 / 50.6 / 4.1 (chicken) | 46.6 / 50.4 / 49.2 / 5.1 (`human`) |
| *A. fumigatus* (29.4 Mb, + *S. pombe*) | 89.7 / 60.3 / 70.2 / 37.5 | **90.7 / 63.3 / 73.0 / 40.3** | 37.1 / 14.9 / 30.6 / 0.9 | 95.6 / 70.3 / 77.0 / 50.8 (*A. nidulans*) | 95.8 / 72.4 / 78.2 / 53.6 |

- **Real Illumina RNA-seq (`SRR24726866`, 4546 junctions on *S. pombe*):** lifts SCANSION to **ntF1 98.0 / exF1 88.9 / intF1 93.3 / geneF1 83.5** (**micro-exons 80.3%**); combined RNA + *S. cerevisiae* proteins reaches **98.2 / 89.2 / 93.3 / 84.0** (**micro-exons 80.1%**).
- **Spliced `lncRNA` resistance:** Feeding 963 real multi-exon Ensembl GRCh38 chr22 `lncRNA`s at 50x depth causes **12/963 (1.25%)** new false protein-coding calls (up from 5/963, 0.52%, in v1.0.0).
- **Structural integrity:** **0 internal stop codons** and **0 hybrid U2/U12 (`GT-AC`/`AT-AG`) introns** across all 15 benchmarked eukaryotic and prokaryotic genomes.

---

## Honest Limitations & Constant Audit

1. **Ab initio accuracy on ultra-sparse mammalian chromosomes still trails species-trained predictors.** On held-out and untouched mammalian chromosomes, *ab initio* exon F1 improved sharply in v1.1.0 (human chr21 `0.3 → 17.8`, untouched human chr20 `36.5`, untouched sparse mouse chr18 `21.5`, *N. crassa* stabilized at `42.6–46.3` across 8 prefix trims), yet remains well below species-trained AUGUSTUS on mammals. Whenever cross-species proteins or RNA-seq are available, prefer Mode B/C (where SCANSION reaches **67.0–76.7 exon F1** and **25.4–37.3 gene F1** on held-out/untouched human and mouse chromosomes, outperforming both standalone `miniprot` and species-trained AUGUSTUS).
2. **AUGUSTUS with a species model, or a closely related species model, still leads SCANSION *ab initio* on every held-out eukaryotic genome tested.** SCANSION's primary niche is clades with no related pretrained model, or fast unified annotation with RNA-seq and/or cross-species protein evidence.
3. **Prokaryotes:** Correct intronless regime on all 7 benchmarked prokaryotic/archaeal genomes in v1.1.0 (32%–72% GC, verified intronless even with 500 stray junctions), but exact-gene F1 still trails Prodigal on standard-code bacteria. Standard genetic code (table 1) only: *Mycoplasma genitalium* (code 4) gives gene F1 16.0.
4. **Evidence does not override the genome-wide splicing decision.** RNA or spliced-protein evidence adds to the score of the spliced model inside the two-fold out-of-fold test but cannot switch splicing on by itself: stray junctions on a prokaryote are ignored, and a eukaryotic input below roughly 0.3 Mb is decoded without introns even when real junctions are supplied.
5. **Minimum input size.** Nothing is reported unless roughly 20 genes score above shuffled decoys: prokaryotic input under ~30–100 kb returns 0 genes, and eukaryotic input under ~0.2–0.5 Mb is decoded without introns (accuracy continues rising up to ~4 Mb).
6. **The score cutoff is a shuffled-decoy cutoff, not a calibrated false-discovery rate.** On sparse mammalian chromosomes, a substantial share of *ab initio* calls can overlap unannotated or non-coding regions; inspect `--diag-json` (`intron_median_bp`, `n_genes_final`, `n_genes_decoy`) before relying on *ab initio* calls alone.
7. **Null controls & evidence trust.** All 4 benchmark nulls and 20/20 fresh 2–32 Mb random and 11 Mb-gap stress files in `numbers_v110.json` gave 0 genes; because the Stage-0 null bias control takes the maximum of a heavy-tailed statistic over 3 shuffled replicates, a small fraction of higher-order Markov resamples of coding-dense genomes (~1% of large synthetic nulls; 1/113 large and 1/2,040 small audit null files, with 0/4 benchmark nulls and 0/20 fresh uniform/gap stress files) can still occasionally report genes. Dense fabricated protein hits on random DNA can also seed false genes, and a single protein hit spanning an entire contig suppresses predictions on it.
8. **Scope of the model:** One coding transcript per locus (which explains why multi-isoform `miniprot` retains higher recall on alternative `> 20 kb` introns even while SCANSION leads substantially on exon/intron/gene F1); coding sequence only (no UTRs or alternative isoforms); no introns inside start or stop codons; non-canonical introns other than `GC–AG` and `AT–AC` are not predicted; U12 (`AT–AC`) phase-2 introns after an exon ending in `TA` or `TG` cannot be predicted by construction; contiguous runs of `>= 4` non-ACGT bases (`NNNN...`) break exons while isolated 1–3 bp IUPAC ambiguities contribute `0.0` LLR.
9. **Size and memory:** Tested end to end up to 119.7 Mb in v1.1.0 (210 Mb in v1.0.0); the exact 4-bit canonical 15-mer repeat counter (512 MB) remains collision-free up to ~2.5–3.0 Gb of unique sequence before 4-bit counter saturation begins; contigs above 4.29 Gb are unsupported (`uint32_t` coordinates). Peak memory on 119.7 Mb *A. thaliana* was 12.2 GB at 32 threads (3.47 GB at 8 threads on 50.8 Mb human chr22). Runtime caps: 64 Mb exon-seed scan, 12 Mb OOF shuffled control, 8 Mb regime probe, 16 x 256 kb M-step decoys, 65 Mb Stage-3 decoy cap, 4 Mb + 400 kb decode tiles, 256 kb IIR tiles.
10. **Reproducibility & presentation sensitivity:** Byte-identical across CPU thread counts (1 vs 16 threads); minor differences (<= 0.3% of genes) across compiler optimization flags; measured reverse-complement exact gene-model Jaccard is **97.1%** (*S. pombe* chr III) and **81.3%** (*A. fumigatus*); measured contig-order reversal Jaccard across multi-contig genomes is **99.0%** (*S. pombe*), **96.1%** (*S. cerevisiae*), **80.1%** (*C. elegans*), and **82.9%** (*A. fumigatus*), with F1 varying by <= 0.5 points.
11. **Pure CPU core:** `scansion.cuda_accel` provides an optional, separately tested PyTorch CUDA tiled-IIR routine (CPU/GPU parity `< 1e-5`), while the main `scansion` CLI/API pipeline runs strictly on CPU.
12. **"Zero tuning knobs", not "parameter-free":** The statistical core includes fixed biophysical parameters (Turner 2004 stacking energies, U1/U2/U11/16S rRNA motifs, dyadic scales `3^s`, KT prior 30.5) as well as fixed empirical constants (including v1.1.0's internal-exon log-normal scale `-0.45` / floor `-3.2`, polymer `alpha` clamp `[1.05, 1.55]`, protein-intron junction Bayes factor `clamp(6 + 10*pid, 8, 16)`, non-ACGT gap run length `4`, and 3-replicate `1.5x` 12 Mb shuffled OOF bias control); `--fdr`, `-t`, and `--no-partial` are the only user controls.
13. **Junction TSV format:** 5-column tab-separated `contig, 1-based intron start, 1-based intron end, +/-, count` (STAR numeric strand codes are not read).

---

## Citation & License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See `LICENSE` and `CITATION.cff`.
