# SCANSION

[![Paper](https://img.shields.io/badge/Paper-SCANSION.pdf-b31b1b.svg)](https://github.com/openevidence/scansion/blob/main/paper/SCANSION.pdf)

https://github.com/user-attachments/assets/a731adfb-f17b-4656-88f0-ac0be8573704

**Zero-retrain eukaryotic and prokaryotic gene prediction with zero tuning knobs.**

SCANSION (v1.3.0) annotates protein-coding genes directly from raw genomic FASTA (`.fa`, `.fna`, or `.fa.gz`). A single C++20/OpenMP core self-calibrates on the input genome with no species presets, no pretrained clade HMMs, and no manual retraining. Optional RNA-seq evidence and cross-species protein alignments enter the same unified model.

![SCANSION v1.3.0 Benchmark Overview](figures/fig_v130_benchmarks.png)

### What's New in v1.3.0

- **Matched 5th-order null and 3-state non-coding HMM:** Replaces the 256-bp GC tilt and unnormalized CpG tilt with a strand-symmetric 5th-order interpolated Markov null (blended with the 1st-order null by squared non-coding fraction) plus a bidirectional 3-state HMM covering bulk background, high-GC isochores, and CpG islands.
- **2-component 5th-order dicodon coding mixture:** Fits a gene-level 2-component EM mixture over sense-codon histograms during EM to capture atypical coding usage (plasmids, horizontal transfers, bimodal GC exons) as a full 5th-order dicodon component, applied as a per-codon blend at scoring time.
- **Exact stop-bounded semi-Markov exon DP:** Replaces the scalar frame score with dominance-pruned active exon-start lists compared on a common codon index in both spliced and intronless (overlapping-operon) modes, and removes the unnormalized 8-constant micro-exon bonus.
- **Boundary calibration and start-site contrast:** Adds weighted clamp-consistent Kraft bisection, a factored conditional Plackett–Luce start-choice model over competing in-ORF starts, a widened start WAM (−36 to +6 bp, including GTG/TTG in intronless mode), and an empirical-Bayes signed operon-spacing law (−60 to +30 bp).
- **Splice and IIR refinements:** Replaces the collinear IIR channel with full-rank GC-skew and YY-dinucleotide channels, adds the upstream AG-exclusion zone (AGEZ) and cross-fitted donor −1:+5 pairing, fixes first-codon self-dicodon lookup, and computes isochore-specific acceptor normalization and intronic GT-density initiation.
- **Size-independent proportional sampling:** Replaces the 50 kb minimum slice filter with systematic index sampling across all blocks (at least 2 kb) so fragmented nanochromosomes enter splicing probes without starving full-size blocks in mixed-size assemblies.
- **Standard GTF exon rows:** `write_gtf()` now emits matching `exon` records alongside every `CDS` record so downstream RNA-seq quantifiers and transcript assemblers parse SCANSION GTF files directly.

<details>
<summary>Previous release notes (v1.2.0)</summary>

- **3.0 B/bp persistent memory footprint:** Eliminated 8 redundant whole-genome arrays via on-demand tile slicing, interval-rasterized evidence, and strand-paired stratified EM above 150 Mb.
- **Scale-safe deterministic repeat counter:** Order-independent 3-hash saturating 8-bit canonical k-mer counter (k = 15 to 20) with exact 3-row min-Poisson collision expectation and run-closing footprints.
- **Automatic genetic code detection:** Unified stratified 4 Mb ACGT out-of-fold test across Tables 1/11, 4, and 6, plus native STAR `SJ.out.tab` and `.fa.gz` support.

</details>

---

## Architecture

SCANSION runs one unified six-step pipeline across bacteria, archaea, fungi, invertebrates, plants, and vertebrates:

1. **Repeat masking and GC binning:** An order-independent 3-hash saturating 8-bit canonical k-mer counter (k = 15 to 20, 384 MB transient) flags dispersed repeats via GC-stratified Poisson thresholds and run-closing, paired with O(1)-RAM 2048-bp sliding-window GC binning (3.0 B/bp persistent memory).
2. **Stop-conditioned coding model:** A 3-periodic 2-component 5th-order dicodon coding mixture (Tables 1/11, 4, and 6) is scored against the matched 5th-order interpolated null and gauge-subtracted by the strand-averaged bidirectional 3-state non-coding HMM.
3. **Biophysical boundary potentials:** Universal Turner (2004) RNA duplex stacking affinities (U1, U11, U2 branchpoint, 16S anti-Shine-Dalgarno), WAMs (donor −1:+5 pairing, acceptor AGEZ, −36 to +6 bp start context), and 8-scale bidirectional IIR gradients (3 to 6561 bp) are calibrated via 2-fold cross-fitted IRLS logistic regression and a factored Plackett–Luce start-choice model.
4. **Exact sparse event-space DP:** Separate U2 (GT/GC–AG) and U12 (AT–AC) banks, 6 split-codon phase states (including phase-2 TA|GT recovery), exact stop-bounded semi-Markov active exon-start lists, curvature-dual monotone hulls for the Erlang-2 + Geometric + polymer-loop intron mixture, signed operon spacing, and a competing spliced lncRNA track.
5. **Out-of-fold regime selection:** Stratified 4 Mb ACGT out-of-fold genetic-code comparison (Tables 1, 4, and 6) followed by 2-fold spatially held-out splicing comparison with Miller–Madow KL bias correction and shuffled-control subtraction.
6. **Shuffled-decoy score calibration:** Length-matched Altschul–Erickson dinucleotide-shuffled decoys sampled evenly across all contigs calibrate the final score threshold against `--fdr`.

---

## Installation & Quick Start

```bash
pip install scansion
```

Requires a C++20 compiler (`g++` or `clang++`; OpenMP optional for multi-threading) when building from source.

### CLI

```bash
# Ab initio (zero species flags, automatic genetic-code and splicing detection)
scansion predict genome.fa.gz -o predictions.gff3 --gtf predictions.gtf --faa proteins.faa -t 16

# With RNA-seq (GTF/GFF3, 5-column junction TSV, or STAR SJ.out.tab) and/or proteins
scansion predict genome.fa -o predictions.gff3 --rna SJ.out.tab --proteins hits.tsv -t 16

# Explicit genetic code override if desired (--gcode auto|1|4|6|11)
scansion predict mycoplasma.fa -o predictions.gff3 --gcode auto --faa proteins.faa -t 8
```

### Python API

```python
import scansion

res = scansion.annotate(
    "genome.fa.gz",
    output_gff3="predictions.gff3",
    rna="SJ.out.tab",
    proteins="proteins.gff3",
    genetic_code="auto",
    threads=16,
)
print(len(res.genes), res.diagnostics.genetic_code, res.diagnostics.splicing_enabled)
```

---

## Production-Scale Proof

Live measurements via `wait4` peak resident set size (`ru_maxrss`). Full 3.1 Gb human GRCh38 runs in 14.20 GB peak RSS (8.2 min, 16 threads).

| Assembly | Size | Threads | Mode | v1.2.0 Peak RSS | v1.3.0 Peak RSS | v1.3.0 Wall | Genes Called |
|---|---:|---:|---|---:|---:|---:|---:|
| *H. sapiens* chr22 | 50.8 Mb | 8 | *ab initio* | 2.56 GB | 3.77 GB | 67.4 s | 672 |
| *H. sapiens* chr22 | 50.8 Mb | 16 | *ab initio* | 5.39 GB | 5.23 GB | 51.5 s | 672 |
| Whole *A. thaliana* | 119.7 Mb | 32 | *ab initio* | 11.58 GB | 10.51 GB | 69.6 s | 37,326 |
| **Full *H. sapiens* GRCh38** | **3.10 Gb** | **16** | ***ab initio*** | **14.68 GB** | **14.20 GB** | **8.2 min** | **14,822** |

From the 3.1 Gb GRCh38 run, extracted nt, exon, and intron F1 rise on all three evaluated chromosomes, while gene F1 rises on chr22 and chr20 and dips on chr21. Chr22 moves from 58.7 / 38.2 / 38.1 / 3.7 to 63.8 / 46.3 / 46.7 / 5.9, chr20 from 51.2 / 30.1 / 30.4 / 2.5 to 59.3 / 39.5 / 39.5 / 4.7, and chr21 from 34.5 / 21.5 / 18.9 / 1.9 to 42.0 / 26.8 / 24.2 / 1.6.

---

## Benchmarks (v1.3.0 vs v1.2.0, Verified Programmatically)

### 1. Public Multi-Kingdom Development Panel (*Ab Initio*, 16 Threads)

| Genome | v1.2.0 (nt / ex / int / gene F1) | v1.3.0 (nt / ex / int / gene F1) | AUGUSTUS species model | Prodigal (nt / gene) | Wall / Peak RSS |
|---|---:|---:|---:|---:|---:|
| *E. coli* K-12 (4.6 Mb) | 96.5 / 85.2 / 0.0 / 85.2 | **97.0 / 87.8 / 0.0 / 87.8** | — | 98.3 / 90.3 | 6.9 s / 0.82 GB |
| *S. cerevisiae* (12.2 Mb) | 95.3 / 73.3 / 32.7 / 76.2 | **95.7 / 77.3 / 33.2 / 80.6** | 98.5 / 84.0 / 46.7 / 85.8 | 96.7 / 72.3 | 11.1 s / 1.25 GB |
| *S. pombe* (12.6 Mb) | 97.6 / 80.9 / 83.5 / 75.2 | **97.7 / 82.4 / 83.8 / 77.8** | 98.6 / 87.8 / 91.0 / 82.4 | 92.2 / 32.0 | 20.5 s / 2.33 GB |
| *C. elegans* I+III (28.9 Mb) | 92.3 / 79.0 / 85.0 / 45.2 | **93.4 / 82.0 / 86.8 / 50.6** | 93.5 / 82.9 / 86.8 / 52.3 | 53.8 / 0.3 | 27.6 s / 4.41 GB |
| *D. melanogaster* 2L (24.9 Mb) | 88.3 / 65.8 / 73.0 / 39.3 | **89.9 / 72.9 / 78.5 / 50.9** | 91.9 / 73.6 / 77.2 / 53.6 | 49.5 / 2.9 | 29.8 s / 4.37 GB |
| *A. thaliana* chr1+2 (49.0 Mb) | 86.5 / 71.5 / 81.8 / 36.3 | **90.0 / 75.6 / 83.0 / 49.9** | 88.5 / 78.2 / 83.1 / 57.5 | 58.6 / 5.4 | 53.0 s / 5.53 GB |
| *H. sapiens* chr22 (50.8 Mb) | 61.8 / 40.9 / 40.8 / 5.5 | **70.1 / 49.6 / 51.3 / 7.6** | 73.9 / 62.4 / 61.8 / 16.0 | 2.7 / 0.1 | 51.5 s / 5.23 GB |
| *M. musculus* chr19 (61.4 Mb) | 59.7 / 42.1 / 42.1 / 10.5 | **63.4 / 48.1 / 47.7 / 13.3** | 62.8 / 63.2 / 61.4 / 12.2 (human) | 5.5 / 0.3 | 65.2 s / 5.69 GB |
| Whole *A. thaliana* (119.7 Mb, 32t) | 85.7 / 70.0 / 80.7 / 35.3 | **89.8 / 76.3 / 83.7 / 51.2** | — | — | 69.6 s / 10.51 GB |

### 2. Evaluation Genomes Outside the Development Set (*Ab Initio*, 16 Threads)

The first four genomes were originally held out in v1.0.0; the bottom three were untouched until v1.1.0 freeze (human chr20 and mouse chr18 are additional chromosomes of development species; *A. fumigatus* is a separate species).

| Genome | v1.2.0 *ab initio* (nt / ex / int / gene) | v1.3.0 *ab initio* (nt / ex / int / gene) | AUGUSTUS best related (ex / gene) | AUGUSTUS species model (nt / ex / int / gene) |
|---|---:|---:|---:|---:|
| *N. crassa* LG I | 84.3 / 43.2 / 50.4 / 27.5 | **92.7 / 61.0 / 65.8 / 45.6** | 71.8 / 58.2 | 96.6 / 77.3 / 81.8 / 65.6 |
| *O. sativa* chr12 | 59.8 / 32.8 / 41.2 / 4.3 | **63.4 / 44.4 / 53.6 / 8.5** | 49.3 / 22.4 | 54.6 / 47.4 / 50.2 / 19.7 |
| *D. rerio* chr25 | 68.0 / 55.5 / 62.1 / 5.4 | **72.0 / 67.5 / 71.1 / 13.3** | 64.0 / 14.3 | 70.8 / 68.4 / 69.3 / 17.5 |
| *H. sapiens* chr21 | 37.8 / 17.1 / 15.6 / 1.9 | **44.4 / 24.2 / 23.1 / 2.3** | 51.8 / 7.1 | 62.8 / 52.8 / 50.7 / 8.3 |
| *H. sapiens* chr20 | 56.9 / 36.4 / 36.2 / 3.7 | **65.4 / 44.9 / 44.3 / 8.2** | 59.0 / 12.2 | 74.5 / 62.4 / 59.9 / 17.1 |
| *M. musculus* chr18 | 52.3 / 25.1 / 23.3 / 2.9 | **65.6 / 44.7 / 42.5 / 4.7** | 45.8 / 4.1 | 46.6 / 50.4 / 49.2 / 5.1 (human) |
| *A. fumigatus* | 89.9 / 60.2 / 70.2 / 37.1 | **94.6 / 67.0 / 73.3 / 48.4** | 70.3 / 50.8 | 95.8 / 72.4 / 78.2 / 53.6 |

### 3. Prokaryote GC Panel (32%–72% GC), Ciliates & Extreme-AT Genomes

| Genome | Auto Code | Splicing | v1.2.0 (nt / ex / int / gene F1) | v1.3.0 (nt / ex / int / gene F1) | Prodigal (nt / gene) |
|---|---:|---:|---:|---:|---:|
| *M. genitalium* (32% GC, Table 4) | 4 | OFF | 98.2 / 85.1 / 0.0 / 85.1 | **98.6 / 91.2 / 0.0 / 91.2** | 87.6 / 17.8 (default; 90.0 gene F1 with `-g 4`) |
| *B. thetaiotaomicron* (43% GC, no SD) | 1 | OFF | 97.4 / 82.5 / 0.0 / 82.5 | 96.9 / **85.2** / 0.0 / **85.2** | 98.3 / 86.0 |
| *Synechocystis* PCC6803 (47% GC) | 1 | OFF | 94.8 / 72.2 / 0.0 / 72.2 | **96.9 / 81.0 / 0.0 / 81.0** | 98.7 / 83.9 |
| *E. coli* K-12 (51% GC) | 1 | OFF | 96.5 / 85.2 / 0.0 / 85.2 | **97.0 / 87.8 / 0.0 / 87.8** | 98.3 / 90.3 |
| *M. tuberculosis* (66% GC) | 1 | OFF | 95.2 / 63.6 / 0.0 / 63.6 | **95.8 / 70.3 / 0.0 / 70.3** | 97.5 / 73.3 |
| *H. salinarum* (66% GC, archaeon) | 1 | OFF | 94.5 / 82.2 / 0.0 / 82.2 | **94.6 / 86.1 / 0.0 / 86.1** | 98.4 / 89.0 |
| *S. coelicolor* (72% GC) | 1 | OFF | 97.1 / 76.9 / 0.0 / 76.9 | **97.8 / 82.2 / 0.0 / 82.2** | 98.5 / 84.6 |
| *P. falciparum* 3D7 (19% GC, Table 1) | 1 | ON | 88.6 / 45.6 / 51.8 / 29.5 | 86.6 / 42.1 / 48.3 / 25.9 | — |
| *D. discoideum* (22% GC, Table 1) | 1 | ON | 82.2 / 33.4 / 43.2 / 18.6 | 80.3 / 32.8 / 43.7 / 18.2 | — |
| *O. trifallax* (67 Mb, Table 6) | 6 | ON | 86.0 / 9.1 / 0.0 / 15.8 (OFF) | **91.5 / 49.5 / 60.2 / 32.9** | — |
| *S. lemnae* (50 Mb, Table 6) | 6 | OFF | 87.5 / 12.8 / 0.0 / 21.1 (OFF) | 88.9 / 13.0 / 0.0 / 21.1 | — |
| *P. persalinus* (55 Mb, Table 6) | 6 | ON | 76.9 / 59.6 / 63.6 / 20.5 | 78.9 / 57.6 / 62.5 / 22.1 | — |

### 4. Bacterial + Plasmid Recall (50% Overlap / Exact CDS Recall)

| Assembly | v1.2.0 Chromosome (ov / ex) | v1.3.0 Chromosome (ov / ex) | v1.2.0 Plasmid (ov / ex) | v1.3.0 Plasmid (ov / ex) |
|---|---:|---:|---:|---:|
| *K. pneumoniae* HS11286 | 89.3% / 77.3% | **91.2% / 80.1%** | 50.8% / 38.4% | **61.6% / 52.3%** |
| *K. pneumoniae* MGH 78578 | 92.0% / 81.7% | **93.7% / 86.1%** | 59.1% / 44.2% | **70.3% / 57.9%** |
| *E. coli* O157:H7 | 86.8% / 77.9% | **89.8% / 83.7%** | 62.5% / 39.8% | **72.7% / 53.4%** |
| *S. enterica* LT2 | 92.6% / 78.9% | **94.7% / 83.4%** | 85.3% / 67.6% | **88.2% / 74.5%** |

### 5. Unified Evidence Modes (RNA-seq & Cross-Species Protein)

- **Real Illumina RNA-seq (SRR24726866, 4,546 junctions on *S. pombe*):** 98.2 / 90.2 / 93.4 / 86.0 (vs 98.1 / 88.8 / 93.3 / 83.4 in v1.2.0).
- ***H. sapiens* chr22 (+ mouse proteins):** 80.1 / 71.8 / 75.1 / 31.7 (vs 81.1 / 71.9 / 76.0 / 31.2 in v1.2.0).
- ***M. musculus* chr19 (+ human proteins):** 87.0 / 81.4 / 85.4 / 38.8 (vs 87.7 / 80.9 / 85.6 / 37.7 in v1.2.0).
- ***A. thaliana* chr1+2 (+ rice proteins):** 91.0 / 80.5 / 87.1 / 59.5 (vs 89.7 / 77.2 / 86.1 / 50.1 in v1.2.0).
- **Human chr22 spliced lncRNA resistance:** Feeding 963 clean multi-exon Ensembl lncRNAs at 50x depth yields 26/963 (2.70%) new false protein-coding upgrades (up from 5/963 in v1.2.0).

### 6. Adversarial Nulls & Measured Invariants

- **Standard null suite:** 0/4 on the 4 benchmark nulls (6 Mb random, 11 Mb dinucleotide-shuffled, 6.5 Mb real intergenic, real intergenic plus 1 stray junction) and 0/20 on 20 fresh 2–32 Mb random and 11 Mb leading-gap files (0/24 total).
- **Extended random-DNA stress sweep (129 files, 2–48 Mb, GC 0.35–0.68):** 0/43 below 24 Mb; 3/86 at 24–48 Mb return 20–29 intronless genes (compared with 5/85 in v1.2.0).
- **Structural integrity:** 0 internal stop codons and 0 hybrid U2/U12 (GT-AC or AT-AG) introns across all 26 genome assemblies and 4 evidence-guided runs.
- **Thread determinism:** Byte-identical output across 1, 16, and 32 threads on *S. pombe* chr III.
- **Contig-order exact-gene Jaccard (vs v1.2.0):** *S. pombe* 98.84% (up from 97.42%), *C. elegans* 92.29% (up from 79.13%), *A. fumigatus* 93.63% (up from 91.93%), *S. cerevisiae* 96.72% (down from 99.28%).
- **Reverse-complement exact-gene Jaccard (vs v1.2.0):** *A. fumigatus* 83.64% (up from 82.40%), *S. pombe* chr III 94.03% (down from 99.89%).

---

## Honest Limitations

1. **Extreme-AT, ciliate, and chr21 dips:** Ultra-AT *P. falciparum* (45.6 to 42.1 exon F1), *D. discoideum* (33.4 to 32.8), and *P. persalinus* (59.6 to 57.6) dipped slightly. In the whole-GRCh38 run, extracted chr21 gene F1 dipped from 1.9 to 1.6. *S. lemnae* decodes intronless under the unbiased systematic block sampler (12.8 to 13.0 exon F1).
2. **lncRNA upgrades, runtime, and RAM:** Human chr22 spliced lncRNA false upgrades rose from 5/963 to 26/963 (2.70%). GRCh38 wall time rose from 7.7 to 8.2 min, while peak RSS is 14.20 GB (about 14 GB, within ~0.3 GB run-to-run variance of 14.68 GB). Eight-thread chr22 peak RSS rose from 2.56 to 3.77 GB.
3. **Order and strand sensitivity:** Because of deterministic block sampling and tile-boundary tie-breaking, exact-gene Jaccard is 92.3%–98.8% under contig reordering and 83.6%–94.0% under reverse-complementation (*S. pombe* chr III dropped from 99.89% to 94.03%).
4. **Prokaryotes vs specialist Prodigal:** SCANSION trails specialist Prodigal on standard-code bacteria by 0.8–3.0 gene F1 (on genetic-code-4 *M. genitalium*, SCANSION reaches 91.2 vs default Prodigal 17.8 and `-g 4` Prodigal 90.0). *B. thetaiotaomicron* nucleotide F1 dipped slightly (97.4 to 96.9) while gene F1 rose (82.5 to 85.2).
5. **Deferred intron-bank changes:** In paired 8-thread ablation runs on an intermediate pre-mixture build, a 16-term sum-of-exponentials (SOE) intron-tail replacement ran 1.7–2.0x slower and trailed the exact 3-component monotone hulls on 3 of 4 paired eukaryotes (*H. sapiens* chr22, *N. crassa*, *D. melanogaster*). Full Forward–Backward and MEA decoding remain deferred.
6. **Rare calls on large random DNA:** While the 24-file null suite returns 0 calls, an extended 129-file i.i.d. random sweep (2–48 Mb) returned 20–29 intronless genes on 3/86 files of 24 Mb or more (0/43 below 24 Mb; pre-existing, vs 5/85 in v1.2.0), likely from in-sample seed scoring before EM; out-of-fold seed scoring is planned next.
7. **Zero tuning knobs (not strictly zero constants):** Fixed numerical and regularization constants remain inside the C++ core (listed below). Very short contigs (< 30–100 kb) with fewer than ~20 confident genes return 0 genes; one genetic code and splicing decision is applied per run, emitting one CDS isoform per locus.

<details>
<summary>Fixed internal constants (v1.3.0)</summary>

- Minimum intron length: 25 bp; intron-open probability cap: 0.08; recent-stop operon gate: −6.0 nats.
- 5th-order null Dirichlet shrinkage: 64 / 256 / 1024 / 4096; blend weight: squared non-coding fraction; initial seed-coverage factor: 0.65.
- 3-state non-coding HMM dwell: 256 bp; non-coding KL gate: 0.015 nats/bp; atypical coding KL gate: 0.02 nats/codon; EM seed quantiles/caps.
- Calibrator clamps: 10.0 (splice) and 9.5 (start); Plackett–Luce ridge: 40, clamp: ±3.5; IRLS ridge penalties; 150 Mb stratified-EM trigger.

</details>

---

## Citation & License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See `CITATION.cff` and `LICENSE`.
