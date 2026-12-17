# SCANSION

[![Paper](https://img.shields.io/badge/Paper-SCANSION.pdf-b31b1b.svg)](https://github.com/openevidence/scansion/blob/main/paper/SCANSION.pdf)

https://github.com/user-attachments/assets/f36435a8-17f2-445b-a9f9-dca5d7b4a711

**Zero-retrain eukaryotic and prokaryotic gene prediction with zero tuning knobs.**

SCANSION (v1.2.0) finds protein-coding genes directly in a raw genome FASTA (`.fa`, `.fna`, `.fa.gz`). Its C++20/OpenMP core calibrates itself on the input genome, so there are no species presets, no pretrained clade models and no retraining.

Optional RNA-seq junctions (GTF/GFF3, 5-column TSV or STAR `SJ.out.tab`) and cross-species protein alignments (BLAST6 TSV or spliced GFF3) enter the same model as extra evidence.

- **Whole human genome in 14.68 GB:** 3.1 Gb GRCh38 runs in 14.68 GB peak RSS and 7.7 min on 16 threads.
- **One model for every kingdom:** bacteria, archaea, fungi, invertebrates, plants and vertebrates.
- **Strong with protein evidence:** 65–81% exon F1 on mammalian chromosomes, ahead of `miniprot` alone and species-trained AUGUSTUS.
- **No hallucinated genes:** 0 genes on random, shuffled and intergenic DNA, where AUGUSTUS and Prodigal call 0.46%–37.7% of bases coding.
- **Automatic genetic code:** detects Tables 1/11, 4 and 6 on its own.

![SCANSION across kingdoms and on gene-free DNA](figures/fig1_cross_kingdom_and_nulls.png)

*Plate rendered on v1.1.0; v1.2.0 numbers are in the tables below.*

## Install and quick start

```bash
pip install scansion
```

Building from source needs a C++20 compiler (`g++` or `clang++`; OpenMP optional for multi-threading).

```bash
# Ab initio (zero species flags, automatic genetic-code & splicing detection; supports .fa.gz!)
scansion predict genome.fa.gz -o predictions.gff3 --gtf predictions.gtf --faa proteins.faa -t 16

# With RNA-seq (GTF/GFF3, 5-column junction TSV, or STAR SJ.out.tab) and/or cross-species proteins
scansion predict genome.fa -o predictions.gff3 --rna SJ.out.tab --proteins hits.tsv -t 16

# Explicit genetic code override if desired (--gcode auto|1|4|6|11)
scansion predict mycoplasma.fa -o predictions.gff3 --gcode auto --faa proteins.faa -t 8
```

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

## What's new in v1.2.0

- **5×–10× less memory:** 3.0 B/bp persistent in all modes; a 6.2 Gb diploid human genome runs in 22.81 GB and 14.4 min.
- **Scale-safe repeat masking:** 0 falsely masked bases on unique DNA up to 14.6 Gb, and byte-identical output at any thread count.
- **Automatic genetic code** (`--gcode auto`): *M. genitalium* gene F1 rises from 16.0 to 85.1, with 4/4 fresh ciliates detected.
- **New inputs:** native STAR `SJ.out.tab` and `.fa.gz`.
- **Honest trade-off:** 6 of 14 eukaryote *ab initio* rows sit more than 0.5 exon F1 below v1.1.0 (largest: *H. sapiens* chr22, 43.1 to 40.9).

Full release notes, including every accuracy change: [CHANGELOG.md](CHANGELOG.md).

## Production scale

Peak memory measured live (`wait4` maximum RSS), all under 64 GB.

| Assembly | Size | Threads | Mode | v1.1.0 RAM | **v1.2.0 peak RSS** | **v1.2.0 wall** | Genes |
|---|---:|---:|---|---:|---:|---:|---:|
| *H. sapiens* chr22 | 50.8 Mb | 8 | *ab initio* | 3.47 GB (meas.) | **2.56 GB** | 64.0 s | 550 |
| *H. sapiens* chr22 | 50.8 Mb | 32 | *ab initio* | 8.20 GB (meas.) | **8.21 GB** | 36.7 s | 550 |
| Whole *A. thaliana* | 119.7 Mb | 32 | *ab initio* | 12.2 GB (meas.) | **11.58 GB** | 66.8 s | 39,028 |
| Full *H. sapiens* GRCh38 | 3.10 Gb | 16 | *ab initio* | ~77 GB (calc., OOM) | **14.68 GB** | **7.7 min** | 15,423 |
| Full *H. sapiens* GRCh38 | 3.10 Gb | 16 | + protein | ~152 GB (calc., OOM) | **14.64 GB** | **7.4 min** | — |
| Diploid *H. sapiens* (2× GRCh38) | 6.20 Gb | 16 | *ab initio* | ~148 GB (calc., OOM) | **22.81 GB** | **14.4 min** | 21,554 |

From the whole-genome GRCh38 run, per-chromosome F1 (nt / exon / intron / gene) is 58.7 / 38.2 / 38.1 / 3.7 on chr22, 34.5 / 21.5 / 18.9 / 1.9 on chr21 and 51.2 / 30.1 / 30.4 / 2.5 on chr20, with 0 internal stops and 0 hybrid introns.

At 3.0 B/bp plus ~0.33 GB per thread, a 14.6 Gb hexaploid wheat genome has a calculated footprint of ~49 GB (vs ~341–810 GB for v1.1.0).

## Benchmarks

All numbers are F1 in % from the packaged v1.2.0 binary, scored programmatically.

**Multi-kingdom development panel** (*ab initio*, 16 threads)

| Genome | SCANSION v1.2.0 (nt / ex / int / gene) | AUGUSTUS species model (nt / ex / int / gene) | Prodigal (nt / gene) | Wall / peak RSS |
|---|---:|---:|---:|---:|
| *E. coli* K-12 (4.6 Mb) | **96.5 / 85.2 / 0.0 / 85.2** | — | 98.3 / 90.3 | 8.4 s / 0.97 GB |
| *S. cerevisiae* (12.2 Mb) | **95.3 / 73.3 / 32.7 / 76.2** | 98.5 / 84.0 / 46.7 / 85.8 | 96.7 / 72.3 | 15.5 s / 1.25 GB |
| *S. pombe* (12.6 Mb) | **97.6 / 80.9 / 83.5 / 75.2** | 98.6 / 87.8 / 91.0 / 82.4 | 92.2 / 32.0 | 18.7 s / 2.37 GB |
| *C. elegans* I+III (28.9 Mb) | **92.3 / 79.0 / 85.0 / 45.2** | 93.5 / 82.9 / 86.8 / 52.3 | 53.8 / 0.3 | 26.5 s / 4.42 GB |
| *D. melanogaster* 2L (24.9 Mb) | **88.3 / 65.8 / 73.0 / 39.3** | 91.9 / 73.6 / 77.2 / 53.6 | 49.5 / 2.9 | 26.1 s / 4.57 GB |
| *A. thaliana* chr1+2 (49.0 Mb) | **86.5 / 71.5 / 81.8 / 36.3** | 88.5 / 78.2 / 83.1 / 57.5 | 58.6 / 5.4 | 47.6 s / 5.87 GB |
| *H. sapiens* chr22 (50.8 Mb) | **61.8 / 40.9 / 40.8 / 5.5** | 73.9 / 62.4 / 61.8 / 16.0 | 2.7 / 0.1 | 46.8 s / 5.39 GB |
| *M. musculus* chr19 (61.4 Mb) | **59.7 / 42.1 / 42.1 / 10.5** | 62.8 / 63.2 / 61.4 / 12.2 (human model) | 5.5 / 0.3 | 61.2 s / 6.32 GB |
| Whole *A. thaliana* (119.7 Mb, 32 threads) | **85.7 / 70.0 / 80.7 / 35.3** | — | — | 66.8 s / 11.58 GB |

**Genomes outside the development set** (*ab initio* and with cross-species proteins)

| Genome (+ protein source) | SCANSION *ab initio* | **SCANSION + protein** | `miniprot` alone | AUGUSTUS best related (ex / gene) | AUGUSTUS species model |
|---|---:|---:|---:|---:|---:|
| *N. crassa* LG I (+ *S. pombe*) | 84.3 / 43.2 / 50.4 / 27.5 | **86.3 / 49.8 / 57.8 / 32.9** | 39.1 / 11.8 / 28.7 / 0.8 | 71.8 / 58.2 (*A. nidulans*) | 96.6 / 77.3 / 81.8 / 65.6 |
| *O. sativa* chr12 (+ *A. thaliana*) | 59.8 / 32.8 / 41.2 / 4.3 | **68.3 / 51.3 / 63.2 / 16.3** | 70.5 / 35.9 / 62.4 / 3.7 | 49.3 / 22.4 (wheat) | 54.6 / 47.4 / 50.2 / 19.7 |
| *D. rerio* chr25 (+ *H. sapiens*) | 68.0 / 55.5 / 62.1 / 5.4 | **77.7 / 69.5 / 75.5 / 21.8** | 78.5 / 44.2 / 64.6 / 14.0 | 64.0 / 14.3 (chicken) | 70.8 / 68.4 / 69.3 / 17.5 |
| *H. sapiens* chr21 (+ *M. musculus*) | 37.8 / 17.1 / 15.6 / 1.9 | **72.6 / 66.5 / 71.8 / 24.8** | 54.3 / 36.5 / 51.5 / 6.2 | 51.8 / 7.1 (chicken) | 62.8 / 52.8 / 50.7 / 8.3 |
| *H. sapiens* chr20 (+ *M. musculus*) | 56.9 / 36.4 / 36.2 / 3.7 | **83.8 / 76.1 / 80.8 / 36.5** | 69.4 / 47.4 / 62.3 / 13.1 | 59.0 / 12.2 | 74.5 / 62.4 / 59.9 / 17.1 |
| *M. musculus* chr18 (+ *H. sapiens*) | 52.3 / 25.1 / 23.3 / 2.9 | **84.4 / 75.6 / 81.4 / 25.7** | 67.8 / 40.0 / 58.7 / 8.4 | 45.8 / 4.1 | 46.6 / 50.4 / 49.2 / 5.1 (human model) |
| *A. fumigatus* (+ *S. pombe*) | 89.9 / 60.2 / 70.2 / 37.1 | **91.2 / 64.0 / 73.7 / 40.9** | 37.1 / 14.9 / 30.6 / 0.9 | 70.3 / 50.8 | 95.8 / 72.4 / 78.2 / 53.6 |

Scores are nt / exon / intron / gene F1. The first four genomes were held out in v1.0.0 (and visible during v1.1.0 development); the last three were untouched until the v1.1.0 freeze. Human chr20 and mouse chr18 are extra chromosomes of development species; *A. fumigatus* is a new species.

<details><summary>Prokaryote GC panel and automatic genetic-code detection</summary>

The middle block (*P. falciparum* to *T. thermophila*) was the development check set for genetic codes; the last four ciliates are fresh multi-contig assemblies added during final verification.

| Genome | Auto code | Splicing | SCANSION v1.2.0 (nt / ex / int / gene) | Prodigal default (nt / gene) |
|---|---:|---:|---:|---:|
| *M. genitalium* (32% GC, Table 4) | **4** | off | **98.2 / 85.1 / 0.0 / 85.1** | 87.6 / 17.8 |
| *B. thetaiotaomicron* (43% GC, no SD) | 1 | off | 97.4 / 82.5 / 0.0 / 82.5 | 98.3 / 86.0 |
| *Synechocystis* PCC6803 (47% GC) | 1 | off | 94.8 / 72.2 / 0.0 / 72.2 | 98.7 / 83.9 |
| *E. coli* K-12 (51% GC) | 1 | off | 96.5 / 85.2 / 0.0 / 85.2 | 98.3 / 90.3 |
| *M. tuberculosis* (66% GC) | 1 | off | 95.2 / 63.6 / 0.0 / 63.6 | 97.5 / 73.3 |
| *H. salinarum* (66% GC, archaeon) | 1 | off | 94.5 / 82.2 / 0.0 / 82.2 | 98.4 / 89.0 |
| *S. coelicolor* (72% GC) | 1 | off | 97.1 / 76.9 / 0.0 / 76.9 | 98.5 / 84.6 |
| *P. falciparum* 3D7 (19% GC, Table 1, dev) | **1** | on | 88.6 / 45.6 / 51.8 / 29.5 | — |
| *D. discoideum* (22% GC, Table 1, dev) | **1** | on | 82.2 / 33.4 / 43.2 / 18.6 | — |
| *M. pneumoniae* (40% GC, Table 4, dev) | **4** | off | 93.8 / 71.0 / 0.0 / 71.0 | — |
| *U. parvum* (26% GC, Table 4, dev) | **4** | off | 97.2 / 90.6 / 0.0 / 90.6 | — |
| *M. florum* (27% GC, Table 4, dev) | **4** | off | 99.3 / 93.5 / 0.0 / 93.5 | — |
| *P. tetraurelia* (72 Mb, Table 6, dev) | **6** | on | 90.4 / 65.6 / 76.8 / 41.9 | — |
| *T. thermophila* (103 Mb, Table 6, dev) | **6** | on | 86.9 / 60.2 / 64.7 / 33.2 | — |
| *O. trifallax* (67 Mb, Table 6, fresh) | **6** | off | 86.0 / 9.1 / 0.0 / 15.8 | — |
| *S. lemnae* (50 Mb, Table 6, fresh) | **6** | off | 87.5 / 12.8 / 0.0 / 21.1 | — |
| *P. persalinus* (55 Mb, Table 6, fresh) | **6** | on | 76.9 / 59.6 / 63.6 / 20.5 | — |
| *I. multifiliis* (49 Mb, Table 6, fresh) | **6** | on | 57.2 / 27.4 / 35.9 / 6.2 | — |

</details>

**Evidence modes**

- **Real RNA-seq** (SRR24726866, 4,546 junctions on *S. pombe*): 98.1 / 88.8 / 93.3 / 83.4; adding *S. cerevisiae* proteins gives 98.2 / 89.3 / 93.3 / 84.0.
- **Cross-species proteins:** human chr22 + mouse proteins 81.1 / 71.9 / 76.0 / 31.2 (introns > 20 kb: 55.3%); mouse chr19 + human proteins 87.7 / 80.9 / 85.6 / 37.7 (introns > 20 kb: 61.1%); *A. thaliana* chr1+2 + rice proteins 89.7 / 77.2 / 86.1 / 50.1.
- **lncRNA resistance:** 963 multi-exon human lncRNAs at 50× depth cause only 5/963 (0.52%) false coding calls, down from 12/963 in v1.1.0.

**Nulls and invariants**

- **Gene-free DNA:** 0 genes on all 4 benchmark nulls and 0/20 on fresh 2–32 Mb random and leading-gap stress files, vs AUGUSTUS 0.46%–33.3% and Prodigal 21.0%–37.7% hallucinated CDS.
- **Structural integrity:** 0 internal stop codons and 0 hybrid U2/U12 introns across all 15 evaluated genomes and full GRCh38.
- **Determinism:** byte-identical output at 1, 5, 16 and 32 threads; reverse-complement and contig-order effects are listed under Limitations.

## How it works

![SCANSION unified architecture and invariants](figures/fig3_architecture_and_invariants.png)

One six-step pipeline runs on every genome: repeat masking, a codon model, splice-site and start scoring, sparse gene decoding, genetic-code and splicing selection, and a decoy-calibrated score cutoff.

<details><summary>Architecture details</summary>

1. **Mask repeats and bin GC:** a deterministic k-mer counter flags dispersed repeats *de novo*, and a sliding window bins local GC.
2. **Score coding potential:** a 3-periodic context-tree codon model, tilted by local GC and CpG, scores each reading frame (genetic codes 1/11, 4 and 6).
3. **Score boundaries:** RNA duplex energies (U1, U11, the U2 branchpoint, anti-Shine-Dalgarno) and multi-scale context gradients score splice sites and starts, calibrated against local negatives.
4. **Decode genes:** sparse dynamic programming over U2 and U12 introns, split codons, intron-length physics, operons and a competing lncRNA track.
5. **Choose the regime:** held-out comparisons pick the genetic code and decide whether the genome splices.
6. **Set the cutoff:** length-matched dinucleotide-shuffled decoys set the score threshold for `--fdr`.

**In more depth:**

1. **Repeats and GC:** an order-independent 3-hash saturating 8-bit canonical k-mer counter (k from 15 to 20, 384 MB transient, freed at once) with GC-stratified Poisson and exact 3-row min-Poisson collision expectation and ploidy-mode thresholds; exact run-closing avoids boundary blur. GC binning uses O(1)-RAM 2048-bp windows (3.0 B/bp persistent in all modes).
2. **Coding model:** 3-periodic context-tree-weighted sense-codon and dicodon log-likelihoods against stop-free background survival, with local 256-bp GC and CpG O/E tilting and isolated 1–3 bp IUPAC marginalization.
3. **Boundaries:** Turner (2004) RNA duplex stacking affinities (U1, U11, canonical U2 3'-AUGAUG-5' branchpoint, 16S anti-Shine-Dalgarno), WAMs and 8-scale power-of-3 bidirectional IIR context gradients (3 to 6561 bp, OpenMP-parallel 256 kb tiles), calibrated against matched-isochore local negatives by 2-fold spatially cross-fitted IRLS logistic regression.
4. **Decoding:** separate U2 (GT/GC–AG) and U12 (AT–AC) banks, 6 split-codon phase states (including phase-2 TA|GT recovery), monotone hulls for the Erlang-2 + geometric + 3D polymer-loop intron mixture, a smooth log-normal internal-exon length potential, prokaryotic operon overlaps and a competing spliced lncRNA track.
5. **Regime selection:** stratified 4 Mb out-of-fold genetic-code comparison (Tables 1, 4, 6), then two-fold spatially held-out splicing comparison with Miller–Madow bias correction and a stratified 12 Mb shuffled-control subtraction.
6. **Calibration:** length-matched Altschul–Erickson dinucleotide-shuffled decoys, sampled evenly across contigs, set the threshold against `--fdr`.

</details>

## Limitations

- ***Ab initio* trails species-trained models on sparse vertebrate chromosomes:** exon F1 is 17–42% on human and mouse chromosomes; protein evidence lifts it to 65–81%.
- **Prodigal still wins on most standard-code bacteria,** by ~1–20 gene F1.
- **Small inputs return nothing:** contigs under ~30–100 kb (prokaryotes) give 0 genes, and eukaryotic inputs under ~0.2–0.5 Mb may decode intronless.
- **One genetic code and splicing decision per run,** and only Tables 1/11, 4 and 6.
- **One coding isoform per locus,** with no UTRs or alternative splicing.

<details><summary>Full limitations</summary>

- **Species-trained models:** a closely related species-trained AUGUSTUS model still beats SCANSION *ab initio* on every evaluated eukaryote.
- **Genetic codes:** organellar tables (2, 5, 9 and others) are not supported, and detection can miss ultra-tiny low-GC endosymbionts with very low TGA usage (for example *Zinderia*, 209 kb, 13% GC).
- **Minimum size:** the shuffled-decoy cutoff needs at least ~20 confident genes to beat its finite-sample bound. Nanochromosome assemblies with tiny introns (*Oxytricha*, *Stylonychia*) may decode intronless, and RNA or protein junctions do not override the genome-wide splicing decision.
- **Mixed assemblies:** nuclear chromosomes combined with large organellar or bacterial scaffolds share one genetic code and splicing flag.
- **`--fdr` is not a biological FDR:** it controls the target-vs-shuffled-decoy score ratio. On synthetic higher-order Markov resamples of coding-dense genomes, a small tail (~1%) can still report genes.
- **Evidence is trusted:** dense fabricated protein hits on random DNA can drive false calls.
- **lncRNA:** lncRNA tracks are decoded internally to suppress false coding calls but are not written out.
- **Contig length:** contigs longer than 4.29 Gb (2^32 - 1024 bp) are rejected with an explicit error.
- **CPU only:** production inference runs on CPU/OpenMP (`scansion.cuda_accel` is a standalone parity helper, not wired into the CLI). Pass `.fa.gz` through the `scansion` CLI or Python API, not the raw C++ binary.
- **Order and strand sensitivity:** exact gene Jaccard is 79–99.3% under contig reordering and 82–99.9% under reverse-complementation, because of deterministic chunking, block-sampled controls and tie-breaking. Measured: reverse-complement 99.89% (*S. pombe* chr III) and 82.40% (*A. fumigatus*); reversed contig order 97.42% (*S. pombe*), 99.28% (*S. cerevisiae*), 79.13% (*C. elegans*) and 91.93% (*A. fumigatus*). *N. crassa* exon F1 varies 42.9–43.7% across 8 trims of 0–100 bp.

</details>

<details><summary>Fixed internal constants</summary>

SCANSION has zero tuning knobs, not zero constants. Fixed numerical and regularization constants in the C++ core:

- Gene model: `l_min=25`, alpha in [1.05, 1.55], gamma in [1e-6, 6.7e-6], `base_bf = 5.5`, IUPAC gap run length 4.
- Regression and regime tests: IRLS ridge 30/80/250; splice out-of-fold margin 100 nats and KL 1.2; genetic-code probe 4 Mb ACGT, 1.35×, +250 nats, 0.5% Code-4 and 1.5% Code-6 in-frame usage.
- Scale paths: `EM_STRAT_TRIGGER = 150 Mb`; decoy budget 65/128 Mb above 500 Mb; tile overlap `DATA_OV` in [400 kb, 1.2 Mb]; seam deduplication 30%.
- Repeat counter: `AdaptiveRepeatCounter` 3×2^27 count-min sketch, k from 15 to 20, `ploidy_floor = max(6, 2*mode+4)`.
- Evidence: `bridge_gap = max(36, 8*S)`, clusters of ≥ 4 hits.

</details>

## Citation

```bibtex
@software{tarashansky2026scansion,
  author  = {Tarashansky, Alexander},
  title   = {SCANSION: Zero-Retrain Eukaryotic and Prokaryotic Gene Prediction},
  year    = {2026},
  version = {1.2.0},
  url     = {https://github.com/openevidence/scansion},
  license = {MIT}
}
```

See also [CITATION.cff](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [LICENSE](LICENSE).
