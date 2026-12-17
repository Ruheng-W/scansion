# SCANSION

[![Paper](https://img.shields.io/badge/Paper-SCANSION.pdf-b31b1b.svg)](https://github.com/openevidence/scansion/blob/main/paper/SCANSION.pdf)

https://github.com/user-attachments/assets/f36435a8-17f2-445b-a9f9-dca5d7b4a711

**Zero-retrain eukaryotic and prokaryotic gene prediction with zero tuning knobs.**

SCANSION (`v1.2.0`) annotates protein-coding genes directly from raw genomic FASTA (`.fa`/`.fna`/`.fa.gz`) with a single C++20/OpenMP statistical core that self-calibrates on the input genome itself—requiring no species presets, no pretrained clade HMMs, and no manual retraining. Optional RNA-seq evidence (GTF/GFF3, 5-column junction TSV, or STAR `SJ.out.tab`) and cross-species protein alignments (BLAST6 TSV or spliced GFF3) enter the exact same unified inference model.

### What's New in `v1.2.0` (Production-Scale & Genetic-Code Upgrade)
- **5×–10× Lower Peak Memory (`3.0 B/bp` persistent in ALL modes):** Eliminated 8 redundant whole-genome arrays (`rc_seqs`, `all_seqs`, `gc_smooth`, `gc_minus`, `drep_minus`, `tandem_plus/minus`, dense `prot_ll` & `rna_cov`), replacing them with on-demand tile slicing, interval-rasterized RNA/protein evidence, and strand-paired stratified EM above 150 Mb. Full **3.1 Gb human GRCh38** now runs end-to-end in **14.68 GB Peak RSS (7.7 min, 16t)** *ab initio* and **14.64 GB Peak RSS (7.4 min, 16t)** with protein evidence (vs calculated ~77–152 GB footprint in `v1.1.0`); **6.2 Gb diploid human** runs in **22.81 GB Peak RSS (14.4 min, 16t)** (`21,554` genes).
- **Scale-Safe Deterministic Dispersed-Repeat Counter (`k = 15..20`, order-independent 8-bit 3-hash CMS, exact 3-row min-Poisson collision expectation, run-closing footprint):** Eliminates `> 1 Gb` 4-bit counter saturation (`0` falsely masked bases on synthetic i.i.d. unique DNA up to 14.6 Gb), avoids wide flanking-exon bleed via exact run-closing (`±k/2`), and guarantees **100% byte-identical thread determinism** across `-t 1 / 5 / 16 / 32`. *(Note: false-positive control is scale-invariant, whereas repeat-mask sensitivity decreases at multi-Gb scale as `k` rises to 18–20 and k-mer sampling activates.)*
- **Fixed Last-Tile Backward IIR Pass & OpenMP Tile Parallelism:** Resolved the `EV_RIGHT_EDGE` (`pos == L`) cursor stall in `compute_tiled_iir_at_events` (`max error = 0.0`) and parallelized independent 256 kb IIR tiles.
- **Unified Automatic Genetic Code Detection (`--gcode auto|1|4|6|11`):** Uniform stratified 4 Mb ACGT out-of-fold coding-gain + in-frame reassigned-codon test (identical ORF-only protocol for Tables 1, 4, and 6; zero size cap, zero protein veto; `auto` and forced `--gcode` produce byte-identical outputs once selected). Automatically detects Code 4 (*M. genitalium* **16.0 → 85.1** gene F1) and Code 6 ciliates across both development (*Paramecium* **`90.4 / 65.6 / 76.8 / 41.9`**, *Tetrahymena* 103 Mb **`86.9 / 60.2 / 64.7 / 33.2`**, zero false switches on *P. falciparum* / *D. discoideum*) and **4/4 fresh ciliates** (*Oxytricha*, *Stylonychia*, *Pseudocohnilembus* `76.9 / 59.6 / 63.6 / 20.5`, *Ichthyophthirius* `57.2 / 27.4 / 35.9 / 6.2`).
- **Global RNA Junction Calibration, Native STAR `SJ.out.tab` & `.fa.gz` Input, Data-Sized Tile Overlap + Seam Deduplication, `O(E log E)` Antisense Shadow Resolver, and Explicit `> 4.29 Gb` Contig Guard.**
- **Honest Accuracy Deltas vs `v1.1.0`:** `v1.2.0` improves production scale (5×–10× lower RAM), thread determinism (100% byte-identical), genetic codes (*M. genitalium* `16.0 → 85.1` gene F1; 13/13 ciliates Code 6; 18/20 Code 4; 0/47 false switches), all prokaryotes (`+0.2` to `+3.8` gene F1, *S. coelicolor* `73.1 → 76.9`), *S. cerevisiae* (`70.8 → 73.3` exF1, `29.2 → 32.7` intF1), *M. musculus* chr18 *ab initio* (`21.5 → 25.1` exF1), *D. rerio* chr25 (`54.1 → 55.5` exF1), *N. crassa* trim stability (`3.7 → 0.8` pp spread, `42.9–43.7%`), and human chr22 spliced `lncRNA` resistance (`12/963 → 5/963`). Conversely, 6 of 14 eukaryote *ab initio* rows sit `>0.5` exF1 below `v1.1.0` (*H. sapiens* chr22 `43.1 → 40.9`, *N. crassa* `45.4 → 43.2`, *M. musculus* chr19 `43.4 → 42.1`, *H. sapiens* chr21 `17.8 → 17.1`, *D. melanogaster* 2L `66.4 → 65.8` / gene `40.9 → 39.3`, *A. thaliana* chr1+2 `72.1 → 71.5`, plus whole *A. thaliana* `70.7 → 70.0` and *O. sativa* chr12 `33.0 → 32.8`), contig-order agreement dipped slightly on *S. pombe* (`99.05% → 97.42%`) and *C. elegans* (`80.1% → 79.1%`), and `+Protein` exon F1 changes range from `-1.7` to `+0.3` pp across 14 eukaryotic `+Protein` rows.

---

## Architecture

![SCANSION Unified Architecture & Invariants](figures/fig3_architecture_and_invariants.png)

SCANSION runs one unified six-step pipeline across bacteria, archaea, fungi, invertebrates, plants, and vertebrates:

1. **Scale-safe deterministic repeat masking and local GC binning:** An order-independent 3-hash saturating 8-bit canonical k-mer counter (`k ∈ [15..20]`, 384 MB transient, freed immediately) with GC-stratified Poisson + exact 3-row min-Poisson collision expectation and ploidy-mode thresholds flags dispersed repeats *de novo* via exact run-closing (no wide boundary blur), paired with O(1)-RAM 2048-bp sliding-window GC binning (`3.0 B/bp` total persistent memory in all modes).
2. **Stop-conditioned coding model (Tables 1/11, 4, and 6):** 3-periodic Context-Tree-Weighted (CTW) sense-codon/dicodon log-likelihoods factored against stop-free background survival with local 256-bp GC & CpG O/E tilting and isolated 1–3 bp IUPAC marginalization.
3. **Biophysical + multi-scale boundary potentials:** Universal Turner (2004) RNA duplex stacking affinities (U1, U11, canonical U2 `3'-AUGAUG-5'` branchpoint, 16S anti-Shine-Dalgarno), WAMs, and 8-scale power-of-3 bidirectional IIR context gradients (`3..6561 bp`, OpenMP-parallel 256 kb tiles) calibrated against matched-isochore local negatives via 2-fold spatially cross-fitted IRLS-logistic regression.
4. **Sparse event-space dynamic programming:** Separate major (U2: `GT`/`GC`–`AG`) and minor (U12: `AT`–`AC`) spliceosome banks, 6 split-codon phase states (including phase-2 `TA|GT` recovery), exact O(K|V|) curvature-dual monotone hulls for the unified Erlang-2 + Geometric (r=1) + 3D polymer-loop intron mixture, smooth non-positive Log-Normal internal-exon length potential, prokaryotic operon overlaps, and a competing spliced `lncRNA` track.
5. **Out-of-fold genetic-code & splicing regime selection:** Stratified 4 Mb ACGT out-of-fold genetic-code comparison (Tables 1, 4, 6) followed by two-fold spatially held-out splicing model comparison with Miller–Madow finite-sample KL bias correction and stratified 12 Mb non-gap shuffled-control bias subtraction.
6. **Stratified shuffled-decoy score calibration:** Length-matched Altschul–Erickson dinucleotide-shuffled decoys sampled evenly across all contigs calibrate the final score threshold against `--fdr`.

---

## Installation & Quick Start

```bash
pip install scansion
```

Requires a C++20 compiler (`g++` or `clang++`, OpenMP optional for multi-threading) when building from source.

### CLI

```bash
# Ab initio (zero species flags, automatic genetic-code & splicing detection; supports .fa.gz!)
scansion predict genome.fa.gz -o predictions.gff3 --gtf predictions.gtf --faa proteins.faa -t 16

# With RNA-seq (GTF/GFF3, 5-column junction TSV, or STAR SJ.out.tab) and/or cross-species proteins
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

## Production-Scale Proof (`<= 64 GB RAM`, Live Measured via `wait4` `ru_maxrss`)

| Assembly | Size | Threads | Mode | `v1.1.0` RAM | **`v1.2.0` Peak RSS** | **`v1.2.0` Wall** | Genes Called |
|---|---:|---:|---|---:|---:|---:|---:|
| *H. sapiens* chr22 | 50.8 Mb | 8 | *ab initio* | 3.47 GB (meas.) | **2.56 GB** | 64.0 s | 550 |
| *H. sapiens* chr22 | 50.8 Mb | 32 | *ab initio* | 8.20 GB (meas.) | **8.21 GB** | 36.7 s | 550 |
| Whole *A. thaliana* | 119.7 Mb | 32 | *ab initio* | 12.2 GB (meas.) | **11.58 GB** | 66.8 s | 39,028 |
| **Full *H. sapiens* GRCh38** | **3.10 Gb** | **16** | ***ab initio*** | ~77 GB (calc. OOM) | **14.68 GB** | **7.7 min** | **15,423** |
| **Full *H. sapiens* GRCh38** | **3.10 Gb** | **16** | **+ Protein** | ~152 GB (calc. OOM) | **14.64 GB** | **7.4 min** | — |
| **Diploid *H. sapiens* (2× GRCh38)** | **6.20 Gb** | **16** | ***ab initio*** | ~148 GB (calc. OOM) | **22.81 GB** | **14.4 min** | **21,554** |

*From the single whole-genome 3.1 Gb GRCh38 ab initio run, extracted per-chromosome F1 (`nt / ex / int / gene`) is `58.7 / 38.2 / 38.1 / 3.7` on chr22, `34.5 / 21.5 / 18.9 / 1.9` on chr21, and `51.2 / 30.1 / 30.4 / 2.5` on chr20 (0 internal stops, 0 hybrid introns). At `3.0 B/bp` persistent plus `~0.33 GB/thread`, a 14.6 Gb hexaploid wheat genome has a calculated footprint of ~49 GB RAM (vs ~341–810 GB in `v1.1.0`).*

---

## Benchmarks (Packaged `v1.2.0` Binary, Verified Programmatically)

### 1. Public Multi-Kingdom Development Panel (*Ab Initio*, 16 Threads)

| Genome | SCANSION `v1.2.0` *ab initio* (nt / ex / int / gene F1) | AUGUSTUS species model (nt / ex / int / gene F1) | Prodigal (nt / gene) | Wall / Peak RSS |
|---|---:|---:|---:|---:|
| *E. coli* K-12 (4.6 Mb) | **96.5 / 85.2 / 0.0 / 85.2** | — | 98.3 / 90.3 | 8.4 s / 0.97 GB |
| *S. cerevisiae* (12.2 Mb) | **95.3 / 73.3 / 32.7 / 76.2** | 98.5 / 84.0 / 46.7 / 85.8 | 96.7 / 72.3 | 15.5 s / 1.25 GB |
| *S. pombe* (12.6 Mb) | **97.6 / 80.9 / 83.5 / 75.2** | 98.6 / 87.8 / 91.0 / 82.4 | 92.2 / 32.0 | 18.7 s / 2.37 GB |
| *C. elegans* I+III (28.9 Mb) | **92.3 / 79.0 / 85.0 / 45.2** | 93.5 / 82.9 / 86.8 / 52.3 | 53.8 / 0.3 | 26.5 s / 4.42 GB |
| *D. melanogaster* 2L (24.9 Mb) | **88.3 / 65.8 / 73.0 / 39.3** | 91.9 / 73.6 / 77.2 / 53.6 | 49.5 / 2.9 | 26.1 s / 4.57 GB |
| *A. thaliana* chr1+2 (49.0 Mb) | **86.5 / 71.5 / 81.8 / 36.3** | 88.5 / 78.2 / 83.1 / 57.5 | 58.6 / 5.4 | 47.6 s / 5.87 GB |
| *H. sapiens* chr22 (50.8 Mb) | **61.8 / 40.9 / 40.8 / 5.5** | 73.9 / 62.4 / 61.8 / 16.0 | 2.7 / 0.1 | 46.8 s / 5.39 GB |
| *M. musculus* chr19 (61.4 Mb) | **59.7 / 42.1 / 42.1 / 10.5** | 62.8 / 63.2 / 61.4 / 12.2 (`human`) | 5.5 / 0.3 | 61.2 s / 6.32 GB |
| Whole *A. thaliana* (119.7 Mb, 32t) | **85.7 / 70.0 / 80.7 / 35.3** | — | — | 66.8 s / 11.58 GB |

### 2. Prokaryote & Archaeon GC Panel (`32%–72%` GC) & Automatic Genetic Code Evaluation

*Note: the middle block (`P. falciparum` through `T. thermophila`) served as the development genetic-code check set; the bottom 4 ciliates (`Oxytricha`, `Stylonychia`, `Pseudocohnilembus`, `Ichthyophthirius`) were fresh multi-contig assemblies added during final verification.*

| Genome | Auto Code | Splicing | SCANSION `v1.2.0` (nt / ex / int / gene F1) | Prodigal default (nt / gene F1) |
|---|---:|---:|---:|---:|
| *M. genitalium* (32% GC, Table 4) | **4** | OFF | **98.2 / 85.1 / 0.0 / 85.1** | 87.6 / 17.8 |
| *B. thetaiotaomicron* (43% GC, no SD) | 1 | OFF | **97.4 / 82.5 / 0.0 / 82.5** | 98.3 / 86.0 |
| *Synechocystis* PCC6803 (47% GC) | 1 | OFF | **94.8 / 72.2 / 0.0 / 72.2** | 98.7 / 83.9 |
| *E. coli* K-12 (51% GC) | 1 | OFF | **96.5 / 85.2 / 0.0 / 85.2** | 98.3 / 90.3 |
| *M. tuberculosis* (66% GC) | 1 | OFF | **95.2 / 63.6 / 0.0 / 63.6** | 97.5 / 73.3 |
| *H. salinarum* (66% GC, archaeon) | 1 | OFF | **94.5 / 82.2 / 0.0 / 82.2** | 98.4 / 89.0 |
| *S. coelicolor* (72% GC) | 1 | OFF | **97.1 / 76.9 / 0.0 / 76.9** | 98.5 / 84.6 |
| *P. falciparum* 3D7 (19% GC, Table 1, dev) | **1** | ON | **88.6 / 45.6 / 51.8 / 29.5** | — |
| *D. discoideum* (22% GC, Table 1, dev) | **1** | ON | **82.2 / 33.4 / 43.2 / 18.6** | — |
| *M. pneumoniae* (40% GC, Table 4, dev) | **4** | OFF | **93.8 / 71.0 / 0.0 / 71.0** | — |
| *U. parvum* (26% GC, Table 4, dev) | **4** | OFF | **97.2 / 90.6 / 0.0 / 90.6** | — |
| *M. florum* (27% GC, Table 4, dev) | **4** | OFF | **99.3 / 93.5 / 0.0 / 93.5** | — |
| *P. tetraurelia* (72 Mb, Table 6, dev) | **6** | ON | **90.4 / 65.6 / 76.8 / 41.9** | — |
| *T. thermophila* (103 Mb, Table 6, dev) | **6** | ON | **86.9 / 60.2 / 64.7 / 33.2** | — |
| *O. trifallax* (67 Mb, Table 6, fresh) | **6** | OFF | **86.0 / 9.1 / 0.0 / 15.8** | — |
| *S. lemnae* (50 Mb, Table 6, fresh) | **6** | OFF | **87.5 / 12.8 / 0.0 / 21.1** | — |
| *P. persalinus* (55 Mb, Table 6, fresh) | **6** | ON | **76.9 / 59.6 / 63.6 / 20.5** | — |
| *I. multifiliis* (49 Mb, Table 6, fresh) | **6** | ON | **57.2 / 27.4 / 35.9 / 6.2** | — |

### 3. Unified Evidence Modes (RNA-seq & Cross-Species Protein)

- **Real Illumina RNA-seq (`SRR24726866`, 4,546 junctions on *S. pombe*):** **98.1 / 88.8 / 93.3 / 83.4**; combined RNA + *S. cerevisiae* proteins reaches **98.2 / 89.3 / 93.3 / 84.0**.
- **Cross-species protein homology (Mode C):**
  - *H. sapiens* chr22 (+ mouse proteins): **81.1 / 71.9 / 76.0 / 31.2** (`>20 kb` introns **55.3%**; BLAST6 TSV: **81.1 / 71.0 / 74.7 / 28.6**).
  - *M. musculus* chr19 (+ human proteins): **87.7 / 80.9 / 85.6 / 37.7** (`>20 kb` introns **61.1%**).
  - *A. thaliana* chr1+2 (+ rice proteins): **89.7 / 77.2 / 86.1 / 50.1**.
- **Human chr22 spliced `lncRNA` resistance:** Feeding 963 clean multi-exon Ensembl `lncRNA`s at 50× depth produces only **5/963 (0.52%)** new false protein-coding upgrades (down from 12/963 in `v1.1.0`).

### 4. Evaluation Genomes Outside the Development Set

*Note: the first four genomes were held out in `v1.0.0` (visible during `v1.1.0` development); the bottom three were untouched until `v1.1.0` freeze (human chr20 and mouse chr18 are additional chromosomes of development species; *A. fumigatus* is a separate species).*

| Genome | SCANSION `v1.2.0` *ab initio* (nt / ex / int / gene) | SCANSION `v1.2.0` + Protein (nt / ex / int / gene) | `miniprot` alone (nt / ex / int / gene) | AUGUSTUS best related (ex / gene) | AUGUSTUS species model (nt / ex / int / gene) |
|---|---:|---:|---:|---:|---:|
| *N. crassa* LG I (+ *S. pombe*) | 84.3 / 43.2 / 50.4 / 27.5 | **86.3 / 49.8 / 57.8 / 32.9** | 39.1 / 11.8 / 28.7 / 0.8 | 71.8 / 58.2 (`aspergillus_nidulans`) | 96.6 / 77.3 / 81.8 / 65.6 |
| *O. sativa* chr12 (+ *A. thaliana*) | 59.8 / 32.8 / 41.2 / 4.3 | **68.3 / 51.3 / 63.2 / 16.3** | 70.5 / 35.9 / 62.4 / 3.7 | 49.3 / 22.4 (`wheat`) | 54.6 / 47.4 / 50.2 / 19.7 |
| *D. rerio* chr25 (+ *H. sapiens*) | 68.0 / 55.5 / 62.1 / 5.4 | **77.7 / 69.5 / 75.5 / 21.8** | 78.5 / 44.2 / 64.6 / 14.0 | 64.0 / 14.3 (`chicken`) | 70.8 / 68.4 / 69.3 / 17.5 |
| *H. sapiens* chr21 (+ *M. musculus*) | 37.8 / 17.1 / 15.6 / 1.9 | **72.6 / 66.5 / 71.8 / 24.8** | 54.3 / 36.5 / 51.5 / 6.2 | 51.8 / 7.1 (`chicken`) | 62.8 / 52.8 / 50.7 / 8.3 |
| *H. sapiens* chr20 (+ *M. musculus*) | 56.9 / 36.4 / 36.2 / 3.7 | **83.8 / 76.1 / 80.8 / 36.5** | 69.4 / 47.4 / 62.3 / 13.1 | 59.0 / 12.2 | 74.5 / 62.4 / 59.9 / 17.1 |
| *M. musculus* chr18 (+ *H. sapiens*) | 52.3 / 25.1 / 23.3 / 2.9 | **84.4 / 75.6 / 81.4 / 25.7** | 67.8 / 40.0 / 58.7 / 8.4 | 45.8 / 4.1 | 46.6 / 50.4 / 49.2 / 5.1 (`human`) |
| *A. fumigatus* (+ *S. pombe*) | 89.9 / 60.2 / 70.2 / 37.1 | **91.2 / 64.0 / 73.7 / 40.9** | 37.1 / 14.9 / 30.6 / 0.9 | 70.3 / 50.8 | 95.8 / 72.4 / 78.2 / 53.6 |

### 5. Adversarial Nulls & Measured Invariants

- **Benchmark & Stress Nulls:** **0 genes (`0.0000%` bp)** on all 4 benchmark nulls (6 Mb random, 11 Mb dinucleotide-shuffled, 6.5 Mb real intergenic, and real intergenic + 1 stray RNA junction) and **`0/20`** on 20 fresh 2–32 Mb uniform-random and 11 Mb leading-gap stress files (vs AUGUSTUS 0.46%–33.3% and Prodigal 21.0%–37.7% hallucinated CDS).
- **Structural Integrity:** **0 internal stop codons** and **0 hybrid U2/U12 (`GT-AC`/`AT-AG`) introns** across all 15 evaluated genomes and full 3.1 Gb GRCh38.
- **Measured Sensitivities:** Thread determinism (`-t 1 / 5 / 16 / 32`): **100% byte-identical**; reverse-complement Jaccard: **`99.89%`** (*S. pombe* chr III) and **`82.40%`** (*A. fumigatus*); reversed contig-order exact-gene Jaccard: **`97.42%`** (*S. pombe*), **`99.28%`** (*S. cerevisiae*), **`79.13%`** (*C. elegans*), **`91.93%`** (*A. fumigatus*); *N. crassa* 8-trim (`0–100 bp`) exon F1 range: **`42.9–43.7%` (`0.8` pp spread)**.

---

## Honest Limitations

1. ***Ab initio* accuracy on sparse vertebrate chromosomes trails species-trained HMMs:** On gene-sparse mammalian chromosomes (*H. sapiens* chr21/chr22/chr20, *M. musculus* chr18/chr19), *ab initio* exon F1 is `17–42%`; adding cross-species proteins lifts exon F1 to `65–81%`, outperforming both standalone `miniprot` and species-trained AUGUSTUS on mammals. A closely related species-trained AUGUSTUS model still beats SCANSION *ab initio* on all evaluated eukaryotes.
2. **Prokaryotes vs specialist Prodigal:** SCANSION trails specialist Prodigal on most standard-code bacteria by ~1–20 gene F1 (while substantially beating default Prodigal on genetic-code-4 *Mycoplasma* via automatic code detection). Automatic genetic code detection supports Tables 1/11, 4, and 6 only (organellar tables 2/5/9 etc. are not yet included), and can miss ultra-tiny low-GC endosymbionts with very low TGA usage (e.g. *Zinderia*, 209 kb, 13% GC).
3. **Minimum input size & regime switching:** Because the shuffled-decoy cutoff requires at least ~20 confident genes to beat the finite-sample `(1 + D) / R <= q` bound, very short standalone contigs (`< ~30–100 kb` prokaryotes) return 0 genes; eukaryotic inputs under `~0.2–0.5 Mb` or nanochromosome assemblies with tiny introns (`Oxytricha`/`Stylonychia`) may decode intronless. Supplying RNA/protein junctions does not override the genome-wide out-of-fold splicing decision.
4. **One genome-wide genetic code & splicing decision per run:** Mixed assemblies combining nuclear eukaryotic chromosomes with large organellar or bacterial scaffolds share one global genetic code and splicing flag.
5. **Decoy cutoff is not a calibrated biological FDR:** `--fdr` controls the target-vs-shuffled-decoy score ratio rather than biological false-discovery rate against reference CDS annotations. On synthetic higher-order Markov resamples of coding-dense genomes, a small tail (~1%) can still report genes.
6. **External evidence is trusted:** Dense fabricated protein hits on random DNA can drive false calls; splice junctions and protein alignments are assumed to come from real biological evidence.
7. **Single coding isoform per locus (no UTRs/alternative splicing):** Outputs one CDS transcript per locus in GFF3/GTF/FAA; `lncRNA` tracks are decoded internally to suppress false coding calls but are not emitted as separate non-coding transcripts.
8. **Single-contig coordinate limit:** Contigs longer than `4.29 Gb` (`2^32 - 1024 bp`) are rejected with an explicit error.
9. **Pure CPU core:** All production inference runs on CPU/OpenMP (`scansion.cuda_accel` is an optional standalone tiled-IIR parity helper, not wired into the CLI). Passing a `.fa.gz` file directly to the raw C++ binary is unsupported (use the `scansion` CLI or Python API, which transparently decompress `.gz`).
10. **Zero tuning knobs (not strictly zero constants):** Fixed numerical/regularization constants remain inside the C++ core (`l_min=25`, `alpha ∈ [1.05, 1.55]`, `gamma ∈ [1e-6, 6.7e-6]`, IRLS ridge `30/80/250`, splice OOF margin `100` nats & KL `1.2`, genetic-code probe `4 Mb` ACGT / `1.35×` / `+250` nats / `0.5%` Code-4 / `1.5%` Code-6 in-frame usage, `base_bf = 5.5`, IUPAC gap run length `4`, `EM_STRAT_TRIGGER = 150 Mb`, decoy budget `65/128 Mb` above `500 Mb`, `AdaptiveRepeatCounter` 3×2^27 CMS, `k ∈ [15..20]`, `ploidy_floor = max(6, 2*mode+4)`, `bridge_gap = max(36, 8*S)`, cluster `>= 4` hits, seam dedup `30%`, `DATA_OV ∈ [400 kb, 1.2 Mb]`).
11. **Contig-order & reverse-complement sensitivity:** Exact gene Jaccard is `79–99.3%` under contig reordering and `82–99.9%` under reverse-complementation because of deterministic chunking, block-sampled controls, and tie-breaking.

---

## Citation & License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See `CITATION.cff` and `LICENSE`.
