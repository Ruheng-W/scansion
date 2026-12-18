# Changelog

All notable changes to SCANSION. Benchmarks for the current release are in the [README](README.md).

## v1.3.0 (2026-12-17)

- Improved 31 of 34 *ab initio* metrics over v1.2.0: all 14 standard eukaryotic assemblies + whole *A. thaliana* (`35.3 -> 51.2` gene F1), all 7/7 prokaryotes (`70.3–91.2` gene F1), all 4/4 bacterial+plasmid genomes (`+6.9` to `+13.9 pp` plasmid CDS), and *O. trifallax* (`9.1 -> 49.5` exon / `0.0 -> 60.2` intron F1).
- Strand-symmetric 5th-order interpolated Markov null, bidirectional 3-state non-coding HMM (`IG/HGC/CGI`), and 2-component 5th-order dicodon coding mixture.
- Exact stop-bounded semi-Markov active exon-start DP (removing `score_micro_exon`), factored Plackett–Luce `StartChoiceModel`, weighted clamp-consistent Kraft partition bisection, and size-independent `sample_blocks_proportional`.
- `write_gtf()` now emits matching `exon` rows before every `CDS` row for downstream mapper/assembler interoperability (`VERNIER`, `WEFT`).
- Full 3.1 Gb GRCh38 (16t): `14.20 GB` RAM, `8.2 min`, `14,822` genes. Standard null suite `0/24` (extended `3/86 >= 24 Mb` vs `5/85` in v1.2.0).

## v1.2.0 — 2026-12-17

Production-scale and genetic-code release.

### Memory and scale

- **5×–10× lower peak memory (3.0 B/bp persistent in all modes).** Eight redundant whole-genome arrays (`rc_seqs`, `all_seqs`, `gc_smooth`, `gc_minus`, `drep_minus`, `tandem_plus/minus`, dense `prot_ll` and `rna_cov`) are replaced by on-demand tile slicing, interval-rasterized RNA/protein evidence, and strand-paired stratified EM above 150 Mb.
- The full 3.1 Gb human GRCh38 genome runs end to end in 14.68 GB peak RSS (7.7 min, 16 threads) *ab initio* and 14.64 GB (7.4 min) with protein evidence, vs a calculated ~77–152 GB in v1.1.0. A 6.2 Gb diploid human genome runs in 22.81 GB (14.4 min, 21,554 genes).
- Explicit guard for contigs above 4.29 Gb.

### Repeat masking

- **Scale-safe deterministic repeat counter** (k from 15 to 20, order-independent 8-bit 3-hash count-min sketch, exact 3-row min-Poisson collision expectation, run-closing footprint). Removes 4-bit counter saturation above 1 Gb: 0 falsely masked bases on synthetic unique DNA up to 14.6 Gb. Exact run-closing (±k/2) avoids flanking-exon bleed, and output is byte-identical across 1, 5, 16 and 32 threads.
- False-positive control is scale-invariant, but repeat-mask sensitivity decreases at multi-Gb scale as k rises to 18–20 and k-mer sampling turns on.

### Fixes and performance

- Fixed the last-tile backward IIR pass (`EV_RIGHT_EDGE`, `pos == L`) cursor stall in `compute_tiled_iir_at_events` (max error 0.0) and parallelized independent 256 kb IIR tiles.
- Global RNA junction calibration, native STAR `SJ.out.tab` and `.fa.gz` input, data-sized tile overlap with seam deduplication, and an O(E log E) antisense shadow resolver.

### Genetic codes

- **Automatic genetic-code detection (`--gcode auto|1|4|6|11`).** A stratified 4 Mb out-of-fold coding-gain test plus an in-frame reassigned-codon test, identical for Tables 1, 4 and 6, with no size cap and no protein veto; `auto` and a forced `--gcode` give byte-identical output once selected.
- Detects Code 4 (*M. genitalium* gene F1 16.0 to 85.1) and Code 6 ciliates in development (*Paramecium* 90.4 / 65.6 / 76.8 / 41.9, *Tetrahymena* 103 Mb 86.9 / 60.2 / 64.7 / 33.2), with zero false switches on *P. falciparum* and *D. discoideum*, and on 4/4 fresh ciliates (*Oxytricha*, *Stylonychia*, *Pseudocohnilembus* 76.9 / 59.6 / 63.6 / 20.5, *Ichthyophthirius* 57.2 / 27.4 / 35.9 / 6.2).

### Accuracy changes vs v1.1.0

Better:

- Genetic codes: *M. genitalium* 16.0 to 85.1 gene F1; 13/13 ciliates on Code 6; 18/20 on Code 4; 0/47 false switches.
- All prokaryotes: +0.2 to +3.8 gene F1 (*S. coelicolor* 73.1 to 76.9).
- *S. cerevisiae*: exon F1 70.8 to 73.3, intron F1 29.2 to 32.7.
- *M. musculus* chr18 *ab initio* exon F1 21.5 to 25.1; *D. rerio* chr25 54.1 to 55.5.
- *N. crassa* trim stability: spread 3.7 to 0.8 pp (42.9–43.7%).
- Human chr22 spliced lncRNA false upgrades: 12/963 to 5/963.

Worse:

- 6 of 14 eukaryote *ab initio* rows sit more than 0.5 exon F1 below v1.1.0: *H. sapiens* chr22 43.1 to 40.9, *N. crassa* 45.4 to 43.2, *M. musculus* chr19 43.4 to 42.1, *H. sapiens* chr21 17.8 to 17.1, *D. melanogaster* 2L 66.4 to 65.8 (gene 40.9 to 39.3), *A. thaliana* chr1+2 72.1 to 71.5; also whole *A. thaliana* 70.7 to 70.0 and *O. sativa* chr12 33.0 to 32.8.
- Contig-order agreement dipped on *S. pombe* (99.05% to 97.42%) and *C. elegans* (80.1% to 79.1%).
- With protein evidence, exon F1 changes range from -1.7 to +0.3 pp across 14 eukaryotic rows.

## v1.1.0

- Vertebrate long-intron and cross-kingdom upgrade: canonical U2 branchpoint, unified intron-length physics with a smooth log-normal exon potential, matched-isochore splice decoys and IUPAC marginalization.
- *Ab initio* exon F1 on *H. sapiens* chr22 rose to 43.1 and on *N. crassa* to 45.4.

## v1.0.0

- First release: zero-retrain gene prediction across kingdoms in one C++20/OpenMP core, with optional RNA-seq and cross-species protein evidence.
