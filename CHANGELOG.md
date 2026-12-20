# Changelog

All notable changes to SCANSION are documented in this file. See `README.md` for full benchmark tables.

## v1.4.4 (2026-12-20)

### Bug Fix — Unread `N` Runs and Hard-Masked Assemblies
- **Exclude unread `N` runs from GC variance, probe/decoy slicing, and splice WAM training:** `assign_global_gc_bins()` weights GC windows by ACGT fraction (`n / w`, identically `1.0` on all `N`-free windows) and subtracts exact excess binomial sampling variance `g(1-g)*(1/n - 1/w)` on partially-`N` windows (zero on `N`-free windows, smooth and monotone with no two-tier cliff). Stage-1 `build_probe_folds()`, Stage-2 M-step decoy slicing, and stratified `em_bp_tot` budget strictly by ACGT base count instead of dropping slices above 50% `N`.
- **WAM-window `N`-free splice training (`splice_wams_clean` / `gene_intron_wams_clean`):** `fit_boundary_models_from_genes()`, Stage-1 `fit_fold_splice()`, and Stage-2 M-step intron-length fitting exclude candidate introns whose donor (`[-3..+6)`) or acceptor (`[-20..+3)`) WAM windows contain `N`, blocking exonic `N`-bridging pseudo-introns while preserving real introns that carry mid-intron masked repeats (hard-masked *H. sapiens* chr22 49.45/8.85 to 49.52/8.62; mid-intron 8-`N` *F. graminearum* 67.16/51.41 to 67.48/51.89).
- **Restores splicing on long-block hard-masked assemblies (caveat for dense short masks):** On hard-masked *Z. mays* chr10 (78.24% RepeatMasker `N`), splicing stays ON in both orientations and exon / gene F1 rises from 2.75 / 6.25 in v1.4.3 to **47.23 / 15.37** in v1.4.4 (+8.83 exon / +1.62 gene over unmasked 38.40 / 13.75). On densely WindowMasker hard-masked *F. graminearum* (7.02% total `N`, 108,185 short ~19 bp runs hitting 92% of genes), splicing stays ON (12.78 / 2.11 vs 0.61 / 1.16 in v1.4.3), but unmasked or soft-masked input remains strongly recommended because dense short `N` runs still split coding ORFs.
- **Measured v1.4.3 `N`-gap breakpoint:** On *F. graminearum* titrated with random `N` gaps, v1.4.3 flipped `splicing_enabled` OFF between 2% and 5% for short 25-bp `N` runs and whenever all 500-kb probe slices exceeded 50% `N`. v1.4.4 keeps splicing ON across 0.5%–5% 25-bp `N` gaps (OFF at 7.5%–10%) and 0.5%–55% 500-bp scaffold `N` gaps.
- **Exact `N`-free parity, optional `--seed`, and tests (`tests/test_v144_n_masking.py`):** SHA-256 bit-identical to v1.4.3 on `N`-free genomes (including fragmented 200-bp-contig assemblies), exact uppercase/lowercase/soft-masked invariance (Jaccard 1.0000), clean `short_input` (0 genes) on standalone all-`N` contigs, optional `--seed` flag on `scansion-core` (default 0 reproduces exact v1.4.3 decoy shuffle seeds; 5-seed call-flip share 0.12% on *E. coli* and 0.39% on *F. graminearum*), and 6 permanent regression tests (89 passed, 1 skipped).
- **Open constant cliffs remaining on the 1.4.x line:** 3 (`engine.hpp` Stage-1 OOF splicing gate, `coding.hpp` 3-state CGI/HGC HMM KL gate, and `physics.hpp` GC isochore bin step).

## v1.4.3 (2026-12-19)

- **Variance-matched Chernoff/KL tandem repeat threshold (`physics.hpp`):** Replaced the hand-anchored 0.58 Gaussian approximation and 0.94 upper clamp in `tandem_q_threshold()` with a bisected Chernoff/KL-divergence bound (`N_eff * D_KL(q || pm) = log(12 * 1e5)`, `q*(0.25) = 0.6757`, with a `0.99` numerical saturation guard). In paired 12-genome full-assembly benchmarks against v1.4.2, mean accuracy rises by +0.56 nt / +1.00 exon / +0.93 intron / +0.75 gene F1 (9/12 exon F1 and 10/12 gene F1 improved, including blind human chr21 +4.75 exon, blind *N. crassa* +3.04 exon / +3.81 gene, *S. cerevisiae* +1.75 exon / +3.33 intron / +1.35 gene, human chr22 +0.91 exon, *D. melanogaster* +0.89 exon, and blind *O. sativa* +0.75 exon / +1.50 gene; max exon dip -0.37 on *D. rerio*) while holding 0 false calls across standard, 24 Mb random, and non-coding / >=75%-identity tandem microsatellite nulls.
- **Diagnostics parity (PR #7):** Preserved `termination_reason` in Python `AnnotationDiagnostics` (default `"unknown"`) and CLI `--diag-json` output (thanks `@birnayt`).

## v1.4.2 (2026-12-19)

- Built `scansion-core` with `-fPIE -pie` (`ET_DYN`) on Linux so `auditwheel`/`patchelf` repair cannot produce a non-PIE `ET_EXEC` binary whose `PT_DYNAMIC` overlaps a read-only `PT_LOAD` page on glibc 2.39+ (fixing wheel `SIGSEGV` before `main()`; thanks @birnayt).
- Added `CIBW_TEST_COMMAND` in `.github/workflows/publish.yml` to verify `ET_DYN` (Linux) and clean `scansion-core --help` execution before uploading wheels to PyPI.

## v1.4.1 (2026-12-19)

- Made `BackgroundModel::fit_cgi` window tiling reverse-complement- and contig-order-invariant via regular per-contig stratified stepping (`k % stride == 0`) over symmetric window pairs, 5-word shifted `std::popcount`, and OpenMP chunked scanning (`0.78 s` at 16t vs `2.44 s` on 3.1 Gb GRCh38; *S. pombe* chr III RC Jaccard `93.45% -> 99.36%`; #2, @birnayt).

## v1.4.0 (2026-12-19)

### Core accuracy, null calibration, and speed

- **Final-pass exact Forward–Backward and joint-feature MEA decoding (`fb_mea.hpp`):** Replaces the final Viterbi pass with exact sparse-event Forward–Backward posterior decoding (`P(f) - 0.5`) over 2-state Erlang-2, geometric, and 10-term Gamma–Laplace sum-of-exponentials polymer intron kernels, probability-conservation pruning past `exon_def_flat_len()`, and an RNA-only competing non-coding track.
- **21 of 26 *ab initio* assemblies improved (median +0.82 pp, mean +3.39 pp exon F1):** Large gains on extreme-AT and ciliate genomes (*P. falciparum* 42.1 to 65.9 exon / 25.9 to 50.7 gene F1, *D. discoideum* 32.8 to 51.0 exon / 18.2 to 38.1 gene F1, *S. lemnae* 13.0 to 39.1 exon F1, *P. persalinus* 57.6 to 62.8 exon F1, *O. trifallax* 49.5 to 52.0 exon F1), *M. musculus* chr19 (48.1 to 51.6 exon F1), *A. thaliana* chr1+2 (75.6 to 77.8 exon / 49.9 to 52.6 gene F1), and *H. sapiens* chr22 (49.6 to 50.1 exon / 7.6 to 8.5 gene F1).
- **Zero false positives on 129 giant random-DNA controls and 54% fewer lncRNA upgrades:** Overlap-free deterministic 2-fold out-of-fold seed scoring in Stage 0 and EM eliminates the 3/86 giant-random (24–48 Mb) false positives from v1.3.0 (`0/24` standard nulls, `0/129` extended 2–48 Mb sweep). Human chr22 spliced lncRNA false upgrades drop from 26/963 (2.70%) to 12/963 (1.25%).
- **Repeat entropy clamping, boundary calibration, and faster GRCh38:** Adds composition-aware tandem EMA thresholds, packed 7-bit cluster-mean normalized dinucleotide entropy clamping (0 extra RAM), stationary tile-mean IIR initialization (mirrored in `cuda_accel.py`), exact Bayes log-odds calibration in `LogisticCalibrator`, nested Stage-1 OOF splicing selection, and same-scale FDR ranking. Full 3.1 Gb human GRCh38 runs 1.29x faster (345.0 s vs 446.2 s, 16 threads) at 14.55 GiB peak RSS.

### Community contributions and diagnostics

- Added `termination_reason` to the diagnostic JSON output (following feedback from `@Ruheng-W` on issue #1) and matching `exon` rows alongside `CDS` rows in `write_gff3()`.
- Merged community I/O and format-contract improvements from `@birnayt`:
  - Case-insensitive `.gtf`/`.gff`/`.gff3` extension handling and CRLF stripping in RNA and protein evidence loaders (PR #4).
  - Python `scansion.io` FASTA naming, duplicate-header, empty/headerless contig, and U/IUPAC translation parity with `scansion-core` (PR #3).
  - Case-insensitive `.gz` FASTA handling in `scansion.annotate()` and ASCII sequence-line whitespace trimming parity between C++ and Python (PR #5).
  - 64 KiB chunked binary FASTA reader splitting on LF, CRLF, or lone CR in `scansion-core` for full universal-newline parity with Python (PR #6).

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
