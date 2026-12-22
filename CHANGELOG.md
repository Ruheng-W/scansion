# Changelog

All notable changes to SCANSION are documented in this file. See `README.md` for full benchmark tables.

## v1.6.0 (2026-12-22)

### Added
- **BIC-gated convex body fusion (`coding.hpp`, `engine.hpp`, `universal.py`):** Blends ab-initio and neural coding log-likelihood ratios as `(1 - w_body) * base_llr + (w_body / tau_ar1) * net_llr`, where `w_body = dll_net / (dll_base + dll_net)` is the collinearity-free 2-fold out-of-fold marginal logistic likelihood share measured on stop-free 60-bp windows (`base_body_cal.bin`) once the BIC body gate passes. All 6 adversarial body stubs (constant-zero, white-noise, smooth AR(1), GC-only, sign-flipped, frame-rotated) abstain cleanly to `w_body = 0.0` (exact `ab-initio` parity).
- **Single-pass `--universal-hook` execution (`engine.hpp`, `main.cpp`, `universal.py`):** Streams canonicalized contigs and Stage-3 shuffled decoy slices (capped at 10 Mb ACGT) to ONNX inference in a single core invocation without re-running Stages 0–2, over a single child process with clean `SIGTERM`/`SIGKILL` termination on Ctrl-C or Python exception. Paired 16-thread speedups: 1.05x (*E. coli*), 1.20x (*S. cerevisiae*), 1.60x (*F. graminearum*), 1.75x (*H. sapiens* chr19: 594.2 to 339.9 s), and 1.25x (250-Mb chr1: 1,505.0 to 1,205.9 s; 8-thread paired: 1.29x–1.57x). Large-genome whole-tree peak RSS is approximately unchanged within run-to-run spread (medians −2.3% to −5.8%; per-pair −13.7% to +14.2% on *F. graminearum* and −6.5% to +3.1% on human chr19; single paired 250-Mb chr1 8.79 to 8.28 GiB; 8t −7.0% to +3.2%), while small-genome whole-tree RSS rises (+30.4% *E. coli*, +13.2% *S. cerevisiae*).
- **ACGT-budgeted stratified EM (`EM_TARGET_BP = 64 Mb`):** Replaces `EM_TARGET_TILES = 32` with 64 Mb ACGT-stratified sampling across evenly spaced `(+/-)` pairs, restoring fragmented maize `zmays_chr10_152mb_n50_50kb` from 0.00 / 0.00 to 67.82 / 43.72 (`universal`) and 37.83 / 13.05 (`ab-initio`). Eight open constant cliffs remain (`EM_TARGET_BP = 64 Mb` updates Row 4 and the 60-bp calibration window plus 180-bp upstream offset are added; `MAX_DECOY_BP = 10 Mb` stays <= 0.08 pp on the 9-genome `ab-initio` mean, up to 0.27 exon / 0.42 gene F1 on individual genomes such as frog, honeybee, and mosquito).
- **All-`N` contig sampling-grid invariance (`engine.hpp`):** Counts only valid ACGT bases in physics/boundary/EM background samplers and enforces coprime-to-3 stride on WAM/calibration grids, giving 0 differing genes under +100 kb `N` on tested intact genomes (*S. cerevisiae*, *E. coli*, `CAG_div30`, phage T4, *M. florum*) and under +1 `N` everywhere tested, while cutting fragmented +100 kb `N` diffs sharply (*F. graminearum* N50 10 kb: 1,513 to 83; chicken N50 50 kb: 405 to 14 `ab-initio`; 4 `universal`).
- **Strict `--gcode` validation (`api.py`, `cli.py`):** Accepts `auto` (case-insensitive) and core tables 1, 4, 6, and 11; rejects malformed strings (`abc`, `6.0`, `99`) and unsupported table `12` loudly with exit 2 and no output file.
- **Permanent regression tests (`tests/test_v160_invariants.py`):** Self-contained suite (runs under both bare `pytest tests` and `python3 -m pytest`, 110 passed, 1 skipped) verifying +1 `N` / +100 kb `N` invariance, `--gcode` validation (including `12`), all 6 adversarial body stubs, default universal with RNA GTF + spliced protein GFF3 evidence, `--universal-hook` vs `--universal-plan`/`--universal-apply` byte-for-byte parity (including `termination_reason == "no_raw_genes"` on empty APPLY), 0 orphaned child processes on `KeyboardInterrupt`, and 1-based evidence coordinates verified to boost target gene scores.

### Changed
- **Blind unseen-genus sealed evaluation (`gen_2` Slot 2, 16 genomes, 526.9 Mb, 64,326 loci, 0 overlap):** Sweeps v1.5.0 16/0/0 on Exon F1 (+2.48 pp to **78.98%**), Intron F1 (+1.99 pp to **82.72%**), Complete Gene F1 (+5.35 pp to **46.44%**), and same-container 8t CPU wall time (**1.57x faster**, 562.4 to 358.5 s; whole-tree RSS 3.59 to 3.51 GiB, per-proc 2.72 to 2.69 GiB). Beats H100 Helixer 0.3.8 on **5/5** accuracy metrics (4/5 95% CI > 0: Exon +5.00 [+1.80, +8.78], Intron +6.77 [+3.04, +11.34], Gene +6.25 [+0.43, +11.77], CDS Ov50 +2.60 [+0.73, +4.44]; Nt +0.44 [−1.38, +2.24]), winning 16/20 per-clade metrics (5/5 vertebrates, 5/5 invertebrates, 5/5 fungi, land-plant Intron +0.37 while still trailing Helixer on CDS Ov50 −0.71, Exon −1.65, Nt −3.73, and Gene −7.03 after +5.82/+11.07 exon/gene gains over v1.5.0). Passes all 25 sealed null runs with **0** false genes across all 11/11 Markov-1 runs (including 10 Mb and 160 Mb embedded spikes; real-contig turnover 4.8%–18.3%) and **0** invariance/repeat flips.
- **9-genome open eukaryotic mean:** 76.15 / 49.43 (v1.5.0) to **78.69 / 55.17** (+2.54 exon / +5.74 gene F1; all 9/9 improved; +3.15 / +5.85 over Helixer 0.3.8; open-vs-sealed generalization gap |z| <= 0.31).
- **Held-out validation and non-eukaryote gains:** All 5 `val_decoded` genomes improve (+1.7 to +7.5 pp exon / +1.5 to +12.0 pp gene); *S. cerevisiae* 86.39 / 87.93 to 88.00 / 89.34; *E. coli* 88.22 to 89.13; *M. pneumoniae* (code 4) 75.11 to 80.40; phage T4 85.61 to 85.88; *T. gondii* 73.68 / 34.67 to 75.22 / 37.69; *L. major* 72.84 to 74.80.
- **Appended background stability:** 5 / 50 / 160 Mb Markov-1 extra calls drop 2 / 13 / 30 to 0 / 1 / 3 (host Jaccard 0.958 / 0.899 / 0.863).
- **Trade-offs (all reported openly):** Under convex `l_cds = w_body / tau_ar1`, low neural agreement on reversed-DNA EM pseudo-genes (`w_body = 0.076`) smoothly falls back toward `ab-initio`, raising `reversed_5mb` 448 to 2,574 (vs `ab-initio` 3,213) and `reversed_yeast --gcode 1` 1,344 to 2,114 (auto refused: 0; 15 standalone open nulls excl. `reversed_yeast`: 2,974 to 5,208 auto, 3,718 to 6,015 `--gcode 1`). Additional trades occur on `CGGCAG_div50` (929 to 1,229), `CAG_div50` (1,190 to 1,224), `GAA_div30/50 --gcode 1` (381/363 to 411/396), `hg38_pseudogenes` (55 to 56), `fgram_with_null_spikes` (1 to 2, both `SPIKE_CGGCAG_div30_500kb`; 0 on the other 5 spikes), 5-seed flip share (*E. coli* 0.00048 to 0.00146, *F. graminearum* 0.00143 to 0.00778), *S. acidocaldarius* (81.95 to 81.27), *M. florum* (95.12 to 94.80), small-genome whole-tree peak RSS (*E. coli* +30.4%, *S. cerevisiae* +13.2%), small shifts on `ab-initio` 9-genome mean (59.46 / 28.40 to 59.18 / 28.33; *P. tetraurelia* 70.98 / 46.83 to 70.81 / 46.62), and `ab-initio` nulls/appends (15 standalone nulls drop 7,118 to 6,594 overall while `reversed_5mb` rises 3,045 to 3,213 and `append_5/50mb` rise 51/337 to 67/367, `host_J` 0.850/0.743 to 0.847/0.733). On sealed `gen_2`, specificity gains are paired with lower overall sensitivity on Nt Sn (−1.20 pp, 91.41 to 90.21%) and CDS Ov50 Sn (−2.57 pp, 90.05 to 87.48%), and small fungal-clade F1 dips vs v1.5.0 (Nt F1 −0.21 pp, CDS Ov50 F1 −0.43 pp). Default nucleotide F1 dips up to −0.97 pp on a subset of secondary open targets (e.g., *M. pneumoniae*, phage T4, *Rhizophagus*), and unpaired single-run chicken/poplar 16t wall times show host variance (paired 8t runs speed up 1.29x–1.46x). Five-seed vertebrate gene-structure flip share remains ~26%–30% (chicken chr10 30.0% vs 30.4% in v1.5.0; exon F1 spread 84.9–85.3).

## v1.5.0 (2026-12-21)

### Added
- **Universal neural model as default (`pip install scansion`):** Makes the SHA-256-verified 1.54 MB quantized INT8 ONNX model (`src/scansion/models/universal_v1_int8.onnx`, trained on 426 RefSeq genomes with 16 validation genomes across 13 families held out strictly disjoint) the default `model="universal"` path with `onnxruntime>=1.16` as a core dependency (keeping `[universal]` extra for backwards compatibility). Pass `--model ab-initio` as a temporary training-free fallback for genetic code 6 ciliates or fast zero-neural runs (sequence-only runs remain byte-identical to v1.4.5).
- **Model-declared genetic-code domain (`supported_genetic_codes: [1, 4, 11, 12]`):** Refuses genetic code 6 loudly (`ValueError` / CLI exit 2, writing no output GFF3 file — including on 0-coding-signal inputs when `--gcode 6` is requested) with an actionable `--model ab-initio` message because 0 Table-6 genomes were in training (verified on *P. tetraurelia* `ab-initio` 70.98 / 46.83 and *T. thermophila* `ab-initio` 74.49 / 47.70).
- **Self-calibrated out-of-fold fusion (`src/scansion/universal.py`):** Fits 2-fold out-of-fold BIC-gated blending weights separately for donors (`w_donor`), acceptors (`w_acceptor`), same-ORF starts (`w_start`), and frame-specific CDS body log-odds (`log(P(f_k)/(P(IG)+P(Intron)))`), so constant, white-noise, smooth AR(1), sign-flipped, and frame-rotated body tracks abstain cleanly to exact `ab-initio` output. Estimates `1 / tau_ar1` over both `+` and `-` strands of merged EM gene intervals via exact 1-pass streaming float64 sufficient statistics (abstaining if `< 512` pairs or zero variance) and records calibration fields on `AnnotationResult.universal_diagnostics` and CLI `--diag-json`.
- **Streaming low-memory I/O & OpenMP error handling:** Uses lazy raw-bytes FASTA streaming (matching `scansion-core` for `U`/`u` encoding, bare `>`, whitespace headers, headerless sequences, CR/LF endings, and 1-to-1 non-ASCII-to-`N` mapping), 64-kb tile-parallel ONNX execution (`intra_op=1`, exact `1t == Nt` determinism), 4-MiB tiled base-site dumping, POSIX `pread` (`EINTR` retry, `_WIN32` mutex + `_fseeki64` shim), temp-staged GFF3/diagnostic output published only on success, and OpenMP `try/catch` propagation so truncated or missing tracks fail cleanly (exit 1).
- **Permanent regression & adversarial test suite (`tests/test_v150_universal.py`):** Covers default `universal` execution, zero `onnxruntime` import in `--model ab-initio`, loud refusal (with no output GFF3 written) when `onnxruntime` is missing or genetic code 6 is detected/requested (including on 0-coding-signal input), SHA-256 tamper rejection, streaming lag-3 parity, undefined-`tau` abstention, `T -> U` and FASTA edge-case parity, multi-threaded missing-track clean exit 1, exact `1t == 2t` and RC/order symmetry (`symdiff = 0`), and clean abstention on spliced constant-zero, white-noise, and smooth AR(1) tracks (`104 passed, 1 skipped`).

### Fixed
- **Locus-scoped GTF/GFF3 evidence grouping (PR #10, thanks `@kvnloo`):** Scoped transcript and CDS grouping by contig and strand and matched exact attribute keys (`tests/test_evidence_locus_and_attrs.py`).

### Benchmarks & Known Caveats (`45c7186b`/`ec17067a`, whole-GRCh38 run on `34ed8b5c`)
- **Blind unseen-genus sealed evaluation (`gen_2`, 16 genomes, 526.9 Mb, 64,326 RefSeq loci, 0 overlap):** Sweeps v1.4.5 16/0/0 on all 5 accuracy metrics (Nt 75.97 to 86.83%, Exon 59.62 to 76.50%, Intron 65.51 to 80.74%, Gene 21.77 to 41.08%, CDS Ov50 70.86 to 84.41%; 0 code-6 refusals, 0 internal stops across 66,420 genes) and beats H100-GPU Helixer 0.3.8 on 4 of 5 accuracy metrics on 8 CPU threads (Intron +4.78 pp, 95% CI +0.57 to +9.77; Exon +2.52 pp; Gene +0.89 pp; CDS Ov50 +0.48 pp; Nt −1.04 pp) at 2.69 GiB peak RSS (vs 6.47 GiB Helixer, 16/0/0; 620.3 s CPU-8 vs 51.6 s v1.4.5 / 137.2 s Helixer H100 / 220.4 s AUGUSTUS 16w). Wins 4/5 vertebrate, 5/5 invertebrate (+10.1 exon / +11.4 gene), and 5/5 fungal metrics (+5.2 exon / +6.2 gene); land plants gain +18.3 to +27.2 pp over v1.4.5 while trailing Helixer (−7.5 exon / −18.1 gene). Sealed shuffle/RC/repeat/standalone Markov-1 nulls call 0 FPs; embedded spikes drop 34 to 1 (10 Mb) and 144 to 2 (160 Mb; real-contig exact-CDS turnover 5.2%–25.2%).
- **Open eukaryotic 9-genome development mean (`45c7186b`):** 59.46 / 28.40 (`ab-initio`) to **76.15 / 49.43** (`universal`, +16.69 / +21.03 pp; 5/9 wins exon and 4/9 wins gene vs Helixer 0.3.8 at 75.54 / 49.32; 8 non-maize mean 77.94 / 51.07 vs 75.79 / 48.71). All 5 held-out validation genomes improve (`val_petromyzon` 45.15/2.75 to 75.72/20.28, `val_peromyscus` 64.78/8.92 to 83.79/32.33, `val_vanessa` 59.52/24.62 to 77.98/39.84, `val_selaginella` 67.84/30.98 to 75.95/45.96, `val_rhizophagus` 58.06/34.61 to 62.79/40.62); *S. cerevisiae* 81.06/83.75 to 86.39/87.93.
- **Open nulls, append stability, and scale:** Standalone open-pack nulls drop 58.2% auto (7,118 to 2,974, counting 2 refused code-6 nulls emitting 0 output) and 47.8% (to 3,718) running every null via `--gcode 1` (reversed yeast 13,007 to refused / 1,344 under `--gcode 1`; *F. graminearum* spike-ins 31 to 1; `CAG_div30` 22 to 24; `GAA_div30` under `--gcode 1` 152 to 381). Appended 5 / 50 / 160 Mb host-gene Jaccard rises 0.850 / 0.743 / 0.658 to 0.959 / 0.889 / 0.844 (extra false genes 51 / 337 / 538 to 2 / 13 / 30). 250-Mb GRCh38 chr1 peak RSS is 7.34 GiB (16t vs 6.78 GiB `ab-initio` on `45c7186b`); whole 3.09 Gb GRCh38.p14 (measured on pre-split commit `34ed8b5c`, pooled splice weight, identical streaming I/O) calls 19,228 genes in 114.2 min on 32 CPU threads (7.24 GiB Python / 19.65 GiB peak RSS).
- **Trade-offs & open cliffs:** Symmetric Stage-3 shuffled decoys drop ~140x, making the fixed 2.5-nat floor (`coding_nats >= 4.0`) operative on 18/27 real open targets. Universal mode runs ~8.9x slower than `ab-initio` on 16 CPU threads (up to 18.8x on *T. gondii*), uses ~10 B/bp `$TMPDIR` scratch (up to ~21–23 B/bp on < 10 Mb genomes), and dips on Table-4 *M. florum* (95.82/95.96 to 95.12/95.25), Table-4 *M. pneumoniae* (77.06 to 75.11), phage T4 (86.51/87.97 to 85.61/87.07), `CAG_div30` (22 to 24), and `GAA_div30` under `--gcode 1` (152 to 381). **7** open constant-cliff rows remain (5 from 1.4.x + `EM_TARGET_TILES = 32` + `2.5`-nat score floor in `engine.hpp`).

## v1.4.5 (2026-12-20)

### Fixed
- **Exact whole-assembly reverse-complement and contig-order invariance (1.0000 Jaccard, 0 differing genes):**
  - *Layer 1 (algorithmic symmetry refinements):* `physics.hpp::assign_global_gc_bins()` samples GC windows on a centered stride (symmetric to within 1 bp under floor division); `engine.hpp::build_all_tasks()` and `build_probe_folds()` partition contigs into equal-width tiles/slices (within 1 bp); stratified EM uses exact mirror-midpoint tile indexing `((2 * k + 1) * n_pairs) / (2 * keep_pairs)`; and `resolve_antisense_shadows()` / `deduplicate_seam_overlaps()` use strict zero-tolerance total-order tie-breakers. Without canonicalization (Layer 1 alone), reverse-complement Jaccard moves from 0.2903 to 0.7504 on *Z. mays* chr10 (exon F1 38.99 vs 38.50) and 0.9210 to 0.9422 on *F. graminearum* (exon F1 64.67 vs 64.38), stays 0.9973 on *E. coli*, and decreases from 0.9935 to 0.9762 on *S. cerevisiae*.
  - *Layer 2 (exact input canonicalization):* `engine.hpp::run_scansion()` canonicalizes each contig to `min_lex(seq, revcomp(seq))` (swapping `ev_plus <-> ev_minus` in strand space for `--rna` 5-column 1-based junction TSV / STAR / GTF and `--proteins` BLAST6 / GFF3 tracks) and orders contigs by content (`length DESC, dual FNV-1a hash ASC, bytes ASC, name ASC`), restoring original coordinates and contig order before returning.
  - Across six whole genomes (*E. coli* K-12, *S. cerevisiae*, *F. graminearum*, *Z. mays* chr10, *U. maydis*, and *L. major*), both reverse-complement and contig-order exact-gene Jaccard reach 1.0000 (0 differing genes). Residual inner-step orientation sensitivity remains if a single terminal base edit flips a contig's canonical orientation (11 genes on *E. coli*, 94 on *S. cerevisiae*; ~5%–6% borderline calls on *F. graminearum* even without flipping); removing that inner-step residual is targeted for `v1.5.0`.
- **Memory & timing notes:** 5-run interleaved wall times improve on *E. coli* (4.83 to 4.13 s), *F. graminearum* (37.90 to 36.96 s, −505 MB peak RSS), and *Z. mays* chr10 (77.81 to 76.73 s); content-ordered decoding increases peak RSS on *S. cerevisiae* (1282.2 to 1595.1 MB, +24%) and single-run *L. major* (1512 to 1994 MB, +32%).
- **Permanent symmetry regression suite:** Added `tests/test_v145_symmetry.py` testing exact gene-set equality (zero tolerance) under reverse-complementation, contig reversal, mixed selective-RC plus permutation, a multi-slice heterogeneous-GC assembly that fails on v1.4.4 (43 differing genes, RC Jaccard 0.8562), active `--rna` 5-column 1-based junction TSV reverse-complementation, and active `--proteins` BLAST6 reverse-complementation (`93 passed, 1 skipped`).
- **Open constant-cliff count (`1.4.x` line):** 5 open constant-cliff rows remain (Stage-1 OOF splicing gate in `engine.hpp`, 3-state CGI/HGC HMM KL gate in `coding.hpp`, GC isochore bin step in `physics.hpp`, plus `SITE_BND_FLOOR = -3.0` and `POST_KEEP = 0.015` in `fb_mea.hpp`).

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
