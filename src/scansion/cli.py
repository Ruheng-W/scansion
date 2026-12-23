"""Command-line interface for SCANSION."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .api import annotate


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="scansion",
        description="SCANSION: Zero-retrain eukaryotic and prokaryotic gene predictor with zero tuning knobs.",
    )
    parser.add_argument("--version", action="version", version=f"scansion {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("predict", help="Predict genes from genomic FASTA with optional RNA/protein evidence.")
    p.add_argument("genome", type=Path, help="Input genome FASTA file.")
    p.add_argument("-o", "--output", type=Path, required=True, help="Output GFF3 file path.")
    p.add_argument("--gtf", type=Path, default=None, help="Optional output GTF file path.")
    p.add_argument("--faa", type=Path, default=None, help="Optional translated protein FASTA (.faa).")
    p.add_argument("--rna", type=Path, default=None, help="Optional RNA-seq GTF/GFF3 (e.g. WEFT) or junction TSV.")
    p.add_argument("--proteins", type=Path, default=None, help="Optional protein hits (PARALLAX BLAST6 TSV or spliced GFF3).")
    p.add_argument("--fdr", type=float, default=0.05, help="Shuffled-decoy cutoff in ab-initio mode (default: 0.05); in default universal mode selects base pseudo-labels while the fixed 2.5-nat floor is typically operative when decoys are rejected.")
    p.add_argument("-t", "--threads", type=int, default=0, help="OpenMP threads (default: all available cores).")
    p.add_argument("--gcode", default="auto", help="Genetic code table: auto (default), 1, 4, 6, or 11.")
    p.add_argument("--no-partial", action="store_true", help="Disable open partial-ORF calls at contig boundaries.")
    p.add_argument("--model", choices=("universal", "ab-initio"), default="universal",
                   help="Prediction model: universal (default, bundled 2.31 MB folded INT8 ONNX on CPU, automatic CUDA FP16 when onnxruntime-gpu is installed) or ab-initio (temporary training-free fallback for genetic code 6 or fast zero-neural runs).")
    p.add_argument("--diag-json", type=Path, default=None, help="Optional path to write diagnostic summary JSON.")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "predict":
        try:
            res = annotate(
            args.genome,
            args.output,
            rna=args.rna,
            proteins=args.proteins,
            output_gtf=args.gtf,
            output_proteins=args.faa,
            fdr=args.fdr,
            threads=args.threads,
            allow_partial=not args.no_partial,
            genetic_code=args.gcode,
            model=args.model,
            )
        except ValueError as exc:
            print(f"[SCANSION] Error: {exc}", file=sys.stderr)
            return 2
        d = res.diagnostics
        if args.diag_json is not None:
            out_d = dict(d.__dict__)
            if res.universal_diagnostics:
                out_d.update(res.universal_diagnostics)
            args.diag_json.write_text(json.dumps(out_d, indent=2), encoding="utf-8")
        print(
            f"[SCANSION] {d.n_genes_final} genes predicted on {d.total_bp:,} bp "
            f"(GC={100.0*d.mean_gc:.1f}%, splicing={'ON' if d.splicing_enabled else 'OFF'}, "
            f"RBS={'ON' if d.rbs_enabled else 'OFF'}, wall={d.wall_sec:.2f}s) -> {args.output}",
            file=sys.stderr,
        )
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
