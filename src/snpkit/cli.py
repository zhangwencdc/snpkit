"""snpkit command-line interface.

Four subcommands:

* ``shared-snp`` - SNPs present in every strain and differing from reference
* ``depth``      - per-contig coverage plots (+ windowed depth tables)
* ``snp-status`` - type a SNP list across strains (read-count annotations)
* ``extract``    - pull reads mapped at specified reference positions

Common options: ``-r/--ref`` (reference FASTA), ``-i/--input`` (one or more
genome FASTA / raw FASTQ / BAM files), ``--list`` (file listing inputs, one per
line), and tool overrides ``--minimap2`` / ``--samtools`` (or the
``SNPKIT_MINIMAP2`` / ``SNPKIT_SAMTOOLS`` environment variables).
"""

from __future__ import annotations

import argparse
import os
import sys
from typing import List

from . import __version__
from .utils import expand_inputs, parse_region


def _add_common(p: argparse.ArgumentParser) -> None:
    p.add_argument("-r", "--ref", required=True, help="Reference genome (FASTA)")
    p.add_argument("-i", "--input", action="append", default=[], nargs="+",
                   metavar="FILE", help="Input file(s): genome FASTA, raw FASTQ, or BAM. "
                   "Repeatable; multiple files may be given per flag.")
    p.add_argument("--list", action="append", default=[], metavar="FILE",
                   help="File listing input paths (one per line). Repeatable.")
    p.add_argument("--preset", default=None,
                   help="minimap2 preset (default: asm5 for assemblies, sr for reads)")
    p.add_argument("-t", "--threads", type=int, default=4)
    p.add_argument("--workdir", default=None, help="Directory for intermediate BAMs")
    p.add_argument("--minimap2", default=None, help="Path to minimap2")
    p.add_argument("--samtools", default=None, help="Path to samtools")


def _collect_inputs(args) -> List[str]:
    flat: List[str] = []
    for grp in args.input:
        flat.extend(grp)
    return expand_inputs(flat, args.list)


def _position(token: str, parser: argparse.ArgumentParser):
    """Parse chr:pos (or chr:start-end with a warning)."""
    try:
        chrom, start, end = parse_region(token)
    except (ValueError, TypeError) as exc:
        parser.error(str(exc))
    if end is not None:
        print(f"[snpkit] WARNING: range {token} not supported; extracting at {chrom}:{start}",
              file=sys.stderr)
    return chrom, start


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="snpkit",
        description="Portable core-genome SNP analysis toolkit.")
    parser.add_argument("--version", action="version", version=f"snpkit {__version__}")
    sub = parser.add_subparsers(dest="cmd", required=True)

    # ---- shared-snp -----------------------------------------------------
    p = sub.add_parser("shared-snp", help="Find SNPs shared by all strains vs reference")
    _add_common(p)
    p.add_argument("-o", "--out", required=True, help="Output TSV path")
    p.add_argument("--min-bq", type=int, default=13, help="Min base quality (default 13)")
    p.add_argument("--min-depth", type=int, default=1, help="Min depth to call (default 1)")
    p.add_argument("--min-frac", type=float, default=0.8, help="Min allele fraction (default 0.8)")
    p.add_argument("--min-support", type=int, default=1, help="Min supporting reads (default 1)")
    p.add_argument("--with-counts", action="store_true", help="Append read depth to alleles")

    # ---- depth ----------------------------------------------------------
    p = sub.add_parser("depth", help="Coverage/depth plots per contig")
    _add_common(p)
    p.add_argument("-o", "--out-dir", required=True, help="Output directory")
    p.add_argument("--log", action="store_true", help="Log-scale y-axis")
    p.add_argument("--ymax", type=float, default=None, help="Truncate y-axis at this depth")
    p.add_argument("--window", type=int, default=100, help="Depth-table window size (default 100)")
    p.add_argument("--max-points", type=int, default=3000, help="Max plotted points per contig")
    p.add_argument("--format", default="svg", choices=["svg", "png", "pdf"],
                   help="Figure format (default svg)")

    # ---- snp-status -----------------------------------------------------
    p = sub.add_parser("snp-status", help="Type a SNP list across strains")
    _add_common(p)
    p.add_argument("-s", "--snp", required=True, help="SNP list TSV (CHROM,POS,REF[,ALT])")
    p.add_argument("-o", "--out", required=True, help="Output status TSV")
    p.add_argument("--stats", default=None, help="Statistics TSV (default <out>.stats.tsv)")
    p.add_argument("--min-bq", type=int, default=13, help="Min base quality (default 13)")

    # ---- extract --------------------------------------------------------
    p = sub.add_parser("extract", help="Extract reads at specified reference positions")
    _add_common(p)
    p.add_argument("-p", "--pos", action="append", default=[], metavar="CHR:POS",
                   help="Position chr:pos (single base). Repeatable.")
    p.add_argument("--pos-file", default=None, help="File with one chr:pos per line")
    p.add_argument("-o", "--out-dir", required=True, help="Output directory")
    p.add_argument("--min-bq", type=int, default=13, help="Min base quality filter (default 13)")
    p.add_argument("--all-reads", action="store_true",
                   help="Include all overlapping reads (ignore quality filter)")
    return parser


def main(argv: List[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    inputs = _collect_inputs(args)
    if not inputs:
        parser.error("at least one -i/--input file or --list file is required")

    if args.cmd == "shared-snp":
        from .shared_snp import run_shared_snp
        run_shared_snp(args.ref, inputs, args.out, min_bq=args.min_bq,
                       min_depth=args.min_depth, min_frac=args.min_frac,
                       min_support=args.min_support, threads=args.threads,
                       workdir=args.workdir, with_counts=args.with_counts,
                       preset=args.preset, minimap2=args.minimap2, samtools=args.samtools)

    elif args.cmd == "depth":
        from .depth import run_depth
        run_depth(args.ref, inputs, args.out_dir, log=args.log, ymax=args.ymax,
                  window=args.window, max_points=args.max_points, fmt=args.format,
                  threads=args.threads, workdir=args.workdir, preset=args.preset,
                  minimap2=args.minimap2, samtools=args.samtools)

    elif args.cmd == "snp-status":
        from .snp_status import run_snp_status
        run_snp_status(args.ref, args.snp, inputs, args.out, stats_tsv=args.stats,
                       min_bq=args.min_bq, threads=args.threads, workdir=args.workdir,
                       preset=args.preset, minimap2=args.minimap2, samtools=args.samtools)

    elif args.cmd == "extract":
        from .extract import run_extract
        positions = []
        for tok in args.pos:
            positions.append(_position(tok, parser))
        if args.pos_file:
            try:
                with open(args.pos_file) as fh:
                    pos_lines = fh.readlines()
            except OSError as exc:
                parser.error(f"cannot read --pos-file {args.pos_file}: {exc}")
            for line in pos_lines:
                line = line.strip()
                if line and not line.startswith("#"):
                    positions.append(_position(line, parser))
        if not positions:
            parser.error("extract requires at least one -p/--pos or --pos-file")
        run_extract(args.ref, inputs, positions, args.out_dir, min_bq=args.min_bq,
                    all_reads=args.all_reads, threads=args.threads,
                    workdir=args.workdir, preset=args.preset,
                    minimap2=args.minimap2, samtools=args.samtools)

    else:  # pragma: no cover
        parser.error("unknown command")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
