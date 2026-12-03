"""Subcommand: depth (coverage plotting).

For every strain (raw reads or genome, aligned to the reference) compute
per-base depth with ``samtools depth`` and draw one figure per contig (each
chromosome / plasmid gets its own plot; multiple strains are overlaid).  When
depth varies over a large dynamic range the y-axis can be shown on a log scale
or truncated with ``--ymax``.  Windowed depth tables are also written.
"""

from __future__ import annotations

import os
import sys
from typing import Dict, List, Optional, Tuple

from .align import align_all
from .utils import base_name, ensure_index, find_tool, run


def samtools_depth(bam: str, chrom: str, samtools: str) -> Dict[int, int]:
    """Return {1-based position: depth} for one contig (0-depth included)."""
    out = run([samtools, "depth", "-a", "-r", chrom, bam])
    depth: Dict[int, int] = {}
    for line in out.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 3:
            continue
        depth[int(f[1])] = int(f[2])
    return depth


def _binned(positions_depth: List[Tuple[int, int]], length: int, max_points: int):
    """Average depth into at most *max_points* bins. Returns (xs, ys)."""
    try:
        import numpy as np  # type: ignore
        have_np = True
    except Exception:
        have_np = False
    if have_np:
        arr = np.zeros(length, dtype=np.float32)
        for p, d in positions_depth:
            if 1 <= p <= length:
                arr[p - 1] = d
        if length <= max_points:
            xs = np.arange(1, length + 1)
            ys = arr
        else:
            bin_size = max(1, length // max_points)
            n_bins = length // bin_size
            xs = np.arange(bin_size // 2 + 1, n_bins * bin_size, bin_size)
            ys = arr[: n_bins * bin_size].reshape(n_bins, bin_size).mean(axis=1)
        return xs.tolist(), ys.tolist()
    # pure-python fallback
    if length <= max_points:
        arr = [0] * length
        for p, d in positions_depth:
            if 1 <= p <= length:
                arr[p - 1] = d
        return list(range(1, length + 1)), arr
    bin_size = max(1, length // max_points)
    n_bins = length // bin_size
    ys = [0.0] * n_bins
    cnt = [0] * n_bins
    for p, d in positions_depth:
        if 1 <= p <= length:
            b = (p - 1) // bin_size
            if b < n_bins:
                ys[b] += d
                cnt[b] += 1
    xs = [bin_size // 2 + 1 + b * bin_size for b in range(n_bins)]
    ys = [ys[b] / cnt[b] if cnt[b] else 0.0 for b in range(n_bins)]
    return xs, ys


def run_depth(
    ref: str,
    inputs: List[str],
    out_dir: str,
    *,
    log: bool = False,
    ymax: Optional[float] = None,
    window: int = 100,
    max_points: int = 3000,
    fmt: str = "svg",
    threads: int = 4,
    workdir: Optional[str] = None,
    preset: Optional[str] = None,
    minimap2: Optional[str] = None,
    samtools: Optional[str] = None,
) -> List[str]:
    """Draw coverage plots and write depth tables. Returns figure paths."""
    if ymax is not None and ymax <= 0:
        raise SystemExit("[snpkit] --ymax must be a positive number")
    samtools = find_tool("samtools", samtools)
    ensure_index(ref, samtools)
    if workdir is None:
        workdir = os.path.join(out_dir, "_bams")
    bams = align_all(ref, inputs, workdir, preset=preset, threads=threads,
                     minimap2=minimap2, samtools=samtools)
    names = [base_name(i) for i in inputs]

    import pysam
    fasta = pysam.FastaFile(ref)
    contigs = list(fasta.references)
    lengths = {c: fasta.get_reference_length(c) for c in contigs}
    fasta.close()

    os.makedirs(out_dir, exist_ok=True)
    figures: List[str] = []

    # collect per-strain per-contig depth once
    data: Dict[str, Dict[str, List[Tuple[int, int]]]] = {}
    for bam, name in zip(bams, names):
        data[name] = {}
        for chrom in contigs:
            data[name][chrom] = sorted(samtools_depth(bam, chrom, samtools).items())

    # per-contig figures (all strains overlaid)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        have_mpl = True
    except Exception as exc:  # pragma: no cover
        have_mpl = False
        print(f"[snpkit] WARNING: matplotlib unavailable ({exc}); skipping figures. "
              f"Install with: pip install snpkit[plot]", file=sys.stderr)

    for chrom in contigs:
        length = lengths[chrom]
        # decide log scale automatically if dynamic range is huge
        use_log = log
        if not log and ymax is None:
            flat = [d for name in names for (_, d) in data[name][chrom]]
            if flat:
                allmax = max(flat)
                med = sorted(flat)[len(flat) // 2] or 1
                if allmax / med > 200:
                    use_log = True
                    print(f"[snpkit] depth: {chrom} dynamic range large "
                          f"(max={allmax}, median={med}) -> using log scale")

        if have_mpl:
            plt.figure(figsize=(11, 4))
            for name in names:
                xs, ys = _binned(data[name][chrom], length, max_points)
                plt.plot(xs, ys, lw=0.4, label=name, alpha=0.85)
            plt.title(f"Depth — {chrom} (len={length:,} bp)")
            plt.xlabel("Reference position (bp)")
            plt.ylabel("Sequencing depth")
            if use_log:
                plt.yscale("log")
            if ymax is not None:
                # A log axis cannot start at zero.
                plt.ylim(0.1 if use_log else 0, ymax)
            plt.legend(fontsize=7, loc="upper right")
            plt.tight_layout()
            fig_path = os.path.join(out_dir, f"depth_{chrom}.{fmt}")
            plt.savefig(fig_path, dpi=120)
            plt.close()
            figures.append(fig_path)

        # windowed depth TSV per strain
        for name in names:
            tsv = os.path.join(out_dir, f"depth_{chrom}_{name}.tsv")
            with open(tsv, "w") as fh:
                fh.write("WIN_START\tWIN_END\tDEPTH\n")
                arr = [0] * length
                for p, d in data[name][chrom]:
                    if 1 <= p <= length:
                        arr[p - 1] = d
                for start in range(0, length, window):
                    end = min(start + window, length)
                    seg = arr[start:end]
                    if seg:
                        fh.write(f"{start + 1}\t{end}\t{sum(seg) / len(seg):.2f}\n")

    print(f"[snpkit] depth: figures -> {out_dir}/depth_<contig>.{fmt} "
          f"({'drawn' if have_mpl else 'skipped'})")
    print(f"[snpkit] depth: windowed tables -> {out_dir}/depth_<contig>_<sample>.tsv")
    return figures
