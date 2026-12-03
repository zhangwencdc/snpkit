"""Subcommand: extract.

Extract the reads mapped at one or more specified reference positions (useful
for confirming a SNP / indel with raw evidence).  Inputs may be raw reads
(FASTQ, aligned on the fly) or pre-built BAMs.  A base-quality filter is applied
(``-Q``) so only reads whose base call at the target position passes are
extracted; this matches ``samtools mpileup`` semantics exactly.  Per-position
statistics are written to a TSV.

Reads are pulled from the BAM by the exact names reported by ``samtools mpileup
--output-QNAME``, so the number of extracted reads is identical to the read
count shown by :mod:`snpkit.snp_status`.
"""

from __future__ import annotations

import os
from typing import Dict, List, Optional, Tuple

import pysam

from .align import align_all
from .core import base_qualities, pileup_at_positions
from .utils import base_name, detect_ftype, ensure_index, find_tool, parse_region


def run_extract(
    ref: str, inputs: List[str], positions: List[Tuple[str, int]], out_dir: str, *,
    min_bq: int = 13, all_reads: bool = False, threads: int = 4,
    workdir: Optional[str] = None, preset: Optional[str] = None,
    minimap2: Optional[str] = None, samtools: Optional[str] = None,
) -> str:
    samtools = find_tool("samtools", samtools)
    ensure_index(ref, samtools)
    if workdir is None:
        workdir = os.path.join(out_dir, "_bams")
    bams = align_all(ref, inputs, workdir, preset=preset, threads=threads,
                     minimap2=minimap2, samtools=samtools)
    names = [base_name(i) for i in inputs]
    ftypes = [detect_ftype(i) for i in inputs]

    os.makedirs(out_dir, exist_ok=True)
    stats_path = os.path.join(out_dir, "extract_stats.tsv")
    with open(stats_path, "w") as fh:
        fh.write("Input\tCHROM\tPOS\tTotalReads\tA\tC\tG\tT\tN\tDel\t"
                 "PassingQB\tMeanQual\n")
        for bam_path, name, inp, ft in zip(bams, names, inputs, ftypes):
            mq = 0 if ft == "genome" else (0 if all_reads else min_bq)
            info = pileup_at_positions(bam_path, ref, positions, mq, True, samtools)
            sample_dir = os.path.join(out_dir, name)
            os.makedirs(sample_dir, exist_ok=True)
            bam = pysam.AlignmentFile(bam_path, "rb")
            try:
                for (chrom, pos) in positions:
                    rec = info.get((chrom, pos))
                    reads = rec["reads"] if rec else []
                    counts = rec["counts"] if rec else {}
                    bases = rec.get("bases", "") if rec else ""
                    qual = rec.get("qual", "") if rec else ""
                    # fetch read sequences by name from the BAM
                    wanted = set(reads)
                    seq_by_name: Dict[str, str] = {}
                    if wanted:
                        for r in bam.fetch(chrom, pos - 1, pos):
                            if r.query_name in wanted:
                                seq_by_name[r.query_name] = r.query_sequence
                    fasta_path = os.path.join(sample_dir, f"{chrom}_{pos}.fasta")
                    with open(fasta_path, "w") as ff:
                        for rn in reads:
                            seq = seq_by_name.get(rn)
                            if seq is None:
                                continue
                            ff.write(f">{rn}\n{seq}\n")
                    # statistics
                    depth = rec["depth"] if rec else 0
                    a = counts.get("A", 0); c = counts.get("C", 0)
                    g = counts.get("G", 0); t = counts.get("T", 0)
                    nn = counts.get("N", 0); dele = counts.get("DEL", 0)
                    mean_qual = ""
                    if rec and bases and qual:
                        qs = [q for _, q in base_qualities(bases, qual) if q is not None]
                        if qs:
                            mean_qual = f"{sum(qs) / len(qs):.1f}"
                    # PassingQB: reads that actually passed the -Q filter at this
                    # position (mpileup QNAME column), which can be < total depth.
                    fh.write(f"{name}\t{chrom}\t{pos}\t{depth}\t{a}\t{c}\t{g}\t{t}\t"
                             f"{nn}\t{dele}\t{len(reads)}\t{mean_qual}\n")
            finally:
                bam.close()

    print(f"[snpkit] extract: wrote read FASTA to {out_dir}/<sample>/ and stats to {stats_path}")
    return stats_path
