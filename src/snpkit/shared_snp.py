"""Subcommand: shared-snp.

Discover SNPs that are present in *every* input strain and differ from the
reference genome.  Inputs may be genome assemblies (FASTA) or raw reads
(FASTQ); each is aligned to the reference and pileup'd with ``samtools
mpileup`` (see :mod:`snpkit.core`).  A position is reported when every strain
has a non-reference consensus allele at that position.
"""

from __future__ import annotations

import os
from typing import Dict, List, Optional, Tuple

from .align import align_all
from .core import _BASES, stream_mpileup
from .utils import base_name, detect_ftype, ensure_index, find_tool

# (chrom, pos) -> (called_base, depth)
VariantMap = Dict[Tuple[str, int], Tuple[str, int]]


def pileup_variants(
    bam: str, ref: str, *, min_bq: int = 13, min_depth: int = 1,
    min_frac: float = 0.8, min_support: int = 1, samtools: str,
) -> VariantMap:
    vm: VariantMap = {}
    for chrom, pos, refbase, depth, counts in stream_mpileup(bam, ref, min_bq, samtools):
        if depth is None or depth < min_depth:
            continue
        majors = [(b, counts.get(b, 0)) for b in _BASES if counts.get(b, 0) > 0
                  and b != refbase]
        if not majors:
            continue
        major, major_count = max(majors, key=lambda x: x[1])
        if major_count < min_support:
            continue
        if major_count / depth < min_frac:
            continue
        vm[(chrom, pos)] = (major, depth)
    return vm


def run_shared_snp(
    ref: str, inputs: List[str], out_tsv: str, *, min_bq: int = 13,
    min_depth: int = 1, min_frac: float = 0.8, min_support: int = 1,
    threads: int = 4, workdir: Optional[str] = None, with_counts: bool = False,
    preset: Optional[str] = None, minimap2: Optional[str] = None, samtools: Optional[str] = None,
) -> str:
    samtools = find_tool("samtools", samtools)
    ensure_index(ref, samtools)
    if workdir is None:
        workdir = os.path.join(os.path.dirname(os.path.abspath(out_tsv)), "_bams")
    bams = align_all(ref, inputs, workdir, preset=preset, threads=threads,
                     minimap2=minimap2, samtools=samtools)

    maps: List[Tuple[str, VariantMap]] = []
    for bam, inp in zip(bams, inputs):
        name = base_name(inp)
        mq = 0 if detect_ftype(inp) == "genome" else min_bq
        vm = pileup_variants(bam, ref, min_bq=mq, min_depth=min_depth,
                             min_frac=min_frac, min_support=min_support, samtools=samtools)
        maps.append((name, vm))

    if not maps:
        raise SystemExit("[snpkit] no inputs provided")
    shared = set(maps[0][1])
    for _, vm in maps[1:]:
        shared &= set(vm)
    shared = sorted(shared, key=lambda k: (k[0], k[1]))

    names = [m[0] for m in maps]
    os.makedirs(os.path.dirname(os.path.abspath(out_tsv)) or ".", exist_ok=True)
    import pysam
    fasta = pysam.FastaFile(ref)
    try:
        with open(out_tsv, "w") as fh:
            fh.write("CHROM\tPOS\tREF\t" + "\t".join(names) + "\tCONSENSUS_ALT\n")
            for (chrom, pos) in shared:
                rb = fasta.fetch(chrom, pos - 1, pos).upper()
                alleles = []
                for _, vm in maps:
                    base, depth = vm[(chrom, pos)]
                    alleles.append(f"{base}({depth})" if with_counts else base)
                consensus = alleles[0] if len({a.split("(")[0] for a in alleles}) == 1 else "*"
                fh.write(f"{chrom}\t{pos}\t{rb}\t" + "\t".join(alleles) + f"\t{consensus}\n")
    finally:
        fasta.close()

    print(f"[snpkit] shared-snp: {len(shared)} shared positions written to {out_tsv}")
    return out_tsv
