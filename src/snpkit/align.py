"""Alignment of genome assemblies or raw reads to a reference genome.

Produces indexed BAM files via minimap2 + samtools.  BAM inputs are passed
through unchanged (so the extraction subcommand can reuse existing alignments).
"""

from __future__ import annotations

import os
import subprocess
from typing import List, Optional

from .utils import detect_ftype, find_tool, run


def align_input(
    ref: str,
    inp: str,
    out_bam: str,
    *,
    preset: Optional[str] = None,
    threads: int = 4,
    minimap2: Optional[str] = None,
    samtools: Optional[str] = None,
    quiet: bool = True,
) -> str:
    """Align *inp* to *ref*, writing an indexed BAM to *out_bam*.

    Returns the BAM path.  If *inp* is already a BAM it is returned unchanged
    (a symlink/copy is not created; callers must handle that).  *preset* forces
    the minimap2 preset; otherwise it is inferred (``asm5`` for assemblies,
    ``sr`` for short reads).
    """
    minimap2 = find_tool("minimap2", minimap2)
    samtools = find_tool("samtools", samtools)

    ftype = detect_ftype(inp)
    if ftype == "bam":
        if not os.path.exists(out_bam) or os.path.abspath(inp) != os.path.abspath(out_bam):
            # Ensure an index exists for the provided BAM.
            if not os.path.exists(inp + ".bai"):
                run([samtools, "index", inp])
        return inp

    if preset is None:
        preset = "asm5" if ftype == "genome" else "sr"

    # Reuse an existing indexed BAM when it is at least as new as both the
    # input and the reference. This makes interrupted / repeated runs cheap.
    if (os.path.exists(out_bam) and os.path.getsize(out_bam) > 0
            and os.path.exists(out_bam + ".bai")):
        try:
            newest_source = max(os.path.getmtime(inp), os.path.getmtime(ref))
            if os.path.getmtime(out_bam) >= newest_source:
                return out_bam
        except OSError:
            pass

    os.makedirs(os.path.dirname(out_bam) or ".", exist_ok=True)

    # Build the minimap2 -> samtools sort pipeline. minimap2 reads gzip-compressed
    # FASTA/FASTQ directly, so no external `gzip` binary is needed (portable on
    # Windows as well as Linux/macOS).
    mm = subprocess.Popen(
        [minimap2, "-ax", preset, "-t", str(threads), "--secondary=no", ref, inp],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    sort = subprocess.Popen(
        [samtools, "sort", "-@", str(threads), "-o", out_bam, "-"],
        stdin=mm.stdout,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
    )
    sort.communicate()
    if mm.stderr:
        mm.stderr.read()
    mm.wait()
    if mm.returncode != 0:
        raise RuntimeError(f"minimap2 failed for {inp} (exit {mm.returncode})")
    if sort.returncode != 0:
        raise RuntimeError(f"samtools sort failed for {inp}")
    run([samtools, "index", out_bam])
    return out_bam


def align_all(
    ref: str,
    inputs: List[str],
    workdir: str,
    *,
    preset: Optional[str] = None,
    threads: int = 4,
    minimap2: Optional[str] = None,
    samtools: Optional[str] = None,
) -> List[str]:
    """Align every input, returning a list of BAM paths (one per input)."""
    from .utils import base_name

    bams: List[str] = []
    for inp in inputs:
        out = os.path.join(workdir, base_name(inp) + ".bam")
        bams.append(align_input(ref, inp, out, preset=preset, threads=threads,
                                minimap2=minimap2, samtools=samtools))
    return bams
