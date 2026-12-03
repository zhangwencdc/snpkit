"""Shared pileup engine used by shared-snp / snp-status / extract.

Everything is driven by ``samtools mpileup`` so the numbers are identical to
what a user gets running ``samtools mpileup`` by hand (and therefore
cross-checkable).  Defaults match the tool's canonical behaviour:

* ``-Q <min_bq>``  -- discard bases with base quality < min_bq
* orphans (anomalous read pairs) are discarded by default
* reads flagged UNMAP / SECONDARY / QCFAIL / DUP are excluded by default
* overlapping read pairs are de-duplicated by default

For genome-assembly inputs (no base qualities) ``min_bq`` is forced to 0.

Field layout of the mpileup text output is detected defensively (some
samtools builds insert a DEPTH column and ``--output-QNAME`` appends a read-name
column).
"""

from __future__ import annotations

import os
import subprocess
import tempfile
from collections import Counter
from typing import Dict, List, Optional, Tuple

_BASES = ("A", "C", "G", "T")


def _mpileup_cmd(ref: str, bam: str, min_bq: int, bed: Optional[str],
                 with_qnames: bool, samtools: str) -> List[str]:
    cmd = [samtools, "mpileup", "-f", ref, "-Q", str(min_bq)]
    if bed:
        cmd += ["-l", bed]
    if with_qnames:
        cmd += ["--output-QNAME"]
    cmd += [bam]
    return cmd


def decode_bases(bases: str) -> Counter:
    """Decode a mpileup bases string into a Counter of A/C/G/T/REF/IND/DEL."""
    c = Counter()
    i = 0
    n = len(bases)
    while i < n:
        ch = bases[i]
        if ch in ".,":
            c["REF"] += 1
            i += 1
        elif ch in "ACGTacgt":
            c[ch.upper()] += 1
            i += 1
        elif ch == "^":
            i += 2
        elif ch == "$":
            i += 1
        elif ch in "+-":
            j = i + 1
            num = ""
            while j < n and bases[j].isdigit():
                num += bases[j]
                j += 1
            i = j + int(num) if num else j
        elif ch == "*":
            c["DEL"] += 1
            i += 1
        elif ch in "Nn":
            c["N"] += 1
            i += 1
        else:
            i += 1
    return c


def base_qualities(bases: str, qual: str):
    """Yield (base_upper, phred) for each real base in a pileup column.

    Markup (``^``, ``$``, indel length/digits) and reference skips (``*``) are
    skipped; the ``qual`` string is walked in parallel so its characters line up
    with the real bases only.
    """
    bi, qi, n = 0, 0, len(bases)
    while bi < n:
        ch = bases[bi]
        if ch in ".,":
            yield ch.upper(), ord(qual[qi]) - 33 if qi < len(qual) else None
            bi += 1; qi += 1
        elif ch in "ACGTacgtNn":
            yield ch.upper(), ord(qual[qi]) - 33 if qi < len(qual) else None
            bi += 1; qi += 1
        elif ch == "^":
            bi += 2
        elif ch == "$":
            bi += 1
        elif ch in "+-":
            j = bi + 1; num = ""
            while j < n and bases[j].isdigit():
                num += bases[j]; j += 1
            bi = j + int(num) if num else j
        elif ch == "*":
            bi += 1
        else:
            bi += 1


def _split_line(line: str, with_qnames: bool):
    """Return (chrom, pos, ref, depth, bases, qual, qnames)."""
    f = line.rstrip("\n").split("\t")
    chrom, pos, ref = f[0], int(f[1]), f[2].upper()
    rest = f[3:]
    qnames = ""
    if with_qnames and rest:
        # QNAME column is appended last
        qnames = rest[-1]
        rest = rest[:-1]
    # Identify the bases column: the one containing pileup markup.
    bases = None
    for cand in rest:
        if set(cand) & set(".,acgtACGT^+-$*"):
            bases = cand
            break
    if bases is None:
        bases = rest[0] if rest else ""
    # depth: numeric field if present
    depth = None
    for cand in rest:
        if cand is not bases and cand.isdigit():
            depth = int(cand)
            break
    qual = rest[-1] if (rest and rest[-1] is not bases) else ""
    return chrom, pos, ref, depth, bases, qual, qnames


def pileup_at_positions(
    bam: str,
    ref: str,
    positions: List[Tuple[str, int]],
    min_bq: int,
    with_qnames: bool,
    samtools: str,
) -> Dict[Tuple[str, int], dict]:
    """Run mpileup over *positions* and return per-position info.

    Returns a dict keyed by (chrom, pos) whose values are dicts with keys:
    ``ref``, ``depth`` (int or None), ``counts`` (Counter of A/C/G/T/REF/...),
    and (if *with_qnames*) ``reads`` (list of read names).
    """
    bed_path = None
    if positions:
        with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as bf:
            for chrom, pos in positions:
                bf.write(f"{chrom}\t{pos - 1}\t{pos}\n")
            bed_path = bf.name
    try:
        cmd = _mpileup_cmd(ref, bam, min_bq, bed_path, with_qnames, samtools)
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"samtools mpileup failed: {proc.stderr.strip()}")
        out: Dict[Tuple[str, int], dict] = {}
        for line in proc.stdout.splitlines():
            if not line:
                continue
            chrom, pos, ref, depth, bases, qual, qnames = _split_line(line, with_qnames)
            counts = decode_bases(bases)
            rec = {"ref": ref, "depth": depth, "counts": counts, "bases": bases,
                   "qual": qual}
            if with_qnames:
                rec["reads"] = qnames.split(",") if qnames else []
            out[(chrom, pos)] = rec
    finally:
        if bed_path and os.path.exists(bed_path):
            os.remove(bed_path)
    return out


def stream_mpileup(bam: str, ref: str, min_bq: int, samtools: str):
    """Yield parsed (chrom, pos, ref, depth, counts) for every covered position."""
    cmd = _mpileup_cmd(ref, bam, min_bq, None, False, samtools)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    assert proc.stdout is not None
    for line in proc.stdout:
        if not line:
            continue
        chrom, pos, ref, depth, bases, qual, _ = _split_line(line, False)
        yield chrom, pos, ref, depth, decode_bases(bases)
    stderr = proc.stderr.read() if proc.stderr else ""
    proc.wait()
    if proc.returncode != 0:
        raise RuntimeError(f"samtools mpileup failed: {stderr.strip()}")
