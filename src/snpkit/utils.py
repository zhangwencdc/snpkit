"""Shared utilities: external-tool discovery, file-type detection, and
small subprocess / FASTA helpers used by every subcommand."""

from __future__ import annotations

import gzip
import os
import shlex
import shutil
import subprocess
import sys
from typing import Iterable, List, Optional, Tuple


# --------------------------------------------------------------------------
# External tool discovery
# --------------------------------------------------------------------------
def _env_override(name: str) -> Optional[str]:
    """Allow SNPKIT_MINIMAP2=/path style overrides via environment."""
    return os.environ.get(f"SNPKIT_{name.upper()}")


def find_tool(name: str, explicit: Optional[str] = None) -> str:
    """Return a usable path for *name*.

    Resolution order: explicit CLI argument -> ``SNPKIT_<NAME>`` env var ->
    ``PATH`` lookup.  Exits the program if the tool cannot be found.
    """
    if explicit:
        if not os.path.exists(explicit) and shutil.which(explicit) is None:
            sys.exit(f"[snpkit] tool not found: {explicit}")
        return explicit
    env = _env_override(name)
    if env:
        if not os.path.exists(env) and shutil.which(env) is None:
            sys.exit(f"[snpkit] tool not found from env SNPKIT_{name.upper()}: {env}")
        return env
    found = shutil.which(name)
    if found is None:
        sys.exit(
            f"[snpkit] required external tool '{name}' not found in PATH.\n"
            f"         Install it (e.g. conda install -c bioconda {name}) or pass "
            f"--{name} / set SNPKIT_{name.upper()}."
        )
    return found


# --------------------------------------------------------------------------
# File-type detection
# --------------------------------------------------------------------------
GENOME_SUFFIXES = (".fa", ".fasta", ".fna", ".fas")
READ_SUFFIXES = (".fq", ".fastq")
BAM_SUFFIXES = (".bam",)


def detect_ftype(path: str) -> str:
    """Classify an input file.

    Returns one of ``"genome"`` (assembly FASTA), ``"reads"`` (raw FASTQ),
    ``"bam"`` (alignment), or ``"unknown"``.
    """
    low = path.lower()
    if low.endswith(BAM_SUFFIXES):
        return "bam"
    if low.endswith(GENOME_SUFFIXES) or low.endswith(tuple(s + ".gz" for s in GENOME_SUFFIXES)):
        return "genome"
    if low.endswith(READ_SUFFIXES) or low.endswith(tuple(s + ".gz" for s in READ_SUFFIXES)):
        return "reads"
    return "unknown"


def is_gzipped(path: str) -> bool:
    return path.lower().endswith(".gz")


# --------------------------------------------------------------------------
# Subprocess helpers
# --------------------------------------------------------------------------
def run(cmd: List[str], check: bool = True, **kw) -> subprocess.CompletedProcess:
    """Run *cmd* (list of args); on failure print the command and stderr."""
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, **kw)
    except FileNotFoundError as exc:
        sys.exit(f"[snpkit] command not found: {exc}")
    if check and proc.returncode != 0:
        sys.exit(
            f"[snpkit] command failed (exit {proc.returncode}):\n"
            f"  {' '.join(shlex.quote(c) for c in cmd)}\n"
            f"{proc.stderr.strip()}"
        )
    return proc


def open_maybe_gzip(path: str):
    """Open a text file, transparently decompressing ``.gz`` files."""
    return gzip.open(path, "rt") if is_gzipped(path) else open(path, "rt")


def read_list_file(path: str) -> List[str]:
    """Read a file-list (one path per line, ``#`` comments ignored)."""
    out: List[str] = []
    with open_maybe_gzip(path) as fh:
        for line in fh:
            line = line.strip()
            if line and not line.startswith("#"):
                out.append(line)
    return out


# --------------------------------------------------------------------------
# Input expansion: support both explicit files and a --list file
# --------------------------------------------------------------------------
def expand_inputs(paths: Iterable[str], list_files: Iterable[str]) -> List[str]:
    """Expand a mix of file paths and ``--list`` files into a flat list."""
    inputs: List[str] = []
    for p in paths:
        if p and os.path.exists(p) and detect_ftype(p) == "unknown" and not is_gzipped(p):
            # Possibly a list file that does not have a recognizable suffix.
            try:
                first = open(p, "rt").readline()
            except Exception:
                first = ""
            if first.strip().startswith("#") or (first.strip() and not first.strip().startswith(">")):
                # Heuristic: a list file. Still ambiguous; rely on --list flag
                # for explicit list files. Here we treat unrecognized non-gzip
                # text as a single input only when --list was not meant.
                pass
        inputs.append(p)
    for lf in list_files:
        inputs.extend(read_list_file(lf))
    # de-duplicate while preserving order
    seen, ordered = set(), []
    for i in inputs:
        if i not in seen:
            seen.add(i)
            ordered.append(i)
    return ordered


# --------------------------------------------------------------------------
# Misc
# --------------------------------------------------------------------------
def ensure_index(ref: str, samtools: str) -> None:
    """``samtools faidx`` the reference if an ``.fai`` is missing."""
    if not os.path.exists(ref + ".fai"):
        run([samtools, "faidx", ref])


def parse_region(token: str) -> Tuple[str, int, Optional[int]]:
    """Parse ``chr:pos`` or ``chr:start-end`` into (chrom, start, end|None)."""
    if ":" not in token:
        raise ValueError(f"invalid position '{token}', expected chr:pos or chr:start-end")
    chrom, rest = token.split(":", 1)
    if "-" in rest:
        a, b = rest.split("-", 1)
        return chrom, int(a), int(b)
    return chrom, int(rest), None


def base_name(path: str) -> str:
    """Human-friendly sample name derived from a file path."""
    b = os.path.basename(path)
    for suf in (".fastq.gz", ".fq.gz", ".fasta.gz", ".fa.gz", ".fna.gz",
                ".fastq", ".fq", ".fasta", ".fa", ".fna", ".bam"):
        if b.lower().endswith(suf):
            return b[: -len(suf)]
    return os.path.splitext(b)[0]
