"""Subcommand: snp-status.

Given a reference, a SNP list (CHROM/POS/REF[/ALT]) and a set of strains
(genome FASTA or raw reads), report the allele observed at every SNP in every
strain.  For read data the annotation includes read counts, e.g.
``A26:C2`` means 26 reads of the reference base A and 2 reads of C.  A
separate statistics table reports per-strain coverage and match counts.

Counts are produced by ``samtools mpileup`` (see :mod:`snpkit.core`), so they are
identical to what you would obtain running mpileup by hand.
"""

from __future__ import annotations

import os
from typing import Dict, List, Optional, Tuple

from .align import align_all
from .core import _BASES, pileup_at_positions
from .utils import base_name, detect_ftype, ensure_index, find_tool, open_maybe_gzip


def annotate(counts: Dict[str, int], depth, ref: str, ftype: str) -> str:
    if not depth:
        return "."
    if ftype == "genome":
        major = max((b for b in _BASES if counts.get(b, 0) > 0),
                    key=lambda b: counts[b], default="N")
        return major
    ref_count = counts.get("REF", 0) + counts.get(ref, 0)  # '.'/'REF' decoded as REF
    parts = [f"{ref}{ref_count}"]
    for b in _BASES:
        if b != ref and counts.get(b, 0) > 0:
            parts.append(f"{b}{counts[b]}")
    return ":".join(parts)


def parse_snp_table(path: str) -> Tuple[List[dict], List[str]]:
    """Parse a SNP list. Returns (rows, header).

    Accepted columns: CHROM, POS, REF, ALT (case-insensitive). Extra columns
    are preserved. Both tab-delimited (TSV) and whitespace-delimited lists are
    accepted; a header is detected from the CHROM/POS/REF names.
    """
    rows: List[dict] = []
    with open_maybe_gzip(path) as fh:
        lines = [ln.rstrip("\n").rstrip("\r") for ln in fh if ln.strip()]
    if not lines:
        raise SystemExit("[snpkit] empty SNP list")
    sep = "\t" if "\t" in lines[0] else None  # None => split on any whitespace

    def fields(line: str) -> List[str]:
        return line.split("\t") if sep else line.split()

    header = fields(lines[0])
    low = [h.lower() for h in header]
    has_header = ("chrom" in low) and ("pos" in low) and ("ref" in low)
    if has_header:
        ci, pi, ri = low.index("chrom"), low.index("pos"), low.index("ref")
        ai = low.index("alt") if "alt" in low else None
        extra_idx = [i for i in range(len(header)) if i not in (ci, pi, ri, ai)]
        data_lines, header_out = lines[1:], header
    else:
        ci, pi, ri = 0, 1, 2
        ai = 3 if len(header) > 3 else None
        extra_idx = [i for i in range(len(header)) if i not in (ci, pi, ri, ai)]
        data_lines = lines
        header_out = ["CHROM", "POS", "REF"]
        if ai is not None:
            header_out.append("ALT")
        header_out.extend(header[i] for i in extra_idx)
    for ln in data_lines:
        f = fields(ln)
        if len(f) <= max(ci, pi, ri):
            raise SystemExit(f"[snpkit] malformed SNP row: {ln!r}")
        rows.append({
            "chrom": f[ci], "pos": int(f[pi]), "ref": f[ri].upper(),
            "alt": f[ai].upper() if (ai is not None and ai < len(f)) else None,
            "extra": [f[i] for i in extra_idx if i < len(f)],
        })
    return rows, header_out


def run_snp_status(
    ref: str, snp_tsv: str, inputs: List[str], out_tsv: str,
    stats_tsv: Optional[str] = None, *, min_bq: int = 13, threads: int = 4,
    workdir: Optional[str] = None, preset: Optional[str] = None,
    minimap2: Optional[str] = None, samtools: Optional[str] = None,
) -> Tuple[str, str]:
    samtools = find_tool("samtools", samtools)
    ensure_index(ref, samtools)
    rows, header_out = parse_snp_table(snp_tsv)
    if workdir is None:
        workdir = os.path.join(os.path.dirname(os.path.abspath(out_tsv)), "_bams")
    bams = align_all(ref, inputs, workdir, preset=preset, threads=threads,
                     minimap2=minimap2, samtools=samtools)
    names = [base_name(i) for i in inputs]
    ftypes = [detect_ftype(i) for i in inputs]

    extra_cols = [c for c in header_out if c.upper() not in ("CHROM", "POS", "REF", "ALT")]
    has_alt = any(c.upper() == "ALT" for c in header_out) or any(
        r["alt"] is not None for r in rows)
    status_header = (["CHROM", "POS", "REF"] + (["ALT"] if has_alt else [])
                     + extra_cols + names)

    acc = {n: {"total": len(rows), "covered": 0, "match_alt": 0,
               "match_ref": 0, "other": 0, "nocov": 0} for n in names}

    os.makedirs(os.path.dirname(os.path.abspath(out_tsv)) or ".", exist_ok=True)
    # One mpileup per strain covering ALL SNP positions (fast: index-jumps).
    all_positions = [(r["chrom"], r["pos"]) for r in rows]
    per_strain = {}
    for bam, n, ft in zip(bams, names, ftypes):
        mq = 0 if ft == "genome" else min_bq
        per_strain[n] = pileup_at_positions(bam, ref, all_positions, mq, False, samtools)

    with open(out_tsv, "w") as fh:
        fh.write("\t".join(status_header) + "\n")
        for rec in rows:
            chrom, pos, refbase, alt = rec["chrom"], rec["pos"], rec["ref"], rec["alt"]
            cell = []
            for n, ft in zip(names, ftypes):
                rec_i = per_strain[n].get((chrom, pos))
                if rec_i is None:
                    cell.append(".")
                    acc[n]["nocov"] += 1
                    continue
                counts, depth = rec_i["counts"], rec_i["depth"]
                cell.append(annotate(counts, depth, refbase, ft))
                s = acc[n]
                s["covered"] += 1
                major = max((b for b in _BASES if counts.get(b, 0) > 0),
                            key=lambda b: counts[b], default="N")
                if alt is not None:
                    if major == alt:
                        s["match_alt"] += 1
                    elif major == refbase:
                        s["match_ref"] += 1
                    else:
                        s["other"] += 1
                else:
                    if major == refbase:
                        s["match_ref"] += 1
                    else:
                        s["match_alt"] += 1
            prefix = [chrom, str(pos), refbase]
            if has_alt:
                prefix.append(alt or "")
            prefix.extend(rec["extra"])
            fh.write("\t".join(prefix + cell) + "\n")

    stats_path = stats_tsv or (os.path.splitext(out_tsv)[0] + ".stats.tsv")
    with open(stats_path, "w") as fh:
        fh.write("Strain\tType\tTotal_SNPs\tCovered\tMatch_ALT\tMatch_REF\t"
                 "Other\tNoCoverage\tMatch_ALT_pct\n")
        for n, ft in zip(names, ftypes):
            s = acc[n]
            pct = (100.0 * s["match_alt"] / s["total"]) if s["total"] else 0.0
            fh.write(f"{n}\t{ft}\t{s['total']}\t{s['covered']}\t{s['match_alt']}\t"
                     f"{s['match_ref']}\t{s['other']}\t{s['nocov']}\t{pct:.1f}\n")

    print(f"[snpkit] snp-status: {len(rows)} SNPs x {len(names)} strains -> {out_tsv}")
    print(f"[snpkit] snp-status: statistics -> {stats_path}")
    return out_tsv, stats_path
