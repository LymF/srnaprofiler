"""Structural-RNA reads removed at mapping, used as evidence about each locus.

`mapping --ncrna-db` drops the reads that match structural RNA before clustering
and aligns them apart to `<prefix>.ncrna_removed.bam`. Here each locus gets the
fraction of its read mass that was removed. It never changes the class and never
raises the confidence.
"""
import os

import pysam

from samio import prefers_xm_as_nh, read_region_handle

_DEFAULTS = {"max_fraction": 0.5, "nudge": 0.05}


def validate_ncrna_config(cfg):
    """The `ncrna` block of the config, completed with the defaults."""
    cfg = dict(cfg or {})
    unknown = sorted(set(cfg) - set(_DEFAULTS))
    if unknown:
        raise ValueError(f"config ncrna: unknown key(s) {', '.join(unknown)}")
    out = {**_DEFAULTS, **cfg}
    for key, value in out.items():
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not 0 <= value <= 1:
            raise ValueError(f"config ncrna.{key} must be a number from 0 to 1 (got {value!r})")
    return out


def check_ncrna_bam(path):
    """Fail before any heavy work, not after clustering."""
    if not os.path.exists(path) or not (os.path.exists(path + ".bai")
                                        or os.path.exists(path[:-4] + ".bai")):
        raise ValueError(f"--ncrna-bam: {path} must be a sorted BAM with its index (.bai), "
                         f"as written by `mapping --ncrna-db`")


def apply_ncrna(records, bam_path, cfg):
    """Fill `ncrna_fraction`; flag the loci above the limit. Returns how many were flagged.

    The mass is counted like the kept reads in `ClusterRecord.reads`: primary
    alignments overlapping the locus, each weighted 1/NH.
    """
    xm_as_nh = prefers_xm_as_nh(bam_path)
    flagged = 0
    with pysam.AlignmentFile(bam_path, "rb") as fh:
        contigs = set(fh.references)
        if records and not contigs & {r.chrom for r in records}:
            raise ValueError(f"--ncrna-bam: {bam_path} shares no contig with the loci; "
                             f"was it aligned to the same genome?")
        for r in records:
            removed = 0.0
            if r.chrom in contigs:
                removed = sum(1.0 / a.nh for a in
                              read_region_handle(fh, r.chrom, r.start, r.end, xm_as_nh))
            total = removed + r.reads
            r.ncrna_fraction = round(removed / total, 4) if total else 0.0
            if r.cls not in ("miRNA", "ambiguous") and r.ncrna_fraction > cfg["max_fraction"]:
                r.confidence = max(0.0, round(r.confidence - cfg["nudge"], 3))
                r.review = True
                flagged += 1
    return flagged
