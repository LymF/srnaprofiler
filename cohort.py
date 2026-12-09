"""Several libraries on one chromosome: load, collapse, average, unite.

A group's libraries become one average in which each library weighs the same:
an alignment of library i weighs (1/NH) * M / (n * T_i), with T_i its weighted
library size, M the mean T_i of the group and n the number of libraries. The
existing locus caller then runs on that average as on a single library.
"""
import pysam

from samio import Aln, read_region_handle


def load_collapsed(bam, chrom, xm_as_nh):
    """One Aln per distinct (pos, strand, seq, nh) on `chrom`, `scale` = how
    many alignment lines it stands for. [] when the BAM lacks the chromosome.

    `xm_as_nh` is this library's own NH convention (bowtie1 or not).
    """
    with pysam.AlignmentFile(bam, "rb") as fh:
        if chrom not in fh.references:
            return []
        counts = {}
        for a in read_region_handle(fh, chrom, xm_as_nh=xm_as_nh):
            key = (a.pos, a.strand, a.seq, a.nh)
            counts[key] = counts.get(key, 0) + 1
    return [Aln(chrom, pos, strand, seq, nh, float(k))
            for (pos, strand, seq, nh), k in counts.items()]


def average(libraries, sizes):
    """Pool a group's libraries into its average.

    Returns (alignments sorted by position, stable in sheet order; M). With one
    library the scales are returned untouched, so it is exactly that library.
    """
    n = len(libraries)
    if n == 0:
        return [], 0.0
    m = sum(sizes) / n
    if n == 1:
        return sorted(libraries[0], key=lambda a: a.pos), sizes[0]
    pooled = []
    for alns, t in zip(libraries, sizes):
        denom = n * t
        # scale * M first, then the division: exact whenever the true value is
        # representable, so equal-RPM inputs give equal weights.
        pooled.extend(a._replace(scale=a.scale * m / denom) for a in alns)
    pooled.sort(key=lambda a: a.pos)
    return pooled, m


def union_intervals(per_group):
    """Merge intervals from every group that strictly overlap (touching ones
    stay apart). Returns sorted (chrom, start, end, merged_from), merged_from
    being how many input intervals formed each one.
    """
    allv = sorted(iv for group in per_group for iv in group)
    out = []
    for chrom, s, e in allv:
        if out and out[-1][0] == chrom and s < out[-1][2]:
            c, cs, ce, k = out[-1]
            out[-1] = (c, cs, max(ce, e), k + 1)
        else:
            out.append((chrom, s, e, 1))
    return out
