"""Per-cluster feature extraction → ClusterRecord."""
import bisect
import math
from collections import Counter, defaultdict
from records import ClusterRecord
from samio import (read_alignments, read_region, reference_lengths, base_null,
                   weight)
from clustering import (call_islands, merge_compatible, carve_out,
                        profile_from_mass)
from signals import (offset_spectrum, pingpong_zscore, phase_test,
                     PHASE_WINDOW_CYCLES)
from evidence import (base_bias_score, strand_bias_score, strand_balance_score,
                      strand_bidirectional_score, effect_strength,
                      pingpong_score_empirical, score_from_p)

_COMP = str.maketrans("ACGTUacgtu", "TGCAAtgcaa")


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


SECOND_POPULATION_MIN_FRAC = 0.2


def summarize_sizes(r, seq_lens):
    """Size purity and the second population, both read as +/-1 nt bands.

    A Dicer product spreads over the neighbouring length, so purity on a single
    length called a clean 21-nt locus impure (median 0.196 in Drosophila) and
    the second call fired on 98.7% of the loci, half of them naming a
    neighbour.
    """
    by_len = {int(k): v for k, v in seq_lens.items() if k.isdigit()}
    total = sum(by_len.values())
    if not total:
        return

    def band(center):
        return sum(by_len.get(L, 0.0) for L in (center - 1, center, center + 1))

    first = max(by_len, key=lambda L: by_len[L])
    r.size_purity = round(band(first) / total, 4)

    apart = {L: c for L, c in by_len.items() if abs(L - first) >= 2}
    if apart:
        second = max(apart, key=lambda L: apart[L])
        if band(second) / total >= SECOND_POPULATION_MIN_FRAC:
            r.dicer_call_2 = str(second)


def build_record(region, region_alns, lib_size, config, locus_seq=None):
    """Builds a ClusterRecord from the reads ALREADY assigned to the region.

    `region_alns` must contain all reads that overlap the region by span
    (assignment done in `extract`); build_record does not re-filter by position.
    """
    chrom, start, end = region
    dmin, dmax = config["dicermin"], config["dicermax"]
    scut = config["strand_cutoff"]
    r = ClusterRecord(chrom=chrom, start=start, end=end, name=f"{chrom}:{start}-{end}")

    local = region_alns
    if not local:
        r.read_span = 0
        return r
    # Span the reads cover, not the padded window: proTRAC's minimum cluster size
    # is about the former.
    r.read_span = (max(a.pos + len(a.seq) for a in local)
                   - min(a.pos for a in local))

    # 1/NH: a read mapping to N places contributes 1/N at each locus, so its
    # total across the genome is 1.
    strand_count = Counter()
    seqs = Counter()
    seq_lens = Counter()
    gc_bases = 0.0
    total_bases = 0.0
    n_1u = n_10a = n_5a = 0.0
    multimap = 0
    lines = 0
    unique_w = 0.0

    for a in local:
        w = weight(a)
        # Alignment lines this entry stands for (collapsed duplicates).
        n_lines = getattr(a, "scale", 1)
        lines += n_lines
        oriented = a.seq if a.strand == "+" else revcomp(a.seq)
        L = len(oriented)
        strand_count[a.strand] += w
        seqs[oriented] += w
        if L < dmin:
            seq_lens["short"] += w
        elif L > dmax:
            seq_lens["long"] += w
        else:
            seq_lens[str(L)] += w
        gc_bases += w * sum(1 for b in oriented if b in "GCgc")
        total_bases += w * L
        if oriented[:1] in ("T", "U"):
            n_1u += w
        elif oriented[:1] == "A":
            # 5'A -> AGO4 in plants (24-nt hc-siRNA). Not pct_10a, which is base 10.
            n_5a += w
        if L >= 10 and oriented[9] == "A":
            n_10a += w
        if a.nh > 1:
            multimap += n_lines
        else:
            unique_w += w

    r.reads = round(strand_count["+"] + strand_count["-"], 4)
    r.distinct_seqs = len(seqs)
    major_rna, major_w = seqs.most_common(1)[0]
    r.major_rna, r.major_rna_reads = major_rna, round(major_w, 4)
    r.frac_top = round(strand_count["+"] / r.reads, 4)
    if r.frac_top >= scut:
        r.strand_call = "+"
    elif r.frac_top <= 1 - scut + 1e-9:   # same epsilon as the merge test
        r.strand_call = "-"
    else:
        r.strand_call = "."
    r.short = round(seq_lens["short"], 4)
    r.long = round(seq_lens["long"], 4)
    predom_len, predom_reads = None, -1.0
    for L in range(dmin, dmax + 1):
        c = seq_lens.get(str(L), 0)
        r.size_counts[L] = round(c, 4)
        if c > predom_reads:
            predom_len, predom_reads = L, c
    in_window = r.reads - r.short - r.long
    r.frac_in_window = round(in_window / r.reads, 4)
    r.dicer_call = str(predom_len) if r.frac_in_window >= 0.8 else "N"
    summarize_sizes(r, seq_lens)
    r.pct_1u = round(n_1u / r.reads, 4)
    r.pct_10a = round(n_10a / r.reads, 4)
    r.pct_5a = round(n_5a / r.reads, 4)
    # n = distinct_seqs, not the read count: stacked identical reads are not
    # independent trials. k is scaled to the same denominator. The null is the
    # locus's own DNA composition, not a flat 0.25.
    null_u = base_null(locus_seq, "T", r.frac_top) if locus_seq else 0.25
    null_a = base_null(locus_seq, "A", r.frac_top) if locus_seq else 0.25
    r.s_1u = base_bias_score(r.pct_1u * r.distinct_seqs, r.distinct_seqs, null_u)
    r.s_5a = base_bias_score(r.pct_5a * r.distinct_seqs, r.distinct_seqs, null_a)
    r.s_fractop = strand_bias_score(r.frac_top, r.distinct_seqs)
    r.s_fractop_bal = strand_balance_score(r.frac_top, r.distinct_seqs)
    r.s_fractop_bid = strand_bidirectional_score(r.frac_top, r.distinct_seqs)
    # Same k, n and null as the p-values above, read as an effect size instead.
    n = r.distinct_seqs
    r.e_1u = effect_strength(r.pct_1u * n, n, null_u)
    r.e_5a = effect_strength(r.pct_5a * n, n, null_a)
    r.e_fractop_bid = effect_strength(min(r.frac_top, 1 - r.frac_top) * n, n, 0.10)
    r.gc = round(gc_bases / total_bases, 4) if total_bases else 0.0
    # multimap_frac is a RAW diagnostic: fraction of alignment lines with NH>1.
    r.multimap_frac = round(multimap / lines, 4)
    # unique_frac is on the 1/NH scale of `reads`: how much of the locus's mass is
    # evidence of its own, rather than borrowed from repeated copies elsewhere.
    r.unique_frac = round(unique_w / r.reads, 4) if r.reads else 0.0
    r.reads_rpm = round(r.reads / lib_size * 1e6, 4) if lib_size else 0.0

    # --- biogenesis signals (5' positions weighted by 1/NH, as above) ---
    plus5 = Counter()
    minus5 = Counter()
    phase_positions = []
    for a in local:
        w = weight(a)
        L = len(a.seq)
        if a.strand == "+":
            five = a.pos
            phase5 = five
        else:
            five = a.pos + L - 1
            # 2-nt 3' overhang: the minus-strand 5' end sits +2 from the plus strand's
            # register at the same cut, so subtract 2 to pool both into one register.
            phase5 = five - 2
        (plus5 if a.strand == "+" else minus5)[five] += w
        phase_positions.append((phase5, w, L))
    # Wide enough to reach the duplex offset (L-2) of any size in the window;
    # ping-pong keeps its own 1..20 window so its scale does not shift.
    wide_counts = offset_spectrum(plus5, minus5, lo=1, hi=dmax)
    overlap_counts = Counter({d: c for d, c in wide_counts.items() if d <= 20})
    r.pingpong_z, r.pingpong_pairs10 = pingpong_zscore(overlap_counts)
    total_pairs = sum(overlap_counts.values())
    # Dicer duplex: the two strands of one duplex leave their 5' ends L-2 apart.
    wide_total = sum(wide_counts.values())
    if r.dicer_call != "N" and wide_total:
        r.overlap_dup_frac = round(
            wide_counts.get(int(r.dicer_call) - 2, 0) / wide_total, 4)
    # 10-nt 5'-5' overlap fraction: bounded [0,1] and comparable across loci (unlike
    # the raw z). Guarded by a minimum number of pairs so noise can't yield a spurious 1.0.
    r.pingpong_frac = round(overlap_counts.get(10, 0) / total_pairs, 4) if total_pairs >= 10 else 0.0
    r.s_pingpong = pingpong_score_empirical(overlap_counts)
    bg = [overlap_counts.get(o, 0.0) for o in range(1, 21) if o != 10]
    # A zero background is a real signal here (all pairs at offset 10), unlike
    # in the Poisson rate used by pingpong_score_empirical.
    if total_pairs > 0:
        r.e_pingpong = effect_strength(overlap_counts.get(10, 0), total_pairs,
                                       (sum(bg) / len(bg)) / total_pairs)

    if r.dicer_call != "N" and int(r.dicer_call) > 0:
        pl = int(r.dicer_call)
        # Only reads of the phase length carry the register (as PhasiHunter).
        in_phase_len = [(p, w) for p, w, L in phase_positions if L == pl]
        res = phase_test(in_phase_len, region_start=start, phase_length=pl,
                         lib_size=lib_size)
        r.phase_score, r.phase_number = res.score, res.number
        r.phase_ratio, r.phase_pvalue = res.ratio, res.pvalue
        r.s_phase = score_from_p(r.phase_pvalue)
        # Cycles in register, out of what the window holds: the run's length is the
        # processive cut's signature, and it ranks better than the p-value.
        r.e_phase = effect_strength(min(res.number, PHASE_WINDOW_CYCLES),
                                    PHASE_WINDOW_CYCLES, 1 / pl)
    return r


def _assign_reads(regions, alns):
    """Assigns each read to the regions it overlaps by span, in one pass. Regions
    are disjoint and sorted, so the overlapping block is found by binary search
    rather than rescanning every read per region.
    """
    buckets = [[] for _ in regions]
    per_chrom = defaultdict(list)   # chrom -> [(start, end, orig_index)] sorted by start
    for i, (c, s, e) in enumerate(regions):
        per_chrom[c].append((s, e, i))
    for c in per_chrom:
        per_chrom[c].sort()
    starts = {c: [t[0] for t in rs] for c, rs in per_chrom.items()}

    for a in alns:
        rs = per_chrom.get(a.chrom)
        if not rs:
            continue
        aend = a.pos + len(a.seq)
        st = starts[a.chrom]
        # regions with start < aend are indices [0, j); walk backward
        # while end > a.pos (ends are also increasing → contiguous block).
        j = bisect.bisect_left(st, aend)
        k = j - 1
        while k >= 0:
            s, e, oi = rs[k]
            if e <= a.pos:
                break
            buckets[oi].append(a)
            k -= 1
    return buckets


def extract(sam_path, regions, lib_size, config):
    alns = list(read_alignments(sam_path))
    buckets = _assign_reads(regions, alns)
    return [build_record(region, buckets[i], lib_size, config)
            for i, region in enumerate(regions)]


def chromosome_depth(alns):
    """Per-position depth on the 1/NH scale, matching the per-locus counts.

    The mincov threshold is derived from the weighted library size, so counting
    alignment lines here would make it looser by the average multiplicity.
    """
    depth = defaultdict(float)
    scaled = False
    for a in alns:
        w = weight(a)
        scaled = scaled or getattr(a, "scale", 1.0) != 1.0
        for p in range(a.pos, a.pos + len(a.seq)):
            depth[p] += w
    if scaled:
        # Collapsed or averaged reads add up in a different order than the
        # reads one by one; rounding keeps float noise off the mincov threshold.
        # Unscaled input is left as it was, so single-library runs do not move.
        for p in depth:
            depth[p] = round(depth[p], 9)
    return depth


def island_profiles(islands, alns, min_reads=0, size_windows=None,
                    min_window_frac=0.5):
    """Size profile and strand fraction per island, for the merge rule.

    The size call is the class window holding most of the read mass, which
    survives the handful of reads a raw island has -- the modal length does not,
    and flips with one read either way. No window over `min_window_frac` of the
    mass means unknown, and unknown never blocks a merge. The masses (`mass`,
    `plus`, `window_mass`) are reported even for an unknown island: the merge
    adds them up to profile the running cluster.
    """
    sizes = [Counter() for _ in islands]
    plus = [0.0] * len(islands)
    total = [0.0] * len(islands)
    starts = [s for s, _ in islands]
    for a in alns:
        j = bisect.bisect_right(starts, a.pos) - 1
        if j < 0 or a.pos >= islands[j][1]:
            continue
        w = weight(a)
        sizes[j][len(a.seq)] += w
        total[j] += w
        if a.strand == "+":
            plus[j] += w
    out = []
    for j in range(len(islands)):
        wmass = None
        if size_windows:
            wmass = [sum(v for L, v in sizes[j].items() if lo <= L <= hi)
                     for lo, hi in size_windows]
        size = sizes[j].most_common(1)[0][0] if total[j] else None
        out.append(profile_from_mass(total[j], plus[j], wmass, size,
                                     min_reads, min_window_frac))
    return out


def density_pvalue(reads, chrom_reads, chrom_len, locus_len):
    """proTRAC-style significance of a locus's read density on its chromosome.

    Poisson upper tail P(X >= reads) with lambda = chrom_reads / chrom_len *
    locus_len. The 1/NH-weighted read mass is not an integer; the regularized
    lower incomplete gamma P(reads, lambda) equals the Poisson upper tail at
    integers and extends it continuously, so no rounding is needed. None when
    the chromosome length or mass is unknown.
    """
    if reads <= 0:
        return 1.0   # P(X >= 0) = 1, whatever lambda is
    if not chrom_len or chrom_reads <= 0 or locus_len <= 0:
        return None
    from scipy.special import gammainc
    return float(gammainc(reads, chrom_reads / chrom_len * locus_len))


def call_regions(alns, chrom, mincov, pad, config, chrom_len=0, carve=()):
    """Locus calling on one chromosome's alignments: islands, merge, carve,
    trim and floor. Returns (regions, buckets, fragments); buckets hold the
    reads assigned to each region by span.
    """
    if not alns:
        return [], [], []
    depth = chromosome_depth(alns)
    islands = call_islands(depth, mincov, 0)
    profiles = island_profiles(islands, alns,
                               min_reads=config.get("profile_min_reads", 0),
                               size_windows=config.get("size_windows"))
    merged = merge_compatible(islands, profiles, pad,
                              chrom_len=chrom_len or None,
                              size_windows=config.get("size_windows"),
                              strand_cutoff=config.get("strand_cutoff", 0.8),
                              strand_min_reads=config.get("strand_min_reads"),
                              profile_min_reads=config.get("profile_min_reads", 0))
    # Known miRNA loci become loci of their own instead of being swallowed.
    regions = [(chrom, s, e) for (s, e) in carve_out(merged, carve)]
    if not regions:
        return [], [], []
    buckets = _assign_reads(regions, alns)
    return _trim_and_floor(
        regions, buckets, carve,
        trim=parse_trim_to_reads(config.get("trim_to_reads", False)),
        min_reads=config.get("locus_min_reads"),
        min_span=config.get("locus_min_span"),
        span_exempt_reads=config.get("locus_span_exempt_reads"))


def measure_regions(regions, buckets, lib_size, config, chrom_mass, chrom_len=0,
                    genome_path=None):
    """One ClusterRecord per region from its assigned reads, with the density
    p-value against `chrom_mass` (the 1/NH mass of the whole chromosome).
    """
    seqs = [None] * len(regions)
    if genome_path and regions:
        import pysam
        with pysam.FastaFile(genome_path) as fa:
            for i, (c, s, e) in enumerate(regions):
                try:
                    seqs[i] = fa.fetch(c, s, e)
                except (KeyError, ValueError):
                    pass
    records = [build_record(regions[i], buckets[i], lib_size, config,
                            locus_seq=seqs[i]) for i in range(len(regions))]
    # lambda uses the locus length (end - start): the reads assigned to it are
    # those inside that window, so the expectation is for the same window.
    for r in records:
        r.density_pvalue = density_pvalue(r.reads, chrom_mass, chrom_len,
                                          r.end - r.start)
    return records


def process_chromosome(bam_path, chrom, mincov, pad, lib_size, config,
                       xm_as_nh=False, chrom_len=0, carve=(), genome_path=None):
    """Cluster and extract features for a single chromosome of an indexed BAM.

    Reads only this chromosome's alignments into memory (via fetch), builds its
    coverage islands, assigns reads by span, and returns one ClusterRecord per
    island. This is the unit of parallelism (chromosomes are independent).
    """
    alns = list(read_region(bam_path, chrom, xm_as_nh=xm_as_nh))
    if not alns:
        return [], []
    regions, buckets, fragments = call_regions(alns, chrom, mincov, pad, config,
                                               chrom_len, carve)
    if not regions:
        return [], fragments
    # Background density of this chromosome, for the piRNA-cluster criterion.
    chrom_mass = sum(weight(a) for a in alns)
    records = measure_regions(regions, buckets, lib_size, config, chrom_mass,
                              chrom_len, genome_path)
    return records, fragments


def parse_trim_to_reads(value):
    """Strict `clustering.trim_to_reads`: bool or "true"/"false" (any case)."""
    if value is None or isinstance(value, bool):
        return bool(value)
    if isinstance(value, str) and value.strip().lower() in ("true", "false"):
        return value.strip().lower() == "true"
    raise ValueError("clustering.trim_to_reads must be true or false, got %r"
                     % (value,))


def _trim_and_floor(regions, buckets, carve, trim=False, min_reads=None,
                    min_span=None, span_exempt_reads=None):
    """Bounds each non-carved region by its reads, then applies the locus floor.

    Trimmed bounds are clipped to the original window, so neighbouring loci
    never overlap. A region below the floor (read mass `sum(1/NH)` under
    `min_reads`, or read span under `min_span`) is not a locus: it is returned
    as a fragment dict and its reads are not reassigned. A region contained in
    a `carve` interval (a known miRNA) is never trimmed nor made a fragment.
    The `min_span` test applies only below `span_exempt_reads` read mass (None:
    always), so a strongly expressed narrow stack stays a locus.
    Returns (regions, buckets, fragments) for the survivors.
    """
    if not trim and min_reads is None and min_span is None:
        return regions, buckets, []
    out_r, out_b, fragments = [], [], []
    for (c, s, e), bucket in zip(regions, buckets):
        # Containment, not overlap: a flank that merely touches an interval
        # carve_out skipped (overlapping annotations) is an ordinary region.
        if any(cs <= s and e <= ce for cs, ce in carve):
            out_r.append((c, s, e))
            out_b.append(bucket)
            continue
        if bucket:
            lo = min(a.pos for a in bucket)
            hi = max(a.pos + len(a.seq) for a in bucket)
            span = hi - lo
            if trim:
                s, e = max(s, lo), min(e, hi)
        else:
            span = 0
        mass = sum(weight(a) for a in bucket)
        if any(getattr(a, "scale", 1.0) != 1.0 for a in bucket):
            mass = round(mass, 9)   # as in chromosome_depth: noise off the floor
        why = []
        if min_reads is not None and mass < min_reads:
            why.append("min_reads")
        if (min_span is not None and span < min_span
                and (span_exempt_reads is None or mass < span_exempt_reads)):
            why.append("min_span")
        if why:
            fragments.append({"chrom": c, "start": s, "end": e, "reads": mass,
                              "read_span": span, "reason": ",".join(why)})
        else:
            out_r.append((c, s, e))
            out_b.append(bucket)
    return out_r, out_b, fragments


def _chrom_job(job):
    """Top-level wrapper so multiprocessing can pickle the worker call."""
    return process_chromosome(*job)


def extract_by_chrom(bam_path, chroms, lib_size, config, mincov, pad, threads=1,
                     xm_as_nh=False, carve_by_chrom=None, genome_path=None):
    """Cluster + extract features across chromosomes, optionally in parallel.

    Each chromosome is processed independently by `process_chromosome`. With
    `threads > 1` and more than one chromosome, the work is spread over a
    multiprocessing pool; otherwise it runs serially. Records are returned in
    chromosome order.
    """
    lengths = reference_lengths(bam_path)
    carve_by_chrom = carve_by_chrom or {}
    jobs = [(bam_path, c, mincov, pad, lib_size, config, xm_as_nh,
             lengths.get(c, 0), tuple(carve_by_chrom.get(c, ())), genome_path)
            for c in chroms]
    if threads > 1 and len(jobs) > 1:
        import multiprocessing as mp
        with mp.Pool(min(threads, len(jobs))) as pool:
            results = pool.map(_chrom_job, jobs)
    else:
        results = [_chrom_job(j) for j in jobs]
    records, fragments = [], []
    for rs, fr in results:
        records.extend(rs)
        fragments.extend(fr)
    return records, fragments
