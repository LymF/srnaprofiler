"""`classify --samples`: one locus catalog from several libraries of a species.

Per chromosome, each group's libraries are collapsed and averaged (each
library weighs the same), and the usual locus caller runs on the average.
Intervals of all groups that overlap become one catalog locus, on which every
group average and every library is measured and classified as in `classify`.
"""
import os
from collections import defaultdict

from annotation import (apply_annotation, check_layer_specs, load_layers,
                        validate_annotation_config)
from classify import (_enabled_classes, _run_params, extractor_config,
                      mark_mirna, mincov_to_depth, parse_contig_list,
                      parse_mirna_bed, resolve_pad, safe_thread_count,
                      select_contigs)
from cohort import average, load_collapsed, union_intervals
import cohort_out
from decider import RuleScorer, load_config
from features import _assign_reads, call_regions, measure_regions
from mapping import available_memory_mb
from ncrna import apply_ncrna, check_ncrna_bam, validate_ncrna_config
from presence import ABSENT, catalog_class, state, validate_presence_config
from records import ClusterRecord
from reporter import write_run_json
from samio import (ensure_sorted_indexed_bam, mapped_chromosomes,
                   prefers_xm_as_nh, reference_alignment_counts,
                   reference_lengths, weight, weighted_library_size)
from samples import load_samples
from utils import log


def _refuse_single_library_options(args):
    if getattr(args, "norm", None) is not None:
        raise ValueError("--norm does not apply with --samples: each library's "
                         "size is its own weighted read count")
    if getattr(args, "ncrna_bam", None):
        raise ValueError("--ncrna-bam does not apply with --samples: give each "
                         "library's in the sheet's ncrna_bam column")


def merged_mirna_intervals(paths):
    """Union of several miRNA BEDs, overlapping intervals merged into one."""
    raw = defaultdict(list)
    for path in paths:
        for chrom, ivs in parse_mirna_bed(path).items():
            raw[chrom].extend(ivs)
    out = {}
    for chrom, ivs in raw.items():
        merged = []
        for s, e in sorted(ivs):
            if merged and s < merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        out[chrom] = merged
    return out


def _chrom_job(job):
    """Call, unite and measure one chromosome for every group and library.

    Returns (union, called_by, group_records, library_records, fragments):
    `group_records[g][j]` and `library_records[i][j]` are measured on
    catalog interval `union[j]`.
    """
    (chrom, chrom_len, libs, groups, ext_cfg, depth_by_group, pad, carve,
     genome_path) = job
    loaded = [load_collapsed(bam, chrom, xm) for (_, _, bam, xm, _) in libs]
    pooled, calls, fragments = {}, {}, []
    for g in groups:
        idx = [i for i, lib in enumerate(libs) if lib[1] == g]
        alns, m = average([loaded[i] for i in idx], [libs[i][4] for i in idx])
        pooled[g] = (alns, m)
        regions, _, frags = call_regions(alns, chrom, depth_by_group[g], pad,
                                         ext_cfg, chrom_len, carve)
        calls[g] = regions
        fragments.extend(dict(f, group=g) for f in frags)
    union = union_intervals([calls[g] for g in groups])
    regions = [(c, s, e) for c, s, e, _ in union]

    def measure(alns, size):
        if not regions:
            return []
        buckets = _assign_reads(regions, alns)
        # Background density from this input's own chromosome mass.
        mass = sum(weight(a) for a in alns)
        return measure_regions(regions, buckets, size, ext_cfg, mass, chrom_len,
                               genome_path)

    group_records = {g: measure(*pooled[g]) for g in groups}
    library_records = [measure(loaded[i], libs[i][4]) for i in range(len(libs))]
    called_by = [{g for g in groups
                  if any(s <= cs and ce <= e for _, cs, ce in calls[g])}
                 for _, s, e, _ in union]
    return union, called_by, group_records, library_records, fragments


def _shared_strand(records):
    calls = {r.strand_call for r in records}
    return calls.pop() if len(calls) == 1 else "."


def run_classify_samples(args):
    _refuse_single_library_options(args)
    annotation_specs = getattr(args, "annotation", None) or []
    check_layer_specs(annotation_specs)
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    config = load_config(args.config)
    presence_cfg = validate_presence_config(config.get("presence"))
    ann_cfg = (validate_annotation_config(config.get("annotation"))
               if annotation_specs else None)
    samples = load_samples(args.samples)
    has_ncrna = any(s.ncrna_bam for s in samples)
    for s in samples:
        if s.ncrna_bam:
            check_ncrna_bam(s.ncrna_bam)
    ncrna_cfg = validate_ncrna_config(config.get("ncrna")) if has_ncrna else None
    ext_cfg = extractor_config(config)
    threads = getattr(args, "threads", 1) or 1
    pad = resolve_pad(getattr(args, "pad", None), config)
    groups = list(dict.fromkeys(s.group for s in samples))
    log(f"--samples: {len(samples)} libraries in {len(groups)} group(s): "
        + ", ".join(f"{g} ({sum(s.group == g for s in samples)})" for g in groups),
        "INFO")

    # --- checks before any heavy work -------------------------------------
    bams = []
    for s in samples:
        bams.append(ensure_sorted_indexed_bam(s.bam, os.path.join(outdir, s.name),
                                              threads))
    ref = reference_lengths(bams[0])
    for s, b in zip(samples[1:], bams[1:]):
        if reference_lengths(b) != ref:
            raise ValueError(
                f"sample {s.name!r}: its BAM references (names and lengths) differ "
                f"from sample {samples[0].name!r}'s; all libraries must be mapped "
                f"to the same genome")
    layers = load_layers(annotation_specs, set(ref)) if annotation_specs else None
    xms = [prefers_xm_as_nh(b) for b in bams]
    sizes = []
    for s, b, xm in zip(samples, bams, xms):
        t = weighted_library_size(b, xm)
        if t <= 0:
            raise ValueError(f"sample {s.name!r}: no mapped reads in {b}")
        log(f"{s.name}: weighted library size {t:.1f} reads"
            + (" (bowtie1: XM read as NH)" if xm else ""), "INFO")
        sizes.append(t)
    group_size = {}
    for g in groups:
        ts = [t for s, t in zip(samples, sizes) if s.group == g]
        group_size[g] = sum(ts) / len(ts) if len(ts) > 1 else ts[0]

    counts = defaultdict(int)
    for b in bams:
        for c, k in zip(mapped_chromosomes(b), reference_alignment_counts(b)):
            counts[c] += k
    chroms = [c for c in ref if counts.get(c)]
    exclude = parse_contig_list(getattr(args, "organelle_contigs", None))
    if exclude:
        chroms, dropped = select_contigs(chroms, exclude)
        log(f"--organelle-contigs: dropping {', '.join(dropped)}; library sizes "
            f"still count them", "INFO")

    if not args.genome:
        log("no -g/--genome: the 5' base null falls back to 0.25 (uniform "
            "composition). Pass the genome so s_1u and s_5a are tested against "
            "each locus's own DNA composition", "WARN")

    beds = [s.mirna_bed for s in samples if s.mirna_bed] + list(args.mirna_loci or [])
    mirna_intervals = merged_mirna_intervals(beds)
    if mirna_intervals:
        log(f"miRNA loci: {sum(len(v) for v in mirna_intervals.values())} intervals "
            f"from {len(beds)} BED(s), carved out for every group", "INFO")

    depth_by_group = {g: mincov_to_depth(args.mincov, group_size[g]) for g in groups}
    for g in groups:
        log(f"group {g}: mean library size {group_size[g]:.0f} reads, --mincov "
            f"{args.mincov} RPM -> minimum depth {depth_by_group[g]}", "INFO")

    # Each worker holds every library's alignments of one chromosome.
    safe = safe_thread_count(threads, [counts[c] for c in chroms], available_memory_mb())
    if safe < threads:
        log(f"Capping {threads} -> {safe} thread(s): each holds one chromosome of "
            f"every library in memory", "WARN")
        threads = safe

    libs = [(s.name, s.group, b, xm, t)
            for s, b, xm, t in zip(samples, bams, xms, sizes)]
    jobs = [(c, ref.get(c, 0), libs, groups, ext_cfg, depth_by_group, pad,
             tuple(mirna_intervals.get(c, ())), args.genome) for c in chroms]
    log(f"Catalog + measures across {len(chroms)} reference(s) with "
        f"{threads} thread(s)...", "INFO")
    if threads > 1 and len(jobs) > 1:
        import multiprocessing as mp
        with mp.Pool(min(threads, len(jobs))) as pool:
            results = pool.map(_chrom_job, jobs)
    else:
        results = [_chrom_job(j) for j in jobs]

    union, called_by, fragments = [], [], []
    group_recs = {g: [] for g in groups}
    lib_recs = [[] for _ in samples]
    for u, cb, gr, lr, fr in results:
        union.extend(u)
        called_by.extend(cb)
        for g in groups:
            group_recs[g].extend(gr[g])
        for i in range(len(samples)):
            lib_recs[i].extend(lr[i])
        fragments.extend(fr)
    log(f"{len(union)} catalog loci", "INFO")

    # --- classes ----------------------------------------------------------
    scorer = RuleScorer(config)
    every = [r for g in groups for r in group_recs[g]] + [r for lr in lib_recs for r in lr]
    if mirna_intervals:
        mark_mirna(every, mirna_intervals)
    for r in every:
        if r.cls == "miRNA":
            continue
        if r.reads > 0:
            scorer.decide(r)
        else:
            r.cls = None    # no reads here: no class (NA), not a class of nothing
    for s, recs in zip(samples, lib_recs):
        if s.ncrna_bam:
            apply_ncrna(recs, s.ncrna_bam, ncrna_cfg)

    # --- states and catalog -----------------------------------------------
    gindex = {g: [i for i, s in enumerate(samples) if s.group == g] for g in groups}
    states = [[state(lib_recs[i][j], group_recs[samples[i].group][j], presence_cfg)
               for j in range(len(union))] for i in range(len(samples))]
    loci, catalog_recs = [], []
    for j, (chrom, start, end, merged_from) in enumerate(union):
        per_group = {g: [states[i][j] for i in gindex[g]] for g in groups}
        detecting = {g for g in groups if any(x != ABSENT for x in per_group[g])}
        gcls = {g: group_recs[g][j].cls for g in groups}
        cls = catalog_class(gcls, detecting, called_by[j])
        strand = _shared_strand([group_recs[g][j] for g in (detecting or called_by[j])])
        row = {
            "chrom": chrom, "start": start, "end": end,
            "name": f"{chrom}:{start}-{end}", "cls": cls,
            # A group that neither detects nor calls the locus shows NA: its
            # class would rest on a handful of reads (.groups.tsv keeps it).
            "class_by_group": ",".join(
                f"{g}={(gcls[g] if g in detecting or g in called_by[j] else None) or 'NA'}"
                for g in groups),
            "strand_call": strand, "merged_from": merged_from,
            "n_libraries": len(samples),
        }
        all_states = [x for g in groups for x in per_group[g]]
        row["detected"] = sum(x != ABSENT for x in all_states)
        row["confirmed"] = all_states.count("confirmed")
        row["discordant"] = all_states.count("discordant")
        for g in groups:
            row[f"detected_{g}"] = sum(x != ABSENT for x in per_group[g])
            row[f"confirmed_{g}"] = per_group[g].count("confirmed")
        loci.append(row)
        catalog_recs.append(ClusterRecord(chrom=chrom, start=start, end=end,
                                          name=row["name"], cls=cls,
                                          strand_call=strand))
    if annotation_specs:
        by_support = apply_annotation(catalog_recs, layers, ann_cfg)
        log("annotation support: " + ", ".join(
            f"{k}={v}" for k, v in by_support.items()), "INFO")
        for row, r in zip(loci, catalog_recs):
            row["annotation"] = r.annotation
            row["annotation_support"] = r.annotation_support

    # --- outputs ----------------------------------------------------------
    base = os.path.join(outdir, args.prefix)
    cohort_out.write_catalog_tsv(loci, groups, base + ".catalog.tsv",
                                 annotated=bool(annotation_specs))
    cohort_out.write_catalog_gff3(loci, base + ".catalog.gff3")
    cohort_out.write_groups_tsv(
        [(g, group_recs[g][j]) for j in range(len(union)) for g in groups],
        base + ".groups.tsv")
    cohort_out.write_libraries_tsv(
        [(s.name, s.group, states[i][j], lib_recs[i][j])
         for j in range(len(union)) for i, s in enumerate(samples)],
        base + ".libraries.tsv", ncrna=has_ncrna)
    cohort_out.write_counts_tsv(
        [row["name"] for row in loci], [s.name for s in samples],
        [[lib_recs[i][j].reads for i in range(len(samples))] for j in range(len(union))],
        base + ".counts.tsv")
    cohort_out.write_fragments_tsv(fragments, base + ".fragments.tsv")

    params = _run_params(args)
    for key in ("sam", "norm"):        # single-library inputs, refused above
        if params.get(key) is None:
            params.pop(key, None)
    params["classes"] = list(_enabled_classes(config))
    params["libraries"] = [
        {"sample": s.name, "group": s.group, "bam": os.path.abspath(b), "size": t,
         "ncrna_bam": os.path.abspath(s.ncrna_bam) if s.ncrna_bam else None}
        for s, b, t in zip(samples, bams, sizes)]
    params["groups"] = group_size
    write_run_json(params, base + ".run.json")
    log(f"Written: {base}.catalog.tsv / .catalog.gff3 / .groups.tsv / "
        f".libraries.tsv / .counts.tsv / .fragments.tsv / .run.json", "INFO")
