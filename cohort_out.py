"""Output files of `classify --samples` (several libraries, one catalog)."""
from reporter import _COLS, _cell, _gff3_escape

STATES_COUNTED = ("detected", "confirmed", "discordant")


def catalog_columns(groups, annotated=False):
    cols = ["chrom", "start", "end", "name", "cls", "class_by_group", "strand_call",
            "merged_from", "n_libraries", "detected", "confirmed", "discordant"]
    for g in groups:
        cols += [f"detected_{g}", f"confirmed_{g}"]
    if annotated:
        cols += ["annotation", "annotation_support"]
    return cols


def write_catalog_tsv(loci, groups, path, annotated=False):
    """`loci`: dicts holding every catalog column (see catalog_columns)."""
    cols = catalog_columns(groups, annotated)
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in loci:
            fh.write("\t".join(_cell(row[c]) for c in cols) + "\n")


def write_catalog_gff3(loci, path):
    with open(path, "w") as fh:
        fh.write("##gff-version 3\n")
        for row in loci:
            attrs = (f"ID={row['name']};"
                     f"class_by_group={_gff3_escape(row['class_by_group'])};"
                     f"detected={row['detected']};confirmed={row['confirmed']}")
            fh.write("\t".join([
                row["chrom"], "srnaprofiler", row["cls"] or "unclassified",
                str(row["start"] + 1), str(row["end"]), ".",
                row["strand_call"], ".", attrs,
            ]) + "\n")


def write_groups_tsv(rows, path):
    """`rows`: (group, ClusterRecord), one per locus and group."""
    cols = ["group"] + list(_COLS)
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for group, r in rows:
            fh.write("\t".join([_cell(group)] + [_cell(getattr(r, c)) for c in _COLS]) + "\n")


def write_libraries_tsv(rows, path, ncrna=False):
    """`rows`: (sample, group, state, ClusterRecord). `ncrna` adds
    ncrna_fraction before review (NA for libraries without ncrna_bam)."""
    measure = list(_COLS)
    if ncrna:
        measure.insert(measure.index("review"), "ncrna_fraction")
    with open(path, "w") as fh:
        fh.write("\t".join(["sample", "group", "state"] + measure) + "\n")
        for sample, group, st, r in rows:
            cells = [_cell(sample), _cell(group), st] + [_cell(getattr(r, c)) for c in measure]
            fh.write("\t".join(cells) + "\n")


def write_counts_tsv(names, samples, counts, path):
    """Locus x library matrix of 1/NH-weighted reads, rounded to integers
    (count-based tools require them). `counts[i][j]`: locus i, sample j."""
    with open(path, "w") as fh:
        fh.write("\t".join(["name"] + list(samples)) + "\n")
        for name, row in zip(names, counts):
            fh.write("\t".join([name] + [str(int(round(v))) for v in row]) + "\n")


def write_fragments_tsv(fragments, path):
    """Regions below the locus floor, per group (same columns as classify's)."""
    with open(path, "w") as fh:
        fh.write("group\tchrom\tstart\tend\treads\tread_span\treason\n")
        for f in fragments:
            fh.write(f"{f['group']}\t{f['chrom']}\t{f['start']}\t{f['end']}\t"
                     f"{f['reads']:.2f}\t{f['read_span']}\t{f['reason']}\n")
