"""miRNA hairpins for `report --catalog`.

Each library's own miRNA run (`<sample>.mirna.tsv`, see report_mirna) predicted precursors with
miRDeep2 and scored them with miRScore. For a catalog locus this module gathers the predictions of
every library that overlap it (same chromosome; same strand when the locus has one), keeps one per
library (a Pass before a Fail, then the most mature reads), folds each distinct precursor once and
reads each prediction's reads from that library's BAM, as the single-library report does.

Where the tables are: `--mirna-dir DIR` (DIR/<sample>/<sample>.mirna.tsv or DIR/<sample>.mirna.tsv),
else the sample sheet named in run.json (`samples`), whose `mirna_bed` column points into each
library's miRNA folder: the table is `<sample>.mirna.tsv` beside that BED.

Payload, details[k]["mi"] (only loci with at least one prediction):
  pr [[library index, prediction name, result, mature reads, star reads, miRDeep2 score, flags,
       figure index]] one per library, in library order;
  f  [figure]: report_mirna.figure_data without the numbers (t, pc) and without the structure,
       plus p, the index of its structure in P;
  P  [{seq, db, mfe, xy, ns}] one per distinct precursor sequence;
  b  the figure drawn first (the Pass with the most mature reads, else the most mature reads).
"""
import os
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import pysam

import report_mirna
import report_signals
import samio
from utils import log

_STRUCT = ("seq", "db", "mfe", "xy", "ns")


def _candidates(sample, base):
    return [os.path.join(base, sample, f"{sample}.mirna.tsv"),
            os.path.join(base, f"{sample}.mirna.tsv")]


def _sheet(run, catalog_path):
    """The sample sheet path recorded in run.json, resolved like classify did (it ran from some
    working folder): as given, beside the catalog, or one folder up."""
    s = run.get("samples") if isinstance(run, dict) else None
    if not s:
        return None
    if os.path.isabs(s):
        return s if os.path.isfile(s) else None
    here = os.path.dirname(os.path.abspath(catalog_path))
    for base in (os.getcwd(), here, os.path.dirname(here)):
        p = os.path.join(base, s)
        if os.path.isfile(p):
            return p
    return None


def find_tables(samples, run, catalog_path, mirna_dir=None):
    """({library index: mirna.tsv path}, where they came from or None)."""
    out = {}
    if mirna_dir:
        for j, s in enumerate(samples):
            for p in _candidates(s, mirna_dir):
                if os.path.isfile(p):
                    out[j] = p
                    break
        return out, f"--mirna-dir {mirna_dir}"
    sheet = _sheet(run, catalog_path)
    if not sheet:
        return out, None
    try:
        from samples import load_samples
        beds = {x.name: x.mirna_bed for x in load_samples(sheet)}
    except (ValueError, OSError) as e:
        log(f"report: the sample sheet {sheet} could not be read for the miRNA tables: {e}", "WARN")
        return out, None
    for j, s in enumerate(samples):
        bed = beds.get(s)
        if not bed:
            continue
        p = os.path.join(os.path.dirname(bed), f"{s}.mirna.tsv")
        if os.path.isfile(p):
            out[j] = p
    return out, f"the mirna_bed column of {sheet}"


def load_tables(paths):
    """{library index: [report_mirna.Row]}; an unreadable table is skipped with a warning."""
    out = {}
    for j, p in sorted(paths.items()):
        try:
            out[j] = report_mirna.load(p)
        except (ValueError, OSError) as e:
            log(f"report: miRNA table skipped ({e})", "WARN")
    return out


def _rank(row):
    return (0 if row.result == "Pass" else 1, -(row.mature_reads or 0.0))


def match(loci, tables):
    """{locus index: [(library index, Row)]}, one prediction per library, library order."""
    by_chrom = {}
    for j, rows in tables.items():
        for r in rows:
            by_chrom.setdefault(r.chrom, []).append((j, r))
    out = {}
    for i, loc in enumerate(loci):
        st = loc.get("strand_call")
        best = {}
        for j, r in by_chrom.get(loc["chrom"], ()):
            if min(loc["end"], r.end) <= max(loc["start"], r.start):
                continue
            if st in ("+", "-") and r.strand in ("+", "-") and r.strand != st:
                continue
            if j not in best or _rank(r) < _rank(best[j]):
                best[j] = r
        if best:
            out[i] = sorted(best.items())
    return out


def _read_chunk(bams, xms, items):
    """{key: HairpinReads.build() or None} for items (key, library index, chrom, spec)."""
    fhs = {}
    out = {}
    try:
        for key, j, chrom, spec in items:
            try:
                fh = fhs.get(j)
                if fh is None:
                    fh = fhs[j] = pysam.AlignmentFile(bams[j], "rb")
                if chrom not in fh.references:
                    out[key] = None
                    continue
                hp = report_signals.HairpinReads(spec)
                for rec in fh.fetch(chrom, hp.lo, hp.hi):
                    if rec.flag & report_signals._SKIP or not rec.query_sequence:
                        continue
                    hp.add(rec, samio._nh(rec, xms[j]))
                out[key] = hp.build()
            except (ValueError, OSError):
                out[key] = None
    finally:
        for fh in fhs.values():
            fh.close()
    return out


def _fold(seq):
    db, mfe = report_mirna.fold(seq)
    return db, mfe, report_mirna.layout(db) if db else []


def build(bams, hits, idx, threads=1):
    """{locus index: mi payload} for the loci `idx` that have predictions (see module doc)."""
    todo = [i for i in idx if i in hits]
    if not todo:
        return {}
    xms = [samio.prefers_xm_as_nh(b) for b in bams]
    seqs = sorted({r.precursor_seq for i in todo for _, r in hits[i] if r.precursor_seq})
    missing = report_mirna.fold_tool_missing()
    if threads > 1 and len(seqs) > 1:
        with ThreadPoolExecutor(max_workers=threads) as ex:
            folds = dict(zip(seqs, ex.map(_fold, seqs)))
    else:
        folds = {s: _fold(s) for s in seqs}
    if missing and seqs:
        log("report: RNAfold not found (executable or python module RNA): the hairpins are "
            "drawn without their structure", "WARN")
    items = []
    for i in todo:
        loc_items = []
        for j, r in hits[i]:
            spec = report_mirna.hairpin_spec(r)
            if spec:
                loc_items.append(((i, j), j, r.chrom, spec))
        items += loc_items
    step = 40
    chunks = [items[k:k + step] for k in range(0, len(items), step)]
    if threads > 1 and len(chunks) > 1:
        with ProcessPoolExecutor(max_workers=min(threads, len(chunks))) as ex:
            parts = list(ex.map(_read_chunk, [bams] * len(chunks), [xms] * len(chunks), chunks))
    else:
        parts = [_read_chunk(bams, xms, ch) for ch in chunks]
    reads = {}
    for p in parts:
        reads.update(p)
    out = {}
    for i in todo:
        structs, sidx, figs, pr = [], {}, [], []
        for j, r in hits[i]:
            folded = None
            if r.precursor_seq:
                db, mfe, xy = folds.get(r.precursor_seq, (None, None, []))
                folded = (db, mfe, missing, xy)
            key = (i, j)
            fig = report_mirna.figure_data(r, folded, reads.get(key), failed=key in reads and reads[key] is None)
            fig.pop("t", None)
            fig.pop("pc", None)
            if "seq" in fig:
                st = {k: fig.pop(k) for k in _STRUCT if k in fig}
                if r.precursor_seq not in sidx:
                    sidx[r.precursor_seq] = len(structs)
                    structs.append(st)
                fig["p"] = sidx[r.precursor_seq]
            else:
                fig.pop("ns", None)
            pr.append([j, r.name, r.result, r.mature_reads, r.star_reads, r.mirdeep_score, r.flags,
                       len(figs)])
            figs.append(fig)
        best = min(range(len(pr)), key=lambda k: (_rank(hits[i][k][1]), k))
        out[i] = {"pr": pr, "f": figs, "P": structs, "b": best}
    return out
