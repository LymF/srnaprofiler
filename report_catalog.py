"""`report --catalog`: one self-contained HTML for every library of a `classify --samples` run.

Inputs, all beside the catalog: <prefix>.catalog.tsv, .groups.tsv, .libraries.tsv,
.counts.tsv and .run.json (libraries, their groups, BAMs and weighted sizes).

The figures read the reads `classify` counted: the genome BAM of each library, primary mapped
alignments, with that library's own NH convention (bowtie1 XM or NH). Reads in `ncrna_bam`
were never in the counts and are not read. Per-library figures weigh reads by 1/NH; the group
figures pool a group's libraries with the classify group weight M / (n * T_i), so each library
weighs the same.

Payload (JSON in <script id="report-data">), read by report_assets/catalog.js:
  strings: report_text.STRINGS plus report_catalog_text.CATALOG_STRINGS (overrides win).
  groups: [group name], sheet order.
  libs[j]: s sample, g group index, t weighted library size, cr reads in catalog loci (sum of the
    library's 1/NH reads over every catalog locus), lq whole-library read lengths
    (report_signals.library_lengths counts, 27 slots <16, 16..40, >40; absent with
    --no-library-qc).
  sim: Spearman correlation of log2(RPM + 1) between libraries over every catalog locus
    (n x n, 3 decimals; null when a library is constant).
  counts {class: loci shown}; by_group {group: {class: loci of that catalog class detected by
    the group}} over every catalog locus.
  rows[i]: n name, h chrom, s start, e end, c catalog class, cg [class of each group's average,
    null where the group neither detects nor calls the locus], dg [libraries detecting it, per
    group], kg [libraries confirming it, per group], t detected, k confirmed, x discordant,
    m merged_from, r largest group-average reads, an annotation support (only when the catalog
    was annotated), d 1 when details[str(i)] exists.
  details[str(i)]:
    st one digit per library, STATE_CODES index; rd/rp reads and RPM per library; lc class per
    library (null with no reads); gr/gp/gc reads, RPM and class of each group average;
    an annotation text (annotated catalogs only);
    L {s start, b bin size, nb bins, lib: [per library strip]}: strip {n alignment lines} plus,
      when n > 0, cv {+,-} coverage (alignment lines per base, as the single report), sz {+,-}
      reads per length 18..35, pp ping-pong overlap 1..30, ph phasing 1..100 with both strands
      summed, each packed [max, text] (see `pack`: one character per value, 0..63 of ITS OWN
      maximum), ppn/phn total weighted pairs;
      {"err": 1} when the BAMs could not be read.
    G [per group]: the single-report `sig` (report_html._signals) of the pooled group, keeping
      n, nd, dom, nb, cv start and bin, en, lg and sq; sz, ph, pp and the cv values are emptied
      because the catalog page draws them per library.
  meta: mode "catalog", title, kingdom, version, github, tagline, install, kt, n_total,
    n_hidden, floor, n_detail, capped, n_libs, annotated (1 or absent).
"""
import csv
import html
import json
import math
import os
import re
import sys
from collections import Counter
from dataclasses import dataclass

import pysam

import report_catalog_mirna
import report_data
import report_html
import report_signals
import report_text as rt
import samio
import version
from report_catalog_text import CATALOG_STRINGS
from utils import log

SUFFIX = ".catalog.tsv"
SIBLINGS = ("groups.tsv", "libraries.tsv", "counts.tsv", "run.json")
STATE_CODES = ("absent", "detected", "confirmed", "discordant", "unevaluable")
COV_BINS = 100
DEFAULT_MAX_DETAIL = 3000
DEFAULT_MIN_READS = 0.0
_CHUNK = 4
_SIZE_WARN_BYTES = 50 * 1024 * 1024
# app.js start-up block; catalog.js takes its place inside the same closure
_BOOT = ('  buildTabs();\n  renderAbout();\n  renderOverview();\n  renderList();\n'
         '  show("overview");\n  ovLive.forEach(function (f) { f.render(); });\n  watch();\n')
# report options that only mean something for one library
_REFUSED = (("bam", "--bam"), ("fragments", "--fragments"), ("mirna", "--mirna"),
            ("fastp", "--fastp"), ("qc_summary", "--qc-summary"),
            ("annotation", "--annotation"), ("predict_orfs", "--predict-orfs"),
            ("genome", "--genome"))


def _fail(msg):
    log(msg, "ERROR")
    sys.exit(f"report: {msg}")


@dataclass
class Library:
    sample: str
    group: str
    bam: str
    size: float
    ncrna_bam: str = None


@dataclass
class Catalog:
    prefix: str
    groups: list
    libs: list
    loci: list         # catalog.tsv rows (dicts), file order
    grp: list          # per locus: [report_data.Cluster per group]
    lib: list          # per locus: [dict per library: state, reads, rpm, cls]
    classes: list
    kingdom: str
    annotated: bool


def _num(x):
    v = report_data._num(x)
    return 0.0 if v is None else v


def _read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return rd.fieldnames or [], list(rd)


def siblings(path):
    """{suffix: path} of the files beside the catalog; fails naming the first missing one."""
    path = str(path)
    if not path.endswith(SUFFIX):
        _fail(f"--catalog must be a <prefix>{SUFFIX} written by classify --samples: {path}")
    if not os.path.isfile(path):
        _fail(f"catalog not found: {path}")
    prefix = path[:-len(SUFFIX)]
    out = {}
    for suf in SIBLINGS:
        p = f"{prefix}.{suf}"
        if not os.path.isfile(p):
            _fail(f"{os.path.basename(p)} not found beside the catalog ({p}); "
                  f"report --catalog reads every file classify --samples wrote")
        out[suf] = p
    return prefix, out


def _run_json(path):
    try:
        with open(siblings(path)[1]["run.json"], encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return {}


def load(path):
    prefix, sib = siblings(path)
    with open(sib["run.json"], encoding="utf-8") as fh:
        run = json.load(fh)
    if not isinstance(run, dict) or not run.get("libraries"):
        _fail(f"{sib['run.json']} has no libraries: was it written by classify --samples?")
    libs = [Library(x["sample"], x["group"], x["bam"], float(x["size"]), x.get("ncrna_bam"))
            for x in run["libraries"]]
    groups = list(dict.fromkeys(lib.group for lib in libs))
    cols, loci = _read_tsv(path)
    for loc in loci:
        loc["start"], loc["end"] = int(loc["start"]), int(loc["end"])
    index = {loc["name"]: i for i, loc in enumerate(loci)}
    gcol = {g: k for k, g in enumerate(groups)}
    lcol = {lib.sample: k for k, lib in enumerate(libs)}

    gfields, grows = _read_tsv(sib["groups.tsv"])
    has_ev = all(f"e_{k}" in gfields for k in report_data._E_KEYS)
    grp = [[None] * len(groups) for _ in loci]
    for r in grows:
        i, k = index.get(r["name"]), gcol.get(r["group"])
        if i is not None and k is not None:
            grp[i][k] = report_data._row_to_cluster(r, has_ev)
    lib = [[None] * len(libs) for _ in loci]
    with open(sib["libraries.tsv"], newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            i, k = index.get(r["name"]), lcol.get(r["sample"])
            if i is not None and k is not None:
                lib[i][k] = {"state": r["state"], "reads": _num(r["reads"]),
                             "rpm": _num(r["reads_rpm"]), "cls": report_data._str(r["cls"])}
    if any(x is None for row in grp for x in row) or any(x is None for row in lib for x in row):
        _fail(f"the tables beside {path} do not match the catalog (a locus lacks a group or a "
              f"library row); rerun classify --samples")
    bad = {x["state"] for row in lib for x in row} - set(STATE_CODES)
    if bad:
        _fail(f"{sib['libraries.tsv']}: unknown state(s) {', '.join(sorted(bad))}")
    ccols, _ = _read_tsv(sib["counts.tsv"])
    if ccols[1:] != [x.sample for x in libs]:
        _fail(f"{sib['counts.tsv']}: its columns do not match the libraries of {sib['run.json']}")
    classes = list(run.get("classes") or [])
    flat = [c for row in grp for c in row]
    return Catalog(prefix=prefix, groups=groups, libs=libs, loci=loci, grp=grp, lib=lib,
                   classes=classes, kingdom=report_data.detect_kingdom(flat, classes),
                   annotated="annotation_support" in cols)


# ---- numbers ----

def _ranks(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def spearman(x, y):
    """Spearman's rho with average ranks for ties; None when either side is constant."""
    if len(x) != len(y) or len(x) < 2:
        return None
    rx, ry = _ranks(x), _ranks(y)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sx = sum((a - mx) ** 2 for a in rx)
    sy = sum((b - my) ** 2 for b in ry)
    if sx <= 0 or sy <= 0:
        return None
    return sxy / math.sqrt(sx * sy)


def similarity(cat):
    """log2(RPM + 1) is monotonic, so its ranks are those of RPM; computed on it as stated."""
    vecs = [[math.log2(cat.lib[i][j]["rpm"] + 1) for i in range(len(cat.loci))]
            for j in range(len(cat.libs))]
    n = len(vecs)
    out = [[None] * n for _ in range(n)]
    for a in range(n):
        out[a][a] = 1
        for b in range(a + 1, n):
            rho = spearman(vecs[a], vecs[b])
            out[a][b] = out[b][a] = None if rho is None else round(rho, 3)
    return out


def select(cat, floor, max_detail, reserve=()):
    """(shown indices by largest group-average reads, detail index set, capped).

    Detail pages: the shown loci in `reserve` first (the miRNA loci, deepest first), then half
    the budget split evenly across the catalog classes (each class's deepest loci first), the
    rest by depth, so a rare class still gets pages."""
    key = [max((c.reads or 0.0) for c in cat.grp[i]) for i in range(len(cat.loci))]
    shown = sorted((i for i in range(len(cat.loci)) if key[i] >= floor),
                   key=lambda i: (-key[i], i))
    if len(shown) <= max_detail:
        return shown, set(shown), False, key
    by_cls = {}
    for i in shown:
        by_cls.setdefault(cat.loci[i]["cls"], []).append(i)
    quota = max_detail // (2 * len(by_cls))
    rs = set(reserve)
    chosen = set([i for i in shown if i in rs][:max_detail])
    for rows in by_cls.values():
        for i in rows[:quota]:
            if len(chosen) >= max_detail:
                break
            chosen.add(i)
    for i in shown:
        if len(chosen) >= max_detail:
            break
        chosen.add(i)
    return shown, chosen, True, key


# ---- figure data ----

PACK_ALPHABET = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz-_"
PACK_TOP = len(PACK_ALPHABET) - 1


def pack(values):
    """[max, text]: character k of PACK_ALPHABET = round(63 * v / max), trailing zeros dropped.

    One character per value instead of a JSON integer list (about 2.5 characters per value): the
    per-library strips are most of the catalog payload. Error at most max / 126. [0, ""] for all zero.
    """
    vals = [report_html._fin(v) for v in values]
    m = max(vals, default=0.0)
    if m <= 0:
        return [0, ""]
    ints = report_html._ints(vals, m, PACK_TOP)
    return [report_html._qmax(m), "".join(PACK_ALPHABET[max(0, min(PACK_TOP, i))] for i in ints)]


def unpack(pair, n=None):
    """Inverse of `pack`, padded with zeros to n values."""
    m, s = pair
    out = [PACK_ALPHABET.index(c) * m / PACK_TOP for c in s]
    return out + [0.0] * (n - len(out)) if n else out


def _strip(b):
    n = b["n_alns"]
    if not n:
        return {"n": 0}
    q = pack
    sz = {s: q([sum(b["sizes"][x][s][i] for x in "ACGU") for i in range(len(b["sizes"]["A"][s]))])
          for s in "+-"}
    ph = [p + m for p, m in zip(b["phasing"]["+"], b["phasing"]["-"])]
    pp = b["pingpong"]
    return {"n": n, "cv": {s: q(b["cov"][s]) for s in "+-"}, "sz": sz, "pp": q(pp),
            "ppn": report_html._n(sum(pp), 1), "ph": q(ph), "phn": report_html._n(sum(ph), 1)}


def _group_sig(sig):
    if not sig or "sz" not in sig:
        return sig
    sig["sz"] = dict({"lo": sig["sz"]["lo"], "max": 0}, **{b: [[], []] for b in "ACGU"})
    sig["ph"] = {s: [0, []] for s in "+-"}
    sig["pp"] = [0, []]
    sig["cv"]["+"] = sig["cv"]["-"] = [0, []]
    return sig


def _chunk_figures(bams, xms, gidx, factors, ngroups, items):
    """{name: {"L": ..., "G": [...]}} for (name, chrom, start, end, [dominant per group])."""
    out, failed, first = {}, 0, None
    fhs = [pysam.AlignmentFile(b, "rb") for b in bams]
    try:
        refs = [set(fh.references) for fh in fhs]
        for name, chrom, start, end, doms in items:
            try:
                strips, pools, B, nb = [], [[0, Counter(), Counter()] for _ in range(ngroups)], 1, 0
                for j, fh in enumerate(fhs):
                    if chrom in refs[j]:
                        n, keys, seqs = report_signals._accumulate(fh, chrom, start, end,
                                                                   xm_as_nh=xms[j])
                    else:
                        n, keys, seqs = 0, Counter(), Counter()
                    b = report_signals._build(n, keys, seqs, start, end, max_bins=COV_BINS)
                    B, nb = b["cov"]["bin"], len(b["cov"]["+"])
                    strips.append(_strip(b))
                    pool, f = pools[gidx[j]], factors[j]
                    pool[0] += n
                    for k, c in keys.items():
                        pool[1][k] += c * f
                    for k, w in seqs.items():
                        pool[2][k] += w * f
                G = [_group_sig(report_html._signals(report_signals._build(
                    p[0], p[1], p[2], start, end, dominant=doms[g], max_bins=COV_BINS)))
                    for g, p in enumerate(pools)]
                out[name] = {"L": {"s": start, "b": B, "nb": nb, "lib": strips}, "G": G}
            except Exception as e:     # one bad region must not sink the report
                failed += 1
                first = first or f"{name}: {type(e).__name__}: {e}"
                out[name] = {"L": {"err": 1}, "G": [{"err": 1}] * ngroups}
    finally:
        for fh in fhs:
            fh.close()
    return out, failed, first


def figures_for(cat, idx, threads=1):
    """Figure data of the catalog loci `idx`, every library read once per locus."""
    bams = [lib.bam for lib in cat.libs]
    xms = [samio.prefers_xm_as_nh(b) for b in bams]
    gpos = {g: k for k, g in enumerate(cat.groups)}
    gidx = [gpos[lib.group] for lib in cat.libs]
    sizes = {g: [lib.size for lib in cat.libs if lib.group == g] for g in cat.groups}
    mean = {g: (sum(v) / len(v) if len(v) > 1 else v[0]) for g, v in sizes.items()}
    factors = [1.0 if len(sizes[lib.group]) == 1 else
               mean[lib.group] / (len(sizes[lib.group]) * lib.size) for lib in cat.libs]
    items = []
    for i in idx:
        loc = cat.loci[i]
        doms = [c.dicer_call for c in cat.grp[i]]
        items.append((loc["name"], loc["chrom"], loc["start"], loc["end"], doms))
    chunks = [items[k:k + _CHUNK] for k in range(0, len(items), _CHUNK)]
    args = (bams, xms, gidx, factors, len(cat.groups))
    if threads > 1 and len(chunks) > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=min(threads, len(chunks))) as ex:
            results = list(ex.map(_chunk_figures, *zip(*[args + (ch,) for ch in chunks])))
    else:
        results = [_chunk_figures(*args, ch) for ch in chunks]
    out, failed, first = {}, 0, None
    for o, f, e in results:
        out.update(o)
        failed += f
        first = first or e
    if failed:
        log(f"report figures: {failed} locus/loci failed to read (left without figures); "
            f"first error: {first}", "WARN")
    return out


def library_profiles(cat, threads=1):
    """Whole-library read lengths, one BAM pass per library; libraries run side by side."""
    bams = [lib.bam for lib in cat.libs]
    if threads > 1 and len(bams) > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=min(threads, len(bams))) as ex:
            out = list(ex.map(report_signals.library_lengths, bams))
    else:
        out = [report_signals.library_lengths(b) for b in bams]
    return [o["counts"] for o in out]


# ---- payload and HTML ----

def _cls(c):
    return c or None


def payload(cat, sel, floor, figs, lengths, title, mirna=None, mirna_libs=0):
    shown, detail, capped, key = sel
    n = report_html._n
    G = len(cat.groups)
    rows, details, counts = [], {}, {}
    for pos, i in enumerate(shown):
        loc, libs, grp = cat.loci[i], cat.lib[i], cat.grp[i]
        cg = [None if x in ("NA", "") else x for x in
              (p.split("=", 1)[1] for p in loc["class_by_group"].split(","))]
        r = {"n": loc["name"], "h": loc["chrom"], "s": loc["start"], "e": loc["end"],
             "c": loc["cls"], "cg": cg,
             "dg": [int(loc[f"detected_{g}"]) for g in cat.groups],
             "kg": [int(loc[f"confirmed_{g}"]) for g in cat.groups],
             "t": int(loc["detected"]), "k": int(loc["confirmed"]), "x": int(loc["discordant"]),
             "m": int(loc["merged_from"]), "r": n(key[i], 1), "d": 1 if i in detail else 0}
        if cat.annotated and loc.get("annotation_support") in report_html._AN_OK:
            r["an"] = loc["annotation_support"]
        rows.append(r)
        counts[loc["cls"]] = counts.get(loc["cls"], 0) + 1
        if i not in detail:
            continue
        d = {"st": "".join(str(STATE_CODES.index(x["state"])) for x in libs),
             "rd": [n(x["reads"], 2) for x in libs], "rp": [n(x["rpm"], 2) for x in libs],
             "lc": [_cls(x["cls"]) for x in libs],
             "gr": [n(c.reads, 2) for c in grp], "gp": [n(c.reads_rpm, 2) for c in grp],
             "gc": [_cls(c.cls) for c in grp]}
        if cat.annotated and loc.get("annotation"):
            d["an"] = loc["annotation"]
        fg = figs.get(loc["name"])
        d["L"] = fg["L"] if fg else {"err": 1}
        d["G"] = fg["G"] if fg else [{"err": 1}] * G
        if mirna and i in mirna:
            d["mi"] = mirna[i]
        details[str(pos)] = d
    by_group = {g: {} for g in cat.groups}
    for i, loc in enumerate(cat.loci):
        for g in cat.groups:
            if int(loc[f"detected_{g}"]) > 0:
                by_group[g][loc["cls"]] = by_group[g].get(loc["cls"], 0) + 1
    libs = []
    for j, lib in enumerate(cat.libs):
        e = {"s": lib.sample, "g": cat.groups.index(lib.group), "t": n(lib.size, 1),
             "cr": n(sum(cat.lib[i][j]["reads"] for i in range(len(cat.loci))), 1)}
        if lengths:
            e["lq"] = [n(v, 2) for v in lengths[j]]
        libs.append(e)
    S = dict(rt.STRINGS, **CATALOG_STRINGS)
    meta = {"mode": "catalog", "title": title, "kingdom": cat.kingdom,
            "version": version.__version__, "github": S["ui.about.github"],
            "tagline": S["ui.about.tagline"],
            "install": [S["ui.about.install.1"], S["ui.about.install.2"]],
            "kt": rt.kingdom_text(cat.kingdom), "n_total": len(cat.loci),
            "n_hidden": len(cat.loci) - len(shown), "floor": n(floor, 2),
            "n_detail": len(detail), "capped": bool(capped), "n_libs": len(cat.libs)}
    if cat.annotated:
        meta["annotated"] = 1
    if mirna_libs:
        meta["mirna_libs"] = mirna_libs
    return {"strings": S, "groups": cat.groups, "libs": libs, "sim": similarity(cat),
            "counts": counts, "by_group": by_group, "rows": rows, "details": details,
            "meta": meta}


def catalog_js():
    app = report_html._read("app.js")
    if app.count(_BOOT) != 1:
        raise RuntimeError("app.js start-up block not found: catalog.js cannot be spliced in")
    return app.replace(_BOOT, report_html._read("catalog.js"))


def build_html(data, title, kingdom, out_path):
    text = json.dumps(data, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")
    parts = {"CSS": report_html._font_faces() + report_html._read("report.css")
             + report_html._read("catalog.css"),
             "JS": catalog_js(), "DATA": text,
             "TITLE": html.escape(title or CATALOG_STRINGS["cat.title.default"]),
             "FOOTER": html.escape(CATALOG_STRINGS["cat.footer"])}
    out = re.sub(r"%%(CSS|JS|DATA|TITLE|FOOTER)%%", lambda m: parts[m.group(1)],
                 report_html._read("template.html"))
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(out)


def _check(args):
    for attr, flag in _REFUSED:
        v = getattr(args, attr, None)
        if v:
            _fail(f"{flag} does not apply with --catalog (it is a single-library option)")
    floor = args.min_reads if getattr(args, "min_reads_given", False) else DEFAULT_MIN_READS
    cap = args.max_detail if getattr(args, "max_detail_given", False) else DEFAULT_MAX_DETAIL
    if cap < 0:
        _fail(f"--max-detail must be 0 or more (got {cap})")
    if not math.isfinite(floor) or floor < 0:
        _fail(f"--min-reads must be a finite number, 0 or more (got {floor})")
    if args.threads < 1:
        _fail(f"--threads must be 1 or more (got {args.threads})")
    return floor, cap


def run(args):
    import time
    t0 = time.time()
    floor, cap = _check(args)
    cat = load(args.catalog)
    for lib in cat.libs:
        if not os.path.isfile(lib.bam):
            _fail(f"BAM of library {lib.sample!r} not found: {lib.bam}")
        try:
            with pysam.AlignmentFile(lib.bam, "rb") as fh:
                ok = fh.check_index()
        except (ValueError, OSError) as e:
            _fail(f"BAM index not usable for library {lib.sample!r} ({lib.bam}): {e}")
        if not ok:
            _fail(f"BAM index not found for library {lib.sample!r}: {lib.bam}")
    tables, src = report_catalog_mirna.find_tables(
        [lib.sample for lib in cat.libs], _run_json(args.catalog), args.catalog,
        getattr(args, "mirna_dir", None))
    hits = report_catalog_mirna.match(cat.loci, report_catalog_mirna.load_tables(tables))
    if tables:
        log(f"report: miRNA predictions of {len(tables)} of {len(cat.libs)} libraries (from "
            f"{src}); {len(hits)} catalog loci overlap one", "INFO")
    else:
        log("report: no miRNA tables found (<sample>.mirna.tsv beside each mirna_bed of the "
            "sample sheet, or --mirna-dir): the pages have no hairpins", "INFO")
    # the miRNA loci (any group calls miRNA, or a library's prediction passed) keep their pages
    reserve = {i for i, rows in hits.items()
               if cat.loci[i]["cls"] == "miRNA" or any(c.cls == "miRNA" for c in cat.grp[i])
               or any(r.result == "Pass" for _, r in rows)}
    reserve |= {i for i, loc in enumerate(cat.loci) if loc["cls"] == "miRNA"}
    sel = select(cat, floor, cap, reserve=reserve)
    shown, detail, capped, _ = sel
    log(f"report: {len(cat.libs)} libraries in {len(cat.groups)} group(s); {len(shown)} of "
        f"{len(cat.loci)} catalog loci shown, {len(detail)} with figures", "INFO")
    if capped:
        log(f"report: figures capped at {cap} loci (each class keeps a share); raise "
            f"--max-detail to include more", "WARN")
    lengths = None
    if not getattr(args, "no_library_qc", False):
        log("report: read-length profile of each library (one pass per BAM)...", "INFO")
        lengths = library_profiles(cat, threads=args.threads)
    t1 = time.time()
    figs = figures_for(cat, [i for i in shown if i in detail], threads=args.threads)
    mi = report_catalog_mirna.build([lib.bam for lib in cat.libs], hits,
                                    [i for i in shown if i in detail], threads=args.threads)
    if hits:
        log(f"report: {len(mi)} loci with figures have miRNA hairpins", "INFO")
    t2 = time.time()
    title = args.title or CATALOG_STRINGS["cat.title.default"]
    data = payload(cat, sel, floor, figs, lengths, title, mirna=mi, mirna_libs=len(tables))
    os.makedirs(args.outdir, exist_ok=True)
    out = os.path.join(args.outdir, f"{args.prefix}.report.html")
    build_html(data, title, cat.kingdom, out)
    total = os.path.getsize(out)
    log(f"report: {total / 1024 ** 2:.1f} MiB; library profiles {t1 - t0:.0f} s, figures "
        f"{t2 - t1:.0f} s ({len(figs)} loci x {len(cat.libs)} libraries)", "INFO")
    if total > _SIZE_WARN_BYTES:
        log(f"report: the file is {total / 1024 ** 2:.0f} MiB and may be slow to open; lower "
            f"--max-detail to shrink it", "WARN")
    log(f"report written: {out}", "INFO")
