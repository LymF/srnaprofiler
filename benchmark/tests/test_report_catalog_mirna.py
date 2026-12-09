"""report --catalog: miRNA predictions of every library on the locus page (report_catalog_mirna)."""
import json
import os
import random
import sys

import pytest

sys.path.insert(0, os.path.dirname(__file__))
from test_classify_samples import bam, block, run, sheet  # noqa: E402
from test_report_catalog import payload_of, report  # noqa: E402

import report_catalog_mirna as rcm  # noqa: E402
import report_mirna  # noqa: E402
import srnaprofiler  # noqa: E402

COLS = ["name", "chrom", "start", "end", "strand", "engine", "mature_seq", "mature_len", "star_seq",
        "star_len", "precursor_seq", "precursor_len", "mature_start", "mature_end", "star_start",
        "star_end", "result", "flags", "mismatches", "bulges", "mature_reads", "star_reads",
        "total_reads", "precision", "mirdeep_score", "mirdeep_prob", "rfam_alert", "randfold",
        "mirbase_hit", "mirbase_same_seed"]


def pred(name, start, end, result, mature_reads, strand="+", flags="", seed=7):
    """A miRNA table row whose precursor is the core [start, end) plus 25 nt each side."""
    rng = random.Random(seed)
    L = end - start + 50
    seq = "".join(rng.choice("ACGU") for _ in range(L))
    m = seq[35:56]
    st = seq[L - 56:L - 35]
    return {"name": name, "chrom": "c1", "start": start, "end": end, "strand": strand,
            "engine": "mirdeep2", "mature_seq": m, "mature_len": 21, "star_seq": st, "star_len": 21,
            "precursor_seq": seq, "precursor_len": L, "mature_start": 36, "mature_end": 56,
            "star_start": L - 55, "star_end": L - 35, "result": result, "flags": flags or "NA",
            "mismatches": 2, "bulges": 0, "mature_reads": mature_reads, "star_reads": 3,
            "total_reads": mature_reads + 3, "precision": 90, "mirdeep_score": 4.2,
            "mirdeep_prob": "NA", "rfam_alert": "-", "randfold": "yes", "mirbase_hit": "-",
            "mirbase_same_seed": "-"}


def write_table(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\t".join(COLS) + "\n" + "".join(
        "\t".join(str(r[c]) for c in COLS) + "\n" for r in rows))
    return path


# ---- where the tables are ----

def test_find_tables_by_dir_and_by_sheet(tmp_path):
    t = write_table(tmp_path / "m" / "a" / "a.mirna.tsv", [pred("p", 2990, 3091, "Pass", 5)])
    write_table(tmp_path / "m" / "b.mirna.tsv", [pred("q", 2990, 3091, "Fail", 5)])
    got, src = rcm.find_tables(["a", "b", "c"], {}, str(tmp_path / "x.catalog.tsv"),
                               mirna_dir=str(tmp_path / "m"))
    assert got == {0: str(t), 1: str(tmp_path / "m" / "b.mirna.tsv")} and "--mirna-dir" in src
    # the sample sheet recorded in run.json: <sample>.mirna.tsv beside its mirna_bed
    b = bam(tmp_path, "a", block(1000))
    (tmp_path / "m" / "a" / "a.mirna_loci.bed").write_text("")
    sh = sheet(tmp_path, [("sample", "bam", "mirna_bed"), ("a", b, "m/a/a.mirna_loci.bed")])
    res = tmp_path / "res"
    res.mkdir()
    got, src = rcm.find_tables(["a"], {"samples": sh.name}, str(res / "x.catalog.tsv"))
    assert got == {0: str(t)} and sh.name in src
    assert rcm.find_tables(["a"], {}, str(res / "x.catalog.tsv")) == ({}, None)


def test_match_keeps_one_per_library_a_pass_first_and_the_strand():
    loci = [{"chrom": "c1", "start": 3000, "end": 3091, "strand_call": "+"},
            {"chrom": "c1", "start": 1000, "end": 1091, "strand_call": "."}]
    rows = lambda *r: [report_mirna.Row(**{k: v for k, v in x.items() if k in (
        "name", "chrom", "start", "end", "strand", "result", "mature_reads")}) for x in r]
    tables = {0: rows(pred("a_fail", 2990, 3091, "Fail", 90), pred("a_pass", 2995, 3091, "Pass", 10)),
              1: rows(pred("b_minus", 2990, 3091, "Pass", 50, strand="-")),
              2: rows(pred("c_other", 1050, 1150, "Fail", 4, strand="-"))}
    hit = rcm.match(loci, tables)
    assert [(j, r.name) for j, r in hit[0]] == [(0, "a_pass")]      # minus-strand b is left out
    assert [(j, r.name) for j, r in hit[1]] == [(2, "c_other")]     # no locus strand: any strand


# ---- the report ----

@pytest.fixture(scope="module")
def mirna_run(tmp_path_factory):
    """ctrl c1, c2 = block(1000); inf t1, t2 = block(1000) + block(3000). t1 has a passing
    prediction over the 3000 block, t2 a failing one there, c1 a failing one over the 1000 block."""
    tmp = tmp_path_factory.mktemp("mir")
    lines = [("sample", "bam", "group")]
    for n in ("c1", "c2", "t1", "t2"):
        reads = block(1000) if n.startswith("c") else block(1000) + block(3000)
        lines.append((n, bam(tmp, n, reads), "ctrl" if n.startswith("c") else "inf"))
    out = tmp / "res"
    run(out, "coh", "--samples", sheet(tmp, lines))
    md = tmp / "mirna"
    write_table(md / "t1" / "t1.mirna.tsv", [pred("t1_1", 2990, 3091, "Pass", 40)])
    write_table(md / "t2" / "t2.mirna.tsv",
                [pred("t2_1", 2990, 3091, "Fail", 12, flags="Less than 10 reads in a single library")])
    write_table(md / "c1" / "c1.mirna.tsv", [pred("c1_1", 990, 1091, "Fail", 3, seed=9)])
    html = report(tmp / "rep", "--catalog", out / "coh.catalog.tsv", "--no-library-qc",
                  "--mirna-dir", md, "--max-detail", "1")
    return payload_of(html), out


def _page(data, where):
    k = [i for i, r in enumerate(data["rows"]) if f":{where}-" in r["n"]][0]
    return data["rows"][k], data["details"].get(str(k))


def test_mirna_locus_keeps_its_page_and_lists_every_library(mirna_run):
    data, _ = mirna_run
    libs = [lib["s"] for lib in data["libs"]]
    r3, d3 = _page(data, 3000)
    r1, d1 = _page(data, 1000)
    # --max-detail 1: the deeper 1000 locus would win on depth, the passing prediction keeps 3000
    assert r3["d"] == 1 and d3 is not None and r1["d"] == 0 and d1 is None
    mi = d3["mi"]
    assert [libs[p[0]] for p in mi["pr"]] == ["t1", "t2"]
    assert [p[2] for p in mi["pr"]] == ["Pass", "Fail"]
    assert mi["pr"][1][6] == "Less than 10 reads in a single library"
    assert mi["b"] == 0                                       # the Pass is drawn first
    assert len(mi["P"]) == 1 and len(mi["f"]) == 2            # one precursor, folded once
    f = mi["f"][mi["pr"][0][7]]
    assert f["p"] == 0 and "seq" not in f and "t" not in f and "pc" not in f
    assert sum(x[3] for x in f["rd"]) > 0                     # t1's own reads in the precursor
    st = mi["P"][0]
    assert len(st["seq"]) == 151
    if report_mirna.fold_tool_missing():
        assert st["ns"] == "m" and "db" not in st
    else:
        assert len(st["db"]) == 151
    assert data["meta"]["mirna_libs"] == 3
    assert data["strings"]["mi.title"] == "Hairpin predicted by miRDeep2"


def test_reads_are_those_of_each_library(mirna_run, tmp_path):
    data, _ = mirna_run
    _, d3 = _page(data, 3000)
    f1, f2 = (d3["mi"]["f"][p[7]] for p in d3["mi"]["pr"])
    # t1 and t2 hold the same block: the same reads, each from its own BAM
    assert sum(x[3] for x in f1["rd"]) == sum(x[3] for x in f2["rd"]) > 0


def test_without_tables_there_is_no_hairpin(tmp_path):
    lines = [("sample", "bam", "group")]
    for n in ("a", "b"):
        lines.append((n, bam(tmp_path, n, block(1000)), "g"))
    out = tmp_path / "res"
    run(out, "x", "--samples", sheet(tmp_path, lines))
    data = payload_of(report(tmp_path / "rep", "--catalog", out / "x.catalog.tsv", "--no-library-qc"))
    assert not any("mi" in d for d in data["details"].values())
    assert "mirna_libs" not in data["meta"]


def test_mirna_dir_is_refused_with_clusters(tmp_path):
    args = srnaprofiler.build_parser().parse_args(
        ["report", "-o", str(tmp_path), "--clusters", "x", "--bam", "y", "--mirna-dir", "z"])
    with pytest.raises(SystemExit, match="--mirna-dir"):
        args.func(args)


# ---- the page (JavaScriptCore stub DOM) ----

MI_PROBE = """
var lst = H.id("sec-clusters");
H.click(H.byClass(lst, "row", "tr").filter(function (t) { return H.text(t).indexOf(":3000-") >= 0; })[0]);
var det = H.id("sec-detail");
var res = {};
var tables = H.all(det, "table");
var mt = tables.filter(function (t) { return H.text(t).indexOf(S["cat.mi.th.res"]) >= 0; })[0];
var trs = H.all(H.all(mt, "tbody")[0], "tr");
res.rows = trs.map(function (t) { return H.all(t, "td").map(H.text); });
res.titles = H.byClass(det, "rpt-srna-fig", "section").map(function (f) { return H.text(H.all(f, "h3")[0]); });
function drawn() { return H.byClass(det, "rpt-srna-note", "p").map(H.text).filter(function (t) { return t.indexOf("Drawn:") === 0; })[0]; }
res.drawn0 = drawn();
res.current0 = trs.map(function (t) { return t.getAttribute("aria-current"); });
var sel = H.all(det, "select").filter(function (s) { return s.getAttribute("aria-label") === S["cat.mi.select"]; })[0];
res.opts = H.all(sel, "option").map(H.text);
H.setValue(sel, "1");
res.drawn1 = drawn();
H.click(trs[0]);
res.drawn2 = drawn();
res.hairpins = H.byClass(det, "rpt-srna-fig", "section").filter(function (f) {
  return H.text(H.all(f, "h3")[0]).indexOf(S["mi.title"]) === 0; }).length;
// a click anywhere along a heatmap row opens that library
var ph = H.byClass(det, "rpt-srna-fig", "section").filter(function (f) {
  return H.text(H.all(f, "h3")[0]).indexOf(S["cat.fig.ph"]) === 0; })[0];
var btn = H.byClass(ph, "rpt-cat-rowbtn", "rect")[2];
var y = parseFloat(btn.getAttribute("y"));
var hit = H.byClass(ph, "rpt-srna-hit", "rect")[150];   // group inf (100 columns per group)
H.fire(hit, "click", {clientY: 20 + y + 5});
res.expanded = H.byClass(ph, "rpt-cat-rowbtn", "rect").map(function (b) { return b.getAttribute("aria-expanded"); });
return res;
"""


def test_mirna_section_in_the_page(mirna_run, tmp_path):
    import report_catalog
    from test_html_report_js import run_js
    data, _ = mirna_run
    if not __import__("shutil").which("osascript"):
        pytest.skip("needs osascript (JavaScriptCore)")
    probe = "var S = " + json.dumps(data["strings"]) + ";\n" + MI_PROBE
    r = run_js(tmp_path, json.dumps(data), probe, app=report_catalog.catalog_js())
    S = data["strings"]
    assert [row[0] for row in r["rows"]] == ["t1", "t2"]
    assert r["rows"][0][2] == S["cat.mi.pass"] and r["rows"][1][2] == S["cat.mi.fail"]
    assert r["rows"][1][6] == "Less than 10 reads in a single library"
    assert r["hairpins"] == 1
    assert "t1's prediction t1_1" in r["drawn0"] and r["current0"] == ["true", "false"]
    assert len(r["opts"]) == 2 and "t2" in r["opts"][1]
    assert "t2's prediction t2_1" in r["drawn1"]
    assert "t1's prediction t1_1" in r["drawn2"]
    assert r["expanded"] == ["false", "false", "true", "false"]
    text = " ".join(str(v) for k, v in S.items() if k.startswith("cat.mi.") or k == "mi.title").lower()
    assert "confirmed" not in text and "predicted by mirdeep2" in text and "animal criteria" in text
