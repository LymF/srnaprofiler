"""report --catalog front end (report_assets/catalog.js spliced into app.js) under the
JavaScriptCore stub DOM. A real browser check is separate (see the plan)."""
import json
import os
import re
import shutil
import sys

import pytest

sys.path.insert(0, os.path.dirname(__file__))
from test_classify_samples import bam, block, run, sheet  # noqa: E402
from test_html_report_js import JsError, run_js  # noqa: E402
from test_report_catalog import payload_of, report  # noqa: E402

import report_catalog  # noqa: E402
from report_catalog_text import CATALOG_STRINGS  # noqa: E402
import report_text  # noqa: E402

pytestmark = pytest.mark.skipif(shutil.which("osascript") is None,
                                reason="needs osascript (JavaScriptCore)")

HERE = os.path.dirname(os.path.abspath(__file__))
CAT_JS = open(os.path.join(HERE, "..", "..", "report_assets", "catalog.js"), encoding="utf-8").read()


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    """ctrl c1, c2 = block(1000); inf t1, t2 = block(1000) + block(3000); t2 also block(5000)."""
    tmp = tmp_path_factory.mktemp("cjs")
    lines = [("sample", "bam", "group")]
    for n in ("c1", "c2", "t1", "t2"):
        reads = block(1000) if n.startswith("c") else block(1000) + block(3000)
        lines.append((n, bam(tmp, n, reads), "ctrl" if n.startswith("c") else "inf"))
    out = tmp / "res"
    run(out, "coh", "--samples", sheet(tmp, lines))
    return payload_of(report(tmp / "rep", "--catalog", out / "coh.catalog.tsv"))


PROBE = """
var res = {};
res.tabs = H.all(H.id("tabs"), "button").map(H.text);
res.active0 = H.active();
var ov = H.id("sec-overview");
res.ov = H.counts(ov);
res.ovText = H.text(ov);
var lst = H.id("sec-clusters");
function nrows() { return H.byClass(lst, "row", "tr").length; }
res.rows = nrows();
H.click(H.buttons(lst, S["cat.f.one"])[0]);
res.one = nrows();
H.click(H.buttons(lst, S["cat.f.one"])[0]);
H.click(H.buttons(lst, S["cat.f.var"])[0]);
res.vr = H.byClass(lst, "rpt-srna-empty", "p").length;
H.click(H.buttons(lst, S["cat.f.var"])[0]);
H.click(H.buttons(lst, S["cat.f.disc"])[0]);
res.disc = nrows();
H.click(H.buttons(lst, S["cat.f.disc"])[0]);
H.setValue(H.all(lst, "select")[0], "name");
res.first = H.text(H.all(H.byClass(lst, "row", "tr")[0], "strong")[0]);
var rowEl = H.byClass(lst, "row", "tr").filter(function (t) { return H.text(t).indexOf(":3000-") >= 0; })[0];
H.click(rowEl);
var det = H.id("sec-detail");
res.active1 = H.active();
res.detail = H.counts(det);
res.detailText = H.text(det);
res.figs = H.byClass(det, "rpt-srna-fig", "section").map(function (f) {
  return H.text(H.all(f, "h3")[0]); });
res.states = H.byClass(det, "rpt-cat-st", "span").map(H.text);
var gsel = H.all(det, "select")[0];
res.groupOpts = H.all(gsel, "option").map(H.text);
res.groupSel = H.all(gsel, "option").filter(function (o) { return o.hasAttribute("selected"); }).map(H.text);
H.setValue(gsel, "0");
res.afterCtrl = H.text(det).indexOf(S["ui.fig.noreads"]) >= 0;
H.setValue(gsel, "1");
res.afterInf = H.byClass(det, "rpt-srna-fig", "section").length;
H.click(H.buttons(det, S["cat.locus.back"])[0]);
res.active2 = H.active();
res.script = H.doc("script").length;
return res;
"""


def probe(d, body=PROBE):
    return "var S = " + json.dumps(d["strings"]) + ";\n" + body


def test_catalog_views(tmp_path, data):
    r = run_js(tmp_path, json.dumps(data), probe(data), app=report_catalog.catalog_js())
    S = data["strings"]
    assert r["tabs"] == [S["ui.about.title"], S["ui.tab.overview"], S["ui.tab.clusters"]]
    assert S["ui.tab.clusters"] == "Loci"
    assert r["active0"] == ["overview"]
    assert r["ov"]["svg"] >= 3                       # lengths strips, heatmap, class bars
    assert "c1" in r["ovText"] and "inf" in r["ovText"]
    assert r["rows"] == 2 and r["one"] == 1 and r["vr"] == 1 and r["disc"] == 0
    assert r["first"].startswith("c1:1000")
    assert r["active1"] == ["detail"] and r["active2"] == ["clusters"]
    want = [S["cat.fig.rpm"], S["cat.fig.cov"], S["cat.fig.sizes"], S["cat.fig.pp"], S["cat.fig.ph"]]
    titles = [t for t in r["figs"]]
    for w in want:
        assert any(t.startswith(w) for t in titles), w
    assert r["states"] == [S["cat.state.absent"]] * 2 + [S["cat.state.confirmed"]] * 2
    assert r["groupOpts"] == ["ctrl", "inf"] and r["groupSel"] == ["inf"]    # the first group that detects it
    assert r["afterCtrl"] is True
    assert r["afterInf"] >= 8                        # 5 per-library + ends, logo, sequences
    assert r["script"] == 0


def test_catalog_js_keys_exist():
    code = re.sub(r"(?m)^\s*//.*$", "", CAT_JS)
    strings = dict(report_text.STRINGS, **CATALOG_STRINGS)
    keys = set(re.findall(r'\bT\("([^"]+)"', code)) | set(re.findall(r'"((?:cat|ui)\.[\w.]+)"', code))
    missing = [k for k in keys if not k.endswith(".") and k not in strings]
    assert not missing
    for st in report_catalog.STATE_CODES:
        assert f"cat.state.{st}" in strings and f"cat.state.tip.{st}" in strings


def test_catalog_js_has_no_hardcoded_english():
    code = re.sub(r"(?m)^\s*//.*$", "", CAT_JS)
    pat = re.compile(r'"([A-Za-z][A-Za-z\' ,.:;!?]*[A-Za-z]) ?"')
    bad = [m.group(1) for m in pat.finditer(code) if " " in m.group(1).strip()
           and m.group(1).split()[0] not in ("rpt-cat-st", "mk-area")]
    assert bad == []


def test_no_overclaiming_words():
    text = " ".join(CATALOG_STRINGS.values()).lower()
    for word in ("proves", "proof that", "demonstrates", "significant"):
        assert word not in text.replace("not proof", "").replace("not evidence", "")


def test_without_figures_the_page_says_so(tmp_path, data):
    d = json.loads(json.dumps(data))
    for r in d["rows"]:
        r["d"] = 0
    d["details"] = {}
    body = """
var lst = H.id("sec-clusters");
var rowsEl = H.all(H.all(lst, "tbody")[0], "tr");
return {clickable: H.byClass(lst, "row", "tr").length, text: H.text(lst)};
"""
    r = run_js(tmp_path, json.dumps(d), probe(d, body), app=report_catalog.catalog_js())
    assert r["clickable"] == 0 and d["strings"]["cat.row.nodetail"] in r["text"]


LIBFIG_PROBE = """
var lst = H.id("sec-clusters");
H.click(H.byClass(lst, "row", "tr").filter(function (t) { return H.text(t).indexOf(":3000-") >= 0; })[0]);
var det = H.id("sec-detail");
function figs() { return H.byClass(det, "rpt-srna-fig", "section"); }
function fig(title) { return figs().filter(function (f) { return H.text(H.all(f, "h3")[0]).indexOf(title) === 0; })[0]; }
var res = {};
[S["cat.fig.cov"], S["cat.fig.sizes"], S["cat.fig.pp"], S["cat.fig.ph"]].forEach(function (t, k) {
  var f = fig(t);
  res["rows" + k] = H.byClass(f, "rpt-cat-rowbtn", "rect").length;
  res["means" + k] = H.byClass(f, "mean", "path").length;
  res["heat" + k] = H.byClass(f, "rpt-cat-heat", "rect").length;
});
var ph = fig(S["cat.fig.ph"]);
var b0 = H.byClass(ph, "rpt-cat-rowbtn", "rect");
res.h0 = H.all(ph, "svg")[0].getAttribute("height");
H.click(b0[2]);
var b1 = H.byClass(ph, "rpt-cat-rowbtn", "rect");
res.open1 = b1.map(function (b) { return b.getAttribute("aria-expanded"); });
res.openBoxes1 = H.byClass(ph, "rpt-cat-open", "rect").length;
res.h1 = H.all(ph, "svg")[0].getAttribute("height");
H.key(b1[3], "Enter");
var b2 = H.byClass(ph, "rpt-cat-rowbtn", "rect");
res.open2 = b2.map(function (b) { return b.getAttribute("aria-expanded"); });
res.openBoxes2 = H.byClass(ph, "rpt-cat-open", "rect").length;
H.click(b2[3]);
res.openBoxes3 = H.byClass(ph, "rpt-cat-open", "rect").length;
res.base = H.byClass(ph, "base", "line").length;
// the table holds the normalised values (fold over mean)
H.click(H.buttons(ph, S["ui.fig.table"])[0]);
var trs = H.all(H.byClass(ph, "rpt-srna-fig__table", "div")[0], "tr");
res.thead = H.all(trs[0], "th").map(H.text);
res.cells = trs.slice(1).map(function (tr) { return H.all(tr, "td").map(H.text); });
H.click(H.buttons(ph, S["ui.fig.chart"])[0]);
H.click(H.buttons(ph, S["ui.fig.svg"])[0]);
res.blob = (H.stats().lastBlob || "").length;
var sz = fig(S["cat.fig.sizes"]);
H.click(H.buttons(sz, S["ui.fig.table"])[0]);
res.szcells = H.all(H.byClass(sz, "rpt-srna-fig__table", "div")[0], "td").map(H.text);
return res;
"""


def test_library_figures_group_panels_heatmap_and_expand(tmp_path, data):
    r = run_js(tmp_path, json.dumps(data), probe(data, LIBFIG_PROBE), app=report_catalog.catalog_js())
    for k in range(4):
        assert r[f"rows{k}"] == 4                      # one heatmap row (and button) per library
        assert r[f"means{k}"] >= 1                     # a group mean line
    loc = [k for k, row in enumerate(data["rows"]) if ":3000-" in row["n"]][0]
    nb = data["details"][str(loc)]["L"]["nb"]
    assert r["heat0"] == 4 * nb and r["heat2"] == 4 * 30 and r["heat3"] == 4 * 100
    assert r["open1"] == ["false", "false", "true", "false"] and r["openBoxes1"] == 1
    assert int(r["h1"]) > int(r["h0"])                 # the opened library adds its own plot
    assert r["open2"] == ["false", "false", "false", "true"] and r["openBoxes2"] == 1   # one at a time
    assert r["openBoxes3"] == 0                        # a second click closes it
    assert r["base"] >= 1                              # the fold = 1 reference line
    assert len(r["thead"]) == 1 + 4 and len(r["cells"]) == 100
    # the libraries with reads (inf) average 1x over the 100 distances
    for col in (3, 4):
        vals = [float(c[col].replace("×", "")) for c in r["cells"]
                if c[col] != data["strings"]["ui.na"]]
        if vals:
            assert abs(sum(vals) / len(vals) - 1) < 0.1
    assert r["blob"] > 1000
    assert any("%" in c for c in r["szcells"])       # read sizes as shares of the library's reads
