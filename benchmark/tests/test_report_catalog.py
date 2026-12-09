"""report --catalog: the joint report of a classify --samples run."""
import json
import os
import re
import sys

import pytest

sys.path.insert(0, os.path.dirname(__file__))
from test_classify_samples import bam, block, rows, run, sheet  # noqa: E402

import report_catalog  # noqa: E402
import report_html  # noqa: E402
import srnaprofiler  # noqa: E402


def payload_of(path):
    m = re.search(r'<script type="application/json" id="report-data">(.*?)</script>',
                  open(path, encoding="utf-8").read(), re.S)
    return json.loads(m.group(1))


def report(out, *extra):
    argv = ["report", "-o", str(out), "-p", "rep", *map(str, extra)]
    args = srnaprofiler.build_parser().parse_args(argv)
    args.func(args)
    return out / "rep.report.html"


@pytest.fixture(scope="module")
def cohort(tmp_path_factory):
    """c1, c2 (ctrl) = block(1000); t1, t2 (inf) = block(1000) + block(3000)."""
    tmp = tmp_path_factory.mktemp("coh")
    lines = [("sample", "bam", "group")]
    for n in ("c1", "c2", "t1", "t2"):
        reads = block(1000) if n.startswith("c") else block(1000) + block(3000)
        lines.append((n, bam(tmp, n, reads), "ctrl" if n.startswith("c") else "inf"))
    out = tmp / "res"
    run(out, "coh", "--samples", sheet(tmp, lines))
    html = report(tmp / "rep", "--catalog", out / "coh.catalog.tsv", "--no-library-qc")
    return out, payload_of(html), html


# ---- CLI ----

def test_catalog_and_clusters_are_exclusive(tmp_path):
    with pytest.raises(SystemExit):
        srnaprofiler.build_parser().parse_args(
            ["report", "-o", "o", "--catalog", "a.catalog.tsv", "--clusters", "b", "--bam", "c"])
    with pytest.raises(SystemExit):
        srnaprofiler.build_parser().parse_args(["report", "-o", "o"])


def test_clusters_still_needs_bam(tmp_path):
    args = srnaprofiler.build_parser().parse_args(["report", "-o", str(tmp_path), "--clusters", "x"])
    with pytest.raises(SystemExit, match="--bam"):
        args.func(args)


def test_missing_sibling_is_named(cohort, tmp_path):
    out, _, _ = cohort
    import shutil
    for suf in ("catalog.tsv", "groups.tsv", "libraries.tsv", "run.json"):
        shutil.copy(out / f"coh.{suf}", tmp_path / f"coh.{suf}")
    with pytest.raises(SystemExit, match="coh.counts.tsv"):
        report(tmp_path / "o", "--catalog", tmp_path / "coh.catalog.tsv")


@pytest.mark.parametrize("extra", [["--annotation", "te:x.out"], ["--mirna", "m.tsv"],
                                   ["--fragments", "f.tsv"]])
def test_single_library_options_are_refused(cohort, tmp_path, extra):
    out, _, _ = cohort
    with pytest.raises(SystemExit, match=extra[0]):
        report(tmp_path / "o", "--catalog", out / "coh.catalog.tsv", *extra)


# ---- numbers ----

def test_spearman_by_hand():
    assert report_catalog.spearman([1, 2, 3, 4], [1, 3, 2, 4]) == pytest.approx(0.8)
    # ties take the mean rank: ranks x (1.5, 1.5, 3, 4), y (1, 2, 3, 4)
    assert report_catalog.spearman([5, 5, 7, 9], [1, 2, 3, 4]) == pytest.approx(0.9486833)
    assert report_catalog.spearman([1, 1, 1], [1, 2, 3]) is None


# ---- payload ----

def test_payload_shape(cohort):
    out, d, _ = cohort
    assert d["meta"]["mode"] == "catalog"
    assert d["groups"] == ["ctrl", "inf"]
    assert [lib["s"] for lib in d["libs"]] == ["c1", "c2", "t1", "t2"]
    assert [lib["g"] for lib in d["libs"]] == [0, 0, 1, 1]
    by = {r["s"]: r for r in d["rows"]}
    assert set(by) == {1000, 3000}
    assert by[3000]["dg"] == [0, 2] and by[1000]["dg"] == [2, 2]
    assert by[3000]["cg"][0] is None
    sim = d["sim"]
    assert len(sim) == 4 and all(sim[i][i] == 1 for i in range(4))


def test_states_and_library_numbers_come_from_the_tables(cohort):
    out, d, _ = cohort
    i = next(k for k, r in enumerate(d["rows"]) if r["s"] == 3000)
    det = d["details"][str(i)]
    libs = [r for r in rows(out / "coh.libraries.tsv") if r["start"] == "3000"]
    codes = report_catalog.STATE_CODES
    assert det["st"] == "".join(str(codes.index(r["state"])) for r in libs)
    assert det["rd"] == [float(r["reads"]) for r in libs]


def test_library_strip_agrees_with_classify(cohort):
    """The reads drawn for a library are the reads classify counted there."""
    out, d, _ = cohort
    i = next(k for k, r in enumerate(d["rows"]) if r["s"] == 3000)
    L = d["details"][str(i)]["L"]
    for j, r in enumerate(x for x in rows(out / "coh.libraries.tsv") if x["start"] == "3000"):
        lib = L["lib"][j]
        assert lib["n"] == round(float(r["reads"]))            # unique reads: lines == 1/NH mass
        if not lib["n"]:
            continue
        sz = sum(report_catalog.unpack(lib["sz"]["+"]) + report_catalog.unpack(lib["sz"]["-"]))
        assert sz == pytest.approx(float(r["reads"]), abs=0.2 + 0.01 * float(r["reads"]))


def test_group_pool_weighs_each_library_the_same(tmp_path):
    """B has every read twice (double depth): pooled, each sequence weighs 0.75*1 + 0.375*2."""
    a = bam(tmp_path, "a", block(1000))
    b = bam(tmp_path, "b", block(1000) * 2)
    out = tmp_path / "res"
    run(out, "coh", "--samples", sheet(tmp_path, [("sample", "bam"), ("a", a), ("b", b)]))
    d = payload_of(report(tmp_path / "rep", "--catalog", out / "coh.catalog.tsv", "--no-library-qc"))
    sig = d["details"]["0"]["G"][0]
    assert {q[3] for q in sig["sq"]} == {1.5}


def test_one_library_group_figures_match_the_single_report(tmp_path):
    import report_signals
    a = bam(tmp_path, "a", block(1000) + block(3000))
    out = tmp_path / "res"
    run(out, "coh", "--samples", sheet(tmp_path, [("sample", "bam"), ("a", a)]))
    d = payload_of(report(tmp_path / "rep", "--catalog", out / "coh.catalog.tsv", "--no-library-qc"))
    for i, r in enumerate(d["rows"]):
        g = d["details"][str(i)]["G"][0]
        c = type("C", (), dict(name=r["n"], chrom=r["h"], start=r["s"], end=r["e"],
                               dicer_call=g["dom"]))
        single = report_html._signals(report_signals.signals_for(str(a), [c], max_bins=100)[r["n"]])
        for k in ("sq", "lg", "en", "dom", "nd", "n"):
            assert g[k] == single[k], k


def test_payload_cannot_close_the_script(cohort):
    _, _, html = cohort
    text = open(html, encoding="utf-8").read()
    assert text.count("</script>") == 2


def test_catalog_js_is_spliced_once(cohort):
    _, _, html = cohort
    text = open(html, encoding="utf-8").read()
    assert text.count("renderCatalog(") >= 1
    assert "renderOverview();\n  renderList();" not in text


def test_pack_round_trip_and_alphabet():
    vals = [0, 1, 2.5, 10, 0.04, 7, 0, 0]
    p = report_catalog.pack(vals)
    assert p[0] == 10 and len(p[1]) == 6                  # trailing zeros dropped
    back = report_catalog.unpack(p, len(vals))
    assert all(abs(a - b) <= 10 / 126 + 1e-9 for a, b in zip(vals, back))
    assert report_catalog.pack([0, 0]) == [0, ""] and report_catalog.unpack([0, ""], 3) == [0.0] * 3
    assert len(set(report_catalog.PACK_ALPHABET)) == 64
    assert not set(report_catalog.PACK_ALPHABET) & set('<>&"\\')
    js = open(os.path.join(os.path.dirname(__file__), "..", "..", "report_assets", "catalog.js")).read()
    assert f'var PACK = "{report_catalog.PACK_ALPHABET}"' in js
