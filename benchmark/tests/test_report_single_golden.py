"""The single-library report must not change with `report --catalog`.

The golden payload was recorded from the code before `report --catalog` existed. To
re-record after a deliberate change to the single-library report:
    SRNAPROFILER_REGEN_GOLDEN=1 pytest benchmark/tests/test_report_single_golden.py
"""
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(__file__))
from test_html_report_cli import args_for  # noqa: E402

import report_cli  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
GOLDEN = os.path.join(HERE, "golden", "report_single_payload.json")
ASSETS = os.path.join(HERE, "..", "..", "report_assets")


def _html(tmp_path, **kw):
    tmp_path.mkdir(parents=True, exist_ok=True)
    a = args_for(tmp_path, **kw)
    report_cli.run_report(a)
    return (tmp_path / "out" / "x" / "report.report.html").read_text(encoding="utf-8")


def _payload(html):
    m = re.search(r'<script type="application/json" id="report-data">(.*?)</script>', html, re.S)
    return json.loads(m.group(1))


def test_single_payload_matches_golden(tmp_path):
    got = {
        "default": _payload(_html(tmp_path / "a")),
        "floor_cap": _payload(_html(tmp_path / "b", min_reads=100.0, max_detail=1,
                                    title="T", no_library_qc=True)),
    }
    for p in got.values():
        p["meta"].pop("version", None)    # the version moves on its own
    if os.environ.get("SRNAPROFILER_REGEN_GOLDEN"):
        with open(GOLDEN, "w", encoding="utf-8") as fh:
            json.dump(got, fh, indent=1, sort_keys=True)
    with open(GOLDEN, encoding="utf-8") as fh:
        assert got == json.load(fh)


def test_single_report_inlines_app_js_unchanged(tmp_path):
    html = _html(tmp_path)
    with open(os.path.join(ASSETS, "app.js"), encoding="utf-8") as fh:
        app = fh.read()
    assert app in html
    assert "renderCatalog" not in html and "catalog.css" not in html
