import pytest
from samples import load_samples


def sheet(tmp_path, text, files=("a.bam", "b.bam")):
    for f in files:
        (tmp_path / f).write_bytes(b"x")
    p = tmp_path / "s.tsv"
    p.write_bytes(text.encode("utf-8"))
    return str(p)


def test_relative_paths_follow_the_sheet_and_group_defaults_to_all(tmp_path):
    got = load_samples(sheet(tmp_path, "sample\tbam\na\ta.bam\nb\tb.bam\n"))
    assert [(s.name, s.group, s.bam) for s in got] == [
        ("a", "all", str(tmp_path / "a.bam")), ("b", "all", str(tmp_path / "b.bam"))]
    assert got[0].ncrna_bam is None and got[0].mirna_bed is None


def test_bom_crlf_and_trailing_blank_lines(tmp_path):
    got = load_samples(sheet(tmp_path, "﻿sample\tbam\tgroup\r\na\ta.bam\tctrl\r\n\r\n\r\n"))
    assert (got[0].name, got[0].group) == ("a", "ctrl")


@pytest.mark.parametrize("text, match", [
    ("sample\nx\n", "bam"),
    ("sample\tbam\n", "no samples"),
    ("sample\tbam\na\ta.bam\na\tb.bam\n", "duplicate sample"),
    ("sample\tbam\na\ta.bam\nb\ta.bam\n", "same BAM"),
    ("sample\tbam\n../a\ta.bam\n", "sample"),
    ("sample\tbam\na\tnope.bam\n", "not found"),
    ("sample\tbam\tgroup\na\ta.bam\t\n", "empty group"),
    ("sample\tbam\tgroup\na\ta.bam\tin f\n", "in f"),
    ("sample\tbam\tgroup\na\ta.bam\ta,b\n", "a,b"),
    ("sample\tbam\tgroup\na\ta.bam\ta=b\n", "a=b"),
])
def test_bad_sheets(tmp_path, text, match):
    with pytest.raises(ValueError, match=match):
        load_samples(sheet(tmp_path, text))
