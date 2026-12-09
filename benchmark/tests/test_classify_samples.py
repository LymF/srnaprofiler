import csv
import json
import random
import shutil
from pathlib import Path

import pytest

import bamutil
import srnaprofiler

REPO = Path(__file__).resolve().parents[2]


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def block(start, seed=1):
    """40 unique 21-nt reads, 4 at each of start + 0, 7, ... 63, alternating strands."""
    rng = random.Random(seed * 100003 + start)
    reads = []
    for i, off in enumerate(range(0, 70, 7)):
        for k in range(4):
            seq = "".join(rng.choice("ACGT") for _ in range(21))
            reads.append(("c1", start + off, seq, "+" if (4 * i + k) % 2 == 0 else "-", 1))
    return reads


def bam(tmp_path, name, reads, chroms=(("c1", 5000),)):
    path = tmp_path / f"{name}.bam"
    bamutil.make_seq_bam(path, reads, chroms=chroms)
    return path


def sheet(tmp_path, lines, name="s.tsv"):
    p = tmp_path / name
    p.write_text("\n".join("\t".join(map(str, ln)) for ln in lines) + "\n")
    return p


def run(out, prefix, *extra):
    argv = ["classify", "-p", prefix, "-o", str(out), "--config", str(REPO / "rules.yaml"),
            "--threads", "1", "--mincov", "1", *map(str, extra)]
    args = srnaprofiler.build_parser().parse_args(argv)
    args.func(args)


@pytest.fixture
def cohort(tmp_path):
    """c1, c2 (ctrl) = block(1000); t1, t2 (inf) = block(1000) + block(3000)."""
    paths = {}
    for name in ("c1", "c2"):
        paths[name] = bam(tmp_path, name, block(1000))
    for name in ("t1", "t2"):
        paths[name] = bam(tmp_path, name, block(1000) + block(3000))
    lines = [("sample", "bam", "group")] + [
        (n, paths[n], "ctrl" if n.startswith("c") else "inf") for n in ("c1", "c2", "t1", "t2")]
    out = tmp_path / "out"
    run(out, "coh", "--samples", sheet(tmp_path, lines))
    return out


def test_one_library_matches_classify(tmp_path):
    a = bam(tmp_path, "a", block(1000) + block(3000))
    out = tmp_path / "out"
    run(out, "one", "--sam", a)
    run(out, "coh", "--samples", sheet(tmp_path, [("sample", "bam"), ("c1", a)]))
    single = rows(out / "one.clusters.tsv")
    assert len(single) == 2
    groups = rows(out / "coh.groups.tsv")
    assert [{k: v for k, v in r.items() if k != "group"} for r in groups] == single
    assert rows(out / "coh.counts.tsv")[0]["c1"] == str(round(float(single[0]["reads"])))


def test_two_copies_give_the_same_loci_and_classes(tmp_path):
    a = bam(tmp_path, "a", block(1000) + block(3000))
    b = tmp_path / "b.bam"
    shutil.copy(a, b)
    shutil.copy(str(a) + ".bai", str(b) + ".bai")
    out = tmp_path / "out"
    run(out, "one", "--samples", sheet(tmp_path, [("sample", "bam"), ("a", a)], "1.tsv"))
    run(out, "two", "--samples", sheet(tmp_path, [("sample", "bam"), ("a", a), ("b", b)], "2.tsv"))
    one = rows(out / "one.catalog.tsv")
    two = rows(out / "two.catalog.tsv")
    assert one
    assert [(r["name"], r["cls"]) for r in two] == [(r["name"], r["cls"]) for r in one]


def test_group_specific_locus_is_kept_and_absent_elsewhere(cohort):
    out = cohort
    cat = {int(r["start"]): r for r in rows(out / "coh.catalog.tsv")}
    assert len(cat) == 2
    assert (cat[3000]["detected_ctrl"], cat[3000]["detected_inf"]) == ("0", "2")
    assert (cat[1000]["detected"], cat[1000]["n_libraries"]) == ("4", "4")
    libs = rows(out / "coh.libraries.tsv")
    assert len(libs) == 8
    assert [r["state"] for r in libs if r["sample"] == "c1" and r["start"] == "3000"] == ["absent"]


def test_run_json_records_libraries(cohort):
    run_ = json.loads((cohort / "coh.run.json").read_text())
    assert [lib["sample"] for lib in run_["libraries"]] == ["c1", "c2", "t1", "t2"]
    assert set(run_["groups"]) == {"ctrl", "inf"}


@pytest.mark.parametrize("extra", [["--norm", "10"], ["--ncrna-bam", "x.bam"]])
def test_single_library_options_are_refused(tmp_path, extra):
    a = bam(tmp_path, "a", block(1000))
    s = sheet(tmp_path, [("sample", "bam"), ("a", a)])
    with pytest.raises(ValueError, match=extra[0]):
        run(tmp_path / "out", "coh", "--samples", s, *extra)


def test_empty_library_is_named(tmp_path):
    a = bam(tmp_path, "a", block(1000))
    e = bam(tmp_path, "e", [])
    s = sheet(tmp_path, [("sample", "bam"), ("a", a), ("empty1", e)])
    with pytest.raises(ValueError, match="empty1"):
        run(tmp_path / "out", "coh", "--samples", s)


def test_different_references_are_named(tmp_path):
    a = bam(tmp_path, "a", block(1000))
    b = bam(tmp_path, "b", block(1000), chroms=(("c1", 6000),))
    s = sheet(tmp_path, [("sample", "bam"), ("a", a), ("other", b)])
    with pytest.raises(ValueError, match="other"):
        run(tmp_path / "out", "coh", "--samples", s)


def test_mirna_bed_in_one_library_applies_to_all(tmp_path):
    bed = tmp_path / "c1.bed"
    bed.write_text("c1\t1000\t1084\tmir1\n")
    lines = [("sample", "bam", "group", "mirna_bed")]
    for n in ("c1", "c2", "t1", "t2"):
        reads = block(1000) if n.startswith("c") else block(1000) + block(3000)
        lines.append((n, bam(tmp_path, n, reads), "ctrl" if n.startswith("c") else "inf",
                      bed if n == "c1" else ""))
    out = tmp_path / "out"
    run(out, "coh", "--samples", sheet(tmp_path, lines))
    cat = {int(r["start"]): r for r in rows(out / "coh.catalog.tsv")}
    libs = rows(out / "coh.libraries.tsv")
    assert cat[1000]["cls"] == "miRNA" and cat[1000]["confirmed"] == "0"
    assert {r["state"] for r in libs if r["start"] == "1000"} == {"detected"}


def test_sam_run_json_is_unchanged(tmp_path):
    a = bam(tmp_path, "a", block(1000))
    bed = tmp_path / "m.bed"
    bed.write_text("c1\t1000\t1084\tmir1\n")
    out = tmp_path / "out"
    run(out, "one", "--sam", a, "--mirna-loci", bed)
    run_ = json.loads((out / "one.run.json").read_text())
    assert "samples" not in run_ and run_["mirna_loci"] == str(bed)


def test_sam_takes_one_mirna_bed(tmp_path):
    a = bam(tmp_path, "a", block(1000))
    with pytest.raises(ValueError, match="--mirna-loci"):
        run(tmp_path / "out", "one", "--sam", a, "--mirna-loci", "x.bed", "--mirna-loci", "y.bed")


def test_sam_and_samples_are_exclusive(tmp_path):
    with pytest.raises(SystemExit):
        srnaprofiler.build_parser().parse_args(
            ["classify", "-p", "x", "-o", str(tmp_path), "--sam", "a.bam", "--samples", "s.tsv"])


def test_ncrna_bam_column_only_for_libraries_that_have_one(tmp_path):
    a = bam(tmp_path, "a", block(1000))
    b = bam(tmp_path, "b", block(1000, seed=2))
    nc = bam(tmp_path, "nc", block(1000, seed=3)[:10])
    s = sheet(tmp_path, [("sample", "bam", "ncrna_bam"), ("a", a, nc), ("b", b, "")])
    out = tmp_path / "out"
    run(out, "coh", "--samples", s)
    libs = {r["sample"]: r for r in rows(out / "coh.libraries.tsv")}
    head = list(libs["a"])
    assert head.index("ncrna_fraction") == head.index("review") - 1
    assert libs["a"]["ncrna_fraction"] == "0.2" and libs["b"]["ncrna_fraction"] == "NA"


def test_annotation_goes_on_the_catalog(tmp_path):
    a = bam(tmp_path, "a", block(1000))
    te = tmp_path / "te.out"
    te.write_text(
        "   SW  perc perc perc  query  position in query  matching  repeat  position in repeat\n"
        "score  div. del. ins.  sequence  begin end (left)  repeat class/family begin end (left) ID\n\n"
        "  500  1.0  0.0  0.0  c1  900  1100  (3900)  +  rep1  LTR/Gypsy  1  200  (0)  1\n")
    out = tmp_path / "out"
    run(out, "coh", "--samples", sheet(tmp_path, [("sample", "bam"), ("a", a)]),
        "--annotation", f"te:{te}")
    cat = rows(out / "coh.catalog.tsv")
    assert list(cat[0])[-2:] == ["annotation", "annotation_support"]
    assert "rep1" in cat[0]["annotation"] or "Gypsy" in cat[0]["annotation"]


def test_class_by_group_is_na_for_a_group_that_neither_detects_nor_calls(tmp_path):
    # ctrl has 5 reads at 3000: below the presence threshold and the locus floor
    few = block(3000)[:5]
    lines = [("sample", "bam", "group")]
    for n in ("c1", "c2", "t1", "t2"):
        reads = block(1000) + (few if n.startswith("c") else block(3000))
        lines.append((n, bam(tmp_path, n, reads), "ctrl" if n.startswith("c") else "inf"))
    out = tmp_path / "out"
    run(out, "coh", "--samples", sheet(tmp_path, lines))
    cat = {int(r["start"]): r for r in rows(out / "coh.catalog.tsv")}
    assert cat[3000]["class_by_group"] == "ctrl=NA,inf=siRNA"
    assert cat[1000]["class_by_group"] == "ctrl=siRNA,inf=siRNA"
    groups = {(r["group"], r["start"]): r for r in rows(out / "coh.groups.tsv")}
    assert groups[("ctrl", "3000")]["cls"] not in ("", "NA")   # measured class kept
    gff = (out / "coh.catalog.gff3").read_text()
    assert "class_by_group=ctrl%3DNA%2Cinf%3DsiRNA" in gff
