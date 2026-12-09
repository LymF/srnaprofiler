# classify --samples Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `classify --samples sheet.tsv` builds one locus catalog from several libraries of a species and reports every library on it.

**Architecture:** Each group's libraries are loaded per chromosome, collapsed, and averaged by giving each alignment a `scale` factor; the existing locus caller runs on that average. Overlapping intervals from all groups form the catalog, on which every group average and every library is measured with the existing `build_record` and `RuleScorer`.

**Tech Stack:** Python 3, pysam, PyYAML, pytest. No new dependencies.

**Spec:** `docs/superpowers/specs/2026-12-08-multi-library-design.md` (sections 1 to 5; `classify` part only).

**Plan 1 of 3.** Plan 2 (batch `qc`, `mapping`, `mirna`) and plan 3 (`report --catalog`) are written after this one works.

## Global Constraints

- Work in `~/srnaprofiler-annotation`, on a new branch `feat/multi-library` from `master`.
- Single-library `classify --sam` output stays byte-identical, including `run.json`.
- No new dependencies.
- Presence defaults: `presence: {min_reads: 10, min_rpm: 1.0}`, on 1/NH-weighted reads; both must hold.
- Average weight of an alignment of library *i*: `(1/NH) * M / (n * T_i)`; `T_i` = weighted library size, `M` = mean of the group's `T_i`, `n` = libraries in the group.
- Without a `group` column every library is in group `all`.
- Collapsing identical alignments must not change any measure (`multimap_frac` counts alignment lines).
- Commit locally, one commit per task, only if the user allowed commits when choosing how to execute. No AI attribution lines. Never push.
- Tests: `/private/tmp/claude-501/s/993447039661/scratchpad/venv/bin/python -m pytest benchmark/tests -q -p no:cacheprovider` (below: `pytest`). Baseline: 891 passed, 3 skipped. If the venv is gone, recreate one from `requirements.txt` plus `pytest`.

## Review Focus

1. Sheet saved by a spreadsheet program (BOM, CRLF, trailing blank lines): reads normally. (Task 1)
2. Group name with space, comma or `=`: rejected by name, because it becomes part of column names. (Task 1)
3. The same BAM listed twice under two sample names: rejected, it would fake a replicate. (Task 1)
4. A library with no mapped reads: error naming the sample, not a division by zero. (Task 5)
5. bowtie1 and non-bowtie BAMs in one sheet: each library reads its own NH convention. (Task 3)

## File Structure

| File | Responsibility |
|---|---|
| `samples.py` (new) | read and validate the sample sheet |
| `samio.py` | `Aln.scale` and `weight()` |
| `features.py` | split calling from measuring |
| `cohort.py` (new) | load, collapse, average, union of intervals |
| `presence.py` (new) | per-library state and catalog class |
| `cohort_out.py` (new) | the multi-library output files |
| `classify_cohort.py` (new) | orchestration of `classify --samples` |
| `classify.py`, `srnaprofiler.py` | dispatch and CLI |

---

### Task 1: Sample sheet

**Files:** Create `samples.py`; Test `benchmark/tests/test_samples.py`

**Interfaces — Produces:**
- `Sample(name: str, bam: str, group: str, ncrna_bam: str | None, mirna_bed: str | None)` (frozen dataclass)
- `load_samples(path: str) -> list[Sample]`, in sheet order; raises `ValueError`

- [ ] **Step 1: Failing tests**

```python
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
```

- [ ] **Step 2:** `pytest benchmark/tests/test_samples.py` → FAIL (`No module named 'samples'`)
- [ ] **Step 3: Implement `load_samples`** with `csv` (tab), `encoding="utf-8-sig"`. Sample names pass `utils.validate_prefix`; group names match `[A-Za-z0-9_.-]+`. Unknown columns are ignored. Same-BAM check on `os.path.realpath`. `ncrna_bam`/`mirna_bed` empty or absent → `None`; present → must exist.
- [ ] **Step 4:** `pytest benchmark/tests/test_samples.py` → PASS
- [ ] **Step 5: Commit** `feat(cohort): read the sample sheet`

### Task 2: Scaled weight and split locus calling

**Files:** Modify `samio.py:6`, `features.py` (weight sites near lines 84, 104, 163, 260, 285, 366, 416; `process_chromosome`), `clustering.py:222`; Test `benchmark/tests/test_scaled_weights.py`

**Interfaces — Produces:**
- `samio.Aln(chrom, pos, strand, seq, nh, scale=1.0)`; `samio.weight(a) -> float` = `getattr(a, "scale", 1.0) / a.nh`
- `features.call_regions(alns, chrom, mincov, pad, config, chrom_len=0, carve=()) -> (regions, buckets, fragments)`
- `features.measure_regions(regions, buckets, lib_size, config, chrom_mass, chrom_len=0, genome_path=None) -> list[ClusterRecord]` (includes `density_pvalue`)

`scale` means "this alignment line stands for `scale` lines": every sum of `1/nh` uses `weight(a)`; `multimap_frac` is `sum(scale for nh > 1) / sum(scale)`. `weighted_library_size` and `ncrna.py` read raw BAMs and may stay. When any alignment has `scale != 1`, `chromosome_depth` rounds each depth to 9 decimals, so float noise cannot move a threshold; unscaled input is not rounded.

- [ ] **Step 1: Failing test**

```python
from samio import Aln, weight
from features import build_record, call_regions, chromosome_depth

CFG = {"dicermin": 18, "dicermax": 35, "strand_cutoff": 0.8}
SEQ = "TGGAATGTAAAGAAGTATGTA"

def reads():
    return ([Aln("c1", 100, "+", SEQ, 1)] * 6 + [Aln("c1", 104, "-", SEQ, 3)] * 9)

def collapsed():
    return [Aln("c1", 100, "+", SEQ, 1, 6.0), Aln("c1", 104, "-", SEQ, 3, 9.0)]

def test_collapsed_reads_measure_like_the_expanded_ones():
    a = build_record(("c1", 100, 125), reads(), 1000.0, CFG)
    b = build_record(("c1", 100, 125), collapsed(), 1000.0, CFG)
    for k, v in vars(a).items():
        got = getattr(b, k)
        if isinstance(v, float):
            assert got == pytest.approx(v, abs=1e-9), k
        else:
            assert got == v, k
    assert a.multimap_frac == 0.6

def test_depth_and_regions_agree():
    assert chromosome_depth(collapsed()) == pytest.approx(chromosome_depth(reads()))
    assert call_regions(reads(), "c1", 1, 0, CFG)[0] == call_regions(collapsed(), "c1", 1, 0, CFG)[0]

def test_weight_defaults_to_one_over_nh():
    assert weight(Aln("c1", 0, "+", SEQ, 4)) == 0.25
```

(add `import pytest`)

- [ ] **Step 2:** `pytest benchmark/tests/test_scaled_weights.py` → FAIL (`cannot import name 'weight'`)
- [ ] **Step 3: Implement** the field (`namedtuple(..., defaults=(1.0,))`), `weight`, the replacements, and move the body of `process_chromosome` into `call_regions` and `measure_regions`; `process_chromosome` keeps its signature and calls both. `weight` uses `getattr` because some tests build their own 4-field tuples.
- [ ] **Step 4:** `pytest` (whole suite) → 891 + new tests pass, 3 skipped. No existing test is edited.
- [ ] **Step 5: Commit** `refactor(features): weighted alignments, separate calling from measuring`

### Task 3: Averaging and catalog intervals

**Files:** Create `cohort.py`; Test `benchmark/tests/test_cohort.py`

**Interfaces — Consumes:** `Aln`, `weight`, `read_region`. **Produces:**
- `load_collapsed(bam: str, chrom: str, xm_as_nh: bool) -> list[Aln]`: one per `(pos, strand, seq, nh)`, `scale` = number of lines; `[]` when the BAM lacks the chromosome
- `average(libraries: list[list[Aln]], sizes: list[float]) -> tuple[list[Aln], float]`: pooled alignments with `scale` multiplied by `M / (n * T_i)`, sorted by `pos` (stable, sheet order), and `M`
- `union_intervals(per_group: list[list[tuple[str, int, int]]]) -> list[tuple[str, int, int, int]]`: `(chrom, start, end, merged_from)`, sorted; only strict overlap merges

- [ ] **Step 1: Failing tests**

```python
from cohort import average, load_collapsed, union_intervals
from samio import Aln, weight
from benchmark.tests.bamutil import make_seq_bam   # same import style as the neighbouring tests

def aln(pos, scale=1.0, nh=1):
    return Aln("c1", pos, "+", "A" * 21, nh, scale)

def test_one_library_is_unchanged():
    pooled, m = average([[aln(5, 3.0)]], [40.0])
    assert (pooled[0].scale, m) == (3.0, 40.0)

def test_each_library_weighs_the_same():
    # A has 10 reads at pos 5, B (10x deeper) 100 reads at pos 50: equal RPM
    pooled, m = average([[aln(5, 10)], [aln(50, 100)]], [10.0, 100.0])
    assert m == 55.0
    assert weight(pooled[0]) == 27.5 and weight(pooled[1]) == 27.5

def test_multiplying_a_library_keeps_the_rpm_profile():
    a, m1 = average([[aln(5, 2)], [aln(50, 3)]], [10.0, 10.0])
    b, m2 = average([[aln(5, 20)], [aln(50, 3)]], [100.0, 10.0])
    assert [weight(x) / m1 for x in a] == [weight(x) / m2 for x in b]

def test_union_merges_overlaps_only_and_counts_sources():
    got = union_intervals([[("c1", 10, 50), ("c1", 100, 120)],
                           [("c1", 40, 80), ("c1", 120, 130), ("c2", 1, 9)]])
    assert got == [("c1", 10, 80, 2), ("c1", 100, 120, 1), ("c1", 120, 130, 1), ("c2", 1, 9, 1)]

def test_collapse_and_per_library_nh_convention(tmp_path):
    path = str(tmp_path / "a.bam")
    make_seq_bam(path, [("c1", 10, "A" * 21, "+", None)] * 3)
    got = load_collapsed(path, "c1", xm_as_nh=False)
    assert [(a.pos, a.nh, a.scale) for a in got] == [(10, 1, 3.0)]
    assert load_collapsed(path, "c9", xm_as_nh=False) == []

def test_xm_is_the_multiplicity_only_for_bowtie1(tmp_path):
    import pysam
    path = str(tmp_path / "x.bam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": 100}]}
    with pysam.AlignmentFile(path, "wb", header=header) as fh:
        a = pysam.AlignedSegment(fh.header)
        a.query_name, a.query_sequence = "r", "A" * 21
        a.reference_name, a.reference_start, a.cigarstring = "c1", 5, "21M"
        a.set_tag("XM", 4)
        fh.write(a)
    pysam.index(path)
    assert load_collapsed(path, "c1", True)[0].nh == 4
    assert load_collapsed(path, "c1", False)[0].nh == 1
```

- [ ] **Step 2:** `pytest benchmark/tests/test_cohort.py` → FAIL (`No module named 'cohort'`)
- [ ] **Step 3: Implement the three functions.** With `n == 1` the factor must be exactly `1.0` (return the scales untouched).
- [ ] **Step 4:** → PASS
- [ ] **Step 5: Commit** `feat(cohort): average a group and unite intervals`

### Task 4: Presence states and catalog class

**Files:** Create `presence.py`; Modify `rules.yaml`, `rules.plant.yaml`; Test `benchmark/tests/test_presence.py`

**Interfaces — Produces:**
- `validate_presence_config(cfg: dict | None) -> {"min_reads": float, "min_rpm": float}`
- `state(lib: ClusterRecord, group: ClusterRecord, cfg) -> "absent" | "confirmed" | "discordant" | "unevaluable" | "detected"`
- `catalog_class(group_cls: dict[str, str], detected_groups: set[str], calling_groups: set[str]) -> str`

State, in order: `reads < min_reads` or `reads_rpm < min_rpm` → `absent`; `group.cls == "miRNA"` → `detected`; `lib.cls == "ambiguous"` → `unevaluable`; `lib.cls == group.cls` → `confirmed`; `not lib.review` → `discordant`; else `unevaluable`.

Catalog class: classes of `detected_groups` (if empty, of `calling_groups`); one distinct value → it; more → `variable`.

- [ ] **Step 1: Failing tests**

```python
import pytest
from presence import catalog_class, state, validate_presence_config
from records import ClusterRecord

CFG = {"min_reads": 10, "min_rpm": 1.0}

def rec(cls="siRNA", reads=50, rpm=5.0, review=False):
    return ClusterRecord(chrom="c1", start=0, end=100, cls=cls, reads=reads,
                         reads_rpm=rpm, review=review)

@pytest.mark.parametrize("lib, group, want", [
    (rec(reads=9), rec(), "absent"),
    (rec(rpm=0.9), rec(), "absent"),
    (rec(reads=10, rpm=1.0), rec(), "confirmed"),
    (rec(review=True), rec(), "confirmed"),
    (rec("piRNA"), rec(), "discordant"),
    (rec("piRNA", review=True), rec(), "unevaluable"),
    (rec("ambiguous"), rec("ambiguous"), "unevaluable"),
    (rec("miRNA"), rec("miRNA"), "detected"),
])
def test_states(lib, group, want):
    assert state(lib, group, CFG) == want

def test_catalog_class():
    classes = {"a": "siRNA", "b": "phasiRNA", "c": "siRNA"}
    assert catalog_class(classes, {"a", "c"}, {"a", "b", "c"}) == "siRNA"
    assert catalog_class(classes, {"a", "b"}, {"a"}) == "variable"
    assert catalog_class(classes, set(), {"b"}) == "phasiRNA"

def test_config():
    assert validate_presence_config(None) == CFG
    for bad in ({"min_reads": -1}, {"min_rpm": "x"}, {"min_read": 3}):
        with pytest.raises(ValueError):
            validate_presence_config(bad)

@pytest.mark.parametrize("name", ["rules.yaml", "rules.plant.yaml"])
def test_shipped_configs(name):
    from pathlib import Path
    from decider import load_config
    root = Path(__file__).resolve().parents[2]
    assert load_config(root / name)["presence"] == CFG
```

- [ ] **Step 2:** → FAIL (`No module named 'presence'`)
- [ ] **Step 3: Implement**, and add the `presence:` block to both YAMLs with a comment saying the values are not calibrated.
- [ ] **Step 4:** `pytest` → all pass
- [ ] **Step 5: Commit** `feat(cohort): presence states and catalog class`

### Task 5: Orchestration, outputs and CLI

**Files:** Create `classify_cohort.py`, `cohort_out.py`; Modify `classify.py` (`run_classify`, `_run_params`), `srnaprofiler.py` (classify parser, ~line 460); Test `benchmark/tests/test_classify_samples.py`

**Interfaces — Consumes:** everything above; `ensure_sorted_indexed_bam`, `weighted_library_size`, `prefers_xm_as_nh`, `reference_lengths`, `mincov_to_depth`, `class_size_windows`, `resolve_pad`, `select_contigs`, `safe_thread_count`, `mark_mirna`, `RuleScorer.decide`, `apply_annotation`, `apply_ncrna`.
**Produces (plan 3 reads these):** `run_classify_samples(args) -> None` and the files below.

**CLI:** `--sam` and `--samples` become a required mutually exclusive group. `--mirna-loci` becomes `action="append"`; with `--sam`, one value is turned back into a plain string before anything else (so `run.json` is unchanged) and two or more is an error. With `--samples`, `--norm` and `--ncrna-bam` are errors. `_run_params` drops `samples` when `None`. The extraction settings built at the top of `run_classify` move into `classify.extractor_config(config) -> dict`, used by both paths.

**Flow:**
1. Before any heavy work: config, presence, annotation specs, sheet, sorted indexed BAMs (`<outdir>/<sample>` base), identical references (name and length; error names the sample), each `T_i > 0` (error names the sample), `--organelle-contigs` checked against the union of mapped chromosomes.
2. miRNA intervals: union of every `mirna_bed` and `--mirna-loci`, overlapping ones merged.
3. Per chromosome (multiprocessing, threads capped with `safe_thread_count` on alignment counts summed over all libraries): for each group, `load_collapsed` → `average` → `call_regions` with `mincov_to_depth(args.mincov, M)`.
4. `union_intervals`; locus name `chrom:start-end`.
5. Per chromosome: measure every group average (`lib_size=M`) and every library (`lib_size=T_i`) on the catalog intervals via `_assign_reads` + `measure_regions`; `chrom_mass` is that input's own.
6. `mark_mirna`, then `decide` for non-miRNA records. `apply_ncrna` on a library's records when it has `ncrna_bam`. Then `state`. A group "detects" a locus when any of its libraries is not `absent`; it "calls" it when one of its own intervals lies inside it.
7. Annotation on catalog loci, with `strand_call` shared by the detecting groups, else `.`.

**Files written** (`<outdir>/<prefix>` + suffix):

| Suffix | Columns |
|---|---|
| `.catalog.tsv` | `chrom start end name cls class_by_group strand_call merged_from n_libraries detected confirmed discordant`, then `detected_<g> confirmed_<g>` per group in sheet order, then `annotation annotation_support` if annotated. `class_by_group` is `g=cls,g=cls`. |
| `.catalog.gff3` | type = `cls`; attributes `ID`, `class_by_group` (escaped), `detected`, `confirmed` |
| `.groups.tsv` | `group` + `reporter._COLS` |
| `.libraries.tsv` | `sample group state` + `reporter._COLS`, plus `ncrna_fraction` before `review` if any library has `ncrna_bam` (`NA` for the others) |
| `.counts.tsv` | `name` + one column per sample; `int(round(reads))` |
| `.fragments.tsv` | `group` + the columns of `write_fragments_tsv` |
| `.run.json` | the parameters, `classes`, `libraries: [{sample, group, bam, size, ncrna_bam}]` (absolute paths), `groups: {name: M}` |

`detected` counts every state except `absent`.

- [ ] **Step 1: Failing tests** (build BAMs with `make_seq_bam`; a locus is ≥ 20 reads spread over ≥ 50 bp)

Fixtures: `block(start)` = 40 unique 21-nt reads, 4 at each of `start + 0, 7, 14, ... 63`, alternating strands. Libraries: `c1`, `c2` (group `ctrl`) = `block(1000)`; `t1`, `t2` (group `inf`) = `block(1000) + block(3000)`. Run through `srnaprofiler.build_parser().parse_args([...])` and `args.func(args)`, `--config rules.yaml --threads 1 --mincov 1`.

```python
def test_one_library_matches_classify(tmp_path):
    # run --sam and --samples (one row) on the same BAM
    single = rows(out / "one.clusters.tsv")
    groups = rows(out / "coh.groups.tsv")
    assert [{k: v for k, v in r.items() if k != "group"} for r in groups] == single
    assert rows(out / "coh.counts.tsv")[0]["c1"] == str(round(float(single[0]["reads"])))

def test_two_copies_give_the_same_loci_and_classes(tmp_path):
    # the same reads as two BAMs in one group vs one of them alone
    assert [(r["name"], r["cls"]) for r in two] == [(r["name"], r["cls"]) for r in one]

def test_group_specific_locus_is_kept_and_absent_elsewhere(tmp_path):
    cat = {int(r["start"]): r for r in rows(out / "coh.catalog.tsv")}
    assert len(cat) == 2
    assert (cat[3000]["detected_ctrl"], cat[3000]["detected_inf"]) == ("0", "2")
    assert (cat[1000]["detected"], cat[1000]["n_libraries"]) == ("4", "4")
    libs = rows(out / "coh.libraries.tsv")
    assert len(libs) == 8
    assert [r["state"] for r in libs if r["sample"] == "c1" and r["start"] == "3000"] == ["absent"]

def test_run_json_records_libraries(tmp_path):
    run = json.loads((out / "coh.run.json").read_text())
    assert [l["sample"] for l in run["libraries"]] == ["c1", "c2", "t1", "t2"]
    assert set(run["groups"]) == {"ctrl", "inf"}

@pytest.mark.parametrize("extra", [["--norm", "10"], ["--ncrna-bam", "x.bam"]])
def test_single_library_options_are_refused(tmp_path, extra): ...   # ValueError naming the option

def test_empty_library_is_named(tmp_path): ...        # second BAM has no reads -> ValueError match "empty1"
def test_different_references_are_named(tmp_path): ...  # chroms=(("c1", 6000),) in one BAM -> match its sample
def test_mirna_bed_in_one_library_applies_to_all(tmp_path):
    # BED over block(1000) in c1's mirna_bed only
    assert cat[1000]["cls"] == "miRNA" and cat[1000]["confirmed"] == "0"
    assert {r["state"] for r in libs if r["start"] == "1000"} == {"detected"}

def test_sam_run_json_is_unchanged(tmp_path):
    run = json.loads((out / "one.run.json").read_text())
    assert "samples" not in run and run["mirna_loci"] == str(bed)
```

`rows(path)` = `list(csv.DictReader(open(path), delimiter="\t"))`. Write the elided bodies following the comment on each; the assertions above are the contract.

- [ ] **Step 2:** `pytest benchmark/tests/test_classify_samples.py` → FAIL (`unrecognized arguments: --samples`)
- [ ] **Step 3: Implement** CLI, `extractor_config`, `classify_cohort.run_classify_samples` and the writers in `cohort_out.py`; `run_classify` dispatches to it first thing when `args.samples` is set.
- [ ] **Step 4:** `pytest` → all pass
- [ ] **Step 5: Commit** `feat(classify): --samples for several libraries`

### Task 6: Documentation and end-to-end check

**Files:** Modify `README.md` (new section "Several libraries"), `FORMULAS.md` (averaging weight and presence states)

- [ ] **Step 1:** Document the sheet columns, the command, each output file, the states, that the presence values are not calibrated, that averaging does not recover loci below the floor, and that counts are rounded 1/NH sums.
- [ ] **Step 2: End-to-end** with real bowtie and samtools (`/private/tmp/claude-501/s/993447039661/scratchpad/tools/bin`): generate with `.../scratchpad/e2e_data.py` (recreate synthetic reads if gone), map two libraries, run `classify --samples`. Expected: exit 0, catalog and counts written, loci count > 0.
- [ ] **Step 3:** Compare `classify --sam` output before and after the branch on the same input: `diff` of `.clusters.tsv`, `.gff3`, `.fragments.tsv` is empty.
- [ ] **Step 4:** `pytest` → all pass
- [ ] **Step 5: Commit** `docs: classify --samples`

**Not covered by this plan:** real-data test with replicates (fly, Arabidopsis) and calibration of the presence values; memory use with large groups is only bounded by the thread cap and must be measured on real data.
