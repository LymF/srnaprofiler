# report --catalog Implementation Plan

**Goal:** `report --catalog <prefix>.catalog.tsv -o DIR -p PREFIX` writes one self-contained HTML
with every library of a `classify --samples` run.

**Spec:** `docs/superpowers/specs/2026-12-08-multi-library-design.md`, sections 5 and 6.
**Plan 3 of 3** (plan 1: `classify --samples`; plan 2, batch `qc`/`mapping`/`mirna`, is separate).

## Global constraints

- Single-library `report --clusters/--bam` is unchanged in output and behaviour: same payload,
  same `app.js`, CSS and template bytes. A golden payload test guards it.
- `report_text.STRINGS` is not touched (it is shipped whole in the single payload); the
  catalog's text lives in `report_catalog_text.CATALOG_STRINGS`, merged only in catalog mode.
- No new dependencies. JS stays vanilla. Catalog JS lives in `report_assets/catalog.js` and is
  spliced into `app.js` in place of its start-up block, so it runs inside the same closure and
  reuses every helper (`h`, `figure`, `hits`, `trackFigure`, `figLogo`, `figSeqs`, ...).
  Catalog-only CSS lives in `report_assets/catalog.css`, appended only in catalog mode.
- Figures read the same reads `classify` counted: the genome BAM, primary mapped alignments,
  each library's own NH convention (`prefers_xm_as_nh` per BAM). `ncrna_bam` reads were never
  in the counts and are not read. Per-library figures use 1/NH; group figures pool the
  libraries with the classify group weight `M / (n * T_i)`.
- Scientific text does not overclaim: "confirmed" = the library's class matches its group
  average's class, not evidence of function; presence thresholds are not calibrated.

## Stages

### 1. Data layer and CLI (`report_catalog.py`, `report_cli.py`, `srnaprofiler.py`)
- `--catalog` and `--clusters` become a required either-or pair; `--bam` is required with
  `--clusters` only (checked in `run_report`). Parser defaults stay 300 / 3000; in catalog mode
  an option the user did not give takes the catalog defaults (`--min-reads 0`, `--max-detail`
  measured, see stage 4).
- `load(path)`: siblings `.groups.tsv`, `.libraries.tsv`, `.counts.tsv`, `.run.json` beside the
  catalog (error naming the missing one); libraries, groups and sizes from `run.json`; BAMs must
  exist and be indexed.
- Per-library summary: weighted size, reads in catalog loci, share; read-length profile from
  one BAM pass per library unless `--no-library-qc`.
- Similarity: Spearman correlation of log2(RPM + 1) over catalog loci (average ranks).
- Selection: loci at or above `--min-reads` on the largest group-average read count; detail
  pages for the top `--max-detail` by that count, every catalog class keeping a share.
- Tests: discovery and errors, Spearman against a hand computation, selection.

### 2. Figure data (`report_catalog.py`)
- One pass per (locus, library) with `report_signals._accumulate`; from it the library strips
  (coverage 100 bins by strand, sizes by strand, ping-pong 1..30, phasing 1..100 with both
  strands summed), each quantised on its own maximum, plus raw counts; and the group pool
  (counters scaled by the group weight) built into the usual quantised `sig` for the 5' ends,
  logo and sequences figures.
- Workers over chunks of loci, each opening every BAM once.
- Tests: a library strip agrees with the counts classify wrote; a one-library group's figures
  equal the single-library report's; scaling of the pool.

### 3. Payload and HTML (`report_catalog.py`, `report_html.py`)
- Payload: `meta.mode = "catalog"`, `groups`, `libs`, `sim`, `counts`, `by_group`, `rows`,
  `details` (keys documented at the top of `report_catalog.py`).
- `report_html.build_report` unchanged; a new `build_catalog_report` shares font, CSS, template
  and escaping.
- Tests: golden single payload; catalog payload shape; script cannot be closed by a name.

### 4. JS views (`report_assets/catalog.js`, `catalog.css`)
- Overview: library table (reads, catalog share) and per-library length strips; similarity
  heatmap; loci per class and per group.
- Loci table: class, detected/confirmed per group; class chips; filters "only in one group",
  "class varies", "has discordant"; sort; paging.
- Locus page: states by group; RPM, one dot per library; aligned strips per library for
  coverage, sizes, ping-pong and phasing, y normalised per library with its count shown; group
  selector for 5' ends, logo and top sequences.
- Tests under the JavaScriptCore harness (`jsc_harness.js`): overview, filters, a locus page,
  no exception; strings used exist.
- Measure the file on the real run; set the catalog default for `--max-detail`.

### 5. Real data and browser
- L. theobromae run on litrp3 (12 libraries, 5,689 loci); report size and timing; open in a real
  browser (playwright): overview, filters, one locus page, console errors; screenshots.

## Revision (2026-12-09, after the first browser check)

- Catalog `--max-detail` default: 3000.
- The per-library figures (coverage, sizes, overlap, phasing; and the overview read lengths) are no
  longer one strip per library. Per group: one panel with the libraries as thin lines and the group
  mean as a thick line (y axis labelled, one scale for all groups), then a heatmap with one row per
  library, each row on its own maximum; a library's name opens it alone as a full plot (one at a time).
- Scales: coverage per million library reads; sizes and overlaps as shares of the library's reads or
  pairs; phasing as fold over the library's mean over the 100 distances (reference line at 1). Rows
  under 20 reads (or pairs) are faded and do not set the y scale. Payload unchanged: the JS rescales.

## Revision 2 (2026-12-09): miRNA hairpins and row clicks

- `report_catalog_mirna.py`: each library's `<sample>.mirna.tsv` (from `--mirna-dir`, else beside
  each `mirna_bed` of the sample sheet recorded in run.json). Per catalog locus, the predictions
  of every library that overlap it (same chromosome; same strand when the locus has one), one per
  library (Pass first, then most mature reads); each distinct precursor folded once (RNAfold);
  each prediction's reads from that library's BAM (report_signals.HairpinReads).
- Loci reserved in the detail set: catalog class miRNA, any group class miRNA, or a passing
  prediction. The page shows a predictions table (miRScore with animal criteria, mature/star
  reads, miRDeep2 score, failed criteria) and the hairpin of the best prediction drawn by app.js's
  `miFigure`, with a selector for the other libraries. Wording: "predicted by miRDeep2",
  "passed miRScore"; never "confirmed".
- Heatmap rows: a click anywhere along a row opens that library; hover keeps the tooltip.
