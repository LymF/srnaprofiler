"""Text of the catalog report (report --catalog). Merged over report_text.STRINGS only in
catalog mode, so the single-library payload is unchanged."""

CATALOG_STRINGS = {
    "cat.footer": ("States, classes and counts come from classify --samples; the figures are "
                   "drawn from each library's BAM with the same reads. Presence thresholds are "
                   "not calibrated."),
    "cat.th.disc": "Discordant",
    "cat.title.default": "Small RNA loci across libraries",
    # tabs: the second tab holds loci, not one library's clusters
    "ui.tab.clusters": "Loci",
    "cat.ov.title": "Overview",
    "cat.ov.sub": "{libs} libraries in {groups} groups, {loci} catalog loci",
    "cat.ov.say": ("One locus catalog was built from every group of libraries and each library was "
                   "measured on it. {shown} loci are listed; {detail} have figures."),
    "cat.stat.loci": "Catalog loci",
    "cat.stat.loci.sub": "from classify --samples",
    "cat.stat.libs": "Libraries",
    "cat.stat.groups": "Groups",
    "cat.stat.variable": "Class varies",
    "cat.stat.variable.sub": "groups call different classes",
    "cat.stat.one": "Only in one group",
    "cat.stat.one.sub": "detected in a single group",
    "cat.ov.libs": "Libraries",
    "cat.ov.libs.note": ("Library size is the 1/NH-weighted count of mapped reads that RPM is "
                         "computed on; reads in catalog loci are the library's own counts summed "
                         "over every catalog locus."),
    "cat.th.sample": "Library",
    "cat.th.group": "Group",
    "cat.th.size": "Library size",
    "cat.th.incat": "Reads in catalog loci",
    "cat.th.share": "Share",
    "cat.ov.lengths": "Read length per library",
    "cat.ov.lengths.note": "Whole library, primary alignments weighted by 1/NH.",
    "cat.ov.nolengths": "Not computed (report run with --no-library-qc).",
    "cat.ov.sim": "Similarity between libraries",
    "cat.ov.sim.note": ("Spearman correlation of log2(RPM + 1) over the {n} catalog "
                        "loci. It is rank-based: high values mean two libraries rank the loci "
                        "alike, not that every locus has the same level."),
    "cat.ov.sim.tip": "{a} vs {b}: ρ = {v}",
    "cat.ov.classes": "Loci per class",
    "cat.ov.classes.note": ("Catalog class: the class shared by the groups that detect the "
                            "locus; variable when they differ. Counted over the listed loci."),
    "cat.ov.bygroup": "Loci per class and group",
    "cat.ov.bygroup.note": ("A locus counts for a group when at least one of its libraries "
                            "detects it. Rows are catalog classes; every catalog locus counts."),
    "cat.th.class": "Class",
    "cat.th.catalog": "Catalog",
    "cat.list.title": "Catalog loci",
    "cat.list.sub": "One row per catalog locus, measured in every library.",
    "cat.f.one": "Only in one group",
    "cat.f.var": "Class varies",
    "cat.f.disc": "Has discordant",
    "cat.f.aria": "Filter loci",
    "cat.th.locus": "Locus",
    "cat.th.det": "Detected",
    "cat.th.conf": "Confirmed",
    "cat.th.reads": "Reads (top group)",
    "cat.th.detk": "{d}/{n} · {k}",
    "cat.th.groupcol": "{g} detected · confirmed",
    "cat.th.groupcol.tip": "libraries detecting / libraries in the group · confirming",
    "cat.sort.det": "Most detected",
    "cat.sort.reads": "Most reads",
    "cat.sort.disc": "Most discordant",
    "cat.sort.name": "Name",
    "cat.sort.aria": "Sort loci",
    "cat.shown": "{n} shown (of {m} listed)",
    "cat.list.none": "No locus matches these filters.",
    "cat.row.nodetail": "no figures (beyond --max-detail)",
    "cat.page.info": "Page {p} of {pages} ({n} loci)",
    "cat.state.absent": "absent",
    "cat.state.detected": "detected",
    "cat.state.confirmed": "confirmed",
    "cat.state.discordant": "discordant",
    "cat.state.unevaluable": "not evaluable",
    "cat.state.tip.absent": ("Below the presence thresholds (reads and RPM) set in the classify "
                             "config. Not proof that the locus is silent in this library."),
    "cat.state.tip.detected": ("Present. miRNA loci come from the miRNA annotation, so only "
                               "presence is evaluated."),
    "cat.state.tip.confirmed": ("Present, and this library's class matches its group average's "
                                "class. Agreement with the group, not evidence of function."),
    "cat.state.tip.discordant": "Present, with another class and no review flag.",
    "cat.state.tip.unevaluable": ("Present, but its class is ambiguous or flagged for review, so "
                                  "it cannot be compared with the group."),
    "cat.states.note": ("Presence thresholds come from the classify config and are not "
                        "calibrated. A library is compared with its own group's average, which "
                        "it is part of."),
    "cat.locus.back": "Back to the loci",
    "cat.locus.sub": "{where} · detected in {t} of {n} libraries · merged from {m} interval(s)",
    "cat.locus.bygroup": "Class of each group's average",
    "cat.locus.notcalled": "not detected or called",
    "cat.locus.states": "State in each library",
    "cat.th.state": "State",
    "cat.th.rpm": "RPM",
    "cat.th.libcls": "Library class",
    "cat.th.groupavg": "Group average",
    "cat.fig.rpm": "RPM per library",
    "cat.fig.rpm.tip": "Reads per million of each library (1/NH-weighted), one dot per library.",
    "cat.fig.libs": "n = {n} libraries",
    "cat.tip.rpm": "{v} RPM · {reads} reads · {state}",
    "cat.strips.note": ("Every library on the same x axis. The values are scaled per library "
                        "(see each figure), so the number at the right of each row says how many "
                        "reads or pairs it rests on: a thin library can look as strong as a deep one."),
    "cat.fig.cov": "Coverage per library",
    "cat.fig.cov.tip": "Mean alignment lines per base in each bin, sense up and antisense down.",
    "cat.fig.sizes": "Read size per library",
    "cat.fig.sizes.tip": "Reads 18 to 35 nt, weighted by 1/NH, sense up and antisense down.",
    "cat.fig.pp": "Ping-pong overlap per library",
    "cat.fig.pp.plant": "Overlap between strands per library",
    "cat.fig.pp.tip": "Pairs of reads on opposite strands by 5'-5' overlap, 1 to 30 nt.",
    "cat.fig.ph": "Phasing per library",
    "cat.fig.ph.tip": ("Pairs of 5' ends on the same strand by distance, 1 to 100 nt, both "
                       "strands summed."),
    "cat.lf.how": ("Each group: thin lines are its libraries, the thick line their mean; below, one "
                   "heatmap row per library, each row coloured on its own maximum. Click a library's "
                   "name to see it alone; click again to close it."),
    "cat.lf.btn": "{lib}: show or hide this library alone",
    "cat.lf.low.reads": "Faded: fewer than {n} reads; such rows do not set the y scale.",
    "cat.lf.low.pairs": "Faded: fewer than {n} pairs; such rows do not set the y scale.",
    "cat.lf.times": "{v}\u00d7",
    "cat.lf.y.cov": "Coverage per million reads",
    "cat.lf.y.share": "Share of reads (%)",
    "cat.lf.y.pairs": "Share of pairs (%)",
    "cat.lf.y.ph": "Fold over mean",
    "cat.lf.m.cov": ("Lines: coverage divided by the library's size in millions of reads, so "
                     "libraries of different depth are comparable. Sense above zero, antisense below; the "
                     "strand colours are used when one library is shown alone."),
    "cat.lf.m.sizes": ("Lines: share of the library's reads at the locus at each length, so a deep "
                       "library does not dwarf a shallow one. Sense above zero, antisense below."),
    "cat.lf.m.len": "Lines: share of each library's reads at each length.",
    "cat.lf.m.pp": ("Lines: share of the library's opposite-strand pairs at each overlap; the dashed "
                    "line marks 10 nt."),
    "cat.lf.m.ph": ("Lines: pairs at each distance divided by the library's mean over the 100 "
                    "distances, so 1 is the background and peaks at multiples of the phase stand out."),
    "mi.title": "Hairpin predicted by miRDeep2",
    "cat.mi.title": "miRNA predictions overlapping this locus",
    "cat.mi.note": ("Each library's own miRNA run: precursors predicted by miRDeep2 and checked by "
                    "miRScore (animal criteria). \"Passed miRScore\" means a prediction met those "
                    "criteria with that library's reads; it is not proof of a functional miRNA. "
                    "One prediction per library is listed (a pass first, then the most mature reads)."),
    "cat.mi.say": "{n} of {m} libraries have a miRDeep2 prediction here; {p} passed miRScore.",
    "cat.mi.th.res": "miRScore (animal criteria)",
    "cat.mi.th.mat": "Mature reads",
    "cat.mi.th.star": "Star reads",
    "cat.mi.th.score": "miRDeep2 score",
    "cat.mi.th.flags": "Failed criteria",
    "cat.mi.pass": "passed",
    "cat.mi.fail": "did not pass",
    "cat.mi.select": "Prediction drawn",
    "cat.mi.opt": "{lib} \u00b7 {res} \u00b7 {n} mature reads",
    "cat.mi.rowtip": "Draw this library's prediction below",
    "cat.mi.drawn": ("Drawn: {lib}'s prediction {name} ({res} miRScore), with {lib}'s own reads "
                     "(weighted by 1/NH)."),
    "cat.strip.reads": "{n} reads",
    "cat.strip.pairs": "{n} pairs",
    "cat.strip.none": "no reads",
    "cat.strip.nopairs": "no pairs",
    "cat.strip.tip": "{lib}: {v} at {x}",
    "cat.group.title": "Figures of one group",
    "cat.group.note": ("The group's libraries pooled with the weights classify used for the "
                       "group average, so each library weighs the same."),
    "cat.group.select": "Group",
    "cat.fig.err": "The BAMs could not be read for this locus.",
    "cat.fig.n.group": "n = {n} alignments in the group",
}
