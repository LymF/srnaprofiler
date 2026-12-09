import bamutil
from cohort import average, load_collapsed, union_intervals
from samio import Aln, weight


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
    bamutil.make_seq_bam(path, [("c1", 10, "A" * 21, "+", None)] * 3)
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
