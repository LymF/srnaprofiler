import pytest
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
