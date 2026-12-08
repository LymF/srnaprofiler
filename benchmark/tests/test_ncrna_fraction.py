"""ncRNA fraction: structural-RNA reads removed at mapping, used as evidence in classify."""
from types import SimpleNamespace

import pysam
import pytest

import mapping
import ncrna
import srnaprofiler
from records import ClusterRecord
from reporter import write_gff3, write_tsv

CFG = {"max_fraction": 0.5, "nudge": 0.05}


def bam(tmp_path, reads, name="removed.bam", contigs=("c1",)):
    """reads: [(contig, pos, nh)] of 21-nt alignments, coordinate sorted."""
    path = str(tmp_path / name)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": c, "LN": 10000} for c in contigs]}
    with pysam.AlignmentFile(path, "wb", header=header) as fh:
        for i, (contig, pos, nh) in enumerate(sorted(reads)):
            a = pysam.AlignedSegment(fh.header)
            a.query_name, a.query_sequence = f"r{i}", "T" * 21
            a.reference_name, a.reference_start = contig, pos
            a.cigarstring = "21M"
            a.set_tag("NH", nh)
            fh.write(a)
    pysam.index(path)
    return path


def rec(cls="siRNA", reads=10, start=100, end=300, chrom="c1"):
    return ClusterRecord(chrom=chrom, start=start, end=end, name="x", reads=reads,
                         cls=cls, confidence=0.8)


def test_fraction_is_removed_over_removed_plus_kept_with_1_over_nh(tmp_path):
    # inside: 10 unique + 20 reads of NH=4 (mass 5) = 15; outside the locus: ignored
    path = bam(tmp_path, [("c1", 120, 1)] * 10 + [("c1", 150, 4)] * 20 + [("c1", 900, 1)] * 7)
    r = rec(reads=5)
    ncrna.apply_ncrna([r], path, CFG)
    assert r.ncrna_fraction == 0.75


def test_a_read_overlapping_the_edge_counts_and_one_that_only_touches_does_not(tmp_path):
    path = bam(tmp_path, [("c1", 80, 1), ("c1", 79, 1), ("c1", 300, 1)])
    r = rec(reads=1)
    ncrna.apply_ncrna([r], path, CFG)     # only the read at 80 (80..101) reaches 100
    assert r.ncrna_fraction == 0.5


def test_above_the_limit_lowers_confidence_and_flags_review_keeping_the_class(tmp_path):
    r = rec(reads=1)
    n = ncrna.apply_ncrna([r], bam(tmp_path, [("c1", 120, 1)] * 3), CFG)
    assert (r.cls, r.confidence, r.review, n) == ("siRNA", 0.75, True, 1)


def test_at_or_below_the_limit_changes_nothing(tmp_path):
    r = rec(reads=2)
    ncrna.apply_ncrna([r], bam(tmp_path, [("c1", 120, 1)] * 2), CFG)   # exactly 0.5
    low = rec(reads=100)
    ncrna.apply_ncrna([low], bam(tmp_path, [], name="empty.bam"), CFG)
    assert (r.confidence, r.review) == (0.8, False)
    assert (low.ncrna_fraction, low.confidence, low.review) == (0.0, 0.8, False)


@pytest.mark.parametrize("cls", ["miRNA", "ambiguous"])
def test_mirna_and_ambiguous_get_the_value_only(tmp_path, cls):
    r = rec(cls=cls, reads=1)
    ncrna.apply_ncrna([r], bam(tmp_path, [("c1", 120, 1)] * 9), CFG)
    assert (r.ncrna_fraction, r.confidence, r.review) == (0.9, 0.8, False)


def test_contig_without_removed_reads_is_zero_and_no_shared_contig_is_an_error(tmp_path):
    path = bam(tmp_path, [("c1", 120, 1)])
    a, b = rec(), rec(chrom="c2")
    ncrna.apply_ncrna([a, b], path, CFG)
    assert b.ncrna_fraction == 0.0
    with pytest.raises(ValueError, match="no contig"):
        ncrna.apply_ncrna([rec(chrom="zzz")], path, CFG)


def test_missing_or_unindexed_bam_fails_early(tmp_path):
    with pytest.raises(ValueError, match="index"):
        ncrna.check_ncrna_bam(str(tmp_path / "nope.bam"))


@pytest.mark.parametrize("cfg", [{"max_fraction": 1.5}, {"nudge": -0.1}, {"nudge": "a"}, {"max_frac": 0.2}])
def test_bad_config_is_rejected(cfg):
    with pytest.raises(ValueError):
        ncrna.validate_ncrna_config(cfg)


@pytest.mark.parametrize("name", ["rules.yaml", "rules.plant.yaml"])
def test_shipped_configs_carry_the_ncrna_block(name):
    from pathlib import Path
    from decider import load_config
    block = load_config(str(Path(ncrna.__file__).parent / name))["ncrna"]
    assert ncrna.validate_ncrna_config(block) == CFG


def test_columns_only_when_the_option_is_used(tmp_path):
    r = rec()
    r.ncrna_fraction = 0.25
    write_tsv([r], tmp_path / "off.tsv")
    write_tsv([r], tmp_path / "on.tsv", ncrna=True)
    write_gff3([r], tmp_path / "on.gff3", ncrna=True)
    assert "ncrna_fraction" not in (tmp_path / "off.tsv").read_text()
    head, row = (tmp_path / "on.tsv").read_text().splitlines()
    assert dict(zip(head.split("\t"), row.split("\t")))["ncrna_fraction"] == "0.25"
    assert "ncrna_fraction=0.25" in (tmp_path / "on.gff3").read_text()


def test_cli_option_defaults_to_none():
    p = srnaprofiler.build_parser()
    base = ["classify", "-p", "x", "-o", "o", "--sam", "a.bam"]
    assert p.parse_args(base).ncrna_bam is None
    assert p.parse_args(base + ["--ncrna-bam", "r.bam"]).ncrna_bam == "r.bam"


def test_filter_command_keeps_the_removed_reads():
    cmd = mapping.build_ncrna_filter_cmd("db", "in.fq", "kept.fq", fmt="fastq",
                                         removed_out="gone.fq")
    assert cmd[cmd.index("--al") + 1] == "gone.fq"
    assert cmd[cmd.index("--un") + 1] == "kept.fq"
