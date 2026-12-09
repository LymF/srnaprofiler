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
