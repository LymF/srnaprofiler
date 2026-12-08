"""Each command asks only for the tools it runs; a bare `setup` installs everything."""
import pytest

import setup_module as sm
import srnaprofiler


def missing(argv, have=()):
    args = srnaprofiler.build_parser().parse_args(argv)
    return sm.missing_tools(args, which=lambda n: n if n in have else None)


CLASSIFY = ["classify", "-p", "x", "-o", "o", "--sam", "a.bam"]
REPORT = ["report", "--clusters", "a", "--bam", "b", "-o", "o"]
PLOTS = ["classplots", "--clusters", "a", "--bam", "b", "-o", "o"]
MAP = ["mapping", "-p", "x", "-o", "o", "--reads", "r.fq"]
MIRNA = ["mirna", "-p", "x", "-o", "o", "-g", "g.fa", "--reads", "r.fq", "--species", "s"]


@pytest.mark.parametrize("argv", [CLASSIFY, REPORT, PLOTS])
def test_commands_that_run_no_external_tool_need_none(argv):
    assert missing(argv) == []


def test_mapping_needs_bowtie_and_samtools_and_bowtie_build_only_with_a_genome():
    assert missing(MAP + ["--index-prefix", "i"]) == ["bowtie", "samtools"]
    assert missing(MAP + ["-g", "g.fa"]) == ["bowtie", "samtools", "bowtie-build"]
    assert missing(MAP + ["-g", "g.fa"], have=("bowtie", "samtools", "bowtie-build")) == []


def test_qc_needs_one_trimmer_only_when_there_are_reads():
    genome_only = ["qc", "-p", "x", "-o", "o", "-g", "g.fa"]
    reads = ["qc", "-p", "x", "-o", "o", "--reads1", "r.fq"]
    assert missing(genome_only) == []
    assert missing(reads) == ["fastp or cutadapt"]
    assert missing(reads, have=("cutadapt",)) == []


def test_mirna_asks_for_the_chosen_engine_only():
    p2 = missing(MIRNA + ["--engine", "mirdeep-p2"])
    md2 = missing(MIRNA + ["--engine", "mirdeep2"])
    assert p2 == ["bowtie", "bowtie-build", "RNAfold"]
    assert "miRDeep2.pl" in md2 and "mapper.pl" in md2 and "miRDeep2.pl" not in p2


def test_setup_needs_nothing():
    assert missing(["setup"]) == []


def test_a_missing_tool_stops_the_command_and_names_the_fix(monkeypatch, capsys):
    monkeypatch.setattr(sm.shutil, "which", lambda n: None)
    monkeypatch.setattr("sys.argv", ["srnaprofiler.py", *MAP, "--index-prefix", "i"])
    with pytest.raises(SystemExit) as e:
        srnaprofiler.main()
    out = capsys.readouterr()
    assert e.value.code == 1 and "setup" in out.out + out.err


def run_setup(argv, monkeypatch):
    calls = []
    monkeypatch.setattr(sm, "run_tools", lambda a, verify=True: calls.append(("tools", verify)) or 0)
    monkeypatch.setattr(sm, "run_data", lambda a: calls.append(("data", a.data)) or 0)
    monkeypatch.setattr(sm, "run_check", lambda a: calls.append(("check",)) or 0)
    monkeypatch.setattr(sm, "default_data_dir", lambda: "/d")
    args = srnaprofiler.build_parser().parse_args(argv)
    with pytest.raises(SystemExit) as e:
        args.func(args)
    return calls, e.value.code


def test_bare_setup_installs_tools_and_data_then_checks(monkeypatch):
    assert run_setup(["setup"], monkeypatch) == ([("tools", False), ("data", "/d"), ("check",)], 0)


def test_setup_flags_still_do_one_thing(monkeypatch):
    assert run_setup(["setup", "--check"], monkeypatch)[0] == [("check",)]
    assert run_setup(["setup", "--tools"], monkeypatch)[0] == [("tools", True)]
    assert run_setup(["setup", "--data", "x"], monkeypatch)[0] == [("data", "x")]


def test_bare_setup_with_data_dir_installs_everything_there(monkeypatch):
    calls, _ = run_setup(["setup", "--all", "--data", "x"], monkeypatch)
    assert calls == [("tools", False), ("data", "x"), ("check",)]


def test_default_data_dir_reuses_an_index_already_recorded(monkeypatch, tmp_path):
    import utils
    for e in sm._EBWT:
        (tmp_path / f"ncrna.{e}.ebwt").write_text("")
    monkeypatch.setattr(utils, "user_config", lambda: {"ncrna_db": str(tmp_path / "ncrna")})
    assert sm.default_data_dir() == str(tmp_path)
    monkeypatch.setattr(utils, "user_config", lambda: {})
    assert sm.default_data_dir().endswith("data")


@pytest.mark.parametrize("pkg", ["fastp", "mirdeep2", "mirscore", "logomaker", "scikit-learn", "lightgbm"])
def test_setup_installs_what_the_commands_use(pkg):
    assert pkg in sm.CONDA_PACKAGES
