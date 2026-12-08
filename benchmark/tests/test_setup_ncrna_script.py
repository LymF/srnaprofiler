"""`setup --data` runs a script of the repo, so a fresh clone must carry it."""
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = "extras/fetch_ncrna_db.sh"


def test_ncrna_script_is_tracked_by_git():
    got = subprocess.run(["git", "-C", str(ROOT), "ls-files", SCRIPT],
                         capture_output=True, text=True, check=True).stdout.strip()
    assert got == SCRIPT


def test_ncrna_script_is_valid_bash():
    subprocess.run(["bash", "-n", str(ROOT / SCRIPT)], check=True)
