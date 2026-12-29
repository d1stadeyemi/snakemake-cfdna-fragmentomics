"""The awk program that checks and standardises fragment files."""
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/standardise.awk"


def run(tmp_path, text, contigs="chr22"):
    (tmp_path / "sizes").write_text("chr21\t500\nchr22\t1000")
    done = subprocess.run(
        ["awk", "-v", f"contigs={contigs}", "-v", f"sizes={tmp_path / 'sizes'}",
         "-v", f"stats={tmp_path / 'stats'}", "-f", str(SCRIPT)],
        input=text, capture_output=True, text=True)
    return done.returncode, done.stdout, done.stderr


GOOD = "22\t5\t172\t60\t+\n22\t9\t990\t40\t-\n"


def test_five_and_six_columns_agree(tmp_path):
    expected = "chr22\t5\t172\t60\t+\nchr22\t9\t990\t40\t-\n"
    six = "#chrom\tstart\tend\tname\tmapq\tstrand\n" + "".join(
        "\t".join([*f[:3], ".", *f[3:]]) + "\n" for f in map(str.split, GOOD.splitlines()))
    assert run(tmp_path, GOOD)[:2] == (0, expected)
    assert run(tmp_path, six)[:2] == (0, expected)


def test_other_contigs_are_counted_but_dropped(tmp_path):
    code, out, _ = run(tmp_path, "21\t1\t9\t60\t+\n" + GOOD)
    assert code == 0 and out.count("\n") == 2
    assert (tmp_path / "stats").read_text().splitlines()[1:] == ["chr22\t2\t990", "all_lines_read\t3\tNA"]


@pytest.mark.parametrize("text, message", [
    (GOOD + "22\t20\t1001\t60\t+\n", "wrong genome build"),
    ("22\t9\t990\t60\t+\n22\t5\t50\t60\t+\n", "not sorted"),
    ("22\t5\t172\t60\t+\n", "truncated"),
    ("", "truncated"),
    ("22\t9\t9\t60\t+\n", "not before end"),
    ("22\t9\t99\n", "columns"),
    ("22\t9\t99\tx\t+\n", "unexpected values"),
    (GOOD + "21\t1\t490\t60\t+\n" + GOOD, "separate blocks"),
])
def test_problems_stop_the_run(tmp_path, text, message):
    code, _, err = run(tmp_path, text, "chr21,chr22" if "490" in text else "chr22")
    assert code == 1 and message in err
