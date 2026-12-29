"""Snakemake itself accepts the configs and refuses a typo by name."""
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
pytestmark = pytest.mark.skipif(not shutil.which("snakemake"), reason="needs snakemake")


def dry_run(configfile, workdir):
    # A separate working directory, so a pipeline that is running in the repo
    # neither blocks this test nor is blocked by it.
    if not (workdir / "config").exists():
        shutil.copytree(REPO / "config", workdir / "config")
    done = subprocess.run(
        ["snakemake", "-n", "--cores", "1", "-s", str(REPO / "workflow/Snakefile"),
         "--directory", str(workdir), "--configfile", str(configfile)],
        capture_output=True, text=True, cwd=workdir,
    )
    return done.returncode, done.stdout + done.stderr


@pytest.mark.parametrize("name", ["test", "config"])
def test_dry_run(name, tmp_path):
    code, text = dry_run(REPO / f"config/{name}.yaml", tmp_path)
    assert code == 0, text


def test_typo_is_named(tmp_path):
    bad = tmp_path / "bad.yaml"
    bad.write_text((REPO / "config/test.yaml").read_text().replace("sample_subset:", "sample_subst:"))
    code, text = dry_run(bad, tmp_path)
    assert code != 0
    assert "sample_subst" in text
