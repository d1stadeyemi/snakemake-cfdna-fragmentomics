"""Which version of the code produced a result."""

from __future__ import annotations

import subprocess
from pathlib import Path


def code_version(repo: str | Path) -> str:
    """Short git commit, with "-dirty" if tracked files have uncommitted
    changes, or "no-git-commit" outside a repository with a commit."""
    try:
        done = subprocess.run(
            ["git", "-C", str(repo), "describe", "--always", "--dirty", "--exclude=*"],
            capture_output=True, text=True, check=True,
        )
    except (OSError, subprocess.CalledProcessError):
        return "no-git-commit"
    return done.stdout.strip()
