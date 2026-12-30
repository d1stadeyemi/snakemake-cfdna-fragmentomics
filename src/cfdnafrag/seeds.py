"""One master seed in the config, one derived seed per random step.

Deriving seeds by name means that adding or reordering steps never changes the
random numbers of the existing ones.
"""

from __future__ import annotations

import hashlib

# Every randomised step in the pipeline must be listed here, so that its seed
# is written to run_info.json.
RANDOM_STEPS = (
    "matched_background",   # GC-matched control regions
    "fragment_shift",       # control for nucleosome calls
    "random_sites",         # control for profiles at CTCF sites
    "pool_donors",          # samples drawn for pools of equal size
    "profile_permutation",  # p-values for composite profiles
    "cv_splits",            # cross-validation folds
    "label_permutation",    # classifier null distribution
    "bootstrap",            # confidence intervals
    "subsample",            # downsampling and learning curves
)


def derive_seed(master: int, step: str) -> int:
    """A stable 32-bit seed for one named random step."""
    if step not in RANDOM_STEPS:
        raise ValueError(f"unknown random step '{step}'; add it to RANDOM_STEPS")
    digest = hashlib.sha256(f"{master}:{step}".encode()).digest()
    return int.from_bytes(digest[:4], "big")


def all_seeds(master: int) -> dict[str, int]:
    return {step: derive_seed(master, step) for step in RANDOM_STEPS}
