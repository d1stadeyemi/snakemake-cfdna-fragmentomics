import pytest

from cfdnafrag.seeds import RANDOM_STEPS, all_seeds, derive_seed


def test_reproducible_and_fixed():
    assert all_seeds(1) == all_seeds(1)
    # Pinned value: if this changes, published results can't be regenerated.
    assert derive_seed(20261229, "matched_background") == 3721042951


def test_steps_and_masters_differ():
    assert len(set(all_seeds(1).values())) == len(RANDOM_STEPS)
    assert derive_seed(1, "bootstrap") != derive_seed(2, "bootstrap")


def test_unknown_step():
    with pytest.raises(ValueError, match="unknown random step"):
        derive_seed(1, "bootstrp")
