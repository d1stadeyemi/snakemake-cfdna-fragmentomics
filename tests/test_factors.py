import numpy as np
import pytest

from cfdnafrag import factors as fs
from cfdnafrag.factor_figure import factor_sites
from cfdnafrag.gc_bias import Cells, Contig

RNG = np.random.default_rng(3)


def test_distance():
    assert fs.distance(np.array([0, 10, 99]), np.array([20, 8])).tolist() == [8, 2, 79]
    assert (fs.distance(np.array([1, 2]), np.array([], dtype=int)) > 10**9).all()


@pytest.mark.parametrize("length", [100, 167])
def test_possible_midpoints_agree_with_fragment_filter(length):
    sequence = np.full(2000, ord("A"), dtype=np.uint8)
    contig = Contig.build(sequence, np.array([[0, 700], [750, 900], [905, 2000]]))
    start = np.arange(0, 2000 - length + 1)
    keep, _ = contig.locate(start, start + length, Cells(length, length))
    expected = np.zeros(2000, dtype=bool)
    expected[(2 * start[keep] + length) // 2] = True
    assert (fs.possible_midpoints(contig.stretch_end, length) == expected).all()


def test_best_supported():
    picked = fs.best_supported(np.array([1, 5, 3, 5, 3]), 3, RNG)
    assert {1, 3} < set(picked.tolist()) and len(picked) == 3


def test_background_has_the_same_cells_and_no_reuse():
    site = RNG.integers(0, 30, 2000)
    candidate = RNG.integers(5, 40, 20000)
    kept, (one, two) = fs.match_background(site, candidate, 3, 2, RNG)
    assert not set(one) & set(two) and len(set(one)) == len(one) == 3 * len(kept)
    for drawn in (one, two):
        assert (np.bincount(candidate[drawn], minlength=40) == 3 * np.bincount(site[kept], minlength=40)).all()
    assert site[kept].min() >= 5  # nothing to compare with below cell 5


def test_scarce_cells_lose_sites_instead_of_balance():
    kept, (one, two) = fs.match_background(np.zeros(10, int), np.zeros(13, int), 3, 2, RNG)
    assert len(kept) == 2 and len(one) == len(two) == 6


def test_cells_separate_centre_and_flank():
    cell = fs.gc_cell(np.array([0.40, 0.41, 0.42, 0.40, 1.0]), np.array([0.5, 0.51, 0.5, 0.52, 1.0]), 0.02)
    assert cell[0] == cell[1] and len(set(cell.tolist())) == 4


def simulate(dip, n=3000, depth=5.0, rng=RNG):
    """Sites in stretches that differ in copy number, with a background."""
    block = rng.integers(0, 150, 2 * n)
    level = depth * rng.gamma(20, 1 / 20, 150)[block]
    a = np.repeat([True, False], n)
    return block, rng.poisson(level * np.where(a, 1 - dip, 1)).astype(float), rng.poisson(level * 20) / 20, a


def test_planted_dip_is_recovered():
    block, c, f, a = simulate(0.2)
    b = fs.Blocks(block, 500, RNG)
    out = fs.compare(b.dips(c, f, a), b.dips(c, f, ~a))
    assert out["difference"] == pytest.approx(0.2, abs=0.03)
    assert out["ci_low"] < 0.2 < out["ci_high"] and out["p"] < 1e-6


def test_no_dip_gives_few_false_positives():
    rng, p = np.random.default_rng(11), []
    for _ in range(300):
        block, c, f, a = simulate(0.0, n=800, rng=rng)
        b = fs.Blocks(block, 200, rng)
        p.append(fs.compare(b.dips(c, f, a), b.dips(c, f, ~a))["p"])
    assert 0.02 < (np.array(p) < 0.05).mean() < 0.09


def test_fdr():
    assert fs.fdr(np.array([0.04, 0.01, 0.03])) == pytest.approx([0.04, 0.03, 0.04])


def test_figure_is_written(tmp_path):
    x = np.arange(-20, 21) * 100
    data = {s: {"x": x} | {f"{k}/{f}/{g}": RNG.normal(1, 0.1, 41) for k in ("raw", "corrected")
                           for f in "AB" for g in ("sites", "background")} for s in "xyz"}
    records = [{"sample_id": s, "factor": f, "study": "study", "library_prep": lib, "condition": "healthy",
                "excluded": False, "difference": 0.1, "difference_ci_low": 0.0, "difference_ci_high": 0.2,
                "raw_sites": 0.2} for s, lib in zip("xyz", ("a", "a", "b")) for f in "AB"]
    factor_sites(records, data, {"blood": ["A"], "breast": ["B"]}, tmp_path / "f.png")
    assert (tmp_path / "f.png").stat().st_size > 10_000
