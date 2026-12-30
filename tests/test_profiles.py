import numpy as np
import pytest

from cfdnafrag import profiles as pf
from cfdnafrag.plots import STEPS, gene_starts

RNG = np.random.default_rng(1)


def test_rows_match_brute_force():
    bins = pf.Bins(45, 15)
    middle = RNG.integers(0, 1000, 5000)
    w = RNG.random(5000)
    sites, minus = np.array([100, 500, 900]), np.array([False, True, False])
    rows = pf.site_rows(middle, w, sites, minus, bins, 1000)
    for i, s in enumerate(sites):
        for j, x in enumerate(bins.x):
            offset = (middle - s) * (-1 if minus[i] else 1)
            assert rows[i, j] == pytest.approx(w[np.abs(offset - x) <= 7].sum(), rel=1e-5)


def test_usable_sites():
    regions = np.array([[0, 500], [520, 1000]])
    sites = np.array([5, 100, 510, 995])
    assert pf.usable_sites(sites, regions, 1000, 50, 0.9).tolist() == [False, True, False, False]
    assert pf.usable_sites(sites, regions, 1000, 50, 0.7).tolist() == [False, True, True, False]


def test_balance_equalises_gc():
    active = np.repeat([True, False], 5000)
    gc = np.concatenate([RNG.normal(0.6, 0.05, 5000), RNG.normal(0.5, 0.08, 5000)]).clip(0, 0.99)
    stratum, w = pf.balance(gc, active)
    a, s = w * active, w * ~active
    assert np.average(gc, weights=a) == pytest.approx(np.average(gc, weights=s), abs=0.003)
    assert a.sum() == pytest.approx(s.sum())
    assert pf.effective_number(s) < (s > 0).sum()


def make_sites(dip_active, dip_silent, n=3000, depth=20):
    active = np.repeat([True, False], n)
    level = np.where(active, 1 - dip_active, 1 - dip_silent)
    return RNG.poisson(depth * level).astype(float), RNG.poisson(depth, 2 * n).astype(float), active


def test_dip_bootstrap_and_shuffle():
    centre, flank, active = make_sites(0.3, 0.1)
    one = np.ones(len(active))
    difference = pf.dip(centre, flank, one * active) - pf.dip(centre, flank, one * ~active)
    assert difference == pytest.approx(0.2, abs=0.02)
    boot = pf.bootstrap_dips(centre, flank, one * active, 500, RNG)
    assert np.quantile(boot, 0.025) < 0.3 < np.quantile(boot, 0.975)
    null = pf.shuffled_differences(centre, flank, active, np.zeros(len(active), int), one, 300, RNG)
    assert abs(null.mean()) < 0.005 and pf.p_value(difference, null) < 0.01


def test_a_pure_gc_effect_disappears_after_matching():
    # The dip depends on GC only, and active genes are GC-rich.
    active = np.repeat([True, False], 4000)
    gc = np.concatenate([RNG.normal(0.6, 0.06, 4000), RNG.normal(0.5, 0.08, 4000)]).clip(0.2, 0.9)
    centre, flank = RNG.poisson(40 * (1.2 - gc)).astype(float), RNG.poisson(40, 8000).astype(float)
    one = np.ones(8000)
    naive = pf.dip(centre, flank, one * active) - pf.dip(centre, flank, one * ~active)
    stratum, w = pf.balance(gc, active)
    matched = pf.dip(centre, flank, w * active) - pf.dip(centre, flank, w * ~active)
    null = pf.shuffled_differences(centre, flank, active, stratum, w, 300, RNG)
    assert naive > 0.08 and abs(matched) < 0.02
    assert pf.p_value(matched, null) > 0.01


def test_expression_groups():
    groups = pf.expression_groups(np.array([0, 5, 1, 0.05, 100, 50, 10]), 0.1, ["low", "high"])
    assert groups.tolist() == ["silent", "low", "low", "silent", "high", "high", "low"]


def test_figure_is_written(tmp_path):
    names = ["silent", "low", "medium", "high", "silent_matched", "high_matched"]
    x = np.arange(-20, 21) * 100
    data = {s: {"x": x} | {f"{k}/{g}": RNG.normal(1, 0.1, 41) for k in ("raw", "corrected") for g in names} for s in "abc"}
    samples = [{"sample_id": s, "study": "x", "library_prep": lib, "condition": "healthy", "excluded": False,
                "ci_low": 0.0, "ci_high": 0.3} | {k: 0.1 for k in STEPS}
               for s, lib in zip("abc", ("double_stranded", "single_stranded", "single_stranded"))]
    gene_starts(samples, data, tmp_path / "f.png")
    assert (tmp_path / "f.png").stat().st_size > 10_000
