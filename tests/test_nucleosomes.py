import numpy as np
import pytest

from cfdnafrag import nucleosomes as nuc
from cfdnafrag.plots import nucleosomes as figure


def slow_score(start, end, n, window):
    half = window // 2
    out = np.zeros(n, int)
    for p in range(n):
        lo, hi = p - half, p + half - 1
        for s, e in zip(start, end):
            if s < lo and e - 1 > hi:
                out[p] += 1
            elif lo <= s <= hi or lo <= e - 1 <= hi:
                out[p] -= 1
    return out


def test_score_matches_the_definition():
    rng = np.random.default_rng(1)
    start = np.concatenate([[0, 5, 420], rng.integers(0, 420, 30)]).astype(np.int32)
    length = np.concatenate([[120, 121, 180], rng.integers(120, 181, 30)]).astype(np.int32)
    steps = np.zeros(601, np.int32)
    nuc.add_fragments(steps, start, start + length, 120)
    assert (np.cumsum(steps)[:600] == slow_score(start, start + length, 600, 120)).all()


def bumps(sizes, gap=60):
    parts = [np.full(gap, -2.0)]
    for n in sizes:
        parts += [5 * np.sin(np.pi * (np.arange(n) + 0.5) / n), np.full(gap, -2.0)]
    return np.concatenate(parts).astype(np.float32)


def test_region_sizes():
    # Too short, normal, too long.
    s, e, v = nuc.call_peaks(bumps([30, 100, 500]))
    assert len(s) == 1
    assert (s[0] + e[0]) / 2 == pytest.approx(60 + 30 + 60 + 50, abs=1)
    assert v[0] == pytest.approx(7, abs=0.05)  # maximum 5, flanking minima -2


def test_long_region_can_hold_two_nucleosomes():
    x = np.arange(300)
    y = np.concatenate([[-1], 3 + 2 * np.cos(2 * np.pi * (x - 75) / 150), [-1]]).astype(np.float32)
    s, e, v = nuc.call_peaks(y)
    assert ((s + e) // 2).tolist() == pytest.approx([76, 226], abs=2)
    assert v == pytest.approx([5, 5], abs=0.01)  # flanking minima count as zero


def test_short_dips_do_not_split_a_region():
    y = bumps([100])
    y[108:113] = -0.1
    assert len(nuc.call_peaks(y)[0]) == 1


def simulate(n=400_000, spacing=190, depth=30, shift=0):
    """Fragments of phased nucleosomes, optionally shifted at random."""
    rng = np.random.default_rng(2)
    count = n * depth // 165
    centre = rng.integers(2, n // spacing - 2, count) * spacing + np.rint(rng.normal(0, 12, count)).astype(int)
    length = np.clip(np.rint(rng.normal(165, 8, count)), 120, 180).astype(np.int32)
    start = (centre - length // 2 + (rng.integers(-shift, shift + 1, count) if shift else 0)).clip(0, n - 200)
    steps = np.zeros(n + 1, np.int32)
    nuc.add_fragments(steps, start.astype(np.int32), (start + length).astype(np.int32), 120)
    return np.cumsum(steps, dtype=np.int32)[:n]


def test_spacing_is_recovered_and_control_scores_lower():
    none = np.array([], int)
    s, e, v, _ = nuc.scan(simulate(), none, 1000)
    centres = (s + e) // 2
    assert nuc.modal_spacing(nuc.spacing_histogram(centres)) == pytest.approx(190, abs=5)
    # Calls sit on the true centres.
    assert np.median(np.abs((centres + 95) % 190 - 95)) <= 5
    _, _, control, _ = nuc.scan(simulate(shift=500), none, 1000)
    assert (v > np.quantile(control, 0.95)).mean() > 0.9


def test_blocks_do_not_change_the_result():
    score, sites = simulate(), np.array([50_000, 123_456, 200_010, 500])
    whole = nuc.scan(score, sites, 1000)
    pieces = nuc.scan(score, sites, 1000, block=50_000)
    for a, b in zip(whole, pieces):
        assert np.allclose(a, b, equal_nan=True, atol=1e-3)
    assert np.isnan(whole[3][3]).all()  # too close to the end of the contig


def test_wave():
    x = np.arange(-1000, 1001)
    height, period = nuc.wave(2 * np.cos(2 * np.pi * np.abs(x) / 185))
    assert period == pytest.approx(185, abs=1)
    assert height == pytest.approx(2 / np.sqrt(2), rel=0.05)


def test_mean_profile_ignores_extremes_and_missing():
    rows = np.ones((200, 5), np.float32)
    rows[0], rows[1] = 1e6, np.nan
    assert nuc.mean_profile(rows).tolist() == [1] * 5


def test_figure_is_written(tmp_path):
    rng = np.random.default_rng(1)
    d = {"spacing_real": rng.integers(1, 9, 501), "spacing_shifted": rng.integers(1, 9, 501),
         "ctcf": rng.normal(size=2001), "random": rng.normal(size=2001), "ctcf_shifted": rng.normal(size=2001),
         "example_name": np.array(["chr1:5"]), "example_real": rng.normal(size=(1, 2001)),
         "example_shifted": rng.normal(size=(1, 2001))}
    figure([{"unit": "pool_a", "samples": 3, "ctcf_sites": 10}], {"pool_a": d}, tmp_path / "f.png")
    assert (tmp_path / "f.png").stat().st_size > 10_000
