import subprocess
from pathlib import Path

import numpy as np
import pytest

from cfdnafrag.plots import fragment_lengths
from cfdnafrag.qc import (
    judge, judge_sample, length_floor, overall, periodicity, sample_metrics, weighted_median,
)

AWK = Path(__file__).resolve().parents[1] / "workflow/scripts/fragment_tables.awk"
FEATURES = {"fragment_length": {"analysed": [30, 500], "mononucleosome": [120, 180], "very_short": [30, 80]}}
X = np.arange(1, 601)


def curve(amplitude=0.0, period=10.4, n=1e6):
    smooth = np.exp(-((X - 167) ** 2) / (2 * 25**2)) + 1e-3
    return np.round(n * smooth * np.exp(amplitude * np.cos(2 * np.pi * X / period))).astype(int)


def test_weighted_median():
    assert weighted_median(np.array([1, 2, 3]), np.array([1, 1, 5])) == 3


@pytest.mark.parametrize("period", [9.5, 10.4, 11.2])
def test_periodicity_is_recovered(period):
    found = periodicity(X, curve(0.08, period))
    assert abs(found["period"] - period) <= 0.3
    assert found["amplitude"] == pytest.approx(0.08, rel=0.2)
    assert found["r2"] > 0.9


def test_smooth_curve_has_no_periodicity():
    assert periodicity(X, curve())["amplitude"] < 0.005


def test_missing_short_fragments():
    whole = curve(0.3)  # as strong as the pattern gets in real data
    cut = np.where(X < 101, whole // 100, whole)
    assert length_floor(X, whole) == 0
    assert length_floor(X, cut) == 101
    # The step must not change the periodicity estimate.
    assert periodicity(X, cut) == periodicity(X, whole)


def test_periodicity_needs_counts_at_every_length():
    counts = curve(0.05)
    counts[119] = 0
    assert np.isnan(periodicity(X, counts)["amplitude"])


def test_metrics():
    used = np.zeros(600, int)
    used[[9, 49, 166, 299]] = [10, 20, 60, 10]  # lengths 10, 50, 167, 300
    every = used.copy()
    every[166] += 100
    m = sample_metrics(X, every, used, FEATURES, mappable_bases=1000)
    assert (m["fragments"], m["fragments_used"]) == (200, 90)
    assert (m["modal_length"], m["median_length"]) == (167, 167)
    assert m["low_mapq"] == pytest.approx(0.5)
    assert m["outside_length_range"] == pytest.approx(0.1)
    assert m["mononucleosome"] == pytest.approx(60 / 90)
    assert m["very_short"] == pytest.approx(20 / 90)
    assert m["mean_coverage"] == pytest.approx((20 * 50 + 60 * 167 + 10 * 300) / 1000)


def test_judging():
    limits = {"warn": [10, 20], "fail": [5, 30]}
    assert [judge(v, limits) for v in (15, 10, 25, 31, 4, float("nan"))] == [
        "pass", "pass", "warn", "fail", "fail", "fail"]
    t = {"any_library": {"a": limits}, "double_stranded": {"b": limits},
         "single_stranded": {"b": {"warn": [0, 5], "fail": [0, 6]}}}
    m = {"a": 15, "b": 15}
    assert judge_sample(m, "double_stranded", t) == {"a": "pass", "b": "pass"}
    assert judge_sample(m, "single_stranded", t) == {"a": "pass", "b": "fail"}
    assert judge_sample(m, "unknown", t) == {"a": "pass", "b": "not_judged"}
    assert overall({"a": "pass", "b": "not_judged"}) == "warn"


def test_awk_tables(tmp_path):
    (tmp_path / "sizes").write_text("chr22\t250\n")
    text = ("chr22\t0\t120\t60\t+\n"    # short, midpoint 60, bin 0
            "chr22\t10\t190\t60\t+\n"   # long, midpoint 100, bin 1
            "chr22\t10\t190\t29\t+\n"   # poorly mapped
            "chr22\t220\t230\t60\t+\n")  # below the analysed range
    subprocess.run(
        ["awk", "-v", "min_mapq=30", "-v", "bin=100", "-v", f"sizes={tmp_path / 'sizes'}",
         "-v", "contigs=chr22", "-v", "analysed=30,500", "-v", "short=100,150", "-v", "long=151,220",
         "-v", f"lengths_out={tmp_path / 'l'}", "-v", f"bins_out={tmp_path / 'b'}", "-f", str(AWK)],
        input=text, text=True, check=True)
    lengths = {int(r[0]): (int(r[1]), int(r[2])) for r in
               (line.split() for line in (tmp_path / "l").read_text().splitlines()[1:])}
    assert len(lengths) == 500
    assert (lengths[120], lengths[180], lengths[10], lengths[200]) == ((1, 1), (2, 1), (1, 1), (0, 0))
    assert (tmp_path / "b").read_text().splitlines()[1:] == [
        "chr22\t0\t100\t1\t0\t1", "chr22\t100\t200\t0\t1\t1", "chr22\t200\t250\t0\t0\t0"]


def test_figure_is_written(tmp_path):
    samples = [{"sample_id": s, "library_prep": lib, "condition": c} for s, lib, c in
               [("a", "double_stranded", "healthy"), ("b", "single_stranded", "cancer")]]
    fragment_lengths(samples, {"a": (X, curve(0.05)), "b": (X, curve(0.03))}, tmp_path / "f.png")
    assert (tmp_path / "f.png").stat().st_size > 10_000
