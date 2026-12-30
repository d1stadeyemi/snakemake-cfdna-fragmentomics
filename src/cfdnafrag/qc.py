"""Per-sample quality metrics from a fragment length distribution."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np

# The ~10.4 bp pattern (Snyder et al. 2016) comes from the helical pitch of DNA
# on the nucleosome surface. Measured from 110 bp: files made from 100 bp reads
# have almost no fragments shorter than the read, and that step would distort
# the fit (smoothing reaches 5 bp further down).
PERIOD_LENGTHS = (110, 160)
PERIOD_SEARCH = (8.0, 13.0)
SMOOTHING = 11  # bp; about one period, so averaging removes the pattern itself


def weighted_median(values: np.ndarray, counts: np.ndarray) -> int:
    cumulative = np.cumsum(counts)
    return int(values[np.searchsorted(cumulative, cumulative[-1] / 2)])


def share(lengths: np.ndarray, counts: np.ndarray, bounds: tuple[int, int]) -> float:
    """Fraction of fragments whose length lies within bounds, ends included."""
    inside = (lengths >= bounds[0]) & (lengths <= bounds[1])
    return float(counts[inside].sum() / counts.sum())


def periodic_signal(lengths: np.ndarray, counts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Relative deviation of each count from its local average, 110 to 160 bp.

    Lengths must be consecutive. Empty arrays if any count needed is zero.
    """
    half = SMOOTHING // 2
    lo, hi = PERIOD_LENGTHS[0] - half, PERIOD_LENGTHS[1] + half
    window = (lengths >= lo) & (lengths <= hi)
    y = counts[window].astype(float)
    if len(y) != hi - lo + 1 or (y <= 0).any():
        return np.array([]), np.array([])
    log_counts = np.log(y)
    trend = np.convolve(log_counts, np.ones(SMOOTHING) / SMOOTHING, mode="valid")
    return lengths[window][half:-half], log_counts[half:-half] - trend


def length_floor(lengths: np.ndarray, counts: np.ndarray) -> int:
    """Shortest length above which nothing is missing, or 0 if there is no step.

    Many files lose fragments shorter than the sequencing read, which shows as
    a sudden rise in counts. Returns the last length, up to 130 bp, that holds
    at least 1.8 times as many fragments as the one before. The 10 bp pattern
    never rises that fast.
    """
    level = 1e-5 * counts.sum()  # ignore jumps between near-empty lengths
    floor = 0
    for i in range(1, len(lengths)):
        if lengths[i] > 130:
            break
        if counts[i] > level and counts[i] >= 1.8 * counts[i - 1]:
            floor = int(lengths[i])
    return floor


def periodicity(lengths: np.ndarray, counts: np.ndarray) -> dict[str, float]:
    """Best-fitting sine wave to the periodic signal.

    amplitude is half the peak-to-trough height, as a fraction of the local
    count (0.05 = 5%); r2 is the share of the signal's variance explained.
    """
    x, y = periodic_signal(lengths, counts)
    if len(x) == 0:
        return {"period": float("nan"), "amplitude": float("nan"), "r2": float("nan")}
    best = None
    for period in np.arange(PERIOD_SEARCH[0], PERIOD_SEARCH[1] + 0.05, 0.1):
        angle = 2 * np.pi * x / period
        design = np.column_stack([np.sin(angle), np.cos(angle), np.ones_like(angle)])
        coef, *_ = np.linalg.lstsq(design, y, rcond=None)
        residual = float(((y - design @ coef) ** 2).sum())
        if best is None or residual < best[0]:
            best = (residual, float(period), float(np.hypot(coef[0], coef[1])))
    total = float(((y - y.mean()) ** 2).sum())
    return {
        "period": round(best[1], 1),
        "amplitude": best[2],
        "r2": 1 - best[0] / total if total > 0 else float("nan"),
    }


def sample_metrics(
    lengths: np.ndarray,
    all_counts: np.ndarray,
    used_counts: np.ndarray,
    features: Mapping[str, Any],
    mappable_bases: int,
) -> dict[str, float]:
    """Metrics of one sample.

    all_counts holds every fragment; used_counts only those that are mapped
    well enough. Lengths are consecutive integers.
    """
    lo, hi = features["fragment_length"]["analysed"]
    inside = (lengths >= lo) & (lengths <= hi)
    x, used = lengths[inside], used_counts[inside]
    if used.sum() == 0:
        raise ValueError("no usable fragments")
    wave = periodicity(x, used)
    return {
        "fragments": int(all_counts.sum()),
        "fragments_used": int(used.sum()),
        "low_mapq": float(1 - used_counts.sum() / all_counts.sum()),
        "outside_length_range": float(1 - used.sum() / used_counts.sum()),
        "mean_coverage": float((x * used).sum() / mappable_bases),
        "median_length": weighted_median(x, used),
        "modal_length": int(x[np.argmax(used)]),
        "mononucleosome": share(x, used, features["fragment_length"]["mononucleosome"]),
        "very_short": share(x, used, features["fragment_length"]["very_short"]),
        "length_floor": length_floor(x, used),
        "period": wave["period"],
        "period_amplitude": wave["amplitude"],
        "period_r2": wave["r2"],
    }


def judge(value: float, limits: Mapping[str, list[float]]) -> str:
    """pass, warn or fail. Each limit is the accepted range [low, high]."""
    if np.isnan(value):
        return "fail"
    for status in ("fail", "warn"):
        low, high = limits[status]
        if not low <= value <= high:
            return status
    return "pass"


def judge_sample(
    metrics: Mapping[str, float], library_prep: str, thresholds: Mapping[str, Any]
) -> dict[str, str]:
    """Status of every judged metric. Length limits depend on the library type,
    so they are "not_judged" when that is unknown."""
    result = {m: judge(metrics[m], lim) for m, lim in thresholds["any_library"].items()}
    for metric in thresholds["double_stranded"]:
        result[metric] = (
            "not_judged" if library_prep == "unknown"
            else judge(metrics[metric], thresholds[library_prep][metric])
        )
    return result


def overall(statuses: Mapping[str, str]) -> str:
    """The worst status; an unjudged metric limits a sample to "warn"."""
    found = set(statuses.values())
    if "fail" in found:
        return "fail"
    return "warn" if found & {"warn", "not_judged"} else "pass"
