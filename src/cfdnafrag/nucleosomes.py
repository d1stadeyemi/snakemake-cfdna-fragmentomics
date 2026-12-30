"""Nucleosome positions from the windowed protection score (Snyder et al. 2016).

The score at a position is the number of fragments that span a window centred
there, minus the number that end inside it. High values mean protected DNA.
"""

from __future__ import annotations

import bottleneck as bn
import numpy as np
from numba import njit
from scipy.signal import savgol_filter

MEDIAN_WINDOW = 1001  # running median that removes slow changes in coverage
SMOOTHING = (21, 2)  # Savitzky-Golay window and polynomial order
MAX_GAP = 5  # positions at or below zero tolerated inside a region
CORE = (50, 150)  # accepted size of a nucleosome call
MAX_REGION = 450
MARGIN = 2000  # overlap between blocks, so that block edges do not matter


@njit
def add_fragments(steps: np.ndarray, start: np.ndarray, end: np.ndarray, window: int) -> None:
    """Add fragments to an array whose running sum is the protection score.

    steps has one entry more than the contig. A fragment covers start..end-1
    and must be at least as long as the window, which covers p - half to
    p + half - 1. The fragment spans it for p from start + half + 1 to
    end - half - 1 and otherwise ends inside it.
    """
    half, last = window // 2, len(steps) - 1
    for i in range(len(start)):
        s, e = start[i], end[i]
        inner = min(s + half + 1, last)
        steps[max(s - half + 1, 0)] -= 1
        steps[inner] += 2
        steps[max(min(e - half, last), inner)] -= 2
        steps[min(e + half, last)] += 1


def normalise(score: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Score minus its running median, raw and smoothed."""
    half = MEDIAN_WINDOW // 2
    padded = np.concatenate([score, np.full(half, np.nan)]).astype(np.float64)
    adjusted = score - bn.move_median(padded, MEDIAN_WINDOW, min_count=1)[half:]
    return adjusted.astype(np.float32), savgol_filter(adjusted, *SMOOTHING).astype(np.float32)


@njit
def _flank_minimum(y: np.ndarray, i: int, step: int) -> float:
    """Lowest value from i outwards until the track rises above zero again."""
    low = 0.0
    while 0 <= i < len(y) and y[i] <= 0:
        low = min(low, y[i])
        i += step
    return low


@njit
def call_peaks(y: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Start, end and score of nucleosome calls on a smoothed, adjusted track.

    Regions above zero (gaps of up to MAX_GAP allowed) of 50 to 150 bp give one
    call: the stretch above the region's median with the largest sum. Regions
    of up to 450 bp give every such stretch that is itself 50 to 150 bp long.
    The call score is the maximum minus the mean of the two flanking minima
    (taken as zero for the longer regions).
    """
    starts, ends, scores = [], [], []
    n, i = len(y), 0
    while i < n:
        if y[i] <= 0:
            i += 1
            continue
        first = last = i
        while i < n and i - last <= MAX_GAP + 1:
            if y[i] > 0:
                last = i
            i += 1
        i = last + 1
        size = last + 1 - first
        if size < CORE[0] or size > MAX_REGION:
            continue
        middle = np.median(y[first : last + 1])
        best, best_start, best_end = -1.0, 0, 0
        j = first
        while j <= last:
            if y[j] <= middle:
                j += 1
                continue
            k, total = j, 0.0
            while k <= last and y[k] > middle:
                total += y[k]
                k += 1
            if size <= CORE[1]:
                if total > best:
                    best, best_start, best_end = total, j, k
            elif CORE[0] <= k - j <= CORE[1]:
                starts.append(j)
                ends.append(k)
                scores.append(float(y[j:k].max()))
            j = k
        if size <= CORE[1] and best > 0:
            flanks = _flank_minimum(y, first - 1, -1) + _flank_minimum(y, last + 1, 1)
            starts.append(best_start)
            ends.append(best_end)
            scores.append(float(y[best_start:best_end].max()) - flanks / 2)
    return np.array(starts, np.int64), np.array(ends, np.int64), np.array(scores, np.float64)


def scan(
    score: np.ndarray, sites: np.ndarray, flank: int, block: int = 5_000_000
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Calls on a whole contig, and the adjusted score around each site.

    Works in overlapping blocks to limit memory. Rows of the profile are NaN
    for sites too close to an end of the contig.
    """
    n = len(score)
    calls = []
    profile = np.full((len(sites), 2 * flank + 1), np.nan, dtype=np.float32)
    for lo in range(0, n, block):
        hi = min(lo + block, n)
        a, b = max(lo - MARGIN, 0), min(hi + MARGIN, n)
        if not score[a:b].any():
            continue
        adjusted, smooth = normalise(score[a:b])
        s, e, v = call_peaks(smooth)
        s, e = s + a, e + a
        centre = (s + e) // 2
        inside = (centre >= lo) & (centre < hi)
        calls.append((s[inside], e[inside], v[inside]))
        for i in np.flatnonzero((sites >= lo) & (sites < hi)):
            p = sites[i]
            if p - flank >= a and p + flank < b:
                profile[i] = adjusted[p - flank - a : p + flank + 1 - a]
    if not calls:
        return np.array([], int), np.array([], int), np.array([], float), profile
    return *(np.concatenate(c) for c in zip(*calls)), profile


def spacing_histogram(centres: np.ndarray, maximum: int = 500) -> np.ndarray:
    """Counts of distances 0..maximum between neighbouring calls of one contig."""
    distance = np.diff(np.sort(centres))
    return np.bincount(distance[distance <= maximum], minlength=maximum + 1)


def modal_spacing(histogram: np.ndarray) -> int:
    """Most common distance, after averaging over 11 bp to suppress noise."""
    return int(np.argmax(np.convolve(histogram, np.ones(11) / 11, mode="same")))


def mean_profile(profile: np.ndarray, drop: float = 0.01) -> np.ndarray:
    """Average over sites, leaving out the few with the most extreme values
    (repeats and copy number changes can outweigh thousands of normal sites)."""
    rows = profile[~np.isnan(profile).any(axis=1)]
    if len(rows) == 0:
        return np.full(profile.shape[1], np.nan)
    extreme = np.abs(rows).max(axis=1)
    return rows[extreme <= np.quantile(extreme, 1 - drop)].mean(axis=0)


def wave(mean: np.ndarray, inner: int = 150) -> tuple[float, float]:
    """Height (standard deviation) and period of the waves beside a site.

    Both sides are averaged; the central footprint is left out. The period is
    that of the sine wave, from 140 to 240 bp, that fits best.
    """
    flank = len(mean) // 2
    both = (mean[flank:] + mean[flank::-1]) / 2
    x = np.arange(inner, flank + 1)
    y = both[inner:] - both[inner:].mean()
    best = (np.inf, float("nan"))
    for period in range(140, 241):
        angle = 2 * np.pi * x / period
        design = np.column_stack([np.sin(angle), np.cos(angle), np.ones_like(angle)])
        coef, *_ = np.linalg.lstsq(design, y, rcond=None)
        best = min(best, (float(((y - design @ coef) ** 2).sum()), float(period)))
    return float(y.std()), best[1]
