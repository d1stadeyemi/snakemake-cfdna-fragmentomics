"""Binding sites of transcription factors, matched background sites, and the
comparison of the coverage dip between the two."""

from __future__ import annotations

from math import erfc, sqrt

import numpy as np


def distance(points: np.ndarray, others: np.ndarray) -> np.ndarray:
    """Distance from each point to the nearest of the others, on one contig."""
    if len(others) == 0:
        return np.full(len(points), np.iinfo(np.int64).max)
    others = np.sort(others)
    i = np.searchsorted(others, points)
    left, right = others[np.maximum(i - 1, 0)], others[np.minimum(i, len(others) - 1)]
    return np.minimum(np.abs(points - left), np.abs(points - right)).astype(np.int64)


def possible_midpoints(stretch_end: np.ndarray, length: int) -> np.ndarray:
    """Whether a fragment of this length with its midpoint at each position
    lies within one mappable stretch. stretch_end as in gc_bias.Contig."""
    n, half = len(stretch_end), length // 2
    out = np.zeros(n, dtype=bool)
    fits = stretch_end[: n - length + 1] >= np.arange(length, n + 1)
    out[half : half + len(fits)] = fits
    return out


def gc_cell(centre: np.ndarray, flank: np.ndarray, width: float) -> np.ndarray:
    """Number of the (GC at the centre, GC in the flanks) cell of each site."""
    per_axis = int(np.ceil(1 / width)) + 1
    a, b = (np.floor(v / width + 1e-9).astype(np.int64) for v in (centre, flank))
    return a * per_axis + b


def best_supported(support: np.ndarray, limit: int, rng: np.random.Generator) -> np.ndarray:
    """Indices of at most `limit` sites found in most datasets; ties at random."""
    order = np.lexsort((rng.random(len(support)), -support))
    return np.sort(order[:limit])


def match_background(
    site_cell: np.ndarray, candidate_cell: np.ndarray, per_site: int, sets: int, rng: np.random.Generator
) -> tuple[np.ndarray, list[np.ndarray]]:
    """Draw `sets` separate background sets with the same cells as the sites.

    Every set holds exactly per_site candidates per kept site in every cell. In
    cells with too few candidates, a random part of the sites is left out.
    Returns the kept sites and the candidates of each set, as indices.
    """
    by_cell = np.argsort(candidate_cell, kind="stable")
    ordered = candidate_cell[by_cell]
    kept, drawn = [], [[] for _ in range(sets)]
    for cell in np.unique(site_cell):
        members = np.flatnonzero(site_cell == cell)
        a, b = np.searchsorted(ordered, [cell, cell + 1])
        n = min(len(members), (b - a) // (per_site * sets))
        if n == 0:
            continue
        kept.append(rng.choice(members, n, replace=False))
        picks = by_cell[a:b][rng.permutation(b - a)[: n * per_site * sets]]
        for i, part in enumerate(np.split(picks, sets)):
            drawn[i].append(part)
    empty = np.zeros(0, dtype=np.int64)
    join = lambda parts: np.sort(np.concatenate(parts)) if parts else empty  # noqa: E731
    return join(kept), [join(d) for d in drawn]


class Blocks:
    """Bootstrap over stretches of the genome.

    Sites in the same stretch share fragments and copy number, so whole
    stretches are drawn, with their sites and background sites together.
    """

    def __init__(self, block: np.ndarray, rounds: int, rng: np.random.Generator) -> None:
        """block: number of the stretch of every site."""
        names, self.of_site = np.unique(block, return_inverse=True)
        self.n = len(names)
        self.draws = rng.multinomial(self.n, np.full(self.n, 1 / self.n), size=rounds).astype(float)

    def dips(self, centre: np.ndarray, flank: np.ndarray, use: np.ndarray) -> tuple[float, np.ndarray]:
        """Dip of one set of sites, and the same in every bootstrap round."""
        c, f = (np.bincount(self.of_site[use], v[use], minlength=self.n) for v in (centre, flank))
        if f.sum() == 0:
            raise ValueError("no fragments at these sites")
        below = self.draws @ f
        ratio = np.divide(self.draws @ c, below, out=np.full(len(below), np.nan), where=below > 0)
        return float(1 - c.sum() / f.sum()), 1 - ratio


def compare(a: tuple[float, np.ndarray], b: tuple[float, np.ndarray]) -> dict[str, float]:
    """Difference between two dips with its bootstrap interval, and a two-sided
    p-value from the bootstrap standard error."""
    difference, rounds = a[0] - b[0], a[1] - b[1]
    error = float(np.nanstd(rounds, ddof=1))
    low, high = np.nanquantile(rounds, [0.025, 0.975])
    p = erfc(abs(difference) / error / sqrt(2)) if error > 0 else 1.0
    return {"difference": difference, "ci_low": float(low), "ci_high": float(high), "p": p}


def fdr(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    order = np.argsort(p)
    scaled = p[order] * len(p) / np.arange(1, len(p) + 1)
    out = np.empty(len(p))
    out[order] = np.minimum.accumulate(scaled[::-1])[::-1].clip(max=1)
    return out
