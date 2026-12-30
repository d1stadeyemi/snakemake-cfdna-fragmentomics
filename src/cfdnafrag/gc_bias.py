"""GC bias of cell-free DNA fragments, per fragment length.

Follows the approach of Griffin (Doebley et al. 2022), written here for
fragment files: compare how often each combination of length and GC content is
observed with how often it could occur in the mappable genome, then weight
every fragment by the inverse of that ratio.

A "cell" is one combination of fragment length and number of G or C bases.
Cells are numbered consecutively, so that a table is a flat array.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np


class Cells:
    """Numbering of (length, GC count) cells for lengths low to high, inclusive."""

    def __init__(self, low: int, high: int) -> None:
        self.low, self.high = low, high
        sizes = np.arange(low, high + 1) + 1  # GC count runs from 0 to the length
        self.offsets = np.concatenate([[0], np.cumsum(sizes)])
        self.n = int(self.offsets[-1])
        self.length = np.repeat(np.arange(low, high + 1), sizes)
        self.gc_count = np.arange(self.n) - self.offsets[self.length - low]
        self.gc = self.gc_count / self.length

    def index(self, length: np.ndarray, gc_count: np.ndarray) -> np.ndarray:
        return self.offsets[length - self.low] + gc_count

    def of_length(self, length: int) -> slice:
        i = length - self.low
        return slice(self.offsets[i], self.offsets[i + 1])


def read_fai(path: str | Path) -> dict[str, tuple[int, int, int, int]]:
    """contig -> (length, byte offset, bases per line, bytes per line)."""
    with open(path) as fh:
        rows = (line.split("\t") for line in fh)
        return {r[0]: (int(r[1]), int(r[2]), int(r[3]), int(r[4])) for r in rows}


def read_contig(fasta: str | Path, entry: tuple[int, int, int, int]) -> np.ndarray:
    """Upper-case bases of one contig as ASCII codes."""
    length, offset, bases, width = entry
    size = length + (length - 1) // bases * (width - bases)
    raw = np.fromfile(fasta, dtype=np.uint8, count=size, offset=offset)
    sequence = raw[raw > 32]  # drops line breaks
    if len(sequence) != length:
        raise ValueError(f"{fasta}: expected {length} bases, read {len(sequence)}")
    return sequence & 0xDF


@dataclass
class Contig:
    """GC content and mappable stretches of one contig, for fast lookup."""

    gc_before: np.ndarray  # G+C bases before each position (length + 1 values)
    stretch_end: np.ndarray  # end of the mappable stretch at each position, or 0

    @classmethod
    def build(cls, sequence: np.ndarray, regions: np.ndarray) -> Contig:
        """regions: array of (start, end) rows, 0-based and half-open."""
        n = len(sequence)
        gc_before = np.zeros(n + 1, dtype=np.int32)
        np.cumsum((sequence == ord("G")) | (sequence == ord("C")), out=gc_before[1:], dtype=np.int32)
        usable = np.zeros(n + 2, dtype=bool)  # padded, so every stretch has two edges
        for start, end in regions:
            usable[start + 1 : min(end, n) + 1] = True
        usable[1:-1] &= sequence != ord("N")
        edges = np.flatnonzero(usable[1:] != usable[:-1])
        starts, ends = edges[::2], edges[1::2]
        stretch_end = np.zeros(n, dtype=np.int32)
        stretch_end[usable[1:-1]] = np.repeat(ends, ends - starts)
        return cls(gc_before, stretch_end)

    def expected(self, cells: Cells, step: int) -> np.ndarray:
        """Count, per cell, the fragments that fit in a mappable stretch,
        looking at every step-th start position."""
        starts = np.arange(0, len(self.stretch_end), step)
        starts = starts[self.stretch_end[starts] > 0]
        room = self.stretch_end[starts] - starts
        before = self.gc_before[starts]
        counts = np.zeros(cells.n, dtype=np.int64)
        for length in range(cells.low, cells.high + 1):
            fits = room >= length
            starts, room, before = starts[fits], room[fits], before[fits]
            gc = self.gc_before[starts + length] - before
            counts[cells.of_length(length)] = np.bincount(gc, minlength=length + 1)
        return counts

    def locate(self, start: np.ndarray, end: np.ndarray, cells: Cells) -> tuple[np.ndarray, np.ndarray]:
        """Which fragments lie within one mappable stretch and have a length in
        range, and the cell of each of those."""
        length = end - start
        keep = (length >= cells.low) & (length <= cells.high)
        keep[keep] = self.stretch_end[start[keep]] >= end[keep]
        s, e = start[keep], end[keep]
        return keep, cells.index(e - s, self.gc_before[e] - self.gc_before[s])

    def bins(self, size: int) -> tuple[np.ndarray, np.ndarray]:
        """Mappable bases and G+C bases among them, per bin."""
        usable = self.stretch_end > 0
        is_gc = np.diff(self.gc_before).astype(bool)
        edges = np.arange(0, len(usable), size)
        return (np.add.reduceat(usable, edges, dtype=np.int64),
                np.add.reduceat(usable & is_gc, edges, dtype=np.int64))


def _window_sums(values: np.ndarray, cells: Cells, half_length: int, half_gc: float) -> np.ndarray:
    """Sum over cells within half_length bp and half_gc GC fraction of each cell."""
    lengths = range(cells.low, cells.high + 1)
    running = {n: np.concatenate([[0.0], np.cumsum(values[cells.of_length(n)])]) for n in lengths}
    out = np.zeros(cells.n)
    tiny = 1e-9  # keeps exact borders inside the window despite rounding
    for n in lengths:
        gc = np.arange(n + 1) / n
        for m in range(max(cells.low, n - half_length), min(cells.high, n + half_length) + 1):
            first = np.ceil((gc - half_gc) * m - tiny).astype(int).clip(0, m + 1)
            last = np.floor((gc + half_gc) * m + tiny).astype(int).clip(-1, m)
            out[cells.of_length(n)] += np.where(
                last >= first, running[m][last + 1] - running[m][np.minimum(first, m + 1)], 0)
    return out


def scale_expected(observed: np.ndarray, possible: np.ndarray, cells: Cells) -> np.ndarray:
    """Counts expected without GC bias, given the sample's own length distribution."""
    expected = np.zeros(cells.n)
    for n in range(cells.low, cells.high + 1):
        c = cells.of_length(n)
        if possible[c].sum() > 0:
            expected[c] = possible[c] * (observed[c].sum() / possible[c].sum())
    return expected


def estimate_bias(
    observed: np.ndarray, expected: np.ndarray, cells: Cells,
    half_length: int, half_gc: float, prior: float,
) -> np.ndarray:
    """Smoothed observed/expected ratio per cell (1 = no bias).

    prior is added to both counts, which pulls cells with few expected
    fragments towards 1 instead of giving them extreme values.
    """
    o = _window_sums(observed, cells, half_length, half_gc)
    e = _window_sums(expected, cells, half_length, half_gc)
    return (o + prior) / (e + prior)


def weights(bias: np.ndarray, max_weight: float) -> np.ndarray:
    return np.minimum(1 / bias, max_weight)


def curve(observed: np.ndarray, expected: np.ndarray, cells: Cells, min_expected: float = 500) -> np.ndarray:
    """Observed/expected ratio for each whole GC percentage 0 to 100, over all
    lengths; NaN where too few fragments are expected."""
    percent = np.rint(100 * cells.gc).astype(int)
    o = np.bincount(percent, observed, minlength=101)
    e = np.bincount(percent, expected, minlength=101)
    ratio = np.full(101, np.nan)
    enough = e >= min_expected
    ratio[enough] = o[enough] / e[enough]
    return ratio


def bias_strength(bias: np.ndarray, expected: np.ndarray) -> float:
    """Typical size of the bias as a fold change (1 = none): the average
    distance from 1 on the log scale, weighted by expected fragments."""
    return float(np.exp(np.average(np.abs(np.log(bias)), weights=expected)))


def explained_by_gc(coverage: np.ndarray, gc: np.ndarray) -> float:
    """Share of the variation in coverage between bins that a quadratic curve
    in GC content explains (R squared)."""
    x = gc - gc.mean()
    design = np.column_stack([np.ones_like(x), x, x**2])
    coef, *_ = np.linalg.lstsq(design, coverage, rcond=None)
    residual = coverage - design @ coef
    total = ((coverage - coverage.mean()) ** 2).sum()
    return float(1 - (residual**2).sum() / total) if total > 0 else float("nan")
