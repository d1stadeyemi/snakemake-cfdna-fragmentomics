"""Shared figure style and the figures of the pipeline."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from cfdnafrag.qc import PERIOD_LENGTHS, periodic_signal

# Blue and orange stay distinct for colour-blind readers; dashes repeat the
# distinction without colour.
CONDITIONS = {"healthy": ("#0072B2", "-"), "cancer": ("#D55E00", (0, (4, 1.5)))}
LIBRARIES = {
    "double_stranded": "Double-stranded libraries",
    "single_stranded": "Single-stranded libraries",
    "unknown": "Library type unknown",
}


def use_style() -> None:
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 10, "legend.fontsize": 9,
        "xtick.labelsize": 9, "ytick.labelsize": 9, "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "savefig.dpi": 300, "savefig.bbox": "tight",
    })


def fragment_lengths(
    samples: Sequence[Mapping[str, str]],
    curves: Mapping[str, tuple[np.ndarray, np.ndarray]],
    path: str | Path,
) -> None:
    """Length distributions (top) and the 10 bp pattern (bottom), one column
    per library type, because the two types are not comparable."""
    use_style()
    kinds = [k for k in LIBRARIES if any(s["library_prep"] == k for s in samples)]
    fig, axes = plt.subplots(
        2, len(kinds), figsize=(3.7 * len(kinds) + 0.5, 5.6), sharey="row", squeeze=False,
        layout="constrained",
    )
    peak = 0.0
    for col, kind in enumerate(kinds):
        members = [s for s in samples if s["library_prep"] == kind]
        alpha = 1.0 if len(members) <= 6 else 0.25
        top, bottom = axes[:, col]
        for s in members:
            lengths, counts = curves[s["sample_id"]]
            colour, dash = CONDITIONS[s["condition"]]
            style = {"color": colour, "ls": dash if alpha == 1 else "-", "lw": 1.3, "alpha": alpha}
            percent = 100 * counts / counts.sum()
            peak = max(peak, percent.max())
            top.plot(lengths, percent, **style)
            x, y = periodic_signal(lengths, counts)
            if len(x):
                bottom.plot(x, 100 * y, **style)
        n = {c: sum(s["condition"] == c for s in members) for c in CONDITIONS}
        top.set_title(f"{LIBRARIES[kind]}\n{n['healthy']} healthy, {n['cancer']} cancer")
        top.set_xlim(30, 400)
        top.set_xticks([50, 100, 167, 250, 334, 400])
        top.axvline(167, color="0.8", lw=0.8, zorder=0)
        top.set_xlabel("Fragment length (bp)")
        bottom.axhline(0, color="0.8", lw=0.8, zorder=0)
        bottom.set_xlim(PERIOD_LENGTHS[0] - 1, PERIOD_LENGTHS[1] + 1)
        bottom.set_xticks(range(PERIOD_LENGTHS[0], PERIOD_LENGTHS[1] + 1, 10))
        bottom.set_xlabel("Fragment length (bp)")
    axes[0, 0].set_ylim(0, 1.08 * peak)
    axes[0, 0].set_ylabel("Share of fragments (%)")
    axes[1, 0].set_ylabel("Difference from\nlocal average (%)")
    present = [c for c in CONDITIONS if any(s["condition"] == c for s in samples)]
    handles = [plt.Line2D([], [], color=CONDITIONS[c][0], ls=CONDITIONS[c][1], label=c.capitalize())
               for c in present]
    fig.legend(handles=handles, loc="outside lower center", ncols=len(handles))
    fig.savefig(path)
    plt.close(fig)
