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


def gc_bias(
    samples: Sequence[Mapping[str, object]], curves: Mapping[str, np.ndarray], path: str | Path
) -> None:
    """Bias curves (top), and how much bin coverage follows GC before and after
    correction (bottom), one column per library type."""
    use_style()
    kinds = [k for k in LIBRARIES if any(s["library_prep"] == k for s in samples)]
    fig, axes = plt.subplots(
        2, len(kinds), figsize=(3.7 * len(kinds) + 0.5, 5.8), sharey="row", squeeze=False,
        layout="constrained",
    )
    percent = np.arange(101)
    for col, kind in enumerate(kinds):
        members = [s for s in samples if s["library_prep"] == kind]
        few = len(members) <= 6
        top, bottom = axes[:, col]
        top.axhline(1, color="0.8", lw=0.8, zorder=0)
        for s in members:
            colour, dash = CONDITIONS[s["condition"]]
            style = {"color": colour, "ls": dash if few else "-", "lw": 1.3, "alpha": 1.0 if few else 0.25}
            top.plot(percent, curves[s["sample_id"]], **style)
            bottom.plot([0, 1], [100 * s["gc_explains_raw"], 100 * s["gc_explains_corrected"]],
                        marker="o", ms=4 if few else 2, **style)
        n = {c: sum(s["condition"] == c for s in members) for c in CONDITIONS}
        top.set_title(f"{LIBRARIES[kind]}\n{n['healthy']} healthy, {n['cancer']} cancer")
        top.set_xlim(20, 80)
        top.set_xlabel("GC content of fragment (%)")
        bottom.set_xlim(-0.3, 1.3)
        bottom.set_xticks([0, 1], ["Before", "After"])
        bottom.set_xlabel("GC correction")
    axes[0, 0].set_yscale("log", base=2)
    lo, hi = axes[0, 0].get_ylim()
    axes[0, 0].set_ylim(max(lo, 0.1), min(hi, 10))
    ticks = [t for t in (0.125, 0.25, 0.5, 1, 2, 4, 8) if max(lo, 0.1) <= t <= min(hi, 10)]
    axes[0, 0].set_yticks(ticks, [f"{t:g}" for t in ticks])
    axes[0, 0].set_ylabel("Observed / expected\nfragments")
    axes[1, 0].set_ylim(0, 103)
    axes[1, 0].set_ylabel("Coverage variation between\nbins explained by GC (%)")
    present = [c for c in CONDITIONS if any(s["condition"] == c for s in samples)]
    handles = [plt.Line2D([], [], color=CONDITIONS[c][0], ls=CONDITIONS[c][1], label=c.capitalize())
               for c in present]
    fig.legend(handles=handles, loc="outside lower center", ncols=len(handles))
    fig.savefig(path)
    plt.close(fig)


def nucleosomes(
    units: Sequence[Mapping[str, object]], data: Mapping[str, Mapping[str, np.ndarray]], path: str | Path
) -> None:
    """One row per sample or pool: spacing of calls, average profile at CTCF
    sites, and one example site, each with its control."""
    use_style()
    real, control, other = ("#0072B2", "-"), ("0.45", (0, (4, 1.5))), ("#D55E00", (0, (1, 1)))
    fig, axes = plt.subplots(
        len(units), 3, figsize=(10.5, 2.1 * len(units) + 1.1), squeeze=False, layout="constrained",
        sharex="col",
    )
    # The example is the site with the clearest waves in the first sample; the
    # same site is shown for all others.
    first = data[units[0]["unit"]]
    height = np.nan_to_num(first["example_real"].std(axis=1), nan=-1) if len(first["example_real"]) else None
    pick = int(np.argmax(height)) if height is not None else None
    for row, unit in zip(axes, units, strict=True):
        d = data[unit["unit"]]
        n = unit["samples"]
        label = str(unit["unit"]).replace("_", " ") + (f" ({n} samples)" if n > 1 else "")
        for key, (colour, dash) in (("spacing_real", real), ("spacing_shifted", control)):
            h = np.convolve(d[key], np.ones(5) / 5, mode="same")
            row[0].plot(np.arange(len(h))[50:400], 100 * h[50:400] / max(d[key].sum(), 1), color=colour, ls=dash, lw=1.4)
        row[0].axvline(185, color="0.85", lw=0.8, zorder=0)
        row[0].set_ylim(bottom=0)
        row[0].set_ylabel(f"{label}\n\nShare of distances (%)")
        flank = len(d["ctcf"]) // 2
        x = np.arange(-flank, flank + 1)
        for key, (colour, dash) in (("ctcf", real), ("ctcf_shifted", control), ("random", other)):
            row[1].plot(x, d[key], color=colour, ls=dash, lw=1.4)
        row[1].set_ylabel("Protection score\nper 1x depth")
        if pick is not None and pick < len(d["example_real"]):
            for key, (colour, dash) in (("example_real", real), ("example_shifted", control)):
                y = np.convolve(d[key][pick], np.ones(21) / 21, mode="same")
                row[2].plot(x[20:-20], y[20:-20], color=colour, ls=dash, lw=1.2)
    axes[0, 0].set_title("Distance between nucleosomes")
    axes[0, 1].set_title(f"Average of {units[0]['ctcf_sites']:,} CTCF sites")
    name = str(first["example_name"][pick]) if pick is not None else "none"
    axes[0, 2].set_title(f"One CTCF site, chosen as clearest\n({name})")
    axes[-1, 0].set_xlabel("Distance to next nucleosome (bp)")
    axes[-1, 1].set_xlabel("Distance from CTCF site (bp)")
    axes[-1, 2].set_xlabel("Distance from CTCF site (bp)")
    axes[-1, 0].set_xticks([50, 100, 185, 250, 300, 350, 400])
    handles = [plt.Line2D([], [], color=c, ls=ls, label=text) for (c, ls), text in (
        (real, "Real fragments"), (control, "Control: shifted fragments"), (other, "Control: random sites"))]
    fig.legend(handles=handles, loc="outside lower center", ncols=3)
    fig.savefig(path)
    plt.close(fig)


# Darker means higher expression; dashes repeat the order without colour.
EXPRESSION = {
    "high": ("#08306B", "-"), "medium": ("#2171B5", (0, (6, 1.5))),
    "low": ("#6BAED6", (0, (3, 1.5))), "silent": ("#D55E00", (0, (1, 1))),
}
STEPS = {
    "diff_raw_all": "Raw", "diff_corrected_all": "GC-\ncorrected",
    "diff_raw_matched": "GC-\nmatched", "diff_corrected_matched": "Both",
}


def gene_starts(
    samples: Sequence[Mapping[str, object]], profiles: Mapping[str, Mapping[str, np.ndarray]], path: str | Path
) -> None:
    """One row per kind of sample: profiles raw, GC-corrected and between genes
    of equal GC, then the active minus silent difference at each step."""
    use_style()
    kinds: dict[tuple, list] = {}
    for s in samples:
        if not s["excluded"]:
            kinds.setdefault((s["study"], s["library_prep"], s["condition"]), []).append(s)
    fig, axes = plt.subplots(
        len(kinds), 4, figsize=(13, 2.5 * len(kinds) + 1.2), squeeze=False, layout="constrained", sharex="col")
    columns = [("raw", ("silent", "low", "medium", "high"), ""),
               ("corrected", ("silent", "low", "medium", "high"), ""),
               ("corrected", ("silent", "high"), "_matched")]
    for row, ((study, library, condition), members) in zip(axes, kinds.items(), strict=True):
        n = len(members)
        who = str(members[0]["sample_id"]) if n == 1 else f"{n} samples"
        for ax in row[1:3]:
            ax.sharey(row[0])
        for ax, (key, groups, suffix) in zip(row, columns):
            for g in groups:
                curves = np.array([profiles[s["sample_id"]][f"{key}/{g}{suffix}"] for s in members])
                colour, dash = EXPRESSION[g]
                # Running mean over 5 bins (75 bp), for display only.
                smooth = np.convolve(np.median(curves, axis=0), np.ones(5) / 5, mode="valid")
                ax.plot(profiles[members[0]["sample_id"]]["x"][2:-2], smooth, color=colour, ls=dash, lw=1.4)
            ax.axhline(1, color="0.85", lw=0.8, zorder=0)
        row[0].set_ylabel(f"{study}, {condition}\n{library.replace('_', '-')} ({who})\n\nRelative coverage")
        ax = row[3]
        ax.axhline(0, color="0.6", lw=0.8, zorder=0)
        values = np.array([[s[k] for k in STEPS] for s in members], dtype=float)
        if n > 1:
            spread = np.linspace(-0.25, 0.25, n)
            for i in range(len(STEPS)):
                ax.plot(i + spread, np.sort(values[:, i]), "o", ms=2, color="#2171B5", alpha=0.4)
        ax.plot(range(len(STEPS)), np.median(values, axis=0), "D", ms=6, color="#08306B")
        if n == 1:
            ax.errorbar([3], [values[0, 3]], yerr=[[max(values[0, 3] - members[0]["ci_low"], 0)],
                        [max(members[0]["ci_high"] - values[0, 3], 0)]], color="#08306B", capsize=3)
        ax.set_xlim(-0.5, 3.5)
        ax.set_ylabel("Dip, active\nminus silent genes")
    for ax, title in zip(axes[0], ("Raw", "GC-corrected", "GC-corrected,\ngenes of equal GC", "Difference that remains")):
        ax.set_title(title)
    for ax in axes[-1, :3]:
        ax.set_xlabel("Distance from gene start (bp)")
        ax.set_xticks([-2000, -1000, 0, 1000, 2000])
    axes[-1, 3].set_xticks(range(len(STEPS)), STEPS.values())
    handles = [plt.Line2D([], [], color=c, ls=ls, label=f"{g.capitalize()} expression" if g != "silent" else "Silent")
               for g, (c, ls) in EXPRESSION.items()]
    fig.legend(handles=handles, loc="outside lower center", ncols=4)
    fig.savefig(path)
    plt.close(fig)
