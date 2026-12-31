"""Figures of the comparison between healthy and cancer samples."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from cfdnafrag.plots import plt, use_style

STEPS = {"raw": "Raw", "gc_corrected": "GC-corrected", "beyond_background": "Beyond equal GC",
         "equal_depth": "Equal depth", "adjusted": "Adjusted", "typical_samples": "Typical samples"}
HEALTHY, CANCER, BATCH = "#0072B2", "#D55E00", "0.45"


def title(measure: str) -> str:
    return "Gene starts, active minus silent" if measure == "gene_starts" else f"{measure} sites"


def survival_figure(table: pd.DataFrame, verdict: pd.DataFrame, measures: Sequence[str], path: str | Path) -> None:
    """One panel per measurement: the group difference after each step."""
    use_style()
    columns = 3
    lines = int(np.ceil(len(measures) / columns))
    fig, axes = plt.subplots(lines, columns, figsize=(11.5, 2.7 * lines + 1.4), sharex=True, sharey=True, squeeze=False,
                             layout="constrained")
    x = {s: i for i, s in enumerate(STEPS)}
    for ax, measure in zip(axes.flat, measures):
        limit = verdict.loc[measure, "random_95"]
        ax.axhspan(-limit, limit, color="0.9", lw=0, zorder=0)
        ax.axhline(0, color="0.5", lw=0.8, zorder=1)
        for comparison, colour, marker, dash, shift in (("gc_batch", BATCH, "s", (0, (4, 1.5)), 0.12), ("cancer", CANCER, "o", "-", -0.12)):
            t = table[(table["measure"] == measure) & (table["comparison"] == comparison) & table["step"].isin(STEPS)]
            if t.empty:
                continue
            at = t["step"].map(x).to_numpy() + shift
            ax.errorbar(at, t["effect"], yerr=[t["effect"] - t["ci_low"], t["ci_high"] - t["effect"]], color=colour,
                        marker=marker, ms=5, lw=1.2, ls=dash, capsize=0)
        end = "survives" if verdict.loc[measure, "survives"] else "does not survive"
        ax.set_title(f"{title(measure)}: {end}")
    for ax in axes.flat[len(measures):]:
        ax.set_visible(False)
    for ax in axes[-1]:
        ax.set_xticks(range(len(STEPS)), STEPS.values(), rotation=40, ha="right")
    for ax in axes[:, 0]:
        ax.set_ylabel("Difference (SD of\nhealthy samples)")
    handles = [plt.Line2D([], [], color=CANCER, marker="o", label="Breast cancer minus healthy"),
               plt.Line2D([], [], color=BATCH, marker="s", ls=(0, (4, 1.5)), label="GC batch minus other healthy"),
               plt.Rectangle((0, 0), 1, 1, color="0.9", label="95% of random healthy groups")]
    fig.legend(handles=handles, loc="outside lower center", ncols=3)
    fig.savefig(path)
    plt.close(fig)


def samples_figure(table: pd.DataFrame, values: pd.DataFrame, components: pd.DataFrame, traits: Sequence[str], path: str | Path) -> None:
    """Main patterns between samples and the traits they follow; unusual samples."""
    use_style()
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.6), layout="constrained", width_ratios=[1, 1.15, 1])

    def points(ax, x, y):
        for condition, colour, marker in (("healthy", HEALTHY, "o"), ("cancer", CANCER, "^")):
            t = (table["condition"] == condition).to_numpy()
            odd = table["unusual"].to_numpy()
            ax.plot(x[t & ~odd], y[t & ~odd], marker, ms=4, color=colour, alpha=0.5, mew=0)
            ax.plot(x[t & odd], y[t & odd], marker, ms=7, mfc="none", mec=colour, mew=1.6)

    points(axes[0], table["PC1"].to_numpy(), table["PC2"].to_numpy())
    share = 100 * components["variance"]
    axes[0].set_xlabel(f"Component 1 ({share[0]:.0f}% of variation)")
    axes[0].set_ylabel(f"Component 2 ({share[1]:.0f}% of variation)")
    axes[0].set_title("Main patterns between samples")

    grid = 100 * components[list(traits)].to_numpy(dtype=float)
    image = axes[1].imshow(grid.T, cmap="Blues", vmin=0, vmax=100, aspect="auto")
    for (i, j), g in np.ndenumerate(grid):
        text = "n.a." if np.isnan(g) else f"{g:.0f}"
        axes[1].text(i, j, text, ha="center", va="center", color="white" if g > 55 else "black", fontsize=9)
    axes[1].set_xticks(range(len(grid)), [f"{i + 1}" for i in range(len(grid))])
    axes[1].set_yticks(range(len(traits)), [t[0].upper() + t[1:] for t in traits])
    axes[1].set_xlabel("Component")
    axes[1].set_title("What the patterns follow")
    axes[1].spines[:].set_visible(False)
    axes[1].tick_params(length=0)
    fig.colorbar(image, ax=axes[1], label="Variation explained (%)", shrink=0.8)

    v = values.loc[table.index]
    points(axes[2], v["CTCF"].to_numpy(), v["gene_starts"].to_numpy())
    axes[2].locator_params(axis="x", nbins=5)
    axes[2].set_xlabel("Dip at CTCF sites beyond background")
    axes[2].set_ylabel("Dip at gene starts,\nactive minus silent")
    axes[2].set_title("Are nucleosome positions lost everywhere?")
    handles = [plt.Line2D([], [], ls="", marker="o", color=HEALTHY, label="Healthy"),
               plt.Line2D([], [], ls="", marker="^", color=CANCER, label="Breast cancer"),
               plt.Line2D([], [], ls="", marker="o", mfc="none", mec="0.3", mew=1.6, ms=7, label="Unusual sample")]
    fig.legend(handles=handles, loc="outside lower center", ncols=3)
    fig.savefig(path)
    plt.close(fig)
