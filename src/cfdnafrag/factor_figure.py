"""Figure of coverage at transcription factor sites."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

from cfdnafrag.plots import plt, use_style

SITES, BACKGROUND = ("#0072B2", "-"), ("0.4", (0, (4, 1.5)))


def factor_sites(
    records: Sequence[Mapping[str, object]], profiles: Mapping[str, Mapping[str, np.ndarray]],
    groups: Mapping[str, Sequence[str]], path: str | Path,
) -> None:
    """One row per factor: profiles raw and GC-corrected in one group of healthy
    samples, then the dip beyond background in every kind of sample."""
    use_style()
    kinds: dict[tuple, list[str]] = {}
    for r in records:
        if not r["excluded"]:
            members = kinds.setdefault((r["study"], r["library_prep"], r["condition"]), [])
            if r["sample_id"] not in members:
                members.append(r["sample_id"])
    healthy = {k: v for k, v in kinds.items() if k[2] == "healthy"} or kinds
    shown = max(healthy, key=lambda k: len(healthy[k]))
    label = {k: f"{k[0]}, {k[2]}\n{k[1].replace('_', '-')} ({v[0] if len(v) == 1 else f'{len(v)} samples'})"
             for k, v in kinds.items()}
    value = {(r["sample_id"], r["factor"]): r for r in records}
    factors = [(g, f) for g, members in groups.items() for f in members]
    width = 0.32 * len(kinds) + 0.7
    fig, axes = plt.subplots(len(factors), 3, figsize=(12, max(1.9, width) * len(factors) + 1.1), squeeze=False,
                             layout="constrained", sharex="col", width_ratios=[1, 1, 1.1])
    for row, (group, factor) in zip(axes, factors, strict=True):
        row[1].sharey(row[0])
        for ax, key in zip(row, ("raw", "corrected")):
            for kind, (colour, dash) in (("background", BACKGROUND), ("sites", SITES)):
                curves = np.array([profiles[s][f"{key}/{factor}/{kind}"] for s in kinds[shown]])
                # Running mean over 3 bins, for display only.
                smooth = np.convolve(np.median(curves, axis=0), np.ones(3) / 3, mode="valid")
                ax.plot(profiles[kinds[shown][0]]["x"][1:-1], smooth, color=colour, ls=dash, lw=1.4)
            ax.axhline(1, color="0.85", lw=0.8, zorder=0)
        row[0].set_ylabel(f"{factor}\n({group.replace('_', ' ')})\n\nRelative coverage")
        ax = row[2]
        ax.axvline(0, color="0.6", lw=0.8, zorder=0)
        for y, members in enumerate(kinds.values()):
            rs = [value[s, factor] for s in members]
            v = np.array([r["difference"] for r in rs], dtype=float)
            if len(rs) == 1:
                ax.plot([rs[0]["difference_ci_low"], rs[0]["difference_ci_high"]], [y, y], color=SITES[0], lw=1.4)
            else:
                ax.plot(np.sort(v), y + np.linspace(-0.28, 0.28, len(v)), "o", ms=1.8, color="#56B4E9", alpha=0.5)
            ax.plot(np.median([r["raw_sites"] for r in rs]), y, "D", ms=5.5, mfc="white", mec="0.35")
            ax.plot(np.median(v), y, "D", ms=5.5, color="#08306B")
        ax.set_yticks(range(len(kinds)), label.values(), fontsize=8)
        ax.set_ylim(len(kinds) - 0.5, -0.5)
    axes[0, 0].set_title(f"Raw coverage\n{label[shown]}")
    axes[0, 1].set_title("GC-corrected coverage\n(same samples)")
    axes[0, 2].set_title("Dip at the site, all kinds of samples")
    for ax in axes[-1, :2]:
        ax.set_xlabel("Distance from binding site (bp)")
        ax.set_xticks([-2000, -1000, 0, 1000, 2000])
    axes[-1, 2].set_xlabel("Dip (0 = none)")
    line = lambda style, text: plt.Line2D([], [], color=style[0], ls=style[1], label=text)  # noqa: E731
    point = lambda text, **k: plt.Line2D([], [], ls="", marker="D", ms=5.5, label=text, **k)  # noqa: E731
    fig.legend(handles=[line(SITES, "Binding sites"), line(BACKGROUND, "Background of equal GC"),
                        point("Raw dip", mfc="white", mec="0.35"),
                        point("GC-corrected dip beyond background", color="#08306B")],
               loc="outside lower center", ncols=4)
    fig.savefig(path)
    plt.close(fig)
