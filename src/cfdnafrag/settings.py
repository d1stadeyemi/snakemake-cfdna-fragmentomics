"""Checks on settings that a JSON schema cannot express."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from typing import Any


class SettingsError(ValueError):
    """A setting is well formed but makes no sense."""


def check_features(features: Mapping[str, Any]) -> None:
    """Raise SettingsError if a length range is reversed or falls outside
    the analysed range, or if the short and long classes overlap."""
    lo, hi = features["fragment_length"]["analysed"]
    ranges = {
        "fragment_length.analysed": (lo, hi),
        "fragment_length.mononucleosome": features["fragment_length"]["mononucleosome"],
        "fragment_length.very_short": features["fragment_length"]["very_short"],
        "gc_correction.lengths": features["gc_correction"]["lengths"],
        "short_long_ratio.short": features["short_long_ratio"]["short"],
        "short_long_ratio.long": features["short_long_ratio"]["long"],
        "wps.long.fragment": features["wps"]["long"]["fragment"],
        "wps.short.fragment": features["wps"]["short"]["fragment"],
    }
    for name, (start, end) in ranges.items():
        if start >= end:
            raise SettingsError(f"{name}: [{start}, {end}] must run from low to high")
        if start < lo or end > hi:
            raise SettingsError(
                f"{name}: [{start}, {end}] lies outside fragment_length.analysed [{lo}, {hi}]"
            )
    if features["short_long_ratio"]["short"][1] >= features["short_long_ratio"]["long"][0]:
        raise SettingsError("short_long_ratio: the short and long ranges overlap")
    window, genes = features["profiles"], features["gene_starts"]
    if window["bin_size"] % 2 == 0:
        raise SettingsError("profiles.bin_size must be odd, so that a bin can be centred on a site")
    if window["outer"] >= window["flank"]:
        raise SettingsError("profiles.outer must be smaller than profiles.flank")
    if genes["centre"][0] >= genes["centre"][1] or max(map(abs, genes["centre"])) >= window["outer"]:
        raise SettingsError("gene_starts.centre must run from low to high and stay within profiles.outer")
    sites = features["factor_sites"]
    grouped = [f for group in ("blood", "most_tissues", "breast") for f in sites[group]]
    if sorted(grouped) != sorted(features["transcription_factors"]):
        raise SettingsError("factor_sites: every transcription factor must be in exactly one group")
    longest = features["gc_correction"]["lengths"][1]
    if sites["clear_centre"] < sites["centre"] + window["bin_size"] // 2 + longest // 2:
        raise SettingsError("factor_sites.clear_centre must cover the fragments counted at the centre")
    if sites["gc_centre"] >= window["outer"]:
        raise SettingsError("factor_sites.gc_centre must stay within profiles.outer")
    if features["group_comparison"]["bin_size"] % features["count_bin_size"]:
        raise SettingsError("group_comparison.bin_size must be a multiple of count_bin_size")
    if features["short_long_ratio"]["bin_size"] % features["count_bin_size"]:
        raise SettingsError("short_long_ratio.bin_size must be a multiple of count_bin_size")


def check_qc_limits(limits: Mapping[str, Any]) -> None:
    """Raise SettingsError unless each warn range lies within its fail range."""
    for group, metrics in limits.items():
        for metric, m in metrics.items():
            (wlo, whi), (flo, fhi) = m["warn"], m["fail"]
            if not flo <= wlo < whi <= fhi:
                raise SettingsError(f"qc {group}.{metric}: warn {m['warn']} must lie within fail {m['fail']}")


def select_samples(sample_ids: Iterable[str], subset: Iterable[str]) -> list[str]:
    """Sample IDs to analyse, in sheet order. An empty subset means all."""
    ids, wanted = list(sample_ids), set(subset)
    duplicated = sorted({s for s in ids if ids.count(s) > 1})
    if duplicated:
        raise SettingsError(f"duplicate sample_id in the sample sheet: {duplicated}")
    unknown = sorted(wanted - set(ids))
    if unknown:
        raise SettingsError(f"sample_subset names samples not in the sheet: {unknown}")
    return [s for s in ids if not wanted or s in wanted]
