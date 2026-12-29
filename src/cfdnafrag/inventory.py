"""Summaries of what was downloaded, and flags for samples with problems."""

from __future__ import annotations

from collections.abc import Mapping


def relative_difference(value: int, reference: int) -> float:
    return abs(value - reference) / reference


def sample_flags(
    sample: Mapping[str, str],
    observed_total: int | None,
    max_build_difference: float,
    max_count_difference: float,
) -> list[str]:
    """Problems that keep a sample out of group comparisons.

    observed_total is the number of fragments in the whole source file, or None
    if only some chromosomes were fetched.
    """
    flags = []
    hg38, hg19 = int(sample["expected_fragments"]), sample["expected_fragments_hg19"]
    if hg19 == "NA":
        flags.append("build_not_checked")
    elif relative_difference(hg38, int(hg19)) > max_build_difference:
        flags.append("builds_disagree")
    if observed_total is not None:
        if relative_difference(observed_total, hg38) > max_count_difference:
            flags.append("count_differs_from_source")
    if sample["library_prep"] == "unknown":
        flags.append("library_unknown")
    return flags
