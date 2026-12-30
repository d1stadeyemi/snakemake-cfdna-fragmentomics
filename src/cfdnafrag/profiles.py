"""Average fragment coverage around groups of sites, and tests on the dip.

Coverage is the number of fragment midpoints. A site's profile is a row of
bins centred on the site; rows of sites on the minus strand are reversed.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np


class Bins:
    """Bins of `size` bp (odd) from -flank to +flank; one is centred on the site."""

    def __init__(self, flank: int, size: int) -> None:
        if size % 2 == 0:
            raise ValueError("bin size must be odd, so that a bin can be centred on the site")
        self.size = size
        self.side = flank // size
        self.x = np.arange(-self.side, self.side + 1) * size  # bin centres
        self.reach = self.side * size + size // 2  # last base covered

    def within(self, low: int, high: int) -> np.ndarray:
        """Bins whose centre lies from low to high."""
        return (self.x >= low) & (self.x <= high)

    def outer(self, low: int) -> np.ndarray:
        """Bins at least `low` bp away on either side."""
        return np.abs(self.x) >= low


def site_rows(midpoints: np.ndarray, weights: np.ndarray | None, sites: np.ndarray,
              minus: np.ndarray, bins: Bins, contig_length: int) -> np.ndarray:
    """Fragments per site (row) and bin (column) on one contig. All sites must
    be at least bins.reach away from both ends."""
    running = np.zeros(contig_length + 1)
    running[1:] = np.bincount(midpoints, weights, minlength=contig_length)
    np.cumsum(running, out=running)
    edges = (np.arange(len(bins.x) + 1) - bins.side) * bins.size - bins.size // 2
    rows = np.diff(running[sites[:, None] + edges[None, :]], axis=1)
    rows[minus] = rows[minus, ::-1]
    return rows.astype(np.float32)


def usable_sites(sites: np.ndarray, regions: np.ndarray, contig_length: int, reach: int,
                 minimum: float) -> np.ndarray:
    """Whether the window of each site lies on the contig and is mappable enough."""
    covered = np.zeros(contig_length + 1, dtype=np.int32)
    for a, b in regions:
        covered[a + 1 : b + 1] = 1
    running = np.cumsum(covered)
    good = (sites >= reach) & (sites + reach + 1 <= contig_length)
    good[good] = (running[sites[good] + reach + 1] - running[sites[good] - reach]
                  >= minimum * (2 * reach + 1))
    return good


def balance(gc: np.ndarray, active: np.ndarray, width: float = 0.02, minimum: int = 3
            ) -> tuple[np.ndarray, np.ndarray]:
    """GC strata and weights that give silent sites the GC distribution of
    active ones.

    Active sites weigh 1. Silent sites weigh (active / silent) in their stratum.
    Strata with fewer than `minimum` sites of either kind are left out
    (weight 0), because there is nothing to compare them with.
    """
    stratum = np.floor(gc / width + 1e-9).astype(int)
    n = stratum.max() + 1
    a = np.bincount(stratum[active], minlength=n)
    s = np.bincount(stratum[~active], minlength=n)
    keep = (a >= minimum) & (s >= minimum)
    ratio = np.divide(a, s, out=np.zeros(n), where=s > 0)
    weight = np.where(active, 1.0, ratio[stratum]) * keep[stratum]
    return stratum, weight


def effective_number(weight: np.ndarray) -> float:
    """Number of equally weighted sites that would be as informative."""
    total = weight.sum()
    return float(total**2 / (weight**2).sum()) if total > 0 else 0.0


def dip(centre: np.ndarray, flank: np.ndarray, weight: np.ndarray) -> np.ndarray:
    """1 - (coverage in the centre / coverage in the flanks); 0 means no dip.

    centre and flank are mean counts per bin for each site. weight has one row
    per version of the group (or is a single row), so many versions can be
    computed at once.
    """
    return 1 - (weight @ centre) / (weight @ flank)


def bootstrap_dips(centre: np.ndarray, flank: np.ndarray, weight: np.ndarray,
                   rounds: int, rng: np.random.Generator) -> np.ndarray:
    """Dip of one group in resampled sets of its sites."""
    member = np.flatnonzero(weight > 0)
    draws = rng.multinomial(len(member), np.full(len(member), 1 / len(member)), size=rounds)
    return dip(centre[member], flank[member], draws * weight[member])


def shuffled_differences(centre: np.ndarray, flank: np.ndarray, active: np.ndarray,
                         stratum: np.ndarray, weight: np.ndarray, rounds: int,
                         rng: np.random.Generator) -> np.ndarray:
    """dip(active) - dip(silent) after shuffling the labels within each stratum.

    Use one stratum for a plain shuffle. Silent weights belong to the stratum,
    so they are handed to whichever sites are called silent.
    """
    use = weight > 0
    centre, flank, active, stratum, weight = (v[use] for v in (centre, flank, active, stratum, weight))
    groups = [np.flatnonzero(stratum == s) for s in np.unique(stratum)]
    out = np.zeros(rounds)
    for r in range(rounds):
        label = np.empty_like(active)
        for g in groups:
            label[g] = rng.permutation(active[g])
        w = np.zeros(len(active))
        for g in groups:
            silent = weight[g][~active[g]]
            w[g] = np.where(label[g], 1.0, silent[0] if len(silent) else 0.0)
        out[r] = dip(centre, flank, w * label) - dip(centre, flank, w * ~label)
    return out


def p_value(observed: float, null: np.ndarray) -> float:
    """Two-sided permutation p-value, never exactly zero."""
    return float((1 + (np.abs(null) >= abs(observed)).sum()) / (1 + len(null)))


def group_profile(rows: np.ndarray, weight: np.ndarray, outer: np.ndarray) -> np.ndarray:
    """Weighted mean profile, relative to its outer bins."""
    mean = weight @ rows
    return mean / mean[outer].mean()


def expression_groups(tpm: np.ndarray, silent: float, names: Sequence[str]) -> np.ndarray:
    """"silent" below the limit; the rest split into equal parts by rank."""
    group = np.full(len(tpm), "silent", dtype=object)
    on = np.flatnonzero(tpm >= silent)
    order = on[np.argsort(tpm[on], kind="stable")]
    for name, part in zip(names, np.array_split(order, len(names))):
        group[part] = name
    return group
