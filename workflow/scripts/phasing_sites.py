"""CTCF sites seen in many datasets, and as many random sites far from CTCF."""
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np
    import pandas as pd

    from cfdnafrag.tables import read_regions

    par, flank = snakemake.params, snakemake.params.flank
    names = ["chrom", "start", "end", "name", "score", "strand"]
    every = pd.read_csv(snakemake.input.ctcf, sep="\t", header=None, names=names)
    every = every[every["chrom"].isin(par.contigs)]
    chosen = every[every["score"] >= par.min_datasets]
    mappable = read_regions(snakemake.input.mappable, par.contigs)
    excluded = read_regions(snakemake.input.excluded, par.contigs)
    sizes = dict(line.split()[:2] for line in open(snakemake.input.sizes))
    rng = np.random.default_rng(par.seed)

    kept = {"CTCF": [], "random": []}
    for name in par.contigs:
        n = int(sizes[name])
        usable = np.zeros(n + 1, dtype=np.int32)
        for a, b in mappable[name]:
            usable[a + 1 : b + 1] = 1
        for a, b in excluded[name]:
            usable[a + 1 : b + 1] = 0
        running = np.cumsum(usable)

        def good(p):
            """Whole window on the contig and at least 80% usable."""
            p = p[(p >= flank) & (p + flank + 1 <= n)]
            return p[running[p + flank + 1] - running[p - flank] >= 0.8 * (2 * flank + 1)]

        here = chosen[chosen["chrom"] == name]
        sites = here[here["start"].isin(good(here["start"].to_numpy()))]
        kept["CTCF"].append(sites)

        near = np.sort(every.loc[every["chrom"] == name, "start"].to_numpy())
        p = np.unique(good(rng.integers(0, n, 20 * len(sites) + 1000)))
        if len(near):
            i = np.searchsorted(near, p)
            gap = np.minimum(np.abs(p - near[np.minimum(i, len(near) - 1)]), np.abs(p - near[np.maximum(i - 1, 0)]))
            p = p[gap > 2 * flank]
        p = np.sort(rng.choice(p, min(len(sites), len(p)), replace=False))
        kept["random"].append(pd.DataFrame({
            "chrom": name, "start": p, "end": p + 1, "name": "random", "score": 0,
            "strand": rng.choice(["+", "-"], len(p))}))
    table = pd.concat(kept["CTCF"] + kept["random"])
    table.to_csv(snakemake.output[0], sep="\t", header=False, index=False)
    print(table["name"].value_counts())
