"""The main measurements of one sample after thinning it to the common depth."""
import json
import sys
from zlib import crc32

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np
    import pandas as pd

    from cfdnafrag import gc_bias as gb
    from cfdnafrag import profiles as pf
    from cfdnafrag.tables import fragments, read_regions

    par, inp = snakemake.params, snakemake.input
    sample = snakemake.wildcards.sample
    bins = pf.Bins(par.window["flank"], par.window["bin_size"])
    outer = bins.outer(par.window["outer"])
    cells = gb.Cells(*par.lengths)
    bias = pd.read_csv(inp.bias, sep="\t")
    weight_of_cell = bias["weight"].to_numpy()
    with open(inp.depth) as fh:
        target = json.load(fh)["fragments"]
    share = min(1.0, target / bias["observed"].sum())
    rng = np.random.default_rng([par.seed, crc32(sample.encode())])

    genes, sites = pd.read_csv(inp.genes, sep="\t"), pd.read_csv(inp.sites, sep="\t")
    fai = gb.read_fai(inp.fai)
    regions = read_regions(inp.mappable, par.contigs)
    raw = [np.zeros((len(t), len(bins.x)), np.float32) for t in (genes, sites)]
    corrected = [np.zeros_like(r) for r in raw]
    kept = 0
    for name in par.contigs:
        contig = gb.Contig.build(gb.read_contig(inp.fasta, fai[name]), regions[name])
        middles, weights = [], []
        for start, end in fragments(inp.frag, name, par.min_mapq):
            keep, cell = contig.locate(start, end, cells)
            middle = ((start[keep].astype(np.int64) + end[keep]) // 2).astype(np.int32)
            if share < 1:
                chosen = rng.random(len(middle)) < share
                middle, cell = middle[chosen], cell[chosen]
            middles.append(middle)
            weights.append(weight_of_cell[cell].astype(np.float32))
        del contig
        middles, weights = np.concatenate(middles), np.concatenate(weights)
        kept += len(middles)
        for i, table in enumerate((genes, sites)):
            here = np.flatnonzero(table["chrom"].to_numpy() == name)
            if len(here) == 0:
                continue
            pos = table["pos"].to_numpy()[here]
            minus = (table["strand"] == "-").to_numpy()[here]
            raw[i][here] = pf.site_rows(middles, None, pos, minus, bins, fai[name][0])
            corrected[i][here] = pf.site_rows(middles, weights, pos, minus, bins, fai[name][0])

    def usable(rows):
        """As at full depth: without the 1% of windows with most fragments."""
        total = rows.sum(axis=1)
        return total <= np.quantile(total, 0.99)

    def levels(rows, low, high):
        inside = bins.within(low, high)
        return rows[:, inside].mean(axis=1).astype(float), rows[:, outer].mean(axis=1).astype(float)

    centre, flank = levels(corrected[0], *par.gene_centre)
    group = genes["group"].to_numpy()
    weight = genes["gc_weight"].to_numpy() * usable(raw[0])
    result = {"sample_id": sample, "share": share, "fragments": kept,
              "gene_starts": float(pf.dip(centre, flank, weight * (group == "high"))
                                   - pf.dip(centre, flank, weight * (group == "silent")))}
    centre, flank = levels(corrected[1], -par.factor_centre, par.factor_centre)
    flank, ok = flank / sites["usable_flank"].to_numpy(), usable(raw[1])
    factor, kind = sites["factor"].to_numpy(), sites["set"].to_numpy()
    for name in par.factors:
        a, b = (pf.dip(centre, flank, (ok & (factor == name) & (kind == k)).astype(float))
                for k in ("sites", "background"))
        result[name] = float(a - b)
    with open(snakemake.output[0], "w") as fh:
        json.dump(result, fh, indent=1)
    print(result)
