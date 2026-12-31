"""Coverage at factor sites and at their background sites for one sample."""
import sys
from zlib import crc32

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np
    import pandas as pd

    from cfdnafrag import factors as fs
    from cfdnafrag import gc_bias as gb
    from cfdnafrag import profiles as pf
    from cfdnafrag.tables import fragments, read_regions

    par, cfg, inp = snakemake.params, snakemake.params.settings, snakemake.input
    sample = snakemake.wildcards.sample
    bins = pf.Bins(par.window["flank"], par.window["bin_size"])
    outer, centre = bins.outer(par.window["outer"]), bins.within(-cfg["centre"], cfg["centre"])
    cells = gb.Cells(*par.lengths)
    weight_of_cell = pd.read_csv(inp.bias, sep="\t")["weight"].to_numpy()
    if len(weight_of_cell) != cells.n:
        raise ValueError("the GC weights were made for other fragment lengths")
    sites = pd.read_csv(inp.sites, sep="\t")
    chrom, pos = sites["chrom"].to_numpy(), sites["pos"].to_numpy()
    minus = (sites["strand"] == "-").to_numpy()
    fai = gb.read_fai(inp.fai)
    regions = read_regions(inp.mappable, par.contigs)

    rows = {k: np.zeros((len(sites), len(bins.x)), np.float32) for k in ("raw", "corrected")}
    for name in par.contigs:
        here = np.flatnonzero(chrom == name)
        if len(here) == 0:
            continue
        contig = gb.Contig.build(gb.read_contig(inp.fasta, fai[name]), regions[name])
        middles, weights = [], []
        for start, end in fragments(inp.frag, name, par.min_mapq):
            keep, cell = contig.locate(start, end, cells)
            middles.append(((start[keep].astype(np.int64) + end[keep]) // 2).astype(np.int32))
            weights.append(weight_of_cell[cell].astype(np.float32))
        del contig
        middles, weights = np.concatenate(middles), np.concatenate(weights)
        for key, w in (("raw", None), ("corrected", weights)):
            rows[key][here] = pf.site_rows(middles, w, pos[here], minus[here], bins, fai[name][0])
        print(f"{name} done", flush=True)

    # Leave out the 1% of windows with most fragments (repeats, copy number).
    total = rows["raw"].sum(axis=1)
    ok = total <= np.quantile(total, 0.99)
    usable = dict(np.load(inp.usable))
    share = sites["usable_flank"].to_numpy()
    c = {k: v[:, centre].mean(axis=1).astype(float) for k, v in rows.items()}
    f = {k: v[:, outer].mean(axis=1).astype(float) / share for k, v in rows.items()}
    blocks = fs.Blocks(sites["block"].to_numpy(), cfg["rounds"],
                       np.random.default_rng([par.seed, crc32(sample.encode())]))

    records, curves = [], {"x": bins.x}
    factor, kind = sites["factor"].to_numpy(), sites["set"].to_numpy()
    for name in par.factors:
        use = {k: ok & (factor == name) & (kind == k) for k in ("sites", "background", "control", "unfiltered")}
        row = {"sample_id": sample, "factor": name, "sites": int(use["sites"].sum()),
               "fragments_per_site": float(total[use["sites"]].mean())}
        dips = {(k, s): blocks.dips(c[k], f[k], m) for k in rows for s, m in use.items()}
        for (k, s), d in dips.items():
            row[f"{k}_{s}"] = d[0]
        for label, k, a in (("raw_difference", "raw", "sites"), ("difference", "corrected", "sites"),
                            ("control", "corrected", "control")):
            result = fs.compare(dips[k, a], dips[k, "background"])
            row[label] = result["difference"]
            if k == "corrected":
                row |= {f"{label}_{q}": result[q] for q in ("ci_low", "ci_high", "p")}
        records.append(row)
        for k in rows:
            for s, m in use.items():
                # Allow for bins where unmappable bases leave fewer places for fragments.
                mean = rows[k][m].mean(axis=0) / usable[f"{name}/{s}"]
                curves[f"{k}/{name}/{s}"] = (mean / mean[outer].mean()).astype(np.float32)
    table = pd.DataFrame(records)
    table.to_csv(snakemake.output.metrics, sep="\t", index=False, float_format="%.6g")
    np.savez_compressed(snakemake.output.profiles, **curves)
    print(table.T.to_string())
