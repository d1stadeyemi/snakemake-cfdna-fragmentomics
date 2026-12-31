"""Choose binding sites per factor and draw background sites of equal GC.

Sets per factor: "sites" (all filters), "background" and "control" (two separate
background sets for them), and "unfiltered" (no distance filters).
"""
import sys
from pathlib import Path

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np
    import pandas as pd

    from cfdnafrag import factors as fs
    from cfdnafrag.gc_bias import Contig, read_contig, read_fai
    from cfdnafrag.profiles import Bins
    from cfdnafrag.tables import read_regions

    par, cfg = snakemake.params, snakemake.params.settings
    bins = Bins(par.window["flank"], par.window["bin_size"])
    outer = bins.outer(par.window["outer"])
    rng = np.random.default_rng(par.seed)
    fai = read_fai(snakemake.input.fai)
    mappable = read_regions(snakemake.input.mappable, par.contigs)
    excluded = read_regions(snakemake.input.excluded, par.contigs)
    names = ["chrom", "pos", "end", "name", "support", "strand"]

    def read(path):
        t = pd.read_csv(path, sep="\t", header=None, names=names)
        return t[t["chrom"].isin(par.contigs)]

    beds = {Path(p).stem: read(p) for p in snakemake.input.factors}
    tss = read(snakemake.input.tss)
    elsewhere = [*cfg["blood"], *cfg["most_tissues"]]

    parts = []
    for number, name in enumerate(par.contigs):
        length = fai[name][0]
        contig = Contig.build(read_contig(snakemake.input.fasta, fai[name]), mappable[name])
        mapped = np.concatenate([[0], np.cumsum(contig.stretch_end > 0, dtype=np.int32)])
        possible = np.concatenate([[0], np.cumsum(
            fs.possible_midpoints(contig.stretch_end, cfg["typical_length"]), dtype=np.int32)])
        gc, stretch_end = contig.gc_before, contig.stretch_end
        genes = tss.loc[tss["chrom"] == name, "pos"].to_numpy()
        here = {f: t[t["chrom"] == name] for f, t in beds.items()}
        every = np.concatenate([t["pos"].to_numpy() for t in here.values()])
        blood = np.concatenate([here[f]["pos"].to_numpy() for f in elsewhere] or [every[:0]])

        def describe(t):
            """Keep sites with a usable window and add their GC content."""
            p, clear = t["pos"].to_numpy(), cfg["clear_centre"]
            inside = (p >= bins.reach) & (p + bins.reach + 1 <= length)
            t, p = t[inside], p[inside]
            share = (mapped[p + bins.reach + 1] - mapped[p - bins.reach]) / (2 * bins.reach + 1)
            good = (share >= cfg["min_mappable"]) & (stretch_end[p - clear] > p + clear)
            t, p = t[good].copy(), p[good]
            w, far, end = cfg["gc_centre"], par.window["outer"], bins.reach
            t["gc_centre"] = (gc[p + w + 1] - gc[p - w]) / (2 * w + 1)
            t["gc_flank"] = (gc[p + end + 1] - gc[p + far] + gc[p - far + 1] - gc[p - end]) / (2 * (end - far + 1))
            # Share of each bin where a fragment's midpoint can fall at all.
            edges = p[:, None] + (np.arange(len(bins.x) + 1) - bins.side) * bins.size - bins.size // 2
            open_bins = np.diff(possible[edges], axis=1) / bins.size
            minus = (t["strand"] == "-").to_numpy()
            open_bins[minus] = open_bins[minus, ::-1]
            t["usable_flank"] = open_bins[:, outer].mean(axis=1)
            t["block"] = number * 100_000 + p // cfg["block"]
            return t, open_bins.astype(np.float32)

        for factor, t in here.items():
            t, open_bins = describe(t[["chrom", "pos", "strand", "support"]])
            p = t["pos"].to_numpy()
            t["factor"] = factor
            t["far_from_genes"] = fs.distance(p, genes) > cfg["min_gene_distance"]
            t["not_shared"] = (fs.distance(p, blood) > cfg["min_blood_distance"]) if factor in cfg["breast"] else True
            parts.append((t, open_bins))

        # Candidates: random places away from genes and from all sites of all factors.
        p = np.unique(rng.integers(0, length, length // 500))
        p = p[(fs.distance(p, genes) > cfg["min_gene_distance"]) & (fs.distance(p, every) > par.window["outer"])]
        start, end = excluded[name].T
        if len(start):
            order = np.argsort(start)
            i = np.searchsorted(start[order], p, side="right") - 1
            p = p[(i < 0) | (p >= np.maximum.accumulate(end[order])[np.maximum(i, 0)])]
        t, open_bins = describe(pd.DataFrame({
            "chrom": name, "pos": p, "strand": rng.choice(["+", "-"], len(p)), "support": 0}))
        t["factor"], t["far_from_genes"], t["not_shared"] = "", True, True
        parts.append((t, open_bins))
        print(f"{name}: {len(t)} candidate background sites", flush=True)

    pool = pd.concat([t for t, _ in parts], ignore_index=True)
    open_bins = np.concatenate([b for _, b in parts])
    del parts
    cell = fs.gc_cell(pool["gc_centre"].to_numpy(), pool["gc_flank"].to_numpy(), cfg["gc_width"])
    candidates = np.flatnonzero(pool["factor"] == "")

    chosen, counts, usable = [], [], {}
    for factor in par.factors:
        mine = (pool["factor"] == factor).to_numpy()
        far = mine & pool["far_from_genes"].to_numpy()
        both = far & pool["not_shared"].to_numpy(dtype=bool)
        pick = {}
        for key, mask in (("sites", both), ("unfiltered", mine)):
            index = np.flatnonzero(mask)
            pick[key] = index[fs.best_supported(pool["support"].to_numpy()[index], cfg["max_sites"], rng)]
        limited = len(pick["sites"])
        kept, (one, two) = fs.match_background(
            cell[pick["sites"]], cell[candidates], cfg["background_per_site"], 2, rng)
        pick["sites"], pick["background"], pick["control"] = pick["sites"][kept], candidates[one], candidates[two]
        row = {"factor": factor, "in_scope": len(beds[factor]), "mappable": int(mine.sum()),
               "far_from_genes": int(far.sum()), "not_shared": int(both.sum()), "used": len(pick["sites"]),
               "no_match": limited - len(pick["sites"])}
        for key, index in pick.items():
            t = pool.loc[index, ["chrom", "pos", "strand", "gc_centre", "gc_flank", "usable_flank", "block"]]
            chosen.append(t.assign(factor=factor, set=key))
            usable[f"{factor}/{key}"] = open_bins[index].mean(axis=0) if len(index) else np.zeros(len(bins.x))
            row[f"gc_centre_{key}"], row[f"gc_flank_{key}"] = t["gc_centre"].mean(), t["gc_flank"].mean()
        counts.append(row)
    pd.concat(chosen).to_csv(snakemake.output.sites, sep="\t", index=False, float_format="%.4f")
    counts = pd.DataFrame(counts)
    counts.to_csv(snakemake.output.counts, sep="\t", index=False, float_format="%.4f")
    np.savez_compressed(snakemake.output.usable, x=bins.x, **usable)
    print(counts.to_string())
    if (counts["used"] == 0).any():
        raise ValueError(f"no usable sites for {counts.loc[counts['used'] == 0, 'factor'].tolist()}")
