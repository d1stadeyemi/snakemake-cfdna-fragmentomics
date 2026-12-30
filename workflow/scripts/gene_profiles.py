"""Coverage at gene starts by expression group for one sample: raw,
GC-corrected, and between genes of equal GC content."""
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

    par, cfg, inp = snakemake.params, snakemake.params.settings, snakemake.input
    sample = snakemake.wildcards.sample
    bins = pf.Bins(par.window["flank"], par.window["bin_size"])
    outer, centre = bins.outer(par.window["outer"]), bins.within(*cfg["centre"])
    cells = gb.Cells(*par.lengths)
    weight_of_cell = pd.read_csv(inp.bias, sep="\t")["weight"].to_numpy()
    if len(weight_of_cell) != cells.n:
        raise ValueError("the GC weights were made for other fragment lengths")
    genes = pd.read_csv(inp.genes, sep="\t")
    fai = gb.read_fai(inp.fai)
    regions = read_regions(inp.mappable, par.contigs)

    rows = {k: np.zeros((len(genes), len(bins.x)), np.float32) for k in ("raw", "corrected")}
    for name in par.contigs:
        here = np.flatnonzero(genes["chrom"].to_numpy() == name)
        if len(here) == 0:
            continue
        contig = gb.Contig.build(gb.read_contig(inp.fasta, fai[name]), regions[name])
        middles, factors = [], []
        for start, end in fragments(inp.frag, name, par.min_mapq):
            keep, cell = contig.locate(start, end, cells)
            middles.append(((start[keep].astype(np.int64) + end[keep]) // 2).astype(np.int32))
            factors.append(weight_of_cell[cell].astype(np.float32))
        del contig
        middles, factors = np.concatenate(middles), np.concatenate(factors)
        pos = genes["pos"].to_numpy()[here]
        minus = (genes["strand"] == "-").to_numpy()[here]
        for key, w in (("raw", None), ("corrected", factors)):
            rows[key][here] = pf.site_rows(middles, w, pos, minus, bins, fai[name][0])
        print(f"{name} done", flush=True)

    # Leave out the 1% of genes with most fragments (repeats, copy number).
    total = rows["raw"].sum(axis=1)
    ok = (total <= np.quantile(total, 0.99)).astype(float)
    group = genes["group"].to_numpy()
    members = {g: (group == g) * ok for g in ("silent", "low", "medium", "high")}
    balanced = genes["gc_weight"].to_numpy() * ok
    members["silent_matched"] = balanced * (group == "silent")
    members["high_matched"] = balanced * (group == "high")

    rng = np.random.default_rng([par.seeds["bootstrap"], crc32(sample.encode())])
    shuffle = np.random.default_rng([par.seeds["profile_permutation"], crc32(sample.encode())])
    c = {k: v[:, centre].mean(axis=1).astype(float) for k, v in rows.items()}
    f = {k: v[:, outer].mean(axis=1).astype(float) for k, v in rows.items()}

    result = {"sample_id": sample, "fragments_per_gene": float(total.mean()),
              "genes": {g: int((w > 0).sum()) for g, w in members.items()},
              "effective_silent_matched": pf.effective_number(members["silent_matched"]), "dip": {}, "step": {}}
    for key in rows:
        for g, w in members.items():
            boot = pf.bootstrap_dips(c[key], f[key], w, cfg["rounds"], rng)
            result["dip"][f"{key}/{g}"] = [float(pf.dip(c[key], f[key], w)), *np.quantile(boot, [0.025, 0.975])]
        for label, a, s in (("all", "high", "silent"), ("matched", "high_matched", "silent_matched")):
            observed = float(pf.dip(c[key], f[key], members[a]) - pf.dip(c[key], f[key], members[s]))
            boot = (pf.bootstrap_dips(c[key], f[key], members[a], cfg["rounds"], rng)
                    - pf.bootstrap_dips(c[key], f[key], members[s], cfg["rounds"], rng))
            strata = genes["stratum"].to_numpy() if label == "matched" else np.zeros(len(genes), int)
            null = pf.shuffled_differences(
                c[key], f[key], group == "high", strata, members[a] + members[s], cfg["rounds"], shuffle)
            result["step"][f"{key}/{label}"] = {
                "difference": observed, "ci": [float(q) for q in np.quantile(boot, [0.025, 0.975])],
                "shuffled": [float(q) for q in np.quantile(null, [0.025, 0.975])],
                "p": pf.p_value(observed, null)}

    with open(snakemake.output.metrics, "w") as fh:
        json.dump(result, fh, indent=1, default=float)
    np.savez_compressed(snakemake.output.profiles, x=bins.x, **{
        f"{key}/{g}": pf.group_profile(rows[key], w, outer) for key in rows for g, w in members.items()})
    pd.DataFrame({"gene": genes["gene"], **{f"centre_{k}": c[k].round(4) for k in rows},
                  **{f"flank_{k}": f[k].round(4) for k in rows}}).to_csv(
        snakemake.output.genes, sep="\t", index=False)
    print(json.dumps(result["step"], indent=1, default=float))
