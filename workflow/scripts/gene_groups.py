"""Genes with a usable window: expression group, GC content and GC weights."""
import gzip
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import re

    import numpy as np
    import pandas as pd

    from cfdnafrag import profiles as pf
    from cfdnafrag.gc_bias import read_contig, read_fai
    from cfdnafrag.tables import read_regions

    par, cfg = snakemake.params, snakemake.params.settings
    bins = pf.Bins(par.window["flank"], par.window["bin_size"])

    # ---- expression: median TPM per tissue, in GCT format
    with gzip.open(snakemake.input.expression, "rt") as fh:
        if not fh.readline().startswith("#1.2"):
            raise ValueError("the expression file is not in GCT format")
        fh.readline()
        table = pd.read_csv(fh, sep="\t")
    tidy = {re.sub(r"[^A-Za-z0-9]+", "_", c).strip("_"): c for c in table.columns}
    if cfg["tissue"] not in tidy:
        raise ValueError(f"tissue {cfg['tissue']} not found; available: {sorted(tidy)}")
    # Gene versions differ between GENCODE releases, so match without them.
    tpm = pd.Series(table[tidy[cfg["tissue"]]].to_numpy(), index=table["Name"].str.split(".").str[0])
    tpm = tpm[~tpm.index.duplicated(keep=False)]

    genes = pd.read_csv(snakemake.input.tss, sep="\t", header=None,
                        names=["chrom", "pos", "end", "id", "support", "strand"])
    genes = genes[genes["chrom"].isin(par.contigs)].reset_index(drop=True)
    genes[["gene", "symbol"]] = genes["id"].str.split("|", expand=True)
    genes["tpm"] = genes["gene"].str.split(".").str[0].map(tpm)
    total, matched = len(genes), int(genes["tpm"].notna().sum())
    genes = genes.dropna(subset="tpm")

    fai = read_fai(snakemake.input.fai)
    regions = read_regions(snakemake.input.mappable, par.contigs)
    parts, half = [], cfg["gc_window"] // 2
    for name in par.contigs:
        part = genes[genes["chrom"] == name].copy()
        pos = part["pos"].to_numpy()
        good = pf.usable_sites(pos, regions[name], fai[name][0], bins.reach, cfg["min_mappable"])
        part, pos = part[good], pos[good]
        sequence = read_contig(snakemake.input.fasta, fai[name])
        running = np.concatenate([[0], np.cumsum((sequence == ord("G")) | (sequence == ord("C")))])
        part["gc"] = (running[pos + half + 1] - running[pos - half]) / (2 * half + 1)
        parts.append(part)
    genes = pd.concat(parts, ignore_index=True)

    genes["group"] = pf.expression_groups(genes["tpm"].to_numpy(), cfg["silent_tpm"], ["low", "medium", "high"])
    pair = genes["group"].isin(["high", "silent"]).to_numpy()
    genes["stratum"], genes["gc_weight"] = 0, 0.0
    stratum, weight = pf.balance(genes.loc[pair, "gc"].to_numpy(), (genes.loc[pair, "group"] == "high").to_numpy())
    genes.loc[pair, "stratum"], genes.loc[pair, "gc_weight"] = stratum, weight

    genes[["chrom", "pos", "strand", "gene", "symbol", "tpm", "group", "gc", "stratum", "gc_weight"]].to_csv(
        snakemake.output[0], sep="\t", index=False, float_format="%.6g")
    print(f"{total} genes in scope, {matched} with expression, {len(genes)} with a mappable window")
    print(genes.groupby("group")[["tpm", "gc"]].median())
