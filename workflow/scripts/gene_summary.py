"""Table, text summary and figure of coverage at gene starts."""
import json
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np
    import pandas as pd

    from cfdnafrag.plots import gene_starts

    steps = ("raw/all", "corrected/all", "raw/matched", "corrected/matched")
    info = {s["sample_id"]: s for s in snakemake.params.samples}
    records, profiles, first = [], {}, None
    for metric, profile in zip(snakemake.input.metrics, snakemake.input.profiles, strict=True):
        with open(metric) as fh:
            m = json.load(fh)
        first = first or m
        s = info[m["sample_id"]]
        row = {k: s[k] for k in ("sample_id", "study", "condition", "library_prep")}
        row["excluded"] = s["sample_id"] in snakemake.params.excluded
        for g in ("silent", "low", "medium", "high"):
            row[f"dip_{g}"] = m["dip"][f"corrected/{g}"][0]
        for step in steps:
            row[f"diff_{step.replace('/', '_')}"] = m["step"][step]["difference"]
        row["ci_low"], row["ci_high"] = m["step"]["corrected/matched"]["ci"]
        row["p"] = m["step"]["corrected/matched"]["p"]
        records.append(row)
        profiles[m["sample_id"]] = dict(np.load(profile))
    table = pd.DataFrame(records)
    # Multiple testing across samples: Benjamini-Hochberg.
    order = np.argsort(table["p"].to_numpy())
    scaled = table["p"].to_numpy()[order] * len(table) / np.arange(1, len(table) + 1)
    table["fdr"] = 0.0
    table.loc[table.index[order], "fdr"] = np.minimum.accumulate(scaled[::-1])[::-1].clip(max=1)
    table["survives"] = table["diff_corrected_matched"] / table["diff_raw_all"]
    table["ordered"] = ((table["dip_silent"] < table["dip_low"]) & (table["dip_low"] < table["dip_medium"])
                        & (table["dip_medium"] < table["dip_high"]))
    table.to_csv(snakemake.output.table, sep="\t", index=False, float_format="%.4g")

    genes = pd.read_csv(snakemake.input.genes, sep="\t")
    by = genes.groupby("group").agg(genes=("gene", "size"), median_tpm=("tpm", "median"), median_gc=("gc", "median"))
    by = by.loc[["silent", "low", "medium", "high"]].reset_index()
    show = {"index": False, "float_format": lambda v: f"{v:.3f}"}
    numbers = ["dip_silent", "dip_low", "dip_medium", "dip_high", "diff_raw_all", "diff_corrected_all",
               "diff_raw_matched", "diff_corrected_matched", "survives"]
    with open(snakemake.output.summary, "w") as fh:
        fh.write(f"GENE STARTS: {len(table)} samples\n"
                 "dip: 1 - coverage at the start / coverage 1-2 kb away, GC-corrected (0 = no dip)\n"
                 "diff: dip of highly expressed genes minus dip of silent genes\n"
                 "  raw_all            no correction\n"
                 "  corrected_all      after GC correction\n"
                 "  raw_matched        between genes of equal GC content\n"
                 "  corrected_matched  both\n"
                 "survives: diff_corrected_matched / diff_raw_all\n\n")
        fh.write("Expression groups\n" + by.to_string(**show) + "\n")
        fh.write(f"GC-matched: {first['genes']['high_matched']} high and {first['genes']['silent_matched']} silent "
                 f"genes (as informative as {first['effective_silent_matched']:.0f} silent genes)\n\n")
        if len(table) <= 20:
            fh.write(table[["sample_id", *numbers, "ci_low", "ci_high", "p"]].to_string(**show) + "\n")
        else:
            groups = table[~table["excluded"]].groupby(["study", "library_prep", "condition"])
            medians = groups[numbers].median()
            medians.insert(0, "samples", groups.size())
            fh.write("Medians per group, without excluded samples\n" + medians.reset_index().to_string(**show) + "\n")
        fh.write(f"\nSamples where the matched, corrected difference passes 5% FDR: "
                 f"{(table['fdr'] < 0.05).sum()} of {len(table)} (uncorrected p < 0.05: {(table['p'] < 0.05).sum()})\n"
                 f"Samples where the dip deepens at every step from silent to high: {table['ordered'].sum()}\n"
                 "All samples use the same genes, so these tests are not independent: agreement between\n"
                 "samples does not make a chance difference between the gene groups less likely.\n")
        if first["effective_silent_matched"] < 200:
            fh.write("WARNING: few GC-matched genes (small test region). Use this run to check that the\n"
                     "pipeline works, not to draw conclusions.\n")

    gene_starts(table.to_dict("records"), profiles, snakemake.output.figure)
