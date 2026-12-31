"""Table, text summary and figure of coverage at transcription factor sites."""
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np
    import pandas as pd

    from cfdnafrag.factor_figure import factor_sites
    from cfdnafrag.factors import fdr

    cfg = snakemake.params.settings
    groups = {g: cfg[g] for g in ("blood", "most_tissues", "breast") if cfg[g]}
    group_of = {f: g for g, members in groups.items() for f in members}
    about = pd.DataFrame(snakemake.params.samples)[["sample_id", "study", "library_prep", "condition", "cancer_type"]]
    about["excluded"] = about["sample_id"].isin(snakemake.params.excluded)
    table = pd.concat([pd.read_csv(p, sep="\t") for p in snakemake.input.metrics])
    table = about.merge(table, on="sample_id", validate="one_to_many")
    table.insert(7, "group", table["factor"].map(group_of))
    table["difference_fdr"] = fdr(table["difference_p"].to_numpy())
    table["survives"] = table["difference"] / table["raw_sites"]
    table.to_csv(snakemake.output.table, sep="\t", index=False, float_format="%.5g")

    counts = pd.read_csv(snakemake.input.counts, sep="\t")
    order = [f for members in groups.values() for f in members]
    show = {"index": False, "float_format": lambda v: f"{v:.3f}"}
    columns = {"raw_sites": "raw", "raw_background": "raw_bg", "corrected_sites": "corrected",
               "corrected_background": "corrected_bg", "difference": "remains", "control": "control",
               "corrected_unfiltered": "unfiltered"}
    with open(snakemake.output.summary, "w") as fh:
        fh.write(f"TRANSCRIPTION FACTOR SITES: {table['sample_id'].nunique()} samples\n"
                 f"dip: 1 - coverage within {cfg['centre']} bp of the site / coverage 1-2 kb away (0 = no dip)\n"
                 "  raw, raw_bg              no correction: binding sites, background sites of equal GC\n"
                 "  corrected, corrected_bg  the same after GC correction\n"
                 "  remains                  corrected - corrected_bg: the main result\n"
                 "  control                  a second background set in place of the sites; should be near 0\n"
                 "  unfiltered               corrected dip without the distance filters\n\nSites\n")
        fh.write(counts[["factor", "in_scope", "mappable", "far_from_genes", "not_shared", "used", "no_match"]]
                 .to_string(**show) + "\n\nMean GC content of the sites used and of their background\n")
        fh.write(counts[["factor", "gc_centre_sites", "gc_centre_background", "gc_flank_sites",
                         "gc_flank_background"]].to_string(**show) + "\n")
        if table["sample_id"].nunique() <= 20:
            for sample, t in table.groupby("sample_id", sort=False):
                t = t.set_index("factor").loc[order].reset_index().rename(columns=columns)
                t = t.rename(columns={"difference_ci_low": "ci_low", "difference_ci_high": "ci_high", "difference_fdr": "fdr"})
                fh.write(f"\n{sample} ({t['condition'][0]}, {t['cancer_type'][0]})\n"
                         + t[["group", "factor", *columns.values(), "ci_low", "ci_high", "fdr"]].to_string(**show) + "\n")
        else:
            for kind, t in table[~table["excluded"]].groupby(["study", "library_prep", "condition"]):
                medians = t.groupby("factor")[list(columns)].median().rename(columns=columns)
                medians["pass_fdr"] = t.groupby("factor")["difference_fdr"].agg(lambda v: (v < 0.05).mean())
                medians.insert(0, "group", medians.index.map(group_of))
                fh.write(f"\nMedians, {', '.join(kind)} ({t['sample_id'].nunique()} samples)\n"
                         + medians.loc[order].reset_index().to_string(**show) + "\n")
            fh.write("pass_fdr: share of samples with a difference from background at 5% FDR\n")
        false = (table["control_p"] < 0.05)
        fh.write(f"\nNegative control: {false.sum()} of {len(table)} comparisons of background with background "
                 f"have p < 0.05 ({100 * false.mean():.1f}%; about 5% expected)\n"
                 "by factor: " + ", ".join(f"{f} {100 * false[table['factor'] == f].mean():.0f}%" for f in order) + "\n"
                 "All samples use the same sites, so their results are not independent, and the\n"
                 "control rate can differ from 5% by chance, because it rests on one draw per factor.\n")
        if counts["used"].min() < 2000:
            fh.write("WARNING: few sites (small test region). Use this run to check that the pipeline\n"
                     "works, not to draw conclusions.\n")
    factor_sites(table.to_dict("records"), {p.split("/")[-1].split(".")[0]: dict(np.load(p))
                 for p in snakemake.input.profiles}, groups, snakemake.output.figure)
