"""Healthy against cancer at every correction step, and what separates samples.

The rules applied here were fixed in docs/analysis_plan.md.
"""
import json
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np
    import pandas as pd

    from cfdnafrag import groups as gr
    from cfdnafrag.factors import fdr
    from cfdnafrag.group_figures import samples_figure, survival_figure

    par, cfg, inp = snakemake.params, snakemake.params.settings, snakemake.input
    rng = np.random.default_rng(par.seed)
    measures = ["gene_starts", *par.factors]
    read = lambda p: pd.read_csv(p, sep="\t").set_index("sample_id")  # noqa: E731

    # ---- one row per sample: covariates and clinical data
    table = pd.DataFrame(list(par.samples)).set_index("sample_id")[["donor_id", "condition"]]
    table["donor"] = table["donor_id"].str.extract(r"^(CG[A-Z]+\d+)", expand=False)
    clinical = pd.read_csv(inp.clinical, sep="\t", keep_default_na=False, na_values=["NA"])
    table = table.join(clinical.set_index("donor"), on="donor")
    gc, qc, genes = read(inp.gc), read(inp.qc), read(inp.genes)
    table["fragments_used"] = gc["fragments_used"]
    table["mean_coverage"] = qc["mean_coverage"]
    curve = {}
    for path in inp.curves:
        with open(path) as fh:
            m = json.load(fh)
        # The curve holds observed / expected fragments at 0 to 100% GC.
        curve[m["sample_id"]] = [np.nan if v is None else v for v in m["curve"]]
    curve = pd.DataFrame(curve).T
    table["gc25_vs_gc40"] = curve[25] / curve[40]
    shown = {"gc60_vs_gc40", "low_mapq", "median_length", "period_amplitude"}  # traits in the figure
    for c in sorted({*cfg["technical"], *cfg["ambiguous"], *shown} - {"gc25_vs_gc40"}):
        table[c] = gc[c] if c in gc else qc[c]
    lengths, longest = {}, {}
    for path in inp.lengths:
        t = pd.read_csv(path, sep="\t")
        name = path.split("/")[-1].split(".")[0]
        lengths[name] = t.loc[t["length"].between(*cfg["long_fragment"]), "used"].sum() / t["used"].sum()
        longest[name] = t.loc[t["used"] > 0, "length"].max()
    table["long_fragments"], table["longest"] = pd.Series(lengths), pd.Series(longest)
    table["gc_batch"] = table["gc25_vs_gc40"] < cfg["gc_batch"]
    needed = [*cfg["technical"], *cfg["ambiguous"], "fragments_used"]
    if table[needed].isna().any().any():
        raise ValueError(f"missing covariates:\n{table[needed].isna().sum()}")

    if (table["longest"] < cfg["long_fragment"][1]).any():
        print(f"WARNING: {int((table['longest'] < cfg['long_fragment'][1]).sum())} files end below {cfg['long_fragment'][1]} bp")

    # ---- the nine measurements at every step
    factors = pd.read_csv(inp.factors, sep="\t")
    wide = lambda c: factors.pivot(index="sample_id", columns="factor", values=c)[list(par.factors)]  # noqa: E731
    thinned = {}
    for path in inp.thinned:
        with open(path) as fh:
            m = json.load(fh)
        thinned[m["sample_id"]] = m
    values = {}
    for step, gene, factor in (("raw", "diff_raw_all", "raw_sites"),
                               ("gc_corrected", "diff_corrected_all", "corrected_sites"),
                               ("beyond_background", "diff_corrected_matched", "difference")):
        values[step] = pd.concat([genes[gene].rename("gene_starts"), wide(factor)], axis=1).loc[table.index, measures]
    values["equal_depth"] = pd.DataFrame(thinned).T.loc[table.index, measures].astype(float)

    # ---- who is compared: one sample per donor, of the sex of the patients
    deepest = gr.deepest_per_donor(table["donor"].fillna(table["donor_id"]).tolist(), table["fragments_used"].to_numpy())
    unlisted = table["donor"].isna() | table["sex"].isna()
    use = deepest & ~unlisted.to_numpy() & (table["sex"] == cfg["sex"]).to_numpy()
    table["compared"] = use
    main = table[use]
    case = (main["condition"] == "cancer").to_numpy()
    if min(case.sum(), (~case).sum()) < cfg["min_group"]:
        raise ValueError(f"only {case.sum()} cancer and {(~case).sum()} healthy samples left to compare")
    v = {k: t.loc[main.index].to_numpy() for k, t in values.items()}

    distance = gr.robust_distance(values["beyond_background"].to_numpy(), use & (table["condition"] == "healthy").to_numpy())
    table["distance"] = np.abs(distance).max(axis=1)
    table["furthest"] = [measures[i] for i in np.abs(distance).argmax(axis=1)]
    table["unusual"] = table["distance"] > cfg["unusual"]
    main = table[use]
    typical = ~(main["unusual"] | main["gc_batch"]).to_numpy()
    if min((case & typical).sum(), (~case & typical).sum()) < 3:
        raise ValueError("too few samples left without unusual samples and the GC batch")
    technical = main[cfg["technical"]].to_numpy(dtype=float)
    ambiguous = main[[*cfg["technical"], *cfg["ambiguous"]]].to_numpy(dtype=float)

    everyone = np.ones(len(main), dtype=bool)
    plan = [("raw", "raw", None, everyone), ("gc_corrected", "gc_corrected", None, everyone),
            ("beyond_background", "beyond_background", None, everyone),
            ("equal_depth", "equal_depth", None, everyone),
            ("adjusted", "equal_depth", technical, everyone),
            ("adjusted_length", "equal_depth", ambiguous, everyone),
            ("typical_samples", "equal_depth", technical, typical)]
    rows, verdicts = [], []
    batch, healthy = main["gc_batch"].to_numpy(), ~case
    for j, measure in enumerate(measures):
        steps = {}
        for name, source, covariates, keep in plan:
            x = None if covariates is None else covariates[keep]
            steps[name] = gr.effect(v[source][keep, j], case[keep], x)
            rows.append({"measure": measure, "comparison": "cancer", "step": name,
                         "cases": int(case[keep].sum()), "controls": int((~case[keep]).sum()), **steps[name]})
        chance = gr.random_groups(v["equal_depth"][healthy, j], technical[healthy], int(case.sum()), cfg["random_rounds"], rng)
        limit = float(np.quantile(np.abs(chance), 0.95))
        if min(batch[healthy].sum(), (~batch[healthy]).sum()) >= 3:
            # Not adjusted: the batch is defined by one of the covariates.
            for name, source, _, _ in plan[:4]:
                rows.append({"measure": measure, "comparison": "gc_batch", "step": name,
                             "cases": int(batch[healthy].sum()), "controls": int((~batch[healthy]).sum()),
                             **gr.effect(v[source][healthy, j], batch[healthy])})
        verdicts.append((measure, steps, limit))
    survival = pd.DataFrame(rows)
    adjusted_p = fdr(np.array([s["adjusted"]["p"] for _, s, _ in verdicts]))
    verdict = pd.DataFrame([
        {"measure": m, **{k: s[k]["effect"] for k in s}, "auc": s["adjusted"]["auc"], "fdr": q, "random_95": limit,
         **gr.survives(s, q, limit, "raw", "adjusted", "typical_samples", cfg["share_kept"])}
        for (m, s, limit), q in zip(verdicts, adjusted_p, strict=True)])
    survival = survival.merge(verdict[["measure", "random_95", "fdr", "survives"]], on="measure")
    survival.to_csv(snakemake.output.survival, sep="\t", index=False, float_format="%.5g")

    # ---- how repeatable is each measurement? donors prepared twice
    repeats, between = [], values["beyond_background"][deepest & (table["condition"] == "healthy")]
    for donor, group in table[table["condition"] == "healthy"].groupby("donor"):
        if len(group) == 2:
            repeats.append(values["beyond_background"].loc[group.index].to_numpy())
    repeats = np.array(repeats)

    # ---- main patterns between the compared samples
    scores, loadings, share = gr.principal_components(v["beyond_background"], 4)
    traits = {"depth": np.log(main["fragments_used"]), "GC slope": main["gc60_vs_gc40"], "GC batch": main["gc_batch"],
              "low mapping quality": main["low_mapq"], "fragment length": main["median_length"],
              "10 bp pattern": main["period_amplitude"], "DNA per ml plasma": np.log(main["dna_per_ml"]),
              "age": main["age"], "cancer": pd.Series(case, main.index)}
    components = pd.DataFrame([{"component": f"PC{i + 1}", "variance": share[i],
                                **{k: gr.explained(scores[:, i], t.to_numpy(dtype=float)) for k, t in traits.items()},
                                **{f"loading_{m}": loadings[i, j] for j, m in enumerate(measures)}} for i in range(4)])
    components.to_csv(snakemake.output.components, sep="\t", index=False, float_format="%.4g")
    for i in range(2):
        table.loc[main.index, f"PC{i + 1}"] = scores[:, i]

    # ---- copy number in large bins, against typical healthy samples
    coverage, chrom, bin_gc = [], None, None
    for path in inp.bins:
        t = pd.read_csv(path, sep="\t")
        t["bin"] = t["start"] // cfg["bin_size"]
        t["gc_bases"] = t["gc"] * t["mappable"]
        t = t.groupby(["chrom", "bin"], sort=False)[["mappable", "gc_bases", "corrected"]].sum()
        coverage.append((t["corrected"] / t["mappable"].where(t["mappable"] >= par.min_mappable * cfg["bin_size"])).to_numpy())
        bin_gc = (t["gc_bases"] / t["mappable"]).to_numpy()
    coverage = np.array(coverage)
    good = ~np.isnan(coverage).any(axis=0)
    names = [p.split("/")[-1].split(".")[0] for p in inp.bins]
    order = table.index.get_indexer(names)
    reference = (table["compared"] & (table["condition"] == "healthy") & ~table["unusual"] & ~table["gc_batch"]).to_numpy()
    z = np.empty((len(table), good.sum()))
    z[order] = gr.bin_scores(coverage[:, good], reference[order])
    table["copy_number"] = np.sqrt((z**2).mean(axis=1))
    table["copy_number_vs_gc"] = [np.corrcoef(row, bin_gc[good])[0, 1] for row in z]
    odd = np.flatnonzero((table["compared"] & table["unusual"]).to_numpy())
    pairs = lambda rows: float(np.median(np.corrcoef(z[rows])[np.triu_indices(len(rows), 1)])) if len(rows) > 1 else np.nan  # noqa: E731
    others = np.flatnonzero((table["compared"] & (table["condition"] == "cancer") & ~table["unusual"]).to_numpy())
    alike, alike_others = pairs(odd), pairs(others)

    out = pd.concat([table.drop(columns="donor_id"), values["beyond_background"].add_prefix("full_"),
                     values["equal_depth"].add_prefix("thinned_")], axis=1)
    out.to_csv(snakemake.output.samples, sep="\t", float_format="%.5g", na_rep="NA")

    # ---- summary
    num = {"index": False, "float_format": lambda x: f"{x:.2f}"}
    n = lambda mask: f"{int((mask & case).sum())} cancer, {int((mask & ~case).sum())} healthy"  # noqa: E731
    label = {"beyond_background": "background", "equal_depth": "depth", "adjusted_length": "adj_length",
             "typical_samples": "typical", "gc_corrected": "gc"}
    with open(snakemake.output.summary, "w") as fh:
        fh.write(f"HEALTHY AGAINST CANCER ({cfg['study']}, {cfg['cancer_type']}, sex {cfg['sex']})\n"
                 f"compared: {n(everyone)}, one sample per donor\n"
                 f"in the cohort {len(table)}; left out: {int((~deepest).sum())} second samples of a donor, "
                 f"{int(unlisted.sum())} not in the clinical table, "
                 f"{int((deepest & ~unlisted & (table['sex'] != cfg['sex'])).sum())} of the other sex\n"
                 f"age, median: cancer {main.loc[case, 'age'].median():.0f}, healthy {main.loc[~case, 'age'].median():.0f}\n"
                 f"equal depth: about {min(m['fragments'] for m in thinned.values()):,} fragments per sample\n\n"
                 "Difference, cancer minus healthy, in standard deviations of the healthy samples\n"
                 "  raw         no correction\n  gc          GC-corrected\n  background  beyond genes or sites of equal GC\n"
                 "  depth       the same at equal depth\n"
                 f"  adjusted    and adjusted for {', '.join(cfg['technical'])}\n"
                 f"  adj_length  and also for {', '.join(cfg['ambiguous'])} (can remove real signal)\n"
                 "  typical     as adjusted, without unusual samples and the GC batch\n"
                 "  random_95   95% of random healthy groups differ by less (compare with adjusted)\n\n")
        show = verdict.rename(columns=label)
        fh.write(show[["measure", "raw", "gc", "background", "depth", "adjusted", "adj_length", "typical", "random_95"]]
                 .to_string(**num) + "\n\nVerdict (rules in docs/analysis_plan.md)\n")
        fh.write(verdict[["measure", "auc", "fdr", "passes_fdr", "beyond_random", "stays", "survives"]]
                 .to_string(index=False, float_format=lambda x: f"{x:.3f}") + "\n")
        fh.write(f"Surviving: {verdict['survives'].sum()} of {len(verdict)}\n\n")

        tech = survival[survival["comparison"] == "gc_batch"]
        if len(tech):
            fh.write("A purely technical difference: healthy samples of the GC batch against other healthy samples\n"
                     f"({tech['cases'].iloc[0]} against {tech['controls'].iloc[0]})\n")
            wide_tech = tech.pivot(index="measure", columns="step", values="effect").loc[measures].rename(columns=label)
            fh.write(wide_tech[["raw", "gc", "background", "depth"]].reset_index().to_string(**num) + "\n")
            pilot = table[table["compared"] & (table["condition"] == "healthy")]
            fh.write(f"GC batch samples from the deeper pilot group of the study: {int((pilot['gc_batch'] & (pilot['pilot'] == True)).sum())} "  # noqa: E712
                     f"of {int(pilot['gc_batch'].sum())}; other healthy samples: "
                     f"{int((~pilot['gc_batch'] & (pilot['pilot'] == True)).sum())} of {int((~pilot['gc_batch']).sum())}\n\n")  # noqa: E712
        if len(repeats) >= 3:
            r = [gr.reliability(repeats[:, 0, j], repeats[:, 1, j], between.iloc[:, j].to_numpy()) for j in range(len(measures))]
            fh.write(f"Repeatability from {len(repeats)} healthy donors prepared twice "
                     "(share of the variation between donors that is not noise)\n  "
                     + ", ".join(f"{m} {x:.2f}" for m, x in zip(measures, r)) + "\n\n")
        fh.write("Share of each main pattern between samples that follows a trait (R squared)\n")
        fh.write(components[["component", "variance", *traits]].to_string(**num) + "\n\n")

        fh.write(f"Unusual samples (over {cfg['unusual']} robust standard deviations from the healthy median): "
                 f"{n(main['unusual'].to_numpy())}\n")
        columns = ["furthest", "distance", "stage", "dna_per_ml", "mean_coverage", "median_length", "long_fragments",
                   "longest", "copy_number", "copy_number_vs_gc"]
        view = pd.concat([table, values["beyond_background"][["gene_starts", "CTCF"]]], axis=1)
        view = view[view["compared"]]
        if view["unusual"].any():
            fh.write(view[view["unusual"]].sort_values("distance", ascending=False)[
                ["condition", "gene_starts", "CTCF", *columns]].reset_index().to_string(
                index=False, float_format=lambda x: f"{x:.3f}") + "\n")
        numeric = ["gene_starts", "CTCF", "dna_per_ml", "mean_coverage", "median_length", "long_fragments", "longest", "copy_number",
                   "copy_number_vs_gc"]
        rest = view[~view["unusual"]].groupby("condition")[numeric].median().reset_index()
        fh.write("Medians of the other samples\n" + rest.to_string(index=False, float_format=lambda x: f"{x:.3f}") + "\n")
        low, high = cfg["long_fragment"]
        fh.write(f"long_fragments: share between {low} and {high} bp; DNA from burst blood cells would raise it, but so can other causes\n"
                 f"longest: longest fragment in the file; the files are cut off at different lengths "
                 f"({int(table['longest'].min())} to {int(table['longest'].max())} bp), so nothing is measured beyond {high} bp\n")
        fh.write("copy_number: size of copy number differences in large bins (about 1 = like healthy samples)\n"
                 "copy_number_vs_gc: their correlation with the GC content of the bins\n")
        fh.write(f"Likeness of the copy number patterns (median correlation between two samples): "
                 f"unusual samples {alike:.2f}, other cancer samples {alike_others:.2f}\n"
                 "Tumours of different people have different copy number changes, so a high value for the\n"
                 "unusual samples speaks against tumour DNA as their explanation.\n")

    limits = verdict.set_index("measure")
    survival_figure(survival, limits, measures, snakemake.output.survival_figure)
    samples_figure(table[table["compared"]], values["beyond_background"], components, list(traits), snakemake.output.samples_figure)
    print("done")
