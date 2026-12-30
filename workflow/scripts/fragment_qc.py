"""Quality table, text summary and fragment length figure for all samples."""
import csv
import sys
from collections import Counter

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np

    from cfdnafrag.plots import fragment_lengths
    from cfdnafrag.qc import judge_sample, overall, sample_metrics

    par = snakemake.params
    contigs = set(par.contigs)
    with open(snakemake.input.mappable) as fh:
        rows = (line.split("\t") for line in fh)
        mappable = sum(int(r[2]) - int(r[1]) for r in rows if r[0] in contigs)

    lo, hi = par.features["fragment_length"]["analysed"]
    table, curves = [], {}
    for sample, path in zip(par.samples, snakemake.input.lengths, strict=True):
        length, every, used = np.loadtxt(path, skiprows=1, dtype=np.int64, unpack=True)
        metrics = sample_metrics(length, every, used, par.features, mappable)
        status = judge_sample(metrics, sample["library_prep"], par.thresholds)
        table.append(
            {k: sample[k] for k in ("sample_id", "study", "condition", "library_prep")}
            | {"qc": overall(status)}
            | {k: f"{v:.4g}" if isinstance(v, float) else v for k, v in metrics.items()}
            | {"problems": ",".join(f"{m}:{s}" for m, s in status.items() if s != "pass") or "none"}
        )
        inside = (length >= lo) & (length <= hi)
        curves[sample["sample_id"]] = (length[inside], used[inside])

    with open(snakemake.output.table, "w", newline="") as fh:
        writer = csv.DictWriter(fh, table[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)

    # ---- summary: every sample if few, otherwise only those with problems
    shown = table if len(table) <= 20 else [r for r in table if r["qc"] != "pass"]
    columns = ["sample_id", "condition", "library_prep", "qc", "mean_coverage", "low_mapq",
               "median_length", "modal_length", "mononucleosome", "very_short", "length_floor", "period",
               "period_amplitude", "period_r2", "problems"]
    cells = [columns] + [[str(r[c]) for c in columns] for r in shown]
    width = [max(len(row[i]) for row in cells) for i in range(len(columns))]
    counts = Counter(r["qc"] for r in table)
    with open(snakemake.output.summary, "w") as fh:
        fh.write(f"FRAGMENT QC: {len(table)} samples; {counts['pass']} pass, "
                 f"{counts['warn']} warn, {counts['fail']} fail\n")
        fh.write(f"Fragments with mapping quality below {par.features['min_mapq']} are not used.\n")
        floors = Counter(r["length_floor"] for r in table)
        fh.write("Length floor (shorter fragments are missing; 0 = none found), samples: "
                 + ", ".join(f"{k} bp: {n}" for k, n in sorted(floors.items())) + "\n\n")
        for row in cells:
            fh.write("  ".join(c.ljust(w) for c, w in zip(row, width)).rstrip() + "\n")

    fragment_lengths(par.samples, curves, snakemake.output.figure)
