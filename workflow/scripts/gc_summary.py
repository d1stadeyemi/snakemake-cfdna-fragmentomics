"""Table, text summary and figure of the GC bias of all samples."""
import json
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np
    import pandas as pd

    from cfdnafrag.plots import gc_bias

    info = pd.DataFrame(list(snakemake.params.samples))[["sample_id", "study", "condition", "library_prep"]]
    records = []
    for path in snakemake.input:
        with open(path) as fh:
            records.append(json.load(fh))
    curves = {r["sample_id"]: np.array([np.nan if v is None else v for v in r.pop("curve")]) for r in records}
    table = info.merge(pd.DataFrame(records), on="sample_id", validate="one_to_one")
    table.to_csv(snakemake.output.table, sep="\t", index=False, float_format="%.4g")

    columns = ["sample_id", "condition", "library_prep", "bias_strength", "gc60_vs_gc40", "capped",
               "gc_explains_raw", "gc_explains_corrected", "bin_cv_raw", "bin_cv_corrected"]
    show = {"index": False, "float_format": lambda v: f"{v:.3f}"}
    numbers = columns[3:]
    with open(snakemake.output.summary, "w") as fh:
        fh.write(f"GC BIAS: {len(table)} samples\n"
                 "bias_strength: typical fold change caused by GC (1 = none)\n"
                 "gc60_vs_gc40: coverage of 60% GC fragments relative to 40% GC (1 = none)\n"
                 "gc_explains: share of the coverage variation between bins that follows GC\n\n")
        if len(table) <= 20:
            fh.write(table[columns].to_string(**show) + "\n")
        else:
            groups = table.groupby(["study", "library_prep", "condition"])
            fh.write("Medians per group\n")
            medians = groups[numbers].median()
            medians.insert(0, "samples", groups.size())
            fh.write(medians.reset_index().to_string(**show) + "\n\nTen strongest biases\n")
            fh.write(table.nlargest(10, "bias_strength")[columns].to_string(**show) + "\n")

    gc_bias(table.to_dict("records"), curves, snakemake.output.figure)
