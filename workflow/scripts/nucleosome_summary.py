"""Table, text summary and figure of the nucleosome analysis."""
import json
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np
    import pandas as pd

    from cfdnafrag.plots import nucleosomes

    metrics = [json.load(open(p)) for p in snakemake.input.metrics]
    table = pd.DataFrame(metrics)
    table.to_csv(snakemake.output.table, sep="\t", index=False, float_format="%.4g")
    with open(snakemake.output.summary, "w") as fh:
        fh.write(f"NUCLEOSOMES: {len(table)} samples or pools\n"
                 "shifted: the same analysis after moving every fragment by a random distance\n"
                 "spacing: most common distance between neighbouring calls (bp)\n"
                 "calls_beyond_control: share of calls scoring above 95% of shifted calls (chance: 0.05)\n"
                 "wave: height of the regular pattern beside sites, per 1x of depth\n\n")
        fh.write(table.to_string(index=False, float_format=lambda v: f"{v:.3f}") + "\n")
    data = {m["unit"]: dict(np.load(p)) for m, p in zip(metrics, snakemake.input.profiles, strict=True)}
    nucleosomes(metrics, data, snakemake.output.figure)
