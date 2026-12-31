"""Number of fragments of the shallowest sample in the comparison."""
import json
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    import pandas as pd

    used = pd.read_csv(snakemake.input.gc, sep="\t").set_index("sample_id").loc[snakemake.params.samples, "fragments_used"]
    print(used.sort_values().head(10))
    with open(snakemake.output[0], "w") as fh:
        json.dump({"fragments": int(used.min())}, fh)
