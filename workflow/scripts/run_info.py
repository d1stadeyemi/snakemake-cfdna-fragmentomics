"""Write run_info.json and the sample table used. Called by rule run_info."""
import csv
import json
import platform
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    from cfdnafrag import __version__
    from cfdnafrag.seeds import all_seeds

    p = snakemake.params
    rows = [dict(r) for r in p.samples]
    info = {
        "run_name": p.config["run_name"],
        "code_version": p.code_version,
        "versions": {
            "cfdnafrag": __version__,
            "snakemake": p.snakemake_version,
            "python": platform.python_version(),
        },
        "samples": [r["sample_id"] for r in rows],
        "seeds": all_seeds(p.config["seed"]),
        "config": p.config,
        "features": p.features,
    }
    with open(snakemake.output.json, "w") as fh:
        json.dump(info, fh, indent=2)
        fh.write("\n")

    with open(snakemake.output.samples, "w", newline="") as fh:
        writer = csv.DictWriter(fh, rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print(f"run {info['run_name']}, code {info['code_version']}")
    print(f"{len(rows)} samples: {', '.join(info['samples'])}")
