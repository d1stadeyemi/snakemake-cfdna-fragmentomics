# =============================================================================
# Shared setup: validation of config, features and sample sheet; paths.
# No rules live here.
# =============================================================================
import sys
from pathlib import Path

import pandas as pd
import yaml
from snakemake.utils import validate

REPO = Path(workflow.basedir).parent
SRC = str(REPO / "src")
sys.path.insert(0, SRC)

from cfdnafrag.provenance import code_version
from cfdnafrag.settings import SettingsError, check_features, select_samples

# ---- config and features -----------------------------------------------------
validate(config, schema="../schemas/config.schema.yaml")

with open(config["features"]) as fh:
    FEATURES = yaml.safe_load(fh)
validate(FEATURES, schema="../schemas/features.schema.yaml")

# ---- sample sheet ------------------------------------------------------------
# keep_default_na=False: "NA" and "none" are real values in this sheet.
samples = pd.read_csv(
    config["samples"], sep="\t", dtype=str, comment="#", keep_default_na=False
)
validate(samples, schema="../schemas/samples.schema.yaml")

try:
    check_features(FEATURES)
    SAMPLES = select_samples(samples["sample_id"], config["sample_subset"])
except SettingsError as err:
    raise WorkflowError(f"Invalid settings: {err}")

samples = samples.set_index("sample_id", drop=False).loc[SAMPLES]

# ---- paths -------------------------------------------------------------------
RUN = config["run_name"]
RESULTS = f"results/{RUN}"
LOGS = f"logs/{RUN}"
BENCH = f"benchmarks/{RUN}"


wildcard_constraints:
    sample="|".join(SAMPLES),


# ---- final outputs of each stage, collected by rule all ----------------------
def run_info_outputs():
    return [f"{RESULTS}/run_info/run_info.json", f"{RESULTS}/run_info/samples.tsv"]
