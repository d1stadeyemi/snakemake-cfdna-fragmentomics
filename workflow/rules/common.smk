# =============================================================================
# Shared setup: validation of config, features and sample sheet; paths.
# No rules live here.
# =============================================================================
import hashlib
import random
import re
import sys
from pathlib import Path

import pandas as pd
import yaml
from snakemake.utils import validate

REPO = Path(workflow.basedir).parent
SRC = str(REPO / "src")
sys.path.insert(0, SRC)

from cfdnafrag.provenance import code_version
from cfdnafrag.seeds import derive_seed
from cfdnafrag.settings import SettingsError, check_features, check_qc_limits, select_samples

# ---- config and features -----------------------------------------------------
validate(config, schema="../schemas/config.schema.yaml")

with open(config["features"]) as fh:
    FEATURES = yaml.safe_load(fh)
validate(FEATURES, schema="../schemas/features.schema.yaml")

with open(config["qc_limits"]) as fh:
    QC_LIMITS = yaml.safe_load(fh)
validate(QC_LIMITS, schema="../schemas/qc.schema.yaml")

# ---- sample sheet ------------------------------------------------------------
# keep_default_na=False: "NA" and "none" are real values in this sheet.
samples = pd.read_csv(
    config["samples"], sep="\t", dtype=str, comment="#", keep_default_na=False
)
validate(samples, schema="../schemas/samples.schema.yaml")

try:
    check_features(FEATURES)
    check_qc_limits(QC_LIMITS)
    SAMPLES = select_samples(samples["sample_id"], config["sample_subset"])
except SettingsError as err:
    raise WorkflowError(f"Invalid settings: {err}")

unknown = set(config["exclude_from_comparisons"]) - set(samples["sample_id"])
if unknown:
    raise WorkflowError(f"exclude_from_comparisons names unknown samples: {sorted(unknown)}")
samples = samples.set_index("sample_id", drop=False).loc[SAMPLES]
COMPARED = [s for s in SAMPLES if s not in config["exclude_from_comparisons"]]

# ---- samples and pools for nucleosome calling --------------------------------
NUC = FEATURES["nucleosomes"]
POOLS = {
    f"pool_{name}": [s for s in COMPARED if all(samples.loc[s, k] == v for k, v in rule.items())]
    for name, rule in NUC["pools"].items()
}
if POOLS and all(POOLS.values()):
    # Same number of donors in every pool, drawn once with a recorded seed.
    size = min(map(len, POOLS.values()))
    draw = random.Random(derive_seed(config["seed"], "pool_donors"))
    POOLS = {name: sorted(draw.sample(sorted(ids), size)) for name, ids in POOLS.items()}
else:
    POOLS = {}
UNITS = {s: [s] for s in NUC["samples"] if s in SAMPLES} | POOLS

# ---- samples of the comparison between healthy and cancer --------------------
GROUPS = FEATURES["group_comparison"]
COHORT = [s for s in COMPARED if samples.loc[s, "study"] == GROUPS["study"]
          and samples.loc[s, "cancer_type"] in ("none", GROUPS["cancer_type"])]
if samples.loc[COHORT, "condition"].value_counts().reindex(["healthy", "cancer"], fill_value=0).min() < GROUPS["min_group"]:
    COHORT = []  # the small test run holds no such groups

# ---- transcription factor datasets -------------------------------------------
tf_datasets = pd.read_csv(config["resources"]["tf_datasets"], sep="\t", dtype=str)
validate(tf_datasets, schema="../schemas/tf_datasets.schema.yaml")
if tf_datasets["dataset_id"].duplicated().any():
    raise WorkflowError("duplicate dataset_id in the transcription factor datasets")
tf_datasets = tf_datasets.set_index("dataset_id", drop=False)

TF_DATASETS = {}
for tf in FEATURES["transcription_factors"]:
    TF_DATASETS[tf] = tf_datasets.index[tf_datasets["tf"] == tf].tolist()
    if len(TF_DATASETS[tf]) < config["resources"]["tf_min_datasets"]:
        raise WorkflowError(f"{tf} has fewer datasets than resources.tf_min_datasets")
tf_datasets = tf_datasets[tf_datasets["tf"].isin(TF_DATASETS)]

# ---- paths -------------------------------------------------------------------
RUN = config["run_name"]
RESULTS = f"results/{RUN}"
LOGS = f"logs/{RUN}"
BENCH = f"benchmarks/{RUN}"

# Downloads are shared by all runs with the same scope, so they log separately.
RESOURCES = "resources"
LOGS_RES = "logs/resources"
BENCH_RES = "benchmarks/resources"

GENOME = f"{RESOURCES}/genome/genome.fa"
_contigs = config["scope"]["contigs"]
SCOPE = "autosomes" if len(_contigs) == 22 else "_".join(_contigs)
FRAGMENTS = f"{RESOURCES}/fragments/{SCOPE}"
FETCH = f"{workflow.basedir}/scripts/fetch.sh"

# Local name -> name in Griffin's Ref folder.
REGION_FILES = {
    "chrom.sizes": "hg38.standard.chrom.sizes",
    "excluded.bed": "encode_unified_GRCh38_exclusion_list.bed",
    "mappable.bed": "k100_minus_exclusion_lists.mappable_regions.hg38.bed",
}


def code_hash(*modules):
    """Changes with the given cfdnafrag modules. Used as a param, it reruns a
    rule when its analysis code changes, which Snakemake cannot see by itself."""
    text = b"".join((Path(SRC) / "cfdnafrag" / m).read_bytes() for m in modules)
    return hashlib.sha256(text).hexdigest()[:12]


def as_text(values):
    """[100, 150] -> "100,150", for passing lists to awk."""
    return ",".join(map(str, values))


wildcard_constraints:
    sample="|".join(SAMPLES),
    tf="|".join(TF_DATASETS),
    unit="|".join(UNITS) or "none",
    dataset="|".join(re.escape(d) for d in tf_datasets.index),


# ---- final outputs of each stage, collected by rule all ----------------------
def run_info_outputs():
    return [f"{RESULTS}/run_info/run_info.json", f"{RESULTS}/run_info/samples.tsv"]


def inventory_outputs():
    names = ["files.tsv", "samples.tsv", "sites.tsv", "checksums.tsv", "summary.txt"]
    return [f"{RESULTS}/inventory/{n}" for n in names]


def fragment_qc_outputs():
    return [f"{RESULTS}/fragment_qc/{n}" for n in ["qc.tsv", "summary.txt", "fragment_lengths.png"]]


def gc_outputs():
    return [f"{RESULTS}/gc/{n}" for n in ["gc_bias.tsv", "summary.txt", "gc_bias.png"]]


def pool_members(unit):
    """All samples of all pools if unit is a pool: the depth of every pool is
    needed to bring them to the same level."""
    return [s for ids in POOLS.values() for s in ids] if unit in POOLS else []


def nucleosome_outputs():
    names = ["nucleosomes.tsv", "summary.txt", "nucleosomes.png"]
    return [f"{RESULTS}/nucleosomes/{n}" for n in names] if UNITS else []


def gene_start_outputs():
    return [f"{RESULTS}/gene_starts/{n}" for n in ["gene_starts.tsv", "summary.txt", "gene_starts.png"]]


def factor_site_outputs():
    return [f"{RESULTS}/factor_sites/{n}" for n in ["factor_sites.tsv", "summary.txt", "factor_sites.png"]]


def group_outputs():
    names = ["survival.tsv", "samples.tsv", "summary.txt", "survival.png", "samples.png"]
    return [f"{RESULTS}/groups/{n}" for n in names] if COHORT else []
