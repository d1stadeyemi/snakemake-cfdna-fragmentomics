# =============================================================================
# Stage 1: one place to review everything that was downloaded.
# =============================================================================


rule inventory:
    input:
        fragment_checks=expand(f"{FRAGMENTS}/{{s}}.check.tsv", s=SAMPLES),
        stats=expand(f"{FRAGMENTS}/{{s}}.stats.tsv", s=SAMPLES),
        genome=f"{RESOURCES}/genome/genome.check.tsv",
        genes=f"{RESOURCES}/genes/genes.check.tsv",
        expression=f"{RESOURCES}/genes/expression.check.tsv",
        regions=expand(f"{RESOURCES}/regions/{{r}}.check.tsv", r=REGION_FILES),
        tf_checks=expand(f"{RESOURCES}/tf_datasets/{{d}}.check.tsv", d=tf_datasets.index),
        tf_counts=expand(f"{RESOURCES}/sites/tf/{{tf}}.counts.tsv", tf=TF_DATASETS),
        tf_beds=expand(f"{RESOURCES}/sites/tf/{{tf}}.bed", tf=TF_DATASETS),
        tss=f"{RESOURCES}/sites/tss.bed",
    output:
        files=f"{RESULTS}/inventory/files.tsv",
        samples=f"{RESULTS}/inventory/samples.tsv",
        sites=f"{RESULTS}/inventory/sites.tsv",
        checksums=f"{RESULTS}/inventory/checksums.tsv",
        summary=f"{RESULTS}/inventory/summary.txt",
    params:
        samples=samples.to_dict("records"),
        contigs=config["scope"]["contigs"],
        whole=config["scope"]["fetch"] == "whole",
        limits=config["sample_checks"],
        table=config["resources"]["checksums"],
        src=SRC,
    log:
        f"{LOGS}/inventory.log",
    resources:
        runtime=20,
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/inventory.py"
