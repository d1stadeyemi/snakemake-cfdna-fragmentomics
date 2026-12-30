# =============================================================================
# Stage 0: record exactly what this run was asked to do, so every results
# folder carries its own provenance.
# =============================================================================


rule run_info:
    output:
        json=f"{RESULTS}/run_info/run_info.json",
        samples=f"{RESULTS}/run_info/samples.tsv",
    params:
        # These are params, not inputs, so that any change in their content
        # (including a new commit) reruns this rule and nothing else.
        config=config,
        features=FEATURES,
        samples=samples.to_dict("records"),
        code_version=code_version(REPO),
        snakemake_version=snakemake.__version__,
        src=SRC,
        code=code_hash("seeds.py"),
    log:
        f"{LOGS}/run_info.log",
    benchmark:
        f"{BENCH}/run_info.tsv"
    threads: config["threads"]["default"]
    resources:
        runtime=10,
        mem_mb=1000,
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/run_info.py"
