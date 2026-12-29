# =============================================================================
# Stage 1: genome, gene starts, region lists and transcription factor sites.
# Shared by all runs, so they live in resources/ and are fetched once.
# =============================================================================


rule fetch_genome:
    output:
        fasta=GENOME,
        fai=f"{GENOME}.fai",
        check=f"{RESOURCES}/genome/genome.check.tsv",
    params:
        url=config["resources"]["genome_url"],
        gz=f"{RESOURCES}/genome/download.fa.gz",
        table=config["resources"]["checksums"],
        src=SRC,
        fetch=FETCH,
    log:
        f"{LOGS_RES}/fetch_genome.log",
    benchmark:
        f"{BENCH_RES}/fetch_genome.tsv"
    resources:
        downloads=1,
        runtime=120,
    conda:
        "../envs/download.yaml"
    shell:
        "(bash {params.fetch} {params.url} {params.gz} && "
        "PYTHONPATH={params.src} python -m cfdnafrag.checksums genome {params.gz} "
        "--table {params.table} --out {output.check} && "
        "gzip -dc {params.gz} > {output.fasta} && samtools faidx {output.fasta} && "
        "rm {params.gz}) > {log} 2>&1"


rule fetch_genes:
    output:
        gtf=f"{RESOURCES}/genes/genes.gtf.gz",
        check=f"{RESOURCES}/genes/genes.check.tsv",
    params:
        url=config["resources"]["genes_url"],
        table=config["resources"]["checksums"],
        src=SRC,
        fetch=FETCH,
    log:
        f"{LOGS_RES}/fetch_genes.log",
    resources:
        downloads=1,
    conda:
        "../envs/download.yaml"
    shell:
        "(bash {params.fetch} {params.url} {output.gtf} && "
        "PYTHONPATH={params.src} python -m cfdnafrag.checksums genes {output.gtf} "
        "--table {params.table} --out {output.check}) > {log} 2>&1"


rule fetch_region_file:
    output:
        file=f"{RESOURCES}/regions/{{region}}",
        check=f"{RESOURCES}/regions/{{region}}.check.tsv",
    params:
        url=lambda wc: f"{config['resources']['regions_url']}/{REGION_FILES[wc.region]}",
        table=config["resources"]["checksums"],
        src=SRC,
        fetch=FETCH,
    log:
        f"{LOGS_RES}/regions/{{region}}.log",
    wildcard_constraints:
        region="|".join(REGION_FILES),
    resources:
        downloads=1,
        runtime=20,
    conda:
        "../envs/download.yaml"
    shell:
        "(bash {params.fetch} {params.url} {output.file} && "
        "PYTHONPATH={params.src} python -m cfdnafrag.checksums regions/{wildcards.region} "
        "{output.file} --table {params.table} --out {output.check}) > {log} 2>&1"


rule fetch_tf_dataset:
    output:
        bed=f"{RESOURCES}/tf_datasets/{{dataset}}.bed",
        check=f"{RESOURCES}/tf_datasets/{{dataset}}.check.tsv",
    params:
        url=lambda wc: tf_datasets.loc[wc.dataset, "bed_url"],
        table=config["resources"]["checksums"],
        src=SRC,
        fetch=FETCH,
    log:
        f"{LOGS_RES}/tf_datasets/{{dataset}}.log",
    resources:
        downloads=1,
        runtime=20,
    conda:
        "../envs/download.yaml"
    shell:
        "(bash {params.fetch} {params.url} {output.bed} && "
        "PYTHONPATH={params.src} python -m cfdnafrag.checksums tf_datasets/{wildcards.dataset} "
        "{output.bed} --table {params.table} --out {output.check}) > {log} 2>&1"


rule gene_starts:
    input:
        gtf=rules.fetch_genes.output.gtf,
        excluded=f"{RESOURCES}/regions/excluded.bed",
    output:
        bed=f"{RESOURCES}/sites/tss.bed",
    params:
        src=SRC,
    log:
        f"{LOGS_RES}/gene_starts.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/gene_starts.py"


rule tf_sites:
    input:
        beds=lambda wc: [f"{RESOURCES}/tf_datasets/{d}.bed" for d in TF_DATASETS[wc.tf]],
        excluded=f"{RESOURCES}/regions/excluded.bed",
    output:
        bed=f"{RESOURCES}/sites/tf/{{tf}}.bed",
        counts=f"{RESOURCES}/sites/tf/{{tf}}.counts.tsv",
    params:
        expected=lambda wc: tf_datasets.loc[TF_DATASETS[wc.tf], "expected_sites"].astype(int).tolist(),
        cell_group=lambda wc: tf_datasets.loc[TF_DATASETS[wc.tf], "cell_group"].iloc[0],
        min_datasets=config["resources"]["tf_min_datasets"],
        src=SRC,
    log:
        f"{LOGS_RES}/tf_sites/{{tf}}.log",
    benchmark:
        f"{BENCH_RES}/tf_sites/{{tf}}.tsv"
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/tf_sites.py"
