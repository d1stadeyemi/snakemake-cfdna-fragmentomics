# =============================================================================
# Stage 1: fragment coordinates of every sample, in one checked format.
#   fetch: region   only the chromosomes in scope are read from the remote file
#   fetch: whole    the whole file is downloaded, checked, and then removed
# =============================================================================
if config["scope"]["fetch"] == "whole":

    rule download_fragments:
        output:
            temp(f"{FRAGMENTS}/{{sample}}.raw.tsv.bgz"),
        params:
            url=lambda wc: samples.loc[wc.sample, "source_url"],
            size=lambda wc: samples.loc[wc.sample, "file_bytes"],
            fetch=FETCH,
        log:
            f"{LOGS_RES}/fragments/{SCOPE}/{{sample}}.download.log",
        benchmark:
            f"{BENCH_RES}/fragments/{SCOPE}/{{sample}}.download.tsv"
        resources:
            downloads=1,
            runtime=240,
        conda:
            "../envs/download.yaml"
        shell:
            "bash {params.fetch} {params.url} {output} {params.size} > {log} 2>&1"


rule fragments:
    input:
        raw=f"{FRAGMENTS}/{{sample}}.raw.tsv.bgz" if config["scope"]["fetch"] == "whole" else [],
        sizes=f"{RESOURCES}/regions/chrom.sizes",
    output:
        frag=f"{FRAGMENTS}/{{sample}}.frag.tsv.bgz",
        tbi=f"{FRAGMENTS}/{{sample}}.frag.tsv.bgz.tbi",
        stats=f"{FRAGMENTS}/{{sample}}.stats.tsv",
        check=f"{FRAGMENTS}/{{sample}}.check.tsv",
    params:
        mode=config["scope"]["fetch"],
        source=lambda wc, input: input.raw or samples.loc[wc.sample, "source_url"],
        contigs=",".join(config["scope"]["contigs"]),
        name=lambda wc: f"fragments/{SCOPE}/{wc.sample}",
        table=config["resources"]["checksums"],
        src=SRC,
        script=f"{workflow.basedir}/scripts/fetch_fragments.sh",
    log:
        f"{LOGS_RES}/fragments/{SCOPE}/{{sample}}.log",
    benchmark:
        f"{BENCH_RES}/fragments/{SCOPE}/{{sample}}.tsv"
    threads: config["threads"]["compress"]
    resources:
        downloads=0 if config["scope"]["fetch"] == "whole" else 1,
        runtime=240,
    conda:
        "../envs/download.yaml"
    shell:
        # The checksum is of the uncompressed content, so it does not depend on
        # the compression library; reading it back also tests the file.
        "(bash {params.script} {params.mode} {params.source} {params.contigs} {input.sizes} "
        "{output.frag} {output.stats} {threads} && "
        "bgzip -dc -@ {threads} {output.frag} | "
        "PYTHONPATH={params.src} python -m cfdnafrag.checksums {params.name} - "
        "--table {params.table} --out {output.check}) > {log} 2>&1"
