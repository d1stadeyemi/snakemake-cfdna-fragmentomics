# =============================================================================
# Stage 5: coverage at gene starts by expression in blood, and how much of the
# difference between active and silent genes survives GC correction and
# comparison between genes of equal GC content.
# =============================================================================


rule fetch_expression:
    output:
        gct=f"{RESOURCES}/genes/expression.gct.gz",
        check=f"{RESOURCES}/genes/expression.check.tsv",
    params:
        url=config["resources"]["expression_url"],
        md5=config["resources"]["expression_md5"],
        table=config["resources"]["checksums"],
        src=SRC,
        fetch=FETCH,
    log:
        f"{LOGS_RES}/fetch_expression.log",
    resources:
        downloads=1,
        runtime=20,
    conda:
        "../envs/download.yaml"
    shell:
        "(bash {params.fetch} {params.url} {output.gct} && "
        "echo '{params.md5}  {output.gct}' | md5sum -c - && "
        "PYTHONPATH={params.src} python -m cfdnafrag.checksums expression {output.gct} "
        "--table {params.table} --out {output.check}) > {log} 2>&1"


rule gene_groups:
    input:
        tss=f"{RESOURCES}/sites/tss.bed",
        expression=rules.fetch_expression.output.gct,
        fasta=GENOME,
        fai=f"{GENOME}.fai",
        mappable=f"{RESOURCES}/regions/mappable.bed",
    output:
        f"{RESULTS}/gene_starts/genes.tsv",
    params:
        contigs=config["scope"]["contigs"],
        window=FEATURES["profiles"],
        settings=FEATURES["gene_starts"],
        src=SRC,
        code=code_hash("profiles.py"),
    log:
        f"{LOGS}/gene_groups.log",
    resources:
        mem_mb=8000,
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/gene_groups.py"


rule gene_profiles:
    input:
        frag=f"{FRAGMENTS}/{{sample}}.frag.tsv.bgz",
        tbi=f"{FRAGMENTS}/{{sample}}.frag.tsv.bgz.tbi",
        bias=f"{RESULTS}/gc/samples/{{sample}}.bias.tsv.gz",
        genes=rules.gene_groups.output[0],
        fasta=GENOME,
        fai=f"{GENOME}.fai",
        mappable=f"{RESOURCES}/regions/mappable.bed",
    output:
        profiles=f"{RESULTS}/gene_starts/samples/{{sample}}.profiles.npz",
        genes=f"{RESULTS}/gene_starts/samples/{{sample}}.genes.tsv.gz",
        metrics=f"{RESULTS}/gene_starts/samples/{{sample}}.metrics.json",
    params:
        contigs=config["scope"]["contigs"],
        window=FEATURES["profiles"],
        settings=FEATURES["gene_starts"],
        lengths=FEATURES["gc_correction"]["lengths"],
        min_mapq=FEATURES["min_mapq"],
        seeds={s: derive_seed(config["seed"], s) for s in ("bootstrap", "profile_permutation")},
        src=SRC,
        code=code_hash("profiles.py", "gc_bias.py", "tables.py"),
    log:
        f"{LOGS}/gene_profiles/{{sample}}.log",
    benchmark:
        f"{BENCH}/gene_profiles/{{sample}}.tsv"
    resources:
        runtime=240,
        # About 8 GB for the largest chromosome, plus 8 bytes per fragment on
        # it (chr1 holds about 8% of all fragments; twice that while joining).
        mem_mb=lambda wc, attempt: attempt * (
            9000 + int(samples.loc[wc.sample, "expected_fragments"]) * 3 // 1_000_000
        ),
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/gene_profiles.py"


rule gene_summary:
    input:
        metrics=expand(f"{RESULTS}/gene_starts/samples/{{s}}.metrics.json", s=SAMPLES),
        profiles=expand(f"{RESULTS}/gene_starts/samples/{{s}}.profiles.npz", s=SAMPLES),
        genes=rules.gene_groups.output[0],
    output:
        table=f"{RESULTS}/gene_starts/gene_starts.tsv",
        summary=f"{RESULTS}/gene_starts/summary.txt",
        figure=f"{RESULTS}/gene_starts/gene_starts.png",
    params:
        samples=samples.to_dict("records"),
        excluded=sorted(config["exclude_from_comparisons"]),
        src=SRC,
        code=code_hash("plots.py"),
    log:
        f"{LOGS}/gene_summary.log",
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/gene_summary.py"
