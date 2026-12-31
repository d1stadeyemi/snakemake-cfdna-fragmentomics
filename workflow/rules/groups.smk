# =============================================================================
# Stage 7: healthy against breast cancer, followed through each correction, and
# what else separates the samples. Plan: docs/analysis_plan.md
# =============================================================================


rule clinical_table:
    output:
        table=f"{RESOURCES}/clinical/cristiano2019.tsv",
    params:
        url=config["resources"]["clinical_url"],
        sha256=config["resources"]["clinical_sha256"],
        raw=f"{RESOURCES}/clinical/cristiano2019.xlsx",
        fetch=FETCH,
        script=f"{workflow.basedir}/scripts/clinical_table.py",
    log:
        f"{LOGS_RES}/clinical_table.log",
    resources:
        downloads=1,
        runtime=20,
    conda:
        "../envs/clinical.yaml"
    shell:
        "(rm -f {params.raw}.part && bash {params.fetch} '{params.url}' {params.raw} && "
        "echo '{params.sha256}  {params.raw}' | sha256sum -c - && "
        "python {params.script} {params.raw} {output.table}) > {log} 2>&1"


# Every sample is thinned to the number of fragments of the shallowest one.
# Snakemake compares the content of this small file, so remaking the GC table
# does not rerun all samples.
rule common_depth:
    input:
        gc=f"{RESULTS}/gc/gc_bias.tsv",
    output:
        f"{RESULTS}/groups/common_depth.json",
    params:
        samples=COHORT,
    log:
        f"{LOGS}/common_depth.log",
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/common_depth.py"


rule equal_depth:
    input:
        frag=f"{FRAGMENTS}/{{sample}}.frag.tsv.bgz",
        tbi=f"{FRAGMENTS}/{{sample}}.frag.tsv.bgz.tbi",
        bias=f"{RESULTS}/gc/samples/{{sample}}.bias.tsv.gz",
        depth=rules.common_depth.output[0],
        genes=rules.gene_groups.output[0],
        sites=rules.matched_sites.output.sites,
        fasta=GENOME,
        fai=f"{GENOME}.fai",
        mappable=f"{RESOURCES}/regions/mappable.bed",
    output:
        f"{RESULTS}/groups/equal_depth/{{sample}}.json",
    params:
        factors=list(TF_DATASETS),
        contigs=config["scope"]["contigs"],
        window=FEATURES["profiles"],
        gene_centre=FEATURES["gene_starts"]["centre"],
        factor_centre=FEATURES["factor_sites"]["centre"],
        lengths=FEATURES["gc_correction"]["lengths"],
        min_mapq=FEATURES["min_mapq"],
        seed=derive_seed(config["seed"], "subsample"),
        src=SRC,
        code=code_hash("profiles.py", "gc_bias.py", "tables.py"),
    log:
        f"{LOGS}/equal_depth/{{sample}}.log",
    benchmark:
        f"{BENCH}/equal_depth/{{sample}}.tsv"
    resources:
        # The similar factor_profiles jobs took up to 4 minutes and 4.4 GB; this
        # leaves a wide margin, and a retry gets more of both.
        runtime=lambda wc, attempt: attempt * 60,
        mem_mb=lambda wc, attempt: attempt * (
            8000 + int(samples.loc[wc.sample, "expected_fragments"]) * 5 // 1_000_000
        ),
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/equal_depth.py"


rule compare_groups:
    input:
        clinical=rules.clinical_table.output.table,
        genes=rules.gene_summary.output.table,
        factors=rules.factor_summary.output.table,
        gc=f"{RESULTS}/gc/gc_bias.tsv",
        qc=f"{RESULTS}/fragment_qc/qc.tsv",
        curves=expand(f"{RESULTS}/gc/samples/{{s}}.metrics.json", s=COHORT),
        bins=expand(f"{RESULTS}/gc/samples/{{s}}.bins.tsv.gz", s=COHORT),
        lengths=expand(f"{RESULTS}/fragments/{{s}}.lengths.tsv", s=COHORT),
        thinned=expand(f"{RESULTS}/groups/equal_depth/{{s}}.json", s=COHORT),
    output:
        survival=f"{RESULTS}/groups/survival.tsv",
        samples=f"{RESULTS}/groups/samples.tsv",
        components=f"{RESULTS}/groups/components.tsv",
        summary=f"{RESULTS}/groups/summary.txt",
        survival_figure=f"{RESULTS}/groups/survival.png",
        samples_figure=f"{RESULTS}/groups/samples.png",
    params:
        samples=samples.loc[COHORT].to_dict("records"),
        settings=GROUPS,
        factors=FEATURES["transcription_factors"],
        min_mappable=FEATURES["gc_correction"]["min_bin_mappable"],
        seed=derive_seed(config["seed"], "label_permutation"),
        src=SRC,
        code=code_hash("groups.py", "group_figures.py"),
    log:
        f"{LOGS}/compare_groups.log",
    resources:
        mem_mb=8000,
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/compare_groups.py"
