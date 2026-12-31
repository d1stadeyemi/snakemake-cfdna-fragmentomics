# =============================================================================
# Stage 6: coverage at transcription factor sites, and how much of the dip goes
# beyond that of background sites with equal GC content.
# =============================================================================


rule matched_sites:
    input:
        factors=expand(f"{RESOURCES}/sites/tf/{{tf}}.bed", tf=TF_DATASETS),
        tss=f"{RESOURCES}/sites/tss.bed",
        fasta=GENOME,
        fai=f"{GENOME}.fai",
        mappable=f"{RESOURCES}/regions/mappable.bed",
        excluded=f"{RESOURCES}/regions/excluded.bed",
    output:
        sites=f"{RESULTS}/factor_sites/sites.tsv.gz",
        counts=f"{RESULTS}/factor_sites/site_counts.tsv",
        usable=f"{RESULTS}/factor_sites/usable.npz",
    params:
        factors=list(TF_DATASETS),
        contigs=config["scope"]["contigs"],
        window=FEATURES["profiles"],
        settings=FEATURES["factor_sites"],
        seed=derive_seed(config["seed"], "matched_background"),
        src=SRC,
        code=code_hash("factors.py", "profiles.py", "gc_bias.py"),
    log:
        f"{LOGS}/matched_sites.log",
    benchmark:
        f"{BENCH}/matched_sites.tsv"
    resources:
        runtime=120,
        mem_mb=lambda wc, attempt: attempt * 16000,
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/matched_sites.py"


rule factor_profiles:
    input:
        frag=f"{FRAGMENTS}/{{sample}}.frag.tsv.bgz",
        tbi=f"{FRAGMENTS}/{{sample}}.frag.tsv.bgz.tbi",
        bias=f"{RESULTS}/gc/samples/{{sample}}.bias.tsv.gz",
        sites=rules.matched_sites.output.sites,
        usable=rules.matched_sites.output.usable,
        fasta=GENOME,
        fai=f"{GENOME}.fai",
        mappable=f"{RESOURCES}/regions/mappable.bed",
    output:
        profiles=f"{RESULTS}/factor_sites/samples/{{sample}}.profiles.npz",
        metrics=f"{RESULTS}/factor_sites/samples/{{sample}}.metrics.tsv",
    params:
        factors=list(TF_DATASETS),
        contigs=config["scope"]["contigs"],
        window=FEATURES["profiles"],
        settings=FEATURES["factor_sites"],
        lengths=FEATURES["gc_correction"]["lengths"],
        min_mapq=FEATURES["min_mapq"],
        seed=derive_seed(config["seed"], "bootstrap"),
        src=SRC,
        code=code_hash("factors.py", "profiles.py", "gc_bias.py", "tables.py"),
    log:
        f"{LOGS}/factor_profiles/{{sample}}.log",
    benchmark:
        f"{BENCH}/factor_profiles/{{sample}}.tsv"
    resources:
        runtime=240,
        # As for gene_profiles, plus the windows of all sites.
        mem_mb=lambda wc, attempt: attempt * (
            13000 + int(samples.loc[wc.sample, "expected_fragments"]) * 3 // 1_000_000
        ),
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/factor_profiles.py"


rule factor_summary:
    input:
        metrics=expand(f"{RESULTS}/factor_sites/samples/{{s}}.metrics.tsv", s=SAMPLES),
        profiles=expand(f"{RESULTS}/factor_sites/samples/{{s}}.profiles.npz", s=SAMPLES),
        counts=rules.matched_sites.output.counts,
    output:
        table=f"{RESULTS}/factor_sites/factor_sites.tsv",
        summary=f"{RESULTS}/factor_sites/summary.txt",
        figure=f"{RESULTS}/factor_sites/factor_sites.png",
    params:
        samples=samples.to_dict("records"),
        excluded=sorted(config["exclude_from_comparisons"]),
        settings=FEATURES["factor_sites"],
        src=SRC,
        code=code_hash("factors.py", "factor_figure.py"),
    log:
        f"{LOGS}/factor_summary.log",
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/factor_summary.py"
