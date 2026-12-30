# =============================================================================
# Stage 3: GC bias per fragment length, correction weights, and a check that
# corrected coverage no longer follows GC content.
# =============================================================================


rule gc_expected:
    input:
        fasta=GENOME,
        fai=f"{GENOME}.fai",
        mappable=f"{RESOURCES}/regions/mappable.bed",
    output:
        f"{RESOURCES}/gc/{SCOPE}.expected.tsv.gz",
    params:
        contigs=config["scope"]["contigs"],
        settings={k: FEATURES["gc_correction"][k] for k in ("lengths", "expected_step")},
        src=SRC,
        code=code_hash("gc_bias.py", "tables.py"),
    log:
        f"{LOGS_RES}/gc_expected.{SCOPE}.log",
    benchmark:
        f"{BENCH_RES}/gc_expected.{SCOPE}.tsv"
    resources:
        runtime=240,
        mem_mb=10000,
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/gc_expected.py"


rule gc_sample:
    input:
        frag=f"{FRAGMENTS}/{{sample}}.frag.tsv.bgz",
        tbi=f"{FRAGMENTS}/{{sample}}.frag.tsv.bgz.tbi",
        expected=rules.gc_expected.output[0],
        fasta=GENOME,
        fai=f"{GENOME}.fai",
        mappable=f"{RESOURCES}/regions/mappable.bed",
    output:
        bias=f"{RESULTS}/gc/samples/{{sample}}.bias.tsv.gz",
        bins=f"{RESULTS}/gc/samples/{{sample}}.bins.tsv.gz",
        metrics=f"{RESULTS}/gc/samples/{{sample}}.metrics.json",
    params:
        contigs=config["scope"]["contigs"],
        settings=FEATURES["gc_correction"],
        min_mapq=FEATURES["min_mapq"],
        bin=FEATURES["count_bin_size"],
        src=SRC,
        code=code_hash("gc_bias.py", "tables.py"),
    log:
        f"{LOGS}/gc_sample/{{sample}}.log",
    benchmark:
        f"{BENCH}/gc_sample/{{sample}}.tsv"
    resources:
        runtime=240,
        # The genome lookup needs about 5 GB; fragments take 4 bytes each.
        mem_mb=lambda wc, attempt: attempt * (
            7000 + int(samples.loc[wc.sample, "expected_fragments"]) * 6 // 1_000_000
        ),
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/gc_sample.py"


rule gc_summary:
    input:
        expand(f"{RESULTS}/gc/samples/{{s}}.metrics.json", s=SAMPLES),
    output:
        table=f"{RESULTS}/gc/gc_bias.tsv",
        summary=f"{RESULTS}/gc/summary.txt",
        figure=f"{RESULTS}/gc/gc_bias.png",
    params:
        samples=samples.to_dict("records"),
        src=SRC,
        code=code_hash("plots.py"),
    log:
        f"{LOGS}/gc_summary.log",
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/gc_summary.py"
