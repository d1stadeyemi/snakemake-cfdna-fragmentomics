# =============================================================================
# Stage 2: fragment lengths, short and long fragments per bin, quality table.
# =============================================================================


rule fragment_tables:
    input:
        frag=f"{FRAGMENTS}/{{sample}}.frag.tsv.bgz",
        sizes=f"{RESOURCES}/regions/chrom.sizes",
    output:
        lengths=f"{RESULTS}/fragments/{{sample}}.lengths.tsv",
        bins=f"{RESULTS}/fragments/{{sample}}.bins.tsv.gz",
    params:
        min_mapq=FEATURES["min_mapq"],
        bin=FEATURES["count_bin_size"],
        analysed=as_text(FEATURES["fragment_length"]["analysed"]),
        short=as_text(FEATURES["short_long_ratio"]["short"]),
        long=as_text(FEATURES["short_long_ratio"]["long"]),
        contigs=as_text(config["scope"]["contigs"]),
        bins=f"{RESULTS}/fragments/{{sample}}.bins.tsv",
        script=f"{workflow.basedir}/scripts/fragment_tables.awk",
    log:
        f"{LOGS}/fragment_tables/{{sample}}.log",
    benchmark:
        f"{BENCH}/fragment_tables/{{sample}}.tsv"
    threads: 2
    resources:
        runtime=180,
        mem_mb=2000,
    conda:
        "../envs/download.yaml"
    shell:
        "(bgzip -dc {input.frag} | LC_ALL=C awk -v min_mapq={params.min_mapq} "
        "-v bin={params.bin} -v analysed={params.analysed} -v short={params.short} "
        "-v long={params.long} -v contigs={params.contigs} -v sizes={input.sizes} "
        "-v lengths_out={output.lengths} -v bins_out={params.bins} -f {params.script} && "
        "gzip -nf {params.bins}) > {log} 2>&1"


rule fragment_qc:
    input:
        lengths=expand(f"{RESULTS}/fragments/{{s}}.lengths.tsv", s=SAMPLES),
        bins=expand(f"{RESULTS}/fragments/{{s}}.bins.tsv.gz", s=SAMPLES),
        mappable=f"{RESOURCES}/regions/mappable.bed",
    output:
        table=f"{RESULTS}/fragment_qc/qc.tsv",
        summary=f"{RESULTS}/fragment_qc/summary.txt",
        figure=f"{RESULTS}/fragment_qc/fragment_lengths.png",
    params:
        samples=samples.to_dict("records"),
        contigs=config["scope"]["contigs"],
        features=FEATURES,
        thresholds=QC_LIMITS,
        code=code_hash("qc.py", "plots.py"),
        src=SRC,
    log:
        f"{LOGS}/fragment_qc.log",
    resources:
        runtime=30,
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/fragment_qc.py"
