# =============================================================================
# Stage 4: nucleosome positions from the windowed protection score, for deep
# samples and for equally deep pools of shallow ones, each with a control in
# which every fragment is moved by a random distance.
# =============================================================================


rule phasing_sites:
    input:
        ctcf=f"{RESOURCES}/sites/tf/CTCF.bed",
        mappable=f"{RESOURCES}/regions/mappable.bed",
        excluded=f"{RESOURCES}/regions/excluded.bed",
        sizes=f"{RESOURCES}/regions/chrom.sizes",
    output:
        f"{RESULTS}/nucleosomes/phasing_sites.bed",
    params:
        contigs=config["scope"]["contigs"],
        min_datasets=NUC["ctcf_min_datasets"],
        flank=NUC["flank"],
        seed=derive_seed(config["seed"], "random_sites"),
        src=SRC,
    log:
        f"{LOGS}/phasing_sites.log",
    resources:
        mem_mb=8000,
    conda:
        "../envs/nucleosomes.yaml"
    script:
        "../scripts/phasing_sites.py"


rule nucleosomes:
    input:
        frag=lambda wc: [f"{FRAGMENTS}/{s}.frag.tsv.bgz" for s in UNITS[wc.unit]],
        tbi=lambda wc: [f"{FRAGMENTS}/{s}.frag.tsv.bgz.tbi" for s in UNITS[wc.unit]],
        lengths=lambda wc: [f"{RESULTS}/fragments/{s}.lengths.tsv" for s in pool_members(wc.unit)],
        sites=rules.phasing_sites.output[0],
        mappable=f"{RESOURCES}/regions/mappable.bed",
        excluded=f"{RESOURCES}/regions/excluded.bed",
        sizes=f"{RESOURCES}/regions/chrom.sizes",
    output:
        calls=f"{RESULTS}/nucleosomes/units/{{unit}}.calls.tsv.gz",
        profiles=f"{RESULTS}/nucleosomes/units/{{unit}}.profiles.npz",
        metrics=f"{RESULTS}/nucleosomes/units/{{unit}}.metrics.json",
    params:
        members=lambda wc: UNITS[wc.unit],
        pools=lambda wc: POOLS if wc.unit in POOLS else {},
        lengths=lambda wc: {s: f"{RESULTS}/fragments/{s}.lengths.tsv" for s in pool_members(wc.unit)},
        contigs=config["scope"]["contigs"],
        wps=FEATURES["wps"]["long"],
        flank=NUC["flank"],
        shift=NUC["shift"],
        min_mapq=FEATURES["min_mapq"],
        seeds={s: derive_seed(config["seed"], s) for s in ("fragment_shift", "subsample")},
        src=SRC,
        code=code_hash("nucleosomes.py", "tables.py"),
    log:
        f"{LOGS}/nucleosomes/{{unit}}.log",
    benchmark:
        f"{BENCH}/nucleosomes/{{unit}}.tsv"
    resources:
        runtime=720,
        mem_mb=lambda wc, attempt: attempt * 12000,
    conda:
        "../envs/nucleosomes.yaml"
    script:
        "../scripts/nucleosomes.py"


rule nucleosome_summary:
    input:
        metrics=expand(f"{RESULTS}/nucleosomes/units/{{u}}.metrics.json", u=UNITS),
        profiles=expand(f"{RESULTS}/nucleosomes/units/{{u}}.profiles.npz", u=UNITS),
    output:
        table=f"{RESULTS}/nucleosomes/nucleosomes.tsv",
        summary=f"{RESULTS}/nucleosomes/summary.txt",
        figure=f"{RESULTS}/nucleosomes/nucleosomes.png",
    params:
        src=SRC,
        code=code_hash("plots.py"),
    log:
        f"{LOGS}/nucleosome_summary.log",
    conda:
        "../envs/analysis.yaml"
    script:
        "../scripts/nucleosome_summary.py"
