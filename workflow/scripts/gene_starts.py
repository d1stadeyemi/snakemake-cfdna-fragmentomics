"""One transcription start site per protein-coding gene, outside excluded regions."""
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    from cfdnafrag.sites import Regions, read_tss, write_bed

    excluded = Regions.from_bed(snakemake.input.excluded)
    sites = list(read_tss(snakemake.input.gtf))
    kept = write_bed((s for s in sites if (s.chrom, s.pos) not in excluded), snakemake.output.bed)
    print(f"{len(sites)} autosomal protein-coding genes, {kept} outside excluded regions")
