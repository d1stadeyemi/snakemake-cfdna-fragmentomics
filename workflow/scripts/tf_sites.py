"""Merge the UniBind datasets of one factor and keep reproducible sites."""
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    from cfdnafrag.sites import Regions, merge_datasets, read_motif_bed, write_bed

    tf = snakemake.wildcards.tf
    datasets, differing = [], 0
    for path, expected in zip(snakemake.input.beds, snakemake.params.expected, strict=True):
        rows = read_motif_bed(path)
        if len(rows) != expected:
            differing += 1
            print(f"WARNING: {path} has {len(rows)} sites; UniBind reports {expected}")
        datasets.append(rows)

    excluded = Regions.from_bed(snakemake.input.excluded)
    merged = merge_datasets(datasets, tf)
    reproducible = [s for s in merged if s.support >= snakemake.params.min_datasets]
    kept = write_bed(
        (s for s in reproducible if (s.chrom, s.pos) not in excluded), snakemake.output.bed
    )
    row = {
        "tf": tf, "cell_group": snakemake.params.cell_group, "datasets": len(datasets),
        "datasets_with_other_count": differing, "sites_any_dataset": len(merged),
        "sites_reproducible": len(reproducible), "sites_kept": kept,
    }
    with open(snakemake.output.counts, "w") as fh:
        fh.write("\t".join(row) + "\n" + "\t".join(map(str, row.values())) + "\n")
    print(row)
