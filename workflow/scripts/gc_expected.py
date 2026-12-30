"""How often each fragment length and GC count can occur in the mappable genome."""
import gzip
import sys

snakemake = snakemake  # noqa: F821  (injected by Snakemake)

with open(snakemake.log[0], "w") as log:
    sys.stdout = sys.stderr = log
    sys.path.insert(0, snakemake.params.src)
    import numpy as np

    from cfdnafrag.gc_bias import Cells, Contig, read_contig, read_fai
    from cfdnafrag.tables import read_regions

    par = snakemake.params
    cells = Cells(*par.settings["lengths"])
    fai = read_fai(snakemake.input.fai)
    regions = read_regions(snakemake.input.mappable, par.contigs)
    counts = np.zeros(cells.n, dtype=np.int64)
    for name in par.contigs:
        contig = Contig.build(read_contig(snakemake.input.fasta, fai[name]), regions[name])
        counts += contig.expected(cells, par.settings["expected_step"])
        print(f"{name}: {(contig.stretch_end > 0).sum()} mappable bases", flush=True)
    with gzip.open(snakemake.output[0], "wt") as fh:
        fh.write("length\tgc_count\tpossible\n")
        np.savetxt(fh, np.column_stack([cells.length, cells.gc_count, counts]), fmt="%d", delimiter="\t")
