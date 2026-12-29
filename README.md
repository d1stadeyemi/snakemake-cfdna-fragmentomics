# Chromatin state and transcription factor activity from cell-free DNA

**Question.** Can chromatin state and transcription factor activity be recovered
from the way cell-free DNA in blood plasma is fragmented, and how much of the
apparent signal survives correction for technical confounders?

When a cell dies, DNA wrapped around nucleosomes is protected from digestion.
The fragments that reach plasma therefore carry a record of where nucleosomes
sat in the cell they came from. The same regions that are most informative, such
as promoters and transcription factor binding sites, are rich in G and C bases,
and sequencing is biased by GC content. This project separates the two effects.

This is a reanalysis and methods evaluation on public data, not a new method.
The repository currently contains the workflow skeleton: configuration,
validation, provenance and tests. It has no biological results yet.

## Run it

Requirements: Linux, `curl`, and conda (installed automatically if missing).

```bash
./run.sh check             # unit tests and config checks
./run.sh test              # small test run on this machine
```

On a SLURM cluster:

```bash
cp hpc.env.example hpc.env # then enter your own account, partition and QOS
./run.sh test --submit
./run.sh full --submit
```

Any other argument goes to Snakemake, for example `./run.sh test -n` for a dry run.

## Layout

| Path | Contents |
|---|---|
| `config/` | run settings, sample sheet, feature definitions |
| `workflow/` | Snakemake rules, environments, scripts and validation schemas |
| `src/cfdnafrag/` | Python package with the analysis code |
| `tests/` | tests |
| `results/<run>/run_info/` | code version, settings, samples and seeds of each run |

Misspelled or unknown settings stop the run with a message naming the key.

## Data

Samples come from Snyder et al. 2016 (GEO GSE71378), as fragment coordinate files
from FinaleDB (Zheng et al. 2020) on GRCh38. The files are downloaded from their
source and are not redistributed here.

## References

- Snyder MW et al. Cell-free DNA comprises an in vivo nucleosome footprint that
  informs its tissues-of-origin. Cell, 2016. doi:10.1016/j.cell.2015.11.050
- Zheng H, Zhu MS, Liu Y. FinaleDB: a browser and database of cell-free DNA
  fragmentation patterns. Bioinformatics, 2020. doi:10.1093/bioinformatics/btaa999
- Cristiano S et al. Genome-wide cell-free DNA fragmentation in patients with
  cancer. Nature, 2019. doi:10.1038/s41586-019-1272-6

## License

MIT, see `LICENSE`. The data keep the terms of their sources.
