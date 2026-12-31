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
The repository currently downloads and checks all data and measures fragment
quality, GC bias, nucleosome positions, and coverage at gene starts and at
transcription factor binding sites. It then compares healthy and breast cancer
samples and follows every difference through each correction.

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
| `results/<run>/fragment_qc/` | quality table with pass, warn or fail, and the fragment length figure |
| `results/<run>/gc/` | GC bias per sample, correction weights, and coverage before and after correction |
| `results/<run>/nucleosomes/` | nucleosome calls, their spacing, and profiles at CTCF sites, with controls |
| `results/<run>/gene_starts/` | coverage at gene starts by expression, and what survives GC control |
| `results/<run>/factor_sites/` | coverage at transcription factor sites, compared with background sites of equal GC |
| `results/<run>/groups/` | healthy against breast cancer at every correction step, and what else separates samples (full run only) |
| `docs/analysis_plan.md` | rules of that comparison, fixed before it was made, with later changes |
| `results/<run>/inventory/` | downloaded files, sample flags and site counts; start with `summary.txt` |

Misspelled or unknown settings stop the run with a message naming the key.

## Data

| Data | Source |
|---|---|
| Plasma fragments, deeply sequenced samples | Snyder et al. 2016 (GEO GSE71378), through FinaleDB |
| Plasma fragments, breast cancer and healthy cohort | Cristiano et al. 2019, through FinaleDB |
| Sex, age and sample type of each donor | supplementary tables of Cristiano et al. 2019 |
| Genome | GRCh38 analysis set without ALT contigs, NCBI |
| Gene starts | GENCODE 50, one canonical start per protein-coding gene |
| Gene expression in blood | GTEx v10, median TPM of whole blood |
| Transcription factor sites | UniBind, from ChIP-seq in matching cell types (`config/tf_datasets.tsv`) |
| Excluded and mappable regions | lists distributed with Griffin (Doebley et al. 2022) |

FinaleDB (Zheng et al. 2020) provides fragment coordinates without sequences, so
no controlled-access data are needed. Nothing is redistributed here.
`./run.sh samples` rebuilds the sample sheet from FinaleDB.

**Checks.** Each fragment file must be sorted, fit the GRCh38 chromosome lengths
and reach the end of every chromosome. Downloads must match the checksums in
`config/checksums.tsv` where one is recorded. A sample is flagged when its
fragment counts on the two genome builds disagree, or when its library chemistry
is unknown. Library chemistry matters because, among the deeply sequenced
samples, all five cancers are single-stranded libraries while two of the
healthy samples are double-stranded.

**Fragment quality.** FinaleDB files still contain fragments with low mapping
quality, which may belong elsewhere in the genome. Every analysis uses only
fragments with mapping quality of at least 30. Samples are judged against the
limits in `config/qc.yaml`, which differ between the two library types.
Duplication cannot be measured, because FinaleDB removed duplicates. Many files
hold almost no fragments shorter than the sequencing read. The quality table
reports this length floor, and samples are compared only above it.

**GC correction.** Amplification copies DNA unevenly depending on its share of G
and C bases. For each fragment length, the pipeline compares how often every GC
content occurs in a sample with how often it could occur in the mappable genome,
and weights each fragment by the inverse of that ratio. This is the approach of
Griffin, written here for fragment files; it is not a new method.

**Nucleosome positions.** The windowed protection score and the peak calling
rules follow Snyder et al. 2016. Peak callers find regular spacing even in noise,
so every result is repeated after moving each fragment by a random distance of up
to 500 bp, which removes nucleosome positions but keeps depth and fragment
lengths. Shallow samples are pooled, with equally many donors and equal depth in
every pool.

**Gene starts.** Active genes lack nucleosomes at their start, which shows as a
dip in coverage. Their starts are also richer in G and C, so GC bias alone could
create a difference between active and silent genes. The difference is therefore
reported at four steps: raw, GC-corrected, between genes of equal GC content, and
both. Labels are also shuffled to show the difference expected by chance.

**Transcription factor sites.** Regions where a factor binds tend to be open, which
shows as a dip in coverage. Each factor's sites are compared with three times as
many random places that have the same GC content at the centre and in the flanks,
because a contrast between the two is what GC bias turns into a dip. Sites near
gene starts are left out, and so are breast sites that lie close to sites of blood
factors or CTCF. Confidence intervals come from redrawing 1 Mb stretches of the
genome, since nearby sites share fragments. As a negative control, a second
background set is tested as if it were a factor. A dip shows that the sites are
open in the cells that shed the DNA; it does not prove that the factor is bound.

**Healthy against cancer.** Breast cancer patients are compared with healthy women,
one sample per person. Each difference is reported raw, after GC correction,
beyond a background of equal GC, at equal depth, after adjustment for technical
differences, and without unusual samples. Two comparisons among healthy people
show what to expect without disease: random groups, and a group of samples with a
different GC bias. The study does not state how samples were divided over
laboratory batches, so a surviving difference is consistent with an effect of
cancer but does not prove one.

**Samples left out of comparisons** are listed with reasons in
`config/config.yaml`.

## References

- Snyder MW et al. Cell-free DNA comprises an in vivo nucleosome footprint that
  informs its tissues-of-origin. Cell, 2016. doi:10.1016/j.cell.2015.11.050
- Zheng H, Zhu MS, Liu Y. FinaleDB: a browser and database of cell-free DNA
  fragmentation patterns. Bioinformatics, 2020. doi:10.1093/bioinformatics/btaa999
- Cristiano S et al. Genome-wide cell-free DNA fragmentation in patients with
  cancer. Nature, 2019. doi:10.1038/s41586-019-1272-6

- Doebley AL et al. A framework for clinical cancer subtyping from nucleosome
  profiling of cell-free DNA. Nature Communications, 2022.
  doi:10.1038/s41467-022-35076-w
- UniBind (unibind.uio.no), GENCODE (gencodegenes.org).

- Ulz P et al. Inferring expressed genes by whole-genome sequencing of plasma
  DNA. Nature Genetics, 2016. doi:10.1038/ng.3648
- Ulz P et al. Inference of transcription factor binding from cell-free DNA enables
  tumor subtype prediction and early detection. Nature Communications, 2019.
  doi:10.1038/s41467-019-12714-4
- GTEx Consortium, analysis release v10 (gtexportal.org).

## License

MIT, see `LICENSE`. The data keep the terms of their sources.
