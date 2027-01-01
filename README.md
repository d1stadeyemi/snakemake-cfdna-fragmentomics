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

## Results

**1. Chromatin state can be recovered.** Nucleosome positions, gene activity and
the binding sites of blood transcription factors leave clear marks in healthy
plasma, and these marks survive correction for GC bias.

**2. A breast cancer signal cannot be claimed.** All nine measurements differ
between healthy and breast cancer samples in the raw data. The differences shrink
strongly once technical explanations are checked, and what remains cannot be
attributed to tumour DNA with these data.

![Difference between breast cancer and healthy samples after each correction](docs/figures/survival.png)

*Nine measurements in 54 women with breast cancer and 163 healthy women. Orange:
cancer minus healthy, with 95% confidence intervals. Grey: one group of healthy
samples with a different GC bias minus all other healthy samples, a purely
technical comparison. Shaded: 95% of differences between random groups of healthy
women. "Typical samples" leaves out 12 unusual samples and the group with a
different GC bias.*

### What fragmentation shows about chromatin

- **Nucleosome positions.** Nucleosomes in pooled samples lie 185 bp apart, as
  reported by Snyder et al. After moving each fragment at random, this drops to
  169 bp. Regular waves beside CTCF sites are more than ten times higher than in
  that control.
- **Active genes.** In healthy samples of the breast cancer cohort, GC-corrected
  coverage at the gene start dips by 4% for silent genes and by 55% for highly
  expressed genes.
  The difference between the two groups is 0.50 raw and 0.47 after GC correction
  between genes of equal GC content.
- **Transcription factors.** Sites of CTCF, RUNX1, SPI1 and CEBPB dip by 70%, 21%,
  15% and 11% beyond background sites of equal GC content. Sites of the breast
  factors FOXA1, ESR1 and GRHL2 do not dip in healthy plasma. GATA1 was expected
  to show a dip, and did not.
- **GC bias can hide a signal as well as create one.** At SPI1 sites the raw dip is
  9%, and 15% after correction. At the background sites, GC bias creates a false
  peak in one study and a false dip in a sample of the other, so raw values
  cannot be compared between studies.

![Coverage at gene starts by expression, before and after GC correction](docs/figures/gene_starts.png)

### What remains of the difference in cancer

The rules were written down before the comparison was made
([analysis plan](docs/analysis_plan.md)).

- **All nine raw differences are large,** between 0.6 and 2.5 standard deviations of
  the healthy samples. Six of them fail the rules.
- **Twelve of the 54 cancer samples drive much of the difference,** and none of the
  163 healthy samples looks like them. Their nucleosome signal is weaker
  everywhere, including at CTCF sites. Their copy number patterns resemble each
  other (median correlation 0.59, against 0.06 between the other cancer samples).
  Tumours of different patients should not share one pattern, so tumour DNA is
  unlikely to be the main cause. Whether the cause is sample handling or biology
  cannot be settled with these data. A classifier could use these samples to
  separate the groups without detecting any tumour DNA.
- **Smaller differences remain.** Without the unusual samples, the nine
  differences are between 0.2 and 0.8 standard deviations, all toward a weaker
  signal in patients. At RUNX1, CEBPB, CTCF and ESR1 sites the confidence interval
  still excludes zero. Tumour DNA could weaken the signal of blood factors, but it
  should not weaken CTCF sites, which are bound in most tissues, or breast factor
  sites. A general difference in DNA quality or handling would explain all of
  them, so the cause remains open.
- **Three differences pass the rules, at FOXA1, ESR1 and GRHL2 sites, but they are
  not evidence of a tumour signal.** DNA from a breast tumour should deepen the
  dip at these sites, and in patients it is weaker. The three measurements are
  also not repeatable: two preparations from one donor differ as much as two
  donors do, so differences in preparation could explain the result.
- **GC correction often removes technical differences, but not always.** Healthy
  samples with a different GC bias differ from other healthy samples by 1.3
  standard deviations at RUNX1 sites and 1.4 at GRHL2 sites. After correction and
  comparison with background sites, 0.3 and 0.2 remain. At GATA1 sites the
  difference grew instead, from 0.4 to 0.9.

![Main patterns between samples, what they follow, and the unusual samples](docs/figures/samples.png)

### Do the corrections remove real signal?

- **Known signals survive them.** In healthy samples, the dip stays the same at
  CTCF sites (68% raw, 70% corrected), grows at SPI1 sites (9% to 15%), and the
  difference between active and silent genes barely changes (0.50 to 0.47).
- **Planted signals are recovered.** The tests add known dips and known GC bias to
  simulated data. The dips are found again and the bias is removed.
- **A possible tumour signal remains where tumour DNA is expected.** Snyder et al.
  chose their five cancer samples from patients with stage IV disease for signs of
  a high share of tumour DNA. After all corrections, the dip at FOXA1 sites is 2%
  to 5% in these five samples and between -2% and 1% in the four healthy ones.
  FOXA1 is active in many epithelial tissues. This is supporting evidence, not
  proof: all five cancers are single-stranded libraries, only one healthy sample
  is known to be (1%), and three of the nine samples are flagged because their
  fragment counts differ between genome builds.
- **What this does not show** is how little tumour DNA would be enough. The breast
  cancer cohort is mostly stage II and III and sequenced at low depth, so a real
  but small signal could have been missed.

### Limits

- The breast cancer comparison rests on one study. We found no record of how
  samples were divided over laboratory batches, and its healthy plasma came from
  several institutions.
- No breast cancer patient had stage IV disease, so their plasma may hold little
  tumour DNA.
- Differences below about 0.4 standard deviations would often be missed.
- The public files hold no fragments beyond a length that differs between samples,
  from 231 to 287 bp in this cohort. Contamination with DNA from burst blood
  cells, which adds long fragments, can therefore not be tested properly.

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
different GC bias. We found no record of how samples were divided over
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

## Author

Muhammad Ajagbe, PhD student in Genome Science and Technology, University of
Tennessee, Knoxville.
[LinkedIn](https://www.linkedin.com/in/muhammadajagbe) |
[GitHub](https://github.com/d1stadeyemi) |
[ORCID](https://orcid.org/0009-0005-5232-4132)

Questions and corrections are welcome as
[issues](https://github.com/d1stadeyemi/snakemake-cfdna-fragmentomics/issues).

## License

MIT, see `LICENSE`. The data keep the terms of their sources.
