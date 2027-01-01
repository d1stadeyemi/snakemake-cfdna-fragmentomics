# Plan for the artifact analysis

Written on December 31, 2026, before the full results at transcription factor
sites were available and before any test of healthy against breast cancer
samples. Already known at this point: the full results at gene starts, including
eight breast samples in which the difference between active and silent genes is
much smaller than in any healthy sample (CGPLBR48, 49, 81, 83, 84, 87, 88, 90),
and the results at transcription factor sites for three samples on chr22.
Any later change to this plan is listed at the end, with its reason.

## Question

Do healthy and breast cancer samples of Cristiano et al. 2019 differ in the
signals at gene starts and transcription factor sites, and how much of that
difference remains once technical explanations are removed?

## Data

54 breast cancer and 260 healthy samples. Two healthy samples from a separate
batch (CGH14, CGH15) are left out, as decided before. The samples of Snyder et
al. 2016 are too few for tests and are only described.

## Main measurements

Nine numbers per sample form one family of tests:

1. the dip at the start of highly expressed genes minus that of silent genes,
   after GC correction and between genes of equal GC content;
2. to 9. the dip at the sites of SPI1, GATA1, RUNX1, CEBPB, CTCF, FOXA1, ESR1 and
   GRHL2 beyond background sites of equal GC content, after GC correction.

The size of a group difference is given in standard deviations of the healthy
samples, with a 95% confidence interval, and as an area under the ROC curve.
With these group sizes, differences below about 0.4 standard deviations would
often be missed.

## Steps

Each difference is reported at every step, whether or not it survives.

| Step | What is removed |
|---|---|
| 1 | nothing (raw) |
| 2 | GC bias, by weighting fragments |
| 3 | sequence effects, by comparison with a background of equal GC content |
| 4 | unequal depth: all samples thinned to the same number of fragments |
| 5 | technical differences: regression on GC bias and the share of badly mapped fragments |
| 6 | unusual samples and the GC batch, by leaving them out |

Fragment length and the strength of the 10 bp pattern are added in a separate
step 5b. They may reflect sample handling, but tumour DNA is also shorter, so
correcting for them can remove real signal. Steps 5 and 5b are both reported.

**Unusual samples** are defined by one rule for both groups: any of the nine
measurements lies more than 5 robust standard deviations from the healthy median.

**The GC batch** is the group of samples with a steep loss of fragments at 25% GC
(37 healthy, 4 breast), found during GC correction.

## Differences to expect without any disease

- 54 healthy samples are drawn at random and compared with the other healthy
  samples, 1000 times.
- Healthy samples of the GC batch are compared with the other healthy samples.
  This shows how large a purely technical difference can be.

## When a difference counts as surviving

All three must hold:

1. it passes a 5% false discovery rate over the nine tests after step 5;
2. it is larger than 95% of the differences between random healthy groups;
3. after step 6 it has the same direction and at least half its raw size.

## Main patterns between samples

Principal components of all measurements are compared with depth, GC bias,
fragment length, 10 bp pattern, GC batch and condition, to show which of these
the largest differences between samples follow.

## The eight unusual breast samples

- **Lost positions everywhere or only at blood genes?** The dip at CTCF sites
  separates the two.
- **Much tumour DNA?** Copy number changes in 5 Mb bins are compared with the
  spread among healthy samples.
- **DNA from burst blood cells?** This would add long fragments, so the share of
  fragments above 250 bp is compared.

## What cannot be settled

Processing dates and collection sites per sample are not in the data used here.
If breast and healthy samples were handled differently, that difference cannot be
separated from disease within this study. A surviving difference is therefore
consistent with a disease effect, not proof of one.

## Changes to this plan

All made on December 31, 2026, after reading the supplementary tables of
Cristiano et al. 2019 and before any test of healthy against breast cancer
samples.

1. **Women only.** All breast cancer patients are women, but 81 of the healthy
   plasma samples listed come from men. Healthy men are left out of the
   comparison. The healthy women and the patients have similar ages (median 53
   and 54).
2. **One sample per donor.** The table lists 16 technical replicates among the
   healthy samples. Treating them as separate people would overstate the
   evidence, so only the deepest sample of each donor is compared. Donors
   prepared twice are used to measure how repeatable each measurement is.
3. **CGH14 and CGH15 are not plasma.** They were first described here as a
   separate batch. The table lists them as lymphocytes, whose DNA the study cut
   with a nuclease. They stay left out, now for the right reason.
4. **The technical comparison stops at step 4.** The GC batch is defined by one of
   the covariates of step 5, so adjusting it for that covariate has no meaning.
5. **Likeness of copy number patterns.** The published chromosome arm scores show
   that the eight unusual samples share one pattern. Changes in a tumour differ
   between patients, so the likeness of the patterns is now reported.

Made after the results were known:

6. **Long fragments.** The planned share of fragments above 250 bp could not be
   used. The public files are cut off at different lengths, from 231 to 287 bp, so
   longer fragments are missing. The share between 201 and 230 bp is reported
   instead. It is a weaker test, and it does not enter any verdict.

The rules for a surviving difference were not changed. Two weaknesses of these
rules only became clear with the results: they do not ask whether a difference has
the direction expected for tumour DNA, and keeping half of the raw size is easier
for a difference that was small to begin with. The README reports the verdicts
as planned and discusses both points.
