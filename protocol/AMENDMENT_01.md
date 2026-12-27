# Amendment 01 to the transfer study protocol

Recorded 2026-12-15 12:17 (Australia/Perth), before any confirmatory analysis.
Approved by E. Afrifa-Yamoah on 2026-12-15 at 12:14 ("Go ahead with the recommendation").

## What had been seen when this was written

- E1 pilot: realisations 0 and 1, all 135 cells, both latent scales (20 batches), analysed with `t30_analyse_harm.R E1 1`.
- Calibration sweep of the response dial (`t03_calibrate_response.R`): realisations 0 and 1, sample 1.
- Exploratory feature-set check (`t04_explore_features.R`): realisations 0 and 1, samples 1 and 2, balanced world only.
- E1 batches for realisations 2 to 5 were running or finished on disk but had not been read or analysed.

## Why

1. In the marineSim engine the depth niche is broad (width about 1.5 SD of depth). A response shift of 1 niche
   width changed target occurrence probability by about 0.06 to 0.13 on average in the pilot, and source-only harm
   became large only near 3 niche widths. The pre-specified levels (0, 0.5, 1) therefore do not span a strong shift.
2. In the exploratory check, a pooled forest on the four covariates alone was harmed at 3 niche widths
   (H about 2.3 to 2.5), whereas the same forest with coordinates and spatial lags was not (H about 1.1).
   Pooled harm appears to depend on whether the learner can separate the regions.

## Changes

| Item | Protocol | Amended |
| --- | --- | --- |
| Response dial levels, harm map | 0, 0.5, 1 | 0, 0.5, 1, 2, 3 |
| Feature set | all nine features | factor with two levels: all nine; four covariates only |
| E1 | 135 cells | E1 (135 cells, unchanged, all features) + E1b (30 cells: all features, df 2 and 3) + E1c (75 cells: covariates only, df 0 to 3) |
| Dependence dial in new cells | crossed (0.5, 1, 2) | kappa = 1 only in E1b and E1c; the full crossing remains in E1 |
| C1 | 18 cells, df 0, 0.5, 1 | 36 cells: df 0, 1, 3 by feature set (n 10, 50, 250; dx 0, 1.5; kappa 1) |
| E3 and C3, "on" level of response shift | 1 | 3 |
| E3 and C3 cells | 24 | 36: all features crossed with kappa 1 and 2 (24), covariates only at kappa 1 (12) |

Restricting the new harm-map cells to kappa = 1 is an economy, not a finding. Crossing them with kappa 0.5 and 2
would add 210 cells.

## Hypotheses

H1 is replaced. H2 to H5 are unchanged.

- **H1a (confirmatory).** With covariates only, naive pooling (A2) has mean log H above 0 at a response shift of
  3 niche widths, no covariate shift, and target n of 50 or more.
- **H1b (confirmatory).** In the same cells, log H of A2 is lower with all nine features than with covariates
  only (paired difference below 0).
- **H1c (secondary).** With covariates only at 3 niche widths and n of 50 or more, log H of A2 is lower under
  covariate shift of 1.5 SD than under none, because shifted covariates also separate the regions.
- **H1 as originally written** (A2 has H above 1 once response shift reaches 0.5 niche widths and n reaches 50,
  all features) is still computed and reported as a pre-specified test.

## Confirmatory and pilot realisations

Realisations 0 and 1 informed this amendment. Tests of H1a, H1b and H1c are therefore reported on realisations
2 to 5 alone (confirmatory, 4 realisations) and on all 6 (secondary). Four realisations give wide intervals;
adding realisations 6 and 7 would restore six confirmatory realisations and is not part of this amendment.

## Unchanged

Seeds, datasets, arms, scoring, the two latent scales, samples per realisation, and every E1 batch already run.
New cells reuse the same worlds and site samples as E1, so feature-set contrasts are paired within dataset.
