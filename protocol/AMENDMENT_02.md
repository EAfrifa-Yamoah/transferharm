# Amendment 02 to the transfer study protocol

Recorded 2026-12-15 21:37 (Australia/Perth), before any run or analysis of the new cells.
Approved by E. Afrifa-Yamoah on 2026-12-15 at 21:35 ("Do all 1 to 4").

## What had been seen when this was written

All Tier 1 results under Amendment 01, realisations 0 to 5: E1, E1b, E1c, C1, E3, C3 (gates G3 to G6).
No cell with the region feature set, no realisation 6 or 7, no cell of E1b or E1c with kappa other than 1,
and no dataset with the re-centred response shift had been generated.

## Changes

| # | Change | Detail |
| --- | --- | --- |
| 1 | Third feature set | "region": the four covariates plus a 0/1 region indicator. New block E1d: 75 cells (n 10 to 250, dx 0, 0.5, 1.5, df 0, 0.5, 1, 2, 3, kappa 1). |
| 2 | Two more realisations | Realisations 6 and 7 for every harm-map block (E1, E1b, E1c, E1d, E1e, E1f, C1), so each has 8. |
| 3 | Response shift that holds prevalence fixed | New blocks E3p and C3p repeat E3 and C3 with the target intercept re-centred so that mean occurrence probability (E3p) or mean expected count (C3p) over the target grid equals its value at the same dials with no response shift. E3 and C3 are kept and reported as the uncentred versions. |
| 4 | Dependence dial crossed in the amended cells | E1e: all features, df 2 and 3, kappa 0.5 and 2 (60 cells). E1f: covariates only, df 0 to 3, kappa 0.5 and 2 (150 cells). |

E1d is run at kappa 1 only. The count response is not given the region feature set in this amendment.
E3p and C3p use realisations 0 to 5 and the balanced world, as E3 and C3 did.

## Hypotheses

Unchanged: H1a, H1b, H1c, H2, H3, H4, H5 as they stand after Amendment 01.

Added, stated before any region cell was run:

- **H1d (confirmatory).** In the H1a cells (response shift 3, no covariate shift, n of 50 or more, kappa 1),
  log H of naive pooling (A2) is lower with covariates plus the region indicator than with covariates only.
- **Estimated, no direction predicted.** The share of the covariates-only pooled harm removed by the region
  indicator alone, 1 - log H(region) / log H(covariates), and the remaining gap to all nine features,
  log H(region) - log H(all).
- **H3b (secondary).** With covariates only, log H of A2 does not depend on kappa (a forest without coordinates
  cannot use the range of the latent field). With all features at response shifts of 2 and 3 no direction is predicted.

Sharpened reading of H4 for E3p and C3p (the wording of H4 is unchanged): with covariates only and a
prevalence-preserving response shift of 3, (a) the pooled arm's squared error rises, (b) the reported variance
of U1, U2 and U3 does not rise with it, and therefore (c) their spread-skill ratios fall.

## Confirmatory and pilot realisations

Realisations 0 and 1 remain pilot for H1a to H1c. Those are now tested on realisations 2 to 7 (six) and
reported on all eight as secondary. H1d and H3b concern cells never run before this amendment, so all eight
realisations are confirmatory for them.

## Unchanged

Seeds, arms, scoring, the two latent scales, samples per realisation, and every batch already on disk.
