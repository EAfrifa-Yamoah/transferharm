# Run log: transfer study, Tier 1

> Note added on 27 December 2026. After this log was written, the two-region code was moved out of the marineSim working copy into the `transferHarm` package of this repository, which depends on marineSim 2.3.0. The package code of marineSim at commit 157e5fe and at release 2.3.0 is identical. With marineSim 2.3.0 and transferHarm 1.0.0, the 23 validation checks and both controls passed, the unit tests passed (10 tests, 57 expectations) and 42 stored data sets rerun from seeds agreed to within 4e-13.

> This log was written during the run, while the study was developed inside a working copy of the marineSim repository. Paths that begin with `marineSim/` refer to that repository, and counts of tests and data sets are those at the time of each entry. It is kept as a record and has not been rewritten.

Cloud workspace run of 15 December 2026 (Australia/Perth). Ubuntu 24.04, 2 cores, 7 GB RAM.
- R version 4.3.3 (2024-02-29) 
- ranger 0.16.0 
- mgcv 1.9.1 
- ggplot2 3.4.4 
- testthat 3.2.1 
- roxygen2 7.3.1 
- marineSim 2.1.0 at commit 157e5fe plus the uncommitted transfer extension in this archive.
- sdmTMB and targets were not available (CRAN unreachable), so arm A3 and tool U8 were not run.

Every number produced by this run is cloud-generated. None has been reproduced on another machine.

## Status

| Step | State | Evidence |
| --- | --- | --- |
| E0 engine validation | Passed, 23 of 23 checks | `analysis/t00_engine_validation.R`, `t02_controls.R` |
| Unit tests of the extension | 8 tests, 44 expectations, 0 failures | `marineSim/tests/testthat/test-transfer.R` |
| E1 pilot (realisations 0 and 1) | Done; led to Amendment 01 | `summary/E1_pilot_*.csv`, `calibration_response_dial.csv`, `exploratory_feature_sets.csv` |
| E1 (135 cells), E1b (30), E1c (75) | Done: 180 batches, 14,400 datasets, 9 arms each | `E1/`, `E1b/`, `E1c/` |
| Reproduction sample (same machine) | 102 datasets rerun from seeds in three passes, largest difference 3.8e-13 | `summary/reproduction_sample_*.csv` |
| C1 count harm map (36 cells) | Done: 60 batches, 2,160 datasets | `C1/` |
| E3 binary uncertainty (36 cells) | Done: 18 batches, 4,320 datasets | `E3/` |
| C3 count uncertainty (36 cells) | Done: 18 batches, 4,320 datasets | `C3/` |
| Full package tests | test-engine 11 tests and test-transfer 8 tests, 98 expectations, 0 failures | `marineSim/tests/testthat/` |
| A3 and U8 (sdmTMB) | Not run | |
| Reproduction outside the cloud workspace | Not done | `analysis/t40_reproduce_sample.R` |

## Events

- 11:20 E1 started on two workers.
- 12:06 Pilot analysed. Response dial found weak; exploratory feature-set check run.
- 12:14 Amendment 01 approved. Recorded in `AMENDMENT_01.md` before any confirmatory analysis.
- 12:17 `t11_drive.sh` was edited while both drivers were running. Bash reads scripts as it goes, so both drivers
  stopped with a syntax error after their current batch. No CSV was affected (batches are written atomically).
  Drivers restarted at 12:24; about 3 minutes of compute lost.
- 12:17 onward: E1 batches for realisations 3 (samples 3 to 5), 4 and 5 ran with the amended package build, which adds the
  `features` argument. With `features = "all"` it reproduces an earlier batch to 5e-16 (checked on 27 rows).
  Batches run before 12:17 have no `features` column; the analysis scripts fill it with "all".
- 14:24 Both background workers were stopped by the workspace at its 2 hour limit with 17 E1c batches left.
  Those 17 were then run as short foreground commands. All 180 batch files exist.

- 14:46 to 17:21 E3, 17:13 to 18:10 C1, 18:10 to 21:26 C3. Each batch, or a chunk of two or three, was launched as
  its own bounded background command.
- From 12:17 the scripts were run against a development build of the package in a private library, selected by an
  `.Rprofile` in `analysis/` that is not part of this archive. To rerun, install the package from the working
  copy (`R CMD INSTALL marineSim`) and run the scripts from `analysis/`.

## Timings

E1 about 210 s per batch (135 datasets); E1b about 45 s (30); E1c about 130 s (75); C1 about 108 s (36);
E3 about 13, 16 and 20 minutes per batch at n of 10, 50 and 250 (240 datasets); C3 about 19, 21 and 26 minutes.
Two workers throughout.

## Amendment 02 run (15 to 16 December 2026)

Recorded in `AMENDMENT_02.md` at 21:37 on 15 December, before any of its cells were run.

| Step | State | Evidence |
| --- | --- | --- |
| Region feature set, E1d (75 cells, 8 realisations) | Done: 80 batches | `E1d/` |
| Realisations 6 and 7 for E1, E1b, E1c, C1 | Done: 20 batches each | `E1/`, `E1b/`, `E1c/`, `C1/` |
| Kappa 0.5 and 2 in the amended cells, E1e (60 cells) and E1f (150 cells) | Done: 80 batches each | `E1e/`, `E1f/` |
| E3 with prevalence held fixed, E3p (36 cells) | Done: 18 batches, 4,320 datasets | `E3p/` |
| C3 with mean count held fixed, C3p (36 cells) | Done: 18 batches, 4,320 datasets | `C3p/` |
| Unit tests | test-engine 11 tests, test-transfer 10 tests, 111 expectations, 0 failures | |
| Reproduction sample (same machine) | 18 datasets from E1d, E1e, E1f rerun from seeds, largest difference 3.4e-13 | `summary/reproduction_sample_*.csv` |

Binary harm map after Amendment 02: 480 batches, 42,000 datasets, 8 realisations in every cell.

Events
- Jobs were listed once in `jobs_amendment02.txt` and worked through by two workers in time-boxed windows of
  50 to 80 minutes, each window a separate background command that exits by itself. Logs: `A02_worker0.log`, `A02_worker1.log`.
- 16 December, about 09:20: the cloud environment restarted and ended both workers. Two C3p batches in flight were
  lost and rerun; no file on disk was affected (batches are written atomically). Workers restarted at 09:24.

Timings: E1d about 140 s per batch; E1f about 280 s; E1e about 100 s; E3p about 15, 16 and 21 minutes per batch
at n of 10, 50 and 250; C3p about 19, 21 and 26 minutes.

All 356 Amendment 02 jobs finished at 10:44 on 16 December. Study total: 62,160 simulated datasets.

## Manuscript draft (16 December 2026)

Tables of the draft manuscript and supplement are written by `analysis/t50_manuscript_tables.R` into
`summary/manuscript_tables.md`; Figures 2 to 4 by `t33_plot_harm.R` and `t34_plot_manuscript.R`. The four uncertainty
analyses were rerun with the final `t31_analyse_uq.R` before the tables were written.
