# transferHarm: when does borrowing from a data-rich region harm?

R package, analysis scripts, analysis plan and summary results for a simulation study of transfer between regions in spatial species distribution models, with uncertainty scored against a known truth.

Paired source and target regions are simulated so that they differ in environmental conditions (covariate shift), in the species' response to the environment (response shift) or in spatial autocorrelation (dependence shift). Random forest models that use the source data in seven ways are compared with a model fitted to the target sites alone, and common uncertainty estimates are scored against the simulated truth. The study comprises 62,160 simulated data sets.

Manuscript: "When does borrowing from a data-rich region harm? A simulation study of transfer and its uncertainty in spatial species distribution models" (in preparation).

## Status

- **Results are provisional.** Every stored result comes from one run on a single machine (`results/RUN_LOG.md`) and has not yet been reproduced on a second machine. `make reproduce-sample` reruns a random sample of stored rows from their seeds.
- **The code awaits independent review.** AI assistance in writing it is declared in the manuscript.
- **Release 1.0.0** (tag `v1.0.0`) is archived on Zenodo: https://doi.org/10.5281/zenodo.25682961. Changes made to this repository after that tag are not part of the archived copy.

## Layout

```
transferHarm/    R package: the two-region generator, the eight strategies and the
                 uncertainty estimates. Depends on marineSim 2.3.0 or later.
analysis/        R scripts, run in the order given in analysis/README.md
  t00, t02         validation of the two-region generator and the two controls
  t01              the design: every experiment, factor level and seed
  t03, t04         pilot scripts that set the range of the response shift and the predictor sets
  t05, t10 to t21  job list, batch scripts and drivers
  t30 to t32       analyses
  t33 to t37       figures (plot_labels.R holds labels, colours and the PDF writer)
  t40              reruns stored rows from seeds and compares
  t50              every table of the manuscript and its Supporting information
protocol/        the analysis plan (extract) and its two amendments
results/
  summary/         every table, hypothesis test and contrast, written by the scripts
  jobs_all.txt     the 632 batches of the study, one per line
  RUN_LOG.md       record of the original run
  E1/ ... C3p/     batch results (not in git; see "Batch results")
figures/         every figure of the manuscript and its Supporting information (PDF and PNG)
docs/TERMS.md    terms of the paper and their names in the code
```

## Relation to marineSim

The study is built on the [marineSim](https://github.com/EAfrifa-Yamoah/marinesim) simulator and does not modify it. The `transferHarm` package in this repository calls only exported functions and constants of marineSim.

- **Same simulator when nothing differs.** With every difference between the regions switched off, `make_world_shift()` returns exactly what `marineSim::make_world()` returns for the same seed. `make verify` checks this.
- **Version used.** The stored results were generated on 15 and 16 December 2026 with this code inside a development copy of marineSim at commit `157e5fe`. The package code of marineSim at that commit and at release 2.3.0 is identical; only the version number differs.
- **Checked against 2.3.0.** With marineSim 2.3.0 and transferHarm 1.0.0, the 23 validation checks and both controls pass, and 42 stored data sets rerun from their seeds agree with the stored rows to within 4e-13 (`results/summary/reproduction_sample_*.csv`).

## Requirements

- R 4.1 or later (the study was run with R 4.3.3 on Ubuntu 24.04).
- marineSim 2.3.0 or later (release 2.3.0 is archived at https://doi.org/10.5281/zenodo.25567323). The scripts stop with a message if an older version is installed.
- The `transferHarm` package from this repository.
- R packages ranger (0.16.0 was used), ggplot2 and mgcv. ragg is used for PNG figures if installed.
- Optional: `pdftocairo` from poppler, used to embed fonts in the PDF figures. Without it the figures are still written, by a different PDF device.

```r
install.packages(c("ranger", "ggplot2", "mgcv", "ragg", "remotes", "testthat"))
remotes::install_github("EAfrifa-Yamoah/marinesim", subdir = "marineSim", ref = "v2.3.0")
```

Then, from the root of this repository:

```
make install     # installs the transferHarm package
make test        # its unit tests: 10 tests, 57 expectations
```

## Reproducing the study

Run `make help` for the list of targets. Everything is R; the Makefile only fixes the order.

| Step | Command | What it does | Time on the machine used |
| --- | --- | --- | --- |
| 1 | `make install test` | installs the package and runs its unit tests | under 1 minute |
| 2 | `make verify` | 23 checks of the two-region generator, then the positive and the negative control | about 2 minutes |
| 3 | see "Batch results" | obtain the 704 batch files, or regenerate them | download, or about a day |
| 4 | `make analyse` | hypothesis tests, contrasts and summaries into `results/summary/` | about 2 minutes |
| 5 | `make tables` | every manuscript and supporting table, as `results/summary/manuscript_tables.md` | under 1 minute |
| 6 | `make figures` | every figure into `figures/` | about 2 minutes |
| 7 | `make reproduce-sample` | reruns a random sample of stored rows from seeds and reports the largest difference | about 2 minutes |

Steps 4 to 6 read the batch files. The summaries and figures in this repository were written by exactly these commands.

## Batch results

The batch files (704 CSV files, about 800 MB) are too large for git. They are distributed as two archives, to be unpacked in the repository root so that the folders `results/E1/` and so on appear:

- `transfer-harm_batches_harm-map.zip`: experiments E1, E1b to E1f and C1 (560 files)
- `transfer-harm_batches_uncertainty.zip`: experiments E3, C3, E3p and C3p (144 files)

Both archives are attached to release 1.0.0 on GitHub: https://github.com/EAfrifa-Yamoah/transferharm/releases/tag/v1.0.0

To regenerate them instead:

```
cd analysis
Rscript t05_write_jobs.R                       # writes results/jobs_all.txt (already in the repository)
./t13_run_jobs.sh ../results/jobs_all.txt 0 2  # worker 0 of 2
./t13_run_jobs.sh ../results/jobs_all.txt 1 2  # worker 1 of 2, in a second shell
Rscript t05_write_jobs.R check                 # confirms that all 704 files are present
```

Batches are checkpointed: each writes its file once it is complete, and a batch whose file exists is skipped, so a run can be stopped and restarted. Seeds depend only on the realisation, the sample and the combination of factors, so any batch can be rerun alone and must reproduce the stored rows. The original run took about a day on two cores, including interruptions.

## What the study found

The findings are stated in the manuscript and are conditional on the simulated setting. The tables behind them are in `results/summary/manuscript_tables.md`.

## Terms

The paper is written for ecological modellers and uses plain names (strategy, combined model, predictor set, surveyed sites). The code and the analysis plan use shorter names from the planning stage (arm, gate, features, labelled). `docs/TERMS.md` gives the correspondence.

## Analysis plan and amendments

`protocol/PROTOCOL.md` is an extract of the plan written before the main runs, and `protocol/AMENDMENT_01.md` and `AMENDMENT_02.md` record the two changes of design, each written before the batches it introduced were run. This repository cannot prove those timings, because its commit dates are later.

## Citation

Please cite the archived release:

> Afrifa-Yamoah, E. (2026). *transferHarm: when does borrowing from a data-rich region harm? Code and results of a simulation study of transfer and its uncertainty in spatial species distribution models* (Version v1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25682961

See also `CITATION.cff`. A reference to the article will be added on publication. Please also cite marineSim, whose simulator this study is built on.

## Licence

MIT; see `LICENSE`.

## Funding

Edith Cowan University Early and Mid-Career Researcher grant G1008306, "Robust marine ecosystem modelling under data limited scenarios".
