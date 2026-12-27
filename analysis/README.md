# Scripts

Everything is R. Install `marineSim` 2.3.0 or later and the `transferHarm` package of this repository first (see the top-level README), then run from this directory. The top-level `Makefile` runs the scripts in this order.

| Script | Purpose |
| --- | --- |
| `t00_engine_validation.R` | Validation of the two-region simulator: identity with `make_world()` when no shift is set, isolation of each shift, determinism, leakage, calibration report |
| `t02_controls.R` | Positive and negative controls |
| `t01_design.R` | The design: grids of every experiment, the list of strategies, forest seeds. Sourced by the other scripts |
| `t03_calibrate_response.R` | Pilot: size of each level of the response shift |
| `t04_explore_features.R` | Pilot, exploratory: pooled forest with and without coordinates |
| `t05_write_jobs.R` | Writes `results/jobs_all.txt`, the 632 batches of the study; with `check`, confirms that the 704 batch files are present |
| `t10_run_batch.R` | One harm-map batch: one realisation and one sample across all combinations of an experiment |
| `t20_run_uq_batch.R` | One uncertainty batch: one realisation and one target sample size, 20 samples |
| `t13_run_jobs.sh` | Runs the batches of a job list, on one worker or split across several; resumable |
| `t11_drive.sh`, `t12_queue.sh`, `t21_drive.sh` | The drivers used in the original run for realisations 0 to 5. Kept for the record; `t13_run_jobs.sh` covers the whole study |
| `t30_analyse_harm.R` | Protocol analysis of `E1`: harm index, break-even sample size, response surfaces, hypotheses |
| `t32_analyse_harm_amended.R` | Amended analysis: `E1` and `E1b` to `E1f` (or `C1`) with the predictor-set factor and the dependence contrasts |
| `t31_analyse_uq.R` | Spread-skill ratio, coverage, error components, and the contrasts under response shift |
| `t50_manuscript_tables.R` | Every manuscript and supplement table, as markdown |
| `plot_labels.R` | Plain-language labels, colours and shapes shared by every figure; the colour ramps of the maps; the PDF writer |
| `t33_plot_harm.R` | Harm map (Figure 2; with argument `1`, the latent-dominated scenario) |
| `t34_plot_manuscript.R` | Harm with prevalence preserved (Figure 3) and spread-skill ratio (Figure 5) |
| `t35_plot_maps.R` | Illustrative maps of one data set (Figures 4 and 6) |
| `t36_plot_maps_by_n.R` | The same maps at 25 to 500 surveyed target sites (Figures S1 to S3), with a table of per-row numbers |
| `t37_plot_schematic.R` | Schematic of the framework (Figure 1) |
| `t40_reproduce_sample.R` | Reruns a random sample of stored rows from seeds and compares |

## Names in the code

The code keeps the short names of the planning stage: a strategy is an `arm` (`A0` to `A7`), the combined model is the gated arm (`A7`, weight `gate_w`), a predictor set is `features`, surveyed sites are labelled sites, and the shifts are `dx`, `df` and `kappa`. `docs/TERMS.md` gives the full correspondence with the paper.

## Batches and seeds

Each batch writes one CSV (two for an uncertainty batch) under `results/<experiment>/ls<latent_scale>/` once it is complete, and a batch whose file exists is skipped. Seeds depend only on the realisation, the sample and the combination of factors, so any batch, or any single combination within a batch, can be rerun alone and must reproduce the stored rows.

To rerun stored rows on your own machine and compare:

```r
# from a shell: Rscript t40_reproduce_sample.R 6 3 E1,E1b,E1c,C1
# or interactively, one combination of one batch:
source("t10_run_batch.R")
x <- run_harm_batch("E1", real = 0, smp = 1, latent_scale = 1, cells = 68)
```

Do not edit a driver script (`.sh`) while it is running: bash reads the file as it goes.
