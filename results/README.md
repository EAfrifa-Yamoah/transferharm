# Results

| Path | Content | In git |
| --- | --- | --- |
| `summary/` | Every table, hypothesis test and contrast, written by `analysis/t03`, `t04`, `t30` to `t32`, `t36`, `t40` and `t50` | yes |
| `summary/manuscript_tables.md` | Every table of the manuscript and supplement | yes |
| `summary/*_console.txt` | Printed output of the analyses, as written by `make analyse` | yes |
| `summary/reproduction_sample_*.csv` | Stored rows rerun from seeds, with the differences found | yes |
| `jobs_all.txt` | The 632 batches of the study, one per line | yes |
| `jobs_amendment02.txt` | The 356 batches added by the second amendment, as queued in the original run | yes |
| `RUN_LOG.md` | Record of the original run, kept as written | yes |
| `E1/`, `E1b/` to `E1f/`, `C1/` | Harm-map batches: 560 files, one row per data set and strategy | no |
| `E3/`, `C3/`, `E3p/`, `C3p/` | Uncertainty batches: 144 files, one row per data set, strategy, uncertainty estimate and stratum | no |

The batch folders are distributed as two archives (top-level README, "Batch results"). `Rscript analysis/t05_write_jobs.R check`, run from `analysis/`, confirms that all 704 files are in place.

Column and code names are explained in `docs/TERMS.md`.

Every number here comes from one run on one machine and is provisional until reproduced elsewhere.
