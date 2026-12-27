# =============================================================================
# t05_write_jobs.R  write the complete job list of the study
# =============================================================================
# One line per batch, read by t13_run_jobs.sh:
#   t10 <experiment> <realisation> <sample> <latent_scale>     harm-map batch
#   t20 <experiment> <realisation> <n_t>    <latent_scale>     uncertainty batch
# Harm map: seven experiments, realisations 0 to 7, samples 1 to 5, latent scales 1
# and 0.376 (560 batches). Uncertainty: four experiments, realisations 0 to 5,
# target sample sizes 10, 50 and 250, latent scale 0.376 (72 batches).
# With the argument "check" it also confirms that the stored batch files under
# results/ correspond one to one with the list.
# Usage: Rscript t05_write_jobs.R [check]
# =============================================================================
root <- file.path("..", "results"); a <- commandArgs(trailingOnly = TRUE)
harm <- expand.grid(ls = c("1", "0.376"), smp = 1:5, real = 0:7, exp = c("E1", "E1b", "E1c", "E1d", "E1e", "E1f", "C1"), stringsAsFactors = FALSE)
uq <- expand.grid(ls = "0.376", n = c(10, 50, 250), real = 0:5, exp = c("E3", "C3", "E3p", "C3p"), stringsAsFactors = FALSE)
jobs <- c(sprintf("t10 %s %d %d %s", harm$exp, harm$real, harm$smp, harm$ls), sprintf("t20 %s %d %d %s", uq$exp, uq$real, uq$n, uq$ls))
writeLines(jobs, file.path(root, "jobs_all.txt")); cat("written", length(jobs), "jobs to results/jobs_all.txt:", nrow(harm), "harm-map and", nrow(uq), "uncertainty batches\n")
if (length(a) >= 1 && a[1] == "check") {
  want <- c(file.path(harm$exp, paste0("ls", harm$ls), sprintf("batch_%s_r%d_s%02d.csv", harm$exp, harm$real, harm$smp)),
            file.path(uq$exp, paste0("ls", uq$ls), sprintf("tools_%s_r%d_n%03d.csv", uq$exp, uq$real, uq$n)),
            file.path(uq$exp, paste0("ls", uq$ls), sprintf("decomp_%s_r%d_n%03d.csv", uq$exp, uq$real, uq$n)))
  have <- unlist(lapply(unique(c(harm$exp, uq$exp)), function(e) file.path(e, list.files(file.path(root, e), pattern = "\\.csv$", recursive = TRUE))))
  cat("batch files expected", length(want), " found", length(have), " missing", length(setdiff(want, have)), " unexpected", length(setdiff(have, want)), "\n")
  if (length(setdiff(want, have))) print(utils::head(setdiff(want, have))); if (length(setdiff(have, want))) print(utils::head(setdiff(have, want)))
}
