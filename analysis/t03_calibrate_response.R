# =============================================================================
# t03_calibrate_response.R  how large is each level of the response dial?
# =============================================================================
# For each df (target depth optimum minus source optimum, in niche widths) this
# reports the realised response gap (mean absolute difference between target and
# source probability at the same covariates and latent value), target prevalence,
# and the harm index of source-only (A1) and pooled (A2) forests relative to
# target-only (A0), on pilot realisations 0 and 1, sample 1.
# Usage: Rscript t03_calibrate_response.R
# =============================================================================
source("t01_design.R")
grid <- expand.grid(df = c(0, 0.5, 1, 1.5, 2, 3, 4), dx = c(0, 1.5), ls = c(0.376, 1), n_t = c(50, 250), real = 0:1)
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) { g <- grid[i, ]
  ws <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(g$real, "S"), latent_scale = g$ls)
  wt <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(g$real, "T"), dx = g$dx, df = g$df, latent_scale = g$ls)
  ds <- build_transfer_dataset(ws, wt, g$real, 1L, g$n_t)
  a <- transfer_arms(ds, wt, 7000L + i, arms = c("A0", "A1", "A2"))
  r <- sapply(c("A0", "A1", "A2"), function(k) transfer_score(a$pred[, k], ds$E, "binary")$mse_truth); rs <- realised_shift(ws, wt)
  data.frame(g, response_gap = rs$response_gap, prev_T = rs$prev_T, logH_A1 = log(r[["A1"]] / r[["A0"]]), logH_A2 = log(r[["A2"]] / r[["A0"]])) }))
out <- file.path("..", "results", "summary"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(res, file.path(out, "calibration_response_dial.csv"), row.names = FALSE)
s <- stats::aggregate(cbind(response_gap, prev_T, logH_A1, logH_A2) ~ df + dx + ls + n_t, res, mean)
s$H_A1 <- exp(s$logH_A1); s$H_A2 <- exp(s$logH_A2)
print(format(s[order(s$ls, s$dx, s$n_t, s$df), c("ls", "dx", "n_t", "df", "response_gap", "prev_T", "H_A1", "H_A2")], digits = 3), row.names = FALSE)
