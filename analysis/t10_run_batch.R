# =============================================================================
# t10_run_batch.R  one checkpointed batch of a harm-map experiment (E1 or C1)
# =============================================================================
# A batch is one realisation and one sample: every cell of the design is run on
# that source sample, so the source forest is fitted once and reused. The batch
# writes a single CSV atomically; an existing CSV is never recomputed.
# Usage: Rscript t10_run_batch.R <experiment> <realisation> <sample> [latent_scale] [out_dir] [cells]
# =============================================================================
source("t01_design.R")
args <- commandArgs(trailingOnly = TRUE)
experiment <- args[1]; real <- as.integer(args[2]); smp <- as.integer(args[3])
latent_scale <- if (length(args) >= 4) as.numeric(args[4]) else 1
out_dir <- if (length(args) >= 5) args[5] else file.path("..", "results", experiment)
cells_arg <- if (length(args) >= 6) args[6] else "all"

run_harm_batch <- function(experiment, real, smp, latent_scale = 1, cells = NULL) {
  grid <- design_grid(experiment); if (!is.null(cells)) grid <- grid[cells, , drop = FALSE]
  resp <- grid$response[1]
  ws <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(real, "S"), latent_scale = latent_scale)
  ev <- transfer_eval_cells(real); src <- list(); out <- vector("list", nrow(grid)); t0 <- proc.time()[3]
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]; ci <- match(g$cell_id, design_grid(experiment)$cell_id)
    wt <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(real, "T"), dx = g$dx, df = g$df,
                           kappa = g$kappa, latent_scale = latent_scale)
    ds <- build_transfer_dataset(ws, wt, real, smp, g$n_t, "random", resp, eval_idx = ev)
    fs <- forest_seed(real, smp, ci)
    if (is.null(src[[g$features]])) src[[g$features]] <- transfer_source(ds, forest_seed(real, smp, 0L), g$features)
    ts <- proc.time()[3]
    a <- transfer_arms(ds, wt, fs, src = src[[g$features]], arms = ARMS, features = g$features)
    zT <- if (resp == "binary") ds$T$y else log1p(ds$T$y); aa <- if (resp == "binary") 0.5 else 0
    preds <- cbind(a$pred, CL = (sum(zT) + aa) / (length(zT) + 2 * aa))       # CL: prevalence-only floor
    sc <- do.call(rbind, lapply(colnames(preds), function(k) cbind(arm = k, transfer_score(preds[, k], ds$E, resp))))
    rs <- realised_shift(ws, wt)
    out[[i]] <- cbind(experiment = experiment, cell_id = g$cell_id, n_t = g$n_t, dx = g$dx, df = g$df, kappa = g$kappa,
                      features = g$features, response = resp, latent_scale = latent_scale, real = real, sample = smp, seed = fs, sc,
                      a$diag, rs, n_eval = sum(ds$E$keep), secs = round(proc.time()[3] - ts, 2), row.names = NULL)
  }
  res <- do.call(rbind, out)
  attr(res, "elapsed") <- proc.time()[3] - t0
  res
}

if (!interactive() && !is.na(experiment)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(out_dir, sprintf("batch_%s_r%d_s%02d.csv", experiment, real, smp))
  if (file.exists(f)) { cat("exists, skipped:", f, "\n"); quit(status = 0) }
  cells <- if (cells_arg == "all") NULL else as.integer(strsplit(cells_arg, ",")[[1]])
  res <- run_harm_batch(experiment, real, smp, latent_scale, cells)
  tmp <- paste0(f, ".part"); utils::write.csv(res, tmp, row.names = FALSE); file.rename(tmp, f)
  cat(sprintf("%s  %d datasets  %.0f s  -> %s\n", format(Sys.time(), "%H:%M:%S"), nrow(res) / (length(ARMS) + 1), attr(res, "elapsed"), f))
}
