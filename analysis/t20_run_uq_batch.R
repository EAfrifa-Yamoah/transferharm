# =============================================================================
# t20_run_uq_batch.R  one checkpointed batch of an uncertainty experiment (E3)
# =============================================================================
# A batch is one realisation and one target sample size: the eight shift
# combinations, 20 samples each. It writes two CSVs atomically:
#   tools_*.csv   one row per dataset, arm, tool and stratum
#   decomp_*.csv  natural variability, variance and squared bias per cell and arm
# Usage: Rscript t20_run_uq_batch.R <experiment> <realisation> <n_t> [latent_scale] [out_dir] [n_samples]
# =============================================================================
source("t01_design.R")
args <- commandArgs(trailingOnly = TRUE)
experiment <- args[1]; real <- as.integer(args[2]); n_block <- as.integer(args[3])
latent_scale <- if (length(args) >= 4) as.numeric(args[4]) else 1
out_dir <- if (length(args) >= 5) args[5] else file.path("..", "results", experiment)
n_samples <- if (length(args) >= 6) as.integer(args[6]) else NA

UQ_ARMS <- c("A0", "A2", "A7")

run_uq_batch <- function(experiment, real, n_block, latent_scale = 1, n_samples = NA) {
  full <- design_grid(experiment); grid <- full[full$n_t == n_block, , drop = FALSE]
  resp <- grid$response[1]; ns <- if (is.na(n_samples)) grid$samples[1] else n_samples
  ws <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(real, "S"), latent_scale = latent_scale)
  ev <- transfer_eval_cells(real)
  qd <- stats::quantile(ws$depth, c(0.01, 0.99)); qs <- stats::quantile(ws$sst[[1]], c(0.01, 0.99))
  worlds <- lapply(seq_len(nrow(grid)), function(i) make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(real, "T"),
              dx = grid$dx[i], df = grid$df[i], kappa = grid$kappa[i], latent_scale = latent_scale, recentre = grid$recentre[i]))
  P <- array(NA_real_, c(nrow(grid), length(UQ_ARMS), N_EVAL, ns)); tools <- list(); t0 <- proc.time()[3]
  uq_fun <- if (resp == "binary") transfer_uq_binary else transfer_uq_count
  for (s in seq_len(ns)) {
    src <- list()
    for (i in seq_len(nrow(grid))) {
      g <- grid[i, ]; wt <- worlds[[i]]; ci <- match(g$cell_id, full$cell_id)
      ds <- build_transfer_dataset(ws, wt, real, s, g$n_t, "random", resp, eval_idx = ev)
      if (is.null(src[[g$features]])) src[[g$features]] <- transfer_source(ds, forest_seed(real, s, 0L), g$features)
      fs <- forest_seed(real, s, ci)
      a <- transfer_arms(ds, wt, fs, src = src[[g$features]], arms = UQ_ARMS, keep.inbag = TRUE, trees = UQ_TREES,
                         quantreg = resp != "binary", features = g$features)
      uq <- uq_fun(ds, a)
      cov_in <- ds$E$X[, "depth"] >= qd[1] & ds$E$X[, "depth"] <= qd[2] & ds$E$X[, "sst"] >= qs[1] & ds$E$X[, "sst"] <= qs[2]
      dn <- apply(dist_km(ds$E$xy, ds$T$xy), 1, min); br <- stats::quantile(dn[ds$E$keep], c(1 / 3, 2 / 3))
      k <- ds$E$keep
      strata <- list(all = k, cov_in = k & cov_in, cov_out = k & !cov_in,
                     near = k & dn <= br[1], mid = k & dn > br[1] & dn <= br[2], far = k & dn > br[2])
      sc <- if (resp == "binary") transfer_uq_score(uq, ds$E$truth, a$pred, strata)
            else transfer_uq_score_count(uq, ds$E, a$pred, strata)
      mse0 <- mean((a$pred[k, "A0"] - ds$E$truth[k])^2)
      tools[[length(tools) + 1]] <- cbind(experiment = experiment, cell_id = g$cell_id, n_t = g$n_t, dx = g$dx, df = g$df,
        kappa = g$kappa, features = g$features, response = resp, latent_scale = latent_scale, real = real, sample = s, seed = fs, sc,
        mse_A0 = mse0, gate_w = a$diag$gate_w, fallback_A0 = a$diag$fallback_A0, d_recentre = wt$dials$d_recentre,
        prev_T = mean(wt$p[[1]]), mean_mu_T = mean(wt$mu[[1]]), row.names = NULL)
      pp <- a$pred; pp[!k, ] <- NA; P[i, , , s] <- t(pp)
    }
  }
  dec <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    wt <- worlds[[i]]; g <- grid[i, ]
    truth <- if (resp == "binary") as.numeric(wt$p[[1]][ev]) else elog1p_pois(as.numeric(wt$mu[[1]][ev]))
    noise <- if (resp == "binary") truth * (1 - truth) else {
      mu <- as.numeric(wt$mu[[1]][ev]); kk <- 0:(stats::qpois(1 - 1e-12, max(mu)) + 1L)
      vapply(mu, function(m) if (m > 0) sum(log1p(kk)^2 * stats::dpois(kk, m)) else 0, numeric(1)) - truth^2 }
    X <- covariates(wt, ev, 1L)
    cov_in <- X[, "depth"] >= qd[1] & X[, "depth"] <= qd[2] & X[, "sst"] >= qs[1] & X[, "sst"] <= qs[2]
    strata <- list(all = rep(TRUE, N_EVAL), cov_in = cov_in, cov_out = !cov_in)
    do.call(rbind, lapply(seq_along(UQ_ARMS), function(j) cbind(experiment = experiment, cell_id = g$cell_id, n_t = g$n_t,
      dx = g$dx, df = g$df, kappa = g$kappa, features = g$features, response = resp, latent_scale = latent_scale, real = real, n_samples = ns,
      arm = UQ_ARMS[j], transfer_decompose(P[i, j, , ], truth, noise, strata), row.names = NULL)))
  }))
  list(tools = do.call(rbind, tools), decomp = dec, elapsed = proc.time()[3] - t0)
}

if (!interactive() && !is.na(experiment)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  tag <- sprintf("%s_r%d_n%03d", experiment, real, n_block)
  f1 <- file.path(out_dir, paste0("tools_", tag, ".csv")); f2 <- file.path(out_dir, paste0("decomp_", tag, ".csv"))
  if (file.exists(f1) && file.exists(f2)) { cat("exists, skipped:", tag, "\n"); quit(status = 0) }
  r <- run_uq_batch(experiment, real, n_block, latent_scale, n_samples)
  utils::write.csv(r$decomp, paste0(f2, ".part"), row.names = FALSE); file.rename(paste0(f2, ".part"), f2)
  utils::write.csv(r$tools, paste0(f1, ".part"), row.names = FALSE); file.rename(paste0(f1, ".part"), f1)
  cat(sprintf("%s  %s  %d datasets  %.0f s\n", format(Sys.time(), "%H:%M:%S"), tag, length(unique(paste(r$tools$cell_id, r$tools$sample))), r$elapsed))
}
