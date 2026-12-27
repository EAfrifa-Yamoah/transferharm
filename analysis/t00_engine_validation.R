# =============================================================================
# t00_engine_validation.R  (experiment E0, gate G1 of the transfer study)
# =============================================================================
# Prints PASS/FAIL for: identity with make_world when dials are off, isolation of
# each dial, determinism, and the calibration report (prevalence, variance
# shares, oracle skill). Usage: Rscript t00_engine_validation.R
# =============================================================================
suppressPackageStartupMessages({library(marineSim); library(transferHarm)}); stopifnot("marineSim 2.3.0 or later is required" = utils::packageVersion("marineSim") >= "2.3.0")
ok <- function(cond, msg) { cat(sprintf("[%s] %s\n", if (isTRUE(cond)) "PASS" else "FAIL", msg)); invisible(isTRUE(cond)) }
res <- logical(0)

cat("== 1. Dials off: identical to make_world ==\n")
for (st in c(TRUE, FALSE)) for (nt in c(1L, 3L)) {
  a <- make_world(st, 80, nt, seed = 4242L); b <- make_world_shift(st, 80, nt, seed = 4242L)
  res <- c(res, ok(all(vapply(names(a), function(k) identical(a[[k]], b[[k]]), logical(1))),
                   sprintf("stationary=%s, n_time=%d: every element identical", st, nt)))
}

cat("\n== 2. Dial isolation (one dial moved at a time, same seed) ==\n")
sd0 <- 777L
w0 <- make_world_shift(TRUE, 80, 1L, seed = sd0)
resp_fun <- function(w, df = 0) {            # covariate part of eta under a given optimum shift
  z_s <- -0.55 / (2 * DEPTH_QUAD); z_t <- z_s + df * NICHE_WIDTH
  0.10 - DEPTH_QUAD * (z_t^2 - z_s^2) + (-0.55 + 2 * DEPTH_QUAD * (z_t - z_s)) * w$depth - DEPTH_QUAD * w$depth^2 +
    0.45 * w$subst - 0.30 * w$wave + 0.22 * w$depth * w$wave - 0.45 * w$sst[[1]]
}
wx <- make_world_shift(TRUE, 80, 1L, seed = sd0, dx = 1.5)
res <- c(res, ok(max(abs(wx$depth - w0$depth - 1.5)) < 1e-12 && max(abs(wx$sst[[1]] - w0$sst[[1]] - 1.5)) < 1e-12,
                 "covariate dial: depth and SST move by exactly dx"))
res <- c(res, ok(identical(wx$subst, w0$subst) && identical(wx$wave, w0$wave) && identical(wx$spatial_re, w0$spatial_re) &&
                   identical(wx$persist, w0$persist) && identical(wx$struct, w0$struct),
                 "covariate dial: other covariates, latent fields and habitat mask unchanged"))
res <- c(res, ok(max(abs(wx$eta[[1]] - resp_fun(wx, 0) - wx$spatial_re - wx$persist)) < 1e-10,
                 "covariate dial: the response function is unchanged (pure covariate shift)"))
wf <- make_world_shift(TRUE, 80, 1L, seed = sd0, df = 1)
res <- c(res, ok(identical(wf$depth, w0$depth) && identical(wf$sst, w0$sst) && identical(wf$spatial_re, w0$spatial_re) &&
                   identical(wf$persist, w0$persist), "response dial: covariates and latent fields unchanged"))
zz <- seq(-6, 8, by = 0.001)
pk <- function(df) { z_s <- -0.55 / (2 * DEPTH_QUAD); z_t <- z_s + df * NICHE_WIDTH
  f <- -DEPTH_QUAD * (z_t^2 - z_s^2) + (-0.55 + 2 * DEPTH_QUAD * (z_t - z_s)) * zz - DEPTH_QUAD * zz^2; c(zz[which.max(f)], max(f)) }
res <- c(res, ok(abs((pk(1)[1] - pk(0)[1]) - NICHE_WIDTH) < 2e-3 && abs(pk(1)[2] - pk(0)[2]) < 1e-6,
                 sprintf("response dial: optimum moves by one niche width (%.3f), peak height unchanged", pk(1)[1] - pk(0)[1])))
res <- c(res, ok(max(abs(wf$eta[[1]] - resp_fun(wf, 1) - wf$spatial_re - wf$persist)) < 1e-10 &&
                   realised_shift(w0, wf)$response_gap > 0.02, "response dial: only the response function changes"))
wk <- make_world_shift(TRUE, 80, 1L, seed = sd0, kappa = 2); wh <- make_world_shift(TRUE, 80, 1L, seed = sd0, kappa = 0.5)
res <- c(res, ok(identical(wk$depth, w0$depth) && identical(wk$sst, w0$sst) && identical(wk$persist, w0$persist) &&
                   identical(wk$b_depth, w0$b_depth), "dependence dial: covariates, coefficients and persistent effect unchanged"))
res <- c(res, ok(abs(sd(as.vector(wk$spatial_re)) - 2.55) < 1e-6 && abs(sd(as.vector(wh$spatial_re)) - 2.55) < 1e-6,
                 "dependence dial: marginal sd of the latent field unchanged (2.55)"))
allxy <- cell_xy(seq_len(GRID^2)); sub <- seq(1, GRID^2, by = 3)
rng <- function(w) tf_variogram(allxy[sub, ], as.vector(w$spatial_re)[sub])$a
r_h <- rng(wh); r_1 <- rng(w0); r_k <- rng(wk)
res <- c(res, ok(r_h < r_1 && r_1 < r_k, sprintf("dependence dial: fitted range rises with kappa (%.0f < %.0f < %.0f km)", r_h, r_1, r_k)))
wd <- make_world_shift(TRUE, 80, 1L, seed = sd0, d0 = 1)
res <- c(res, ok(max(abs(wd$eta[[1]] - w0$eta[[1]] - 1)) < 1e-12, "intercept dial: linear predictor moves by exactly d0"))
ws0 <- make_world_shift(TRUE, 80, 1L, seed = sd0, latent_scale = 0)
res <- c(res, ok(max(abs(ws0$eta[[1]] - resp_fun(ws0, 0))) < 1e-10, "latent_scale = 0 leaves a covariate-only truth"))

cat("\n== 3. Determinism and seeds ==\n")
ev <- transfer_eval_cells(0); wsr <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(0, "S"))
wtr <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(0, "T"), df = 0.5)
d1 <- build_transfer_dataset(wsr, wtr, 0, 1, 50); d2 <- build_transfer_dataset(wsr, wtr, 0, 1, 50)
res <- c(res, ok(identical(d1, d2), "dataset build is deterministic"))
a1 <- transfer_arms(d1, wtr, 11L); a2 <- transfer_arms(d2, wtr, 11L)
res <- c(res, ok(identical(a1$pred, a2$pred), "all arms are deterministic given the seed"))
d3 <- build_transfer_dataset(wsr, wtr, 0, 2, 50)
res <- c(res, ok(!identical(d1$T$site, d3$T$site) && identical(d1$E$idx, d3$E$idx),
                 "samples differ in sites but share the evaluation cells of the realisation"))
dA <- build_transfer_dataset(wsr, make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(0, "T"), df = 1), 0, 1, 50)
res <- c(res, ok(identical(d1$T$site, dA$T$site) && identical(d1$S$y, dA$S$y),
                 "cells of the design share sites and the source sample (common random numbers)"))
res <- c(res, ok(min(d1$T$xy[, 1]) > max(d1$S$xy[, 1]) + 500, "regions never share a neighbourhood"))
res <- c(res, ok(abs(elog1p_pois(3) - sum(log1p(0:200) * dpois(0:200, 3))) < 1e-10 && elog1p_pois(0) == 0,
                 "expected log1p count is exact"))

cat("\n== 4. Leakage ==\n")
yp <- d1; yp$E$y <- 1 - yp$E$y; yp$E$truth <- runif(length(yp$E$truth))
res <- c(res, ok(identical(transfer_arms(yp, wtr, 11L)$pred, a1$pred), "no arm sees held out responses or the latent truth"))
yq <- d1; yq$T$y[1] <- 1 - yq$T$y[1]
res <- c(res, ok(!identical(transfer_arms(yq, wtr, 11L)$pred[, "A0"], a1$pred[, "A0"]), "non vacuity: a target label change moves predictions"))

cat("\n== 5. Calibration report (16 realisations, source world) ==\n")
cal <- do.call(rbind, lapply(0:15, function(r) do.call(rbind, lapply(c(1, 0.5, 0.376), function(ls) {
  w <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(r, "S"), latent_scale = ls)
  y <- as.vector(w$y[[1]]); p <- as.vector(w$p[[1]]); pc <- as.vector(w$struct * plogis(resp_fun(w, 0)))
  au <- function(y, p) { r <- rank(p); n1 <- sum(y == 1); n0 <- length(y) - n1; (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
  lat <- as.vector(w$spatial_re + w$persist); eta <- as.vector(w$eta[[1]])
  data.frame(latent_scale = ls, prevalence = mean(p), cov_share = var(as.vector(resp_fun(w, 0))) / var(eta),
             latent_share = var(lat) / var(eta), auc_oracle = au(y, p), auc_cov_only = au(y, pc), mean_count = mean(w$mu[[1]]))
}))))
print(round(aggregate(. ~ latent_scale, cal, mean), 3))
cat(sprintf("\n%d of %d checks passed\n", sum(res), length(res)))
if (!all(res)) quit(status = 1)
