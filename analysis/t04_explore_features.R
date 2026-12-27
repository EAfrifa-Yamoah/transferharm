# =============================================================================
# t04_explore_features.R  EXPLORATORY, not part of the pre-specified design
# =============================================================================
# Question raised by the pilot: is the pooled forest protected from response
# shift because coordinates and spatial lags let it separate the two regions?
# Pooled (A2), source-only (A1) and target-only (A0) probability forests are
# refitted with (i) all nine features and (ii) the four covariates only, on
# pilot realisations 0 and 1, samples 1 and 2, balanced world (0.376).
# Usage: Rscript t04_explore_features.R
# =============================================================================
source("t01_design.R"); suppressPackageStartupMessages(library(ranger))
fit <- function(X, y, seed) ranger(x = X, y = factor(y, levels = c(0, 1)), num.trees = RF_TREES, probability = TRUE, min.node.size = 1, seed = seed, num.threads = 1)
pr <- function(m, X) predict(m, X, num.threads = 1)$predictions[, "1"]
grid <- expand.grid(df = c(0, 1, 3), dx = c(0, 1.5), n_t = c(50, 250), real = 0:1, smp = 1:2)
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) { g <- grid[i, ]
  ws <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(g$real, "S"), latent_scale = 0.376)
  wt <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(g$real, "T"), dx = g$dx, df = g$df, latent_scale = 0.376)
  ds <- build_transfer_dataset(ws, wt, g$real, g$smp, g$n_t)
  k <- ds$E$keep; tr <- ds$E$truth[k]; m <- function(p) mean((p[k] - tr)^2)
  a <- transfer_arms(ds, wt, 7000L + i, arms = c("A0", "A1", "A2"))                       # all nine features, as in E1
  ok <- min(sum(ds$T$y), sum(1 - ds$T$y)) >= 5                                              # same fallback rule as A0
  p0 <- if (ok) pr(fit(ds$T$X, ds$T$y, 100L + i), ds$E$X) else rep((sum(ds$T$y) + 0.5) / (length(ds$T$y) + 1), nrow(ds$E$X))
  p1 <- pr(fit(ds$S$X, ds$S$y, 200L + i), ds$E$X); p2 <- pr(fit(rbind(ds$S$X, ds$T$X), c(ds$S$y, ds$T$y), 300L + i), ds$E$X)
  rbind(data.frame(g, features = "all nine", logH_A1 = log(m(a$pred[, "A1"]) / m(a$pred[, "A0"])), logH_A2 = log(m(a$pred[, "A2"]) / m(a$pred[, "A0"])), risk_A0 = m(a$pred[, "A0"])),
        data.frame(g, features = "covariates only", logH_A1 = log(m(p1) / m(p0)), logH_A2 = log(m(p2) / m(p0)), risk_A0 = m(p0))) }))
utils::write.csv(res, file.path("..", "results", "summary", "exploratory_feature_sets.csv"), row.names = FALSE)
s <- stats::aggregate(cbind(logH_A1, logH_A2, risk_A0) ~ df + dx + n_t + features, res, mean)
s$H_source_only <- round(exp(s$logH_A1), 2); s$H_pooled <- round(exp(s$logH_A2), 2); s$risk_A0 <- round(s$risk_A0, 4)
print(s[order(s$features, s$dx, s$n_t, s$df), c("features", "dx", "n_t", "df", "risk_A0", "H_source_only", "H_pooled")], row.names = FALSE)
