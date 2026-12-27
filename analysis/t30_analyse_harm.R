# =============================================================================
# t30_analyse_harm.R  harm index, break-even and diagnostics for E1 or C1
# =============================================================================
# The inferential unit is the field realisation: datasets are averaged to the
# realisation before any interval is formed. Every table is written to
# results/summary/ and nothing is typed by hand.
# Usage: Rscript t30_analyse_harm.R <experiment> [max_realisation]
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
experiment <- if (length(args) >= 1) args[1] else "E1"
max_real <- if (length(args) >= 2) as.integer(args[2]) else 5L
tag <- if (max_real < 5L) sprintf("%s_pilot", experiment) else experiment
root <- file.path("..", "results"); out <- file.path(root, "summary"); dir.create(out, showWarnings = FALSE)
files <- list.files(file.path(root, experiment), pattern = "^batch_.*\\.csv$", recursive = TRUE, full.names = TRUE)
rd <- function(f) { x <- utils::read.csv(f); if (is.null(x$features)) x$features <- "all"; x }   # batches run before Amendment 01 have no features column
d <- lapply(files, rd); cn <- Reduce(intersect, lapply(d, names)); d <- do.call(rbind, lapply(d, function(x) x[, cn])); d <- d[d$real <= max_real, ]
key <- c("latent_scale", "cell_id", "n_t", "dx", "df", "kappa", "real", "sample")
ref <- d[d$arm == "A0", c(key, "mse_truth")]; names(ref)[names(ref) == "mse_truth"] <- "mse_A0"
d <- merge(d, ref, by = key); d$logH <- log(d$mse_truth / d$mse_A0)
cat(sprintf("%s: %d batches, %d datasets, realisations %s, arms %s\n", tag, length(files), nrow(ref),
            paste(sort(unique(d$real)), collapse = ","), paste(sort(unique(d$arm)), collapse = " ")))
ckey <- c("latent_scale", "cell_id", "n_t", "dx", "df", "kappa", "arm")

# ---- realisation level means, then cell summaries with Monte Carlo standard errors
rl <- stats::aggregate(cbind(logH, mse_truth) ~ latent_scale + cell_id + n_t + dx + df + kappa + arm + real, d, mean)
cell <- do.call(data.frame, stats::aggregate(logH ~ latent_scale + cell_id + n_t + dx + df + kappa + arm, rl,
          function(z) c(mean = mean(z), se = stats::sd(z) / sqrt(length(z)), n_real = length(z))))
names(cell) <- sub("logH\\.", "logH_", names(cell)); cell$H <- exp(cell$logH_mean)
cell$lo <- exp(cell$logH_mean - stats::qt(0.975, pmax(cell$logH_n_real - 1, 1)) * cell$logH_se)
cell$hi <- exp(cell$logH_mean + stats::qt(0.975, pmax(cell$logH_n_real - 1, 1)) * cell$logH_se)
extra <- stats::aggregate(cbind(fallback_A0, gate_w, response_gap, prev_S, prev_T, smd_depth, lag75_empty) ~ latent_scale + cell_id,
                          d[d$arm == "A0", ], mean)
cell <- merge(cell, extra, by = c("latent_scale", "cell_id"))
utils::write.csv(cell, file.path(out, paste0(tag, "_cells.csv")), row.names = FALSE)
arms <- setdiff(sort(unique(cell$arm)), "A0")
cat("\nMonte Carlo standard error of log H per cell (realisation level), by arm: median and share above 0.05\n")
print(round(t(sapply(arms, function(a) { s <- cell$logH_se[cell$arm == a]; c(median = stats::median(s), share_above_0.05 = mean(s > 0.05)) })), 3))

# ---- break-even target sample size: where mean log H crosses zero from below
be <- do.call(rbind, lapply(split(cell[cell$arm != "A0", ], list(cell$latent_scale[cell$arm != "A0"], cell$dx[cell$arm != "A0"],
        cell$df[cell$arm != "A0"], cell$kappa[cell$arm != "A0"], cell$arm[cell$arm != "A0"]), drop = TRUE), function(g) {
  g <- g[order(g$n_t), ]; y <- g$logH_mean; x <- log(g$n_t); up <- which(y[-length(y)] <= 0 & y[-1] > 0)
  n_star <- if (all(y > 0)) -Inf else if (all(y <= 0)) Inf else if (length(up)) exp(x[up[1]] - y[up[1]] * (x[up[1] + 1] - x[up[1]]) / (y[up[1] + 1] - y[up[1]])) else NA
  data.frame(g[1, c("latent_scale", "dx", "df", "kappa", "arm")], break_even_n = n_star,
             status = if (is.infinite(n_star) && n_star < 0) "harm at every n" else if (is.infinite(n_star)) "no harm up to 250" else if (is.na(n_star)) "non monotone" else "crosses") }))
utils::write.csv(be, file.path(out, paste0(tag, "_breakeven.csv")), row.names = FALSE)
cat("\nBreak-even status by arm (count of dial combinations):\n"); print(table(be$arm, be$status, be$latent_scale))

# ---- response surface of log H (realisation level), one model per arm and latent scale
if (requireNamespace("mgcv", quietly = TRUE) && length(unique(rl$real)) >= 3) {
  co <- do.call(rbind, lapply(split(rl[rl$arm != "A0", ], list(rl$arm[rl$arm != "A0"], rl$latent_scale[rl$arm != "A0"]), drop = TRUE), function(g) {
    g$logn <- log(g$n_t); g$fdx <- factor(g$dx); g$fdf <- factor(g$df); g$fk <- factor(g$kappa, levels = c(1, sort(setdiff(unique(g$kappa), 1)))); g$fr <- factor(g$real)
    m <- mgcv::gam(logH ~ s(logn, k = 4) + fdx + fdf + fk + fdx:fdf + fdx:fk + fdf:fk + s(fr, bs = "re"), data = g, method = "REML")
    s <- summary(m); data.frame(arm = g$arm[1], latent_scale = g$latent_scale[1], term = rownames(s$p.table), estimate = s$p.table[, 1],
                                se = s$p.table[, 2], p = s$p.table[, 4], dev_expl = s$dev.expl, row.names = NULL) }))
  utils::write.csv(co, file.path(out, paste0(tag, "_surface_coefs.csv")), row.names = FALSE)
}

# ---- pre-specified hypotheses (realisation level paired contrasts)
ci <- function(z) { z <- z[is.finite(z)]; m <- mean(z); se <- stats::sd(z) / sqrt(length(z)); q <- stats::qt(0.975, max(length(z) - 1, 1))
  c(estimate = m, lo = m - q * se, hi = m + q * se, n_real = length(z)) }
wide <- stats::reshape(rl[, c("latent_scale", "cell_id", "n_t", "dx", "df", "kappa", "real", "arm", "logH")],
                       idvar = c("latent_scale", "cell_id", "n_t", "dx", "df", "kappa", "real"), timevar = "arm", direction = "wide")
hyp <- do.call(rbind, lapply(sort(unique(wide$latent_scale)), function(ls) { w <- wide[wide$latent_scale == ls, ]
  byreal <- function(sel, col) tapply(col[sel], w$real[sel], mean)
  h1 <- w$df >= 0.5 & w$n_t >= 50
  h2a <- w$dx > 0 & w$df == 0 & w$kappa == 1; h2b <- w$dx == 0 & w$df > 0 & w$kappa == 1
  k1 <- w[w$kappa == 1, c("n_t", "dx", "df", "real", "logH.A6b")]; names(k1)[5] <- "ref"
  kk <- merge(w[w$kappa != 1, c("n_t", "dx", "df", "kappa", "real", "logH.A6b")], k1)
  rbind(data.frame(latent_scale = ls, hypothesis = "H1 pooled A2: mean log H where df >= 0.5 and n >= 50 (predicted > 0)", t(ci(byreal(h1, w$logH.A2)))),
        data.frame(latent_scale = ls, hypothesis = "H2a weighted A4 minus pooled A2, covariate shift alone (predicted < 0)", t(ci(byreal(h2a, w$logH.A4 - w$logH.A2)))),
        data.frame(latent_scale = ls, hypothesis = "H2b weighted A4 minus pooled A2, response shift alone (predicted 0)", t(ci(byreal(h2b, w$logH.A4 - w$logH.A2)))),
        data.frame(latent_scale = ls, hypothesis = "H3 pseudo-labels A6b: kappa != 1 minus kappa = 1 (predicted > 0)", t(ci(tapply(kk$logH.A6b - kk$ref, kk$real, mean))))) }))
utils::write.csv(hyp, file.path(out, paste0(tag, "_hypotheses.csv")), row.names = FALSE)
cat("\nPre-specified hypotheses (log H scale, 95% interval over realisations):\n"); print(cbind(hyp[, 1:2], round(hyp[, 3:6], 3)), row.names = FALSE)

# ---- Q2: can harm be predicted from the data in hand? (dataset level, descriptive)
auc <- function(y, p) { ok <- is.finite(p); y <- y[ok]; p <- p[ok]; n1 <- sum(y); n0 <- length(y) - n1
  if (n1 == 0 || n0 == 0) return(NA); r <- rank(p); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
dg <- do.call(rbind, lapply(sort(unique(d$latent_scale)), function(ls) do.call(rbind, lapply(c("A1", "A2"), function(a) {
  x <- d[d$arm == a & d$latent_scale == ls, ]; x$cal_dev <- abs(x$cal_int) + abs(x$cal_slope - 1); x$src_excess <- x$src_mse_T - x$obs_T * (1 - x$obs_T)
  do.call(rbind, lapply(c("di_mean", "di_outside", "cal_dev", "src_excess"), function(v) data.frame(latent_scale = ls, arm = a, diagnostic = v,
    spearman = suppressWarnings(stats::cor(x[[v]], x$logH, method = "spearman", use = "complete.obs")),
    auc_flag_harm = auc(as.integer(x$logH > 0), x[[v]]), share_harm = mean(x$logH > 0), n = sum(is.finite(x[[v]]))))) }))))
utils::write.csv(dg, file.path(out, paste0(tag, "_diagnostics.csv")), row.names = FALSE)
cat("\nDiagnostic skill (dataset level):\n"); print(cbind(dg[, 1:3], round(dg[, 4:6], 3), n = dg$n), row.names = FALSE)
g7 <- merge(d[d$arm == "A7", c(key, "mse_truth")], d[d$arm == "A2", c(key, "mse_truth")], by = key, suffixes = c("_A7", "_A2")); g7 <- merge(g7, ref, by = key)
g7$regret <- g7$mse_truth_A7 / pmin(g7$mse_A0, g7$mse_truth_A2) - 1
gr <- stats::aggregate(regret ~ latent_scale + n_t, g7, function(z) round(mean(z), 3)); utils::write.csv(gr, file.path(out, paste0(tag, "_gate_regret.csv")), row.names = FALSE)
cat("\nGate regret (A7 risk over the better of A0 and A2, minus 1), by target n:\n"); print(gr, row.names = FALSE)
cat("\nMean H by arm, target n and latent scale (all dial combinations pooled):\n")
print(round(tapply(cell$logH_mean, list(cell$arm, cell$n_t, cell$latent_scale), function(z) exp(mean(z))), 2))
