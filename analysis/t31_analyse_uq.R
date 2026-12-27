# =============================================================================
# t31_analyse_uq.R  detectability matrix and error components for E3 or C3
# =============================================================================
# Spread-skill ratio = sqrt(mean reported variance / mean squared error against
# the latent truth). The inferential unit is the realisation. Shift effects are
# main effects of the 2 x 2 x 2 factorial, computed within each realisation.
# Usage: Rscript t31_analyse_uq.R <experiment>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE); experiment <- if (length(args) >= 1) args[1] else "E3"
root <- file.path("..", "results"); out <- file.path(root, "summary"); dir.create(out, showWarnings = FALSE)
rd <- function(pat) do.call(rbind, lapply(list.files(file.path(root, experiment), pattern = pat, recursive = TRUE, full.names = TRUE), utils::read.csv))
tl <- rd("^tools_.*\\.csv$"); dc <- rd("^decomp_.*\\.csv$"); binary <- experiment %in% c("E3", "E3p")
if (is.null(tl$features)) tl$features <- "all"; if (is.null(dc$features)) dc$features <- "all"
if (!binary) tl$tool <- paste0(tl$tool, ifelse(tl$target == "y", "_y", ifelse(tl$target == "p", "_p", "")))
tl$log_ssr <- 0.5 * log(tl$mean_var / tl$mse); tl$log_var <- log(tl$mean_var); tl$log_H <- log(tl$mse / tl$mse_A0); tl$log_mse <- log(tl$mse)
cat(sprintf("%s: %d datasets, realisations %s\n", experiment, nrow(unique(tl[, c("cell_id", "real", "sample")])), paste(sort(unique(tl$real)), collapse = ",")))
meas <- c("log_ssr", "log_var", "log_H", "log_mse", "cov80", "cov90", "cov95", "abs_err", "rank_cor", if (!binary) c("width90", "inf95"))
id <- c("features", "cell_id", "n_t", "dx", "df", "kappa", "arm", "tool", "stratum", "real")
rl <- stats::aggregate(tl[, meas], tl[, id], function(z) { z <- z[is.finite(z)]; if (length(z)) mean(z) else NA })
ci <- function(z) { z <- unname(z[is.finite(z)]); if (length(z) < 2) return(c(est = if (length(z)) z[1] else NA, lo = NA, hi = NA))
  m <- mean(z); h <- stats::qt(0.975, length(z) - 1) * stats::sd(z) / sqrt(length(z)); c(est = m, lo = m - h, hi = m + h) }

# ---- cell table: every tool, arm and stratum
cellt <- do.call(rbind, lapply(split(rl, rl[, setdiff(id, "real")], drop = TRUE), function(g) data.frame(g[1, setdiff(id, "real")],
  ssr = exp(mean(g$log_ssr, na.rm = TRUE)), cov80 = mean(g$cov80, na.rm = TRUE), cov90 = mean(g$cov90, na.rm = TRUE), cov95 = mean(g$cov95, na.rm = TRUE),
  abs_err = mean(g$abs_err, na.rm = TRUE), rank_cor = mean(g$rank_cor, na.rm = TRUE),
  width90 = if (!binary) mean(g$width90, na.rm = TRUE) else NA, inf95 = if (!binary) mean(g$inf95, na.rm = TRUE) else NA, n_real = nrow(g))))
utils::write.csv(cellt, file.path(out, paste0(experiment, "_uq_cells.csv")), row.names = FALSE)

# ---- detectability matrix: main effect of switching each shift on, per tool (stratum all)
a <- rl[rl$stratum == "all", ]
eff <- function(g, v, m) { on <- tapply(g[[m]][g[[v]] != min(g[[v]])], g$real[g[[v]] != min(g[[v]])], mean, na.rm = TRUE)
  off <- tapply(g[[m]][g[[v]] == min(g[[v]])], g$real[g[[v]] == min(g[[v]])], mean, na.rm = TRUE); r <- intersect(names(on), names(off)); ci(on[r] - off[r]) }
det <- do.call(rbind, lapply(split(a, list(a$features, a$arm, a$tool, a$n_t), drop = TRUE), function(g) do.call(rbind, lapply(c("dx", "df", "kappa"), function(v)
  do.call(rbind, lapply(intersect(c("log_ssr", "log_var", "cov90", "abs_err"), meas), function(m) { e <- eff(g, v, m)
    data.frame(features = g$features[1], arm = g$arm[1], tool = g$tool[1], n_t = g$n_t[1], shift = c(dx = "covariate", df = "response", kappa = "dependence")[[v]],
               measure = m, effect = e[["est"]], lo = e[["lo"]], hi = e[["hi"]]) }))))))
det <- det[is.finite(det$effect), ]; rownames(det) <- NULL
utils::write.csv(det, file.path(out, paste0(experiment, "_detectability.csv")), row.names = FALSE)

# ---- baseline (no shift) and under each single shift: spread-skill ratio and 90% coverage, arm A2
single <- function(g) ifelse(g$dx == 0 & g$df == 0 & g$kappa == 1, "none", ifelse(g$dx > 0 & g$df == 0 & g$kappa == 1, "covariate",
           ifelse(g$dx == 0 & g$df > 0 & g$kappa == 1, "response", ifelse(g$dx == 0 & g$df == 0 & g$kappa != 1, "dependence", NA))))
a$cond <- single(a); s2 <- a[!is.na(a$cond), ]
prof <- stats::aggregate(cbind(ssr = exp(log_ssr), cov90, abs_err, rank_cor) ~ features + arm + tool + n_t + cond, s2, mean, na.action = stats::na.pass)
utils::write.csv(prof, file.path(out, paste0(experiment, "_profiles.csv")), row.names = FALSE)
show <- function(arm, m) { p <- prof[prof$arm == arm, ]; w <- tapply(p[[m]], list(paste(substr(p$features, 1, 3), p$tool, sprintf("n%03d", p$n_t)), factor(p$cond, c("none", "covariate", "response", "dependence"))), mean); round(w, 2) }
cat("\nSpread-skill ratio, pooled arm A2 (1 is honest, below 1 overconfident), by single shift:\n"); print(show("A2", "ssr"))
cat("\nCoverage at nominal 90%, pooled arm A2 (tools ending _y: a new observation; all others: the latent truth):\n"); print(show("A2", "cov90"))
cat("\nMean absolute error against the latent truth, pooled arm A2:\n"); print(show("A2", "abs_err"))
cat("\nRank correlation of reported uncertainty with true absolute error, pooled arm A2:\n"); print(show("A2", "rank_cor"))

# ---- does stated uncertainty flag harmful pooling? (dataset level)
auc <- function(y, p) { ok <- is.finite(p); y <- y[ok]; p <- p[ok]; n1 <- sum(y); n0 <- length(y) - n1
  if (n1 < 5 || n0 < 5) return(NA); r <- rank(p); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
x <- tl[tl$stratum == "all" & tl$arm == "A2", ]
base <- x[!duplicated(x[, c("cell_id", "real", "sample")]), c("cell_id", "real", "sample", "mse", "mse_A0")]   # cell_id carries the feature set
if (binary) base <- x[x$tool == "U1", c("cell_id", "real", "sample", "mse", "mse_A0")]
names(base)[4] <- "mse_A2"; if (!binary) x$mean_var <- ifelse(is.finite(x$mean_var), x$mean_var, x$width90)   # interval tools: width stands in for variance
x <- merge(x[, c("features", "cell_id", "n_t", "real", "sample", "tool", "mean_var")], base); x$harm <- as.integer(x$mse_A2 > x$mse_A0)
hd <- do.call(rbind, lapply(split(x, list(x$features, x$tool, x$n_t), drop = TRUE), function(g) data.frame(features = g$features[1], tool = g$tool[1], n_t = g$n_t[1],
        auc_flag_harm = auc(g$harm, g$mean_var), share_harm = mean(g$harm), n = nrow(g))))
hd <- hd[is.finite(hd$auc_flag_harm), ]; utils::write.csv(hd, file.path(out, paste0(experiment, "_harm_detection.csv")), row.names = FALSE)
if (!binary) { cat("\nMean width of the 90% interval (log1p scale), pooled arm A2:\n"); pw <- stats::aggregate(width90 ~ features + tool + n_t + cond, s2[s2$arm == "A2", ], mean)
  print(round(tapply(pw$width90, list(paste(substr(pw$features, 1, 3), pw$tool, sprintf("n%03d", pw$n_t)), factor(pw$cond, c("none", "covariate", "response", "dependence"))), mean), 2)) }
cat("\nDoes the reported uncertainty (variance, or interval width) of the pooled arm flag datasets where pooling harmed?\n"); print(cbind(hd[, 1:3], round(hd[, 4:5], 3), n = hd$n), row.names = FALSE)

# ---- error components
dcm <- stats::aggregate(cbind(N, V, B2, mse) ~ features + cell_id + n_t + dx + df + kappa + arm + stratum, dc, mean)
dcm$share_B2 <- dcm$B2 / (dcm$V + dcm$B2); utils::write.csv(dcm, file.path(out, paste0(experiment, "_components.csv")), row.names = FALSE)
cat("\nError components (stratum all), pooled arm A2: variance V, squared bias B2 and its share of V + B2\n")
print(cbind(dcm[dcm$arm == "A2" & dcm$stratum == "all", c("features", "n_t", "dx", "df", "kappa")], round(dcm[dcm$arm == "A2" & dcm$stratum == "all", c("N", "V", "B2", "share_B2")], 4)), row.names = FALSE)

# ---- H4 and H5: response shift alone (no covariate shift, kappa 1), paired within realisation
# H4: label-free tools do not raise their reported uncertainty, so their spread-skill ratio falls.
# H5: calibration on target labels (U6) keeps coverage under response shift at n of 50, not at n of 10.
r1 <- rl[rl$stratum == "all" & rl$dx == 0 & rl$kappa == 1, ]
h45 <- do.call(rbind, lapply(split(r1, list(r1$features, r1$arm, r1$tool, r1$n_t), drop = TRUE), function(g) {
  on <- g[g$df > 0, ]; off <- g[g$df == 0, ]; m <- merge(on, off, by = "real", suffixes = c(".on", ".off")); if (!nrow(m)) return(NULL)
  f <- function(v) { e <- ci(m[[paste0(v, ".on")]] - m[[paste0(v, ".off")]]); stats::setNames(e, paste0("d_", v, c("", "_lo", "_hi"))) }
  data.frame(features = g$features[1], arm = g$arm[1], tool = g$tool[1], n_t = g$n_t[1], t(f("log_var")), t(f("log_ssr")), t(f("cov90")), t(f("log_mse")),
             H_off = exp(mean(m$log_H.off)), H_on = exp(mean(m$log_H.on)),
             ssr_off = exp(mean(m$log_ssr.off)), ssr_on = exp(mean(m$log_ssr.on)), cov90_off = mean(m$cov90.off), cov90_on = mean(m$cov90.on),
             mse_ratio = exp(mean(m$log_ssr.off - m$log_ssr.on) * 2 + mean(m$log_var.on - m$log_var.off)), n_real = nrow(m)) }))
rownames(h45) <- NULL; utils::write.csv(h45, file.path(out, paste0(experiment, "_H4_H5_response_shift.csv")), row.names = FALSE)
cat("\nResponse shift alone, on minus off (d_log_var: change in log reported variance; mse_ratio: true squared error on / off):\n")
k <- is.finite(h45$d_log_var) | is.finite(h45$d_cov90); op <- options(width = 200)
print(cbind(h45[k, c("features", "arm", "tool", "n_t")], round(h45[k, c("d_log_var", "d_log_var_lo", "d_log_var_hi", "mse_ratio", "ssr_off", "ssr_on", "cov90_off", "cov90_on")], 2)), row.names = FALSE); options(op)

# ---- H5, point-prediction form: does recalibration lower the error of the pooled arm? (binary only)
# Paired within realisation: log of (mean absolute error of the recalibrated prediction / raw prediction), no covariate shift, kappa 1.
if (binary) {
  r2 <- rl[rl$stratum == "all" & rl$dx == 0 & rl$kappa == 1 & rl$arm == "A2" & rl$tool %in% c("U1", "U4", "U5", "U6"), c("features", "n_t", "df", "real", "tool", "abs_err")]
  w <- stats::reshape(r2, idvar = c("features", "n_t", "df", "real"), timevar = "tool", direction = "wide")
  rc <- do.call(rbind, lapply(split(w, list(w$features, w$n_t, w$df), drop = TRUE), function(g) do.call(rbind, lapply(c("U4", "U5", "U6"), function(tl2) {
    e <- ci(log(g[[paste0("abs_err.", tl2)]] / g$abs_err.U1)); data.frame(features = g$features[1], n_t = g$n_t[1], response_shift = g$df[1], tool = tl2,
      ratio = exp(e[["est"]]), lo = exp(e[["lo"]]), hi = exp(e[["hi"]]), raw_abs_err = mean(g$abs_err.U1), n_real = nrow(g)) }))))
  rownames(rc) <- NULL; utils::write.csv(rc, file.path(out, paste0(experiment, "_recalibration_error.csv")), row.names = FALSE)
  cat("\nRecalibrated over raw mean absolute error of the pooled arm (below 1: recalibration helps):\n")
  print(cbind(rc[, 1:4], round(rc[, 5:8], 3), n = rc$n_real), row.names = FALSE)
}
