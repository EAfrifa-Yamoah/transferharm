# =============================================================================
# t32_analyse_harm_amended.R  harm map under Amendment 01 (feature-set factor)
# =============================================================================
# Binary family: E1 (all features, df 0 to 1, full kappa) + E1b (all features,
# df 2 and 3) + E1c (covariates only, df 0 to 3) and, from Amendment 02, E1d
# (covariates plus region indicator) + E1e and E1f (kappa 0.5 and 2 in the
# E1b and E1c cells). Count family: C1.
# H is always relative to target-only (A0) fitted on the SAME feature set.
# The inferential unit is the field realisation. Realisations 0 and 1 informed
# Amendment 01, so H1a to H1c are tested on realisations 2 to 7 (confirmatory)
# and reported on all eight as secondary. The region cells were never piloted.
# The descriptive rows for the stacked and pseudo-observation arms (A5, A6a) were added on
# 16 December 2026, after the results had been seen. They are estimates, not tests.
# Usage: Rscript t32_analyse_harm_amended.R <binary|count>
# =============================================================================
args <- commandArgs(trailingOnly = TRUE); family <- if (length(args) >= 1) args[1] else "binary"
exps <- if (family == "binary") c("E1", "E1b", "E1c", "E1d", "E1e", "E1f") else "C1"; tag <- if (family == "binary") "E1_amended" else "C1"
root <- file.path("..", "results"); out <- file.path(root, "summary"); dir.create(out, showWarnings = FALSE)
rd <- function(f) { x <- utils::read.csv(f); if (is.null(x$features)) x$features <- "all"; x }
files <- unlist(lapply(exps, function(e) list.files(file.path(root, e), pattern = "^batch_.*\\.csv$", recursive = TRUE, full.names = TRUE)))
d <- lapply(files, rd); cn <- Reduce(intersect, lapply(d, names)); d <- do.call(rbind, lapply(d, function(x) x[, cn]))
key <- c("latent_scale", "features", "cell_id", "n_t", "dx", "df", "kappa", "real", "sample")
ref <- d[d$arm == "A0", c(key, "mse_truth")]; names(ref)[names(ref) == "mse_truth"] <- "mse_A0"
d <- merge(d, ref, by = key); d$logH <- log(d$mse_truth / d$mse_A0); d$logR <- log(d$mse_truth)
cat(sprintf("%s: %d batch files, %d datasets, realisations %s\n", tag, length(files), nrow(ref), paste(sort(unique(d$real)), collapse = ",")))
print(table(features = ref$features, df = ref$df))

# ---- realisation-level means, then cell summaries (all six realisations)
rl <- stats::aggregate(cbind(logH, logR) ~ latent_scale + features + cell_id + n_t + dx + df + kappa + arm + real, d, mean)
summ <- function(x) do.call(data.frame, stats::aggregate(logH ~ latent_scale + features + cell_id + n_t + dx + df + kappa + arm, x,
          function(z) c(mean = mean(z), se = stats::sd(z) / sqrt(length(z)), n_real = length(z))))
cell <- summ(rl); names(cell) <- sub("logH\\.", "logH_", names(cell)); q <- stats::qt(0.975, pmax(cell$logH_n_real - 1, 1))
cell$H <- exp(cell$logH_mean); cell$lo <- exp(cell$logH_mean - q * cell$logH_se); cell$hi <- exp(cell$logH_mean + q * cell$logH_se)
extra <- stats::aggregate(cbind(fallback_A0, gate_w, response_gap, prev_S, prev_T, mse_A0 = mse_truth) ~ latent_scale + features + cell_id, d[d$arm == "A0", ], mean)
cell <- merge(cell, extra, by = c("latent_scale", "features", "cell_id"))
utils::write.csv(cell, file.path(out, paste0(tag, "_cells.csv")), row.names = FALSE)
cat("\nMonte Carlo standard error of log H per cell: median by arm\n"); print(round(tapply(cell$logH_se, cell$arm, stats::median), 3))

# ---- harm index tables at kappa = 1
k1 <- cell[cell$kappa == 1, ]
show <- function(arm, ls, dxv) { g <- k1[k1$arm == arm & k1$latent_scale == ls & k1$dx == dxv, ]
  round(tapply(g$H, list(paste(g$features, sprintf("df %.1f", g$df)), g$n_t), mean), 2) }
for (ls in sort(unique(k1$latent_scale))) for (dxv in range(k1$dx)) for (a in c("A1", "A2", "A7")) {
  cat(sprintf("\nH of %s, latent scale %s, covariate shift %s, kappa 1 (rows: feature set and response shift; columns: target n)\n", a, ls, dxv)); print(show(a, ls, dxv)) }

# ---- break-even target sample size
nz <- cell[cell$arm != "A0", ]
be <- do.call(rbind, lapply(split(nz, list(nz$latent_scale, nz$features, nz$dx, nz$df, nz$kappa, nz$arm), drop = TRUE), function(g) {
  g <- g[order(g$n_t), ]; y <- g$logH_mean; x <- log(g$n_t); up <- which(y[-length(y)] <= 0 & y[-1] > 0)
  n_star <- if (all(y > 0)) -Inf else if (all(y <= 0)) Inf else if (length(up)) exp(x[up[1]] - y[up[1]] * (x[up[1] + 1] - x[up[1]]) / (y[up[1] + 1] - y[up[1]])) else NA
  data.frame(g[1, c("latent_scale", "features", "dx", "df", "kappa", "arm")], break_even_n = n_star,
             status = if (is.infinite(n_star) && n_star < 0) "harm at every n" else if (is.infinite(n_star)) "no harm up to 250" else if (is.na(n_star)) "non monotone" else "crosses") }))
utils::write.csv(be, file.path(out, paste0(tag, "_breakeven.csv")), row.names = FALSE)

# ---- hypotheses
ci <- function(z) { z <- z[is.finite(z)]; n <- length(z); m <- mean(z); se <- if (n > 1) stats::sd(z) / sqrt(n) else NA; qq <- stats::qt(0.975, max(n - 1, 1))
  c(estimate = m, lo = m - qq * se, hi = m + qq * se, n_real = n) }
idv <- c("latent_scale", "features", "cell_id", "n_t", "dx", "df", "kappa", "real")
wide <- stats::reshape(rl[, c(idv, "arm", "logH")], idvar = idv, timevar = "arm", direction = "wide")
dfmax <- max(wide$df); dxmax <- max(wide$dx)
hyp <- do.call(rbind, lapply(list("2 to 7 (confirmatory for H1a to H1c)" = 2:7, "0 to 7 (all)" = 0:7), function(rs) do.call(rbind, lapply(sort(unique(wide$latent_scale)), function(ls) {
  lab <- names(which(vapply(list("2 to 7 (confirmatory for H1a to H1c)" = 2:7, "0 to 7 (all)" = 0:7), identical, logical(1), rs)))
  w <- wide[wide$latent_scale == ls & wide$real %in% rs & wide$kappa == 1, ]; br <- function(sel, col) tapply(col[sel], w$real[sel], mean)
  s3 <- w$df == dfmax & w$n_t >= 50
  a1 <- br(s3 & w$dx == 0 & w$features == "covariates", w$logH.A2); a1all <- br(s3 & w$dx == 0 & w$features == "all", w$logH.A2)
  a1reg <- br(s3 & w$dx == 0 & w$features == "region", w$logH.A2)
  c1 <- br(s3 & w$dx == dxmax & w$features == "covariates", w$logH.A2); r <- intersect(names(a1), names(a1all)); rr <- intersect(names(a1), names(a1reg))
  g7 <- br(s3 & w$dx == 0 & w$features == "covariates", w$logH.A7)
  orig <- w$features == "all" & w$df >= 0.5 & w$df <= 1 & w$n_t >= 50
  h2a <- w$features == "all" & w$dx > 0 & w$df == 0; h2b <- w$features == "all" & w$dx == 0 & w$df > 0 & w$df <= 1
  mk <- function(h, z) data.frame(realisations = lab, latent_scale = ls, hypothesis = h, t(ci(z)))
  rbind(mk(sprintf("H1a covariates only: A2 log H at df %s, dx 0, n >= 50 (predicted > 0)", dfmax), a1),
        mk("H1b same cells: A2 log H, all features minus covariates only (predicted < 0)", a1all[r] - a1[r]),
        mk(sprintf("H1c covariates only at df %s: A2 log H, dx %s minus dx 0 (predicted < 0)", dfmax, dxmax), c1[r] - a1[r]),
        mk("H1d same cells: A2 log H, region indicator minus covariates only (predicted < 0)", a1reg[rr] - a1[rr]),
        mk("(estimate) A2 log H with the region indicator in the H1a cells", a1reg),
        mk("(estimate) share of covariates-only harm removed by the region indicator, 1 - logH(region)/logH(cov)", 1 - a1reg[rr] / a1[rr]),
        mk("(estimate) remaining gap: A2 log H, region indicator minus all features", a1reg[intersect(rr, r)] - a1all[intersect(rr, r)]),
        mk("(descriptive) gated A7 log H in the H1a cells", g7),
        mk("(descriptive) stacked A5 log H in the H1a cells", br(s3 & w$dx == 0 & w$features == "covariates", w$logH.A5)),
        mk("(descriptive) pseudo-observations A6a log H in the H1a cells", br(s3 & w$dx == 0 & w$features == "covariates", w$logH.A6a)),
        mk("(descriptive) stacked A5 minus gated A7 log H in the H1a cells", br(s3 & w$dx == 0 & w$features == "covariates", w$logH.A5 - w$logH.A7)),
        mk("H1 original: A2 log H, all features, df 0.5 to 1, n >= 50, kappa 1 (predicted > 0)", br(orig, w$logH.A2)),
        mk("H2a A4 minus A2, covariate shift alone, all features (predicted < 0)", br(h2a, w$logH.A4 - w$logH.A2)),
        mk("H2b A4 minus A2, response shift alone up to df 1, all features (predicted 0)", br(h2b, w$logH.A4 - w$logH.A2))) }))))
hyp <- hyp[hyp$n_real > 0, ]

# ---- H3b: dependence dial. Paired with the kappa = 1 cell at the same n, dx, df, feature set and realisation.
kk <- wide[wide$kappa != 1, c("latent_scale", "features", "n_t", "dx", "df", "kappa", "real", "logH.A2", "logH.A6b")]
k1r <- wide[wide$kappa == 1, c("latent_scale", "features", "n_t", "dx", "df", "real", "logH.A2", "logH.A6b")]; names(k1r)[7:8] <- c("ref.A2", "ref.A6b")
kk <- merge(kk, k1r); kk$block <- ifelse(kk$df <= 1, "df 0 to 1", "df 2 to 3")
h3 <- if (nrow(kk)) do.call(rbind, lapply(split(kk, list(kk$latent_scale, kk$features, kk$block, kk$kappa), drop = TRUE), function(g) rbind(
  data.frame(latent_scale = g$latent_scale[1], features = g$features[1], response_shift = g$block[1], kappa = g$kappa[1], arm = "A2 pooled", t(ci(tapply(g$logH.A2 - g$ref.A2, g$real, mean)))),
  data.frame(latent_scale = g$latent_scale[1], features = g$features[1], response_shift = g$block[1], kappa = g$kappa[1], arm = "A6b pseudo-labels", t(ci(tapply(g$logH.A6b - g$ref.A6b, g$real, mean))))))) else NULL
if (!is.null(h3)) { rownames(h3) <- NULL; utils::write.csv(h3, file.path(out, paste0(tag, "_kappa_effects.csv")), row.names = FALSE)
  cat("\nDependence dial: log H at kappa off 1 minus kappa 1 (95% t interval over realisations):\n"); print(cbind(h3[, 1:5], round(h3[, 6:8], 3), n = h3$n_real), row.names = FALSE) }
rownames(hyp) <- NULL; hyp$H_ratio <- exp(hyp$estimate)
utils::write.csv(hyp, file.path(out, paste0(tag, "_hypotheses.csv")), row.names = FALSE)
cat("\nHypotheses (log H scale; 95% t interval over realisations; H_ratio = exp(estimate)):\n")
op <- options(width = 200); print(cbind(hyp[, 1:3], round(hyp[, c("estimate", "lo", "hi", "H_ratio")], 3), n = hyp$n_real), row.names = FALSE); options(op)

# ---- gate regret and diagnostic skill, by feature set
g7 <- merge(d[d$arm == "A7", c(key, "mse_truth")], d[d$arm == "A2", c(key, "mse_truth")], by = key, suffixes = c("_A7", "_A2")); g7 <- merge(g7, ref, by = key)
g7$regret <- g7$mse_truth_A7 / pmin(g7$mse_A0, g7$mse_truth_A2) - 1
gr <- stats::aggregate(regret ~ latent_scale + features + n_t, g7, function(z) round(mean(z), 3)); utils::write.csv(gr, file.path(out, paste0(tag, "_gate_regret.csv")), row.names = FALSE)
cat("\nGate regret (A7 risk over the better of A0 and A2, minus 1):\n"); print(tapply(gr$regret, list(paste(gr$features, gr$latent_scale), gr$n_t), mean))
auc <- function(y, p) { ok <- is.finite(p); y <- y[ok]; p <- p[ok]; n1 <- sum(y); n0 <- length(y) - n1
  if (n1 < 5 || n0 < 5) return(NA); r <- rank(p); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
d$cal_dev <- abs(d$cal_int) + abs(d$cal_slope - 1)
dg <- do.call(rbind, lapply(sort(unique(d$latent_scale)), function(ls) do.call(rbind, lapply(sort(unique(d$features)), function(f) do.call(rbind, lapply(c("A1", "A2"), function(a) {
  x <- d[d$arm == a & d$latent_scale == ls & d$features == f, ]; if (!nrow(x)) return(NULL)
  do.call(rbind, lapply(c("di_mean", "cal_dev", "gate_w"), function(v) data.frame(latent_scale = ls, features = f, arm = a, diagnostic = v,
    spearman = if (sum(is.finite(x[[v]]) & is.finite(x$logH)) > 10) suppressWarnings(stats::cor(x[[v]], x$logH, method = "spearman", use = "complete.obs")) else NA,
    auc_flag_harm = auc(as.integer(x$logH > 0), if (v == "gate_w") -x[[v]] else x[[v]]), share_harm = mean(x$logH > 0), n = sum(is.finite(x[[v]]))))) }))))))
utils::write.csv(dg, file.path(out, paste0(tag, "_diagnostics.csv")), row.names = FALSE)
cat("\nCan harm be flagged from the data in hand? (dataset level; AUC for flagging log H > 0)\n"); print(cbind(dg[, 1:4], round(dg[, 5:7], 3), n = dg$n), row.names = FALSE)
