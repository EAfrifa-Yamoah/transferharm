# =============================================================================
# t50_manuscript_tables.R  manuscript and supplement tables as markdown
# =============================================================================
# Every table in the draft manuscript is written by this script from the summary
# CSVs (and, for harm within the uncertainty experiments, from the batch CSVs),
# so no number is typed by hand. Output: results/summary/manuscript_tables.md
# Usage: Rscript t50_manuscript_tables.R
# =============================================================================
root <- file.path("..", "results"); S <- file.path(root, "summary"); rd <- function(f) utils::read.csv(file.path(S, f))
out <- file.path(S, "manuscript_tables.md"); con <- file(out, "w"); w <- function(...) cat(..., "\n", file = con, sep = "")
md <- function(d, title) { w("\n### ", title, "\n"); w("| ", paste(names(d), collapse = " | "), " |"); w("| ", paste(rep("---", ncol(d)), collapse = " | "), " |")
  for (i in seq_len(nrow(d))) w("| ", paste(vapply(d[i, ], as.character, ""), collapse = " | "), " |") }
f2 <- function(x) formatC(x, format = "f", digits = 2); ri <- function(e, l, h) sprintf("%s (%s to %s)", f2(exp(e)), f2(exp(l)), f2(exp(h)))
li <- function(e, l, h) sprintf("%s (%s to %s)", f2(e), f2(l), f2(h)); FS <- c(all = "All nine", region = "Covariates + region", covariates = "Covariates only")

# ---- hypotheses, binary and count
hy <- function(file, set) { h <- rd(file); h <- h[grepl(set, h$realisations), ]; h$key <- sub(" .*", "", sub("^\\((estimate|descriptive)\\) ", "est: ", h$hypothesis))
  h$txt <- ifelse(grepl("share of", h$hypothesis), li(h$estimate, h$lo, h$hi), ri(h$estimate, h$lo, h$hi)); h }
lab <- c("H1a covariates only" = "H1a: pooled H, covariates only, shift 3, n >= 50", "H1b same cells" = "H1b: all features / covariates only",
  "H1c covariates only at" = "H1c: covariate shift 1.5 / none, covariates only", "H1d same cells" = "H1d: region indicator / covariates only",
  "A2 log H with the region" = "Pooled H with the region indicator", "share of covariates-only" = "Share of covariates-only harm removed by the indicator",
  "remaining gap" = "Region indicator / all nine features", "gated A7" = "Gated H in the H1a cells", "stacked A5 log H" = "Stacked H in the H1a cells", "pseudo-observations A6a" = "Pseudo-labels (target variogram) H in the H1a cells",
  "stacked A5 minus gated A7" = "Stacked / gated in the H1a cells", "H1 original" = "H1 as first written: pooled H, all features, shift 0.5 to 1",
  "H2a A4" = "H2a: weighted / pooled, covariate shift alone", "H2b A4" = "H2b: weighted / pooled, response shift alone")
tab <- function(file, set) { h <- hy(file, set); o <- data.frame(Quantity = unname(lab), check.names = FALSE)
  for (ls in c(0.376, 1)) o[[if (ls == 1) "Default world" else "Balanced world"]] <- vapply(names(lab), function(k) { r <- h[h$latent_scale == ls & grepl(k, h$hypothesis, fixed = TRUE), ]; if (nrow(r)) r$txt[1] else "" }, "")
  o[o[[2]] != "" | o[[3]] != "", ] }
md(tab("E1_amended_hypotheses.csv", "^2 to 7"), "Binary response, realisations 2 to 7"); md(tab("E1_amended_hypotheses.csv", "^0 to 7"), "Binary response, realisations 0 to 7")
md(tab("C1_hypotheses.csv", "^2 to 7"), "Count response, realisations 2 to 7"); md(tab("C1_hypotheses.csv", "^0 to 7"), "Count response, realisations 0 to 7")

# ---- harm tables
harm <- function(file, ls, dxv, arms, ci = FALSE) { x <- rd(file); x <- x[x$latent_scale == ls & x$dx == dxv & x$kappa == 1 & x$arm %in% arms, ]
  x$v <- if (ci) sprintf("%s (%s to %s)", f2(x$H), f2(x$lo), f2(x$hi)) else f2(x$H); x <- x[order(match(x$arm, arms), match(x$features, names(FS)), x$df, x$n_t), ]
  o <- stats::reshape(x[, c("arm", "features", "df", "n_t", "v")], idvar = c("arm", "features", "df"), timevar = "n_t", direction = "wide"); names(o) <- sub("^v\\.", "n = ", names(o))
  o$features <- FS[o$features]; names(o)[1:3] <- c("Arm", "Features", "Response shift"); o }
ARM <- c(A1 = "Source only", A2 = "Pooled", A4 = "Weighted pooled", A5 = "Stacked residual", A6a = "Pseudo-labels, target variogram", A6b = "Pseudo-labels, source variogram", A7 = "Gated", CL = "Prevalence only")
nm <- function(o) { o$Arm <- ARM[o$Arm]; o }
x8 <- rd("E1_amended_cells.csv"); k <- x8[x8$latent_scale == 0.376 & x8$dx == 0 & x8$kappa == 1 & x8$df == 3 & x8$arm %in% c("A1", "A2", "A7"), ]
md(nm(harm("E1_amended_cells.csv", 0.376, 0, c("A1", "A2", "A7"), TRUE)[harm("E1_amended_cells.csv", 0.376, 0, c("A1", "A2", "A7"))$`Response shift` == 3, ]), "Main: H at response shift 3, no covariate shift, kappa 1, balanced world (95% t interval, 8 realisations)")
for (ls in c(0.376, 1)) for (dxv in c(0, 1.5)) md(nm(harm("E1_amended_cells.csv", ls, dxv, c("A1", "A2", "A7"))), sprintf("Supplement: binary H, latent scale %s, covariate shift %s, kappa 1 (means over 8 realisations)", ls, dxv))
for (ls in c(0.376, 1)) md(nm(harm("C1_cells.csv", ls, 0, c("A1", "A2", "A7"), TRUE)), sprintf("Supplement: count H, latent scale %s, no covariate shift (95%% t interval, 8 realisations)", ls))
oth <- x8[x8$kappa == 1 & x8$arm %in% c("A4", "A5", "A6a", "A6b", "CL"), ]; oa <- stats::aggregate(logH_mean ~ latent_scale + features + arm + n_t, oth, function(z) f2(exp(mean(z))))
oa <- stats::reshape(oa, idvar = c("latent_scale", "features", "arm"), timevar = "n_t", direction = "wide"); names(oa) <- sub("^logH_mean\\.", "n = ", names(oa)); oa$arm <- ARM[oa$arm]; oa$features <- FS[oa$features]
md(oa[order(oa$latent_scale, oa$arm, oa$features), ], "Supplement: other arms, geometric mean H over all shift cells at kappa 1")

# ---- every arm side by side (added 16 December 2026; descriptive, not a pre-specified comparison)
ALLA <- c("A1", "A2", "A4", "A5", "A6a", "A6b", "A7", "CL"); N3 <- c("n = 10", "n = 50", "n = 250")
ev <- function(feat, dfv) { o <- harm("E1_amended_cells.csv", 0.376, 0, ALLA, TRUE); nm(o[o$Features == FS[feat] & o$`Response shift` == dfv, c("Arm", N3)]) }
md(ev("covariates", 3), "Main: H of every arm, binary, covariates only, response shift 3, no covariate shift, kappa 1, balanced world (95% t interval, 8 realisations)")
md(ev("all", 0), "Main: H of every arm, binary, all features, no shift, kappa 1, balanced world (95% t interval, 8 realisations)")
o2 <- harm("E1_amended_cells.csv", 0.376, 0, c("A4", "A5", "A6a", "A6b", "CL"), TRUE)
md(nm(o2[o2$`Response shift` %in% c(0, 3), c("Arm", "Features", "Response shift", N3)]), "Supplement: other arms by response shift, binary, latent scale 0.376, no covariate shift, kappa 1 (95% t interval, 8 realisations)")
md(nm(harm("C1_cells.csv", 0.376, 0, ALLA, TRUE)), "Supplement: count H of every arm, latent scale 0.376, no covariate shift (95% t interval, 8 realisations)")
fb <- x8[x8$latent_scale == 0.376 & x8$dx == 0 & x8$kappa == 1 & x8$arm == "A2" & x8$features == "covariates" & x8$df %in% c(0, 3), c("df", "n_t", "fallback_A0")]
fb <- fb[order(fb$df, fb$n_t), ]; fb$fallback_A0 <- f2(fb$fallback_A0); names(fb) <- c("Response shift", "n", "Share of data sets in which the target-only arm fell back to the smoothed prevalence")
md(fb, "Target-only fallback by target sample size, binary, balanced world, no covariate shift, kappa 1")

# ---- dependence dial, gate regret, diagnostics
h3 <- rd("E1_amended_kappa_effects.csv"); h3$v <- li(h3$estimate, h3$lo, h3$hi); h3$features <- FS[h3$features]
md(h3[order(h3$arm, h3$latent_scale, h3$features, h3$response_shift, h3$kappa), c("arm", "latent_scale", "features", "response_shift", "kappa", "v")], "Supplement: change in log H at kappa off 1 relative to kappa 1")
gr <- rd("E1_amended_gate_regret.csv"); gr$regret <- formatC(gr$regret, format = "f", digits = 3); g2 <- stats::reshape(gr, idvar = c("latent_scale", "features"), timevar = "n_t", direction = "wide"); names(g2) <- sub("^regret\\.", "n = ", names(g2)); g2$features <- FS[g2$features]
md(g2, "Supplement: gate regret"); dg <- rd("E1_amended_diagnostics.csv"); dg <- dg[dg$arm == "A2" & dg$diagnostic != "gate_w", ]; dg$features <- FS[dg$features]
dg$spearman <- f2(dg$spearman); dg$auc_flag_harm <- f2(dg$auc_flag_harm); dg$share_harm <- f2(dg$share_harm); md(dg[, c("latent_scale", "features", "diagnostic", "spearman", "auc_flag_harm", "share_harm", "n")], "Supplement: diagnostics for pooled harm (dataset level)")

# ---- harm inside the uncertainty experiments (uncentred against prevalence fixed)
uh <- function(e) { f <- list.files(file.path(root, e), pattern = "^tools_", recursive = TRUE, full.names = TRUE)
  x <- do.call(rbind, lapply(f, function(z) { d <- utils::read.csv(z); d <- d[d$arm %in% c("A2", "A7") & d$stratum == "all" & d$kappa == 1 & d$dx == 0, ]
    d[!duplicated(d[, c("cell_id", "real", "sample", "arm")]), c("features", "n_t", "df", "real", "arm", "mse", "mse_A0")] })); x$logH <- log(x$mse / x$mse_A0); x$experiment <- e
  stats::aggregate(logH ~ experiment + features + n_t + df + real + arm, x, mean) }
U <- do.call(rbind, lapply(c("E3", "E3p", "C3", "C3p"), uh)); utils::write.csv(U, file.path(S, "uq_experiments_logH_by_realisation.csv"), row.names = FALSE)
ci <- function(z) { m <- mean(z); h <- stats::qt(0.975, length(z) - 1) * stats::sd(z) / sqrt(length(z)); ri(m, m - h, m + h) }
ut <- stats::aggregate(logH ~ experiment + features + n_t + df + arm, U, ci); ut <- ut[ut$df == 3, ]; uw <- stats::reshape(ut[, c("experiment", "arm", "features", "n_t", "logH")], idvar = c("experiment", "arm", "features"), timevar = "n_t", direction = "wide")
names(uw) <- sub("^logH\\.", "n = ", names(uw)); uw$features <- FS[uw$features]; uw$arm <- ARM[uw$arm]
uw$experiment <- c(E3 = "Occurrence, uncentred shift", E3p = "Occurrence, prevalence fixed", C3 = "Count, uncentred shift", C3p = "Count, mean count fixed")[uw$experiment]
md(uw[order(match(uw$experiment, c("Occurrence, uncentred shift", "Occurrence, prevalence fixed", "Count, uncentred shift", "Count, mean count fixed")), uw$arm, uw$features), ], "Main: H at response shift 3 inside the uncertainty experiments (95% t interval, 6 realisations)")
g <- U[U$df == 3 & U$n_t >= 50 & U$arm == "A2", ]; gg <- stats::aggregate(logH ~ experiment + features + real, g, mean); wd <- stats::reshape(gg, idvar = c("experiment", "real"), timevar = "features", direction = "wide")
s50 <- do.call(rbind, lapply(split(wd, wd$experiment), function(d) data.frame(experiment = d$experiment[1], covariates_only = ci(d$logH.covariates), all_nine = ci(d$logH.all), ratio = ci(d$logH.all - d$logH.covariates))))
md(s50, "Main: pooled H at n >= 50, response shift 3, inside the uncertainty experiments")

# ---- uncertainty tools
prof <- function(e, arm = "A2") { p <- rd(paste0(e, "_profiles.csv")); p <- p[p$arm == arm & p$cond %in% c("none", "response") & is.finite(p$cov90), ]
  p$v <- ifelse(is.finite(p$ssr), sprintf("%s / %s", f2(p$ssr), f2(p$cov90)), sprintf("- / %s", f2(p$cov90))); p$col <- sprintf("%s, n = %d", ifelse(p$cond == "none", "no shift", "shift 3"), p$n_t)
  o <- stats::reshape(p[, c("features", "tool", "col", "v")], idvar = c("features", "tool"), timevar = "col", direction = "wide"); names(o) <- sub("^v\\.", "", names(o)); o$features <- FS[o$features]
  o[order(o$features, o$tool), c("features", "tool", sort(names(o)[-(1:2)]))] }
for (e in c("E3", "E3p", "C3", "C3p")) md(prof(e), sprintf("Uncertainty tools, %s, pooled arm: spread-skill ratio / coverage at nominal 90%% (response shift alone, kappa 1)", e))
h4 <- function(e) { h <- rd(paste0(e, "_H4_H5_response_shift.csv")); h <- h[h$arm == "A2" & is.finite(h$d_log_var), ]; data.frame(features = FS[h$features], tool = h$tool, n = h$n_t,
  error_ratio = ri(h$d_log_mse, h$d_log_mse_lo, h$d_log_mse_hi), d_log_reported_variance = li(h$d_log_var, h$d_log_var_lo, h$d_log_var_hi), d_log_spread_skill = li(h$d_log_ssr, h$d_log_ssr_lo, h$d_log_ssr_hi))[order(h$features, h$tool, h$n_t), ] }
for (e in c("E3p", "C3p", "E3", "C3")) md(h4(e), sprintf("H4 contrasts, %s, pooled arm: response shift on against off", e))
for (e in c("E3", "E3p")) { r <- rd(paste0(e, "_recalibration_error.csv")); r$v <- sprintf("%s (%s to %s)", f2(r$ratio), f2(r$lo), f2(r$hi)); o <- stats::reshape(r[, c("features", "response_shift", "tool", "n_t", "v")], idvar = c("features", "response_shift", "tool"), timevar = "n_t", direction = "wide")
  names(o) <- sub("^v\\.", "n = ", names(o)); o$features <- FS[o$features]; md(o[order(o$tool, o$response_shift, o$features), ], sprintf("Recalibrated over raw mean absolute error, %s, pooled arm", e)) }
for (e in c("E3p", "C3p")) { cc <- rd(paste0(e, "_components.csv")); cc <- cc[cc$arm == "A2" & cc$stratum == "all" & cc$kappa == 1 & cc$dx == 0, ]
  md(data.frame(features = FS[cc$features], n = cc$n_t, response_shift = cc$df, noise = f2(cc$N), variance = formatC(cc$V, format = "f", digits = 3), squared_bias = formatC(cc$B2, format = "f", digits = 3), bias_share = f2(cc$share_B2))[order(cc$features, cc$df, cc$n_t), ], sprintf("Error components, %s, pooled arm, no covariate shift", e)) }
for (e in c("C3", "C3p")) { u <- rd(paste0(e, "_uq_cells.csv")); u <- u[u$arm == "A2" & u$stratum == "all" & u$dx == 0 & u$kappa == 1 & is.finite(u$width90), ]; u$col <- sprintf("shift %s, n = %d", u$df, u$n_t); u$v <- f2(u$width90)
  o <- stats::reshape(u[, c("features", "tool", "col", "v")], idvar = c("features", "tool"), timevar = "col", direction = "wide"); names(o) <- sub("^v\\.", "", names(o)); o$features <- FS[o$features]; md(o[order(o$features, o$tool), c("features", "tool", sort(names(o)[-(1:2)]))], sprintf("Width of the 90%% interval on the log1p scale, %s, pooled arm", e)) }
close(con); cat("written", out, "\n")
