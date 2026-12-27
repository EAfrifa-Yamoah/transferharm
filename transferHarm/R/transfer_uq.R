#' Trees per forest when uncertainty tools are scored
#'
#' The infinitesimal jackknife needs more trees than the benchmark forests, so
#' the uncertainty experiments (E3, C3) grow 500.
#' @export
UQ_TREES <- 500L

tf_clip <- function(p, lo = 0.005) pmin(pmax(p, lo), 1 - lo)
tf_entropy <- function(p) { p <- tf_clip(p, 1e-6); -(p * log(p) + (1 - p) * log(1 - p)) }

#' Covariate density ratio of target against source
#'
#' A logistic classifier separates target covariates from source covariates;
#' its odds, rescaled for the class sizes, estimate \eqn{p_T(x) / p_S(x)}.
#' Ratios are capped at their 99th percentile over the source rows.
#' @param SX,EX Source and target covariate matrices.
#' @return A list with the ratio at the source rows (\code{source}, mean 1) and
#'   at the target rows (\code{target}, on the same scale).
#' @export
tf_density_ratio <- function(SX, EX) {
  nS <- nrow(SX); nE <- nrow(EX)
  dd <- data.frame(z = c(rep(0, nS), rep(1, nE)), rbind(SX, EX))
  cl <- suppressWarnings(stats::glm(z ~ depth + subst + wave + sst + I(depth^2) + I(sst^2),
                                    data = dd, family = stats::binomial()))
  ps <- pmin(pmax(stats::predict(cl, dd, type = "response"), 1e-4), 1 - 1e-4)
  r <- ps / (1 - ps); cap <- stats::quantile(r[seq_len(nS)], 0.99)
  r <- pmin(r, cap); m <- mean(r[seq_len(nS)])
  list(source = r[seq_len(nS)] / m, target = r[nS + seq_len(nE)] / m)
}

# Per tree spread and proximity summaries of a forest at query points.
# Proximity weight of training row i for query q is the share of trees in which
# they fall in the same leaf, so the proximity-weighted mean is
# sum_t(leaf sum) / sum_t(leaf count); m is the mean leaf count.
tf_forest_parts <- function(fit, Xq, Xtr, ztr, response) {
  pa <- stats::predict(fit, data.frame(Xq), predict.all = TRUE, num.threads = 1)$predictions
  tr <- if (response == "binary") pa[, 2, ] else pa
  tq <- stats::predict(fit, data.frame(Xq), type = "terminalNodes", num.threads = 1)$predictions
  tt <- stats::predict(fit, data.frame(Xtr), type = "terminalNodes", num.threads = 1)$predictions
  nb <- max(tq, tt) + 1L; s1 <- s2 <- cn <- numeric(nrow(Xq))
  for (b in seq_len(ncol(tq))) {
    id <- tt[, b] + 1L
    c_b <- tabulate(id, nb); s_b <- q_b <- numeric(nb)
    ag <- rowsum(cbind(ztr, ztr^2), id); ix <- as.integer(rownames(ag))
    s_b[ix] <- ag[, 1]; q_b[ix] <- ag[, 2]
    iq <- tq[, b] + 1L
    cn <- cn + c_b[iq]; s1 <- s1 + s_b[iq]; s2 <- s2 + q_b[iq]
  }
  pm <- s1 / pmax(cn, 1)
  list(tree_sd = apply(tr, 1, stats::sd), prox_mean = pm,
       prox_var = pmax(s2 / pmax(cn, 1) - pm^2, 0), prox_m = cn / ncol(tq))
}

tf_ij_se <- function(fit, Xq, response) {
  se <- suppressWarnings(stats::predict(fit, data.frame(Xq), type = "se", se.method = "infjack",
                                        num.threads = 1)$se)
  se <- if (response == "binary") se[, "1"] else se
  se[!is.finite(se)] <- 0
  se
}

# Logistic recalibration of probabilities p_new, learned from (p_cal, y_cal).
# With fewer than 25 calibration rows only the intercept is moved.
tf_recal <- function(p_cal, y_cal, p_new, w = NULL) {
  ok <- is.finite(p_cal); p_cal <- p_cal[ok]; y_cal <- y_cal[ok]; if (!is.null(w)) w <- w[ok]
  lp <- stats::qlogis(tf_clip(p_cal)); ln <- stats::qlogis(tf_clip(p_new))
  ident <- list(prob = p_new, sd = rep(NA_real_, length(p_new)))
  if (length(y_cal) < 5 || length(unique(y_cal)) < 2) return(ident)
  d <- data.frame(y = y_cal, lp = lp)
  m <- try(suppressWarnings(if (length(y_cal) < 25) stats::glm(y ~ 1 + offset(lp), data = d, family = stats::quasibinomial(), weights = w)
                            else stats::glm(y ~ lp, data = d, family = stats::quasibinomial(), weights = w)), silent = TRUE)
  if (inherits(m, "try-error") || any(!is.finite(stats::coef(m)))) return(ident)
  pr <- suppressWarnings(stats::predict(m, data.frame(lp = ln), type = "link", se.fit = TRUE))
  p <- stats::plogis(pr$fit)
  list(prob = p, sd = p * (1 - p) * pr$se.fit)
}

#' Uncertainty tools for an occurrence forest (binary forms)
#'
#' Applies the binary forms of the tools to the three arms A0, A2 and A7 of one
#' dataset. Every tool returns a probability and, where it states one, a
#' standard deviation for that probability.
#'
#' \describe{
#'   \item{U1}{Native forest output: the vote proportion and the spread of tree
#'     level probabilities.}
#'   \item{U2}{Proximity-based: the proximity-weighted probability, a binomial
#'     standard deviation on the mean leaf count, and the local entropy.}
#'   \item{U3}{Infinitesimal jackknife standard error of the forest.}
#'   \item{U4}{Logistic recalibration learned on the source rows (A2 only).}
#'   \item{U5}{The same, weighted by the covariate density ratio (A2 only).}
#'   \item{U6}{Logistic recalibration learned on the labelled target sites.}
#'   \item{U9}{Dissimilarity index of the evaluation covariates from the
#'     covariates the arm was trained on (an extrapolation score).}
#' }
#' U8 (model-based) needs sdmTMB and is fitted separately.
#'
#' @param ds A transfer dataset.
#' @param a Output of \code{\link{transfer_arms}} fitted with \code{keep.inbag = TRUE}.
#' @return A list over arms; each element has matrices \code{prob} and \code{sd}
#'   (columns U1 to U6) and \code{score} (entropy, dissimilarity index).
#' @export
transfer_uq_binary <- function(ds, a) {
  S <- ds$S; Tt <- ds$T; E <- ds$E; f <- a$fits; nE <- length(E$idx); nS <- f$nS; nT <- f$nT
  tools <- c("U1", "U2", "U3", "U4", "U5", "U6")
  blank <- function() list(prob = matrix(NA_real_, nE, 6, dimnames = list(NULL, tools)),
                           sd = matrix(NA_real_, nE, 6, dimnames = list(NULL, tools)),
                           score = matrix(NA_real_, nE, 2, dimnames = list(NULL, c("entropy", "di"))))
  out <- list(A0 = blank(), A2 = blank(), A7 = blank())
  # ---- A2: pooled forest
  fp2 <- tf_forest_parts(f$A2, f$XEP, f$XP, f$yP, "binary")
  sd_prox2 <- sqrt(fp2$prox_mean * (1 - fp2$prox_mean) / pmax(fp2$prox_m, 1))
  ij2 <- tf_ij_se(f$A2, f$XEP, "binary")
  oobS <- f$A2$predictions[seq_len(nS), "1"]; oobT2 <- a$oob$A2
  dr <- tf_density_ratio(S$X, E$X)
  r4 <- tf_recal(oobS, S$y, f$p2); r5 <- tf_recal(oobS, S$y, f$p2, w = dr$source)
  r62 <- tf_recal(oobT2, Tt$y, f$p2)
  o <- out$A2
  o$prob[, "U1"] <- f$p2; o$sd[, "U1"] <- fp2$tree_sd
  o$prob[, "U2"] <- fp2$prox_mean; o$sd[, "U2"] <- sd_prox2
  o$prob[, "U3"] <- f$p2; o$sd[, "U3"] <- ij2
  o$prob[, "U4"] <- r4$prob; o$prob[, "U5"] <- r5$prob
  o$prob[, "U6"] <- r62$prob; o$sd[, "U6"] <- r62$sd
  o$score[, "entropy"] <- tf_entropy(fp2$prox_mean)
  o$score[, "di"] <- area_of_applicability(rbind(S$X, Tt$X), E$X)$DI
  out$A2 <- o
  # ---- A0: target-only forest, or its prevalence-only fallback
  o <- out$A0
  if (is.null(f$A0)) {
    sdb <- sqrt(f$p0 * (1 - f$p0) / nT); pm0 <- f$p0; sdp0 <- sdb; ij0 <- sdb; tsd0 <- sdb
    r60 <- list(prob = f$p0, sd = sdb)
  } else {
    fp0 <- tf_forest_parts(f$A0, f$XE0, f$XT0, Tt$y, "binary")
    pm0 <- fp0$prox_mean; sdp0 <- sqrt(pm0 * (1 - pm0) / pmax(fp0$prox_m, 1)); tsd0 <- fp0$tree_sd
    ij0 <- tf_ij_se(f$A0, f$XE0, "binary"); r60 <- tf_recal(a$oob$A0, Tt$y, f$p0)
  }
  o$prob[, "U1"] <- f$p0; o$sd[, "U1"] <- tsd0
  o$prob[, "U2"] <- pm0; o$sd[, "U2"] <- sdp0
  o$prob[, "U3"] <- f$p0; o$sd[, "U3"] <- ij0
  o$prob[, "U6"] <- r60$prob; o$sd[, "U6"] <- r60$sd
  o$score[, "entropy"] <- tf_entropy(pm0)
  o$score[, "di"] <- if (nT > 2) area_of_applicability(Tt$X, E$X)$DI else NA_real_
  out$A0 <- o
  # ---- A7: gated blend of A2 and A0 (spreads combined as if independent)
  w <- f$w7; o <- out$A7; p7 <- w * f$p2 + (1 - w) * f$p0
  bl <- function(s2, s0) sqrt(w^2 * s2^2 + (1 - w)^2 * s0^2)
  pm7 <- w * fp2$prox_mean + (1 - w) * pm0
  r67 <- tf_recal(w * oobT2 + (1 - w) * a$oob$A0, Tt$y, p7)
  o$prob[, "U1"] <- p7; o$sd[, "U1"] <- bl(fp2$tree_sd, tsd0)
  o$prob[, "U2"] <- pm7; o$sd[, "U2"] <- bl(sd_prox2, sdp0)
  o$prob[, "U3"] <- p7; o$sd[, "U3"] <- bl(ij2, ij0)
  o$prob[, "U6"] <- r67$prob; o$sd[, "U6"] <- r67$sd
  o$score[, "entropy"] <- tf_entropy(pm7); o$score[, "di"] <- out$A2$score[, "di"]
  out$A7 <- o
  out
}

#' Scores of the uncertainty tools on one dataset
#'
#' For every arm, tool and stratum: mean reported variance, squared error and
#' absolute error of the tool's probability against the latent truth, coverage
#' of the truth by normal intervals at 80, 90 and 95 per cent, and the rank
#' correlation between the reported uncertainty and the true absolute error.
#'
#' @param uq Output of \code{\link{transfer_uq_binary}} (or the count form).
#' @param truth Latent truth at the evaluation cells.
#' @param base Matrix of arm predictions (columns A0, A2, A7).
#' @param strata Named list of logical vectors over the evaluation cells.
#' @return A long data frame.
#' @export
transfer_uq_score <- function(uq, truth, base, strata) {
  z <- stats::qnorm(c(0.90, 0.95, 0.975)); rows <- list()
  sp <- function(x, y) { ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 10 || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) NA_real_ else stats::cor(x[ok], y[ok], method = "spearman") }
  for (arm in names(uq)) {
    u <- uq[[arm]]; err_base <- abs(base[, arm] - truth)
    for (st in names(strata)) {
      k <- strata[[st]]; if (sum(k) < 10) next
      for (tool in colnames(u$prob)) {
        p <- u$prob[k, tool]; s <- u$sd[k, tool]; tr <- truth[k]
        if (all(is.na(p))) next
        has_sd <- any(is.finite(s))
        cov <- if (has_sd) vapply(z, function(q) mean(abs(p - tr) <= q * s, na.rm = TRUE), numeric(1)) else rep(NA_real_, 3)
        rows[[length(rows) + 1]] <- data.frame(arm = arm, tool = tool, stratum = st, n_cells = sum(k),
          mean_var = if (has_sd) mean(s^2, na.rm = TRUE) else NA_real_, mse = mean((p - tr)^2),
          abs_err = mean(abs(p - tr)), bias = mean(p - tr), cov80 = cov[1], cov90 = cov[2], cov95 = cov[3],
          rank_cor = if (has_sd) sp(s, abs(p - tr)) else NA_real_)
      }
      for (sc in colnames(u$score)) rows[[length(rows) + 1]] <- data.frame(arm = arm, tool = sc, stratum = st, n_cells = sum(k),
          mean_var = NA_real_, mse = mean((base[k, arm] - truth[k])^2), abs_err = mean(err_base[k]), bias = mean(base[k, arm] - truth[k]),
          cov80 = NA_real_, cov90 = NA_real_, cov95 = NA_real_, rank_cor = sp(u$score[k, sc], err_base[k]))
    }
  }
  do.call(rbind, rows)
}

#' Error components over repeated samples of one realisation
#'
#' Splits expected squared error at each evaluation cell into natural
#' variability \eqn{N}, variance over samples \eqn{V} and squared bias
#' \eqn{B^2}, with \eqn{\hat B^2 = (\bar p - p)^2 - \hat V / S}.
#' @param P Matrix of predictions, evaluation cells by samples (\code{NA} where
#'   a cell was a training site in that sample).
#' @param truth Latent truth at the evaluation cells.
#' @param noise Natural variability at each cell (for occurrence, \eqn{p(1-p)}).
#' @param strata Named list of logical vectors over the evaluation cells.
#' @return A data frame with one row per stratum.
#' @export
transfer_decompose <- function(P, truth, noise, strata) {
  S <- rowSums(is.finite(P)); m <- rowMeans(P, na.rm = TRUE)
  V <- apply(P, 1, stats::var, na.rm = TRUE); B2 <- (m - truth)^2 - V / pmax(S, 1)
  mse <- rowMeans((P - truth)^2, na.rm = TRUE); ok <- S >= min(5, ncol(P))
  do.call(rbind, lapply(names(strata), function(st) { k <- strata[[st]] & ok
    data.frame(stratum = st, n_cells = sum(k), N = mean(noise[k]), V = mean(V[k]), B2 = mean(B2[k]), mse = mean(mse[k])) }))
}

# ---- count forms -----------------------------------------------------------------------------
# Split conformal quantile of absolute residual scores, with the finite sample correction.
tf_cq <- function(scores, alpha) { s <- sort(scores[is.finite(scores)]); n <- length(s)
  k <- ceiling((n + 1) * (1 - alpha)); if (n == 0 || k > n) Inf else s[k] }
# Weighted conformal quantile under covariate shift: weights r on the calibration
# scores and r_x on the test point, which carries the mass at infinity.
tf_cq_weighted <- function(scores, r, r_x, alpha) {
  ok <- is.finite(scores); o <- order(scores[ok]); s <- scores[ok][o]; cs <- cumsum(r[ok][o]); R <- cs[length(cs)]
  j <- findInterval((1 - alpha) * (R + r_x) - 1e-12, cs) + 1L
  ifelse(j > length(s), Inf, s[pmin(j, length(s))])
}

#' Uncertainty tools for a count forest (count forms)
#'
#' Works on the \code{log1p} scale of the count forest. Tools that state an
#' interval for a new observation return lower and upper limits at 80, 90 and
#' 95 per cent; tools that state uncertainty about the latent mean return a
#' standard deviation.
#'
#' \describe{
#'   \item{U1}{Quantile regression forest interval.}
#'   \item{U2}{Proximity-based: proximity-weighted mean and spread of the
#'     training responses; its standard error on the mean leaf count.}
#'   \item{U3}{Infinitesimal jackknife standard error of the mean.}
#'   \item{U4}{Split conformal interval with out-of-bag scores from the source
#'     rows (A2 only).}
#'   \item{U5}{The same, weighted for covariate shift (A2 only).}
#'   \item{U6}{Conformal interval with out-of-bag scores from the labelled
#'     target sites.}
#'   \item{U7}{Local conformal interval from the 30 nearest labelled target sites.}
#'   \item{U9}{Dissimilarity index.}
#' }
#' @param ds A transfer dataset with a count response.
#' @param a Output of \code{\link{transfer_arms}} fitted with
#'   \code{keep.inbag = TRUE} and \code{quantreg = TRUE}.
#' @return A list over arms with arrays \code{lo} and \code{hi} (cells by tool by
#'   level), matrix \code{sd} (latent mean) and matrix \code{score}.
#' @export
transfer_uq_count <- function(ds, a) {
  S <- ds$S; Tt <- ds$T; E <- ds$E; f <- a$fits; nE <- length(E$idx); nS <- f$nS; nT <- f$nT
  zS <- log1p(S$y); zT <- log1p(Tt$y); lv <- c(0.80, 0.90, 0.95); zq <- stats::qnorm(1 - (1 - lv) / 2)
  ytools <- c("U1", "U2", "U4", "U5", "U6", "U7"); ptools <- c("U2", "U3")
  blank <- function() list(lo = array(NA_real_, c(nE, 6, 3), list(NULL, ytools, c("80", "90", "95"))),
                           hi = array(NA_real_, c(nE, 6, 3), list(NULL, ytools, c("80", "90", "95"))),
                           sd = matrix(NA_real_, nE, 2, dimnames = list(NULL, ptools)),
                           score = matrix(NA_real_, nE, 1, dimnames = list(NULL, "di")))
  qs <- c(0.10, 0.05, 0.025, 0.90, 0.95, 0.975)
  sym <- function(o, tool, centre, q) { for (l in 1:3) { o$lo[, tool, l] <- centre - q[[l]]; o$hi[, tool, l] <- centre + q[[l]] }; o }
  Dn <- dist_km(E$xy, Tt$xy); kk <- min(nT, 30L)
  nn <- t(apply(Dn, 1, function(d) order(d)[seq_len(kk)])); if (kk == 1) nn <- matrix(nn, ncol = 1)
  local_q <- function(sc) lapply(lv, function(L) apply(nn, 1, function(ix) tf_cq(sc[ix], 1 - L)))
  out <- list(A0 = blank(), A2 = blank(), A7 = blank())
  # ---- A2
  o <- out$A2; fp2 <- tf_forest_parts(f$A2, f$XEP, f$XP, log1p(f$yP), "abundance")
  q2 <- stats::predict(f$A2, data.frame(f$XEP), type = "quantiles", quantiles = qs, num.threads = 1)$predictions
  for (l in 1:3) { o$lo[, "U1", l] <- q2[, l]; o$hi[, "U1", l] <- q2[, 3 + l] }
  o <- sym(o, "U2", fp2$prox_mean, as.list(zq * 1) |> lapply(function(z) z * sqrt(fp2$prox_var)))
  o$sd[, "U2"] <- sqrt(fp2$prox_var / pmax(fp2$prox_m, 1)); ij2 <- tf_ij_se(f$A2, f$XEP, "abundance"); o$sd[, "U3"] <- ij2
  oob <- f$A2$predictions; scS <- abs(zS - oob[seq_len(nS)]); scT2 <- abs(zT - a$oob$A2)
  dr <- tf_density_ratio(S$X, E$X)
  o <- sym(o, "U4", f$p2, lapply(lv, function(L) tf_cq(scS, 1 - L)))
  o <- sym(o, "U5", f$p2, lapply(lv, function(L) tf_cq_weighted(scS, dr$source, dr$target, 1 - L)))
  o <- sym(o, "U6", f$p2, lapply(lv, function(L) tf_cq(scT2, 1 - L)))
  o <- sym(o, "U7", f$p2, local_q(scT2))
  o$score[, "di"] <- area_of_applicability(rbind(S$X, Tt$X), E$X)$DI; out$A2 <- o
  # ---- A0
  o <- out$A0; scT0 <- abs(zT - a$oob$A0)
  if (is.null(f$A0)) {
    q0 <- matrix(stats::quantile(zT, qs, names = FALSE), nE, 6, byrow = TRUE)
    pm0 <- f$p0; pv0 <- rep(if (nT > 1) stats::var(zT) else 0, nE); m0 <- rep(nT, nE); ij0 <- sqrt(pv0 / nT)
  } else {
    q0 <- stats::predict(f$A0, data.frame(f$XE0), type = "quantiles", quantiles = qs, num.threads = 1)$predictions
    fp0 <- tf_forest_parts(f$A0, f$XE0, f$XT0, zT, "abundance"); pm0 <- fp0$prox_mean; pv0 <- fp0$prox_var; m0 <- fp0$prox_m
    ij0 <- tf_ij_se(f$A0, f$XE0, "abundance")
  }
  for (l in 1:3) { o$lo[, "U1", l] <- q0[, l]; o$hi[, "U1", l] <- q0[, 3 + l] }
  o <- sym(o, "U2", pm0, lapply(zq, function(z) z * sqrt(pv0)))
  o$sd[, "U2"] <- sqrt(pv0 / pmax(m0, 1)); o$sd[, "U3"] <- ij0
  o <- sym(o, "U6", f$p0, lapply(lv, function(L) tf_cq(scT0, 1 - L)))
  o <- sym(o, "U7", f$p0, local_q(scT0))
  o$score[, "di"] <- if (nT > 2) area_of_applicability(Tt$X, E$X)$DI else NA_real_; out$A0 <- o
  # ---- A7 gated blend
  w <- f$w7; o <- out$A7; p7 <- w * f$p2 + (1 - w) * f$p0; scT7 <- abs(zT - (w * a$oob$A2 + (1 - w) * a$oob$A0))
  for (l in 1:3) { o$lo[, "U1", l] <- w * q2[, l] + (1 - w) * q0[, l]; o$hi[, "U1", l] <- w * q2[, 3 + l] + (1 - w) * q0[, 3 + l] }
  pv7 <- w^2 * fp2$prox_var + (1 - w)^2 * pv0
  o <- sym(o, "U2", w * fp2$prox_mean + (1 - w) * pm0, lapply(zq, function(z) z * sqrt(pv7)))
  o$sd[, "U2"] <- sqrt(w^2 * out$A2$sd[, "U2"]^2 + (1 - w)^2 * out$A0$sd[, "U2"]^2)
  o$sd[, "U3"] <- sqrt(w^2 * ij2^2 + (1 - w)^2 * ij0^2)
  o <- sym(o, "U6", p7, lapply(lv, function(L) tf_cq(scT7, 1 - L)))
  o <- sym(o, "U7", p7, local_q(scT7))
  o$score[, "di"] <- out$A2$score[, "di"]; out$A7 <- o
  out
}

#' Scores of the count uncertainty tools on one dataset
#'
#' Interval tools are scored on held out observations (coverage, width and the
#' share of unbounded intervals); standard deviation tools are scored against
#' the latent mean, as in \code{\link{transfer_uq_score}}.
#' @param uq Output of \code{\link{transfer_uq_count}}.
#' @param E Evaluation element of the dataset.
#' @param base Matrix of arm predictions (columns A0, A2, A7).
#' @param strata Named list of logical vectors over the evaluation cells.
#' @return A long data frame.
#' @export
transfer_uq_score_count <- function(uq, E, base, strata) {
  z <- stats::qnorm(c(0.90, 0.95, 0.975)); zy <- log1p(E$y); truth <- E$truth; rows <- list()
  sp <- function(x, y) { ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 10 || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) NA_real_ else stats::cor(x[ok], y[ok], method = "spearman") }
  na12 <- function(...) data.frame(..., stringsAsFactors = FALSE)
  for (arm in names(uq)) {
    u <- uq[[arm]]; err <- abs(base[, arm] - truth)
    for (st in names(strata)) {
      k <- strata[[st]]; if (sum(k) < 10) next
      mse <- mean((base[k, arm] - truth[k])^2); ab <- mean(err[k]); bi <- mean(base[k, arm] - truth[k])
      for (tool in dimnames(u$lo)[[2]]) {
        lo <- u$lo[k, tool, , drop = FALSE]; hi <- u$hi[k, tool, , drop = FALSE]
        if (all(is.na(lo))) next
        cy <- vapply(1:3, function(l) mean(zy[k] >= lo[, 1, l] & zy[k] <= hi[, 1, l]), numeric(1))
        wd <- hi[, 1, 2] - lo[, 1, 2]
        rows[[length(rows) + 1]] <- na12(arm = arm, tool = tool, target = "y", stratum = st, n_cells = sum(k), mean_var = NA_real_,
          mse = mse, abs_err = ab, bias = bi, cov80 = cy[1], cov90 = cy[2], cov95 = cy[3],
          width90 = mean(wd[is.finite(wd)]), inf95 = mean(!is.finite(hi[, 1, 3] - lo[, 1, 3])),
          rank_cor = sp(ifelse(is.finite(wd), wd, NA), abs(zy[k] - base[k, arm])))
      }
      for (tool in colnames(u$sd)) {
        s <- u$sd[k, tool]; if (all(is.na(s))) next
        cv <- vapply(z, function(q) mean(abs(base[k, arm] - truth[k]) <= q * s, na.rm = TRUE), numeric(1))
        rows[[length(rows) + 1]] <- na12(arm = arm, tool = tool, target = "p", stratum = st, n_cells = sum(k), mean_var = mean(s^2, na.rm = TRUE),
          mse = mse, abs_err = ab, bias = bi, cov80 = cv[1], cov90 = cv[2], cov95 = cv[3], width90 = NA_real_, inf95 = NA_real_,
          rank_cor = sp(s, err[k]))
      }
      rows[[length(rows) + 1]] <- na12(arm = arm, tool = "di", target = "flag", stratum = st, n_cells = sum(k), mean_var = NA_real_,
          mse = mse, abs_err = ab, bias = bi, cov80 = NA_real_, cov90 = NA_real_, cov95 = NA_real_, width90 = NA_real_, inf95 = NA_real_,
          rank_cor = sp(u$score[k, "di"], err[k]))
    }
  }
  do.call(rbind, rows)
}
