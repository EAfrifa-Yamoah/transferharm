#' Number of pseudo-labelled target cells and pseudo-label draws (arms A6a, A6b)
#' @name transfer_pseudo_constants
#' @aliases N_PSEUDO K_PSEUDO
NULL
#' @rdname transfer_pseudo_constants
#' @export
N_PSEUDO <- 200L
#' @rdname transfer_pseudo_constants
#' @export
K_PSEUDO <- 2L

# ---- forest wrappers: the Section 3.3 backbone, unchanged ------------------------------------
tf_rf <- function(X, y, response, seed, w = NULL, keep.inbag = FALSE, trees = RF_TREES, quantreg = FALSE) {
  p <- ncol(X)
  if (response == "binary") {
    dat <- data.frame(y = factor(y, levels = c(0, 1)), X)
    ranger::ranger(y ~ ., data = dat, num.trees = trees, mtry = floor(sqrt(p)), min.node.size = 1,
                   probability = TRUE, seed = seed, num.threads = 1, case.weights = w,
                   keep.inbag = keep.inbag)
  } else {
    dat <- data.frame(y = log1p(y), X)
    ranger::ranger(y ~ ., data = dat, num.trees = trees, mtry = p, min.node.size = 1,
                   seed = seed, num.threads = 1, case.weights = w, keep.inbag = keep.inbag,
                   quantreg = quantreg)
  }
}
tf_pred <- function(fit, X, response) {
  pr <- stats::predict(fit, data.frame(X), num.threads = 1)$predictions
  if (response == "binary") pr[, "1"] else pr
}
tf_oob <- function(fit, response) if (response == "binary") fit$predictions[, "1"] else fit$predictions
tf_scale <- function(y, response) if (response == "binary") y else log1p(y)   # scale on which truth lives

#' Exponential variogram by weighted least squares
#'
#' Empirical semivariances in 20 km bins up to 200 km, fitted by
#' \eqn{\gamma(h) = c_0 + c_1 (1 - e^{-h/a})} with bin counts as weights.
#' @param xy Coordinates (km).
#' @param z Values at those coordinates.
#' @param min_n Smallest sample for which a fit is attempted.
#' @return A list with \code{c0}, \code{c1}, \code{a} and \code{ok}. When
#'   \code{ok} is \code{FALSE} the model is a pure nugget at the sample variance.
#' @export
tf_variogram <- function(xy, z, min_n = 25L) {
  n <- length(z); v <- if (n > 1) stats::var(z) else 0
  nug <- list(c0 = max(v, 1e-8), c1 = 0, a = 50, ok = FALSE)
  if (n < min_n || v <= 0) return(nug)
  D <- dist_km(xy, xy); ut <- upper.tri(D)
  h <- D[ut]; g <- 0.5 * (outer(z, z, "-")[ut])^2
  keep <- h > 0 & h <= 200; if (sum(keep) < 30) return(nug)
  bin <- cut(h[keep], seq(0, 200, by = 20))
  hb <- tapply(h[keep], bin, mean); gb <- tapply(g[keep], bin, mean); nb <- tapply(g[keep], bin, length)
  ok <- !is.na(gb) & nb >= 5; if (sum(ok) < 4) return(nug)
  hb <- hb[ok]; gb <- gb[ok]; nb <- nb[ok]
  obj <- function(th) sum(nb * (gb - (th[1] + th[2] * (1 - exp(-hb / th[3]))))^2)
  fit <- try(stats::optim(c(0.3 * v, 0.7 * v, 60), obj, method = "L-BFGS-B",
                          lower = c(0, 0, 5), upper = c(4 * v, 4 * v, 600)), silent = TRUE)
  if (inherits(fit, "try-error") || fit$convergence != 0) return(nug)
  list(c0 = max(fit$par[1], 1e-8), c1 = fit$par[2], a = fit$par[3], ok = fit$par[2] > 1e-6 * v)
}

# Kriging predictor at query points from data (xy, z) under a variogram model.
# Returns the ordinary kriging mean and the conditional covariance of the query points.
tf_krige <- function(vg, xy, z, qxy) {
  n <- length(z)
  if (!vg$ok || n < 2) return(list(mean = rep(mean(z), nrow(qxy)), cov = diag(vg$c0 + vg$c1, nrow(qxy))))
  cv <- function(D) vg$c1 * exp(-D / vg$a)
  Cdd <- cv(dist_km(xy, xy)); diag(Cdd) <- vg$c0 + vg$c1
  Cqd <- cv(dist_km(qxy, xy))
  A <- rbind(cbind(Cdd, 1), c(rep(1, n), 0))
  sol <- solve(A, rbind(t(Cqd), 1))                   # (n + 1) x nq
  W <- sol[1:n, , drop = FALSE]
  m <- as.vector(crossprod(W, z))
  Cqq <- cv(dist_km(qxy, qxy)); diag(Cqq) <- vg$c0 + vg$c1
  Sig <- Cqq - Cqd %*% solve(Cdd, t(Cqd))
  list(mean = m, cov = (Sig + t(Sig)) / 2)
}

#' Pseudo-labels for unlabelled target cells
#'
#' Kriging from the labelled target sites under a given variogram, followed by a
#' random draw. For counts the draw is a joint conditional simulation on the
#' \code{log1p} scale. For occurrence the kriged indicator is clipped to
#' [0.02, 0.98] and labels are independent Bernoulli draws.
#' @param vg Variogram model from \code{\link{tf_variogram}}.
#' @param xy,y Labelled target coordinates and responses.
#' @param qxy Coordinates of the cells to pseudo-label.
#' @param response \code{"binary"} or \code{"abundance"}.
#' @param k Number of draws.
#' @return A matrix with one column of pseudo-labels per draw.
#' @export
tf_pseudo_labels <- function(vg, xy, y, qxy, response, k = K_PSEUDO) {
  kr <- tf_krige(vg, xy, tf_scale(y, response), qxy); nq <- nrow(qxy)
  if (response == "binary") {
    pk <- pmin(pmax(kr$mean, 0.02), 0.98)
    return(matrix(stats::rbinom(nq * k, 1, rep(pk, k)), nq, k))
  }
  L <- try(chol(kr$cov + diag(1e-8, nq)), silent = TRUE)
  out <- matrix(0, nq, k)
  for (j in seq_len(k)) {
    zz <- if (inherits(L, "try-error")) kr$mean + sqrt(pmax(diag(kr$cov), 0)) * stats::rnorm(nq)
          else kr$mean + as.vector(crossprod(L, stats::rnorm(nq)))
    out[, j] <- round(pmax(expm1(zz), 0))
  }
  out
}

#' Source-side quantities shared by every cell of a realisation and sample
#'
#' The source sample does not depend on the dials, so its forest, its lag sums
#' and its variogram are computed once and reused.
#' @param ds A dataset from \code{\link{build_transfer_dataset}}.
#' @param seed Forest seed.
#' @param features \code{"all"} (covariates, coordinates and spatial lags) or
#'   \code{"covariates"} (the four environmental covariates only) or \code{"region"} (covariates plus a 0/1
#'   region indicator).
#' @return A list used by \code{\link{transfer_arms}}.
#' @export
transfer_source <- function(ds, seed, features = "all") {
  S <- ds$S; resp <- ds$response
  lagS <- lag_parts(S$xy, S$y, S$xy, TRUE); gmS <- mean(S$y)
  XS <- tf_feature_set(transfer_features(S$X, S$xy, lag_fill(lagS, gmS)), features)
  list(fit = tf_rf(XS, S$y, resp, seed), lagS = lagS, gmS = gmS,
       vg = tf_variogram(S$xy, tf_scale(S$y, resp)), site = S$site, features = features)
}

# Feature set of every forest in a run: "all" keeps the nine columns of
# transfer_features(); "covariates" keeps the four environmental covariates,
# so that no forest can use location to tell the two regions apart; "region"
# adds a 0/1 region indicator to the covariates and nothing else.
tf_feature_set <- function(X, features = "all") {
  if (identical(features, "all")) return(X)
  if (!features %in% c("covariates", "region")) stop("features must be 'all', 'covariates' or 'region'")
  Z <- X[, c("depth", "subst", "wave", "sst"), drop = FALSE]
  if (features == "region") Z <- cbind(Z, region = as.numeric(X[, "cx"] > TARGET_OFFSET_KM / 2))   # 0 source, 1 target
  Z
}

tf_auc <- function(y, p) { n1 <- sum(y == 1); n0 <- length(y) - n1
  if (n1 == 0 || n0 == 0) return(NA_real_); r <- rank(p); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }

#' Scores of a prediction against latent truth and held out observations
#' @param pred Predictions at the evaluation cells.
#' @param E Evaluation element of a transfer dataset.
#' @param response \code{"binary"} or \code{"abundance"}.
#' @return A one row data frame: \code{mse_truth} (squared error against the
#'   latent probability, or against the expected log1p count), and scores on
#'   held out observations (\code{brier}, \code{logloss}, \code{auc} for
#'   occurrence; \code{mse_obs}, \code{spearman} for counts).
#' @export
transfer_score <- function(pred, E, response) {
  k <- E$keep; p <- pred[k]; tr <- E$truth[k]; y <- E$y[k]
  if (response == "binary") {
    pc <- pmin(pmax(p, 1e-6), 1 - 1e-6)
    data.frame(mse_truth = mean((p - tr)^2), brier = mean((p - y)^2),
               logloss = -mean(y * log(pc) + (1 - y) * log(1 - pc)), auc = tf_auc(y, p),
               mse_obs = NA_real_, spearman = NA_real_)
  } else {
    data.frame(mse_truth = mean((p - tr)^2), brier = NA_real_, logloss = NA_real_, auc = NA_real_,
               mse_obs = mean((p - log1p(y))^2),
               spearman = suppressWarnings(stats::cor(p, y, method = "spearman")))
  }
}

#' The transfer arms on one dataset
#'
#' Fits every arm to the same data and returns predictions at the evaluation
#' cells. All arms share one base learner (covariates, coordinates and spatial
#' lags in the Section 3.3 forest) and differ only in how source data enter.
#'
#' \describe{
#'   \item{A0}{Target-only. With fewer than five presences or five absences
#'     (occurrence), or fewer than five sites or three distinct values (counts),
#'     it falls back to a prevalence-only (mean-only) prediction.}
#'   \item{A1}{Source-only: the source forest applied unchanged.}
#'   \item{A2}{Pooled: source and target rows combined, region ignored.}
#'   \item{A4}{Importance-weighted pooling: source rows reweighted by a covariate
#'     density ratio from a logistic classifier of target against source.}
#'   \item{A5}{Stacked: the source prediction enters the target forest as a
#'     feature. Under the A0 fallback it returns the source prediction.}
#'   \item{A6a, A6b}{Pooled plus pseudo-labelled target cells, with the variogram
#'     fitted to the target (a) or borrowed from the source (b).}
#'   \item{A7}{Gated: a weight in [0, 1] on A2 against A0, chosen to minimise
#'     out-of-bag squared error on the labelled target sites.}
#' }
#' A3 (model-based partial pooling) is fitted by a separate function because it
#' needs sdmTMB.
#'
#' @param ds A dataset from \code{\link{build_transfer_dataset}}.
#' @param wt The target world (covariates of the pseudo-labelled cells).
#' @param seed Forest seed.
#' @param features \code{"all"} (covariates, coordinates and spatial lags) or
#'   \code{"covariates"} (the four environmental covariates only) or \code{"region"} (covariates plus a 0/1
#'   region indicator).
#' @param src Output of \code{\link{transfer_source}}; computed if \code{NULL}.
#' @param arms Arms to fit.
#' @param keep.inbag Keep in-bag counts in the A0 and A2 forests (needed by the
#'   infinitesimal jackknife).
#' @param trees Trees per forest.
#' @param quantreg Grow the A0 and A2 count forests as quantile regression forests.
#' @return A list with \code{pred} (matrix, one column per arm), \code{oob}
#'   (out-of-bag predictions on the target sites for A0 and A2), \code{diag}
#'   (one row data frame of diagnostics) and \code{fits} (the A0 and A2 forests
#'   with their feature matrices, for the uncertainty tools).
#' @export
transfer_arms <- function(ds, wt, seed, src = NULL,
                          arms = c("A0", "A1", "A2", "A4", "A5", "A6a", "A6b", "A7"),
                          keep.inbag = FALSE, trees = RF_TREES, quantreg = FALSE, features = "all") {
  resp <- ds$response; S <- ds$S; Tt <- ds$T; E <- ds$E
  if (is.null(src)) src <- transfer_source(ds, seed, features)
  if (!identical(src$features, features)) stop("source forest was fitted on a different feature set")
  transfer_features <- function(X, xy, lag) tf_feature_set(transferHarm::transfer_features(X, xy, lag), features)
  nS <- length(S$y); nT <- length(Tt$y); nE <- length(E$idx)
  zT <- tf_scale(Tt$y, resp)
  pred <- matrix(NA_real_, nE, length(arms), dimnames = list(NULL, arms))
  set.seed(seed)
  # ---- lag pieces from the labelled target sites
  lagT <- lag_parts(Tt$xy, Tt$y, Tt$xy, TRUE)
  lagE <- lag_parts(Tt$xy, Tt$y, E$xy, FALSE)
  gmT <- mean(Tt$y); gmP <- mean(c(S$y, Tt$y))
  # ---- A0 target-only
  fb0 <- if (resp == "binary") (sum(Tt$y) < 5 || sum(1 - Tt$y) < 5) else (nT < 5 || length(unique(Tt$y)) < 3)
  XT0 <- transfer_features(Tt$X, Tt$xy, lag_fill(lagT, gmT))
  XE0 <- transfer_features(E$X, E$xy, lag_fill(lagE, gmT))
  fit0 <- NULL
  if (fb0) {
    a <- if (resp == "binary") 0.5 else 0
    p0 <- rep((sum(zT) + a) / (nT + 2 * a), nE)
    oob0 <- (sum(zT) - zT + a) / (nT - 1 + 2 * a)
  } else {
    fit0 <- tf_rf(XT0, Tt$y, resp, seed, keep.inbag = keep.inbag, trees = trees, quantreg = quantreg)
    p0 <- tf_pred(fit0, XE0, resp); oob0 <- tf_oob(fit0, resp)
  }
  if ("A0" %in% arms) pred[, "A0"] <- p0
  # ---- A1 source-only
  XE1 <- transfer_features(E$X, E$xy, matrix(src$gmS, nE, 3))
  p1 <- tf_pred(src$fit, XE1, resp)
  p1T <- tf_pred(src$fit, transfer_features(Tt$X, Tt$xy, matrix(src$gmS, nT, 3)), resp)
  if ("A1" %in% arms) pred[, "A1"] <- p1
  # ---- A2 pooled
  XP <- rbind(transfer_features(S$X, S$xy, lag_fill(src$lagS, gmP)),
              transfer_features(Tt$X, Tt$xy, lag_fill(lagT, gmP)))
  yP <- c(S$y, Tt$y); XEP <- transfer_features(E$X, E$xy, lag_fill(lagE, gmP))
  fit2 <- tf_rf(XP, yP, resp, seed, keep.inbag = keep.inbag, trees = trees, quantreg = quantreg)
  p2 <- tf_pred(fit2, XEP, resp); oob2 <- tf_oob(fit2, resp)[nS + seq_len(nT)]
  if ("A2" %in% arms) pred[, "A2"] <- p2
  # ---- A4 importance-weighted pooling
  w_max <- NA_real_
  if ("A4" %in% arms) {
    dd <- data.frame(z = c(rep(0, nS), rep(1, nE)), rbind(S$X, E$X))
    cl <- suppressWarnings(stats::glm(z ~ depth + subst + wave + sst + I(depth^2) + I(sst^2),
                                      data = dd, family = stats::binomial()))
    ps <- pmin(pmax(stats::predict(cl, dd[seq_len(nS), ], type = "response"), 1e-4), 1 - 1e-4)
    r <- ps / (1 - ps); r <- pmin(r, stats::quantile(r, 0.99)); r <- r / mean(r)
    w_max <- max(r)
    fit4 <- tf_rf(XP, yP, resp, seed, w = c(r, rep(1, nT)), trees = trees)
    pred[, "A4"] <- tf_pred(fit4, XEP, resp)
  }
  # ---- A5 stacked residual
  if ("A5" %in% arms) {
    if (fb0) pred[, "A5"] <- p1 else {
      fit5 <- tf_rf(cbind(XT0, src = p1T), Tt$y, resp, seed, trees = trees)
      pred[, "A5"] <- tf_pred(fit5, cbind(XE0, src = p1), resp)
    }
  }
  # ---- A6 pooled plus geostatistical pseudo-labels
  vgT <- tf_variogram(Tt$xy, zT)
  if (any(c("A6a", "A6b") %in% arms)) {
    pool <- setdiff(seq_len(GRID * GRID), c(Tt$site, E$idx))
    u <- sample(pool, N_PSEUDO); uxy <- cell_xy(u); uxy[, 1] <- uxy[, 1] + TARGET_OFFSET_KM
    XU <- transfer_features(covariates(wt, u, 1L), uxy, lag_fill(lag_parts(Tt$xy, Tt$y, uxy, FALSE), gmP))
    for (a in intersect(c("A6a", "A6b"), arms)) {
      vg <- if (a == "A6a") vgT else src$vg
      lab <- tf_pseudo_labels(vg, Tt$xy, Tt$y, uxy, resp, K_PSEUDO)
      acc <- numeric(nE)
      for (j in seq_len(K_PSEUDO)) {
        f6 <- tf_rf(rbind(XP, XU), c(yP, lab[, j]), resp, seed + j, trees = trees)
        acc <- acc + tf_pred(f6, XEP, resp)
      }
      pred[, a] <- acc / K_PSEUDO
    }
  }
  # ---- A7 gated: out-of-bag stacking weight on the labelled target sites
  ws <- seq(0, 1, by = 0.1); ok <- is.finite(oob0) & is.finite(oob2)
  loss <- vapply(ws, function(w) mean((zT[ok] - (w * oob2[ok] + (1 - w) * oob0[ok]))^2), numeric(1))
  w7 <- if (any(ok)) ws[which.min(loss)] else 0.5
  if ("A7" %in% arms) pred[, "A7"] <- w7 * p2 + (1 - w7) * p0
  # ---- diagnostics computable from the data in hand
  aoa <- area_of_applicability(S$X, E$X)
  cal <- c(NA_real_, NA_real_)
  if (resp == "binary" && !fb0) {
    lp <- stats::qlogis(pmin(pmax(p1T, 0.01), 0.99))
    cf <- try(suppressWarnings(stats::coef(stats::glm(Tt$y ~ lp, family = stats::binomial()))), silent = TRUE)
    if (!inherits(cf, "try-error") && all(is.finite(cf))) cal <- unname(cf)
  } else if (resp != "binary" && !fb0) {
    cf <- try(stats::coef(stats::lm(zT ~ p1T)), silent = TRUE)
    if (!inherits(cf, "try-error") && all(is.finite(cf))) cal <- unname(cf)
  }
  diag <- data.frame(fallback_A0 = fb0, gate_w = w7, di_mean = mean(aoa$DI), di_outside = mean(!aoa$inside),
                     cal_int = cal[1], cal_slope = cal[2],
                     src_mse_T = mean((zT - p1T)^2),
                     vgT_ok = vgT$ok, vgT_range = vgT$a, vgS_ok = src$vg$ok, vgS_range = src$vg$a,
                     lag75_empty = mean(lagE$cnt[, 2] == 0), w_max = w_max,
                     obs_T = mean(Tt$y), obs_S = mean(S$y))
  list(pred = pred, oob = list(A0 = oob0, A2 = oob2), diag = diag,
       fits = list(A0 = fit0, A2 = fit2, XE0 = XE0, XEP = XEP, XT0 = XT0, XP = XP, yP = yP,
                   p0 = p0, p1 = p1, p2 = p2, w7 = w7, nS = nS, nT = nT))
}
