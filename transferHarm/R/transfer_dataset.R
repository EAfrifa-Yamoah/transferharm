#' Expected log1p count under a Poisson mean
#'
#' The count forest of Section 3.3 regresses \code{log1p(y)}, so its estimand at
#' a cell is \eqn{E[\log(1 + Y)]}, not \eqn{\log(1 + \mu)}. This returns that
#' estimand exactly for \eqn{Y \sim \mathrm{Poisson}(\mu)}, and is the latent
#' truth against which count predictions are scored in the transfer study.
#'
#' @param mu Numeric vector of Poisson means (zeros allowed).
#' @return Numeric vector of \eqn{E[\log(1 + Y)]}.
#' @export
elog1p_pois <- function(mu) {
  out <- numeric(length(mu)); pos <- which(mu > 0)
  if (!length(pos)) return(out)
  kmax <- stats::qpois(1 - 1e-12, max(mu[pos])) + 1L
  lk <- log1p(0:kmax)
  out[pos] <- vapply(mu[pos], function(m) sum(lk * stats::dpois(0:kmax, m)), numeric(1))
  out
}

#' Evaluation cells of a realisation
#'
#' A fixed set of target cells per realisation, shared by every sample and every
#' cell of the design, so that predictions can be compared across samples.
#' @param real Realisation index.
#' @return Integer vector of \code{N_EVAL} cell indices.
#' @export
transfer_eval_cells <- function(real) {
  set.seed(transfer_world_seed(real, "T") + 500L)
  sample.int(GRID * GRID, N_EVAL)
}

#' Sums and counts behind the multi scale spatial lags
#'
#' The same neighbourhood means as \code{\link[marineSim]{spatial_lags}}, returned as sums
#' and counts so that the fallback value for empty neighbourhoods can be chosen
#' by the caller (it differs between a target-only and a pooled training set).
#' @inheritParams marineSim::spatial_lags
#' @return A list with matrices \code{sum} and \code{cnt}, one column per radius.
#' @export
lag_parts <- function(train_xy, train_y, query_xy, is_train) {
  D <- dist_km(query_xy, train_xy)
  s <- cnt <- matrix(0, nrow(query_xy), length(RADII_KM))
  for (k in seq_along(RADII_KM)) {
    mask <- D <= RADII_KM[k]
    if (is_train) diag(mask) <- FALSE
    cnt[, k] <- rowSums(mask); s[, k] <- as.vector(mask %*% train_y)
  }
  list(sum = s, cnt = cnt)
}

#' @rdname lag_parts
#' @param parts Output of \code{lag_parts}.
#' @param gm Fallback value for neighbourhoods with no training site.
#' @export
lag_fill <- function(parts, gm) ifelse(parts$cnt > 0, parts$sum / pmax(parts$cnt, 1), gm)

#' Feature matrix of the base learner in the transfer study
#'
#' Covariates, raw coordinates and the three spatial lags: a generic forest with
#' spatial structure, held fixed across every transfer arm.
#' @param X Covariate matrix from \code{\link[marineSim]{covariates}}.
#' @param xy Coordinates in kilometres.
#' @param lag Three column lag matrix.
#' @return A named numeric matrix.
#' @export
transfer_features <- function(X, xy, lag) {
  m <- cbind(X, xy, lag)
  colnames(m) <- c("depth", "subst", "wave", "sst", "cx", "cy", "lag25", "lag75", "lag150")
  m
}

#' One dataset of the transfer study
#'
#' Draws a source sample of \code{n_s} random sites and a target sample of
#' \code{n_t} sites, and attaches the fixed evaluation cells of the realisation
#' with their latent truth. Target coordinates are offset by
#' \code{TARGET_OFFSET_KM} so that the regions never share a neighbourhood.
#'
#' @param ws,wt Source and target worlds.
#' @param real,sample Realisation and sample indices (they fix the site seeds).
#' @param n_t Target sample size.
#' @param design_t Target sampling design.
#' @param response \code{"binary"} or \code{"abundance"}.
#' @param n_s Source sample size.
#' @param eval_idx Evaluation cells, by default those of the realisation.
#' @return A list with elements \code{S}, \code{T} (sites, coordinates,
#'   covariates, responses) and \code{E} (evaluation cells, covariates, latent
#'   truth, held out responses and a flag for cells that are not target sites).
#' @export
build_transfer_dataset <- function(ws, wt, real, sample, n_t, design_t = "random",
                                   response = "binary", n_s = N_SOURCE,
                                   eval_idx = transfer_eval_cells(real)) {
  te <- 1L
  set.seed(transfer_site_seed(real, sample, n_s, "S")); site_s <- sample_sites(n_s, "random")
  set.seed(transfer_site_seed(real, sample, n_t, "T")); site_t <- sample_sites(n_t, design_t)
  obs_s <- if (response == "binary") ws$y[[te]] else ws$ycount[[te]]
  obs_t <- if (response == "binary") wt$y[[te]] else wt$ycount[[te]]
  off <- function(xy) { xy[, 1] <- xy[, 1] + TARGET_OFFSET_KM; xy }
  truth <- if (response == "binary") as.numeric(wt$p[[te]][eval_idx])
           else elog1p_pois(as.numeric(wt$mu[[te]][eval_idx]))
  list(S = list(site = site_s, xy = cell_xy(site_s), X = covariates(ws, site_s, te),
                y = as.numeric(obs_s[site_s])),
       T = list(site = site_t, xy = off(cell_xy(site_t)), X = covariates(wt, site_t, te),
                y = as.numeric(obs_t[site_t])),
       E = list(idx = eval_idx, xy = off(cell_xy(eval_idx)), X = covariates(wt, eval_idx, te),
                truth = truth, y = as.numeric(obs_t[eval_idx]), keep = !(eval_idx %in% site_t)),
       response = response, real = real, sample = sample, n_t = n_t, design_t = design_t)
}
