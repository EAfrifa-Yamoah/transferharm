#' Two-region worlds for the transfer study
#'
#' Constants and the shifted world generator used by the transferHarm study.
#' A source region is an ordinary \code{\link[marineSim]{make_world}} world. A target
#' region is a second, independent world to which three dials are applied.
#'
#' \describe{
#'   \item{DEPTH_QUAD}{Curvature of the depth response in Section 3.1 (0.22).}
#'   \item{NICHE_WIDTH}{Width \eqn{\tau = 1/\sqrt{2 \times 0.22}} of the unimodal
#'     depth response implied by that curvature (about 1.51 standard deviations).}
#'   \item{TARGET_OFFSET_KM}{Offset added to the x coordinate of target cells so
#'     that the two regions never share a neighbourhood (1,000 km).}
#'   \item{N_SOURCE}{Source sample size in the transfer study (1,000).}
#'   \item{N_EVAL}{Number of target evaluation cells per realisation (1,500).}
#'   \item{TRANSFER_SEED}{Base seed of the transfer study.}
#' }
#' @name transfer_constants
#' @aliases DEPTH_QUAD NICHE_WIDTH TARGET_OFFSET_KM N_SOURCE N_EVAL TRANSFER_SEED
NULL

#' @rdname transfer_constants
#' @export
DEPTH_QUAD <- 0.22
#' @rdname transfer_constants
#' @export
NICHE_WIDTH <- 1 / sqrt(2 * DEPTH_QUAD)
#' @rdname transfer_constants
#' @export
TARGET_OFFSET_KM <- 1000
#' @rdname transfer_constants
#' @export
N_SOURCE <- 1000L
#' @rdname transfer_constants
#' @export
N_EVAL <- 1500L
#' @rdname transfer_constants
#' @export
TRANSFER_SEED <- 20270111L

#' Ground truth generator with shift dials
#'
#' Reproduces the random stream of \code{\link[marineSim]{make_world}} exactly and then
#' applies the dials, so that with every dial off the result is identical to
#' \code{make_world} for the same seed.
#'
#' \describe{
#'   \item{Covariate shift \code{dx}}{Added to the standardised depth and sea
#'     surface temperature fields. The response function is unchanged, so this is
#'     covariate shift in the strict sense.}
#'   \item{Response shift \code{df}}{Moves the optimum of the unimodal depth
#'     response by \code{df} niche widths, keeping its peak height. The depth
#'     coefficient becomes \eqn{\beta_d + 2 \times 0.22 \times df \times \tau}.}
#'   \item{Dependence shift \code{kappa}}{Multiplies the range of the latent
#'     spatial field.}
#'   \item{Intercept shift \code{d0}}{Added to the linear predictor.}
#'   \item{\code{latent_scale}}{Multiplies the latent spatial field and the
#'     persistent site effect. It sets the share of variance that covariates
#'     carry, and therefore how much of the truth can transfer at all.}
#' }
#'
#' @inheritParams marineSim::make_world
#' @param dx,df,kappa,d0 Shift dials; see Details.
#' @param recentre \code{"none"}, or \code{"prevalence"} / \code{"abundance"} to add an intercept that
#'   holds the grid mean of occurrence probability / expected count at its value without the response shift
#'   (first time step).
#' @param latent_scale Multiplier of the two latent fields.
#' @return A world as returned by \code{\link[marineSim]{make_world}}, with the dial values
#'   in element \code{dials}.
#' @export
make_world_shift <- function(stationary = TRUE, range_km = 80, n_time = 1L, seed = 0L,
                             dx = 0, df = 0, kappa = 1, d0 = 0, latent_scale = 1,
                             recentre = "none") {
  set.seed(seed); g <- GRID
  depth <- matern_grf(g, 45 / CELL_KM); subst <- matern_grf(g, 35 / CELL_KM)
  wave  <- matern_grf(g, 60 / CELL_KM)
  sst <- vector("list", n_time); sst[[1]] <- matern_grf(g, 45 / CELL_KM); rho <- 0.6
  if (n_time > 1) for (t in 2:n_time)
    sst[[t]] <- rho * sst[[t - 1]] + sqrt(1 - rho^2) * matern_grf(g, 45 / CELL_KM)
  spatial_re <- 2.55 * matern_grf(g, kappa * range_km / CELL_KM)
  persist <- 1.30 * matern_grf(g, 26 / CELL_KM)
  if (stationary) {
    b_depth <- matrix(-0.55, g, g); b_sst <- matrix(-0.45, g, g)
  } else {
    b_depth <- -0.55 + 0.20 * matern_grf(g, 250 / CELL_KM)
    b_sst   <- -0.45 + 0.20 * matern_grf(g, 250 / CELL_KM)
  }
  hab <- matern_grf(g, 120 / CELL_KM)
  struct <- (hab > stats::quantile(hab, 0.25)) * 1
  # ---- dials: applied after every field is drawn, so the stream is unchanged
  depth <- depth + dx
  sst <- lapply(sst, function(s) s + dx)
  z_s <- -0.55 / (2 * DEPTH_QUAD)                 # source optimum of the depth response
  z_t <- z_s + df * NICHE_WIDTH                   # target optimum
  b_depth <- b_depth + 2 * DEPTH_QUAD * (z_t - z_s)
  c_shift <- -DEPTH_QUAD * (z_t^2 - z_s^2)        # keeps the peak height
  spatial_re <- latent_scale * spatial_re
  persist <- latent_scale * persist
  # ---- optional re-centring: hold mean occurrence probability ("prevalence") or mean expected count
  # ("abundance") at its value without the response shift. Uses no random numbers.
  d_rc <- 0
  if (!identical(recentre, "none") && df != 0) {
    if (!recentre %in% c("prevalence", "abundance")) stop("recentre must be 'none', 'prevalence' or 'abundance'")
    part <- 0.10 + d0 + 0.45 * subst - 0.30 * wave + 0.22 * depth * wave + b_sst * sst[[1]] + spatial_re + persist
    eta_df <- part + c_shift + b_depth * depth - DEPTH_QUAD * depth^2
    eta_00 <- part + (b_depth - 2 * DEPTH_QUAD * (z_t - z_s)) * depth - DEPTH_QUAD * depth^2
    if (recentre == "abundance") {
      d_rc <- log(sum(struct * exp(ETA_SCALE * eta_00)) / sum(struct * exp(ETA_SCALE * eta_df))) / ETA_SCALE
    } else {
      tgt <- mean(struct * stats::plogis(eta_00))
      d_rc <- stats::uniroot(function(d) mean(struct * stats::plogis(eta_df + d)) - tgt, c(-30, 30), tol = 1e-10)$root
    }
  }
  eta <- p <- y <- mu <- ycount <- vector("list", n_time)
  for (t in seq_len(n_time)) {
    eta[[t]] <- 0.10 + d0 + d_rc + c_shift + b_depth * depth - DEPTH_QUAD * depth^2 + 0.45 * subst -
      0.30 * wave + 0.22 * depth * wave + b_sst * sst[[t]] + spatial_re + persist
    p[[t]] <- struct * stats::plogis(eta[[t]])
    y[[t]] <- matrix(stats::rbinom(g * g, 1, as.vector(p[[t]])), g, g)
    mu[[t]] <- struct * exp(C0_COUNT + ETA_SCALE * eta[[t]])
    ycount[[t]] <- matrix(stats::rpois(g * g, as.vector(mu[[t]])), g, g)
  }
  list(g = g, n_time = n_time, depth = depth, subst = subst, wave = wave, sst = sst,
       p = p, y = y, mu = mu, ycount = ycount, eta = eta, b_sst = b_sst, b_depth = b_depth,
       persist = persist, spatial_re = spatial_re, struct = struct,
       dials = list(dx = dx, df = df, kappa = kappa, d0 = d0, d_recentre = d_rc, latent_scale = latent_scale,
                    range_km = range_km, stationary = stationary))
}

#' Seeds of the transfer study
#'
#' World seeds depend on the realisation only, so every cell of the design sees
#' the same underlying fields and differs through its dials alone. Site seeds
#' depend on the realisation, the sample and the sample size.
#'
#' @param real Realisation index (0, 1, ...).
#' @param sample Sample index within the realisation (1, 2, ...).
#' @param n Sample size.
#' @param region \code{"S"} or \code{"T"}.
#' @return Integer seed.
#' @export
transfer_world_seed <- function(real, region = c("S", "T")) {
  region <- match.arg(region)
  TRANSFER_SEED + 1000L * as.integer(real) + if (region == "S") 1L else 2L
}

#' @rdname transfer_world_seed
#' @export
transfer_site_seed <- function(real, sample, n, region = c("S", "T")) {
  region <- match.arg(region)
  (TRANSFER_SEED %% 100000L) * 7L + 100003L * as.integer(real) + 1009L * as.integer(sample) +
    131L * as.integer(n) + if (region == "S") 17L else 29L
}

#' Realised shift between a source and a target world
#'
#' Nominal dials are not the whole story, because a covariate or response shift
#' also moves prevalence. This returns what a world pair actually exhibits.
#'
#' @param ws,wt Source and target worlds.
#' @param t Timestep.
#' @return A one row data frame: standardised mean differences of depth and SST,
#'   an overlap coefficient of the depth distributions, the mean absolute gap in
#'   occurrence probability caused by the response shift alone, prevalence in
#'   each region, and the share of linear predictor variance carried by
#'   covariates in the source.
#' @export
realised_shift <- function(ws, wt, t = 1L) {
  d <- wt$dials
  smd <- function(a, b) (mean(b) - mean(a)) / sqrt((stats::var(as.vector(a)) + stats::var(as.vector(b))) / 2)
  br <- seq(-6, 8, by = 0.25)
  hs <- graphics::hist(pmin(pmax(as.vector(ws$depth), -6), 8), breaks = br, plot = FALSE)$density
  ht <- graphics::hist(pmin(pmax(as.vector(wt$depth), -6), 8), breaks = br, plot = FALSE)$density
  overlap <- sum(pmin(hs, ht)) * 0.25
  # response gap: target truth against the source response function applied in the target
  z_s <- -0.55 / (2 * DEPTH_QUAD); z_t <- z_s + d$df * NICHE_WIDTH
  eta_src_fun <- wt$eta[[t]] - d$d0 - (-DEPTH_QUAD * (z_t^2 - z_s^2)) -
    2 * DEPTH_QUAD * (z_t - z_s) * wt$depth
  gap <- mean(abs(wt$struct * stats::plogis(eta_src_fun) - wt$p[[t]]))
  lat <- as.vector(ws$spatial_re + ws$persist)
  cov_share <- 1 - stats::var(lat) / stats::var(as.vector(ws$eta[[t]]))
  data.frame(smd_depth = smd(ws$depth, wt$depth), smd_sst = smd(ws$sst[[t]], wt$sst[[t]]),
             overlap_depth = overlap, response_gap = gap,
             prev_S = mean(ws$p[[t]]), prev_T = mean(wt$p[[t]]),
             mean_S = mean(ws$mu[[t]]), mean_T = mean(wt$mu[[t]]),
             cov_share_S = cov_share)
}
