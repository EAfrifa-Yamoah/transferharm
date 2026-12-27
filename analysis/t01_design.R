# =============================================================================
# t01_design.R  design grids and shared settings of the transfer study
# =============================================================================
suppressPackageStartupMessages({library(marineSim); library(transferHarm)}); stopifnot("marineSim 2.3.0 or later is required" = utils::packageVersion("marineSim") >= "2.3.0")

ARMS <- c("A0", "A1", "A2", "A4", "A5", "A6a", "A6b", "A7")
N_REAL <- 8L                      # field realisations per harm-map cell (0..7); uncertainty experiments use 0..5

# One row per cell. cell_id is stable: it is part of every seed and file name.
design_grid <- function(experiment) {
  hm <- function(n_t, dx, df, kappa, features, response) expand.grid(n_t = n_t, dx = dx, df = df, kappa = kappa,
          features = features, response = response, stringsAsFactors = FALSE)
  g <- switch(experiment,
    # E1 is the protocol's harm map. E1b and E1c are Amendment 01: stronger response shift, and covariates only.
    E1  = hm(c(10, 25, 50, 100, 250), c(0, 0.5, 1.5), c(0, 0.5, 1), c(0.5, 1, 2), "all", "binary"),
    E1b = hm(c(10, 25, 50, 100, 250), c(0, 0.5, 1.5), c(2, 3), 1, "all", "binary"),
    E1c = hm(c(10, 25, 50, 100, 250), c(0, 0.5, 1.5), c(0, 0.5, 1, 2, 3), 1, "covariates", "binary"),
    # Amendment 02: region indicator (E1d); dependence dial crossed in the amended cells (E1e, E1f).
    E1d = hm(c(10, 25, 50, 100, 250), c(0, 0.5, 1.5), c(0, 0.5, 1, 2, 3), 1, "region", "binary"),
    E1e = hm(c(10, 25, 50, 100, 250), c(0, 0.5, 1.5), c(2, 3), c(0.5, 2), "all", "binary"),
    E1f = hm(c(10, 25, 50, 100, 250), c(0, 0.5, 1.5), c(0, 0.5, 1, 2, 3), c(0.5, 2), "covariates", "binary"),
    C1  = hm(c(10, 50, 250), c(0, 1.5), c(0, 1, 3), 1, c("all", "covariates"), "abundance"),
    E3  = rbind(hm(c(10, 50, 250), c(0, 1.5), c(0, 3), c(1, 2), "all", "binary"),
                hm(c(10, 50, 250), c(0, 1.5), c(0, 3), 1, "covariates", "binary")),
    C3  = rbind(hm(c(10, 50, 250), c(0, 1.5), c(0, 3), c(1, 2), "all", "abundance"),
                hm(c(10, 50, 250), c(0, 1.5), c(0, 3), 1, "covariates", "abundance")),
    # Amendment 02: E3 and C3 with a response shift that holds prevalence (mean count) fixed.
    E3p = design_grid("E3")[, c("n_t", "dx", "df", "kappa", "features", "response")],
    C3p = design_grid("C3")[, c("n_t", "dx", "df", "kappa", "features", "response")],
    stop("unknown experiment: ", experiment))
  g$recentre <- if (experiment == "E3p") "prevalence" else if (experiment == "C3p") "abundance" else "none"
  g$experiment <- experiment
  g$cell_id <- paste0(sprintf("%s_n%03d_dx%s_df%s_k%s", experiment, g$n_t, g$dx, g$df, g$kappa),
                      ifelse(g$features == "covariates", "_cov", ""))
  g$samples <- if (experiment %in% c("E3", "C3", "E3p", "C3p")) 20L else 5L
  g
}

forest_seed <- function(real, sample, cell_index) 900001L + 100003L * real + 1009L * sample + 7L * cell_index
