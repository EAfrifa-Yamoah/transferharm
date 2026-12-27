# =============================================================================
# t36_plot_maps_by_n.R  supplementary maps: the illustration of t35 at every sample size
# =============================================================================
# Same choices as t35_plot_maps.R, fixed before any map was drawn: realisation 2,
# sample 1, balanced world, covariates only, response shift of 3 niche widths with
# target prevalence held fixed, no covariate or dependence shift, 500 trees.
# The number of surveyed target sites is 25, 50, 100 and 250 (levels of the design) and
# 500, which lies outside the replicated design and is shown only as a well-sampled
# reference. The 10-site level of the design is left out of the maps: there the
# target-only model falls back to a constant. Sites are drawn afresh at each level,
# so the rows are not nested subsets of one another.
# Map S1: truth with the surveyed sites, and the three predictions, by sample size.
# Map S2: absolute error of the three predictions, by sample size.
# Map S3: pooled model, actual error, reported 90% half-width and coverage, by sample size.
# One data set per row. The evidence is in the replicated tables, not in these maps.
# A table of the per-row numbers is written beside the figures.
# Usage: Rscript t36_plot_maps_by_n.R
# =============================================================================
suppressPackageStartupMessages({library(ggplot2); library(grid); library(gtable); library(marineSim); library(transferHarm)}); source("plot_labels.R")
stopifnot("marineSim 2.3.0 or later is required" = utils::packageVersion("marineSim") >= "2.3.0")
REAL <- 2L; SMP <- 1L; LS <- 0.376; FEAT <- "covariates"; DF <- 3; NS <- c(25L, 50L, 100L, 250L, 500L)
S <- file.path("..", "results", "summary")
all_cells <- seq_len(GRID * GRID); xy <- cell_xy(all_cells)
ws <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(REAL, "S"), latent_scale = LS)
wt <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(REAL, "T"), df = DF, latent_scale = LS, recentre = "prevalence")
one <- function(n_t) { ds <- build_transfer_dataset(ws, wt, REAL, SMP, n_t, eval_idx = all_cells)
  a <- transfer_arms(ds, wt, 20261216L, arms = c("A0", "A1", "A2", "A7"), keep.inbag = TRUE, trees = UQ_TREES, features = FEAT)
  list(ds = ds, a = a, u = transfer_uq_binary(ds, a)) }
runs <- lapply(NS, one); names(runs) <- NS
ROWLAB <- setNames(paste0(NS, " surveyed\ntarget sites"), NS)
map_theme <- theme_bw(base_size = 8) + theme(panel.grid = element_blank(), strip.background = element_rect(fill = "grey95"), strip.placement = "outside",
  legend.title = element_text(face = "bold"), legend.position = "bottom", legend.key.width = grid::unit(1.1, "cm"), panel.spacing = grid::unit(0.4, "lines"))
mapx <- scale_x_continuous(breaks = c(100, 200, 300)); mapy <- scale_y_continuous(breaks = c(100, 200, 300))
draw <- function(g, stem, w, h) { f <- file.path(FIG_DIR, paste0(stem, ".png"))
  if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png(f, width = w, height = h, units = "in", res = 600) else grDevices::png(f, width = w, height = h, units = "in", res = 600, type = "cairo")
  grid::grid.newpage(); grid::grid.draw(g); grDevices::dev.off()
  save_pdf(g, file.path(FIG_DIR, paste0(stem, ".pdf")), w, h) }
cell <- function(v, col, n, lev) data.frame(x = xy[, 1], y = xy[, 2], value = v, col = factor(col, levels = lev), n = factor(unname(ROWLAB[as.character(n)]), levels = unname(ROWLAB)))

# ---- per-row numbers (one data set each; illustration only)
tab <- do.call(rbind, lapply(NS, function(n) { o <- runs[[as.character(n)]]; k <- o$ds$E$keep; t0 <- o$ds$E$truth
  r <- function(arm) mean((o$a$pred[k, arm] - t0[k])^2); p <- o$a$pred[, "A2"]; hw <- stats::qnorm(0.95) * o$u$A2$sd[, "U3"]
  data.frame(n_t = n, presences = sum(o$ds$T$y), target_only_is_constant = length(unique(round(o$a$pred[, "A0"], 12))) == 1,
    risk_target_only = r("A0"), risk_pooled = r("A2"), risk_combined = r("A7"), H_pooled = r("A2") / r("A0"), H_combined = r("A7") / r("A0"),
    gate_weight_on_pooled = o$a$diag$gate_w, pooled_mean_abs_error = mean(abs(p - t0)[k]), pooled_mean_half_width = mean(hw[k]), pooled_share_missed = mean((abs(p - t0) > hw)[k])) }))
utils::write.csv(tab, file.path(S, "map_illustration_by_n.csv"), row.names = FALSE); print(format(tab, digits = 3), row.names = FALSE)

# ---- Map S1: truth with sites, and three predictions
C1 <- c("Truth, with the surveyed sites\n(filled: present, open: absent)", "Model fitted to the\ntarget sites only", "One model fitted to source\nand target sites pooled", "Pooled and target-only models\ncombined by error on target sites")
P <- do.call(rbind, lapply(NS, function(n) { o <- runs[[as.character(n)]]
  rbind(cell(o$ds$E$truth, C1[1], n, C1), cell(o$a$pred[, "A0"], C1[2], n, C1), cell(o$a$pred[, "A2"], C1[3], n, C1), cell(o$a$pred[, "A7"], C1[4], n, C1)) }))
sites <- do.call(rbind, lapply(NS, function(n) { o <- runs[[as.character(n)]]
  data.frame(x = o$ds$T$xy[, 1] - TARGET_OFFSET_KM, y = o$ds$T$xy[, 2], present = o$ds$T$y, col = factor(C1[1], levels = C1), n = factor(unname(ROWLAB[as.character(n)]), levels = unname(ROWLAB))) }))
p1 <- ggplot(upsample_cells(P, 4L), aes(x, y)) + geom_raster(aes(fill = value)) +
  geom_point(data = subset(sites, present == 0), shape = 21, fill = "white", colour = "black", size = 0.6, stroke = 0.2) +
  geom_point(data = subset(sites, present == 1), shape = 21, fill = "black", colour = "white", size = 0.6, stroke = 0.2) +
  facet_grid(n ~ col, switch = "y") + coord_equal(expand = FALSE) + mapx + mapy +
  scale_fill_gradientn(colours = MAP_PROB, limits = c(0, 1), name = "Probability of occurrence") +
  labs(x = "Easting (km)", y = "Northing (km)") + map_theme + guides(fill = guide_colourbar(title.position = "top"))
draw(ggplotGrob(p1), "maps_by_n_predictions", 7.2, 9.3)

# ---- Map S2: absolute error of the three predictions
C2 <- C1[2:4]
E <- do.call(rbind, lapply(NS, function(n) { o <- runs[[as.character(n)]]; t0 <- o$ds$E$truth
  rbind(cell(abs(o$a$pred[, "A0"] - t0), C2[1], n, C2), cell(abs(o$a$pred[, "A2"] - t0), C2[2], n, C2), cell(abs(o$a$pred[, "A7"] - t0), C2[3], n, C2)) }))
p2 <- ggplot(upsample_cells(E, 4L), aes(x, y)) + geom_raster(aes(fill = value)) + facet_grid(n ~ col, switch = "y") + coord_equal(expand = FALSE) + mapx + mapy +
  scale_fill_gradientn(colours = MAP_ERR, limits = c(0, 1), name = "Absolute error of the prediction") +
  labs(x = "Easting (km)", y = "Northing (km)") + map_theme + guides(fill = guide_colourbar(title.position = "top"))
draw(ggplotGrob(p2), "maps_by_n_errors", 5.7, 9.3)

# ---- Map S3: pooled model, error against reported uncertainty
C3 <- c("Actual absolute error\nof the pooled model", "Half-width of the 90% interval\nthe model reports", "Does that interval\ncontain the truth?")
U <- do.call(rbind, lapply(NS, function(n) { o <- runs[[as.character(n)]]; t0 <- o$ds$E$truth; p <- o$a$pred[, "A2"]; hw <- stats::qnorm(0.95) * o$u$A2$sd[, "U3"]
  rbind(cell(abs(p - t0), C3[1], n, C3), cell(pmin(hw, 1), C3[2], n, C3), cell(as.numeric(abs(p - t0) > hw), C3[3], n, C3)) }))
U3 <- subset(U, col == C3[3]); U3$cover <- factor(ifelse(U3$value == 1, "No", "Yes"), levels = names(MISS_COL))
p3a <- ggplot(upsample_cells(subset(U, col != C3[3]), 4L), aes(x, y)) + geom_raster(aes(fill = value)) + facet_grid(n ~ col, switch = "y") + coord_equal(expand = FALSE) + mapx + mapy +
  scale_fill_gradientn(colours = MAP_ERR, limits = c(0, 1), name = "Absolute error or half-width (probability scale)") +
  labs(x = "Easting (km)", y = "Northing (km)") + map_theme + guides(fill = guide_colourbar(title.position = "top"))
p3b <- ggplot(upsample_cells(U3, 4L), aes(x, y)) + geom_raster(aes(fill = cover)) + facet_grid(n ~ col) + coord_equal(expand = FALSE) + mapx + mapy +
  scale_fill_manual(values = MISS_COL, name = "Truth inside the interval") + labs(x = "Easting (km)", y = NULL) + map_theme +
  theme(strip.text.y = element_blank(), strip.background.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) + guides(fill = guide_legend(title.position = "top"))
ga <- ggplotGrob(p3a); gb <- ggplotGrob(p3b); g3 <- cbind(ga, gb, size = "first"); g3$heights <- grid::unit.pmax(ga$heights, gb$heights)
draw(g3, "maps_by_n_uncertainty", 5.9, 9.3); cat("written maps_by_n_predictions, maps_by_n_errors, maps_by_n_uncertainty (.png at 600 dpi, .pdf) and map_illustration_by_n.csv\n")
