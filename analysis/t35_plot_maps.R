# =============================================================================
# t35_plot_maps.R  illustrative maps of transfer and of reported uncertainty
# =============================================================================
# One data set, fixed before looking at any map: realisation 2 (the first
# confirmatory realisation), sample 1, 50 surveyed target sites, balanced world,
# covariates only, no covariate or dependence shift. Models are refitted with 500
# trees and predicted at every cell of the target grid.
# Map A: truth and three predictions under a response shift of 3 niche widths
#   with prevalence held fixed, with the absolute error of each prediction.
# Map B: for the pooled model, actual absolute error, the half-width of the 90%
#   interval it reports (infinitesimal jackknife) and whether that interval
#   contains the truth, without and with the response shift.
# These maps illustrate one data set. The evidence is in the replicated tables.
# Colour: one ramp per quantity (plot_labels.R). Occurrence probability is drawn
# in the mako ramp, absolute error and interval half-width in the rocket ramp,
# coverage in two neutral greys. No titles: captions live in the text.
# Usage: Rscript t35_plot_maps.R
# =============================================================================
suppressPackageStartupMessages({library(ggplot2); library(grid); library(gtable); library(marineSim); library(transferHarm)}); source("plot_labels.R")
stopifnot("marineSim 2.3.0 or later is required" = utils::packageVersion("marineSim") >= "2.3.0")
REAL <- 2L; SMP <- 1L; N_T <- 50L; LS <- 0.376; FEAT <- "covariates"; S <- file.path("..", "results", "summary")
all_cells <- seq_len(GRID * GRID); xy <- cell_xy(all_cells)
ws <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(REAL, "S"), latent_scale = LS)
one <- function(df) { wt <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(REAL, "T"), df = df, latent_scale = LS, recentre = "prevalence")
  ds <- build_transfer_dataset(ws, wt, REAL, SMP, N_T, eval_idx = all_cells)
  a <- transfer_arms(ds, wt, 20261216L, arms = c("A0", "A1", "A2", "A7"), keep.inbag = TRUE, trees = UQ_TREES, features = FEAT)
  u <- transfer_uq_binary(ds, a); list(ds = ds, a = a, u = u, habitat = as.vector(wt$struct) == 1) }
off <- one(0); on <- one(3); k <- on$ds$E$keep
risk <- function(o, arm) mean((o$a$pred[o$ds$E$keep, arm] - o$ds$E$truth[o$ds$E$keep])^2)
cat("Data set: realisation", REAL, "sample", SMP, "n_t", N_T, "features", FEAT, "\n")
cat(sprintf("Shift 3, prevalence fixed: risk target-only %.4f, pooled %.4f, combined %.4f, source alone %.4f; H pooled %.2f, H combined %.2f; gate weight on pooled %.1f\n",
            risk(on, "A0"), risk(on, "A2"), risk(on, "A7"), risk(on, "A1"), risk(on, "A2") / risk(on, "A0"), risk(on, "A7") / risk(on, "A0"), on$a$diag$gate_w))
cat(sprintf("No shift: risk target-only %.4f, pooled %.4f; H pooled %.2f\n", risk(off, "A0"), risk(off, "A2"), risk(off, "A2") / risk(off, "A0")))
cat(sprintf("Scored cells: share kept %.3f, share habitat %.3f, kept identical to habitat: %s\n", mean(k), mean(on$habitat), isTRUE(all(k == on$habitat))))
site <- data.frame(x = on$ds$T$xy[, 1] - TARGET_OFFSET_KM, y = on$ds$T$xy[, 2], present = on$ds$T$y)
map_theme <- theme_bw(base_size = 9) + theme(panel.grid = element_blank(), strip.background = element_rect(fill = "grey95"), strip.placement = "outside",
  legend.title = element_text(face = "bold"), panel.spacing = grid::unit(0.5, "lines"))
mapx <- scale_x_continuous(breaks = c(100, 200, 300)); mapy <- scale_y_continuous(breaks = c(100, 200, 300))
# Each figure is written twice: a 600 dpi PNG (ragg when installed, for cleaner text) and a PDF with vector text.
# Cells are drawn as an image with each cell split into sub-cells (upsample_cells), so they stay exact squares.
draw <- function(g, stem, w, h) { f <- file.path(FIG_DIR, paste0(stem, ".png"))
  if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png(f, width = w, height = h, units = "in", res = 600) else grDevices::png(f, width = w, height = h, units = "in", res = 600, type = "cairo")
  grid::grid.newpage(); grid::grid.draw(g); grDevices::dev.off()
  save_pdf(g, file.path(FIG_DIR, paste0(stem, ".pdf")), w, h) }

# ---- Map A: two rows, one ramp each, stacked with a shared column layout
COLS <- c("Truth in the target region", "Model fitted to the 50\ntarget sites only", "One model fitted to source\nand target sites pooled", "Pooled and target-only models\ncombined by error on target sites")
ROWS <- c("Probability of occurrence", "Absolute error of the prediction")
mk <- function(v, col, row) data.frame(x = xy[, 1], y = xy[, 2], value = v, col = COLS[col], row = ROWS[row])
tr <- on$ds$E$truth; A <- rbind(mk(tr, 1, 1), mk(on$a$pred[, "A0"], 2, 1), mk(on$a$pred[, "A2"], 3, 1), mk(on$a$pred[, "A7"], 4, 1),
  mk(rep(NA_real_, length(tr)), 1, 2), mk(abs(on$a$pred[, "A0"] - tr), 2, 2), mk(abs(on$a$pred[, "A2"] - tr), 3, 2), mk(abs(on$a$pred[, "A7"] - tr), 4, 2))
A$col <- factor(A$col, levels = COLS); A$row <- factor(A$row, levels = ROWS)
sp <- data.frame(site, col = factor(COLS[1], levels = COLS), row = factor(ROWS[2], levels = ROWS)); sp$obs <- factor(ifelse(sp$present == 1, "Present", "Absent"), levels = c("Present", "Absent"))
note <- data.frame(x = 200, y = 374, col = factor(COLS[1], levels = COLS), row = factor(ROWS[2], levels = ROWS), lab = "The 50 surveyed target sites\n(filled: present, open: absent)")
pA1 <- ggplot(upsample_cells(subset(A, row == ROWS[1])), aes(x, y)) + geom_raster(aes(fill = value)) + facet_grid(row ~ col, switch = "y") + coord_equal(expand = FALSE) + mapx + mapy +
  scale_fill_gradientn(colours = MAP_PROB, limits = c(0, 1), name = "Probability") + labs(x = NULL, y = "Northing (km)") + map_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
pA2 <- ggplot(upsample_cells(subset(A, row == ROWS[2])), aes(x, y)) + geom_raster(aes(fill = value)) + geom_point(data = sp, aes(shape = obs), size = 1.1, colour = "black") +
  geom_text(data = note, aes(label = lab), size = 2.4, lineheight = 0.95) + facet_grid(row ~ col, switch = "y") + coord_equal(expand = FALSE) + mapx + mapy +
  scale_fill_gradientn(colours = MAP_ERR, limits = c(0, 1), na.value = "white", name = "Absolute error") + scale_shape_manual(values = c(Present = 16, Absent = 1), guide = "none") +
  labs(x = "Easting (km)", y = "Northing (km)") + map_theme + theme(strip.text.x = element_blank(), strip.background.x = element_blank())
g1 <- ggplotGrob(pA1); g2 <- ggplotGrob(pA2); gA <- rbind(g1, g2, size = "first"); gA$widths <- grid::unit.pmax(g1$widths, g2$widths)
draw(gA, "map_transfer", 9.4, 4.9)

# ---- Map B: error and half-width share one ramp; coverage has its own two-level key
QC <- c("Actual absolute error\nof the pooled model", "Half-width of the 90% interval\nthe model reports", "Does that interval\ncontain the truth?")
SR <- c("No response shift", "Response shift of 3 niche widths,\ntarget prevalence held fixed")
ub <- function(o, r) { p <- o$a$pred[, "A2"]; hw <- stats::qnorm(0.95) * o$u$A2$sd[, "U3"]; t0 <- o$ds$E$truth; miss <- as.numeric(abs(p - t0) > hw)
  kk <- o$ds$E$keep; cat(sprintf("%s: mean absolute error %.3f (SD over cells %.3f), mean half-width %.3f (SD %.3f), share of cells missed %.2f, Spearman correlation of error with half-width %.3f\n", gsub("\n", " ", SR[r]), mean(abs(p - t0)[kk]), stats::sd(abs(p - t0)[kk]), mean(hw[kk]), stats::sd(hw[kk]), mean(miss[kk]), stats::cor(abs(p - t0)[kk], hw[kk], method = "spearman")))
  rbind(data.frame(x = xy[, 1], y = xy[, 2], value = abs(p - t0), q = QC[1], s = SR[r]), data.frame(x = xy[, 1], y = xy[, 2], value = pmin(hw, 1), q = QC[2], s = SR[r]),
        data.frame(x = xy[, 1], y = xy[, 2], value = miss, q = QC[3], s = SR[r])) }
B <- rbind(ub(off, 1), ub(on, 2)); B$q <- factor(B$q, levels = QC); B$s <- factor(B$s, levels = SR)
B3 <- subset(B, q == QC[3]); B3$cover <- factor(ifelse(B3$value == 1, "No", "Yes"), levels = names(MISS_COL))
pB1 <- ggplot(upsample_cells(subset(B, q != QC[3])), aes(x, y)) + geom_raster(aes(fill = value)) + facet_grid(s ~ q, switch = "y") + coord_equal(expand = FALSE) + mapx + mapy +
  scale_fill_gradientn(colours = MAP_ERR, limits = c(0, 1), name = "Absolute error or interval half-width, on the probability scale") + labs(x = "Easting (km)", y = "Northing (km)") + map_theme +
  theme(legend.position = "bottom", legend.key.width = grid::unit(1.2, "cm")) + guides(fill = guide_colourbar(title.position = "top"))
pB3 <- ggplot(upsample_cells(B3), aes(x, y)) + geom_raster(aes(fill = cover)) + facet_grid(s ~ q) + coord_equal(expand = FALSE) + mapx + mapy +
  scale_fill_manual(values = MISS_COL, name = "Truth inside the 90% interval") + labs(x = "Easting (km)", y = NULL) + map_theme +
  theme(legend.position = "bottom", strip.text.y = element_blank(), strip.background.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) + guides(fill = guide_legend(title.position = "top"))
h1 <- ggplotGrob(pB1); h3 <- ggplotGrob(pB3); gB <- cbind(h1, h3, size = "first"); gB$heights <- grid::unit.pmax(h1$heights, h3$heights)
draw(gB, "map_uncertainty", 7.6, 5.6); cat("written map_transfer and map_uncertainty as .png (600 dpi) and .pdf (vector)\n")
