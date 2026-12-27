# =============================================================================
# t37_plot_schematic.R  Figure 1: schematic of the simulation framework (draft)
# =============================================================================
# Four bands. (a) Source and target truth with their surveyed sites. (b) The three
# controlled differences: covariate shift (distribution of depth), response shift
# (response to depth) and dependence shift (latent field with its range halved and
# doubled). (c) The strategies, with the three predictor sets. (d) What is scored.
# Maps and curves are computed from one simulated pair of regions (realisation 2,
# balanced scenario); nothing in the figure is a result.
# The figure is drawn at its printed width (6.5 in), so the font sizes below are
# the sizes on the page: nothing smaller than 7 pt.
# Colours follow plot_labels.R: the probability ramp for occurrence, and the colours
# of the source-only, pooled and combined models used in the other figures.
# Usage: Rscript t37_plot_schematic.R
# =============================================================================
suppressPackageStartupMessages({library(ggplot2); library(grid); library(marineSim); library(transferHarm)}); source("plot_labels.R")
stopifnot("marineSim 2.3.0 or later is required" = utils::packageVersion("marineSim") >= "2.3.0")
REAL <- 2L; LS <- 0.376; S <- file.path("..", "results", "summary"); Q <- 0.22; BD <- -0.55
world <- function(region, ...) make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(REAL, region), latent_scale = LS, ...)
ws <- world("S"); wt <- world("T"); all_cells <- seq_len(GRID * GRID); xy <- cell_xy(all_cells)
ds <- build_transfer_dataset(ws, wt, REAL, 1L, 50L, eval_idx = all_cells)
FS <- 7.5   # base font size of the small plots, in points
# Axis numbers are drawn as expressions so that negative values carry a true minus sign: save_pdf() prints "-" in
# ordinary text as a hyphen, which is right for words (target-only) and wrong for numbers.
neg <- function(v) parse(text = format(v, trim = TRUE))
small <- theme_bw(base_size = FS) + theme(panel.grid = element_blank(), plot.margin = margin(2, 6, 2, 4), axis.text = element_text(size = 7, colour = "grey15"), axis.title = element_text(size = FS),
  panel.border = element_rect(fill = NA, colour = "grey20", linewidth = 0.5), legend.text = element_text(size = FS), legend.key.width = unit(0.8, "cm"), legend.key.height = unit(0.3, "cm"), legend.margin = margin(0, 0, 0, 0))

# ---- (a) truth and surveyed sites in the two regions
RG <- c("Source region\n1,000 surveyed sites", "Target region\n10 to 250 surveyed sites (50 shown)")
M <- rbind(data.frame(x = xy[, 1], y = xy[, 2], value = as.vector(ws$p[[1]]), region = RG[1]), data.frame(x = xy[, 1], y = xy[, 2], value = as.vector(wt$p[[1]]), region = RG[2]))
P <- rbind(data.frame(x = ds$S$xy[, 1], y = ds$S$xy[, 2], region = RG[1]), data.frame(x = ds$T$xy[, 1] - TARGET_OFFSET_KM, y = ds$T$xy[, 2], region = RG[2]))
M$region <- factor(M$region, levels = RG); P$region <- factor(P$region, levels = RG)
pa <- ggplot(upsample_cells(M, 8L), aes(x, y)) + geom_raster(aes(fill = value)) + geom_point(data = P, aes(size = region), shape = 21, fill = "white", colour = "black", stroke = 0.2) +
  scale_size_manual(values = setNames(c(0.55, 1.5), RG), guide = "none") + facet_wrap(~region, nrow = 1) + coord_equal(expand = FALSE) +
  scale_fill_gradientn(colours = MAP_PROB, limits = c(0, 1), name = "True probability\nof occurrence") + theme_void(base_size = FS) +
  theme(strip.text = element_text(size = 8, lineheight = 0.95, margin = margin(b = 3)), panel.border = element_rect(fill = NA, colour = "grey20", linewidth = 0.5), panel.spacing = unit(1.6, "lines"),
        legend.title = element_text(size = FS), legend.text = element_text(size = 7), legend.key.height = unit(0.5, "cm"), legend.key.width = unit(0.3, "cm"), plot.margin = margin(2, 2, 2, 2))

# ---- (b) the three controlled differences
WHO <- c("Source", "Target after the shift")
dd <- rbind(data.frame(depth = as.vector(ws$depth), who = WHO[1]), data.frame(depth = as.vector(world("T", dx = 1.5)$depth), who = WHO[2])); dd$who <- factor(dd$who, levels = WHO)
pb1 <- ggplot(dd, aes(depth, linetype = who)) + stat_density(geom = "line", position = "identity", colour = "grey10", linewidth = 0.7) +
  scale_linetype_manual(values = setNames(c("solid", "dashed"), WHO), name = NULL) + scale_x_continuous(labels = neg) + labs(x = "Depth (standard deviations)", y = "Share of the region") + small +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "none")
zs <- BD / (2 * Q); zt <- zs + 3 * NICHE_WIDTH; d <- seq(-5, 7, by = 0.05)
rc <- rbind(data.frame(depth = d, p = stats::plogis(0.10 + BD * d - Q * d^2), who = WHO[1]),
            data.frame(depth = d, p = stats::plogis(0.10 - Q * (zt^2 - zs^2) + (BD + 2 * Q * (zt - zs)) * d - Q * d^2), who = WHO[2])); rc$who <- factor(rc$who, levels = WHO)
pb2 <- ggplot(rc, aes(depth, p, linetype = who)) + geom_line(colour = "grey10", linewidth = 0.7) + scale_linetype_manual(values = setNames(c("solid", "dashed"), WHO), name = NULL) +
  annotate("segment", x = zs, xend = zt, y = 0.68, yend = 0.68, arrow = grid::arrow(length = unit(1.4, "mm"), ends = "both"), linewidth = 0.4) + annotate("text", x = (zs + zt) / 2, y = 0.75, label = "3 niche widths", size = 7 / .pt) +
  scale_y_continuous(limits = c(0, 0.8)) + scale_x_continuous(labels = neg) + labs(x = "Depth (standard deviations)", y = "Probability of occurrence") + small + theme(legend.position = "none")
KL <- c("Range halved", "Range doubled")
lf <- rbind(data.frame(x = xy[, 1], y = xy[, 2], value = as.vector(world("T", kappa = 0.5)$spatial_re), k = KL[1]), data.frame(x = xy[, 1], y = xy[, 2], value = as.vector(world("T", kappa = 2)$spatial_re), k = KL[2])); lf$k <- factor(lf$k, levels = KL)
pb3 <- ggplot(upsample_cells(lf, 8L), aes(x, y)) + geom_raster(aes(fill = value)) + facet_wrap(~k, nrow = 1) + coord_equal(expand = FALSE) + scale_fill_gradient(low = "white", high = "black", guide = "none") +
  theme_void(base_size = FS) + theme(strip.text = element_text(size = FS, margin = margin(b = 2)), panel.border = element_rect(fill = NA, colour = "grey20", linewidth = 0.5), panel.spacing = unit(0.5, "lines"), plot.margin = margin(2, 2, 2, 4))

# ---- drawing
txt <- function(label, x, y, size = 7, face = "plain", just = "centre", col = "black") grid.text(label, x, y, just = just, gp = gpar(fontsize = size, fontface = face, col = col, lineheight = 1.0))
box <- function(x, w, title, body, col, y = 0.61, h = 0.70) { grid.roundrect(x, y, w, h, r = unit(1.5, "mm"), gp = gpar(col = col, fill = "white", lwd = 2.2))
  txt(title, x, y + 0.31 * h, 8, "bold"); txt(body, x, y - 0.10 * h, 7) }
band <- function(row) viewport(layout.pos.row = row, layout.pos.col = 1)
heading <- function(row, letter, label) { pushViewport(band(row)); txt(letter, 0.004, 0.45, 11, "bold", "left"); txt(label, 0.04, 0.45, 9, "bold", "left"); popViewport() }
key <- function(x, y, lty, label) { grid.segments(x, y, x + 0.06, y, gp = gpar(lty = lty, lwd = 1.6, col = "grey10")); txt(label, x + 0.07, y, FS, just = "left") }
schematic <- function() {
  grid.newpage(); pushViewport(viewport(layout = grid.layout(8, 1, heights = unit(c(0.26, 2.25, 0.30, 2.20, 0.30, 1.38, 0.30, 0.88), "in"))))
  heading(1, "a", "Simulate two regions, 1,000 km apart, with a known truth")
  pushViewport(band(2)); print(pa, newpage = FALSE); popViewport()
  heading(3, "b", "Make the target differ from the source in one controlled way at a time")
  pushViewport(band(4)); pushViewport(viewport(layout = grid.layout(3, 3, heights = unit(c(0.36, 1, 0.22), c("in", "null", "in")), widths = unit(c(1, 1, 1.2), "null"))))
  lab1 <- c("Covariate shift", "Response shift", "Dependence shift"); lab2 <- c("different environmental conditions", "a different response to the environment", "patchier or smoother unexplained variation")
  for (j in 1:3) { pushViewport(viewport(layout.pos.row = 1, layout.pos.col = j)); txt(lab1[j], 0.5, 0.74, 8, "bold"); txt(lab2[j], 0.5, 0.24, 7); popViewport() }
  pl <- list(pb1, pb2, pb3); for (j in 1:3) { pushViewport(viewport(layout.pos.row = 2, layout.pos.col = j)); print(pl[[j]], newpage = FALSE); popViewport() }
  pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1:2)); key(0.22, 0.5, "solid", WHO[1]); key(0.50, 0.5, "dashed", WHO[2]); popViewport()
  pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 3)); txt("Unexplained spatial field of the target", 0.5, 0.5, 7); popViewport()
  popViewport(2)
  heading(5, "c", "Fit random forest models that use the source data in different ways")
  pushViewport(band(6)); w <- 0.19; xs <- 0.005 + w / 2 + (0:4) * (w + 0.01)
  box(xs[1], w, "Target-only model", "target sites only\n(the reference)", "black")
  box(xs[2], w, "Source-only model", "source model\napplied to the target\nunchanged", unname(ARM_COL[1]))
  box(xs[3], w, "Pooled model", "one model fitted\nto both regions", unname(ARM_COL[2]))
  box(xs[4], w, "Pooled variants", "weighted, stacked,\nor with added\npseudo-observations", "grey45")
  box(xs[5], w, "Combined model", "weighted average\nof pooled and\ntarget-only models", unname(ARM_COL[3]))
  grid.rect(0.5, 0.115, 0.99, 0.2, gp = gpar(col = NA, fill = "grey92"))
  txt("Each with three predictor sets:", 0.015, 0.115, 7, "bold", "left"); txt("covariates only   |   covariates and a region indicator   |   covariates, coordinates and spatial lags", 0.26, 0.115, 7, just = "left")
  popViewport()
  heading(7, "d", "Score every strategy against the truth")
  pushViewport(band(8))
  grid.roundrect(0.2525, 0.5, 0.485, 0.92, r = unit(1.5, "mm"), gp = gpar(col = "grey25", fill = "white", lwd = 1.6)); txt("Harm index", 0.2525, 0.80, 8, "bold")
  txt("error of a strategy divided by the error\nof the target-only model\n(above 1: borrowing made predictions worse)", 0.2525, 0.37, 7)
  grid.roundrect(0.7475, 0.5, 0.485, 0.92, r = unit(1.5, "mm"), gp = gpar(col = "grey25", fill = "white", lwd = 1.6)); txt("Uncertainty", 0.7475, 0.80, 8, "bold")
  txt("reported uncertainty compared with\nactual error, and coverage\nof prediction intervals", 0.7475, 0.37, 7)
  popViewport(2) }
W <- 6.5; H <- 7.87; f <- file.path(FIG_DIR, "framework_schematic.png")
if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png(f, width = W, height = H, units = "in", res = 900) else grDevices::png(f, width = W, height = H, units = "in", res = 900, type = "cairo")
schematic(); invisible(grDevices::dev.off()); save_pdf(schematic, file.path(FIG_DIR, "framework_schematic.pdf"), W, H); cat("written framework_schematic.png (900 dpi) and .pdf (vector text)\n")
