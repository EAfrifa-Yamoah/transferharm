# =============================================================================
# t34_plot_manuscript.R  Figures 3 and 4 of the draft manuscript
# =============================================================================
# Figure 3: harm index inside the uncertainty experiments at a response shift of
#   3 niche widths, with prevalence free to fall and with it held fixed.
# Figure 4: spread-skill ratio of four uncertainty estimates for the pooled
#   forest, with and without the prevalence-fixed response shift.
# Labels are written out in full (plot_labels.R); approach colours match Figure 2
# and the uncertainty estimates use other Okabe-Ito colours. No titles.
# Usage: Rscript t34_plot_manuscript.R   (after t50_manuscript_tables.R)
# =============================================================================
suppressPackageStartupMessages(library(ggplot2)); source("plot_labels.R"); S <- file.path("..", "results", "summary")
U <- utils::read.csv(file.path(S, "uq_experiments_logH_by_realisation.csv")); U <- U[U$df == 3, ]
a <- do.call(rbind, lapply(split(U, list(U$experiment, U$features, U$n_t, U$arm), drop = TRUE), function(g) { m <- mean(g$logH); h <- stats::qt(0.975, nrow(g) - 1) * stats::sd(g$logH) / sqrt(nrow(g))
  data.frame(g[1, c("experiment", "features", "n_t", "arm")], H = exp(m), lo = exp(m - h), hi = exp(m + h)) }))
a$arm <- factor(ARM_LAB[a$arm], levels = ARM_LAB[c("A2", "A7")])
RESP <- c("Response: occurrence (presence or absence)", "Response: count"); a$response <- factor(ifelse(a$experiment %in% c("E3", "E3p"), RESP[1], RESP[2]), levels = RESP)
VER <- c("Response shift of 3 niche widths;\ntarget prevalence falls", "Response shift of 3 niche widths;\ntarget prevalence (or mean count)\nheld fixed")
a$version <- factor(ifelse(a$experiment %in% c("E3", "C3"), VER[1], VER[2]), levels = VER); FSL <- c(all = "Covariates, coordinates and spatial lags", covariates = "Covariates only"); a$fs <- factor(FSL[a$features], levels = FSL)
p3 <- ggplot(a, aes(n_t, H, colour = arm, shape = arm, linetype = fs, group = interaction(arm, fs))) + geom_hline(yintercept = 1, linewidth = 0.3, colour = "grey40") +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.4, linetype = "solid", position = position_dodge(width = 0.12)) + geom_line(linewidth = 0.5, position = position_dodge(width = 0.12)) +
  geom_point(size = 1.8, position = position_dodge(width = 0.12)) + facet_grid(version ~ response) + scale_x_log10(breaks = c(10, 50, 250)) + scale_y_log10(breaks = c(0.9, 1, 1.25, 1.5, 2, 2.5)) +
  scale_colour_manual(values = ARM_COL[levels(a$arm)]) + scale_shape_manual(values = ARM_SHAPE[levels(a$arm)]) +
  labs(x = X_LAB, y = Y_HARM, colour = "How the source data are used", shape = "How the source data are used", linetype = "Predictors the model can use") +
  theme_transfer() + guides(colour = guide_legend(ncol = 1, title.position = "top", order = 1), shape = guide_legend(ncol = 1, title.position = "top", order = 1), linetype = guide_legend(ncol = 1, title.position = "top", order = 2))
ggsave(file.path(FIG_DIR, "harm_prevalence_preserving.png"), p3, width = 6.8, height = 6.6, dpi = 600); save_pdf(p3, file.path(FIG_DIR, "harm_prevalence_preserving.pdf"), 6.8, 6.6)

h <- utils::read.csv(file.path(S, "E3p_H4_H5_response_shift.csv")); h <- h[h$arm == "A2" & h$tool %in% names(TOOL_LAB), ]
SH <- c("No response shift", "Response shift of 3 niche widths, target prevalence held fixed")
b <- rbind(data.frame(h[, c("features", "tool", "n_t")], ssr = h$ssr_off, shift = SH[1]), data.frame(h[, c("features", "tool", "n_t")], ssr = h$ssr_on, shift = SH[2]))
b$tool <- factor(TOOL_LAB[b$tool], levels = TOOL_LAB); b$fs <- factor(FS_LAB[b$features], levels = FS_LAB[c("all", "covariates")]); b$shift <- factor(b$shift, levels = SH)
p4 <- ggplot(b, aes(n_t, ssr, colour = tool, shape = tool, linetype = shift, group = interaction(tool, shift))) + geom_hline(yintercept = 1, linewidth = 0.3, colour = "grey40") +
  geom_line(linewidth = 0.5) + geom_point(size = 1.8) + facet_wrap(~ fs) + scale_x_log10(breaks = c(10, 50, 250)) + scale_y_log10(breaks = c(0.15, 0.25, 0.5, 1, 2)) +
  scale_colour_manual(values = TOOL_COL) + scale_shape_manual(values = TOOL_SHAPE) +
  labs(x = X_LAB, y = "Reported uncertainty relative to actual error\n(spread-skill ratio; 1: honest, below 1: overconfident)",
       colour = "Uncertainty estimate for the pooled model", shape = "Uncertainty estimate for the pooled model", linetype = "Difference between source and target") +
  theme_transfer() + guides(colour = guide_legend(ncol = 2, title.position = "top", order = 1), shape = guide_legend(ncol = 2, title.position = "top", order = 1), linetype = guide_legend(ncol = 1, title.position = "top", order = 2))
ggsave(file.path(FIG_DIR, "spread_skill.png"), p4, width = 6.8, height = 5.2, dpi = 600); save_pdf(p4, file.path(FIG_DIR, "spread_skill.pdf"), 6.8, 5.2); cat("written harm_prevalence_preserving and spread_skill\n")
