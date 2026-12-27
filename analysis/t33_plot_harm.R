# =============================================================================
# t33_plot_harm.R  Figure 2: harm index against target sample size
# =============================================================================
# One panel per response shift (columns) and feature set (rows); no covariate
# shift, no dependence shift. Points are means over all realisations with 95% t
# intervals. Every label is written out in full so that the figure reads without
# the paper's arm codes. Colours are the Okabe-Ito palette and mean the same
# approach in every figure (plot_labels.R). No title: the caption is in the text.
# Usage: Rscript t33_plot_harm.R [latent_scale]
# =============================================================================
suppressPackageStartupMessages(library(ggplot2)); source("plot_labels.R")
a <- commandArgs(trailingOnly = TRUE); ls <- if (length(a) >= 1) as.numeric(a[1]) else 0.376
out <- file.path("..", "results", "summary"); x <- utils::read.csv(file.path(out, "E1_amended_cells.csv"))
g <- x[x$latent_scale == ls & x$kappa == 1 & x$dx == 0 & x$arm %in% names(ARM_LAB), ]
g$arm <- factor(ARM_LAB[g$arm], levels = ARM_LAB)
g$shift <- factor(shift_lab(g$df), levels = shift_lab(sort(unique(g$df))))
g$fs <- factor(FS_LAB_WRAPPED[g$features], levels = FS_LAB_WRAPPED[names(FS_LAB_WRAPPED) %in% unique(g$features)])
p <- ggplot(g, aes(n_t, H, colour = arm, shape = arm)) + geom_hline(yintercept = 1, linewidth = 0.3, colour = "grey40") +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.4, position = position_dodge(width = 0.08)) +
  geom_line(linewidth = 0.5, position = position_dodge(width = 0.08)) + geom_point(size = 1.6, position = position_dodge(width = 0.08)) +
  facet_grid(fs ~ shift) + scale_x_log10(breaks = c(10, 25, 50, 100, 250)) + scale_y_log10(breaks = c(0.75, 1, 1.5, 2, 3, 5)) +
  scale_colour_manual(values = ARM_COL) + scale_shape_manual(values = ARM_SHAPE) + labs(x = X_LAB, y = Y_HARM, colour = "How the source data are used", shape = "How the source data are used") +
  theme_transfer() + guides(colour = guide_legend(ncol = 1, title.position = "top"), shape = guide_legend(ncol = 1, title.position = "top"))
f <- file.path(FIG_DIR, sprintf("harm_map_ls%s.png", ls)); ggsave(f, p, width = 9, height = 1.3 + 2.3 * length(unique(g$fs)), dpi = 600); save_pdf(p, sub("\\.png$", ".pdf", f), 9, 1.3 + 2.3 * length(unique(g$fs))); cat("written", f, "\n")
