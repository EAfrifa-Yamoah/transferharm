# =============================================================================
# plot_labels.R  labels, colours and shapes shared by every figure
# =============================================================================
# Figures must read without the paper's codes (A1, A2, A7, U1 ...), so each
# approach is named in plain words here and nowhere else. A colour or shape has
# one meaning across all figures.
# =============================================================================
ARM_LAB <- c(A1 = "Source model applied to the target unchanged",
             A2 = "One model fitted to source and target sites pooled",
             A7 = "Pooled and target-only models combined, weighted by their error on target sites")
ARM_COL <- stats::setNames(c("#D55E00", "#0072B2", "#009E73"), ARM_LAB)
ARM_SHAPE <- stats::setNames(c(16, 17, 15), ARM_LAB)
FS_LAB <- c(all = "Predictors: covariates, coordinates and spatial lags", region = "Predictors: covariates and a region indicator", covariates = "Predictors: covariates only")
FS_LAB_WRAPPED <- c(all = "Predictors: covariates,\ncoordinates and spatial lags", region = "Predictors: covariates and\na region indicator", covariates = "Predictors:\ncovariates only")
shift_lab <- function(df) ifelse(df == 0, "No response shift", sprintf("Response shift of\n%s niche width%s", df, ifelse(df == 1, "", "s")))
TOOL_LAB <- c(U1 = "Spread of predictions across trees", U2 = "Binomial error from proximity-weighted neighbours",
              U3 = "Infinitesimal jackknife standard error", U6 = "Recalibration on surveyed target sites")
TOOL_COL <- stats::setNames(c("#CC79A7", "#56B4E9", "#000000", "#E69F00"), TOOL_LAB)
TOOL_SHAPE <- stats::setNames(c(16, 17, 15, 3), TOOL_LAB)
X_LAB <- "Number of surveyed target sites"
Y_HARM <- "Risk relative to a model fitted to target sites only\n(above 1: borrowing source data did worse)"
theme_transfer <- function() ggplot2::theme_bw(base_size = 9) + ggplot2::theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left",
  legend.margin = ggplot2::margin(1, 0, 1, 0), legend.title = ggplot2::element_text(face = "bold"), panel.grid.minor = ggplot2::element_blank(),
  strip.background = ggplot2::element_rect(fill = "grey95"))

# ---- Continuous ramps for maps (t35_plot_maps.R). Both are perceptually uniform,
# colour blind safe and monotone in lightness, so they survive greyscale printing.
# One ramp per quantity: blue-green for occurrence probability, red-purple for
# absolute error and interval half-width. Pale is low, dark is high in both.
MAP_PROB <- viridisLite::mako(256, direction = -1)
MAP_ERR  <- viridisLite::rocket(256, direction = -1)
MISS_COL <- c(Yes = "#E6E6E6", No = "#2B2B2B")

# ---- Map cells as an image that stays crisp in a vector PDF.
# A 50 by 50 grid embedded as a 50 by 50 pixel image is smoothed by most PDF viewers, and cells drawn as
# stroked rectangles bleed into their neighbours. Each cell is therefore split into k by k sub-cells of the
# same value before plotting with geom_raster, so every cell is an exact square whatever the viewer does.
upsample_cells <- function(d, k = 8L, cell = 8) {
  off <- (seq_len(k) - (k + 1) / 2) * cell / k; g <- expand.grid(ix = seq_len(k), iy = seq_len(k))
  out <- d[rep(seq_len(nrow(d)), each = nrow(g)), , drop = FALSE]
  out$x <- out$x + rep(off[g$ix], nrow(d)); out$y <- out$y + rep(off[g$iy], nrow(d)); rownames(out) <- NULL; out }

# ---- Vector PDF with embedded fonts.
# The base pdf device spaces text accurately but does not embed its fonts. When the poppler tool pdftocairo
# is installed, the file is passed through it to embed them. Without it, cairo_pdf is used: it embeds fonts
# itself, at the cost of slightly uneven letter spacing at small sizes.
save_pdf <- function(g, file, w, h) {
  tool <- Sys.which("pdftocairo"); tmp <- tempfile(fileext = ".pdf")
  if (nzchar(tool)) grDevices::pdf(tmp, width = w, height = h, useDingbats = FALSE) else grDevices::cairo_pdf(file, width = w, height = h)
  if (inherits(g, "ggplot")) print(g) else if (is.function(g)) g() else { grid::grid.newpage(); grid::grid.draw(g) }
  grDevices::dev.off()
  if (nzchar(tool)) {
    # The pdf device prints "-" as a minus sign (it writes "45/minus" into the font encoding). Labels here use
    # "-" as a hyphen (target-only, half-width), so the entry is switched to the hyphen glyph. Negative numbers on an
    # axis must then be drawn as expressions to keep a true minus sign (see t37_plot_schematic.R). The replacement has the same number of bytes, which keeps the file's internal offsets valid.
    r <- readBin(tmp, "raw", file.size(tmp)); pos <- grepRaw(charToRaw(" 45/minus"), r, fixed = TRUE, all = TRUE)
    if (!length(pos)) warning("hyphen entry not found in ", file, ": hyphens will print as minus signs")
    for (p in pos) r[p:(p + 8)] <- charToRaw("45/hyphen"); writeBin(r, tmp)
    stopifnot(system2(tool, c("-pdf", shQuote(tmp), shQuote(file))) == 0)
  }
  invisible(file) }

# ---- Where figures are written. File names describe the content; figures/README.md maps them to the manuscript.
FIG_DIR <- file.path("..", "figures"); dir.create(FIG_DIR, showWarnings = FALSE)
