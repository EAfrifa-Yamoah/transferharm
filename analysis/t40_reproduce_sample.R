# =============================================================================
# t40_reproduce_sample.R  rerun a random sample of stored harm-map rows from seeds
# =============================================================================
# For each experiment, draws batches and cells at random (fixed selection seed),
# reruns them from their seeds and compares every numeric column with the stored
# CSV. Run this on your own machine to check that the cloud results reproduce.
# Usage: Rscript t40_reproduce_sample.R [n_batches_per_experiment] [cells_per_batch] [experiments]
# =============================================================================
a <- commandArgs(trailingOnly = TRUE)
commandArgs <- function(...) character(0)   # so that sourcing the batch runner defines its function without running a batch
source("t10_run_batch.R"); rm(commandArgs)
nb <- if (length(a) >= 1) as.integer(a[1]) else 6L; nc <- if (length(a) >= 2) as.integer(a[2]) else 3L
exps <- if (length(a) >= 3) strsplit(a[3], ",")[[1]] else c("E1", "E1b", "E1c")
set.seed(20261215); root <- file.path("..", "results"); out <- list()
for (e in exps) { files <- list.files(file.path(root, e), pattern = "^batch_.*\\.csv$", recursive = TRUE, full.names = TRUE)
  for (f in sample(files, min(nb, length(files)))) { old <- utils::read.csv(f); ids <- design_grid(e)$cell_id
    cells <- sort(sample(seq_along(ids), nc)); new <- run_harm_batch(e, old$real[1], old$sample[1], old$latent_scale[1], cells = cells)
    num <- intersect(names(new)[vapply(new, is.numeric, logical(1))], names(old)); num <- setdiff(num, "secs")
    m <- merge(new[, c("cell_id", "arm", num)], old[, c("cell_id", "arm", num)], by = c("cell_id", "arm"), suffixes = c(".new", ".old"))
    dmax <- max(vapply(num, function(v) max(abs(m[[paste0(v, ".new")]] - m[[paste0(v, ".old")]]), na.rm = TRUE), numeric(1)))
    out[[length(out) + 1]] <- data.frame(experiment = e, file = basename(f), latent_scale = old$latent_scale[1], cells = paste(cells, collapse = " "),
                                         rows = nrow(m), columns = length(num), max_abs_diff = dmax) } }
res <- do.call(rbind, out); utils::write.csv(res, file.path(root, "summary", sprintf("reproduction_sample_%s.csv", paste(exps, collapse = "_"))), row.names = FALSE)
print(res, row.names = FALSE)
cat(sprintf("\n%d datasets rerun; largest absolute difference in any numeric column: %.3g -> %s\n", sum(res$rows) / 9, max(res$max_abs_diff),
            if (max(res$max_abs_diff) < 1e-8) "REPRODUCED" else "MISMATCH"))
