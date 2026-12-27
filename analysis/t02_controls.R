# =============================================================================
# t02_controls.R  positive and negative controls of the transfer study (E0)
# =============================================================================
# Positive: no shift and a covariate-only truth (latent_scale = 0) in both
#           regions, so everything transfers; pooling must beat target-only at
#           every target sample size.
# Negative: a response shift of three niche widths; the source forest applied
#           unchanged must be worse than a prevalence-only prediction.
# Usage: Rscript t02_controls.R
# =============================================================================
source("t01_design.R")
ok <- function(cond, msg) { cat(sprintf("[%s] %s\n", if (isTRUE(cond)) "PASS" else "FAIL", msg)); invisible(isTRUE(cond)) }
run <- function(real, smp, n_t, df, ls) {
  ws <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(real, "S"), latent_scale = ls)
  wt <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(real, "T"), df = df, latent_scale = ls)
  ds <- build_transfer_dataset(ws, wt, real, smp, n_t)
  a <- transfer_arms(ds, wt, forest_seed(real, smp, 999L), arms = c("A0", "A1", "A2"))
  cl <- (sum(ds$T$y) + 0.5) / (n_t + 1)
  c(A0 = transfer_score(a$pred[, "A0"], ds$E, "binary")$mse_truth, A1 = transfer_score(a$pred[, "A1"], ds$E, "binary")$mse_truth,
    A2 = transfer_score(a$pred[, "A2"], ds$E, "binary")$mse_truth, CL = transfer_score(rep(cl, N_EVAL), ds$E, "binary")$mse_truth)
}
cat("== Positive control: covariate-only truth, no shift ==\n")
pos <- NULL
for (n in c(10, 25, 50, 100, 250)) for (r in 100:103) for (s in 1:3) pos <- rbind(pos, c(n = n, run(r, s, n, 0, 0)))
pos <- as.data.frame(pos); H <- tapply(log(pos$A2 / pos$A0), pos$n, mean)
print(round(rbind(H_pooled = exp(H), H_source = exp(tapply(log(pos$A1 / pos$A0), pos$n, mean))), 3))
p1 <- ok(all(H < 0), "pooling beats target-only at every target sample size")
cat("\n== Negative control: response shift of three niche widths ==\n")
neg <- NULL
for (ls in c(0, 0.376, 1)) for (r in 100:103) for (s in 1:3) neg <- rbind(neg, c(ls = ls, run(r, s, 50, 3, ls)))
neg <- as.data.frame(neg); R <- tapply(log(neg$A1 / neg$CL), neg$ls, mean)
print(round(rbind(source_vs_prevalence_only = exp(R)), 3))
p2 <- ok(all(R > 0), "source-only is worse than prevalence-only at every latent scale")
if (!(p1 && p2)) quit(status = 1)
