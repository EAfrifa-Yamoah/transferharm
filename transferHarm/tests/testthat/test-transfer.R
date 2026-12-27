# Transfer study: properties of the two-region engine, the arms and the uncertainty tools.

test_that("dials off reproduce make_world exactly", {
  for (st in c(TRUE, FALSE)) {
    a <- make_world(st, 80, 2L, seed = 4242L); b <- make_world_shift(st, 80, 2L, seed = 4242L)
    expect_true(all(vapply(names(a), function(k) identical(a[[k]], b[[k]]), logical(1))))
  }
})

test_that("each dial moves only its own quantity", {
  w0 <- make_world_shift(TRUE, 80, 1L, seed = 777L)
  wx <- make_world_shift(TRUE, 80, 1L, seed = 777L, dx = 1.5)
  expect_lt(max(abs(wx$depth - w0$depth - 1.5)), 1e-12)
  expect_identical(wx$spatial_re, w0$spatial_re); expect_identical(wx$subst, w0$subst)
  wf <- make_world_shift(TRUE, 80, 1L, seed = 777L, df = 1)
  expect_identical(wf$depth, w0$depth); expect_identical(wf$spatial_re, w0$spatial_re)
  expect_gt(realised_shift(w0, wf)$response_gap, 0.02)
  expect_lt(abs(realised_shift(w0, w0)$response_gap), 1e-12)
  wk <- make_world_shift(TRUE, 80, 1L, seed = 777L, kappa = 2)
  expect_identical(wk$depth, w0$depth); expect_false(identical(wk$spatial_re, w0$spatial_re))
  expect_lt(abs(sd(as.vector(wk$spatial_re)) - 2.55), 1e-6)
  expect_lt(max(abs(make_world_shift(TRUE, 80, 1L, seed = 777L, d0 = 1)$eta[[1]] - w0$eta[[1]] - 1)), 1e-12)
})

ws <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(0, "S"), latent_scale = 0.376)
wt <- make_world_shift(TRUE, 80, 1L, seed = transfer_world_seed(0, "T"), df = 1, latent_scale = 0.376)

test_that("datasets and arms are deterministic, paired and free of leakage", {
  d1 <- build_transfer_dataset(ws, wt, 0, 1, 50); d2 <- build_transfer_dataset(ws, wt, 0, 1, 50)
  expect_identical(d1, d2)
  expect_identical(d1$E$idx, build_transfer_dataset(ws, wt, 0, 2, 50)$E$idx)
  expect_gt(min(d1$T$xy[, 1]), max(d1$S$xy[, 1]) + 500)
  a1 <- transfer_arms(d1, wt, 11L); expect_identical(a1$pred, transfer_arms(d2, wt, 11L)$pred)
  expect_true(all(is.finite(a1$pred)) && all(a1$pred >= 0 & a1$pred <= 1))
  yp <- d1; yp$E$y <- 1 - yp$E$y; yp$E$truth <- runif(length(yp$E$truth))
  expect_identical(transfer_arms(yp, wt, 11L)$pred, a1$pred)          # held out data never used
  yq <- d1; yq$T$y[1] <- 1 - yq$T$y[1]
  expect_false(identical(transfer_arms(yq, wt, 11L)$pred[, "A0"], a1$pred[, "A0"]))
  expect_equal(a1$pred[, "A7"], a1$diag$gate_w * a1$pred[, "A2"] + (1 - a1$diag$gate_w) * a1$pred[, "A0"])
})

test_that("target-only falls back to prevalence when a class is nearly absent", {
  d <- build_transfer_dataset(ws, wt, 0, 1, 10); d$T$y[] <- 0; d$T$y[1] <- 1
  a <- transfer_arms(d, wt, 3L, arms = c("A0", "A5"))
  expect_true(a$diag$fallback_A0); expect_equal(unique(a$pred[, "A0"]), (1 + 0.5) / 11)
})

test_that("count path, expected log1p and conformal quantiles behave", {
  expect_equal(elog1p_pois(3), sum(log1p(0:200) * dpois(0:200, 3)), tolerance = 1e-10)
  expect_identical(elog1p_pois(0), 0)
  dc <- build_transfer_dataset(ws, wt, 0, 1, 50, response = "abundance")
  ac <- transfer_arms(dc, wt, 5L, arms = c("A0", "A2", "A7"), keep.inbag = TRUE, quantreg = TRUE, trees = 100L)
  expect_true(all(is.finite(ac$pred)))
  uq <- transfer_uq_count(dc, ac)
  expect_true(all(uq$A2$hi[, "U1", "90"] >= uq$A2$lo[, "U1", "90"]))
  expect_true(all(uq$A2$hi[, "U4", "95"] - uq$A2$lo[, "U4", "95"] >= uq$A2$hi[, "U4", "80"] - uq$A2$lo[, "U4", "80"]))
  expect_identical(transferHarm:::tf_cq(1:9, 0.05), Inf)                 # nine scores cannot give a 95% bound
  expect_identical(transferHarm:::tf_cq(1:19, 0.05), 19L)
})

test_that("binary tools return probabilities and the decomposition is exact on a constant predictor", {
  d1 <- build_transfer_dataset(ws, wt, 0, 1, 50)
  a <- transfer_arms(d1, wt, 5L, arms = c("A0", "A2", "A7"), keep.inbag = TRUE, trees = 100L)
  uq <- transfer_uq_binary(d1, a)
  expect_true(all(uq$A2$prob >= 0 & uq$A2$prob <= 1, na.rm = TRUE))
  expect_true(all(is.na(uq$A0$prob[, "U4"])))                         # source recalibration needs source rows
  tr <- runif(50); P <- matrix(0.3, 50, 20)
  dc <- transfer_decompose(P, tr, tr * (1 - tr), list(all = rep(TRUE, 50)))
  expect_equal(dc$V, 0); expect_equal(dc$B2, mean((0.3 - tr)^2)); expect_equal(dc$mse, dc$B2)
})

test_that("the variogram recovers a longer range from a smoother field", {
  set.seed(9); xy <- cell_xy(seq(1, GRID^2, by = 3))
  f1 <- as.vector(matern_grf(GRID, 30 / CELL_KM))[seq(1, GRID^2, by = 3)]
  f2 <- as.vector(matern_grf(GRID, 120 / CELL_KM))[seq(1, GRID^2, by = 3)]
  expect_lt(tf_variogram(xy, f1)$a, tf_variogram(xy, f2)$a)
  expect_false(tf_variogram(xy[1:10, ], f1[1:10])$ok)
})

test_that("the feature-set argument selects columns and leaves the default unchanged", {
  d1 <- build_transfer_dataset(ws, wt, 0, 1, 50)
  a_def <- transfer_arms(d1, wt, 11L, arms = c("A0", "A1", "A2", "A7"))
  a_all <- transfer_arms(d1, wt, 11L, arms = c("A0", "A1", "A2", "A7"), features = "all")
  a_cov <- transfer_arms(d1, wt, 11L, arms = c("A0", "A1", "A2", "A7"), features = "covariates")
  expect_identical(a_def$pred, a_all$pred)
  expect_identical(colnames(a_cov$fits$XP), c("depth", "subst", "wave", "sst"))
  expect_equal(ncol(a_all$fits$XP), 9)
  expect_false(identical(a_cov$pred[, "A2"], a_all$pred[, "A2"]))
  expect_error(transfer_arms(d1, wt, 11L, src = transfer_source(d1, 1L), features = "covariates"), "different feature set")
  expect_error(transfer_arms(d1, wt, 11L, features = "coords"), "features must be")
  # with covariates only, moving every site by the same distance cannot change a forest
  d2 <- d1; d2$T$xy[, 2] <- d2$T$xy[, 2] + 5; d2$E$xy[, 2] <- d2$E$xy[, 2] + 5
  expect_identical(transfer_arms(d2, wt, 11L, arms = c("A0", "A1", "A2"), features = "covariates")$pred,
                   transfer_arms(d1, wt, 11L, arms = c("A0", "A1", "A2"), features = "covariates")$pred)
})

test_that("re-centring holds the grid mean fixed, is off by default and draws no random numbers", {
  w0 <- make_world_shift(TRUE, 80, 1L, seed = 777L, latent_scale = 0.376)
  w3 <- make_world_shift(TRUE, 80, 1L, seed = 777L, df = 3, latent_scale = 0.376)
  wp <- make_world_shift(TRUE, 80, 1L, seed = 777L, df = 3, latent_scale = 0.376, recentre = "prevalence")
  wa <- make_world_shift(TRUE, 80, 1L, seed = 777L, df = 3, latent_scale = 0.376, recentre = "abundance")
  expect_identical(make_world_shift(TRUE, 80, 1L, seed = 777L, df = 3, latent_scale = 0.376, recentre = "none")$eta, w3$eta)
  expect_gt(abs(mean(w3$p[[1]]) - mean(w0$p[[1]])), 0.05)             # the uncentred shift does move prevalence
  expect_lt(abs(mean(wp$p[[1]]) - mean(w0$p[[1]])), 1e-8)
  expect_lt(abs(mean(wa$mu[[1]]) / mean(w0$mu[[1]]) - 1), 1e-10)
  expect_lt(max(abs((wp$eta[[1]] - w3$eta[[1]]) - wp$dials$d_recentre)), 1e-12)   # an intercept and nothing else
  expect_identical(wp$depth, w3$depth); expect_identical(wp$spatial_re, w3$spatial_re)
  expect_identical(make_world_shift(TRUE, 80, 1L, seed = 777L, latent_scale = 0.376, recentre = "prevalence")$eta, w0$eta)
  expect_gt(realised_shift(w0, wp)$response_gap, 0.05)                # the conditional response still differs
})

test_that("the region feature set is the covariates plus a 0/1 indicator", {
  d1 <- build_transfer_dataset(ws, wt, 0, 1, 50)
  a <- transfer_arms(d1, wt, 11L, arms = c("A0", "A1", "A2", "A7"), features = "region")
  expect_identical(colnames(a$fits$XP), c("depth", "subst", "wave", "sst", "region"))
  expect_identical(as.numeric(a$fits$XP[, "region"]), c(rep(0, a$fits$nS), rep(1, a$fits$nT)))
  expect_true(all(a$fits$XEP[, "region"] == 1))
  cov <- transfer_arms(d1, wt, 11L, arms = c("A0", "A1", "A2", "A7"), features = "covariates")
  expect_false(identical(a$pred[, "A2"], cov$pred[, "A2"]))
})
