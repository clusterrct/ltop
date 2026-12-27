ridge_trial <- function() {
  set.seed(612)
  i <- rep(1:16, each = 12L)
  W <- c(1, 0, 1, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0, 0, 0, 0)
  X <- rnorm(length(i)) + sin(i)
  data.frame(i, s = 1L + (i > 8), W = W[i], X,
             Y = W[i] + X * cos(i) + rnorm(length(i)))
}

test_that("adaptive slopes and pair adjustments match lm t statistics", {
  df <- ridge_trial()
  W <- df$W[!duplicated(df$i)]
  shrink <- function(model, term) {
    co <- coef(summary(model))
    t2 <- co[term, "t value"]^2
    co[term, "Estimate"] * t2 / (1 + t2)
  }
  for (strat in c(FALSE, TRUE)) {
    prep <- ltop_prepare(df, "Y", "i", "X", stratified = strat)
    # Reconstruct the first pair independently, holding out clusters 1 and 2.
    s <- df$s[!duplicated(df$i)]
    p <- if (strat) ave(W, s, FUN = mean) else rep(mean(W), length(W))
    k <- 3:16
    P <- prep$pair_predictions
    z1 <- rowMeans(P[, k[W[k] == 1]], na.rm = TRUE)
    z0 <- rowMeans(P[, k[W[k] == 0]], na.rm = TRUE)
    dat <- data.frame(y = prep$bar_Y, tr = W, s = factor(s), z1, z0,
                      z = (1 - p) * z1 + p * z0,
                      w = ifelse(W == 1, p, 1 - p)^(-2))[k, ]
    raw <- unname(prep$bar_Y[1] - prep$bar_Y[2])
    d1 <- unname(z1[1] - z1[2])
    d0 <- unname(z0[1] - z0[2])

    pooled <- ltop_estimate(prep, W = W, regularisation = "adaptive_ridge")
    # In the unstratified case inverse squared shares give proportional weights.
    pool_model <- if (strat) lm(y ~ s + tr + z, dat, weights = w) else
      lm(y ~ tr + z, dat, weights = w)
    b <- shrink(pool_model, "z")
    expect_equal(pooled$beta$beta_pooled[1], b)
    expect_equal(pooled$tau_pairs[1], raw - b * ((1 - p[1]) * d1 + p[1] * d0))

    arms <- ltop_estimate(prep, W = W, calibration = "armwise_single",
                          regularisation = "adaptive_ridge")
    m1 <- if (strat) lm(y ~ s + z1, dat, subset = tr == 1, weights = w) else
      lm(y ~ z1, dat, subset = tr == 1)
    m0 <- if (strat) lm(y ~ s + z0, dat, subset = tr == 0, weights = w) else
      lm(y ~ z0, dat, subset = tr == 0)
    b1 <- shrink(m1, "z1")
    b0 <- shrink(m0, "z0")
    expect_equal(arms$beta$beta_1_1[1], b1)
    expect_equal(arms$beta$beta_0_0[1], b0)
    expect_equal(arms$tau_pairs[1], raw - (1 - p[1]) * b1 * d1 - p[1] * b0 * d0)
  }
})

test_that("reassignment retains the ridge rule and refits each calibration", {
  df <- ridge_trial()
  fit <- ltop(df, "Y", "W", "i", "X", calibration = "armwise_single",
              stratified = TRUE, regularisation = "adaptive_ridge")
  W <- df$W[!duplicated(df$i)]
  W[1:2] <- rev(W[1:2])
  df$W <- W[df$i]
  fresh <- ltop(df, "Y", "W", "i", "X", calibration = "armwise_single",
                stratified = TRUE, regularisation = "adaptive_ridge")
  cached <- ltop_estimate(fit$prepared, W = rev(setNames(W, fit$prepared$ids)))
  expect_identical(cached$regularisation, "adaptive_ridge")
  expect_equal(cached$beta, fresh$beta)
  expect_equal(cached$tau_hat, fresh$tau_hat)
  expect_false(isTRUE(all.equal(cached$beta, fit$beta)))

  plain <- ltop(df, "Y", "W", "i", "X", calibration = "armwise_single", stratified = TRUE)
  off <- ltop_estimate(fit$prepared, W = W, regularisation = "none")
  expect_equal(off$tau_hat, plain$tau_hat)
  expect_false(isTRUE(all.equal(off$tau_hat, cached$tau_hat)))
  for (method in c("full", "uncalibrated")) {
    expect_error(ltop_estimate(fit$prepared, W = W, calibration = method),
                 "requires 'pooled' or 'armwise_single'")
  }
})

test_that("adaptive ridge defaults to slope one with no residual degrees of freedom", {
  df <- subset(ridge_trial(), i <= 6)
  W <- rep(0:1, 3)
  prep <- ltop_prepare(df, "Y", "i", "X")
  plain <- ltop_estimate(prep, W = W, calibration = "armwise_single")
  ref <- ltop_estimate(prep, W = W, calibration = "uncalibrated")
  expect_equal(plain$n_fallback, 0)
  expect_warning(fit <- ltop_estimate(prep, W = W, calibration = "armwise_single",
                                      regularisation = "adaptive_ridge"), "uncalibrated")
  expect_equal(fit$n_fallback, 18)
  expect_identical(fit$tau_pairs, ref$tau_pairs)
})

test_that("adaptive ridge distinguishes an unavailable fit from a fitted zero", {
  X <- cbind(1, -2:2)
  expect_null(.calibration_coef(X[1:2, ], c(1, 3), ridge = TRUE))
  expect_equal(.calibration_coef(X, rep(0, 5), ridge = TRUE)[2], 0)
  expect_equal(.calibration_coef(X, 2 * X[, 2], ridge = TRUE)[2], 2)
})
