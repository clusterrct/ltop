trial <- function() {
  set.seed(701)
  i <- rep(seq_len(12), times = 10:21)
  X <- rnorm(length(i)) + i / 10
  W <- c(1, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1, 0)
  df <- data.frame(i = i, s = (i - 1L) %/% 4L, X = X, W = W[i],
                   Y = W[i] + X * sin(i) + rnorm(length(i)))
  df[sample.int(nrow(df)), ]
}

test_that("one prediction per model gives the original cross-predictions and centres", {
  df <- trial()
  predict_model <- predict_first_stage
  calls <- 0L
  local_mocked_bindings(predict_first_stage = function(f, newdata, type) {
    calls <<- calls + 1L
    predict_model(f, newdata, type)
  })

  prep <- ltop_prepare(df, "Y", "i", "X", stratified = TRUE)
  expect_identical(calls, 12L)
  expect_identical(prep$ids, as.character(1:12))
  expect_true(all(is.na(diag(prep$pred_matrix))))
  expect_equal(unname(prep$bar_Y), as.numeric(tapply(df$Y, df$i, mean)))
  for (m in prep$ids) {
    p <- predict_model(prep$fits[[m]], df["X"], "lm")
    expected <- as.numeric(tapply(p, df$i, mean))
    expected[as.integer(m)] <- NA_real_
    expect_equal(unname(prep$pred_matrix[, m]), expected)
    expect_equal(prep$c_k[[m]], mean(p))
    expect_equal(unname(prep$pair_predictions[, m]), expected - mean(p))
  }

  W <- df$W[match(prep$ids, df$i)]
  ltop_estimate(prep, W = W)
  ltop_estimate(prep, W = 1 - W, calibration = "armwise_single")
  expect_identical(calls, 12L)
})

test_that("all calibration modes match the original leave-three-out estimator", {
  df <- trial()
  W <- df$W[match(1:12, df$i)]
  fits <- fit_first_stage(df, "Y", "i", "X")
  pm <- cross_prediction_matrix(df, fits, include_own = TRUE)
  expect_true(all(is.finite(diag(pm))))

  # Reference estimates from the explicit leave-three-out loop at 737210b.
  methods <- c("pooled", "armwise_single", "full", "uncalibrated")
  cases <- list(
    list(stratified = TRUE, centre = TRUE,
         tau = c(0.686933829283383, 0.689251479281452, 0.235195428854108, 0.601640602615879)),
    list(stratified = FALSE, centre = TRUE,
         tau = c(0.668197620263733, 0.672693294272704, 0.630960538616551, 0.595595810473618)),
    list(stratified = FALSE, centre = FALSE,
         tau = c(0.606469970680846, 0.663717788339397, 0.595595810473618, 0.595595810473618))
  )
  for (case in cases) {
    prep <- ltop_prepare(df, "Y", fits = fits, pred_matrix = pm,
                         stratified = case$stratified, centre = case$centre)
    expect_identical(prep$pred_matrix, pm)
    expect_true(all(is.na(diag(prep$pair_predictions))))
    for (j in seq_along(methods)) {
      fit <- ltop_estimate(prep, W = W, calibration = methods[j])
      legacy <- ltop_estimate(df, pm, fits, W, "Y", calibration = methods[j],
                              stratified = case$stratified, centre = case$centre)
      expect_equal(fit$tau_hat, case$tau[j], tolerance = 1e-10)
      expect_equal(fit, legacy)
    }
  }
})

test_that("reassignment aligns named IDs and recomputes weights and calibration", {
  df <- trial()
  fit <- ltop(df, "Y", "W", "i", "X", stratified = TRUE)
  expect_identical(fit$pred_matrix, fit$prepared$pred_matrix)
  W <- c(1, 0, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0)
  names(W) <- fit$prepared$ids
  df$W <- W[df$i]
  fresh <- ltop(df, "Y", "W", "i", "X", stratified = TRUE)
  reused <- ltop_estimate(prepared = fit$prepared, W = rev(W))
  expect_equal(reused, ltop_estimate(fit$prepared, W = unname(W)))
  expect_equal(reused$tau_pairs, fresh$tau_pairs)
  expect_equal(reused$beta, fresh$beta)
  expect_equal(reused$pair_weight, fresh$pair_weight)
  expect_equal(reused$tau_hat, fresh$tau_hat)
  expect_false(identical(reused$pair_weight, fit$pair_weight))
  expect_equal(sum(reused$pair_weight), 1)
})

test_that("the one-call interface accepts cached inputs and factor treatment", {
  df <- trial()
  fit <- ltop(df, "Y", "W", "i", "X", centre = FALSE)
  df$W <- factor(df$W, levels = c(1, 0))
  reused <- ltop(df, "Y", "W", "i", "X", centre = FALSE,
                 fits = fit$fits, pred_matrix = fit$pred_matrix)
  expect_equal(reused$tau_hat, fit$tau_hat)
  expect_null(reused$prepared$c_k)
  expect_identical(reused$prepared$pair_predictions, fit$pred_matrix)
  expect_error(ltop(df, "Y", "W", "i", "X", centre = FALSE, stratified = TRUE),
               "requires")
})

test_that("failed calibrations give the uncalibrated pair adjustments", {
  df <- trial()
  W <- rep(0:1, 6)
  for (strat in c(FALSE, TRUE)) {
    prep <- ltop_prepare(df, "Y", "i", "X", stratified = strat)
    # Collinear with treatment, but the held-out prediction difference is 1.
    prep$pair_predictions[,] <- W
    diag(prep$pair_predictions) <- NA_real_
    ref <- ltop_estimate(prep, W = W, calibration = "uncalibrated")
    pairs <- length(ref$tau_pairs)
    expect_equal(ref$tau_hat, mean(prep$bar_Y[W == 1]) - mean(prep$bar_Y[W == 0]) - 1)

    for (method in c("pooled", "armwise_single", "full")) {
      rules <- if (method == "full") "none" else c("none", "adaptive_ridge")
      for (rule in rules) {
        expect_warning(fit <- ltop_estimate(prep, W = W, calibration = method,
                                            regularisation = rule), "uncalibrated")
        expect_identical(fit$tau_pairs, ref$tau_pairs)
        expect_identical(fit$tau_hat, ref$tau_hat)
        if (method == "pooled") {
          expect_equal(fit$n_fallback, pairs)
          expect_equal(fit$beta$beta_pooled, rep(1, pairs))
        } else {
          expect_equal(fit$n_fallback, 2 * pairs)
          expect_equal(unname(as.matrix(fit$beta[, 1:4])),
                       matrix(c(1, 0, 0, 1), pairs, 4, byrow = TRUE))
        }
      }
    }
  }
})

test_that("a singular arm keeps its own prediction and leaves the other fit intact", {
  df <- trial()
  W <- rep(1:0, 6)
  x <- seq_along(W)
  for (strat in c(FALSE, TRUE)) {
    prep <- ltop_prepare(df, "Y", "i", "X", stratified = strat)
    prep$pair_predictions[, W == 1] <- x
    prep$pair_predictions[, W == 0] <- x^2
    prep$pair_predictions[W == 1, W == 1] <- 15
    diag(prep$pair_predictions) <- NA_real_
    prep$bar_Y <- 2 * x^2

    for (method in c("armwise_single", "full")) {
      expect_warning(fit <- ltop_estimate(prep, W = W, calibration = method),
                     "uncalibrated")
      pairs <- length(fit$tau_pairs)
      expect_equal(fit$n_fallback, pairs)
      expect_equal(unname(as.matrix(fit$beta[, 1:4])),
                   matrix(c(1, 0, 0, 2), pairs, 4, byrow = TRUE))
      # Pair (1, 2) has prediction differences 15 - 2 and 1 - 4.
      expect_equal(fit$tau_pairs[1], (2 - 8) - (0.5 * 13 + 0.5 * 2 * (-3)))
    }
  }
})

test_that("pooled calibration handles an empty leave-three-out model set", {
  prep <- ltop_prepare(trial(), "Y", "i", "X")
  W <- c(1, 1, rep(0, 10))
  ref <- ltop_estimate(prep, W = W, calibration = "uncalibrated")
  expect_warning(fit <- ltop_estimate(prep, W = W), "uncalibrated")
  expect_equal(fit$n_fallback, 20)
  expect_identical(fit$tau_pairs, ref$tau_pairs)
})

test_that("invalid preparation and assignments are rejected", {
  df <- trial()
  prep <- ltop_prepare(df, "Y", "i", "X", stratified = TRUE)
  W <- rep(0:1, 6)
  expect_error(ltop_estimate(prep, W = W[-1]), "one entry")
  expect_error(ltop_estimate(prep, W = replace(W, 1, NA)), "0/1")
  expect_error(ltop_estimate(prep, W = replace(W, 1, 2)), "0/1")
  names(W) <- rep("1", 12)
  expect_error(ltop_estimate(prep, W = W), "cluster IDs")
  expect_error(ltop_estimate(prep, W = rep(0:1, each = 6)), "Every stratum")
  expect_error(ltop_prepare(df, "Y", "i", "X", centre = FALSE, stratified = TRUE),
               "requires")
  expect_error(ltop_prepare(df, "Y", fits = prep$fits, pred_matrix = prep$pred_matrix[, 12:1]),
               "sorted cluster-ID order")
  df$s[1] <- 99
  expect_error(ltop_prepare(df, "Y", "i", "X", stratified = TRUE), "one stratum")
})

test_that("XGBoost uses the same prepared estimates and per-cluster predictions", {
  skip_if_not_installed("xgboost", minimum_version = "1.7.0")
  df <- trial()
  prep <- ltop_prepare(df, "Y", "i", "X", type = "xgboost",
                       xgb_params = list(nrounds = 2, max_depth = 2))
  expect_identical(prep$type, "xgboost")
  rows <- df$i == 2
  expected <- predict_first_stage(prep$fits[["1"]], df[rows, "X", drop = FALSE], "xgboost")
  expect_equal(prep$pred_matrix["2", "1"], mean(expected))
  W <- df$W[match(prep$ids, df$i)]
  fit <- ltop_estimate(prep, W = W)
  legacy <- ltop_estimate(df, prep$pred_matrix, prep$fits, W, "Y")
  expect_equal(fit, legacy)
})
