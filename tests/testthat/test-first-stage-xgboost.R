test_that("XGBoost selects the lowest CV RMSE and refits on all cluster rows", {
  skip_if_not_installed("xgboost", minimum_version = "1.7.0")
  set.seed(36)
  df <- data.frame(i = 7L, x = rnorm(45), z = rnorm(45))
  df$y <- df$x + df$z^2 + rnorm(45)
  vars <- c("x", "z")
  fits <- fit_first_stage(df, "y", "i", vars, type = "xgboost")
  chosen <- attr(fits, "tuning")
  expect_identical(rownames(chosen), "7")
  expect_equal(chosen$nfold, 5)
  expect_s3_class(fits[[1]], "xgb.Booster")

  # Compare against direct CV calls, including the best round before stopping.
  mat <- xgboost::xgb.DMatrix(as.matrix(df[vars]), label = df$y, nthread = 1)
  folds <- withr::with_seed(46824L, split(sample.int(45), rep(1:5, 9)))
  grid <- expand.grid(max_depth = 2:4, eta = c(0.05, 0.10))
  params <- list(objective = "reg:squarederror", nthread = 1, eval_metric = "rmse")
  scores <- lapply(seq_len(nrow(grid)), function(k) {
    cv <- xgboost::xgb.cv(
      params = c(params, as.list(grid[k, ])), data = mat, folds = folds,
      nrounds = 200L, early_stopping_rounds = 10L, maximize = FALSE, verbose = 0
    )
    cv$evaluation_log$test_rmse_mean
  })
  best <- which.min(vapply(scores, min, numeric(1)))
  rounds <- which.min(scores[[best]])
  expect_equal(chosen$max_depth, grid$max_depth[best])
  expect_equal(chosen$eta, grid$eta[best])
  expect_equal(chosen$nrounds, rounds)
  expect_equal(chosen$cv_rmse, min(scores[[best]]))
  refit <- xgboost::xgb.train(params = c(params, as.list(grid[best, ])),
                              data = mat, nrounds = rounds, verbose = 0)
  expect_equal(predict_first_stage(fits[[1]], df, "xgboost", vars), predict(refit, mat))
})

test_that("each cluster's CV is reproducible and independent of other clusters", {
  skip_if_not_installed("xgboost", minimum_version = "1.7.0")
  set.seed(19)
  df <- data.frame(i = rep(c(2, 10), c(15, 32)), x = rnorm(47), y = rnorm(47))
  rng <- .Random.seed
  both <- fit_first_stage(df, "y", "i", "x", type = "xgboost")
  expect_identical(.Random.seed, rng)
  set.seed(113)
  one <- fit_first_stage(df[df$i == 10, ], "y", "i", "x", type = "xgboost")
  expect_identical(attr(both, "tuning")["10", ], attr(one, "tuning"))
  expect_identical(predict_first_stage(both[["10"]], df, "xgboost", "x"),
                   predict_first_stage(one[["10"]], df, "xgboost", "x"))
})

test_that("small clusters and fixed XGBoost settings retain usable models", {
  skip_if_not_installed("xgboost", minimum_version = "1.7.0")
  df <- data.frame(i = rep(1:5, 1:5), x = 1:15, y = c(2:11, rep(1, 5)))
  fit <- function(params) fit_first_stage(df, "y", "i", "x", type = "xgboost",
                                          xgb_params = params)
  tuned <- fit(list(max_depth = 1L, nrounds = 3L))
  tab <- attr(tuned, "tuning")
  expect_equal(tab$nfold, c(0, 2:5))
  expect_true(all(tab$max_depth == 1 & tab$nrounds == 3))
  expect_true(all(tab$eta %in% c(0.05, 0.10)))
  expect_true(is.na(tab$cv_rmse[1]))
  expect_true(all(is.finite(tab$cv_rmse[-1])))
  expect_true(all(is.finite(cross_prediction_matrix(df, tuned, include_own = TRUE))))

  fixed <- fit(list(learning_rate = 0.2, max_depth = 1L, nrounds = 4L))
  settings <- attr(fixed, "tuning")
  expect_true(all(settings$nfold == 0 & is.na(settings$cv_rmse)))
  expect_true(all(settings$max_depth == 1 & settings$eta == 0.2 & settings$nrounds == 4))
  expect_error(fit(list(nrounds = 0)), "positive integer")
})

test_that("randomisation reuses tuned boosters and predictions", {
  skip_if_not_installed("xgboost", minimum_version = "1.7.0")
  set.seed(11)
  i <- rep(1:12, each = 18)
  W <- rep(c(0, 1, 1, 0), 3)
  x <- rnorm(length(i)) + i / 5
  df <- data.frame(i, s = (i - 1) %/% 4, W = W[i], x, y = x + rnorm(length(i)))
  fit <- ltop(df, "y", "W", "i", "x", type = "xgboost", stratified = TRUE,
              regularisation = "adaptive_ridge")
  expect_true(all(attr(fit$fits, "tuning")$nfold == 5L))
  local_mocked_bindings(.fit_xgb = function(...) stop("unexpected refit"))
  again <- ltop_estimate(fit$prepared, W = W)
  expect_identical(again$tau_hat, fit$tau_hat)
  W[1:2] <- rev(W[1:2])
  df$W <- W[i]
  cached <- ltop_estimate(fit$prepared, W = W)
  reused <- ltop(df, "y", "W", "i", "x", fits = fit$fits, stratified = TRUE,
                 regularisation = "adaptive_ridge")
  expect_equal(cached$tau_hat, reused$tau_hat)
  expect_equal(cached$beta, reused$beta)
})
