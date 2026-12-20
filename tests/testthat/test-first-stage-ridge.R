test_that("cluster ridge fits minimise GCV computed from explicit hat matrices", {
  set.seed(83)
  # Include both a wide design and a tall one, with a duplicate predictor.
  i <- rep(c(2L, 10L), c(7, 36))
  X <- matrix(rnorm(length(i) * 9), nrow = length(i))
  df <- data.frame(i, Y = i + X[, 1] + rnorm(length(i)), X, duplicate = X[, 2])
  vars <- names(df)[-(1:2)]
  fits <- fit_first_stage(df, "Y", "i", vars, type = "ridge")
  expect_identical(names(fits), c("2", "10"))
  expect_identical(attr(fits, "type"), "ridge")

  for (id in names(fits)) {
    train <- df$i == id
    y <- df$Y[train]
    n <- length(y)
    Z <- scale(as.matrix(df[train, vars]))
    design <- cbind(1, Z)
    penalty <- diag(c(0, rep(1, ncol(Z))))
    grid <- 10^seq(-5, 5, length.out = 101)
    scores <- vapply(grid, function(lambda) {
      H <- design %*% solve(crossprod(design) + n * lambda * penalty, t(design))
      edf <- sum(diag(H))
      c(gcv = mean((y - H %*% y)^2) / (1 - edf / n)^2, edf = edf)
    }, numeric(2))
    k <- which.min(scores["gcv", ])
    f <- fits[[id]]
    expect_equal(f$lambda, grid[k])
    expect_equal(f$edf, unname(scores["edf", k]))

    b <- solve(crossprod(design) + n * grid[k] * penalty, crossprod(design, y))
    test <- df[!train, ]
    future <- scale(as.matrix(test[vars]), center = attr(Z, "scaled:center"),
                    scale = attr(Z, "scaled:scale"))
    expected <- as.vector(cbind(1, future) %*% b)
    expect_equal(predict_first_stage(f, test[rev(names(test))], "ridge"), expected)
  }

  # No other cluster's outcomes or predictor distribution should affect this fit.
  df$Y[i == 10] <- 0
  df$X1[i == 10] <- 1e4
  changed <- fit_first_stage(df, "Y", "i", vars, type = "ridge")
  expect_identical(changed[["2"]], fits[["2"]])
})

test_that("ridge handles constant columns, singleton clusters and constant outcomes", {
  set.seed(902)
  df <- data.frame(i = rep(1:4, c(69, 3, 1, 3)), x = c(rnorm(69), rep(0, 4), 1:3),
                   constant = 4.043051, Y = c(rnorm(69), 1:3, 5, rep(7, 3)))
  fits <- fit_first_stage(df, "Y", "i", c("x", "constant"), type = "ridge")
  single <- fit_first_stage(df, "Y", "i", "x", type = "ridge")
  expect_equal(fits[[1]]$coefficients[["constant"]], 0)
  expect_equal(fits[[1]]$coefficients[["x"]], single[[1]]$coefficients[["x"]])
  expect_equal(fits[[1]]$lambda, single[[1]]$lambda)
  pm <- cross_prediction_matrix(df, fits, include_own = TRUE)
  expect_equal(unname(pm[, 2:4]), matrix(rep(c(2, 5, 7), each = 4), 4))
  expect_true(all(is.na(vapply(fits[2:4], function(f) f$lambda, numeric(1)))))
  expect_error(predict_first_stage(fits[[1]], df["x"], "ridge"), "Missing covariates")
  df$x[1] <- Inf
  expect_error(fit_first_stage(df, "Y", "i", "x", "ridge"), "finite")
  df$x[1] <- 0
  df$Y[2] <- NA_real_
  expect_error(fit_first_stage(df, "Y", "i", "x", "ridge"), "finite")
})

test_that("GCV ridge works with adaptive calibration and cached reassignments", {
  set.seed(105)
  firm <- rep(1:12, times = 12:23)
  W <- rep(c(1, 0, 0, 1), 3)
  x <- rnorm(length(firm)) + sin(firm)
  df <- data.frame(cluster_num = firm, strata = (firm - 1) %/% 4,
                   W = W[firm], x, flag = x > 0, Y = x + W[firm] + rnorm(length(firm)))
  vars <- c("x", "flag")
  fit <- ltop(df, outcome = "Y", treatment = "W", group_ind = "cluster_num",
              covariates = vars, type = "ridge", calibration = "pooled",
              regularisation = "adaptive_ridge", stratified = TRUE, strat_ind = "strata")
  expect_identical(fit$type, "ridge")
  expect_true(all(is.na(diag(fit$pred_matrix))))
  expect_equal(fit$pred_matrix, cross_prediction_matrix(df, fit$fits, "cluster_num"))
  expect_equal(fit$prepared$c_k[["2"]],
               mean(predict_first_stage(fit$fits[["2"]], df, "ridge")))
  W[1:2] <- rev(W[1:2])
  df$W <- W[firm]
  fresh <- ltop(df, "Y", "W", "cluster_num", vars, type = "ridge",
                regularisation = "adaptive_ridge", stratified = TRUE, strat_ind = "strata")
  local_mocked_bindings(.fit_ridge = function(...) stop("unexpected refit"))
  cached <- ltop_estimate(fit$prepared, W = W, calibration = fit$calibration)
  expect_equal(cached$tau_hat, fresh$tau_hat)
  expect_equal(cached$beta, fresh$beta)
  expect_identical(cached$regularisation, "adaptive_ridge")
  prep <- ltop_prepare(df, "Y", "cluster_num", fits = fit$fits,
                       pred_matrix = fit$pred_matrix, centre = FALSE)
  expect_identical(prep$type, "ridge")
  expect_identical(prep$pair_predictions, fit$pred_matrix)
  plain <- ltop_estimate(prep, W = W)
  expect_identical(plain$regularisation, "none")
  expect_true(is.finite(plain$tau_hat))
})
