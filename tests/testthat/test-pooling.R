pool_trial <- function() {
  set.seed(752)
  i <- rep(1:12, times = 9:20)
  w <- c(1, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 1)
  x <- rnorm(length(i)) + sin(i)
  z <- rnorm(length(i)) - i / 4
  y <- (1 + w[i]) * x + i / 2 - z + rnorm(length(i))
  df <- data.frame(i, w = w[i], x, z, y, s = 1L + (i > 4))
  df[sample.int(nrow(df)), ]
}

test_that("omitting pooling keeps the old interfaces and prepared objects usable", {
  df <- pool_trial()
  w <- df$w[match(1:12, df$i)]
  vars <- c("x", "z")
  old <- ltop(df, "y", "w", "i", vars, "lm", "pooled", TRUE,
              NULL, NULL, NULL, TRUE, "s", "adaptive_ridge")
  explicit <- ltop(df, "y", "w", "i", vars, pooling = "none",
                   stratified = TRUE, regularisation = "adaptive_ridge")
  expect_identical(old$pooling, "none")
  expect_identical(tail(names(old), 6L), c("fits", "pred_matrix", "prepared", "call", "pooling", "W"))
  expect_identical(old$tau_pairs, explicit$tau_pairs)
  expect_identical(old$beta, explicit$beta)
  expect_identical(old$pred_matrix, explicit$pred_matrix)
  legacy <- old$prepared
  legacy$pooling <- NULL
  expect_identical(ltop_estimate(legacy, W = w),
                   ltop_estimate(old$prepared, W = w, pooling = "none"))
  expect_error(ltop_estimate(legacy, W = w, pooling = "arm"), "ltop_prepare")
  expect_error(ltop_prepare(df, "y", "i", vars, pooling = "arm", fits = old$fits),
               "Per-cluster")
  expect_error(ltop(df, "y", "w", "i", vars, pooling = "arm",
                    pred_matrix = old$pred_matrix), "Per-cluster")
  expect_error(ltop(df, "y", "w", "i", vars, pooling = "arm_fe"), "should be one of")
  expect_error(ltop_prepare(df, "y", "i", vars, pooling = "all"), "should be one of")
  expect_error(ltop(df, "y", "w", "i", c(vars, "w"), pooling = "arm"), "treatment")
})

# Refit on individual rows, without using any pooled summaries. For column h
# and target k the eligible clusters are h's arm minus {h,k}.
direct_arm <- function(df, w, h, k, type, centre, xgb_params = NULL) {
  take <- w[df$i] == w[h] & !df$i %in% c(h, k)
  train <- df[take, ]
  train$i <- 1L
  vars <- c("x", "z")
  f <- fit_first_stage(train, "y", "i", vars, type, xgb_params)[[1L]]
  p <- predict_first_stage(f, df, type, vars)
  mean(p[df$i == k]) - if (centre) mean(p) else 0
}

test_that("each pooled linear prediction matches a direct leave-out regression", {
  df <- pool_trial()
  w <- df$w[match(1:12, df$i)]
  for (type in c("lm", "ridge")) {
    for (centre in c(TRUE, FALSE)) {
      prep <- ltop_prepare(df, "y", "i", c("x", "z"), type, centre, pooling = "arm")
      P <- .arm_predictions(prep, which(w == 1), which(w == 0), TRUE)
      ref <- vapply(1:12, function(h) {
        vapply(1:12, function(k) direct_arm(df, w, h, k, type, centre), numeric(1))
      }, numeric(12))
      expect_equal(unname(P), ref, tolerance = 1e-9)
    }
  }
})

test_that("arm fits feed all calibrations with the original design weights", {
  df <- pool_trial()
  w <- df$w[match(1:12, df$i)]
  s <- df$s[match(1:12, df$i)]
  y <- as.numeric(tapply(df$y, df$i, mean))
  # First pair (1,2). The other clusters receive leave-three-out scores.
  t1 <- vapply(1:12, function(k) direct_arm(df, w, 1, k, "lm", TRUE), numeric(1))
  t0 <- vapply(1:12, function(k) direct_arm(df, w, 2, k, "lm", TRUE), numeric(1))
  d1 <- t1[1] - t1[2]
  d0 <- t0[1] - t0[2]
  for (strat in c(FALSE, TRUE)) {
    p <- if (strat) ave(w, s) else rep(mean(w), 12)
    wt <- ifelse(w == 1, p, 1 - p)^(-2)
    dat <- data.frame(y, w, t1, t0, s = factor(s), wt, z = (1 - p)*t1 + p*t0)[3:12, ]
    pool <- if (strat) lm(y ~ s + w + z, dat, weights = wt) else
      lm(y ~ w + z, dat, weights = wt)
    one <- function(a, full) {
      rhs <- if (full) c("t1", "t0") else if (a == 1) "t1" else "t0"
      mod <- lm(reformulate(c(if (strat) "s", rhs), "y"),
                data = dat[dat$w == a, ], weights = wt)
      sum(coef(mod)[rhs] * c(t1 = d1, t0 = d0)[rhs])
    }
    raw <- (1-p[1])*d1 + p[1]*d0
    adj <- c(uncalibrated = raw, pooled = raw * coef(pool)[["z"]],
             armwise_single = (1-p[1])*one(1, FALSE) + p[1]*one(0, FALSE),
             full = (1-p[1])*one(1, TRUE) + p[1]*one(0, TRUE))
    for (method in names(adj)) {
      fit <- ltop(df, "y", "w", "i", c("x", "z"), pooling = "arm",
                  calibration = method, stratified = strat)
      expect_equal(fit$tau_pairs[1], y[1] - y[2] - adj[[method]])
      expect_identical(fit$pooling, "arm")
      expect_identical(fit$prepared$pooling, "arm")
      expect_identical(ltop_estimate(fit$prepared, W = w)$tau_pairs, fit$tau_pairs)
      if (strat) expect_equal(sum(fit$pair_weight), 1)
    }
  }
})

test_that("arm preparation follows named reassignments and calibration rules", {
  df <- pool_trial()
  fit <- ltop(df, "y", "w", "i", c("x", "z"), pooling = "arm", type = "ridge",
              calibration = "armwise_single", regularisation = "adaptive_ridge",
              stratified = TRUE)
  w <- setNames(c(0, 1, 1, 1, 1, 0, 0, 0, 1, 0, 1, 0), fit$prepared$ids)
  df$w <- factor(w[df$i], levels = c(1, 0))
  fresh <- ltop(df, "y", "w", "i", c("x", "z"), pooling = "arm", type = "ridge",
                calibration = "armwise_single", regularisation = "adaptive_ridge",
                stratified = TRUE)
  reused <- ltop_estimate(prepared = fit$prepared, W = rev(w))
  direct <- ltop_estimate(df, W = w, outcome = "y", covariates = c("x", "z"),
                          pooling = "arm", type = "ridge", stratified = TRUE,
                          calibration = "armwise_single", regularisation = "adaptive_ridge")
  expect_equal(reused, direct)
  expect_equal(reused$tau_pairs, fresh$tau_pairs)
  expect_equal(reused$beta, fresh$beta)
  expect_equal(reused$pair_weight, fresh$pair_weight)
  expect_false(isTRUE(all.equal(fit$tau_hat, reused$tau_hat)))
})

test_that("empty training arms use the existing calibration fallback", {
  df <- pool_trial()
  w <- c(1, 1, rep(0, 10))
  prep <- ltop_prepare(df, "y", "i", "x", pooling = "arm")
  ref <- ltop_estimate(prep, W = w, calibration = "uncalibrated")
  expect_warning(fit <- ltop_estimate(prep, W = w), "uncalibrated")
  expect_equal(fit$n_fallback, 20)
  expect_identical(fit$tau_pairs, ref$tau_pairs)
})

test_that("arm pooling is unbiased over all assignments with heterogeneous effects", {
  df <- subset(pool_trial(), i <= 6)
  y0 <- df$y
  effect <- df$x^2 + df$i
  truth <- mean(tapply(effect, df$i, mean))
  estimates <- combn(6, 3, function(treated) {
    df$w <- as.integer(df$i %in% treated)
    df$y <- y0 + df$w * effect
    ltop(df, "y", "w", "i", c("x", "z"), pooling = "arm")$tau_hat
  })
  expect_equal(mean(estimates), truth, tolerance = 1e-10)
})

test_that("pooled fitting handles constant columns and between-cluster variation", {
  df <- pool_trial()
  df$constant <- 4.043051
  df$between <- df$i
  df$y <- 2 + 3 * df$between
  for (type in c("lm", "ridge")) {
    prep <- ltop_prepare(df, "y", "i", c("constant", "between"), type = type,
                         pooling = "arm", centre = FALSE)
    expect_equal(.arm_predict(prep, 1L), rep(5, 12))
    expect_equal(.arm_predict(prep, 1:5), 2 + 3 * (1:12), tolerance = 1e-4)
  }
})

test_that("each arm training set is fitted once and uncalibrated skips extra fits", {
  df <- pool_trial()
  prep <- ltop_prepare(df, "y", "i", "x", pooling = "arm")
  w <- df$w[match(prep$ids, df$i)]
  original <- .arm_predict
  seen <- character()
  local_mocked_bindings(.arm_predict = function(prepared, train) {
    seen <<- c(seen, paste(train, collapse = ","))
    original(prepared, train)
  })
  ltop_estimate(prep, W = w, calibration = "uncalibrated")
  expect_length(seen, 12)
  seen <- character()
  ltop_estimate(prep, W = w)
  expect_length(seen, 12 + choose(5, 2) + choose(7, 2))
  expect_false(anyDuplicated(seen) > 0)
})

test_that("arm XGBoost excludes held-out clusters and tunes with clustered folds", {
  skip_if_not_installed("xgboost", minimum_version = "1.7.0")
  df <- subset(pool_trial(), i <= 6)
  w <- c(1, 0, 1, 0, 1, 0)
  vars <- c("x", "z")
  fixed <- list(max_depth = 2, eta = 0.1, nrounds = 4)
  prep <- ltop_prepare(df, "y", "i", vars, type = "xgboost",
                       xgb_params = fixed, pooling = "arm")
  P <- .arm_predictions(prep, which(w == 1), which(w == 0), TRUE)
  for (k in c(1, 2, 3)) {
    ref <- direct_arm(df, w, 1, k, "xgboost", TRUE, fixed)
    expect_equal(unname(P[k, 1]), ref)
  }
  folds <- .xgb_folds(nrow(df), df$i)
  expect_length(folds, 5)
  expect_equal(sort(unlist(folds, use.names = FALSE)), seq_len(nrow(df)))
  expect_equal(sum(vapply(folds, function(ii) length(unique(df$i[ii])), integer(1))), 6)
  tuned <- ltop_prepare(df, "y", "i", vars, type = "xgboost",
                        xgb_params = list(max_depth = 2, nrounds = 3), pooling = "arm")
  rng <- .Random.seed
  a <- ltop_estimate(tuned, W = w, calibration = "uncalibrated")
  expect_identical(.Random.seed, rng)
  df$y[df$i %in% 1:2] <- -900
  changed <- ltop_prepare(df, "y", "i", vars, type = "xgboost",
                          xgb_params = list(max_depth = 2, nrounds = 3), pooling = "arm")
  b <- ltop_estimate(changed, W = w, calibration = "uncalibrated")
  expect_equal(a$tau_pairs[1] - unname(tuned$bar_Y[1] - tuned$bar_Y[2]), b$tau_pairs[1])
})
