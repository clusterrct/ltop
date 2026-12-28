ri_trial <- function() {
  set.seed(640)
  i <- rep(1:8, times = 9:16)
  w <- c(1, 0, 1, 0, 0, 1, 0, 0)
  x <- rnorm(length(i)) + i / 5
  df <- data.frame(id = c(2:8, 10)[i], x, w = factor(w[i], levels = 1:0),
                   s = ifelse(i %in% c(2, 3, 5), "a", "b"),
                   y = x * sin(i) + w[i] + rnorm(length(i)))
  df[sample.int(nrow(df)), ]
}

# Independent reference for small experiments. Generate all binary vectors
# in the replication's order, then filter by the design's treated counts.
ri_assignments <- function(w, strata) {
  ord <- order(strata, seq_along(w))
  all <- as.matrix(expand.grid(rep(list(0:1), length(w))))[, rev(seq_along(w))]
  colnames(all) <- names(w)[ord]
  for (s in unique(strata)) {
    same <- strata[ord] == s
    all <- all[rowSums(all[, same, drop = FALSE]) == sum(w[strata == s]), , drop = FALSE]
  }
  all
}

test_that("complete randomisation preserves the observed count and both tail rules", {
  df <- ri_trial()
  fit <- ltop(df, "y", "w", "id", "x", calibration = "armwise_single")
  expect_identical(fit$W, setNames(c(1, 0, 1, 0, 0, 1, 0, 0), as.character(c(2:8, 10))))
  A <- ri_assignments(fit$W, rep(1, 8))
  ref <- apply(A, 1, function(w) {
    ltop_estimate(fit$prepared, W = w, calibration = "armwise_single")$tau_hat
  })
  ri <- ltop_ri(fit)
  expect_s3_class(ri, "ltop_ri")
  expect_false(ri$stratified)
  expect_equal(ri$n_assignments, choose(8, 3))
  expect_identical(ri$ri_tau_hat, unname(ref))
  expect_equal(ri$ri_p_value, mean(abs(ref) >= abs(fit$tau_hat)))
  expect_equal(ri$n_extreme, sum(abs(ref) >= abs(fit$tau_hat)))
  expect_true(fit$tau_hat %in% ri$ri_tau_hat)
  expect_equal(ltop_ri(fit, sign = -1)$ri_p_value, ri$ri_p_value)
  expect_equal(ltop_ri(fit, two_sided = FALSE)$ri_p_value, mean(ref >= fit$tau_hat))
  expect_equal(ltop_ri(fit, sign = -1, two_sided = FALSE)$ri_p_value,
               mean(ref <= fit$tau_hat))
  expect_output(print(ri), "Exact p-value")
})

test_that("stratified inference matches the replication order even with interleaved IDs", {
  df <- ri_trial()
  fit <- ltop(df, "y", "w", "id", "x", type = "ridge", stratified = TRUE,
              regularisation = "adaptive_ridge")
  strata <- df$s[match(names(fit$W), df$id)]
  A <- ri_assignments(fit$W, strata)
  expect_equal(nrow(A), choose(3, 1) * choose(5, 2))
  expect_identical(unname(.get_strata_permutations(c(3, 5), c(1, 2))), unname(A))
  ref <- apply(A, 1, function(w) {
    ltop_estimate(fit$prepared, W = w, calibration = "pooled",
                  regularisation = "adaptive_ridge")$tau_hat
  })
  fit$W <- rev(fit$W)
  ri <- ltop_ri(fit, progress = FALSE)
  expect_true(ri$stratified)
  expect_identical(ri$ri_tau_hat, unname(ref))
  expect_equal(ri$ri_p_value, mean(abs(ref) >= abs(fit$tau_hat)))
})

test_that("arm-pooled inference agrees with refitting on every assignment", {
  df <- subset(ri_trial(), id <= 7)
  estimate <- function(d) ltop(d, "y", "w", "id", "x", pooling = "arm",
                               type = "ridge", calibration = "pooled")
  fit <- estimate(df)
  A <- ri_assignments(fit$W, rep(1, 6))
  ref <- apply(A, 1, function(w) {
    df$w <- w[as.character(df$id)]
    estimate(df)$tau_hat
  })
  ri <- ltop_ri(fit)
  expect_identical(ri$ri_tau_hat, unname(ref))
  expect_equal(ri$ri_p_value, mean(abs(ref) >= abs(fit$tau_hat)))
})

test_that("all ties count, including the observed assignment", {
  df <- ri_trial()
  df$y <- 0
  fit <- ltop(df, "y", "w", "id", "x", calibration = "uncalibrated")
  ri <- ltop_ri(fit)
  expect_equal(ri$ri_p_value, 1)
  expect_equal(ri$n_extreme, ri$n_assignments)
  expect_equal(ltop_ri(fit, -1, FALSE)$ri_p_value, 1)
  expect_equal(ltop_ri(fit, 1, FALSE)$ri_p_value, 1)
})

test_that("only large arm-pooled tests warn before enumeration and still run exactly", {
  # Three strata, each with two treated clusters out of five, give 10^3 assignments.
  df <- data.frame(i = 1:15, s = rep(1:3, each = 5), w = rep(c(1, 1, 0, 0, 0), 3),
                   x = 1:15, y = 0)
  fit <- function(d, pooling) {
    ltop(d, "y", "w", "i", "x", type = "ridge", stratified = TRUE, pooling = pooling,
         calibration = "uncalibrated")
  }
  arm <- fit(df, "arm")
  none <- fit(df, "none")
  small <- fit(df[df$s < 3, ], "arm")

  # Exercise the real enumeration without thousands of first-stage refits.
  local_mocked_bindings(ltop_estimate = function(...) list(tau_hat = 0))
  expect_no_warning(ltop_ri(none, progress = FALSE))
  expect_no_warning(ltop_ri(small, progress = FALSE))
  expect_error(ltop_ri(arm, max_assignments = 999), "max_assignments")
  expect_warning(ri <- ltop_ri(arm, progress = FALSE), "may be slow.*1,000 assignments")
  expect_length(ri$ri_tau_hat, 1000)
  expect_equal(ri$ri_p_value, 1)
})

test_that("invalid inputs and oversized designs fail before enumeration", {
  fit <- ltop(ri_trial(), "y", "w", "id", "x")
  expect_error(ltop_ri(fit$prepared), "Refit")
  expect_error(ltop_ri(fit, sign = 0), "sign")
  expect_error(ltop_ri(fit, two_sided = NA), "two_sided")
  expect_error(ltop_ri(fit, progress = 1), "progress")
  expect_error(ltop_ri(fit, max_assignments = -1), "max_assignments")
  expect_error(ltop_ri(fit, max_assignments = 55), "56 assignments")
  names(fit$W)[1] <- "bad"
  expect_error(ltop_ri(fit), "assignment")
  fit$W <- NULL
  expect_error(ltop_ri(fit), "Refit")
})
