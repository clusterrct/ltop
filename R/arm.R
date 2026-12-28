# Arm membership is assignment-dependent. Only prepare quantities that are
# safe to reuse under reassignment of the same observed outcomes.
.prepare_arm <- function(df, rows, outcome, covariates, type, xgb_params) {
  y <- df[[outcome]]
  if (!(is.numeric(y) || is.logical(y)) || any(!is.finite(y))) {
    stop("Arm pooling requires finite numeric or logical outcomes.", call. = FALSE)
  }
  if (outcome %in% covariates) {
    stop("Exclude the outcome from the first-stage covariates.", call. = FALSE)
  }
  if (type == "xgboost") {
    .require_xgboost()
    group <- integer(nrow(df))
    for (g in seq_along(rows)) group[rows[[g]]] <- g
    return(list(X = as.matrix(df[covariates]), y = y, group = group,
                params = xgb_params))
  }

  X <- if (type == "ridge") {
    .ridge_matrix(df[covariates])
  } else {
    stats::model.matrix(reformulate(covariates), df)[, -1L, drop = FALSE]
  }
  if (nrow(X) != nrow(df) || any(!is.finite(X))) {
    stop("Arm pooling requires complete, finite linear predictors.", call. = FALSE)
  }

  # Store each cluster's means and an orthogonal reduction of its deviations.
  # Keeping y in the same QR preserves residual sums of squares for ridge.
  xy <- cbind(X, y)
  means <- t(vapply(rows, function(ii) colMeans(xy[ii, , drop = FALSE]),
                    numeric(ncol(xy))))
  blocks <- lapply(seq_along(rows), function(g) {
    z <- sweep(xy[rows[[g]], , drop = FALSE], 2L, means[g, ], "-")
    if (nrow(z) <= ncol(z)) return(z)
    q <- qr(z, LAPACK = TRUE)
    qr.R(q)[, order(q$pivot), drop = FALSE]
  })
  list(n = lengths(rows), means = means, blocks = blocks, centre = colMeans(X))
}

.arm_linear <- function(data, train, type, centre) {
  n <- data$n[train]
  m <- data$means[train, , drop = FALSE]
  # Centre relative to a training mean to keep constant columns exactly zero.
  delta <- sweep(m, 2L, m[1L, ], "-")
  shift <- colSums(n * delta) / sum(n)
  mu <- m[1L, ] + shift
  # Add the between-cluster variation back into the regression. This gives
  # one common intercept and equal weight to each individual.
  between <- sqrt(n) * sweep(delta, 2L, shift, "-")
  z <- rbind(do.call(rbind, data$blocks[train]), between)
  p <- ncol(z) - 1L
  x <- z[, seq_len(p), drop = FALSE]
  y <- z[, p + 1L]
  b <- numeric(p)
  if (type == "lm") {
    b <- stats::lm.fit(x, y)$coefficients
    b[is.na(b)] <- 0
  } else if (sum(n) > 1L && any(y != 0)) {
    s <- sqrt(colSums(x^2) / (sum(n) - 1L))
    keep <- s > 0
    if (any(keep)) {
      X <- sweep(x[, keep, drop = FALSE], 2L, s[keep], "/")
      b[keep] <- .ridge_gcv(X, y, sum(n))$coefficients / s[keep]
    }
  }
  targets <- data$means[, seq_len(p), drop = FALSE]
  if (centre) {
    as.vector(sweep(targets, 2L, data$centre, "-") %*% b)
  } else {
    mu[p + 1L] + as.vector(sweep(targets, 2L, mu[seq_len(p)], "-") %*% b)
  }
}

.arm_predict <- function(prepared, train) {
  data <- prepared$arm_data
  if (prepared$type != "xgboost") {
    return(.arm_linear(data, train, prepared$type, prepared$centre))
  }
  take <- data$group %in% train
  fit <- withr::with_seed(data$params[["seed"]] %||% 46824L,
    .fit_xgb(data$X[take, , drop = FALSE], data$y[take], data$params,
             groups = data$group[take]))
  p <- predict_first_stage(fit$model, data$X, "xgboost")
  if (prepared$centre) p <- p - mean(p)
  as.vector(rowsum(p, data$group)) / tabulate(data$group)
}

# Entry [k,h] predicts cluster k from h's arm excluding both h and k.
# The other focal cluster is in the opposite arm, so is already excluded.
# Fit each distinct training set only once per assignment.
.arm_predictions <- function(prepared, treated, control, calibrate) {
  ids <- prepared$ids
  P <- matrix(NA_real_, length(ids), length(ids),
              dimnames = list(target = ids, omitted = ids))
  for (arm in list(treated, control)) {
    for (h in arm) {
      train <- arm[arm != h]
      P[-train, h] <- .arm_predict(prepared, train)[-train]
      # With two clusters in the arm, excluding both leaves no training data.
      # Missing calibration entries trigger the usual fallback.
      if (!calibrate || length(train) < 2L) next
      for (k in train[train > h]) {
        pred <- .arm_predict(prepared, train[train != k])
        P[k, h] <- pred[k]
        P[h, k] <- pred[h]
      }
    }
  }
  P
}
