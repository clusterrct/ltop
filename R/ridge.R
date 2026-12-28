# Ridge on within-cluster standardised predictors, with an unpenalised intercept.
.ridge_matrix <- function(x) {
  x <- as.matrix(x)
  if (!(is.numeric(x) || is.logical(x)) || any(!is.finite(x))) {
    stop("Ridge requires finite numeric or logical covariates.", call. = FALSE)
  }
  x
}

.fit_ridge <- function(X, y) {
  X <- .ridge_matrix(X)
  if (!(is.numeric(y) || is.logical(y)) || any(!is.finite(y))) {
    stop("Ridge requires a finite numeric or logical outcome.", call. = FALSE)
  }

  n <- length(y)
  b <- numeric(ncol(X))
  names(b) <- colnames(X)
  fit <- list(intercept = mean(y), coefficients = b, lambda = NA_real_, edf = 1)
  if (n < 2L || all(y == y[1L]) || !ncol(X)) return(fit)

  mu <- colMeans(X)
  # Compute SDs on the raw columns. Subtracting a rounded column mean
  # before checking for constants can create spurious tiny deviations.
  s <- apply(X, 2L, stats::sd)
  keep <- s > 0
  if (!any(keep)) return(fit)
  Z <- scale(X[, keep, drop = FALSE], center = mu[keep], scale = s[keep])
  z <- y - fit$intercept
  solution <- .ridge_gcv(Z, z, n)
  fit$lambda <- solution$lambda
  fit$edf <- solution$edf
  # Convert back to the original units for prediction in other clusters.
  b[keep] <- solution$coefficients / s[keep]
  fit$coefficients <- b
  fit$intercept <- fit$intercept - sum(mu * b)
  fit
}

# The pooled design may be QR-compressed. GCV uses the original row count.
.ridge_gcv <- function(Z, z, n) {
  # One SVD supplies the entire GCV path for MSE + lambda * sum(b^2).
  sv <- svd(Z)
  uty <- as.vector(crossprod(sv$u, z))
  d2 <- sv$d^2
  grid <- 10^seq(-5, 5, length.out = 101L)
  h <- d2 / outer(d2, n * grid, "+")
  edf <- 1 + colSums(h)

  # Split RSS into the part orthogonal to U and the residuals along U.
  # This avoids building an n-by-n hat matrix or refitting for each penalty.
  orthogonal <- sum((z - sv$u %*% uty)^2)
  rss <- orthogonal + colSums(((1 - h) * uty)^2)
  gcv <- (rss / n) / (1 - edf / n)^2
  k <- which.min(gcv)

  a <- sv$d * uty / (d2 + n * grid[k])
  list(coefficients = as.vector(sv$v %*% a), lambda = grid[k], edf = edf[k])
}

.predict_ridge <- function(f, newdata) {
  cols <- names(f$coefficients)
  if (!all(cols %in% colnames(newdata))) {
    stop("Missing covariates for ridge prediction.", call. = FALSE)
  }
  X <- .ridge_matrix(newdata[, cols, drop = FALSE])
  as.vector(X %*% f$coefficients) + f$intercept
}
