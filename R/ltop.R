# #' LTOP treatment-effect estimator for cluster-randomised experiments
# #'
# #' One-call interface: fits the first stage, builds the cross-cluster
# #' prediction matrix and computes the LTOP estimate.
# #'
# #' @inheritParams ltop_estimate
# #' @inheritParams fit_first_stage
# #' @param treatment Name of the (cluster-level, 0/1) treatment column. Must be
# #'   constant within cluster.
# #'
# #' @return An object of class `ltop`; see [ltop_estimate()]. Additionally
# #'   contains `fits`, `pred_matrix` and `call`.
# #' @seealso [ltop_estimate()], [fit_first_stage()], [cross_prediction_matrix()]
# #' @export
# #' @examples
# #' set.seed(1)
# #' N <- 8; n <- 40
# #' df <- data.frame(i = rep(seq_len(N), each = n))
# #' Z  <- rnorm(N)
# #' df$$X <- rnorm(nrow(df)) + Z[df$$i]
# #' df$$W <- rep(0:1, length.out = N)[df$$i]
# #' df$$Y <- 1 + df$$X + 2 * df$W + rnorm(nrow(df))
# #'
# #' ltop(df, outcome = "Y", treatment = "W", group_ind = "i", covariates = "X")
# #' ltop(df, "Y", "W", "i", "X", calibration = "uncalibrated", centre = FALSE)
# ltop <- function(df, outcome, treatment, group_ind, covariates,
#                  type = c("lm", "xgboost"),
#                  calibration = c("pooled", "armwise_single", "full", "uncalibrated"),
#                  centre = TRUE, xgb_params = NULL) {
#   type        <- match.arg(type)
#   calibration <- match.arg(calibration)
#   .check_columns(df, c(outcome, treatment, group_ind, covariates))

#   ids <- .cluster_ids(df[[group_ind]])
#   W <- vapply(ids, function(k) {
#     u <- unique(df[[treatment]][df[[group_ind]] == k])
#     if (length(u) != 1L) NA_real_ else as.numeric(u)
#   }, numeric(1))
#   if (anyNA(W)) {
#     stop("`treatment` must be constant within each cluster.", call. = FALSE)
#   }
#   if (!all(W %in% c(0, 1))) stop("`treatment` must be coded 0/1.", call. = FALSE)

#   fits <- fit_first_stage(df, outcome, group_ind, covariates, type, xgb_params)
#   pm   <- cross_prediction_matrix(df, fits, group_ind)
#   res  <- ltop_estimate(df, pm, f

#' LTOP treatment-effect estimator for cluster-randomised experiments
#'
#' One-call interface: fits the first stage, builds the cross-cluster
#' prediction matrix and computes the LTOP estimate.
#'
#' @inheritParams ltop_estimate
#' @inheritParams fit_first_stage
#' @param treatment Name of the (cluster-level, 0/1) treatment column. Must be
#'   constant within cluster.
#'
#' @return An object of class `ltop`; see [ltop_estimate()]. Additionally
#'   contains `fits`, `pred_matrix` and `call`.
#' @seealso [ltop_estimate()], [fit_first_stage()], [cross_prediction_matrix()]
#' @export
#' @examples
#' set.seed(1)
#' N <- 8; n <- 40
#' df <- data.frame(i = rep(seq_len(N), each = n))
#' Z  <- rnorm(N)
#' df$X <- rnorm(nrow(df)) + Z[df$i]
#' df$W <- rep(0:1, length.out = N)[df$i]
#' df$Y <- 1 + df$X + 2 * df$W + rnorm(nrow(df))
#'
#' ltop(df, outcome = "Y", treatment = "W", group_ind = "i", covariates = "X")
#' ltop(df, "Y", "W", "i", "X", calibration = "uncalibrated", centre = FALSE)
ltop <- function(df, outcome, treatment, group_ind, covariates,
                 type = c("lm", "xgboost"),
                 calibration = c("pooled", "armwise_single", "full", "uncalibrated"),
                 centre = TRUE, xgb_params = NULL,
                 fits = NULL, pred_matrix = NULL) {
  type        <- match.arg(type)
  calibration <- match.arg(calibration)
  .check_columns(df, c(outcome, treatment, group_ind, covariates))

  ids <- .cluster_ids(df[[group_ind]])
  W <- vapply(ids, function(k) {
    u <- unique(df[[treatment]][df[[group_ind]] == k])
    if (length(u) != 1L) NA_real_ else as.numeric(u)
  }, numeric(1))
  if (anyNA(W)) stop("`treatment` must be constant within each cluster.", call. = FALSE)
  if (!all(W %in% c(0, 1))) stop("`treatment` must be coded 0/1.", call. = FALSE)

  n_clusters <- length(ids)

  # First stage: use supplied fits, otherwise fit them
  if (is.null(fits)) {
    fits <- fit_first_stage(df, outcome, group_ind, covariates, type, xgb_params)
  } else {
    if (length(fits) != n_clusters) {
      stop("`fits` must have one model per cluster (", n_clusters, ").", call. = FALSE)
    }
  }

  # Cross-prediction matrix: use supplied matrix, otherwise build it
  if (is.null(pred_matrix)) {
    pm <- cross_prediction_matrix(df, fits, group_ind)
  } else {
    if (!identical(dim(pred_matrix), c(n_clusters, n_clusters))) {
      stop("`pred_matrix` must be ", n_clusters, " x ", n_clusters, ".", call. = FALSE)
    }
    pm <- pred_matrix
  }

  res  <- ltop_estimate(df, pm, fits, W,
                        outcome = outcome, group_ind = group_ind,
                        calibration = calibration, centre = centre)
  res$fits        <- fits
  res$pred_matrix <- pm
  res$call        <- match.call()
  res
}

#' @export
print.ltop <- function(x, digits = 4, ...) {
  cat("LTOP estimate\n")
  cat(sprintf("  calibration: %-15s first stage: %s   centred: %s\n",
              x$calibration, x$type, x$centred))
  cat(sprintf("  clusters:    %d treated, %d control (%d pairs)\n",
              x$N_1, x$N_0, length(x$tau_pairs)))
  cat(sprintf("  tau_hat:     %s\n", formatC(x$tau_hat, digits = digits, format = "f")))
  if (x$calibration != "uncalibrated") {
    b <- colMeans(x$beta, na.rm = TRUE)
    b <- b[!is.nan(b)]
    cat("  mean calibration coefficients:\n")
    print(round(b, digits))
  }
  if (x$n_fallback > 0)
    cat(sprintf("  (%d calibration regressions fell back to defaults)\n", x$n_fallback))
  invisible(x)
}
