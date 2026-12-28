#' LTOP treatment-effect estimator for cluster-randomised experiments
#'
#' Fits the first stage and computes the LTOP estimate.
#'
#' @inheritParams fit_first_stage
#' @inheritParams ltop_estimate
#' @param treatment Name of the (cluster-level, 0/1) treatment column. Must be
#'   constant within cluster.
#'
#' @return An object of class `ltop`; see [ltop_estimate()]. Additionally
#'   contains `call`, the observed cluster assignment `W` named by cluster ID
#'   for [ltop_ri()], and a `prepared` object for repeated calls to
#'   `ltop_estimate(fit$prepared, W = W)`. Only `pooling = "none"`
#'   returns per-cluster `fits` and the uncentred `pred_matrix`.
#' @seealso [ltop_ri()], [ltop_prepare()], [ltop_estimate()], [fit_first_stage()], [cross_prediction_matrix()]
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
#' ltop(df, "Y", "W", "i", "X", pooling = "arm")
#' ltop(df, "Y", "W", "i", "X", type = "ridge", regularisation = "adaptive_ridge")
#' ltop(df, "Y", "W", "i", "X", regularisation = "adaptive_ridge")
#' ltop(df, "Y", "W", "i", "X", calibration = "uncalibrated", centre = FALSE)
ltop <- function(df, outcome, treatment, group_ind, covariates,
                 type = c("lm", "xgboost", "ridge"),
                 calibration = c("pooled", "armwise_single", "full", "uncalibrated"),
                 centre = TRUE, xgb_params = NULL,
                 fits = NULL, pred_matrix = NULL, stratified = FALSE, strat_ind = "s",
                 regularisation = c("none", "adaptive_ridge"),
                 pooling = c("none", "arm")) {
  pooling     <- match.arg(pooling)
  type        <- match.arg(type)
  calibration <- match.arg(calibration)
  regularisation <- match.arg(regularisation)
  .check_regularisation(calibration, regularisation)
  required <- c(outcome, treatment, group_ind, covariates)
  .check_columns(df, required)
  if (pooling == "arm" && treatment %in% covariates) {
    stop("Exclude treatment from the covariates when pooling by arm.", call. = FALSE)
  }

  groups <- df[[group_ind]]
  ids <- .cluster_ids(groups)
  treatment_values <- df[[treatment]]

  # Use factor labels rather than their internal integer codes.
  if (is.factor(treatment_values)) {
    treatment_values <- as.character(treatment_values)
  }

  W <- vapply(ids, function(k) {
    u <- unique(treatment_values[groups == k])
    if (length(u) != 1L) NA_real_ else as.numeric(u)
  }, numeric(1))
  if (anyNA(W)) stop("`treatment` must be constant within each cluster.", call. = FALSE)
  if (!all(W %in% c(0, 1))) stop("`treatment` must be coded 0/1.", call. = FALSE)

  prepared <- ltop_prepare(df, outcome, group_ind, covariates, type = type,
                           centre = centre, xgb_params = xgb_params, fits = fits,
                           pred_matrix = pred_matrix, stratified = stratified,
                           strat_ind = strat_ind, pooling = pooling)
  # Carry the rule into randomisation inference, never the fitted slopes.
  if (regularisation == "adaptive_ridge" || pooling == "arm") {
    prepared$regularisation <- regularisation
    prepared$calibration <- calibration
  }
  res <- ltop_estimate(prepared, W = W, calibration = calibration)
  # Append the new fields after the original one-call results.
  res$pooling     <- NULL
  res$fits        <- prepared$fits
  res$pred_matrix <- prepared$pred_matrix
  res$prepared    <- prepared
  res$call        <- match.call()
  res$pooling     <- pooling
  res$W           <- stats::setNames(W, prepared$ids)
  res
}

#' @export
print.ltop <- function(x, digits = 4, ...) {
  cat("LTOP estimate\n")
  cat(sprintf("  calibration: %-15s first stage: %s   centred: %s\n",
              x$calibration, x$type, x$centred))
  if (identical(x$pooling, "arm")) cat("  first-stage pooling by treatment arm\n")
  if (identical(x$regularisation, "adaptive_ridge"))
    cat("  second-stage adaptive ridge towards zero\n")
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
    cat(sprintf("  (uncalibrated predictions used for %d failed regressions)\n", x$n_fallback))
  invisible(x)
}
