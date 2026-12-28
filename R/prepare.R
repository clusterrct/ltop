#' Prepare LTOP for repeated treatment assignments
#'
#' Compute the quantities that stay fixed under reassignment.
#' Reuse this object across assignments and calibration
#' methods with [ltop_estimate()]. Prepare again when the observations,
#' outcome, covariates, cluster membership, strata or learner change.
#' For randomisation inference, keep treatment out of the covariates.
#'
#' @inheritParams fit_first_stage
#' @inheritParams ltop_estimate
#' @param fits Optional fitted models from [fit_first_stage()].
#' @param pred_matrix Optional uncentred matrix from [cross_prediction_matrix()].
#' @return An `ltop_prepared` object with sorted character cluster keys `ids`,
#'   cluster outcome means `bar_Y`, `pooling`, `type`, `centre`, `stratified`,
#'   stratum indices `s_id` and labels `s_levels`. With `pooling = "none"`
#'   it stores first-stage `fits`, the uncentred `pred_matrix`, model means
#'   `c_k` (when centred) and `pair_predictions` with the diagonal excluded.
#'   With `pooling = "arm"` it stores cluster summaries for linear models
#'   or individual data for XGBoost in `arm_data`. Fits depend on `W`
#'   and are computed by [ltop_estimate()].
#' @export
#' @examples
#' set.seed(1)
#' df <- data.frame(i = rep(1:8, each = 20), X = rnorm(160), Y = rnorm(160))
#' prep <- ltop_prepare(df, "Y", "i", "X")
#' W <- rep(0:1, 4)
#' ltop_estimate(prep, W = W)
#' ltop_estimate(prep, W = 1 - W, calibration = "armwise_single")
ltop_prepare <- function(df, outcome, group_ind = "i", covariates = "X_it",
                         type = c("lm", "xgboost", "ridge"), centre = TRUE,
                         xgb_params = NULL, fits = NULL, pred_matrix = NULL,
                         stratified = FALSE, strat_ind = "s",
                         pooling = c("none", "arm")) {
  pooling <- match.arg(pooling)
  if (pooling == "arm" && (!is.null(fits) || !is.null(pred_matrix))) {
    stop("Per-cluster `fits` and `pred_matrix` cannot be used with pooling = \"arm\".",
         call. = FALSE)
  }
  if (stratified && !isTRUE(centre)) {
    stop("`stratified = TRUE` requires `centre = TRUE`.", call. = FALSE)
  }
  if (!is.null(fits)) {
    if (missing(covariates)) covariates <- attr(fits, "covariates")
    if (!is.null(attr(fits, "type"))) type <- attr(fits, "type")
  }
  type <- match.arg(type)
  .check_columns(df, c(outcome, group_ind, covariates))
  groups <- df[[group_ind]]
  rows <- .cluster_rows(groups, .cluster_ids(groups))
  ids <- names(rows)
  N <- length(ids)
  y <- df[[outcome]]
  bar_Y <- vapply(rows, function(ii) mean(y[ii]), numeric(1))

  s_id <- s_levels <- NULL
  if (stratified) {
    .check_columns(df, strat_ind)
    s_row <- as.character(df[[strat_ind]])
    if (anyNA(s_row)) stop("Stratum labels must not be missing.", call. = FALSE)
    s_cluster <- vapply(ids, function(k) {
      label <- unique(s_row[rows[[k]]])
      if (length(label) != 1L) {
        stop("Cluster ", k, " must belong to exactly one stratum.", call. = FALSE)
      }
      label
    }, character(1))
    s_levels <- unique(s_cluster)
    s_id <- match(s_cluster, s_levels)
  }

  if (pooling == "arm") {
    arm_data <- .prepare_arm(df, rows, outcome, covariates, type, xgb_params)
    return(structure(list(ids = ids, bar_Y = bar_Y, arm_data = arm_data,
                          type = type, centre = centre, stratified = stratified,
                          s_id = s_id, s_levels = s_levels, pooling = pooling),
                     class = "ltop_prepared"))
  }

  if (!is.null(pred_matrix) &&
      (!identical(dim(pred_matrix), c(N, N)) || !identical(rownames(pred_matrix), ids) ||
       (!is.null(colnames(pred_matrix)) && !identical(colnames(pred_matrix), ids)))) {
    stop("`pred_matrix` must be N x N in sorted cluster-ID order.", call. = FALSE)
  }
  if (is.null(fits) && (is.null(pred_matrix) || centre)) {
    fits <- fit_first_stage(df, outcome, group_ind, covariates, type, xgb_params)
  } else if (!is.null(fits) && length(fits) != N) {
    stop("`fits` must have one model per cluster (", N, ").", call. = FALSE)
  }

  c_k <- NULL
  if (is.null(pred_matrix) || centre) {
    predictions <- .prediction_summary(df, fits, rows, covariates, type,
                                       build_matrix = is.null(pred_matrix))
    if (is.null(pred_matrix)) pred_matrix <- predictions$matrix
    if (centre) c_k <- predictions$centres
  }
  # Keep the raw matrix reusable by ltop(), even if it contains own predictions.
  pair_predictions <- if (centre) sweep(pred_matrix, 2L, c_k, "-") else pred_matrix
  diag(pair_predictions) <- NA_real_
  if (stratified &&
      (any(!is.finite(bar_Y)) ||
       any(!is.finite(pair_predictions[row(pair_predictions) != col(pair_predictions)])))) {
    stop("Stratified LTOP requires finite cluster outcome means and ",
         "finite off-diagonal cross-predictions.", call. = FALSE)
  }

  structure(list(ids = ids, bar_Y = bar_Y, fits = fits, pred_matrix = pred_matrix,
                 c_k = c_k, pair_predictions = pair_predictions, type = type,
                 centre = centre, stratified = stratified, s_id = s_id, s_levels = s_levels,
                 pooling = pooling),
            class = "ltop_prepared")
}
