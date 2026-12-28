#' Fit one first-stage prediction model per cluster
#'
#' Fits a model of `outcome` on `covariates` separately within each cluster.
#' For arm pooling, use [ltop()] or [ltop_prepare()] with `pooling = "arm"`.
#'
#' @param df Individual-level data frame.
#' @param outcome Name of the outcome column.
#' @param group_ind Name of the cluster identifier column.
#' @param covariates Character vector of covariate column names.
#' @param type First-stage learner. Choose `"lm"` (OLS), `"xgboost"` or
#'   `"ridge"` (ridge regression with generalised cross-validation).
#'   Ridge uses finite numeric or logical covariates, standardised separately
#'   within each training set. The intercept is unpenalised. Constant covariates
#'   receive zero slopes.
#' @param xgb_params Optional named list of XGBoost parameters. Each fit
#'   uses up to five folds to choose `max_depth`, `eta` and
#'   `nrounds`. Supplying any of these fixes its value and leaves the rest
#'   to cross-validation. Supplying all three skips tuning. See
#'   [fit_first_stage()] for the grid and small-cluster behaviour.
#'
#' @return An object of class `ltop_first_stage`: a named list of fitted models,
#'   one per cluster in sorted cluster order, with attributes `type` and
#'   `covariates`. Each ridge fit stores its `intercept` and named
#'   `coefficients` on the original covariate scale, the selected `lambda`
#'   and effective degrees of freedom `edf` including the intercept.
#'   A cluster with one observation, constant outcomes or no varying
#'   covariates predicts its mean outcome and has `lambda = NA`.
#'   For XGBoost, `attr(fits, "tuning")` contains the selected parameters,
#'   fold count and mean validation RMSE by cluster. The row names are
#'   cluster IDs. If tuning is skipped, `nfold` is zero and `cv_rmse` is `NA`.
#' @details
#' For XGBoost, each cluster uses the same shuffled folds for every
#' combination of depths 2, 3 and 4 and learning rates 0.05 and 0.10.
#' [xgboost::xgb.cv()] evaluates up to 200 rounds, stopping after 10 rounds
#' without improvement. The combination and round with the lowest mean
#' validation RMSE are refitted on the entire cluster. A fixed `nrounds`
#' is scored at that round without early stopping. Folds use a local seed
#' (46824 by default) and never include observations from other clusters.
#' Clusters with two to four observations use one fold per observation.
#' Singletons skip tuning and use one round unless specified otherwise.
#'
#' For ridge, each cluster selects its own penalty using only its observations.
#' The objective is mean squared error plus \eqn{\lambda \|\beta\|^2}
#' on the standardised predictors. Generalised cross-validation minimises
#' \eqn{(RSS/n)/(1 - edf/n)^2} over 101 log-spaced penalties from
#' \eqn{10^{-5}} to \eqn{10^5}. The first stage is independent of the
#' second-stage `regularisation` argument to [ltop()].
#' @export
#' @examples
#' df <- data.frame(i = rep(1:4, each = 10), X = rnorm(40))
#' df$Y <- df$X + rnorm(40)
#' fits <- fit_first_stage(df, "Y", "i", "X")
#' length(fits)
fit_first_stage <- function(df, outcome, group_ind = "i", covariates = "X_it",
                            type = c("lm", "xgboost", "ridge"), xgb_params = NULL) {
  type <- match.arg(type)
  .check_columns(df, c(outcome, group_ind, covariates))
  if (type == "xgboost") .require_xgboost()

  ids  <- .cluster_ids(df[[group_ind]])
  fits <- lapply(ids, function(g) {
    df_g <- df[df[[group_ind]] == g, , drop = FALSE]
    switch(type,
      lm      = lm(reformulate(covariates, response = outcome), data = df_g),
      ridge   = .fit_ridge(df_g[covariates], df_g[[outcome]]),
      # Restart the local RNG for each cluster, independent of fitting order.
      xgboost = withr::with_seed(xgb_params[["seed"]] %||% 46824L,
        .fit_xgb(as.matrix(df_g[covariates]), df_g[[outcome]], xgb_params))
    )
  })
  names(fits) <- as.character(ids)
  if (type == "xgboost") {
    tuning <- do.call(rbind, lapply(fits, `[[`, "tuning"))
    fits <- lapply(fits, `[[`, "model")
    attr(fits, "tuning") <- tuning
  }
  structure(fits, type = type, covariates = covariates, class = "ltop_first_stage")
}

#' Predict from a single first-stage model
#'
#' @param f A fitted model, i.e. one element of a `ltop_first_stage` list.
#' @param newdata Data frame containing the covariate columns.
#' @param type `"lm"`, `"xgboost"` or `"ridge"`.
#' @param covariates Covariate names (used to select and order columns).
#'
#' @return Numeric vector of predictions, one per row of `newdata`.
#' @export
predict_first_stage <- function(f, newdata, type = c("lm", "xgboost", "ridge"), covariates = NULL) {
  type <- match.arg(type)
  if (!is.null(covariates)) newdata <- newdata[, covariates, drop = FALSE]
  switch(type,
    lm      = unname(predict(f, newdata = as.data.frame(newdata))),
    ridge   = .predict_ridge(f, newdata),
    xgboost = predict(f, xgboost::xgb.DMatrix(as.matrix(newdata)))
  )
}

#' Cross-cluster prediction matrix
#'
#' Entry `[k, m]` is the mean predicted outcome for individuals in cluster `k`
#' using the model fitted on cluster `m`. The diagonal (own-cluster prediction)
#' is left `NA` unless `include_own = TRUE`; the LTOP estimator relies on the
#' `NA`s to exclude own-cluster predictions.
#'
#' @inheritParams fit_first_stage
#' @param fits Output of [fit_first_stage()].
#' @param include_own Fill the diagonal?
#'
#' @return An `N x N` numeric matrix with cluster ids as dimnames.
#' @export
cross_prediction_matrix <- function(df, fits, group_ind = "i",
                                    covariates = attr(fits, "covariates"),
                                    type = attr(fits, "type"),
                                    include_own = FALSE) {
  .check_columns(df, c(group_ind, covariates))
  groups <- df[[group_ind]]
  ids <- .cluster_ids(groups)
  rows <- .cluster_rows(groups, ids)
  .prediction_summary(df, fits, rows, covariates, type, include_own)$matrix
}

# Predict once per model. The centring mean includes the training cluster
# and weights each individual equally, even when cluster sizes differ.
.prediction_summary <- function(df, fits, rows, covariates, type,
                                include_own = FALSE, build_matrix = TRUE) {
  ids <- names(rows)
  if (length(fits) != length(ids) || !setequal(names(fits), ids)) {
    stop("Names of `fits` do not match the cluster ids in `df`.", call. = FALSE)
  }
  X <- df[, covariates, drop = FALSE]
  if (type == "ridge") X <- as.matrix(X)
  pm <- NULL
  if (build_matrix) {
    pm <- matrix(NA_real_, length(ids), length(ids),
                 dimnames = list(target = ids, model = ids))
  }
  centres <- numeric(length(ids))
  names(centres) <- ids
  for (m in ids) {
    p <- predict_first_stage(fits[[m]], X, type)
    centres[m] <- mean(p)
    if (build_matrix) {
      pm[, m] <- vapply(rows, function(ii) mean(p[ii]), numeric(1))
    }
  }
  if (build_matrix && !include_own) diag(pm) <- NA_real_
  list(matrix = pm, centres = centres)
}
