#' Fit one first-stage prediction model per cluster
#'
#' Fits a model of `outcome` on `covariates` separately within each cluster.
#'
#' @param df Individual-level data frame.
#' @param outcome Name of the outcome column.
#' @param group_ind Name of the cluster identifier column.
#' @param covariates Character vector of covariate column names.
#' @param type First-stage learner: `"lm"` (OLS) or `"xgboost"`.
#' @param xgb_params Optional named list of parameters passed to
#'   [xgboost::xgb.train()] (may include `nrounds`). Defaults depend on the
#'   cluster size: `max_depth = min(round(2 * 2^log10(n)), 30)`,
#'   `eta = 0.5 / max_depth`, `nrounds = round(n / 4)`.
#'
#' @return An object of class `ltop_first_stage`: a named list of fitted models,
#'   one per cluster in sorted cluster order, with attributes `type` and
#'   `covariates`.
#' @export
#' @examples
#' df <- data.frame(i = rep(1:4, each = 10), X = rnorm(40))
#' df$Y <- df$X + rnorm(40)
#' fits <- fit_first_stage(df, "Y", "i", "X")
#' length(fits)
fit_first_stage <- function(df, outcome, group_ind = "i", covariates = "X_it",
                            type = c("lm", "xgboost"), xgb_params = NULL) {
  type <- match.arg(type)
  .check_columns(df, c(outcome, group_ind, covariates))
  if (type == "xgboost") .require_xgboost()

  ids  <- .cluster_ids(df[[group_ind]])
  fits <- lapply(ids, function(g) {
    df_g <- df[df[[group_ind]] == g, , drop = FALSE]
    switch(type,
      lm      = lm(reformulate(covariates, response = outcome), data = df_g),
      xgboost = .fit_xgb(as.matrix(df_g[covariates]), df_g[[outcome]], xgb_params)
    )
  })
  names(fits) <- as.character(ids)
  structure(fits, type = type, covariates = covariates, class = "ltop_first_stage")
}

.fit_xgb <- function(X, y, params = NULL) {
  n         <- nrow(X)
  max_depth <- min(round(2 * 2^log10(n)), 30)
  params    <- params %||% list()
  nrounds   <- params$nrounds %||% round(n / 4)
  params$nrounds <- NULL
  defaults <- list(max_depth = max_depth, eta = 0.5 / max_depth,
                   nthread = 1, objective = "reg:squarederror")
  params <- utils::modifyList(defaults, params)
  dtrain <- xgboost::xgb.DMatrix(X, label = y)
  xgboost::xgb.train(params = params, data = dtrain, nrounds = nrounds, verbose = 0)
}

#' Predict from a single first-stage model
#'
#' @param f A fitted model, i.e. one element of a `ltop_first_stage` list.
#' @param newdata Data frame containing the covariate columns.
#' @param type `"lm"` or `"xgboost"`.
#' @param covariates Covariate names (used to select and order columns).
#'
#' @return Numeric vector of predictions, one per row of `newdata`.
#' @export
predict_first_stage <- function(f, newdata, type = c("lm", "xgboost"), covariates = NULL) {
  type <- match.arg(type)
  if (!is.null(covariates)) newdata <- newdata[, covariates, drop = FALSE]
  switch(type,
    lm      = unname(predict(f, newdata = as.data.frame(newdata))),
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
  ids   <- .cluster_ids(df[[group_ind]])
  ids_c <- as.character(ids)
  if (!setequal(names(fits), ids_c)) {
    stop("Names of `fits` do not match the cluster ids in `df`.", call. = FALSE)
  }
  N <- length(ids)
  pm <- matrix(NA_real_, N, N, dimnames = list(target = ids_c, model = ids_c))

  g <- df[[group_ind]]
  for (k in ids_c) {
    X_k <- df[g == ids[match(k, ids_c)], covariates, drop = FALSE]
    for (m in ids_c) {
      if (!include_own && k == m) next
      pm[k, m] <- mean(predict_first_stage(fits[[m]], X_k, type))
    }
  }
  pm
}