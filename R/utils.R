`%||%` <- function(a, b) if (is.null(a)) b else a

.check_columns <- function(df, cols) {
  if (!is.data.frame(df)) stop("`df` must be a data frame.", call. = FALSE)
  miss <- setdiff(cols, names(df))
  if (length(miss)) {
    stop("Column(s) not found in `df`: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

# Canonical cluster ordering used everywhere in the package
.cluster_ids <- function(g) {
  if (anyNA(g)) stop("Cluster identifier contains missing values.", call. = FALSE)
  sort(unique(g))
}

.require_xgboost <- function() {
  if (!requireNamespace("xgboost", quietly = TRUE)) {
    stop("Package 'xgboost' is required for type = \"xgboost\". ",
         "Install it with install.packages(\"xgboost\").", call. = FALSE)
  }
}

# OLS coefficients with a rank check; returns NULL if the fit is not full rank
.ols_coef <- function(X, y) {
  fit <- .lm.fit(X, y)
  if (fit$rank < ncol(X) || any(!is.finite(fit$coefficients))) return(NULL)
  fit$coefficients
}

#' Aggregate individual-level data to cluster level
#'
#' Computes cluster means of two outcome columns (typically the two potential
#' outcomes in a simulation) and of each covariate.
#'
#' @param df Individual-level data frame.
#' @param group_ind Name of the cluster identifier column.
#' @param y1,y0 Names of the outcome columns to average.
#' @param covars Character vector of covariate column names.
#'
#' @return A data frame with one row per cluster, sorted by cluster id, with
#'   columns `<group_ind>`, `Y1_i`, `Y0_i` and `<covar>_mean` for each covariate.
#' @export
#' @examples
#' df <- data.frame(i = rep(1:3, each = 4), Y1 = rnorm(12), Y0 = rnorm(12), X = rnorm(12))
#' prepare_cluster_data(df, "i", "Y1", "Y0", "X")
prepare_cluster_data <- function(df, group_ind = "i", y1 = "Y_it_1", y0 = "Y_it_0",
                                 covars = "X_it") {
  .check_columns(df, c(group_ind, y1, y0, covars))
  out <- aggregate(df[c(y1, y0, covars)], by = list(df[[group_ind]]), FUN = mean)
  names(out) <- c(group_ind, "Y1_i", "Y0_i", paste0(covars, "_mean"))
  out
}