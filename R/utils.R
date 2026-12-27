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

# Splitting on integer positions preserves numeric ID order (e.g. 2 before 10).
.cluster_rows <- function(groups, ids) {
  rows <- split(seq_along(groups), match(groups, ids))
  names(rows) <- as.character(ids)
  rows
}

.require_xgboost <- function() {
  if (!requireNamespace("xgboost", quietly = TRUE)) {
    stop("Package 'xgboost' is required for type = \"xgboost\". ",
         "Install it with install.packages(\"xgboost\").", call. = FALSE)
  }
}

.check_regularisation <- function(calibration, regularisation) {
  if (regularisation == "adaptive_ridge" &&
      !calibration %in% c("pooled", "armwise_single")) {
    stop("Adaptive ridge requires 'pooled' or 'armwise_single' calibration.",
         call. = FALSE)
  }
}

# A single prediction slope is always the final column. Preweighting gives
# the same QR fit and residual sum of squares for OLS and WLS.
.calibration_coef <- function(X, y, weights = NULL, ridge = FALSE) {
  p <- ncol(X)
  # An arm of two can leave no model for a leave-three-out prediction.
  if (nrow(X) < p || (ridge && nrow(X) == p) || anyNA(X)) return(NULL)
  if (!is.null(weights)) {
    sw <- sqrt(weights)
    X <- X * sw
    y <- y * sw
  }
  fit <- .lm.fit(X, y)
  b <- fit$coefficients
  if (fit$rank < p || any(!is.finite(b))) return(NULL)
  if (ridge && b[p] != 0) {
    # |R_pp| is the norm of the prediction after projecting out the
    # nuisance columns. Use 1 / (1 + (se / b)^2) to avoid squaring a
    # large t statistic. A nonzero slope with zero SE is unchanged.
    sigma <- sqrt(sum(fit$residuals^2) / (nrow(X) - p))
    se <- sigma / abs(fit$qr[p, p])
    if (!is.finite(se)) return(NULL)
    b[p] <- b[p] / (1 + (se / b[p])^2)
  }
  b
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
