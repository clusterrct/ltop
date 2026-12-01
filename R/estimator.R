#' LTOP estimator from pre-computed first-stage objects
#'
#' Lower-level interface; most users should call [ltop()]. Loops over all
#' treated/control cluster pairs \eqn{(i, j)}, forms leave-two-out predictions
#' of each cluster's potential outcomes, optionally calibrates them on the
#' remaining clusters, and averages the adjusted pairwise differences.
#'
#' @inheritParams cross_prediction_matrix
#' @param pred_matrix Output of [cross_prediction_matrix()].
#' @param W Integer/logical vector of length `N` (clusters in sorted id order);
#'   1/`TRUE` for treated clusters.
#' @param outcome Name of the observed outcome column.
#' @param calibration One of
#'   * `"pooled"`: single pooled WLS slope on the treatment-weighted prediction
#'     (with a treatment dummy), weights \eqn{\omega_k = N_{1-W_k}/N_{W_k}};
#'   * `"armwise_single"`: arm-wise regression of \eqn{\bar Y_k} on its own
#'     potential-outcome prediction;
#'   * `"full"`: arm-wise regression on both potential-outcome predictions;
#'   * `"uncalibrated"`: weighted difference of predictions, no regression.
#' @param centre If `TRUE`, each model's predictions are shifted by its mean
#'   prediction over the pooled covariates of all clusters. Pair differences
#'   are unchanged; only the calibration regressors change.
#'
#' @return An object of class `ltop` (a list) with elements `tau_hat`,
#'   `tau_pairs`, `beta` (data frame of calibration coefficients per pair),
#'   `calibration`, `centred`, `type`, `N_1`, `N_0`, `n_fallback`.
#' @export
ltop_estimate <- function(df, pred_matrix, fits, W,
                          outcome = "Y_it", group_ind = "i",
                          covariates = attr(fits, "covariates"),
                          type = attr(fits, "type"),
                          calibration = c("pooled", "armwise_single", "full", "uncalibrated"),
                          centre = TRUE) {
  calibration <- match.arg(calibration)
  .check_columns(df, c(outcome, group_ind, covariates))

  ids   <- .cluster_ids(df[[group_ind]])
  ids_c <- as.character(ids)
  N     <- length(ids)
  if (!identical(dim(pred_matrix), c(N, N)) || !identical(rownames(pred_matrix), ids_c)) {
    stop("`pred_matrix` must be N x N with rownames equal to the sorted cluster ids.",
         call. = FALSE)
  }
  if (length(W) != N) stop("`W` must have one entry per cluster.", call. = FALSE)
  W <- as.integer(as.logical(W))
  treated_idx <- which(W == 1L)
  control_idx <- which(W == 0L)
  N_1 <- length(treated_idx); N_0 <- length(control_idx)
  if (N_1 < 2 || N_0 < 2) {
    stop("LTOP requires at least 2 treated and 2 control clusters.", call. = FALSE)
  }
  w_1 <- N_0 / N
  w_0 <- N_1 / N

  # Cluster means of the observed outcome, in canonical order
  g     <- df[[group_ind]]
  y     <- df[[outcome]]
  bar_Y <- vapply(ids, function(k) mean(y[g == k]), numeric(1))

  # ---- Centring ---------------------------------------------------------------
  if (centre) {
    X_all <- df[, covariates, drop = FALSE]
    c_k <- vapply(ids_c, function(m) {
      mean(predict_first_stage(fits[[m]], X_all, type))
    }, numeric(1))
    pred_matrix <- sweep(pred_matrix, 2, c_k, "-")   # column m = model m
  }

  # ---- Storage ----------------------------------------------------------------
  n_pairs   <- N_1 * N_0
  tau_pairs <- numeric(n_pairs)
  beta_mat  <- matrix(NA_real_, n_pairs, 5,
                      dimnames = list(NULL, c("beta_1_1", "beta_1_0", "beta_0_1",
                                              "beta_0_0", "beta_pooled")))
  n_fallback <- 0L
  idx <- 1L

  # ---- Loop over treated/control pairs ---------------------------------------
  for (i in treated_idx) {
    for (j in control_idx) {
      tr_models <- setdiff(treated_idx, c(i, j))
      co_models <- setdiff(control_idx, c(i, j))

      Y_hat_i_1 <- mean(pred_matrix[i, tr_models], na.rm = TRUE)
      Y_hat_i_0 <- mean(pred_matrix[i, co_models], na.rm = TRUE)
      Y_hat_j_1 <- mean(pred_matrix[j, tr_models], na.rm = TRUE)
      Y_hat_j_0 <- mean(pred_matrix[j, co_models], na.rm = TRUE)
      d_1 <- Y_hat_i_1 - Y_hat_j_1
      d_0 <- Y_hat_i_0 - Y_hat_j_0

      if (calibration == "uncalibrated") {
        phi_ij <- w_1 * d_1 + w_0 * d_0

      } else {
        # Calibration sample: clusters k not in {i, j}, leave-three-out predictions
        k_set <- setdiff(seq_len(N), c(i, j))
        n_k   <- length(k_set)
        Y_tilde_1 <- Y_tilde_0 <- numeric(n_k)
        for (r in seq_len(n_k)) {
          k <- k_set[r]
          Y_tilde_1[r] <- mean(pred_matrix[k, setdiff(tr_models, k)], na.rm = TRUE)
          Y_tilde_0[r] <- mean(pred_matrix[k, setdiff(co_models, k)], na.rm = TRUE)
        }
        W_k     <- W[k_set]
        bar_Y_k <- bar_Y[k_set]
        tm <- W_k == 1L
        cm <- W_k == 0L

        if (calibration == "full") {
          b1 <- if (sum(tm) >= 3) .ols_coef(cbind(1, Y_tilde_1[tm], Y_tilde_0[tm]), bar_Y_k[tm])
          b0 <- if (sum(cm) >= 3) .ols_coef(cbind(1, Y_tilde_0[cm], Y_tilde_1[cm]), bar_Y_k[cm])
          if (is.null(b1)) { b1 <- c(NA, 1, 0); n_fallback <- n_fallback + 1L }
          if (is.null(b0)) { b0 <- c(NA, 1, 0); n_fallback <- n_fallback + 1L }
          beta_1_1 <- b1[2]; beta_1_0 <- b1[3]
          beta_0_0 <- b0[2]; beta_0_1 <- b0[3]
          phi_ij <- (w_1 * beta_1_1 + w_0 * beta_0_1) * d_1 +
                    (w_0 * beta_0_0 + w_1 * beta_1_0) * d_0
          beta_mat[idx, 1:4] <- c(beta_1_1, beta_1_0, beta_0_1, beta_0_0)

        } else if (calibration == "armwise_single") {
          b1 <- if (sum(tm) >= 2) .ols_coef(cbind(1, Y_tilde_1[tm]), bar_Y_k[tm])
          b0 <- if (sum(cm) >= 2) .ols_coef(cbind(1, Y_tilde_0[cm]), bar_Y_k[cm])
          if (is.null(b1)) { b1 <- c(NA, 1); n_fallback <- n_fallback + 1L }
          if (is.null(b0)) { b0 <- c(NA, 1); n_fallback <- n_fallback + 1L }
          beta_1_1 <- b1[2]; beta_0_0 <- b0[2]
          phi_ij <- w_1 * beta_1_1 * d_1 + w_0 * beta_0_0 * d_0
          beta_mat[idx, 1:4] <- c(beta_1_1, 0, 0, beta_0_0)

        } else { # pooled
          Y_tilde_w <- w_1 * Y_tilde_1 + w_0 * Y_tilde_0
          omega     <- ifelse(W_k == 1L, N_0 / N_1, N_1 / N_0)
          sw        <- sqrt(omega)
          b <- if (n_k >= 3 && any(tm) && any(cm)) {
            .ols_coef(cbind(1, W_k, Y_tilde_w) * sw, bar_Y_k * sw)
          }
          if (is.null(b)) { b <- c(NA, NA, 0); n_fallback <- n_fallback + 1L }
          beta_hat <- b[3]
          phi_ij <- beta_hat * ((w_1 * Y_hat_i_1 + w_0 * Y_hat_i_0) -
                                (w_1 * Y_hat_j_1 + w_0 * Y_hat_j_0))
          beta_mat[idx, "beta_pooled"] <- beta_hat
        }
      }

      tau_pairs[idx] <- bar_Y[i] - bar_Y[j] - phi_ij
      idx <- idx + 1L
    }
  }

  if (n_fallback > 0L) {
    warning(n_fallback, " calibration regression(s) could not be estimated ",
            "(too few clusters or rank deficiency); default coefficients were used.",
            call. = FALSE)
  }

  structure(list(
    tau_hat     = mean(tau_pairs),
    tau_pairs   = tau_pairs,
    beta        = as.data.frame(beta_mat),
    calibration = calibration,
    centred     = centre,
    type        = type,
    N_1         = N_1,
    N_0         = N_0,
    n_fallback  = n_fallback
  ), class = "ltop")
}