#' LTOP estimator from pre-computed first-stage objects
#'
#' Lower-level interface; most users should call [ltop()]. Forms leave-two-out
#' predictions for treated/control cluster pairs, optionally calibrates them
#' on the remaining clusters, and averages the adjusted pairwise differences.
#'
#' With an [ltop_prepare()] object, pass just the object, `W` and optionally
#' `calibration` and `regularisation`. Pooling, centring and stratification
#' are fixed during preparation. An arm-pooled or adaptive ridge fit
#' remembers its calibration and regularisation defaults for reassignment.
#'
#' @inheritParams cross_prediction_matrix
#' @param df Individual-level data frame or the result of [ltop_prepare()].
#' @param pred_matrix Output of [cross_prediction_matrix()].
#' @param pooling First-stage training rule, independent of `calibration`.
#'   `"none"` (default) averages predictions from separate cluster models.
#'   `"arm"` fits one model per arm on all remaining individuals, giving
#'   each row equal weight. Each pair is excluded from fitting and tuning.
#'   Calibration predictions also exclude the target cluster. Models pool
#'   across strata. For arm pooling, omit `fits` and `pred_matrix` and use
#'   only pre-treatment covariates. Ridge standardises and selects its
#'   penalty separately for each training set. XGBoost keeps clusters
#'   together in validation folds when at least two training clusters
#'   remain and uses the usual within-cluster rule otherwise.
#' @param W Numeric or logical vector with one non-missing 0/1 treatment
#'   indicator per cluster. Named vectors are matched by cluster ID. Supply
#'   unnamed vectors in sorted cluster-ID order (`prepared$ids`).
#' @param outcome Name of the observed outcome column.
#' @param calibration One of:
#'   * `"pooled"`: a single weighted regression on the treatment-weighted
#'     prediction and a treatment indicator. The unstratified weights are
#'     \eqn{\omega_k = N_{1-W_k}/N_{W_k}}.
#'   * `"armwise_single"`: a separate regression in each treatment arm using
#'     that arm's potential-outcome prediction.
#'   * `"full"`: a separate regression in each treatment arm using both
#'     potential-outcome predictions.
#'   * `"uncalibrated"`: a weighted prediction difference, with no regression.
#'
#'   If a calibration regression cannot be estimated, its prediction is
#'   used uncalibrated. The pooled slope defaults to 1. In a separate arm
#'   regression, the own-arm slope defaults to 1 and the other-arm slope
#'   to 0. The other arm keeps its fitted coefficients if estimable.
#'
#'   All four modes support stratification. When stratified, calibration
#'   regressions pool observations across strata, include stratum intercepts,
#'   and weight each cluster by the inverse squared proportion assigned to its
#'   treatment arm in its stratum. Pair adjustments use the treatment
#'   proportions of the pair's stratum.
#' @param centre If `TRUE`, subtract each model's mean prediction over the
#'   pooled covariates of all clusters. This leaves prediction differences
#'   unchanged but can change the fitted calibration slopes. Required when
#'   `stratified = TRUE`.
#' @param stratified If `TRUE`, form pairs only within strata and weight each
#'   stratum's mean adjusted contrast by its share of all clusters. The
#'   prediction model pool is not restricted to the pair's stratum.
#' @param strat_ind Name of the stratum column, used only when `stratified`
#'   is `TRUE`. Each cluster must belong to exactly one stratum, and each
#'   stratum must contain both a treated and a control cluster.
#'
#' @param prepared An [ltop_prepare()] object supplied by name instead of `df`.
#' @param regularisation Second-stage regularisation. The default `"none"`
#'   leaves the calibration slopes unchanged. For `"pooled"` or
#'   `"armwise_single"`, `"adaptive_ridge"` multiplies each fitted prediction
#'   slope by \eqn{t^2/(1+t^2)}, using its usual OLS or WLS t statistic
#'   after leaving out the pair. The factor is computed separately by arm
#'   for `"armwise_single"`. Only the prediction slope is shrunk, towards
#'   zero (difference in means). An unidentified slope or a lack of residual
#'   degrees of freedom triggers the uncalibrated fallback. An estimated
#'   zero slope stays zero. A nonzero slope with zero standard error is unchanged.
#' @return An object of class `ltop` with elements `tau_hat`, `tau_pairs`,
#'   `beta` (coefficients used after any shrinkage), `calibration`,
#'   `regularisation`, `centred`, `pooling`,
#'   `type`, `N_1`, `N_0`, and `n_fallback` (the number of regressions that
#'   used uncalibrated predictions). Stratified fits also include
#'   `stratified`, `pair_stratum`, and `pair_weight`. The latter two are
#'   in the same order as `tau_pairs`.
#' @export
ltop_estimate <- function(df, pred_matrix = NULL, fits = NULL, W,
                          outcome = "Y_it", group_ind = "i",
                          covariates = attr(fits, "covariates"),
                          type = attr(fits, "type"),
                          calibration = c("pooled", "armwise_single", "full", "uncalibrated"),
                          centre = TRUE, stratified = FALSE, strat_ind = "s",
                          prepared = NULL, regularisation = c("none", "adaptive_ridge"),
                          pooling = c("none", "arm")) {
  if (!missing(df) && inherits(df, "ltop_prepared")) {
    if (!is.null(prepared)) stop("Supply only one prepared object.", call. = FALSE)
    prepared <- df
  }
  if (is.null(prepared)) {
    # Preserve the original data-frame interface and its positional arguments.
    pooling <- match.arg(pooling)
    if (is.null(fits)) {
      if (missing(type)) type <- "lm"
      if (missing(covariates)) covariates <- "X_it"
    }
    prepared <- ltop_prepare(df, outcome, group_ind, covariates, type = type,
                             centre = centre, fits = fits, pred_matrix = pred_matrix,
                             stratified = stratified, strat_ind = strat_ind, pooling = pooling)
  } else {
    if (!inherits(prepared, "ltop_prepared")) {
      stop("`prepared` must be an ltop_prepare() result.", call. = FALSE)
    }
    # Objects prepared before the pooling option always use cluster models.
    saved_pooling <- prepared$pooling %||% "none"
    if (!missing(pooling) && match.arg(pooling) != saved_pooling) {
      stop("To change `pooling`, call ltop_prepare() again.", call. = FALSE)
    }
    pooling <- saved_pooling
    if ((!missing(df) && !inherits(df, "ltop_prepared")) ||
        !missing(pred_matrix) || !missing(fits) || !missing(outcome) ||
        !missing(group_ind) || !missing(covariates) || !missing(type) ||
        !missing(centre) || !missing(stratified) || !missing(strat_ind)) {
      stop("With a prepared object, supply only `W`, `calibration` and `regularisation`.",
           call. = FALSE)
    }
  }

  if (missing(calibration)) calibration <- prepared$calibration %||% "pooled"
  if (missing(regularisation)) regularisation <- prepared$regularisation %||% "none"
  calibration <- match.arg(calibration)
  regularisation <- match.arg(regularisation)
  .check_regularisation(calibration, regularisation)
  ridge <- regularisation == "adaptive_ridge"
  # A failed calibration retains the first-stage prediction, even with ridge.
  fallback_slope <- 1

  N <- length(prepared$ids)
  bar_Y <- prepared$bar_Y
  stratified <- prepared$stratified
  if (length(W) != N) stop("`W` must have one entry per cluster.", call. = FALSE)
  if (!is.null(names(W))) {
    idx <- match(prepared$ids, names(W))
    if (anyNA(idx)) stop("Names of `W` must match the cluster IDs.", call. = FALSE)
    W <- W[idx]
  }
  if (is.factor(W)) W <- as.character(W)
  if (anyNA(W) || !all(W %in% c(0, 1))) {
    stop("`W` must contain only non-missing 0/1 indicators.", call. = FALSE)
  }
  W <- as.integer(W)
  treated_idx <- which(W == 1L)
  control_idx <- which(W == 0L)
  N_1 <- length(treated_idx); N_0 <- length(control_idx)
  if (N_1 < 2 || N_0 < 2) {
    stop("LTOP requires at least 2 treated and 2 control clusters.", call. = FALSE)
  }
  w_1 <- N_0 / N
  w_0 <- N_1 / N

  # Arm counts, weights and pairs depend on the current assignment.
  if (stratified) {
    if (calibration != "uncalibrated" && (N_1 < 3L || N_0 < 3L)) {
      stop("Stratified calibration requires at least 3 clusters per arm ",
           "overall to form leave-three-out predictions.", call. = FALSE)
    }

    s_id <- prepared$s_id
    s_levels <- prepared$s_levels
    S <- length(s_levels)
    N1s <- tabulate(s_id[treated_idx], nbins = S)
    N0s <- tabulate(s_id[control_idx], nbins = S)
    Ns <- N1s + N0s

    if (any(N1s == 0L | N0s == 0L)) {
      stop("Every stratum must contain both a treated and a control cluster.",
           call. = FALSE)
    }

    # Use counts from the original assignment, not the leave-out sample.
    w1_cluster <- N0s[s_id] / Ns[s_id]
    w0_cluster <- N1s[s_id] / Ns[s_id]
    N_own <- ifelse(W == 1L, N1s[s_id], N0s[s_id])
    omega_cluster <- (Ns[s_id] / N_own)^2

    controls_by_stratum <- split(control_idx, s_id[control_idx])
    n_pairs <- sum(N1s * N0s)
    pair_stratum <- character(n_pairs)
    pair_weight <- numeric(n_pairs)
  } else {
    n_pairs <- N_1 * N_0
  }

  by_arm <- pooling == "arm"
  pred_matrix <- if (by_arm) {
    .arm_predictions(prepared, treated_idx, control_idx, calibration != "uncalibrated")
  } else {
    prepared$pair_predictions
  }

  # ---- Storage ----------------------------------------------------------------
  tau_pairs <- numeric(n_pairs)
  beta_mat  <- matrix(NA_real_, n_pairs, 5,
                      dimnames = list(NULL, c("beta_1_1", "beta_1_0", "beta_0_1",
                                              "beta_0_0", "beta_pooled")))
  n_fallback <- 0L
  idx <- 1L
  all_idx <- seq_len(N)

  # ---- Loop over treated/control pairs ---------------------------------------
  for (i in treated_idx) {
    j_set <- if (stratified) {
      controls_by_stratum[[as.character(s_id[i])]]
    } else {
      control_idx
    }

    for (j in j_set) {
      held_out <- c(i, j)

      if (by_arm) {
        # Column h uses h's arm, leaving h and the target row out.
        Y_hat_i_1 <- pred_matrix[i, i]
        Y_hat_i_0 <- pred_matrix[i, j]
        Y_hat_j_1 <- pred_matrix[j, i]
        Y_hat_j_0 <- pred_matrix[j, j]
      } else {
        tr_models <- treated_idx[treated_idx != i]
        co_models <- control_idx[control_idx != j]
        Y_hat_i_1 <- mean(pred_matrix[i, tr_models], na.rm = TRUE)
        Y_hat_i_0 <- mean(pred_matrix[i, co_models], na.rm = TRUE)
        Y_hat_j_1 <- mean(pred_matrix[j, tr_models], na.rm = TRUE)
        Y_hat_j_0 <- mean(pred_matrix[j, co_models], na.rm = TRUE)
      }
      d_1 <- Y_hat_i_1 - Y_hat_j_1
      d_0 <- Y_hat_i_0 - Y_hat_j_0

      pair_w1 <- if (stratified) w1_cluster[i] else w_1
      pair_w0 <- if (stratified) w0_cluster[i] else w_0

      if (calibration == "uncalibrated") {
        phi_ij <- pair_w1 * d_1 + pair_w0 * d_0
      } else {
        k_set <- all_idx[-held_out]
        if (by_arm) {
          Y_tilde_1 <- pred_matrix[k_set, i]
          Y_tilde_0 <- pred_matrix[k_set, j]
        } else {
          # The diagonal is NA, so rowMeans also excludes k's own model.
          Y_tilde_1 <- rowMeans(pred_matrix[k_set, tr_models, drop = FALSE], na.rm = TRUE)
          Y_tilde_0 <- rowMeans(pred_matrix[k_set, co_models, drop = FALSE], na.rm = TRUE)
        }

        W_k <- W[k_set]
        bar_Y_k <- bar_Y[k_set]
        tm <- W_k == 1L
        cm <- W_k == 0L

        if (stratified && calibration == "pooled") {
          z <- w1_cluster[k_set] * Y_tilde_1 +
               w0_cluster[k_set] * Y_tilde_0

          # One indicator per represented stratum; no extra intercept.
          # A two-cluster stratum disappears if its only pair is held out.
          s_k <- s_id[k_set]
          fe <- outer(s_k, sort(unique(s_k)), FUN = "==") * 1
          X <- cbind(fe, treatment = W_k, prediction = z)

          b <- .calibration_coef(X, bar_Y_k, weights = omega_cluster[k_set], ridge = ridge)
          if (is.null(b)) {
            beta_hat <- fallback_slope
            n_fallback <- n_fallback + 1L
          } else {
            beta_hat <- b[ncol(X)]
          }

          phi_ij <- beta_hat * (w1_cluster[i] * d_1 + w0_cluster[i] * d_0)
          beta_mat[idx, "beta_pooled"] <- beta_hat
        } else if (stratified && calibration %in% c("armwise_single", "full")) {
          use_both <- calibration == "full"

          fit_arm <- function(in_arm, own_pred, other_pred) {
            # One intercept per stratum represented in this arm's
            # calibration sample, with no additional global intercept.
            s_arm <- s_id[k_set[in_arm]]
            fe <- outer(s_arm, sort(unique(s_arm)), FUN = "==") * 1

            X <- cbind(fe, own = own_pred[in_arm])
            if (use_both) {
              X <- cbind(X, other = other_pred[in_arm])
            }
            b <- .calibration_coef(X, bar_Y_k[in_arm],
                                   weights = omega_cluster[k_set[in_arm]], ridge = ridge)
            if (is.null(b)) return(NULL)
            c(own = b[ncol(fe) + 1L], other = if (use_both) b[ncol(X)] else 0)
          }

          b1 <- fit_arm(tm, Y_tilde_1, Y_tilde_0)
          b0 <- fit_arm(cm, Y_tilde_0, Y_tilde_1)

          # Retain the fitted coefficients in any estimable arm.
          if (is.null(b1)) {
            b1 <- c(own = fallback_slope, other = 0)
            n_fallback <- n_fallback + 1L
          }
          if (is.null(b0)) {
            b0 <- c(own = fallback_slope, other = 0)
            n_fallback <- n_fallback + 1L
          }

          beta_1_1 <- b1[["own"]]
          beta_1_0 <- b1[["other"]]
          beta_0_1 <- b0[["other"]]
          beta_0_0 <- b0[["own"]]

          phi_ij <- (pair_w1 * beta_1_1 + pair_w0 * beta_0_1) * d_1 +
                    (pair_w1 * beta_1_0 + pair_w0 * beta_0_0) * d_0

          beta_mat[idx, 1:4] <- c(beta_1_1, beta_1_0, beta_0_1, beta_0_0)
        } else if (calibration == "full") {
          b1 <- .calibration_coef(cbind(1, Y_tilde_1[tm], Y_tilde_0[tm]), bar_Y_k[tm])
          b0 <- .calibration_coef(cbind(1, Y_tilde_0[cm], Y_tilde_1[cm]), bar_Y_k[cm])
          if (is.null(b1)) { b1 <- c(NA, fallback_slope, 0); n_fallback <- n_fallback + 1L }
          if (is.null(b0)) { b0 <- c(NA, fallback_slope, 0); n_fallback <- n_fallback + 1L }
          beta_1_1 <- b1[2]; beta_1_0 <- b1[3]
          beta_0_0 <- b0[2]; beta_0_1 <- b0[3]
          phi_ij <- (w_1 * beta_1_1 + w_0 * beta_0_1) * d_1 +
                    (w_0 * beta_0_0 + w_1 * beta_1_0) * d_0
          beta_mat[idx, 1:4] <- c(beta_1_1, beta_1_0, beta_0_1, beta_0_0)

        } else if (calibration == "armwise_single") {
          b1 <- .calibration_coef(cbind(1, Y_tilde_1[tm]), bar_Y_k[tm], ridge = ridge)
          b0 <- .calibration_coef(cbind(1, Y_tilde_0[cm]), bar_Y_k[cm], ridge = ridge)
          if (is.null(b1)) { b1 <- c(NA, fallback_slope); n_fallback <- n_fallback + 1L }
          if (is.null(b0)) { b0 <- c(NA, fallback_slope); n_fallback <- n_fallback + 1L }
          beta_1_1 <- b1[2]; beta_0_0 <- b0[2]
          phi_ij <- w_1 * beta_1_1 * d_1 + w_0 * beta_0_0 * d_0
          beta_mat[idx, 1:4] <- c(beta_1_1, 0, 0, beta_0_0)

        } else { # pooled
          Y_tilde_w <- w_1 * Y_tilde_1 + w_0 * Y_tilde_0
          omega     <- ifelse(W_k == 1L, N_0 / N_1, N_1 / N_0)
          b <- .calibration_coef(cbind(1, W_k, Y_tilde_w), bar_Y_k,
                                 weights = omega, ridge = ridge)
          if (is.null(b)) {
            beta_hat <- fallback_slope
            n_fallback <- n_fallback + 1L
            phi_ij <- beta_hat * (pair_w1 * d_1 + pair_w0 * d_0)
          } else {
            beta_hat <- b[3]
            phi_ij <- beta_hat * ((w_1 * Y_hat_i_1 + w_0 * Y_hat_i_0) -
                                  (w_1 * Y_hat_j_1 + w_0 * Y_hat_j_0))
          }
          beta_mat[idx, "beta_pooled"] <- beta_hat
        }
      }

      tau_pairs[idx] <- bar_Y[i] - bar_Y[j] - phi_ij

      if (stratified) {
        s <- s_id[i]
        pair_stratum[idx] <- s_levels[s]
        pair_weight[idx] <- (Ns[s] / N) / (N1s[s] * N0s[s])
      }
        
      idx <- idx + 1L
    }
  }

                  
  if (n_fallback > 0L) {
    warning(n_fallback, " calibration regression(s) could not be estimated ",
            "(too few clusters or rank deficiency). Each affected regression ",
            "uses its uncalibrated prediction.",
            call. = FALSE)
  }

  out <- list(
    tau_hat = if (stratified) sum(pair_weight * tau_pairs) else mean(tau_pairs),
    tau_pairs = tau_pairs,
    beta = as.data.frame(beta_mat),
    calibration = calibration,
    regularisation = regularisation,
    centred = prepared$centre,
    type = prepared$type,
    N_1 = N_1,
    N_0 = N_0,
    n_fallback = n_fallback
  )

  if (stratified) {
    out$stratified <- TRUE
    out$pair_stratum <- pair_stratum
    out$pair_weight <- pair_weight
  }

  out$pooling <- pooling
  structure(out, class = "ltop")
}
