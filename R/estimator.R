#' LTOP estimator from pre-computed first-stage objects
#'
#' Lower-level interface; most users should call [ltop()]. Forms leave-two-out
#' predictions for treated/control cluster pairs, optionally calibrates them
#' on the remaining clusters, and averages the adjusted pairwise differences.
#'
#' @inheritParams cross_prediction_matrix
#' @param pred_matrix Output of [cross_prediction_matrix()].
#' @param W Numeric or logical vector with one non-missing 0/1 treatment
#'   indicator per cluster, in sorted cluster-ID order.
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
#' @return An object of class `ltop` with elements `tau_hat`, `tau_pairs`,
#'   `beta` (calibration coefficients per pair), `calibration`, `centred`,
#'   `type`, `N_1`, `N_0`, and `n_fallback`. Stratified fits also include
#'   `stratified`, `pair_stratum`, and `pair_weight`. The latter two are
#'   in the same order as `tau_pairs`.
#' @export
ltop_estimate <- function(df, pred_matrix, fits, W,
                          outcome = "Y_it", group_ind = "i",
                          covariates = attr(fits, "covariates"),
                          type = attr(fits, "type"),
                          calibration = c("pooled", "armwise_single", "full", "uncalibrated"),
                          centre = TRUE, stratified = FALSE, strat_ind = "s") {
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

  # ---- Stratum setup ---------------------------------------------------------
  if (stratified) {
    if (!isTRUE(centre)) {
    stop("`stratified = TRUE` requires `centre = TRUE`.", call. = FALSE)
  }
    .check_columns(df, strat_ind)

    if (calibration != "uncalibrated" && (N_1 < 3L || N_0 < 3L)) {
      stop("Stratified calibration requires at least 3 clusters per arm ",
           "overall to form leave-three-out predictions.", call. = FALSE)
    }

    s_row <- as.character(df[[strat_ind]])
    if (anyNA(s_row)) {
      stop("Stratum labels must not be missing.", call. = FALSE)
    }

    s_cluster <- vapply(ids, function(k) {
      label <- unique(s_row[g == k])
      if (length(label) != 1L) {
        stop("Cluster ", k, " must belong to exactly one stratum.",
             call. = FALSE)
      }
      label
    }, character(1))

    s_levels <- unique(s_cluster)
    s_id <- match(s_cluster, s_levels)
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

  # ---- Centring ---------------------------------------------------------------
  if (centre) {
    X_all <- df[, covariates, drop = FALSE]
    c_k <- vapply(ids_c, function(m) {
      mean(predict_first_stage(fits[[m]], X_all, type))
    }, numeric(1))
    pred_matrix <- sweep(pred_matrix, 2, c_k, "-")   # column m = model m
  }

  if (stratified &&
      (any(!is.finite(bar_Y)) ||
       any(!is.finite(pred_matrix[row(pred_matrix) != col(pred_matrix)])))) {
    stop("Stratified LTOP requires finite cluster outcome means and ",
         "finite off-diagonal cross-predictions.", call. = FALSE)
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

      # These model sets are pooled across strata.
      tr_models <- setdiff(treated_idx, held_out)
      co_models <- setdiff(control_idx, held_out)

      Y_hat_i_1 <- mean(pred_matrix[i, tr_models], na.rm = TRUE)
      Y_hat_i_0 <- mean(pred_matrix[i, co_models], na.rm = TRUE)
      Y_hat_j_1 <- mean(pred_matrix[j, tr_models], na.rm = TRUE)
      Y_hat_j_0 <- mean(pred_matrix[j, co_models], na.rm = TRUE)
      d_1 <- Y_hat_i_1 - Y_hat_j_1
      d_0 <- Y_hat_i_0 - Y_hat_j_0

      pair_w1 <- if (stratified) w1_cluster[i] else w_1
      pair_w0 <- if (stratified) w0_cluster[i] else w_0

      if (calibration == "uncalibrated") {
        phi_ij <- pair_w1 * d_1 + pair_w0 * d_0
      } else {
        # Calibration also pools across strata. For each remaining cluster k,
        # exclude its own model as well as the two held-out models.
        k_set <- setdiff(all_idx, held_out)
        n_k <- length(k_set)
        Y_tilde_1 <- Y_tilde_0 <- numeric(n_k)
    
        for (r in seq_along(k_set)) {
          k <- k_set[r]
          Y_tilde_1[r] <- mean(
            pred_matrix[k, setdiff(tr_models, k)], na.rm = TRUE
          )
          Y_tilde_0[r] <- mean(
            pred_matrix[k, setdiff(co_models, k)], na.rm = TRUE
          )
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

          fit <- stats::lm.wfit(
            x = X, y = bar_Y_k, w = omega_cluster[k_set]
          )
          beta_hat <- unname(fit$coefficients[ncol(X)])
          if (!is.finite(beta_hat)) {
            # Match the existing pooled fallback: no adjustment for this pair.
            beta_hat <- 0
            n_fallback <- n_fallback + 1L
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
            if (nrow(X) < ncol(X)) {
              return(NULL)
            }

            fit <- stats::lm.wfit(
              x = X,
              y = bar_Y_k[in_arm],
              w = omega_cluster[k_set[in_arm]]
            )
            if (fit$rank < ncol(X) || any(!is.finite(fit$coefficients))) {
              return(NULL)
            }

            own <- unname(fit$coefficients["own"])
            other <- if (use_both) unname(fit$coefficients["other"]) else 0
            c(own = own, other = other)
          }

          b1 <- fit_arm(tm, Y_tilde_1, Y_tilde_0)
          b0 <- fit_arm(cm, Y_tilde_0, Y_tilde_1)

          # Preserve the existing armwise fallback: use the arm's own
          # prediction with slope 1 and its other prediction with slope 0.
          if (is.null(b1)) {
            b1 <- c(own = 1, other = 0)
            n_fallback <- n_fallback + 1L
          }
          if (is.null(b0)) {
            b0 <- c(own = 1, other = 0)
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
            "(too few clusters or rank deficiency); default coefficients were used.",
            call. = FALSE)
  }

  out <- list(
    tau_hat = if (stratified) sum(pair_weight * tau_pairs) else mean(tau_pairs),
    tau_pairs = tau_pairs,
    beta = as.data.frame(beta_mat),
    calibration = calibration,
    centred = centre,
    type = type,
    N_1 = N_1,
    N_0 = N_0,
    n_fallback = n_fallback
  )

  if (stratified) {
    out$stratified <- TRUE
    out$pair_stratum <- pair_stratum
    out$pair_weight <- pair_weight
  }

  structure(out, class = "ltop")
}
