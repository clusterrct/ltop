#' Exact randomisation inference for an LTOP estimate
#'
#' Tests the sharp null of no treatment effect for any individual using
#' the observed LTOP estimate as the test statistic.
#'
#' @param fit A result from [ltop()] containing the observed assignment
#'   `W` and the `prepared` object.
#' @param sign Direction for a one-sided test. Use `1` for the upper tail
#'   and `-1` for the lower tail. Ignored for a two-sided test.
#' @param two_sided If `TRUE`, compare absolute treatment effect estimates.
#' @param progress Show a progress bar. Defaults to interactive sessions.
#' @param max_assignments Safety limit on the number of assignments to
#'   enumerate. Increase it for larger designs if time and memory permit.
#'   Exceeding the limit stops the test without sampling.
#' @details
#' Assumes uniform complete randomisation, independently within each
#' stratum for stratified fits. Every allocation with the observed treated
#' count in each stratum is included once. For an unstratified fit, only
#' the overall treated count is fixed. The observed allocation and ties
#' are included in the tail count.
#'
#' Covariates and any supplied per-cluster predictions must remain fixed
#' under reassignment. Each assignment uses the original calibration and
#' regularisation rules. Arm-pooled models are refitted for each assignment.
#' With `pooling = "arm"` and at least 1,000 assignments, a warning appears
#' before enumeration because these refits can be slow. The test continues.
#' @return An `ltop_ri` object containing the randomisation distribution
#'   `ri_tau_hat`, exact `ri_p_value`, observed `tau_hat`, counts
#'   `n_assignments` and `n_extreme`, and the settings `two_sided`, `sign`
#'   and `stratified`.
#' @seealso [ltop()], [ltop_estimate()]
#' @export
#' @examples
#' set.seed(1)
#' df <- data.frame(i = rep(1:6, each = 10), x = rnorm(60))
#' df$w <- rep(0:1, 3)[df$i]
#' df$y <- df$x + df$w + rnorm(60)
#' fit <- ltop(df, "y", "w", "i", "x")
#' ri <- ltop_ri(fit)
#' ri$ri_p_value
#' ltop_ri(fit, sign = -1, two_sided = FALSE)
ltop_ri <- function(fit, sign = 1, two_sided = TRUE, progress = interactive(),
                    max_assignments = 1e6) {
  if (!inherits(fit, "ltop") || !inherits(fit$prepared, "ltop_prepared") ||
      is.null(fit$W)) {
    stop("Refit with ltop() to supply the observed assignment and prepared data.",
         call. = FALSE)
  }
  if (!is.numeric(sign) || length(sign) != 1L || !sign %in% c(-1, 1)) {
    stop("`sign` must be 1 or -1.", call. = FALSE)
  }
  if (!is.logical(two_sided) || length(two_sided) != 1L || is.na(two_sided)) {
    stop("`two_sided` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("`progress` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(max_assignments) || length(max_assignments) != 1L ||
      is.na(max_assignments) || max_assignments < 1) {
    stop("`max_assignments` must be a positive number.", call. = FALSE)
  }

  # Adapted from get_randomisation_p_value() in replication_qje.R.
  # The permutation helper returns one column per cluster, grouped by stratum.
  prep <- fit$prepared
  W <- fit$W[prep$ids]
  if (length(fit$W) != length(prep$ids) || !all(W %in% c(0, 1)) ||
      sum(W) != fit$N_1) {
    stop("The observed assignment does not match the fitted clusters.", call. = FALSE)
  }
  strata <- if (prep$stratified) prep$s_levels[prep$s_id] else rep(1L, length(W))
  clusters <- split(seq_along(W), strata)
  n_clusters <- lengths(clusters)
  n_treated <- vapply(clusters, function(i) sum(W[i]), numeric(1))

  # Enumerate every assignment with the observed treated count in each stratum.
  total <- prod(choose(n_clusters, n_treated))
  if (total > max_assignments || total > .Machine$integer.max) {
    stop("Exact inference requires ", format(total), " assignments, exceeding ",
         "the smaller of `max_assignments` and R's matrix row limit.", call. = FALSE)
  }
  if (identical(prep$pooling, "arm") && total >= 1000) {
    warning("Exact randomisation inference with pooling = \"arm\" may be slow. ",
            "LTOP refits the first-stage models for each of the ",
            format(total, big.mark = ",", scientific = FALSE), " assignments.",
            call. = FALSE, immediate. = TRUE)
  }
  assignments <- .get_strata_permutations(n_clusters, n_treated)
  colnames(assignments) <- prep$ids[unlist(clusters, use.names = FALSE)]

  # Recompute LTOP's calibration and contrasts for each cluster-level assignment.
  ri_tau_hat <- purrr::map_dbl(seq_len(nrow(assignments)), function(i) {
    ltop_estimate(fit$prepared, W = assignments[i, ], calibration = fit$calibration,
                  regularisation = fit$regularisation)$tau_hat
  }, .progress = if (progress) "LTOP randomisation inference" else FALSE)

  if (!is.finite(fit$tau_hat) || !all(is.finite(ri_tau_hat))) {
    stop("All observed and reassigned estimates must be finite.", call. = FALSE)
  }
  # Include ties, including the observed assignment, in both tests.
  if (two_sided) {
    extreme <- abs(ri_tau_hat) >= abs(fit$tau_hat)
  } else {
    extreme <- sign * ri_tau_hat >= sign * fit$tau_hat
  }
  ri_p_value <- mean(extreme)
  structure(list(ri_tau_hat = ri_tau_hat, ri_p_value = ri_p_value,
                 tau_hat = fit$tau_hat, n_assignments = length(ri_tau_hat),
                 n_extreme = sum(extreme), two_sided = two_sided, sign = sign,
                 stratified = prep$stratified), class = "ltop_ri")
}

# As in get_strata_permutations() in the replication, cross each stratum's
# assignments with all the preceding ones, varying the last stratum fastest.
.get_strata_permutations <- function(num_obs_per_strata, num_treated_per_strata) {
  all_permutations <- NULL
  for (strata_index in seq_along(num_obs_per_strata)) {
    n <- num_obs_per_strata[strata_index]
    k <- num_treated_per_strata[strata_index]
    # Generate only admissible assignments. Reverse the combinations to
    # match the original binary ordering (zero before one).
    treated <- utils::combn(n, k)
    strata_permutations <- matrix(0L, nrow = ncol(treated), ncol = n)
    strata_permutations[cbind(rep(rev(seq_len(ncol(treated))), each = k),
                              as.vector(treated))] <- 1L
    if (is.null(all_permutations)) {
      all_permutations <- strata_permutations
    } else {
      a <- nrow(all_permutations)
      b <- nrow(strata_permutations)
      all_permutations <- cbind(
        all_permutations[rep(seq_len(a), each = b), , drop = FALSE],
        strata_permutations[rep(seq_len(b), times = a), , drop = FALSE]
      )
    }
  }
  all_permutations
}

#' @export
print.ltop_ri <- function(x, digits = 4, ...) {
  alternative <- if (x$two_sided) "two-sided" else if (x$sign == 1) "greater" else "less"
  design <- if (x$stratified) "stratified" else "completely randomised"
  cat("Exact LTOP randomisation test (", design, ", ", alternative, ")\n", sep = "")
  cat("Sharp null of no individual treatment effects\n")
  cat("Observed estimate", format(x$tau_hat, digits = digits), "\n")
  cat("Exact p-value", format(x$ri_p_value, digits = digits),
      sprintf("(%d of %d assignments)\n", x$n_extreme, x$n_assignments))
  invisible(x)
}
