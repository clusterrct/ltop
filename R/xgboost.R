# Fit and tune using only the current cluster. Keep the CV models out of
# the prediction cache and refit the selected specification on all its rows.
.fit_xgb <- function(X, y, params = NULL) {
  n <- nrow(X)
  params <- params %||% list()
  names(params) <- chartr(".", "_", names(params))
  params <- utils::modifyList(list(nthread = 1L, objective = "reg:squarederror"), params)
  rounds <- params$nrounds
  params$nrounds <- NULL
  if (!is.null(rounds) && (!is.numeric(rounds) || length(rounds) != 1L ||
      !is.finite(rounds) || rounds < 1 || rounds != floor(rounds))) {
    stop("`nrounds` must be a positive integer.", call. = FALSE)
  }

  grid <- expand.grid(max_depth = params$max_depth %||% 2:4,
                      eta = params$eta %||% params$learning_rate %||% c(0.05, 0.10),
                      KEEP.OUT.ATTRS = FALSE)
  params$learning_rate <- NULL
  grid$nrounds <- rounds %||% 1L
  grid$nfold <- 0L
  grid$cv_rmse <- NA_real_

  train <- xgboost::xgb.DMatrix(X, label = y, nthread = params$nthread)
  best <- 1L
  if (n > 1L && (nrow(grid) > 1L || is.null(rounds))) {
    k <- min(5L, n)
    folds <- split(sample.int(n), rep_len(seq_len(k), n))
    grid$nfold <- k
    # XGBoost 3.1.2 treats two metadata fields (names and labels) as
    # row data when slicing a two-row matrix. Keep names on the final fit.
    cv_train <- if (n == 2L) {
      xgboost::xgb.DMatrix(unname(X), label = y, nthread = params$nthread)
    } else train
    cv_params <- params
    cv_params$eval_metric <- "rmse"
    for (i in seq_len(nrow(grid))) {
      cv_params$max_depth <- grid$max_depth[i]
      cv_params$eta <- grid$eta[i]
      cv <- xgboost::xgb.cv(
        params = cv_params, data = cv_train, folds = folds,
        nrounds = rounds %||% 200L, early_stopping_rounds = if (is.null(rounds)) 10L,
        maximize = FALSE, verbose = 0
      )
      scores <- cv$evaluation_log[["test_rmse_mean"]]
      iter <- rounds %||% which.min(scores)
      if (!length(iter) || !is.finite(scores[iter])) {
        stop("XGBoost cross-validation produced no finite RMSE.", call. = FALSE)
      }
      grid$nrounds[i] <- iter
      grid$cv_rmse[i] <- scores[iter]
    }
    best <- which.min(grid$cv_rmse)
  }

  selected <- grid[best, , drop = FALSE]
  rownames(selected) <- NULL
  params$max_depth <- selected$max_depth
  params$eta <- selected$eta
  model <- xgboost::xgb.train(params = params, data = train,
                              nrounds = selected$nrounds, verbose = 0)
  list(model = model, tuning = selected)
}
