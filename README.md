# ltop

<!-- badges: start -->
<!-- badges: end -->

`ltop` implements several variants for the LTOP estimators for
    cluster-randomized experiments. Cluster-level outcomes are predicted from
    covariates using first-stage models fitted on other clusters and the
    predictions are optionally calibrated (pooled, arm-wise or full) before
    being used to adjust the difference in cluster means.

## Installation

You can install the development version of `ltop` from [GitHub](https://github.com) with:

``` r
# install.packages("remotes")
remotes::install_github("clusterrct/ltop")
```

## Example

```{r example}
library(ltop)

set.seed(1)
N <- 8; n <- 40
df <- data.frame(i = rep(seq_len(N), each = n))
Z <- rnorm(N)
df$X <- rnorm(nrow(df)) + Z[df$i]
df$W <- rep(0:1, length.out = N)[df$i]
df$Y <- 1 + df$X + 2 * df$W + rnorm(nrow(df))

fit <- ltop(df, outcome = "Y", treatment = "W",
            group_ind = "i", covariates = "X")
fit
```

## First-stage ridge regression

Set `type = "ridge"` to fit a separate ridge regression in each cluster.
Each cluster standardises its own numeric or logical predictors and chooses
its penalty by generalised cross-validation (GCV). Constant predictors get
zero coefficients and the intercept is unpenalised.

```r
fit <- ltop(df, "Y", "W", "i", "X", type = "ridge",
            calibration = "pooled", regularisation = "adaptive_ridge")
vapply(fit$fits, function(model) model$lambda, numeric(1))
```

The example uses ridge in both stages. Omit `regularisation` to use just
first-stage ridge. GCV runs once per cluster when fitting the models.
Reusing `fit$prepared` also reuses the selected penalties. A cluster that
can only fit a mean gets `NA` for its penalty.

## Within-cluster XGBoost tuning

`type = "xgboost"` automatically tunes and refits one model per cluster.
The selected settings and mean validation RMSE are stored by cluster ID.

```r
fit <- ltop(df, "Y", "W", "i", "X", type = "xgboost")
attr(fit$fits, "tuning")
```

Each cluster uses the same five folds across depths 2, 3 and 4 and learning
rates 0.05 and 0.10. The search stops after 10 rounds without improvement
or 200 rounds in total per combination. The model with the lowest mean
validation RMSE is refitted on all observations in that cluster at its
best round. The fold split uses a fixed local seed, so another cluster's
data and the caller's random seed do not affect it.

Set `xgb_params = list(max_depth = 3)` to hold depth fixed and tune the
remaining parameters. Providing `max_depth`, `eta` and `nrounds` together
skips cross-validation. Reuse `fit$prepared` to avoid repeating tuning
during randomisation inference.

## Repeated treatment assignments

Use `fit$prepared` from the example above, or call `ltop_prepare()` once per
outcome. This reuses the fitted models, centred predictions, cluster means
and stratum membership. Each assignment gets its own weights, pairs and
calibration regressions.

```r
prep <- fit$prepared
W <- df$W[match(prep$ids, df$i)]
assignments <- rbind(W, 1 - W)
colnames(assignments) <- prep$ids

tau <- apply(assignments, 1, function(w) {
  ltop_estimate(prep, W = w, calibration = "pooled")$tau_hat
})
```

The example evaluates two assignments. For randomisation inference, use
assignments from the experimental design. Named vectors are matched by
cluster ID. Unnamed vectors must follow `prep$ids` order. For stratified
experiments, set `stratified = TRUE` and `strat_ind` when preparing the data.
Prepare again if the data or first-stage specification changes. Keep
treatment out of the first-stage covariates when reusing predictions.

## When calibration fails

If a calibration regression cannot be estimated, `ltop` uses its
uncalibrated prediction. The pooled slope defaults to 1. For separate
arm regressions, the affected arm uses a slope of 1 on its own prediction
and 0 on the opposite arm's prediction. An estimable arm keeps its fitted
coefficients. This rule also applies when adaptive ridge has no residual
degrees of freedom. `fit$n_fallback` counts failed regressions.

## Optional second-stage shrinkage

Use `regularisation = "adaptive_ridge"` with `"pooled"` or
`"armwise_single"` calibration to shrink the adjustment towards zero.
The resulting target is the difference in cluster means, computed within
strata for stratified experiments. The default is `"none"`.

```r
ridge <- ltop(df, "Y", "W", "i", "X", calibration = "armwise_single",
              regularisation = "adaptive_ridge")
ltop_estimate(ridge$prepared, W = 1 - W)
```

For each held-out pair, the prediction slope is multiplied by
`t^2 / (1 + t^2)` using its usual OLS or WLS t statistic on the remaining
clusters. Each arm gets its own factor under `"armwise_single"`.
`ridge$beta` contains the slopes used after shrinkage.

`ridge$prepared` remembers the method and recalculates the slopes and
shrinkage factors for every assignment. If you start from `ltop_prepare()`
directly, pass `regularisation = "adaptive_ridge"` to `ltop_estimate()`.

## Getting help

See the documentation with `?ltop`, or the vignette with
`vignette("ltop")` if one is included.

## Citation

If you use this package, please cite:

> Bottmer, L., Spiess, J., Watt, D. & Weitze, J. (2026). *Few Clusters, Many Observations: Machine-Learning Adjustments in Cluster-Randomized Experiments*. Working paper.
