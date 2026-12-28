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

## First-stage pooling

`pooling` determines which observations train each model. The separate
`calibration` argument determines how the predictions adjust cluster means.

- `pooling = "none"` is the default. Fit one model per cluster and average
  predictions within each arm.
- `pooling = "arm"` fits one model per treatment arm after excluding both
  clusters in the pair. Each individual in the remaining arm has equal
  weight, so larger clusters supply more training observations. The model
  uses both within- and between-cluster variation, without cluster fixed
  effects. The final pair and stratum weights are unchanged.

```r
arm <- ltop(df, "Y", "W", "i", "X", type = "ridge",
            pooling = "arm", calibration = "pooled")
W <- df$W[match(arm$prepared$ids, df$i)]
ltop_estimate(arm$prepared, W = 1 - W)
```

For calibration, each remaining cluster is also excluded from its own
prediction. With stratification, the models train across strata and
pairs are formed within strata. Centring uses each model's mean prediction
over all individuals. All three learners and all four calibration methods
support both pooling options.

Arm pooling fits each distinct training set once per assignment. OLS and
ridge reuse cluster summaries. Ridge selects its penalty within each
training set. XGBoost repeats tuning unless all tuning parameters are
fixed. It keeps clusters together in up to five validation folds and
uses the within-cluster rule if only one training cluster remains.

Use `ltop_prepare(..., pooling = "arm")` or `arm$prepared` for reassignment.
The per-cluster `fits` and `pred_matrix` inputs and outputs are available
only with `pooling = "none"`.

## First-stage ridge regression

With default pooling, `type = "ridge"` fits a separate ridge regression in each cluster.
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

With default pooling, `type = "xgboost"` tunes and refits one model per cluster.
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

## Exact randomisation inference

`ltop_ri()` tests the sharp null of no effect for any individual. It uses
the observed assignment saved in `fit$W`. For the example above, the
two-sided test has 70 possible assignments of four treated clusters out
of eight.

```r
fit <- ltop(df, "Y", "W", "i", "X", type = "ridge")
ri <- ltop_ri(fit)
ri$ri_p_value
ri$ri_tau_hat

# Lower and upper tails
ltop_ri(fit, sign = -1, two_sided = FALSE)
ltop_ri(fit, sign = 1, two_sided = FALSE)
```

The test assumes uniform complete randomisation. With a stratified fit,
it enumerates assignments independently within each stratum, preserving
its observed treated count. The default compares absolute estimates and
includes ties and the observed assignment. Keep the covariates and any
supplied per-cluster predictions fixed under reassignment.

The function reuses the fitted calibration and regularisation rules.
With `pooling = "arm"`, it refits each arm's models for every assignment.
At 1,000 or more assignments, it warns once before enumeration that these
refits may be slow. The warning appears even with `progress = FALSE`,
and the exact test continues.
If more than one million assignments are required, the default
safety limit stops the test before allocation. Set `max_assignments` higher
to run a larger exact test. No assignments are sampled. Fits saved before
`ltop()` stored `W` need to be refitted once to use `ltop_ri()`.

## Repeated treatment assignments

Use `fit$prepared` from the example above, or call `ltop_prepare()` once per
outcome. Both pooling rules reuse cluster means and stratum membership.
Default pooling also reuses the fitted models and centred predictions.
Arm pooling refits the models for the current assignment. Each assignment
gets its own weights, pairs and calibration regressions.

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
