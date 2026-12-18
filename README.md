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

## Getting help

See the documentation with `?ltop`, or the vignette with
`vignette("ltop")` if one is included.

## Citation

If you use this package, please cite:

> Bottmer, L., Spiess, J., Watt, D. & Weitze, J. (2026). *Few Clusters, Many Observations: Machine-Learning Adjustments in Cluster-Randomized Experiments*. Working paper.
