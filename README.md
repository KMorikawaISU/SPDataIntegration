# SPDataIntegration

`SPDataIntegration` implements the proposed semiparametric propensity-score method for integrating a probability sample `A` and a non-probability sample `B` when selection into `B` may be missing not at random (MNAR).

The package estimates the scalar tilting parameter `gamma` in

```text
Pr(delta_B = 1 | x1, y) = 1 / (1 + exp(-g(x1) + gamma * y)),
```

profiles out the unknown function `g(x1)`, and returns the proposed inverse-probability-weighting (IPW) and mass-imputation (MI) estimators of the finite-population mean.

Author metadata in this package is set to **Danhyang Lee**.

## Installation

### Install from GitHub

```r
install.packages(c("Rcpp", "RcppArmadillo", "remotes"))
remotes::install_github("KMorikawaISU/SPDataIntegration")
```

### Install from a local source directory

```r
install.packages(c("Rcpp", "RcppArmadillo", "remotes"))
remotes::install_local("SPDataIntegration")
```

## Basic usage

```r
library(SPDataIntegration)

sim <- simulate_mnar(
  scenario = "MNAR-I",
  N = 20000,
  nA = 2000,
  exp_nB = 1500,
  gamma = 0.6,
  seed = 20250101
)

dat <- sim$sample

fit <- ppml_fit(
  data = dat,
  x1 = "x1",
  x2 = "x2",
  y = "y_obs",
  delta_b = "delta_b",
  delta_a = "delta_a",
  weights_a = "w_a",
  K = 5,
  gamma_bounds = c(-1, 1),
  x1_kernel = "discrete",
  seed = 200001
)

fit
summary(fit)

c(
  true_mu = sim$truth$mu,
  gamma_hat = fit$gamma,
  mu_ipw = fit$mu_ipw,
  mu_mi = fit$mu_mi
)
```

The simulation settings above follow the paper-style design:

- `N = 20000`
- `nA = 2000`
- target expected `nB = 1500`
- `gamma = 0.6`
- `x1` takes values `0, 1, 2, 3`
- `x2 ~ N(0, 1)`

For a quick local smoke test, reduce the sample sizes, for example:

```r
sim_small <- simulate_mnar(
  scenario = "MNAR-I",
  N = 2000,
  nA = 200,
  exp_nB = 150,
  gamma = 0.6,
  seed = 1
)
```

## Reproducing the proposed-estimator simulation structure

The original simulation study uses 500 Monte Carlo repetitions. The code below reproduces the same overall structure for the proposed estimators.

```r
library(SPDataIntegration)

B <- 500
out <- data.frame(
  rep = seq_len(B),
  truth = NA_real_,
  gamma = NA_real_,
  mu_ipw = NA_real_,
  mu_mi = NA_real_,
  se_gamma = NA_real_,
  se_ipw = NA_real_,
  se_mi = NA_real_
)

for (b in seq_len(B)) {
  sim <- simulate_mnar(
    scenario = "MNAR-I",   # or "MNAR-II", "MNAR-III", "MAR"
    N = 20000,
    nA = 2000,
    exp_nB = 1500,
    gamma = 0.6,
    seed = 100000 + b
  )

  fit <- ppml_fit(
    data = sim$sample,
    x1 = "x1",
    x2 = "x2",
    y = "y_obs",
    delta_b = "delta_b",
    delta_a = "delta_a",
    weights_a = "w_a",
    K = 5,
    gamma_bounds = c(-1, 1),
    x1_kernel = "discrete",
    seed = 200000 + b,
    se = TRUE
  )

  out$truth[b] <- sim$truth$mu
  out$gamma[b] <- fit$gamma
  out$mu_ipw[b] <- fit$mu_ipw
  out$mu_mi[b] <- fit$mu_mi
  out$se_gamma[b] <- fit$se["gamma"]
  out$se_ipw[b] <- fit$se["ipw"]
  out$se_mi[b] <- fit$se["mi"]
}

summary_simulation(out[c("mu_ipw", "mu_mi")], truth = out$truth)
summary_simulation(out["gamma"], truth = 0.6)
```

## Multi-dimensional `x1`

Unlike the original simulation code, this package accepts multi-dimensional `x1`.

### Multi-dimensional discrete `x1`

If `x1` is a set of categorical variables or engineered discrete functions, pass multiple columns and set `x1_kernel = "discrete"`. The backend groups by the full row pattern of `x1`.

```r
dat$x1_sqrt <- sqrt(dat$x1)

discrete_fit <- ppml_fit(
  data = dat,
  x1 = c("x1", "x1_sqrt"),
  x2 = "x2",
  y = "y_obs",
  delta_b = "delta_b",
  delta_a = "delta_a",
  weights_a = "w_a",
  x1_kernel = "discrete",
  K = 5,
  seed = 42
)
```

### Continuous multi-dimensional `x1`

If `x1` is continuous, use `x1_kernel = "continuous"`. Multivariate Gaussian product kernels are used for both `x1` and `x2`.

```r
dat$x1_cont <- dat$x1 + rnorm(nrow(dat), sd = 0.1)

auto_fit <- ppml_fit(
  data = dat,
  x1 = c("x1_cont", "x1_sqrt"),
  x2 = "x2",
  y = "y_obs",
  delta_b = "delta_b",
  delta_a = "delta_a",
  weights_a = "w_a",
  x1_kernel = "continuous",
  K = 5,
  seed = 42
)
```

For high-dimensional continuous `x1`, the nonparametric smoothing step can become slow and statistically unstable. In that case, consider lower-dimensional transformations or a grouped/discrete representation of `x1`.

## Main exported functions

- `ppml_fit()`: estimates `gamma`, the proposed IPW estimator, and the proposed MI estimator.
- `simulate_mnar()`: generates the MAR/MNAR simulation settings used in the research code.
- `summary_simulation()`: summarizes Monte Carlo bias, SD, and RMSE.

## Notes on implementation

- The original code used scalar, discrete `x1`. This package generalizes the backend so `x1` can be multi-dimensional.
- For `x1_kernel = "discrete"`, exact row-pattern matching is used for the unknown function `g(x1)`.
- For `x1_kernel = "continuous"`, multivariate Gaussian product kernels are used.
- This initial package focuses on the proposed estimator. Competitor methods from the original simulation code are not included.
