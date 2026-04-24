# SPDataIntegration

`SPDataIntegration` implements the proposed semiparametric propensity-score approach for integrating a probability sample `A` and a non-probability sample `B` when selection into `B` may be missing not at random (MNAR).

The package estimates the scalar tilting parameter `gamma` in

```text
Pr(delta_B = 1 | x1, y) = 1 / (1 + exp(-g(x1) + gamma * y)),
```

profiles out the unknown function `g(x1)`, and returns the proposed IPW and mass-imputation estimators of the finite-population mean.

Author metadata in this package is set to **Danhyang Lee**.

## Installation

From a local clone:

```r
install.packages(c("Rcpp", "RcppArmadillo", "remotes"))
remotes::install_local("SPDataIntegration")
```

After uploading to GitHub, replace the URL with your repository:

```r
remotes::install_github("your-github-username/SPDataIntegration")
```

Before public release, replace the placeholder email and GitHub URLs in `DESCRIPTION`.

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

The simulation settings above match the paper-style design: `N = 20000`, `nA = 2000`, target expected `nB = 1500`, `gamma = 0.6`, `x1` taking values `0, 1, 2, 3`, and `x2 ~ N(0, 1)`. For a quick local smoke test, reduce `N`, for example `N = 2000`, `nA = 200`, and `exp_nB = 150`.

## Repeating the simulation for the proposed estimators

The original simulation uses 500 Monte Carlo repetitions. The following reproduces the structure for the proposed estimators only.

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
    scenario = "MNAR-I",   # also try "MNAR-II" or "MNAR-III"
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

If `x1` is continuous, use `x1_kernel = "continuous"`. Gaussian product kernels are used for both `x1` and `x2`.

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

For high-dimensional continuous `x1`, the nonparametric smoothing step can become slow and statistically unstable. In that case, consider using lower-dimensional transformations or a discrete/grouped `x1` representation.

## Main exported functions

- `ppml_fit()`: estimates `gamma`, the proposed IPW estimator, and the proposed MI estimator.
- `simulate_mnar()`: generates the MAR/MNAR simulation designs used in the research code.
- `summary_simulation()`: summarizes Monte Carlo bias, SD, and RMSE.

## Notes on implementation

- The original code used scalar, discrete `x1`. This package generalizes the backend so `x1` can be a matrix/data frame.
- For `x1_kernel = "discrete"`, exact row-pattern matching is used for the unknown function `g(x1)`.
- For `x1_kernel = "continuous"`, multivariate Gaussian product kernels are used.
- The package focuses on the proposed method; competitor estimators from the simulation code are not included in this initial package skeleton.
