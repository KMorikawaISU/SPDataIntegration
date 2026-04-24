#' Simulate finite-population data from the paper's MNAR designs
#'
#' Generates a finite population, a probability sample A, and a non-probability
#' sample B using the simulation mechanisms used in the accompanying research
#' code. The returned `sample` data frame is ready for `ppml_fit()`.
#'
#' @param scenario One of `"MNAR-I"`, `"MNAR-II"`, `"MNAR-III"`, or `"MAR"`.
#' @param N Finite-population size.
#' @param nA Probability sample size selected by SRS without replacement.
#' @param exp_nB Target expected size of the non-probability sample.
#' @param gamma True tilting parameter. Ignored for `scenario = "MAR"` unless
#'   explicitly supplied as zero.
#' @param beta Outcome regression coefficients for `(1, x1, x2)` among selected
#'   units.
#' @param sigma2 Outcome variance.
#' @param seed Optional random seed.
#'
#' @return A list with finite population, observed sample, and truth.
#' @export
simulate_mnar <- function(scenario = c("MNAR-I", "MNAR-II", "MNAR-III", "MAR"),
                          N = 20000L,
                          nA = 2000L,
                          exp_nB = 1500L,
                          gamma = 0.6,
                          beta = c(0.5, -0.6, 0.6),
                          sigma2 = 1,
                          seed = NULL) {
  scenario <- match.arg(scenario)
  if (!is.null(seed)) set.seed(seed)
  if (scenario == "MAR") gamma <- 0

  N <- as.integer(N)
  nA <- as.integer(nA)
  if (N <= 0 || nA <= 0 || nA > N) stop("Require 0 < nA <= N.", call. = FALSE)
  if (length(beta) != 3L) stop("beta must have length 3: intercept, x1, x2.", call. = FALSE)

  x1 <- sample(0:3, N, replace = TRUE)
  x2 <- stats::rnorm(N)

  # Conditional PS coefficients in Pr(delta = 1 | x1, y).
  if (scenario %in% c("MAR", "MNAR-I")) {
    phi <- c(NA_real_, -0.5)
    eta_without_intercept <- (phi[2] - gamma * beta[2]) * x1 - gamma * beta[3] * x2
    extra_g <- phi[2] * x1
  } else if (scenario == "MNAR-II") {
    phi <- c(NA_real_, -0.5, 1)
    eta_without_intercept <- (phi[2] - gamma * beta[2]) * x1 + phi[3] * sqrt(x1) - gamma * beta[3] * x2
    extra_g <- phi[2] * x1 + phi[3] * sqrt(x1)
  } else {
    phi <- c(NA_real_, 0.3, 0.5)
    eta_without_intercept <- (phi[2] - gamma * beta[2]) * x1 + phi[3] * sin(x1) - gamma * beta[3] * x2
    extra_g <- phi[2] * x1 + phi[3] * sin(x1)
  }

  f_root <- function(b0) sum(stats::plogis(b0 + eta_without_intercept)) - exp_nB
  b0 <- stats::uniroot(f_root, interval = c(-30, 30))$root
  p_x <- stats::plogis(b0 + eta_without_intercept)
  delta_b <- stats::rbinom(N, 1, p_x)

  X <- cbind(1, x1, x2)
  mu_y1 <- drop(X %*% beta)
  mu_y0 <- mu_y1 + sigma2 * gamma
  y <- stats::rnorm(N, mean = delta_b * mu_y1 + (1 - delta_b) * mu_y0,
                    sd = sqrt(sigma2))

  pi_a <- nA / N
  a_id <- sample.int(N, nA, replace = FALSE)
  delta_a <- rep(0, N)
  delta_a[a_id] <- 1
  w_a <- rep(1 / pi_a, N)

  phi0 <- b0 + gamma * beta[1] + sigma2 * gamma^2 / 2
  pi_b_true <- stats::plogis(phi0 + extra_g - gamma * y)

  pop <- data.frame(
    id = seq_len(N), x1 = x1, x2 = x2, y = y,
    delta_a = delta_a, delta_b = delta_b, pi_a = pi_a, w_a = w_a,
    p_x = p_x, pi_b_true = pi_b_true
  )
  idx <- delta_a == 1 | delta_b == 1
  sample_dat <- pop[idx, , drop = FALSE]
  sample_dat$y_obs <- ifelse(sample_dat$delta_b == 1, sample_dat$y, NA_real_)

  out <- list(
    population = pop,
    sample = sample_dat,
    truth = list(mu = mean(y), gamma = gamma, phi0 = phi0,
                 expected_nB = sum(p_x), actual_nB = sum(delta_b), nA = nA),
    params = list(scenario = scenario, N = N, nA = nA, exp_nB = exp_nB,
                  beta = beta, sigma2 = sigma2, phi = phi, b0 = b0)
  )
  class(out) <- "mnar_simulation"
  out
}

#' Summarize simulation estimates
#'
#' @param estimates A data frame or matrix of estimates, one row per Monte Carlo
#'   replication.
#' @param truth Scalar truth or vector of row-specific truths.
#' @return Data frame with bias, Monte Carlo SD, and RMSE.
#' @export
summary_simulation <- function(estimates, truth) {
  est <- as.data.frame(estimates)
  out <- lapply(est, function(z) {
    diff <- z - truth
    c(Bias = mean(diff, na.rm = TRUE),
      SD = stats::sd(z, na.rm = TRUE),
      RMSE = sqrt(mean(diff^2, na.rm = TRUE)))
  })
  as.data.frame(do.call(rbind, out))
}
