#' Fit the proposed semiparametric propensity-score data-integration estimator
#'
#' `ppml_fit()` estimates the tilting parameter gamma in the semiparametric
#' propensity-score model
#' `Pr(delta_b = 1 | x1, y) = 1 / (1 + exp(-g(x1) + gamma * y))`,
#' profiles out the unknown function `g(x1)`, and computes the proposed IPW and
#' mass-imputation estimators of the finite-population mean.
#'
#' @param data Optional data frame containing all variables.
#' @param x1 Selection-model covariates entering the unknown function `g(x1)`.
#'   May be a vector, matrix, data frame, or column name(s) in `data`.
#' @param x2 Instrumental/outcome covariates excluded from the selection model.
#'   May be multi-dimensional.
#' @param y Outcome. Must be observed for `delta_b == 1`; may be `NA` otherwise.
#' @param delta_b Non-probability sample membership indicator.
#' @param delta_a Probability sample membership indicator.
#' @param pi_a First-order inclusion probability for sample A. Supply either
#'   `pi_a` or `weights_a`.
#' @param weights_a Design weights for sample A. Supply either `pi_a` or
#'   `weights_a`.
#' @param K Number of folds for cross-fitting.
#' @param gamma_bounds Lower and upper bounds for the scalar gamma search.
#' @param x1_kernel One of `"auto"`, `"discrete"`, or `"continuous"`.
#'   `"discrete"` groups observations by the full row pattern of `x1`; this
#'   supports multi-dimensional categorical `x1`. `"continuous"` uses a
#'   multivariate Gaussian product kernel for `x1`.
#' @param bandwidth_x1 Optional bandwidth vector for continuous `x1`.
#' @param bandwidth_x2 Optional bandwidth vector for `x2`.
#' @param standardize Logical; standardize continuous kernel variables before
#'   smoothing. Discrete `x1` is not standardized.
#' @param normalized Logical; use Hájek normalization for the IPW estimator.
#' @param se Logical; compute linearization-style standard errors.
#' @param seed Optional seed used for fold construction.
#' @param verbose Logical; print fold-level gamma estimates.
#'
#' @return An object of class `ppml_fit`.
#' @export
ppml_fit <- function(data = NULL,
                     x1,
                     x2,
                     y,
                     delta_b,
                     delta_a,
                     pi_a = NULL,
                     weights_a = NULL,
                     K = 5L,
                     gamma_bounds = c(-1, 1),
                     x1_kernel = c("auto", "discrete", "continuous"),
                     bandwidth_x1 = NULL,
                     bandwidth_x2 = NULL,
                     standardize = TRUE,
                     normalized = TRUE,
                     se = TRUE,
                     seed = NULL,
                     verbose = FALSE) {
  if (length(gamma_bounds) != 2L || any(!is.finite(gamma_bounds)) || gamma_bounds[1] >= gamma_bounds[2]) {
    stop("gamma_bounds must be a finite increasing vector of length 2.", call. = FALSE)
  }

  inp <- .prepare_inputs(
    data = data, x1 = x1, x2 = x2, y = y,
    delta_b = delta_b, delta_a = delta_a,
    pi_a = pi_a, weights_a = weights_a,
    x1_kernel = x1_kernel, standardize = standardize
  )
  bw <- .default_bandwidth(inp$x1, inp$x2, inp$x1_discrete,
                           h1 = bandwidth_x1, h2 = bandwidth_x2)
  fold_id <- .make_folds(inp$delta_a, inp$delta_b, K = K, seed = seed)

  gamma_by_fold <- rep(NA_real_, K)
  status_by_fold <- rep(NA_character_, K)

  for (k in seq_len(K)) {
    eval_idx <- which(fold_id == k)
    train_idx <- which(fold_id != k)
    if (length(eval_idx) == 0L || length(train_idx) == 0L) next

    f <- function(gamma) {
      sum(.score_contrib(
        gamma = gamma, eval_idx = eval_idx, train_idx = train_idx,
        inp = inp, bw = bw
      )$score, na.rm = TRUE)
    }
    sol <- .solve_gamma_bounded(f, lower = gamma_bounds[1], upper = gamma_bounds[2])
    gamma_by_fold[k] <- sol$gamma
    status_by_fold[k] <- sol$status
    if (isTRUE(verbose)) {
      message(sprintf("fold %d: gamma = %.6f [%s]", k, gamma_by_fold[k], status_by_fold[k]))
    }
  }

  if (all(!is.finite(gamma_by_fold))) {
    stop("Gamma estimation failed in all folds.", call. = FALSE)
  }
  gamma_hat <- mean(gamma_by_fold[is.finite(gamma_by_fold)])

  # Full-sample nuisance fit for point estimation.
  full <- ppml_eval_cpp(
    inp$x1, inp$x2, inp$y_work,
    inp$x1, inp$x2, inp$w_a, inp$delta_b, inp$delta_a, inp$y_work,
    gamma_hat, bw$h1, bw$h2, inp$x1_discrete, 1e-8
  )
  pi_b <- pmax(full$pi_cond, 1e-8)
  Nhat <- sum(inp$delta_a * inp$w_a)

  if (isTRUE(normalized)) {
    mu_ipw <- sum(inp$delta_b * inp$y_work / pi_b) / sum(inp$delta_b / pi_b)
  } else {
    mu_ipw <- sum(inp$delta_b * inp$y_work / pi_b) / Nhat
  }
  mu_mi <- sum(inp$delta_a * inp$w_a * full$muhat) / Nhat

  se_out <- NULL
  if (isTRUE(se)) {
    se_out <- .linearized_se(gamma_hat = gamma_hat, theta_ipw = mu_ipw,
                             theta_mi = mu_mi, inp = inp, bw = bw,
                             fold_id = fold_id, normalized = normalized)
  }

  out <- list(
    call = match.call(),
    gamma = gamma_hat,
    gamma_by_fold = gamma_by_fold,
    fold_status = status_by_fold,
    mu_ipw = mu_ipw,
    mu_mi = mu_mi,
    se = se_out$se %||% NULL,
    diagnostics = se_out$diagnostics %||% NULL,
    pi_b = pi_b,
    mu_hat = full$muhat,
    g_hat = full$g,
    m_hat = full$m,
    fold_id = fold_id,
    bandwidth = bw,
    x1_kernel = inp$x1_kernel,
    n = inp$n,
    Nhat = Nhat,
    normalized = normalized,
    input = list(
      x1 = inp$x1, x2 = inp$x2, y = inp$y, y_work = inp$y_work,
      delta_b = inp$delta_b, delta_a = inp$delta_a, w_a = inp$w_a,
      standardize = inp$standardize, center_scale = inp$center_scale
    )
  )
  class(out) <- "ppml_fit"
  out
}

.score_contrib <- function(gamma, eval_idx, train_idx, inp, bw, return_augmented = FALSE) {
  ev <- ppml_eval_cpp(
    inp$x1[eval_idx, , drop = FALSE], inp$x2[eval_idx, , drop = FALSE], inp$y_work[eval_idx],
    inp$x1[train_idx, , drop = FALSE], inp$x2[train_idx, , drop = FALSE],
    inp$w_a[train_idx], inp$delta_b[train_idx], inp$delta_a[train_idx], inp$y_work[train_idx],
    gamma, bw$h1, bw$h2, inp$x1_discrete, 1e-8
  )
  tr <- ppml_eval_cpp(
    inp$x1[train_idx, , drop = FALSE], inp$x2[train_idx, , drop = FALSE], inp$y_work[train_idx],
    inp$x1[train_idx, , drop = FALSE], inp$x2[train_idx, , drop = FALSE],
    inp$w_a[train_idx], inp$delta_b[train_idx], inp$delta_a[train_idx], inp$y_work[train_idx],
    gamma, bw$h1, bw$h2, inp$x1_discrete, 1e-8
  )

  c_eval <- (ev$der_m - ev$der_g) * .safe_exp(ev$m - ev$g)
  c_train <- (tr$der_m - tr$der_g) * .safe_exp(tr$m - tr$g)
  H_train <- c_train * tr$pi_marg * (1 - tr$pi_marg)

  xi <- ppml_cond_ratio_x1_cpp(
    inp$x1[eval_idx, , drop = FALSE],
    inp$x1[train_idx, , drop = FALSE],
    inp$delta_a[train_idx] * inp$w_a[train_idx] * H_train,
    inp$delta_a[train_idx] * inp$w_a[train_idx],
    bw$h1, inp$x1_discrete, 1e-8
  )

  da <- inp$delta_a[eval_idx]
  db <- inp$delta_b[eval_idx]
  wa <- inp$w_a[eval_idx]
  yy <- inp$y_work[eval_idx]

  phi <- xi / pmax(ev$og, 1e-8) *
    ((da * wa - db) - db * .safe_exp(gamma * yy - ev$g))
  psi <- db * c_eval * ev$pi_marg^2 / (pmax(.safe_exp(ev$g) * ev$pm, 1e-8)) *
    (.safe_exp(gamma * yy) - .safe_exp(ev$m))
  score <- (db - da * wa * ev$pi_marg) * c_eval + phi + psi

  out <- list(score = score, eval = ev, c_eval = c_eval, xi = xi)

  if (isTRUE(return_augmented)) {
    pi_train <- pmax(tr$pi_cond, 1e-8)
    w_train <- (1 - pi_train) / pi_train
    ag <- ppml_cond_ratio_x1_cpp(
      inp$x1[eval_idx, , drop = FALSE],
      inp$x1[train_idx, , drop = FALSE],
      inp$delta_b[train_idx] * w_train * (inp$y_work[train_idx] - tr$muhat),
      inp$delta_b[train_idx] * w_train,
      bw$h1, inp$x1_discrete, 1e-8
    )
    out$ag <- ag
    out$mi_aug <- db / pmax(ev$pi_cond, 1e-8) * yy +
      (da * wa - db / pmax(ev$pi_cond, 1e-8)) * (ev$muhat + ag)
    out$ipw_num <- db * yy / pmax(ev$pi_cond, 1e-8)
    out$ipw_den <- db / pmax(ev$pi_cond, 1e-8)
    out$mi_den <- da * wa
  }
  out
}

.crossfit_contrib <- function(gamma, inp, bw, fold_id, return_augmented = FALSE) {
  K <- max(fold_id)
  n <- inp$n
  score <- rep(NA_real_, n)
  ipw_num <- ipw_den <- mi_aug <- mi_den <- rep(NA_real_, n)

  for (k in seq_len(K)) {
    eval_idx <- which(fold_id == k)
    train_idx <- which(fold_id != k)
    if (length(eval_idx) == 0L || length(train_idx) == 0L) next
    comp <- .score_contrib(gamma, eval_idx, train_idx, inp, bw,
                           return_augmented = return_augmented)
    score[eval_idx] <- comp$score
    if (isTRUE(return_augmented)) {
      ipw_num[eval_idx] <- comp$ipw_num
      ipw_den[eval_idx] <- comp$ipw_den
      mi_aug[eval_idx] <- comp$mi_aug
      mi_den[eval_idx] <- comp$mi_den
    }
  }

  list(score = score, ipw_num = ipw_num, ipw_den = ipw_den,
       mi_aug = mi_aug, mi_den = mi_den)
}

.linearized_se <- function(gamma_hat, theta_ipw, theta_mi, inp, bw, fold_id,
                           normalized = TRUE) {
  Nhat <- sum(inp$delta_a * inp$w_a)
  h <- max(1e-3, 1e-3 * abs(gamma_hat))

  cf0 <- .crossfit_contrib(gamma_hat, inp, bw, fold_id, return_augmented = TRUE)
  cfp <- .crossfit_contrib(gamma_hat + h, inp, bw, fold_id, return_augmented = TRUE)
  cfm <- .crossfit_contrib(gamma_hat - h, inp, bw, fold_id, return_augmented = TRUE)

  J <- (sum(cfp$score, na.rm = TRUE) - sum(cfm$score, na.rm = TRUE)) / (2 * h) / Nhat
  if (!is.finite(J) || abs(J) < 1e-6) J <- sign(J %||% 1) * 1e-6

  if (isTRUE(normalized)) {
    theta_ipw_cf <- sum(cf0$ipw_num, na.rm = TRUE) / sum(cf0$ipw_den, na.rm = TRUE)
  } else {
    theta_ipw_cf <- sum(cf0$ipw_num, na.rm = TRUE) / Nhat
  }
  theta_mi_cf <- sum(cf0$mi_aug, na.rm = TRUE) / Nhat

  G_ipw <- (sum(cfp$ipw_num, na.rm = TRUE) - sum(cfm$ipw_num, na.rm = TRUE)) / (2 * h) / Nhat
  G_mi <- (sum(cfp$mi_aug, na.rm = TRUE) - sum(cfm$mi_aug, na.rm = TRUE)) / (2 * h) / Nhat

  IF_gam <- -cf0$score / J
  if (isTRUE(normalized)) {
    IF_ipw <- cf0$ipw_num - cf0$ipw_den * theta_ipw_cf - (G_ipw / J) * cf0$score
  } else {
    IF_ipw <- cf0$ipw_num - inp$delta_a * inp$w_a * theta_ipw - (G_ipw / J) * cf0$score
  }
  IF_mi <- cf0$mi_aug - cf0$mi_den * theta_mi_cf - (G_mi / J) * cf0$score

  V <- function(x) sqrt(sum(x^2, na.rm = TRUE) / Nhat^2)
  list(
    se = c(gamma = V(IF_gam), ipw = V(IF_ipw), mi = V(IF_mi)),
    diagnostics = list(J = J, G_ipw = G_ipw, G_mi = G_mi,
                       theta_ipw_cf = theta_ipw_cf, theta_mi_cf = theta_mi_cf)
  )
}

#' @export
print.ppml_fit <- function(x, ...) {
  cat("Semiparametric PS data-integration fit\n")
  cat("  n: ", x$n, "  Nhat: ", format(round(x$Nhat, 3), nsmall = 0), "\n", sep = "")
  cat("  x1 kernel: ", x$x1_kernel, "\n", sep = "")
  cat("  gamma: ", format(round(x$gamma, 6), nsmall = 6), "\n", sep = "")
  cat("  mu_ipw: ", format(round(x$mu_ipw, 6), nsmall = 6), "\n", sep = "")
  cat("  mu_mi:  ", format(round(x$mu_mi, 6), nsmall = 6), "\n", sep = "")
  if (!is.null(x$se)) {
    cat("  SE: gamma=", format(round(x$se["gamma"], 6), nsmall = 6),
        ", ipw=", format(round(x$se["ipw"], 6), nsmall = 6),
        ", mi=", format(round(x$se["mi"], 6), nsmall = 6), "\n", sep = "")
  }
  invisible(x)
}

#' @export
summary.ppml_fit <- function(object, ...) {
  tab <- data.frame(
    estimand = c("gamma", "mu_ipw", "mu_mi"),
    estimate = c(object$gamma, object$mu_ipw, object$mu_mi),
    se = if (is.null(object$se)) NA_real_ else c(object$se["gamma"], object$se["ipw"], object$se["mi"]),
    row.names = NULL
  )
  out <- list(call = object$call, estimates = tab,
              gamma_by_fold = object$gamma_by_fold,
              fold_status = object$fold_status,
              diagnostics = object$diagnostics,
              x1_kernel = object$x1_kernel,
              n = object$n, Nhat = object$Nhat)
  class(out) <- "summary.ppml_fit"
  out
}

#' @export
print.summary.ppml_fit <- function(x, ...) {
  cat("Summary of semiparametric PS data-integration fit\n\n")
  print(x$estimates, row.names = FALSE)
  cat("\nFold-level gamma estimates:\n")
  print(x$gamma_by_fold)
  invisible(x)
}
