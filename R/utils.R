# Internal utilities ---------------------------------------------------------

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

.safe_exp <- function(x, bound = 35) {
  exp(pmax(pmin(x, bound), -bound))
}

.as_matrix <- function(x, name, n = NULL, allow_null = FALSE) {
  if (is.null(x)) {
    if (allow_null) {
      if (is.null(n)) return(matrix(numeric(0), nrow = 0, ncol = 0))
      return(matrix(numeric(0), nrow = n, ncol = 0))
    }
    stop(name, " must not be NULL.", call. = FALSE)
  }

  if (is.data.frame(x)) {
    # model.matrix handles factors and character variables in a reproducible way.
    mm <- stats::model.matrix(~ . - 1, data = x)
  } else if (is.factor(x) || is.character(x)) {
    mm <- stats::model.matrix(~ x - 1)
    colnames(mm) <- sub("^x", paste0(name, "_"), colnames(mm))
  } else {
    mm <- as.matrix(x)
  }

  storage.mode(mm) <- "double"
  if (is.null(dim(mm))) mm <- matrix(mm, ncol = 1)
  if (!is.null(n) && nrow(mm) != n) {
    stop(name, " must have ", n, " rows.", call. = FALSE)
  }
  if (ncol(mm) == 0L && !allow_null) {
    stop(name, " must contain at least one column.", call. = FALSE)
  }
  mm
}

.resolve_arg <- function(data, x, name) {
  if (missing(x) || is.null(x)) return(NULL)
  if (is.character(x) && length(x) >= 1L && !is.null(data)) {
    miss <- setdiff(x, names(data))
    if (length(miss) > 0L) {
      stop(name, " contains column(s) not found in data: ",
           paste(miss, collapse = ", "), call. = FALSE)
    }
    out <- data[, x, drop = FALSE]
    if (length(x) == 1L) out <- out[[1L]]
    return(out)
  }
  x
}

.prepare_inputs <- function(data = NULL, x1, x2, y, delta_b, delta_a,
                            pi_a = NULL, weights_a = NULL,
                            x1_kernel = c("auto", "discrete", "continuous"),
                            standardize = TRUE) {
  x1_kernel <- match.arg(x1_kernel)

  x1_raw <- .resolve_arg(data, x1, "x1")
  x2_raw <- .resolve_arg(data, x2, "x2")
  y_raw  <- .resolve_arg(data, y,  "y")
  db_raw <- .resolve_arg(data, delta_b, "delta_b")
  da_raw <- .resolve_arg(data, delta_a, "delta_a")
  pa_raw <- .resolve_arg(data, pi_a, "pi_a")
  wa_raw <- .resolve_arg(data, weights_a, "weights_a")

  if (is.null(y_raw) || is.null(db_raw) || is.null(da_raw)) {
    stop("y, delta_b, and delta_a must be supplied.", call. = FALSE)
  }

  n <- length(y_raw)
  x1 <- .as_matrix(x1_raw, "x1", n = n)
  x2 <- .as_matrix(x2_raw, "x2", n = n)

  y <- as.numeric(y_raw)
  delta_b <- as.numeric(db_raw)
  delta_a <- as.numeric(da_raw)

  if (length(delta_b) != n || length(delta_a) != n) {
    stop("delta_b and delta_a must have the same length as y.", call. = FALSE)
  }
  if (any(!delta_b %in% c(0, 1), na.rm = TRUE) || any(!delta_a %in% c(0, 1), na.rm = TRUE)) {
    stop("delta_b and delta_a must be 0/1 indicators.", call. = FALSE)
  }
  if (any(delta_b == 1 & !is.finite(y))) {
    stop("y must be observed and finite for all units with delta_b == 1.", call. = FALSE)
  }

  # The C++ backend multiplies y by delta_b, but NaN * 0 can still propagate.
  y_work <- y
  y_work[!is.finite(y_work)] <- 0

  if (!is.null(wa_raw)) {
    w_a <- as.numeric(wa_raw)
  } else if (!is.null(pa_raw)) {
    pi_a_vec <- as.numeric(pa_raw)
    if (any(pi_a_vec[delta_a == 1] <= 0 | !is.finite(pi_a_vec[delta_a == 1]))) {
      stop("pi_a must be positive and finite for delta_a == 1.", call. = FALSE)
    }
    w_a <- 1 / pi_a_vec
  } else {
    warning("Neither pi_a nor weights_a was supplied; using unit probability-sample weights.",
            call. = FALSE)
    w_a <- rep(1, n)
  }
  if (length(w_a) != n) stop("weights_a/pi_a must have the same length as y.", call. = FALSE)
  w_a[!is.finite(w_a)] <- 0

  if (x1_kernel == "auto") {
    # Treat x1 as discrete when the number of unique row patterns is small relative to n.
    key <- do.call(paste, as.data.frame(round(x1, 10)))
    nunique <- length(unique(key))
    x1_kernel <- if (nunique <= min(1000L, max(10L, floor(0.2 * n)))) "discrete" else "continuous"
  }

  center_scale <- list(x1_center = rep(0, ncol(x1)), x1_scale = rep(1, ncol(x1)),
                       x2_center = rep(0, ncol(x2)), x2_scale = rep(1, ncol(x2)))

  if (isTRUE(standardize)) {
    if (x1_kernel == "continuous") {
      center_scale$x1_center <- colMeans(x1, na.rm = TRUE)
      center_scale$x1_scale <- apply(x1, 2, stats::sd, na.rm = TRUE)
      center_scale$x1_scale[!is.finite(center_scale$x1_scale) | center_scale$x1_scale <= 0] <- 1
      x1 <- sweep(sweep(x1, 2, center_scale$x1_center, "-"), 2, center_scale$x1_scale, "/")
    }
    center_scale$x2_center <- colMeans(x2, na.rm = TRUE)
    center_scale$x2_scale <- apply(x2, 2, stats::sd, na.rm = TRUE)
    center_scale$x2_scale[!is.finite(center_scale$x2_scale) | center_scale$x2_scale <= 0] <- 1
    x2 <- sweep(sweep(x2, 2, center_scale$x2_center, "-"), 2, center_scale$x2_scale, "/")
  }

  list(
    x1 = x1, x2 = x2, y = y, y_work = y_work,
    delta_b = delta_b, delta_a = delta_a, w_a = w_a,
    n = n, x1_kernel = x1_kernel, x1_discrete = identical(x1_kernel, "discrete"),
    standardize = standardize, center_scale = center_scale
  )
}

.make_folds <- function(delta_a, delta_b, K = 5L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- length(delta_a)
  K <- as.integer(K)
  if (!is.finite(K) || K < 2L) stop("K must be at least 2.", call. = FALSE)

  fold_id <- integer(n)
  strata <- interaction(delta_a, delta_b, drop = TRUE)
  for (lev in levels(strata)) {
    idx <- which(strata == lev)
    if (length(idx) == 0L) next
    fold_id[idx] <- sample(rep_len(seq_len(K), length(idx)))
  }
  fold_id
}

.default_bandwidth <- function(x1, x2, x1_discrete, h1 = NULL, h2 = NULL) {
  n <- nrow(x1)
  if (is.null(h1)) {
    if (x1_discrete) {
      h1 <- rep(1, ncol(x1))
    } else {
      d1 <- max(1L, ncol(x1))
      h1 <- apply(x1, 2, stats::sd, na.rm = TRUE) * n^(-1 / (4 + d1))
    }
  }
  if (is.null(h2)) {
    d2 <- max(1L, ncol(x2))
    h2 <- apply(x2, 2, stats::sd, na.rm = TRUE) * n^(-1 / (4 + d2))
  }
  h1 <- as.numeric(h1)
  h2 <- as.numeric(h2)
  if (length(h1) == 1L && ncol(x1) > 1L) h1 <- rep(h1, ncol(x1))
  if (length(h2) == 1L && ncol(x2) > 1L) h2 <- rep(h2, ncol(x2))
  if (length(h1) != ncol(x1)) stop("bandwidth_x1 has incompatible length.", call. = FALSE)
  if (length(h2) != ncol(x2)) stop("bandwidth_x2 has incompatible length.", call. = FALSE)
  h1[!is.finite(h1) | h1 <= 0] <- 1
  h2[!is.finite(h2) | h2 <= 0] <- 1
  list(h1 = h1, h2 = h2)
}

.solve_gamma_bounded <- function(f, lower = -1, upper = 1, grid_size = 41L) {
  grid <- seq(lower, upper, length.out = grid_size)
  vals <- vapply(grid, function(g) {
    out <- tryCatch(f(g), error = function(e) NA_real_)
    if (!is.finite(out)) NA_real_ else out
  }, numeric(1))
  ok <- which(is.finite(vals))
  if (length(ok) < 2L) return(list(gamma = NA_real_, status = "no_finite_values"))

  # Prefer a bracket where the score crosses zero.
  for (j in seq_len(length(grid) - 1L)) {
    if (!is.finite(vals[j]) || !is.finite(vals[j + 1L])) next
    if (vals[j] == 0) return(list(gamma = grid[j], status = "exact_grid_root"))
    if (vals[j] * vals[j + 1L] < 0) {
      out <- tryCatch(stats::uniroot(f, lower = grid[j], upper = grid[j + 1L]),
                      error = function(e) NULL)
      if (!is.null(out)) return(list(gamma = out$root, status = "root"))
    }
  }

  obj <- function(g) {
    val <- tryCatch(f(g), error = function(e) NA_real_)
    if (!is.finite(val)) 1e100 else val^2
  }
  opt <- stats::optimize(obj, interval = c(lower, upper))
  list(gamma = opt$minimum, status = "minimum_score_square")
}
