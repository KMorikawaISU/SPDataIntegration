test_that("simulate_mnar returns a usable sample", {
  sim <- simulate_mnar("MNAR-I", N = 300, nA = 60, exp_nB = 45, seed = 1)
  expect_true(is.data.frame(sim$sample))
  expect_true(all(c("x1", "x2", "y_obs", "delta_a", "delta_b", "w_a") %in% names(sim$sample)))
  expect_true(is.finite(sim$truth$mu))
})

test_that("ppml_fit smoke test runs on a small sample", {
  skip_on_cran()
  sim <- simulate_mnar("MNAR-I", N = 300, nA = 60, exp_nB = 45, seed = 2)
  fit <- ppml_fit(sim$sample, x1 = "x1", x2 = "x2", y = "y_obs",
                  delta_b = "delta_b", delta_a = "delta_a", weights_a = "w_a",
                  K = 2, se = FALSE, x1_kernel = "discrete", seed = 1)
  expect_s3_class(fit, "ppml_fit")
  expect_true(is.finite(fit$gamma))
  expect_true(is.finite(fit$mu_ipw))
  expect_true(is.finite(fit$mu_mi))
})
