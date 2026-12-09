# cmle() used to call dsnorm() with an argument `k` that dsnorm() does not take

test_that("cmle runs and equals z / sqrt(I) for a single stage", {
  est <- gsEstimators:::cmle(stage = 1, max_stage = 1, c_region = NULL,
                             info_vector = 4, z = 1.5, theta_lower = -2,
                             theta_upper = 2)
  expect_equal(est, 1.5 / 2, tolerance = 1e-4)
})

test_that("cmle runs for a two stage design that reached the final stage", {
  set.seed(2026)
  est <- gsEstimators:::cmle(stage = 2, max_stage = 2,
                             c_region = matrix(c(-Inf, 2.797), ncol = 2),
                             info_vector = c(10, 20), z = 2.5,
                             theta_lower = -2, theta_upper = 2)
  expect_true(is.numeric(est) && length(est) == 1)
  expect_gt(est, -2)
  expect_lt(est, 2)
})
