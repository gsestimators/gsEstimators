# The paired design had no estimator functions before the refactor (the app
# called functions that did not exist). A paired trial is a single arm trial on
# the within-pair differences, so both designs must give the same answers.

test_that("paired design matches a single arm design on the differences", {
  paired <- list(design = "normal_paired", stage = 2, max_stage = 2,
                 lower = "-Inf", upper = "2.797", stage_conditional = 2,
                 search = "-10,10",
                 data = list(mu_e = "5.2, 6", mu_c = "3, 2.8", n = "34, 78",
                             var = "25"))
  diffs <- paired
  diffs$design <- "normal_single"
  diffs$data <- list(mu = "2.2, 3.2", mu_null = "0", n_e = "34, 78",
                     var = "25")

  for (est in estimator_ids) {
    expect_equal(run_case(paired, est), run_case(diffs, est),
                 tolerance = 1e-10, info = est)
  }
})

test_that("designs accept numbers as well as comma separated strings", {
  a <- design_normal_parallel(mu_c = c(3, 2.8), mu_e = c(5.2, 6),
                              n_c = c(34, 78), n_e = c(34, 78), var_c = 25,
                              var_e = 25)
  b <- design_normal_parallel(mu_c = "3, 2.8", mu_e = "5.2, 6",
                              n_c = "34, 78", n_e = "34, 78", var_c = "25",
                              var_e = "25")
  expect_identical(a$stats(), b$stats())
  expect_identical(a$mle(2), b$mle(2))
})

test_that("unknown estimator names are rejected", {
  d <- design_normal_single(mu = 1, mu_null = 0, n_e = 10, var = 1)
  expect_error(gs_estimate(d, "not_an_estimator", stage = 1, max_stage = 1))
})
