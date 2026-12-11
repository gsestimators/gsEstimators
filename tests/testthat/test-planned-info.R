# Planned information for the ubc-MLE after an early stop ------------------------
#
# The ubc-MLE averages the MLE over every stage the trial could stop at, so a
# trial that stopped early needs the information at the stages it never
# reached. gs_estimate() takes it as planned cumulative sample sizes (or
# information fractions) through `planned`.

stop1 <- design_normal_parallel(mu_c = "3", mu_e = "6.5", n_c = "34",
                                n_e = "34", var_c = "25", var_e = "25")
stop1_ubc <- function(planned, max_stage = 2, upper = "2.797",
                      lower = "-Inf") {
  gs_estimate(stop1, "ubc_mle", stage = 1, max_stage = max_stage,
              lower = lower, upper = upper, search = "-10,10",
              planned = planned)
}

test_that("planned sample sizes give the ubc-MLE with the full information", {
  info <- c((25 / 34 + 25 / 34)^-1, (25 / 78 + 25 / 78)^-1)
  direct <- ubc_MLE(mle = 3.5, stage = 1, max_stage = 2, info_vector = info,
                    c_region = matrix(c(-Inf, 2.797), nrow = 1),
                    theta_lower = -10, theta_upper = 10)
  expect_equal(stop1_ubc("34, 78"), direct, tolerance = 1e-6)
  # Below the MLE: stopping early for efficacy biases the MLE upwards
  expect_lt(stop1_ubc("34, 78"), 3.5)
})

test_that("only the ratios of the planned values matter", {
  expect_equal(stop1_ubc("68, 156"), stop1_ubc("34, 78"), tolerance = 1e-6)
  expect_equal(stop1_ubc(c(34 / 78, 1)), stop1_ubc("34, 78"), tolerance = 1e-6)
})

test_that("an early stop without valid planned values gives clear errors", {
  expect_match(stop1_ubc(NULL), "needs the planned", all = FALSE)
  expect_match(stop1_ubc(""), "needs the planned", all = FALSE)
  expect_match(stop1_ubc("34"), "one value per stage", all = FALSE)
  expect_match(stop1_ubc("78, 34"), "must be increasing", all = FALSE)
  expect_match(stop1_ubc("0, 78"), "must be positive", all = FALSE)
  expect_match(stop1_ubc("34, abc"), "must all be numbers", all = FALSE)
})

test_that("planned values are not needed at the final stage", {
  d <- design_normal_parallel(mu_c = "3, 2.8", mu_e = "5.2, 6",
                              n_c = "34, 78", n_e = "34, 78", var_c = "25",
                              var_e = "25")
  run <- function(planned) {
    gs_estimate(d, "ubc_mle", stage = 2, max_stage = 2, lower = "-Inf",
                upper = "2.797", search = "-10,10", planned = planned)
  }
  expect_true(is.numeric(run(NULL)))
  expect_identical(run("1, 2"), run(NULL))
})

test_that("the observed information is kept for the stages reached", {
  expect_equal(full_info(c(10, 20), c(1, 2, 4), stage = 2, max_stage = 3),
               c(10, 20, 40))
  expect_equal(full_info(c(10, 20, 30), NULL, stage = 3, max_stage = 3),
               c(10, 20, 30))
})
