# Literature and software reference values -----------------------------------
#
# Worked examples from notes/estimator_reference_values.md (11 Dec 2026):
#   1. MUSEC trial, Robertson et al. (2023) Stat Med 42:2496, Tables 3-4.
#   2. rpact 3.3.4 test suite values for the MUE.
#   3. A 4-stage example from rpact getAnalysisResults(normalApproximation =
#      TRUE), plus independent integrations for UMVUE, UMVCUE and CMLE.
# See that note for where each number comes from.

# Example 1: MUSEC trial ----------------------------------------------------
# Robertson et al. (2023) Stat Med 42:2496, Section 4, Tables 3-4 (MUSEC trial)
musec <- local({
  pp1 <- 39 / 198; pp2 <- 63 / 277
  I1 <- 1 / (pp1 * (1 - pp1) * (1 / 97 + 1 / 101))
  I2 <- 1 / (pp2 * (1 - pp2) * (1 / 134 + 1 / 143))
  mle <- 42 / 143 - 21 / 134
  list(info = c(I1, I2), c_region = matrix(c(-Inf, 2.797), nrow = 1),
       z = mle * sqrt(I2), mle = mle)
})
# Published values are rounded to 4 dp; 1e-4 allows for that plus the authors' own numerical error.
tol <- 1e-4

test_that("MUSEC data reproduce the published z statistics", {
  expect_lt(abs(musec$z - 2.718), 5e-4)
  expect_lt(abs(0.1436183 * sqrt(musec$info[1]) - 2.540), 5e-4)
})

test_that("UMVUE matches Robertson et al. (2023) Table 4", {
  est <- umvue(stage = 2, max_stage = 2, c_region = musec$c_region,
               info_vector = musec$info, z = musec$z)
  expect_lt(abs(est - 0.1278), tol)
})

test_that("MUE matches Robertson et al. (2023) Table 4", {
  est <- mue(stage = 2, max_stage = 2, c_region = musec$c_region,
             info_vector = musec$info, z = musec$z,
             theta_lower = -1, theta_upper = 1)
  expect_lt(abs(est - 0.1341), tol)
})

test_that("UBC-MLE matches Robertson et al. (2023) Table 4", {
  est <- ubc_MLE(mle = musec$mle, stage = 2, max_stage = 2,
                 info_vector = musec$info, c_region = musec$c_region)
  expect_lt(abs(est - 0.1328), tol)
})

test_that("CMUE matches Robertson et al. (2023) Table 4", {
  est <- cmue(stage = 2, max_stage = 2, c_region = musec$c_region,
              info_vector = musec$info, z = musec$z,
              theta_lower = -1, theta_upper = 1)
  expect_lt(abs(est - 0.1851), tol)
})

test_that("CBC-MLE matches Robertson et al. (2023) Table 4", {
  est <- cbc_MLE(mle = musec$mle, stage = 2, max_stage = 2,
                 info_vector = musec$info, c_region = musec$c_region)
  expect_lt(abs(est - 0.1909), tol)
})

test_that("CMLE equals the CBC-MLE in Robertson et al. (2023) Table 4", {
  est <- cmle(stage = 2, max_stage = 2, c_region = musec$c_region,
              info_vector = musec$info, z = musec$z,
              theta_lower = -1, theta_upper = 1)
  expect_lt(abs(est - 0.1909), tol)
})

test_that("UMVCUE matches Robertson et al. (2023) Table 4", {
  est <- umvcue(stage = 2, max_stage = 2, c_region = musec$c_region,
                info_vector = musec$info, z = musec$z)
  expect_lt(abs(est - 0.1724), tol)
})

# Example 2: rpact test suite -----------------------------------------------
# rpact 3.3.4, tests/testthat/test-f_analysis_base_survival.R (x0 and x1)
test_that("MUE matches rpact: 2-stage WT(0.25), binding futility", {
  info <- c(0.4, 1) * 20 / 4
  cr <- matrix(c(0, 2.528089871), nrow = 1)
  est <- mue(stage = 2, max_stage = 2, c_region = cr, info_vector = info,
             z = 2.1, theta_lower = -3, theta_upper = 3)
  expect_equal(exp(est), 2.5476534, tolerance = 1e-5)
})

test_that("MUE matches rpact: 3-stage WT(0.25), non-binding futility", {
  set.seed(2026)
  info <- c(0.2, 0.4, 1) * 38 / 4                 # planned information rates
  cr <- cbind(c(-Inf, -Inf), c(3.036629675, 2.553491008))  # non-binding => -Inf
  est <- mue(stage = 3, max_stage = 3, c_region = cr, info_vector = info,
             z = 2.9, theta_lower = -3, theta_upper = 3)
  expect_equal(exp(est), 2.4764002, tolerance = 1e-4)
})

# Example 3: 4-stage design, stop at interim stage 3 ---------------------------
# rpact 3.3.4 getAnalysisResults(..., normalApproximation = TRUE), see notes
ex3 <- list(
  info = c(0.25, 0.5, 0.75) * (380 / 0.75) / 129.9327^2,
  c_region = cbind(rep(0.5244, 3), c(2.495848, 2.328709, 2.236177)),
  z = 2.795265
)
test_that("MUE matches rpact (normal approx), stop at interim stage 3 of 4", {
  set.seed(2026)
  est <- mue(stage = 3, max_stage = 4, c_region = ex3$c_region,
             info_vector = ex3$info, z = ex3$z, theta_lower = -50, theta_upper = 80)
  expect_equal(est + 25, 42.13287, tolerance = 1e-4)  # 3-D pmvnorm is randomised
})
# umvue() still uses the eps version of z1_conditional_dsnorm(), so at 3+
# stages its integral can occasionally fail with a roundoff error.
test_that("UMVUE matches independent integration, stop at interim stage 3 of 4", {
  set.seed(2026)
  est <- umvue(stage = 3, max_stage = 4, c_region = ex3$c_region,
               info_vector = ex3$info, z = ex3$z)
  expect_equal(est + 25, 41.43173, tolerance = 1e-4)
})
test_that("UMVCUE matches independent integration, stop at interim stage 3 of 4", {
  set.seed(2026)
  est <- umvcue(stage = 3, max_stage = 4, c_region = ex3$c_region,
                info_vector = ex3$info, z = ex3$z)
  expect_equal(est + 25, 50.21144, tolerance = 1e-4)
})
# Independent value 44.05986 (two pmvnorm algorithms agree). With the eps
# version of dsnorm() this was noisy (43.95 to 44.21), hence the loose tolerance.
test_that("CMLE roughly matches independent maximisation, stop at interim stage 3 of 4", {
  set.seed(2026)
  est <- cmle(stage = 3, max_stage = 4, c_region = ex3$c_region,
              info_vector = ex3$info, z = ex3$z, theta_lower = -50, theta_upper = 80)
  expect_equal(est + 25, 44.05986, tolerance = 1e-2)
})
