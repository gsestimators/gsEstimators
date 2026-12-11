design <- list(
  max_stage   = 3,
  info_vector = c(1, 2, 3),
  c_region    = rbind(c(-1, 2.5), c(-0.5, 2.2))  # continuation region for stages 1 and 2
)

test_that("stage 1 UMVUE equals MLE", {
  expect_equal(umvue(1, 3, design$c_region, design$info_vector, z = 2),
               2 / sqrt(1))
})

test_that("UMVUE matches old eps version", {
  for (k in 2:3) for (z in c(-1, 0.5, 2.4, 3)) {
    expect_equal(
      umvue(k, design$max_stage, design$c_region, design$info_vector, z),
      umvue_eps_reference(k, design$max_stage, design$c_region, design$info_vector, z),
      tolerance = 1e-4, label = paste("k =", k, "z =", z))
  }
})
