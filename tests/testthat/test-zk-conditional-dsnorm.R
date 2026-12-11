# zk_conditional_dsnorm() against the old eps version, plus a check that it
# integrates to 1 over the previous stage's continuation region.
#
# pmvnorm() uses randomised quasi-Monte Carlo for 3 or more dimensions, so each
# test sets a seed to make the reference values reproducible.
#
# About the reference: the old version puts an eps x eps box (eps = 1e-5)
# around (zk, z), so the probability it differences is about 1e-10 times the
# density and loses digits to rounding. When the density of reaching stage k
# with Z_k = z is small, its error grows to several percent, and in the far
# tails it can go negative. Those cases say nothing about the new version, so
# the comparison skips z values where that joint density is below 1e-2, and
# compares on an absolute scale. Checked against an exact conditional normal
# calculation, the old version is within about 3e-5 on the cases that remain.

zk_min_density <- 1e-2

# Joint density of (Z_1, ..., Z_(k-1)) in C and Z_k = z: the denominator of
# the conditional density.
zk_joint_density <- function(z, stage, d, theta) {
  dsnorm_eps_reference(x = z, stage = stage, max_stage = stage,
                       c_region = d$c_region[seq_len(stage - 1), , drop = FALSE],
                       info_vector = d$info_vector[seq_len(stage)],
                       theta = theta)
}

# zk values inside the continuation region of stage k - 1
zk_grid <- function(d, stage, n = 6) {
  lo <- max(d$c_region[stage - 1, 1], -3)
  hi <- d$c_region[stage - 1, 2]
  seq(lo, hi, length.out = n + 2)[2:(n + 1)]
}

test_that("zk_conditional_dsnorm matches the old eps version on every stage", {
  set.seed(20261211)
  n_compared <- 0

  for (design_name in names(density_designs)) {
    d <- density_designs[[design_name]]
    for (stage in 2:d$max_stage) for (theta in density_thetas) {
      for (z in density_z_values) {
        if (zk_joint_density(z, stage, d, theta) < zk_min_density) next
        for (zk in zk_grid(d, stage)) {
          new <- zk_conditional_dsnorm(zk = zk, z = z, stage = stage,
                                       max_stage = d$max_stage,
                                       c_region = d$c_region,
                                       info_vector = d$info_vector,
                                       theta = theta)
          old <- zk_conditional_dsnorm_eps_reference(
            zk = zk, z = z, stage = stage, max_stage = d$max_stage,
            c_region = d$c_region, info_vector = d$info_vector,
            theta = theta)
          expect_lt(abs(new - old), 1e-4,
                    label = density_case_label(design_name, stage = stage,
                                               theta = theta, z = z,
                                               zk = zk))
          n_compared <- n_compared + 1
        }
      }
    }
  }

  # Guard against the density filter quietly skipping most of the grid
  expect_gt(n_compared, 200)
})

test_that("zk_conditional_dsnorm at stage 1 is the stage 1 normal density", {
  d <- density_designs$musec_2_stage_futility
  for (theta in density_thetas) for (zk in c(-2, 0, 1.5, 3)) {
    expect_equal(
      zk_conditional_dsnorm(zk = zk, z = zk, stage = 1, max_stage = 2,
                            c_region = d$c_region,
                            info_vector = d$info_vector, theta = theta),
      dnorm(zk - theta * sqrt(d$info_vector[1])),
      tolerance = 1e-4,
      label = density_case_label("musec_2_stage_futility", theta = theta,
                                 zk = zk))
  }
})

test_that("zk_conditional_dsnorm integrates to 1 over the previous continuation region", {
  set.seed(20261211)

  for (design_name in names(density_designs)) {
    d <- density_designs[[design_name]]
    for (stage in 2:d$max_stage) for (theta in density_thetas) {
      for (z in density_z_values) {
        if (zk_joint_density(z, stage, d, theta) < zk_min_density) next
        f <- function(x) vapply(x, function(xi) {
          zk_conditional_dsnorm(zk = xi, z = z, stage = stage,
                                max_stage = d$max_stage,
                                c_region = d$c_region,
                                info_vector = d$info_vector, theta = theta)
        }, numeric(1))
        # Without the earlier stopping bounds, Z_(k-1) given Z_k = z is
        # normal with the mean and sd below. The density is negligible more
        # than 8 sd away, so the limits are cut there to keep integrate()
        # off the long flat tails.
        info <- d$info_vector
        r <- sqrt(info[stage - 1] / info[stage])
        cond_mean <- theta * sqrt(info[stage - 1]) +
          r * (z - theta * sqrt(info[stage]))
        cond_sd <- sqrt(1 - r^2)
        lower <- max(d$c_region[stage - 1, 1], cond_mean - 8 * cond_sd)
        upper <- min(d$c_region[stage - 1, 2], cond_mean + 8 * cond_sd)
        # The old version is noisy at the 1e-6 level, which can make
        # integrate() stop with a roundoff warning even though the value is
        # fine. The expect_equal below is the real check, so don't stop.
        total <- integrate(f, lower = lower, upper = upper,
                           subdivisions = 200L,
                           stop.on.error = FALSE)$value
        expect_equal(total, 1, tolerance = 1e-4,
                     label = density_case_label(design_name, stage = stage,
                                                theta = theta, z = z))
      }
    }
  }
})
