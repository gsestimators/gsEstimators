# z1_conditional_dsnorm() against the old eps version, plus a check that it
# integrates to 1 over the stage 1 continuation region.
#
# pmvnorm() uses randomised quasi-Monte Carlo for 3 or more dimensions, so each
# test sets a seed to make the reference values reproducible.
#
# About the reference: the old version puts an eps x eps box (eps = 1e-5)
# around (z1, z), so the probability it differences is about 1e-10 times the
# density and loses digits to rounding. When the density of reaching stage k
# with Z_k = z is small, its error grows to several percent, and in the far
# tails it can go negative. Those cases say nothing about the new version, so
# the comparison skips z values where that joint density is below 1e-2, and
# compares on an absolute scale. Checked against an exact conditional normal
# calculation, the old version is within about 3e-5 on the cases that remain.

z1_min_density <- 1e-2

# Joint density of (Z_1, ..., Z_(k-1)) in C and Z_k = z: the denominator of
# the conditional density.
z1_joint_density <- function(z, stage, d, theta) {
  dsnorm_eps_reference(x = z, stage = stage, max_stage = stage,
                       c_region = d$c_region[seq_len(stage - 1), , drop = FALSE],
                       info_vector = d$info_vector[seq_len(stage)],
                       theta = theta)
}

# z1 values inside the stage 1 continuation region
z1_grid <- function(d, n = 6) {
  lo <- max(d$c_region[1, 1], -3)
  hi <- d$c_region[1, 2]
  seq(lo, hi, length.out = n + 2)[2:(n + 1)]
}

test_that("z1_conditional_dsnorm matches the old eps version on every stage", {
  set.seed(20261211)
  n_compared <- 0

  for (design_name in names(density_designs)) {
    d <- density_designs[[design_name]]
    for (stage in 2:d$max_stage) for (theta in density_thetas) {
      for (z in density_z_values) {
        if (z1_joint_density(z, stage, d, theta) < z1_min_density) next
        for (z1 in z1_grid(d)) {
          new <- z1_conditional_dsnorm(z1 = z1, z = z, stage = stage,
                                       max_stage = d$max_stage,
                                       c_region = d$c_region,
                                       info_vector = d$info_vector,
                                       theta = theta)
          old <- z1_conditional_dsnorm_eps_reference(
            z1 = z1, z = z, stage = stage, max_stage = d$max_stage,
            c_region = d$c_region, info_vector = d$info_vector,
            theta = theta)
          expect_lt(abs(new - old), 1e-4,
                    label = density_case_label(design_name, stage = stage,
                                               theta = theta, z = z,
                                               z1 = z1))
          n_compared <- n_compared + 1
        }
      }
    }
  }

  # Guard against the density filter quietly skipping most of the grid
  expect_gt(n_compared, 200)
})

test_that("z1_conditional_dsnorm integrates to 1 over the stage 1 continuation region", {
  set.seed(20261211)

  for (design_name in names(density_designs)) {
    d <- density_designs[[design_name]]
    for (stage in 2:d$max_stage) for (theta in density_thetas) {
      for (z in density_z_values) {
        if (z1_joint_density(z, stage, d, theta) < z1_min_density) next
        f <- function(x) vapply(x, function(xi) {
          z1_conditional_dsnorm(z1 = xi, z = z, stage = stage,
                                max_stage = d$max_stage,
                                c_region = d$c_region,
                                info_vector = d$info_vector, theta = theta)
        }, numeric(1))
        # Without the earlier stopping bounds, Z_1 given Z_k = z is
        # normal with the mean and sd below. The density is negligible more
        # than 8 sd away, so the limits are cut there to keep integrate()
        # off the long flat tails.
        info <- d$info_vector
        r <- sqrt(info[1] / info[stage])
        cond_mean <- theta * sqrt(info[1]) +
          r * (z - theta * sqrt(info[stage]))
        cond_sd <- sqrt(1 - r^2)
        lower <- max(d$c_region[1, 1], cond_mean - 8 * cond_sd)
        upper <- min(d$c_region[1, 2], cond_mean + 8 * cond_sd)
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
