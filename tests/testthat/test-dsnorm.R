# dsnorm() against the old eps version, plus a total probability check.
#
# pmvnorm() uses randomised quasi-Monte Carlo for 3 or more dimensions, so each
# test sets a seed to make the reference values reproducible.

test_that("dsnorm matches the old eps version on every stage", {
  set.seed(20261211)

  for (design_name in names(density_designs)) {
    d <- density_designs[[design_name]]
    for (stage in seq_len(d$max_stage)) for (theta in density_thetas) {
      for (z in density_z_values) {
        new <- dsnorm(x = z, stage = stage, max_stage = d$max_stage,
                      c_region = d$c_region, info_vector = d$info_vector,
                      theta = theta)
        old <- dsnorm_eps_reference(x = z, stage = stage,
                                    max_stage = d$max_stage,
                                    c_region = d$c_region,
                                    info_vector = d$info_vector,
                                    theta = theta)
        # expect_equal compares relatively, and absolutely for values below
        # the tolerance, which covers far-tail values where eps underflows.
        expect_equal(new, old, tolerance = 1e-4,
                     label = density_case_label(design_name, stage = stage,
                                                theta = theta, z = z))
      }
    }
  }
})

test_that("dsnorm is zero inside the continuation region before the last stage", {
  for (design_name in names(density_designs)) {
    d <- density_designs[[design_name]]
    for (stage in seq_len(d$max_stage - 1)) for (theta in density_thetas) {
      lo <- max(d$c_region[stage, 1], -3)
      inside <- seq(lo, d$c_region[stage, 2], length.out = 5)[2:4]
      for (z in inside) {
        expect_equal(
          dsnorm(x = z, stage = stage, max_stage = d$max_stage,
                 c_region = d$c_region, info_vector = d$info_vector,
                 theta = theta),
          0,
          label = density_case_label(design_name, stage = stage,
                                     theta = theta, z = z))
      }
    }
  }
})

test_that("dsnorm integrates to 1 over all stopping outcomes", {
  set.seed(20261211)

  for (design_name in names(density_designs)) {
    d <- density_designs[[design_name]]
    for (theta in density_thetas) {
      density_at <- function(stage) {
        function(x) vapply(x, function(xi) {
          dsnorm(x = xi, stage = stage, max_stage = d$max_stage,
                 c_region = d$c_region, info_vector = d$info_vector,
                 theta = theta)
        }, numeric(1))
      }
      # Z_k has unit variance, so +/- 10 around its mean holds all but about
      # 1e-23 of the mass. Finite limits keep integrate() stable.
      integrate_piece <- function(f, stage, lower, upper) {
        centre <- theta * sqrt(d$info_vector[stage])
        lower <- max(lower, centre - 10)
        upper <- min(upper, centre + 10)
        if (lower >= upper) return(0)
        # The old version is noisy at the 1e-6 level, which can make
        # integrate() stop with a roundoff warning even though the value is
        # fine. The expect_equal below is the real check, so don't stop.
        integrate(f, lower = lower, upper = upper, subdivisions = 200L,
                  stop.on.error = FALSE)$value
      }

      total <- 0
      # Stopping regions at the interim stages
      for (stage in seq_len(d$max_stage - 1)) {
        f <- density_at(stage)
        total <- total +
          integrate_piece(f, stage, -Inf, d$c_region[stage, 1]) +
          integrate_piece(f, stage, d$c_region[stage, 2], Inf)
      }
      # Whole real line at the final stage
      total <- total +
        integrate_piece(density_at(d$max_stage), d$max_stage, -Inf, Inf)

      expect_equal(total, 1, tolerance = 1e-4,
                   label = density_case_label(design_name, theta = theta))
    }
  }
})
