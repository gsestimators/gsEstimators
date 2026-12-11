# Density of Z_1 given the trial stopped at stage k with Z_k = z (used by umvue)
#
# Reaching stage k means Z_1, ..., Z_(k-1) each stayed in their continuation
# region. With that box (Z_k left free, since z is a point we plug in):
#
#   f(z1 | k, z) = f(Z_1 = z1, Z_k = z | box) / f(Z_k = z | box)
#
# P(box) cancels between the two truncated densities, and the result is a
# proper density in z1 on c_region[1, ] (zero outside it).
z1_conditional_dsnorm <- function(z1, z, stage, max_stage, c_region = NULL,
                                  info_vector, theta) {

  if (stage < 2) {
    stop("z1_conditional_dsnorm() needs stage >= 2")
  }

  idx   <- seq_len(stage)
  mu    <- theta * sqrt(info_vector[idx])
  sigma <- create_correlation_matrix(info_vector[idx])
  lower <- c(c_region[seq_len(stage - 1), 1], -Inf)
  upper <- c(c_region[seq_len(stage - 1), 2],  Inf)

  denom <- tmvtnorm::dtmvnorm.marginal(xn = z, n = stage, mean = mu,
                                       sigma = sigma, lower = lower,
                                       upper = upper)

  num <- vapply(z1, function(x) {
    tmvtnorm::dtmvnorm.marginal2(xq = x, xr = z, q = 1, r = stage, mean = mu,
                                 sigma = sigma, lower = lower, upper = upper)
  }, numeric(1))

  as.numeric(num / denom)
}
