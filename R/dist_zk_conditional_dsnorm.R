# Density of Z_(k-1) given the trial stopped at stage k with Z_k = z (used by
# umvcue)
#
# Same box as z1_conditional_dsnorm(): Z_1, ..., Z_(k-1) in their continuation
# regions, Z_k free.
#
#   f(z_(k-1) | k, z) = f(Z_(k-1) = zk, Z_k = z | box) / f(Z_k = z | box)
#
# P(box) cancels, and the result is a proper density in zk on
# c_region[stage - 1, ] (zero outside it). At stage 1 there is no earlier
# stage, so it returns the stage 1 normal density of zk.
zk_conditional_dsnorm <- function(zk, z = NULL, stage, max_stage,
                                  c_region = NULL, info_vector, theta) {

  if (stage == 1) {
    return(dnorm(zk, mean = theta * sqrt(info_vector[1])))
  }

  idx   <- seq_len(stage)
  mu    <- theta * sqrt(info_vector[idx])
  sigma <- create_correlation_matrix(info_vector[idx])
  lower <- c(c_region[seq_len(stage - 1), 1], -Inf)
  upper <- c(c_region[seq_len(stage - 1), 2],  Inf)

  denom <- tmvtnorm::dtmvnorm.marginal(xn = z, n = stage, mean = mu,
                                       sigma = sigma, lower = lower,
                                       upper = upper)

  num <- vapply(zk, function(x) {
    tmvtnorm::dtmvnorm.marginal2(xq = x, xr = z, q = stage - 1, r = stage,
                                 mean = mu, sigma = sigma, lower = lower,
                                 upper = upper)
  }, numeric(1))

  as.numeric(num / denom)
}
