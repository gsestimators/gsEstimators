# Group sequential CDF ----------------------------------------------------------
#
# psnorm() gives the probability that the trial stops at `stage` with Z_k in
# [lower, upper]:
#
#   P(Z_1 in C_1, ..., Z_(k-1) in C_(k-1), lower < Z_k < upper, stop at k)
#
# where C_i = (c_region[i, 1], c_region[i, 2]) is the continuation region at
# stage i. At an interim stage the trial only stops outside C_k, so the part of
# [lower, upper] inside C_k is left out; at the final stage (stage ==
# max_stage) the trial always stops, so all of [lower, upper] counts.
#
# Under theta, (Z_1, ..., Z_K) ~ MVN(theta * sqrt(I), Sigma) with
# Sigma_ij = sqrt(I_i / I_j) for i <= j (Jennison and Turnbull, 2000, ch. 2).
#
# Arguments: lower, upper are limits for Z_k (use -Inf / Inf for a tail);
# c_region is a 2 column matrix of continuation bounds with a row for each
# stage before the last (NULL for a single stage design); info_vector holds
# the information levels I_1, ..., I_k (later stages are ignored); theta is
# the effect size.
#
# Examples:
#   psnorm(-Inf, 1.5, stage = 1, max_stage = 1, info_vector = 10, theta = 0.2)
#   psnorm(0, 2, stage = 2, max_stage = 2, c_region = matrix(c(-1, 1), 1),
#          info_vector = c(5, 10), theta = 0.2)
#' @noRd
psnorm <- function(lower, upper, stage, max_stage, c_region = NULL, info_vector,
                   theta) {

  if (lower == upper) {
    return(0)
  }

  if (stage == max_stage) {
    return(stage_box_prob(lower, upper, stage, c_region, info_vector, theta))
  }

  # Interim stage: only the parts of [lower, upper] below the futility bound
  # and above the efficacy bound
  futility <- c_region[stage, 1]
  efficacy <- c_region[stage, 2]
  p <- 0
  below_end <- min(upper, futility)
  if (lower < below_end) {
    p <- p + stage_box_prob(lower, below_end, stage, c_region, info_vector,
                            theta)
  }
  above_start <- max(lower, efficacy)
  if (above_start < upper) {
    p <- p + stage_box_prob(above_start, upper, stage, c_region, info_vector,
                            theta)
  }
  p
}

# P(Z_1 in C_1, ..., Z_(k-1) in C_(k-1), a < Z_k < b) under theta
stage_box_prob <- function(a, b, stage, c_region, info_vector, theta) {
  if (stage == 1) {
    return(pnorm_interval(a, b, theta * sqrt(info_vector[1])))
  }
  idx <- seq_len(stage)
  before <- seq_len(stage - 1)
  gs_pmvnorm(lower = c(c_region[before, 1], a),
             upper = c(c_region[before, 2], b),
             mean = theta * sqrt(info_vector[idx]),
             corr = create_correlation_matrix(info_vector[idx]))[[1]]
}

# P(lower < Z < upper) for Z ~ N(mean, 1), computed from whichever tail is
# smaller. 1 - (P(Z < lower) + P(Z > upper)) cancels to 0 once the interval
# lies far in a tail (below about 1e-16), which made the conditional
# estimators fail when the observed z is just past a stopping bound.
pnorm_interval <- function(lower, upper, mean) {
  if (lower >= upper) return(0)
  if (lower > mean) {
    pnorm(lower, mean = mean, lower.tail = FALSE) -
      pnorm(upper, mean = mean, lower.tail = FALSE)
  } else {
    pnorm(upper, mean = mean) - pnorm(lower, mean = mean)
  }
}

# pmvnorm() with a deterministic, accurate algorithm ------------------------------
#
# The default GenzBretz() is randomised quasi Monte Carlo with an absolute error
# of about 1e-3, so in 3 or more dimensions each call returns a slightly
# different number. Estimators that optimise or root-find over these
# probabilities (cmle, cmue, mue, cbc-MLE) then wobble from run to run. Miwa()
# is deterministic and, with 512 steps, accurate to about 1e-12 for the few
# dimensions a group sequential design has, at a few ms per call. Miwa needs
# finite limits, so infinite bounds are cut at 40 sd from the mean (all the
# variances here are 1), which loses nothing.
gs_pmvnorm <- function(lower, upper, mean, sigma = NULL, corr = NULL) {
  if (is.null(sigma)) sigma <- corr
  sigma <- as.matrix(sigma)
  lower <- pmax(lower, mean - 40)
  upper <- pmin(upper, mean + 40)
  if (any(lower >= upper)) return(0)
  mvtnorm::pmvnorm(lower = lower, upper = upper, mean = mean, sigma = sigma,
                   algorithm = mvtnorm::Miwa(steps = 512))
}
