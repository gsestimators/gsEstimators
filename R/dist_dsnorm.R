#' Density of the group sequential test statistic at stopping
#'
#' Density p(k, x; theta) of stopping at `stage` with Z_k = x, that is the
#' density of Z_k = x jointly with Z_1, ..., Z_(k-1) having stayed in their
#' continuation regions (Jennison and Turnbull, 2000, ch. 8). At an interim
#' stage it is 0 inside that stage's continuation region. At stage 1 it is the
#' N(theta * sqrt(I_1), 1) density; later stages use the exact truncated
#' multivariate normal marginal from tmvtnorm.
#'
#' @param x Value of Z_k.
#' @param stage Stage k at which the trial stops.
#' @param max_stage Maximum number of stages in the design.
#' @param c_region Matrix with 2 columns (futility, efficacy) and a row for each
#'   stage before the last. NULL for a single stage design.
#' @param info_vector Information levels I_1, ..., I_k (later ones ignored).
#' @param theta Effect size.
#' @param log Return the log density.
#' @return The density at x.
#'
#' @references
#' Jennison, C. and Turnbull, B. W. (2000).
#' \emph{Group Sequential Methods with Applications to Clinical Trials}.
#' Chapman & Hall/CRC.
#'
#' @examples
#' dsnorm(x = 1.5, stage = 1, max_stage = 1, info_vector = 10, theta = 0.2)
#' dsnorm(x = 1.2, stage = 2, max_stage = 2,
#'        c_region = matrix(c(-1, 1), nrow = 1), info_vector = c(5, 10),
#'        theta = 0.2)
#' @noRd
dsnorm <- function(x, stage, max_stage, c_region = NULL, info_vector, theta, log = FALSE) {

  # Interim stage: zero density inside the continuation region
  if (stage < max_stage && x > c_region[stage, 1] && x < c_region[stage, 2]) {
    return(if (log) -Inf else 0)
  }

  if (stage == 1) {
    return(dnorm(x, mean = theta * sqrt(info_vector[1]), log = log))
  }

  idx       <- 1:stage
  cor_mat   <- create_correlation_matrix(info_vector[idx])
  mean_z    <- theta * sqrt(info_vector[idx])
  lower_lim <- c(c_region[1:(stage - 1), 1], -Inf)
  upper_lim <- c(c_region[1:(stage - 1), 2],  Inf)

  # log f(Z_k = x | Z_1..Z_{k-1} in C)  +  log P(Z_1..Z_{k-1} in C)
  log_marg <- tmvtnorm::dtmvnorm.marginal(xn = x, n = stage, mean = mean_z, sigma = cor_mat,
                                          lower = lower_lim, upper = upper_lim, log = TRUE)
  log_box  <- log(gs_pmvnorm(lower = lower_lim[-stage], upper = upper_lim[-stage],
                                   mean = mean_z[-stage], sigma = cor_mat[-stage, -stage, drop = FALSE])[[1]])

  out <- as.numeric(log_marg + log_box)
  if (log) out else exp(out)
}
