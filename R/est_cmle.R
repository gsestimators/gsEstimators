#' Conditional Maximum Likelihood Estimator
#'
#' Computes the conditional maximum likelihood estimator (CMLE) of the effect
#' size \eqn{\theta}, given that the trial stopped at stage `stage` with final
#' test statistic \eqn{Z_k = z}. It maximises the density of \eqn{Z_k} from
#' [dsnorm()], which accounts for the trial having continued past the earlier
#' stages.
#'
#' @param stage Integer, stage at which the trial stopped.
#' @param max_stage Integer, maximum number of stages in the design.
#' @param c_region Matrix with 2 columns and `max_stage - 1` rows giving the
#'   continuation region bounds. Column 1: lower bounds, column 2: upper bounds.
#' @param info_vector Numeric vector of information levels at each stage.
#' @param z Numeric, observed value of the test statistic at `stage`.
#' @param theta_lower,theta_upper Numeric search interval for \eqn{\theta}.
#' @param theta_initial Numeric starting value (Brent's method only needs it to
#'   lie inside the interval). Defaults to the midpoint.
#' @param eps Numeric, step used for numerical differentiation in [dsnorm()].
#'
#' @return Numeric, the conditional MLE of \eqn{\theta}.
#'
#' @references
#' Jennison, C. and Turnbull, B. W. (2000).
#' \emph{Group Sequential Methods with Applications to Clinical Trials}.
#' Chapman & Hall/CRC. Chapters 2 and 3.
#'
#' @examples
#' # Single stage: the conditional MLE is z / sqrt(I)
#' gsEstimators:::cmle(stage = 1, max_stage = 1, c_region = NULL,
#'                     info_vector = 4, z = 1.5, theta_lower = -2,
#'                     theta_upper = 2)
#' @noRd
cmle <- function(stage, max_stage, c_region, info_vector, z,
                 theta_lower = 0, theta_upper = 5,
                 theta_initial = (theta_lower + theta_upper) / 2, eps = 1e-5) {

  theta_objective <- function(theta) {
    dsnorm(x = z, stage = stage, max_stage = max_stage, c_region = c_region,
           info_vector = info_vector, theta = theta, eps = eps)
  }

  tryCatch({
    max_result <- optim(theta_initial, theta_objective, method = "Brent",
                        lower = theta_lower, upper = theta_upper,
                        control = list(fnscale = -1))
    max_result$par
  }, error = function(e) {
    stop("Optimisation failed: ", e$message,
         "\nConsider adjusting the bounds [theta_lower, theta_upper], ",
         "theta_initial or tolerance.")
  })
}
