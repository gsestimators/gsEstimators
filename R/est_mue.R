#' Median unbiased estimator (MUE) for a group sequential design
#'
#' Finds the theta at which the probability of a result at least as extreme as
#' the one observed, in the stage-wise ordering, is 0.5. Each stage before the
#' one reached contributes the probability of stopping there beyond its
#' efficacy (upper tail) or futility (lower tail) bound; the stage reached
#' contributes the probability of passing the observed z.
#'
#' @param stage Stage the trial stopped at.
#' @param max_stage Maximum number of stages in the design.
#' @param c_region Matrix with 2 columns (futility, efficacy) and a row for each
#'   stage before the last, on the Z scale.
#' @param info_vector Information levels at each stage.
#' @param z Observed Z statistic at `stage`.
#' @param tolerance,max_iter,n Root finding settings, passed to
#'   [rootSolve::uniroot.all()] (`n` is the number of grid intervals).
#' @param theta_lower,theta_upper Search interval for theta.
#' @param tail_type "upper", "lower" or "two" (twice the smaller tail).
#' @return Every root found in the search interval (numeric, possibly empty).
#'
#' @references
#' Jennison, C. and Turnbull, B. W. (2000).
#' \emph{Group Sequential Methods with Applications to Clinical Trials}.
#' Chapman & Hall/CRC. Chapter 8.
#'
#' @examples
#' c_region <- matrix(c(-Inf, -Inf, 3.471, 2.454), ncol = 2)
#' mue(stage = 3, max_stage = 3, c_region = c_region,
#'     info_vector = c(10, 20, 30), z = 2.6, theta_lower = -1, theta_upper = 2)
#' @noRd
mue <- function(stage, max_stage, c_region, info_vector, z, tolerance = 1e-6,
                theta_lower = 0, theta_upper = 5, tail_type = "upper",
                max_iter = 1000, n = 100) {

  if (theta_lower == theta_upper) {
    return("Lower and upper search regions must be different see control inputs")
  }
  tail_type <- match.arg(tail_type, c("upper", "lower", "two"))

  # Probability of stopping at stage i beyond its cut point, in one tail. The
  # cut is the stage's bound, except at the stage reached, where it is the
  # observed z. Stage 1 always uses its bound.
  stage_tail <- function(i, tail, theta) {
    col <- if (tail == "upper") 2 else 1
    if (i == 1) {
      cut <- c_region[1, col]
      args <- list(stage = 1, max_stage = 1, c_region = NULL,
                   info_vector = info_vector[1], theta = theta)
    } else {
      cut <- if (i == stage) z else c_region[i, col]
      args <- list(stage = i, max_stage = max_stage, c_region = c_region,
                   info_vector = info_vector, theta = theta)
    }
    limits <- if (tail == "upper") list(lower = cut, upper = Inf) else
      list(lower = -Inf, upper = cut)
    do.call(psnorm, c(limits, args))
  }

  # Sum over stages 1 to stage of one tail's stopping probabilities
  tail_prob <- function(tail, theta) {
    sum(vapply(seq_len(stage), stage_tail, numeric(1), tail = tail,
               theta = theta))
  }

  p_reject <- Vectorize(function(theta) {
    if (tail_type == "two") {
      return(2 * min(tail_prob("lower", theta), tail_prob("upper", theta)) - 0.5)
    }
    tail_prob(tail_type, theta) - 0.5
  }, vectorize.args = "theta")

  uniroot.all(p_reject, lower = theta_lower, upper = theta_upper,
              tol = tolerance, maxiter = max_iter, n = n)
}
