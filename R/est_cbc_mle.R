#Function to calculate the cbc-MLE ---------------------------------------------
#
# The cbc-MLE is the theta_tilde that solves E_theta_tilde[MLE | stop at stage]
# = observed MLE. Only the observed stage is used, with its density
# renormalised by P(stop at stage).
cbc_MLE <- function(mle, stage, max_stage, info_vector, c_region, 
                    theta_lower = -0.5, theta_upper = 0.5, tolerance = 1e-6,
                    eps = 1e-5, rel_tol = .Machine$double.eps^0.25,
                    abs_tol = .Machine$double.eps^0.25, subdivisions = 100L){

  #Where the trial stops at this stage: below the futility or above the
  #efficacy bound at an interim stage, anywhere at the final stage. Integrating
  #over each piece separately keeps integrate() on the narrow region where the
  #conditional density lives when z is just past a bound.
  if (stage == max_stage) {
    pieces <- list(c(-Inf, Inf))
  } else {
    pieces <- list(c(-Inf, c_region[stage, 1]), c(c_region[stage, 2], Inf))
  }

  #Expectation of the MLE conditional on stopping at this stage
  cond_exp_fn <- function(theta_tilde){
    p_stop <- psnorm(lower = -Inf, upper = Inf, stage = stage,
                     max_stage = max_stage, c_region = c_region,
                     info_vector = info_vector, theta = theta_tilde)
    integrand <- function(z) {
      z / sqrt(info_vector[stage]) * vapply(z, function(zi) {
        dsnorm(x = zi, stage = stage, max_stage = max_stage,
               c_region = c_region, info_vector = info_vector,
               theta = theta_tilde)
      }, numeric(1)) / p_stop
    }
    total <- 0
    for (piece in pieces) {
      if (piece[1] >= piece[2]) next
      total <- total + integrate(integrand, lower = piece[1], upper = piece[2],
                                 rel.tol = rel_tol, abs.tol = abs_tol,
                                 subdivisions = subdivisions)$value
    }
    total
  }

  #Solve E_theta_tilde[MLE | stop at stage] = mle. The expectation increases
  #with theta_tilde, so start at the observed MLE (where it is always
  #computable) and step towards the root until the sign changes, then refine
  #with uniroot(). Far from the data P(stop at stage) can underflow to 0, so a
  #step that lands where the expectation is not computable is halved instead.
  objective <- function(theta_tilde) cond_exp_fn(theta_tilde) - mle
  safe_objective <- function(theta_tilde) {
    v <- tryCatch(objective(theta_tilde), error = function(e) NA_real_)
    if (is.finite(v)) v else NA_real_
  }
  no_root <- function() {
    stop("No cbc-MLE found in the search region [", theta_lower, ", ",
         theta_upper, "]; try widening or moving it")
  }

  prev <- min(max(mle, theta_lower), theta_upper)
  f_prev <- safe_objective(prev)
  if (is.na(f_prev)) no_root()
  if (f_prev == 0) return(prev)
  direction <- if (f_prev > 0) -1 else 1
  step <- (theta_upper - theta_lower) / 40

  repeat {
    nxt <- min(max(prev + direction * step, theta_lower), theta_upper)
    if (nxt == prev) no_root()
    f_nxt <- safe_objective(nxt)
    if (is.na(f_nxt)) {
      step <- step / 2
      if (step < tolerance) no_root()
      next
    }
    if (f_nxt == 0) return(nxt)
    if (sign(f_nxt) != sign(f_prev)) break
    prev <- nxt
    f_prev <- f_nxt
  }

  ends <- sort(c(prev, nxt))
  f_ends <- if (prev < nxt) c(f_prev, f_nxt) else c(f_nxt, f_prev)
  cbc_mle_est <- uniroot(objective, interval = ends, f.lower = f_ends[1],
                         f.upper = f_ends[2], tol = tolerance)$root

  #Return estimate of cbc-MLE
  return(cbc_mle_est)
}
