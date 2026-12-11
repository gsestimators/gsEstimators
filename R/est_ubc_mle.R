#Function to calculate ubc-MLE -------------------------------------------------
#
# The ubc-MLE is the theta_tilde that solves E_theta_tilde[MLE] = observed MLE.
# The expectation is over every stage the trial could stop at (1 to max_stage),
# not only the stages up to where it stopped, so info_vector must hold the
# (planned) information for all max_stage stages.
ubc_MLE <- function(mle, stage, max_stage = max_stage, info_vector, c_region, 
                    theta_lower = -0.5, theta_upper = 0.5, tolerance = 1e-6,
                    eps = 1e-5, rel_tol = .Machine$double.eps^0.25,
                    abs_tol = .Machine$double.eps^0.25, subdivisions = 100L){

  if (length(info_vector) < max_stage) {
    stop("The ubc-MLE needs the information level for every stage up to ",
         "max_stage (", max_stage, "), including stages the trial did not ",
         "reach, but only ", length(info_vector), " were given.")
  }

  #Expected value of the MLE under theta_tilde, summed over all stopping stages.
  #dsnorm() is zero inside the continuation region, so one integral per stage
  #covers both stopping regions at interim stages.
  expected_mle <- function(theta_tilde){
    cond_exp <- rep(0, max_stage)
    for (i in 1:max_stage) {
      integrand <- function(z) {
        z / sqrt(info_vector[i]) * vapply(z, function(zi) {
          dsnorm(x = zi, stage = i, max_stage = max_stage,
                 c_region = c_region, info_vector = info_vector,
                 theta = theta_tilde)
        }, numeric(1))
      }
      cond_exp[i] <- integrate(integrand, lower = -Inf, upper = Inf,
                               rel.tol = rel_tol, abs.tol = abs_tol,
                               subdivisions = subdivisions)$value
    }
    sum(cond_exp)
  }

  #Solve E_theta_tilde[MLE] = mle
  ubc_mle_est <- uniroot(function(theta_tilde) expected_mle(theta_tilde) - mle,
                         interval = c(theta_lower, theta_upper),
                         tol = tolerance)$root

  #Return estimate of ubc-MLE
  return(ubc_mle_est)
}
