#Function to calculate the UMVCUE ----------------------------------------------
umvcue <- function(stage, max_stage, c_region, info_vector, z = NULL, theta = 0,
                   rel_tol = .Machine$double.eps^0.25,
                   abs_tol = .Machine$double.eps^0.25, subdivisions = 100L) {

  #At stage 1 the UMVCUE is the stage 1 MLE ---------------------------------------
  if(stage == 1) {
    return(z / sqrt(info_vector[1]))
  }

  #Calculate density of Z_(k-1) conditional on (stage, z) ------------------------------------------
  conditional_density <- function(zk) {
    zk_conditional_dsnorm(zk = zk, z = z, stage = stage, max_stage = max_stage, c_region = c_region,
                          info_vector = info_vector, theta = theta)
  }

  #Calculate normalizing constant for integrating over expectation ---------------
  norm_const <- integrate(conditional_density, lower = c_region[stage - 1, 1],
                          upper = c_region[stage - 1, 2], rel.tol = rel_tol,
                          abs.tol = abs_tol)$value

  #Calculate scaling constant for integration ------------------------------------
  scaling <- 1 / (norm_const)

  #Calculate UMVCUE estimate by integrating over conditional MLE -----------------

  umvcue_estimate <- integrate(function(x) { conditional_density(x) *
      scaling * (z *sqrt(info_vector[stage]) - x * sqrt(info_vector[stage-1]))/
      (info_vector[stage] - info_vector[stage-1]) }, lower = c_region[stage - 1, 1],
      upper = c_region[stage - 1, 2], rel.tol = rel_tol, abs.tol = abs_tol,
      subdivisions = subdivisions)$value

  #Return UMVCUE -----------------------------------------------------------------
  return(umvcue_estimate)
}
