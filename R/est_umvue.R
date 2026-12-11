#Function to calculate the UMVUE -----------------------------------------------
umvue <- function(stage, max_stage, c_region, info_vector, z, theta = 0, eps = 1e-5, 
                    rel_tol = .Machine$double.eps^0.25,
                    abs_tol = .Machine$double.eps^0.25, subdivisions = 100L) {
  
  if(stage == 1){
    return(z/sqrt(info_vector[1]))
  }

  #Density of Z_1 given (stage, z), a proper density on c_region[1, ]
  conditional_density <- function(z1) {
    z1_conditional_dsnorm(z1 = z1, z = z, stage = stage, max_stage = max_stage,
                          c_region = c_region, info_vector = info_vector,
                          theta = theta)
  }

  #Normalising constant: 1 in exact arithmetic, kept to absorb integration error
  norm_const <- tryCatch(
    integrate(conditional_density, lower = c_region[1, 1],
              upper = c_region[1, 2], rel.tol = rel_tol,
              abs.tol = abs_tol)$value,
    error = function(e) {
      stop("Error in calculating the normalising constant: check trial data ",
           "inputs and control inputs (", conditionMessage(e), ")")
    })
  scaling <- 1 / (norm_const * sqrt(info_vector[1]))

  #UMVUE: E[Z_1 / sqrt(I_1) | stage, z]
  umvue <- tryCatch(
    integrate(function(x) { conditional_density(x) * scaling * x },
              lower = c_region[1, 1], upper = c_region[1, 2],
              rel.tol = rel_tol, abs.tol = abs_tol,
              subdivisions = subdivisions)$value,
    error = function(e) {
      stop("Error in integrating the umvue: check trial data inputs and ",
           "control inputs (", conditionMessage(e), ")")
    })

  return(umvue)
}



