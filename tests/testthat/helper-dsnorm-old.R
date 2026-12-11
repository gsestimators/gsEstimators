# Old eps (finite difference) version of dsnorm() ------------------------------
#
# Copied unchanged from R/dist_dsnorm.R before it was rewritten to use
# tmvtnorm::dtmvnorm.marginal. Only the name is changed. test-dsnorm.R compares
# the current dsnorm() against this reference.
dsnorm_eps_reference <- function(x, stage, max_stage, c_region = NULL, info_vector, theta, eps = 1e-5) {
  
  if(stage == max_stage) {
    if (stage == 1) {
      return(dnorm(x - theta * sqrt(info_vector[1])))
    }
    # Stage k > 1: Conditional density via numerical differentiation
    # Create correlation matrix for stages 1 to k
    cor_mat <- create_correlation_matrix(info_vector)
    
    # Mean vector under alternative hypothesis θ
    mean_z <- theta * sqrt(info_vector)
    
    # Integration limits: continuation region bounds + small interval around x
    lower_lim <- c(c_region[, 1], x - (eps/2))
    upper_lim <- c(c_region[, 2], x + (eps/2))
    
    # Compute P(Z_1 ∈ C_1, ..., Z_{k-1} ∈ C_{k-1}, Z_k ∈ [x-ε/2, x+ε/2])
    integral_value <- pmvnorm(lower = lower_lim,
                              upper = upper_lim,
                              mean = mean_z,
                              corr = cor_mat)[[1]]
    
    # Numerical derivative: f(x) ≈ P(x-ε/2 < X < x+ε/2) / ε
    return(integral_value / eps)
  }
  else {
    
    futility <- c_region[stage, 1]
    efficacy <- c_region[stage, 2]
    
    if(x > futility & x < efficacy) {
      return(0)
    }

    if (stage == 1) {
      return(dnorm(x - theta * sqrt(info_vector[1])))
    }
    # Stage k > 1: Conditional density via numerical differentiation
    # Create correlation matrix for stages 1 to k
    cor_mat <- create_correlation_matrix(info_vector[1:stage])
    
    # Mean vector under alternative hypothesis θ
    mean_z <- theta * sqrt(info_vector[1:stage])
    
    # Integration limits: continuation region bounds + small interval around x
    lower_lim <- c(c_region[1:(stage - 1), 1], x - (eps/2))
    upper_lim <- c(c_region[1:(stage - 1), 2], x + (eps/2))
    
    # Compute P(Z_1 ∈ C_1, ..., Z_{k-1} ∈ C_{k-1}, Z_k ∈ [x-ε/2, x+ε/2])
    integral_value <- pmvnorm(lower = lower_lim,
                              upper = upper_lim,
                              mean = mean_z,
                              corr = cor_mat)[[1]]
    
    # Numerical derivative: f(x) ≈ P(x-ε/2 < X < x+ε/2) / ε
    return(integral_value / eps)
    
  }
}
