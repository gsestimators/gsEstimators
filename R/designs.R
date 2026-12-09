# Trial designs -----------------------------------------------------------------
#
# Every estimator works on the same standardised scale: a vector of Fisher
# information levels I_k and a vector of Z statistics Z_k, one per stage. A
# design object turns one trial type's raw summary data into that scale, and
# also says how to compute the naive effect estimates on the original scale:
#
#   check(stage, max_stage)  error messages for the raw data (NULL when fine)
#   stats()                  list(info_vector, z)
#   mle(k)                   MLE of the effect from the cumulative data at k
#   cmle(k)                  MLE from the data collected in stage k alone
#
# Data can be given as numbers or as comma separated strings (as the Shiny app
# supplies them).

# Turn "1, 2, 3" into c(1, 2, 3); numbers pass through unchanged
vector_input <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.numeric(x)) return(x)
  as.numeric(trimws(strsplit(x, ",")[[1]]))
}

new_design <- function(type, check, stats, mle, cmle) {
  structure(list(type = type, check = check, stats = stats, mle = mle,
                 cmle = cmle),
            class = "gs_design")
}

# Mean of the observations added in stage k, from cumulative means and sizes
stage_mean <- function(mean, n, k) {
  ((mean[k] * n[k]) - (mean[k - 1] * n[k - 1])) / (n[k] - n[k - 1])
}

# Binary, single arm: successes against a null response rate p_0 -------------
design_binary_single <- function(succ, n_e, p_0) {
  succ <- vector_input(succ)
  n_e <- vector_input(n_e)
  p_0 <- vector_input(p_0)
  new_design(
    "binary_single",
    check = function(stage, max_stage) {
      binary_single_arm_check_sample_sizes(succ = succ, n_e = n_e, p_0 = p_0,
                                           stage = stage, max_stage = max_stage)
    },
    stats = function() {
      info_vector <- n_e / (p_0 * (1 - p_0))
      list(info_vector = info_vector,
           z = ((succ / n_e) - p_0) * sqrt(info_vector))
    },
    mle = function(k) (succ[k] / n_e[k]) - p_0,
    cmle = function(k) (succ[k] - succ[k - 1]) / (n_e[k] - n_e[k - 1]) - p_0
  )
}

# Binary, two arm: difference in response rates, experimental minus control ---
design_binary_two_arm <- function(s_c, s_e, n_c, n_e) {
  s_c <- vector_input(s_c)
  s_e <- vector_input(s_e)
  n_c <- vector_input(n_c)
  n_e <- vector_input(n_e)
  new_design(
    "binary_two_arm",
    check = function(stage, max_stage) {
      binary_2_arm_check_sample_sizes(n_c = n_c, n_e = n_e, s_c = s_c,
                                      s_e = s_e, stage = stage,
                                      max_stage = max_stage)
    },
    stats = function() {
      p_tilde <- (s_e + s_c) / (n_e + n_c)
      info_vector <- 1 / (p_tilde * (1 - p_tilde) * (1 / n_e + 1 / n_c))
      list(info_vector = info_vector,
           z = (s_e / n_e - s_c / n_c) * sqrt(info_vector))
    },
    mle = function(k) (s_e[k] / n_e[k]) - (s_c[k] / n_c[k]),
    cmle = function(k) {
      (s_e[k] - s_e[k - 1]) / (n_e[k] - n_e[k - 1]) -
        (s_c[k] - s_c[k - 1]) / (n_c[k] - n_c[k - 1])
    }
  )
}

# Normal, single arm: mean against a null mean, known variance ----------------
design_normal_single <- function(mu, mu_null, n_e, var) {
  mu <- vector_input(mu)
  mu_null <- vector_input(mu_null)
  n_e <- vector_input(n_e)
  var <- vector_input(var)
  new_design(
    "normal_single",
    check = function(stage, max_stage) {
      normal_single_arm_data_check(mu = mu, mu_null = mu_null, n_e = n_e,
                                   var = var, stage = stage,
                                   max_stage = max_stage)
    },
    stats = function() {
      info_vector <- n_e / var
      list(info_vector = info_vector, z = (mu - mu_null) * sqrt(info_vector))
    },
    mle = function(k) mu[k] - mu_null,
    cmle = function(k) stage_mean(mu, n_e, k) - mu_null
  )
}

# Normal, parallel groups: difference in means, known variances ---------------
design_normal_parallel <- function(mu_c, mu_e, n_c, n_e, var_c, var_e) {
  mu_c <- vector_input(mu_c)
  mu_e <- vector_input(mu_e)
  n_c <- vector_input(n_c)
  n_e <- vector_input(n_e)
  var_c <- vector_input(var_c)
  var_e <- vector_input(var_e)
  new_design(
    "normal_parallel",
    check = function(stage, max_stage) {
      normal_parallel_data_check(mu_e = mu_e, mu_c = mu_c, n_e = n_e,
                                 n_c = n_c, var_e = var_e, var_c = var_c,
                                 stage = stage, max_stage = max_stage)
    },
    stats = function() {
      info_vector <- (var_e / n_e + var_c / n_c)^(-1)
      list(info_vector = info_vector, z = (mu_e - mu_c) * sqrt(info_vector))
    },
    mle = function(k) mu_e[k] - mu_c[k],
    cmle = function(k) stage_mean(mu_e, n_e, k) - stage_mean(mu_c, n_c, k)
  )
}

# Normal, paired: mean within-pair difference, known variance of differences --
design_normal_paired <- function(mu_e, mu_c, n, var) {
  mu_e <- vector_input(mu_e)
  mu_c <- vector_input(mu_c)
  n <- vector_input(n)
  var <- vector_input(var)
  new_design(
    "normal_paired",
    check = function(stage, max_stage) {
      normal_paired_data_check(mu_e = mu_e, mu_c = mu_c, var = var, n_p = n,
                               stage = stage, max_stage = max_stage)
    },
    stats = function() {
      info_vector <- n / var
      list(info_vector = info_vector, z = (mu_e - mu_c) * sqrt(info_vector))
    },
    mle = function(k) mu_e[k] - mu_c[k],
    cmle = function(k) stage_mean(mu_e, n, k) - stage_mean(mu_c, n, k)
  )
}

# Normal, two period crossover: half the difference of the AB and BA groups'
# mean period differences, known variances
design_normal_crossover <- function(mu_ab, mu_ba, n_ab, n_ba, var_ab, var_ba) {
  mu_ab <- vector_input(mu_ab)
  mu_ba <- vector_input(mu_ba)
  n_ab <- vector_input(n_ab)
  n_ba <- vector_input(n_ba)
  var_ab <- vector_input(var_ab)
  var_ba <- vector_input(var_ba)
  new_design(
    "normal_crossover",
    check = function(stage, max_stage) {
      normal_crossover_data_check(mu_ab = mu_ab, mu_ba = mu_ba,
                                  n_ab = n_ab, n_ba = n_ba,
                                  var_ab = var_ab, var_ba = var_ba,
                                  stage = stage, max_stage = max_stage)
    },
    stats = function() {
      info_vector <- 4 * ((var_ab / n_ab) + (var_ba / n_ba))^(-1)
      # NOTE: this adds the two group means, while mle() subtracts them. Kept
      # as it was before the refactor until the authors confirm which is meant.
      list(info_vector = info_vector,
           z = 0.5 * (mu_ab + mu_ba) * sqrt(info_vector))
    },
    mle = function(k) 0.5 * (mu_ab[k] - mu_ba[k]),
    cmle = function(k) {
      0.5 * (stage_mean(mu_ab, n_ab, k) - stage_mean(mu_ba, n_ba, k))
    }
  )
}
