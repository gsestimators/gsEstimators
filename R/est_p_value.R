## the plan is to do 1 and two tail p values
## there are four way to do ordering
## stagewise ordering, mle ordering, lr ordering, and score test ordering each will require its own
## function as it changes the bounds and the direction to look for
## calculate p((k_t,z_t) > (k,z)) for upper tail and p((k_t,z_t) < (k,z)) for lower tail and the two tail is double the min of these two

calculate_pvalue = function(stage, max_stage, c_region, info_vector, z, theta_null = 0, tail_type = "two")
{
  upper_tail_prob = numeric(stage)
  lower_tail_prob = numeric(stage)

  for ( i in 1:stage) {
    upper_tail_u = Inf
    if (i == stage && stage != max_stage) {
      upper_tail_l = z
    } else if (i == stage && stage == max_stage) {
      upper_tail_l = z
    } else {
      upper_tail_l = c_region[i,2]
    }
    upper_tail_prob[i] = psnorm(lower = upper_tail_l, upper = upper_tail_u, stage = i, max_stage = max_stage, c_region = c_region, info_vector = info_vector, theta = theta_null)
  }

  lower_tail_prob = numeric(stage)
  for (i in 1:stage) {
    lower_tail_u = if (i == stage) z else c_region[i, 1]
    lower_tail_prob[i] = psnorm(lower = -Inf, upper = lower_tail_u, stage = i, max_stage = max_stage,
                                c_region = c_region, info_vector = info_vector, theta = theta_null)
  }

  # continuing past stage k: lower if stopped for efficacy, upper if stopped for futility
  if (stage < max_stage) {
    cont = 0
    for (i in (stage + 1):max_stage)
      cont = cont + psnorm(lower = -Inf, upper = Inf, stage = i, max_stage = max_stage,
                           c_region = c_region, info_vector = info_vector, theta = theta_null)
    if (z >= c_region[stage, 2]) lower_tail_prob = c(lower_tail_prob, cont)
    else upper_tail_prob = c(upper_tail_prob, cont)
  }

  p1 <- min(sum(lower_tail_prob), sum(upper_tail_prob))
  return(if (tail_type == "one") p1 else min(1, 2 * p1))
}



## ---- quick checks for calculate_pvalue ----
set.seed(1)
info_vector = c(50, 100, 150)
c_region = matrix(c(-0.5, 2.8,     # stage 1: futility, efficacy
                    0.5, 2.3),    # stage 2
                  ncol = 2, byrow = TRUE)
K = 3

# 1) Single-stage design: should equal the usual normal p-values
stopifnot(abs(calculate_pvalue(1, 1, NULL, 100, 1.96, tail_type = "one") - pnorm(-1.96)) < 1e-6)
stopifnot(abs(calculate_pvalue(1, 1, NULL, 100, 1.96) - 2 * pnorm(-1.96)) < 1e-6)

# 2) Stop at stage 1 exactly on the efficacy bound: one-sided p = P(Z1 >= c12) under H0
stopifnot(abs(calculate_pvalue(1, K, c_region, info_vector, 2.8, tail_type = "one") - pnorm(-2.8)) < 1e-4)

# 3) Under H0, two-sided p-values should be ~Uniform(0,1)
sim_trial = function(theta) {
  S = cumsum(rnorm(K, theta * diff(c(0, info_vector)), sqrt(diff(c(0, info_vector)))))
  Z = S / sqrt(info_vector)
  for (k in 1:(K - 1)) if (Z[k] <= c_region[k, 1] || Z[k] >= c_region[k, 2]) return(c(k, Z[k]))
  c(K, Z[K])
}
p = replicate(5000, { t = sim_trial(0); calculate_pvalue(t[1], K, c_region, info_vector, t[2]) })
cat("P(p < 0.05) =", mean(p < 0.05), " (want ~0.05)\n")
cat("P(p < 0.50) =", mean(p < 0.50), " (want ~0.50)\n")
hist(p, breaks = 20, main = "p-values under H0 (should look flat)")

