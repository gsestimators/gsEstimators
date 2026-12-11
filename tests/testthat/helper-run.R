# Compute one estimator for one test case ---------------------------------------
make_design <- function(case) {
  d <- case$data
  switch(case$design,
    binary_single = design_binary_single(succ = d$succ, n_e = d$n_e,
                                         p_0 = d$p_0),
    binary_two = design_binary_two_arm(s_c = d$s_c, s_e = d$s_e, n_c = d$n_c,
                                       n_e = d$n_e),
    normal_single = design_normal_single(mu = d$mu, mu_null = d$mu_null,
                                         n_e = d$n_e, var = d$var),
    normal_parallel = design_normal_parallel(mu_c = d$mu_c, mu_e = d$mu_e,
                                             n_c = d$n_c, n_e = d$n_e,
                                             var_c = d$var_c, var_e = d$var_e),
    normal_paired = design_normal_paired(mu_e = d$mu_e, mu_c = d$mu_c,
                                         n = d$n, var = d$var),
    normal_crossover = design_normal_crossover(mu_ab = d$mu_ab, mu_ba = d$mu_ba,
                                               n_ab = d$n_ab, n_ba = d$n_ba,
                                               var_ab = d$var_ab,
                                               var_ba = d$var_ba))
}

run_case <- function(case, estimator, control = default_control) {
  # pmvnorm() uses randomised quasi Monte Carlo, so fix the seed per call
  set.seed(2026)
  gs_estimate(make_design(case), estimator, stage = case$stage,
              max_stage = case$max_stage, lower = case$lower,
              upper = case$upper, search = case$search,
              stage_conditional = case$stage_conditional,
              planned = case$planned,
              control = do.call(gs_control, control))
}
