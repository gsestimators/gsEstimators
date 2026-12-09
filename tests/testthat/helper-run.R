# Compute one estimator for one test case through the per-design functions ----
run_case <- function(case, estimator, control = default_control) {
  d <- case$data
  stage <- case$stage
  max_stage <- case$max_stage
  lo <- case$lower
  up <- case$upper
  srch <- case$search
  sc <- case$stage_conditional
  ct <- control

  data_args <- switch(case$design,
    binary_single = list(d$succ, d$n_e, d$p_0),
    binary_two = list(d$s_c, d$s_e, d$n_c, d$n_e),
    normal_single = list(d$mu, d$mu_null, d$n_e, d$var),
    normal_parallel = list(d$mu_c, d$mu_e, d$n_c, d$n_e, d$var_c, d$var_e),
    normal_crossover = list(d$mu_ab, d$mu_ba, d$var_ab, d$var_ba, d$n_ab,
                            d$n_ba))

  binary <- startsWith(case$design, "binary")
  fn_name <- switch(case$design,
    binary_single = c(ovr_mle = "b_ovr_mle_single", stg1_mle = "b_stg1_mle_single",
      mue = "b_mue_single", umvue = "b_UMVUE_single", ubc_mle = "b_ubc_MLE_single",
      cmle = "b_cMLE_single", cmue = "b_cMUE_single", umvcue = "b_umvcue_single",
      cbc_mle = "b_cbc_MLE_single"),
    binary_two = c(ovr_mle = "b_ovr_mle", stg1_mle = "b_stg1_mle", mue = "b_mue",
      umvue = "b_UMVUE", ubc_mle = "b_ubc_MLE", cmle = "b_cMLE", cmue = "b_cMUE",
      umvcue = "b_umvcue", cbc_mle = "b_cbc_MLE"),
    {
      sfx <- sub("normal", "", case$design)
      if (sfx == "_single") sfx <- "_single_arm"
      setNames(paste0("n_", c("ovr_mle", "stage1_mle", "mue", "umvue", "ubc_mle",
                              "cmle", "cmue", "umvcue", "cbc_mle"), sfx),
               estimator_ids)
    })[[estimator]]

  rest <- switch(estimator,
    ovr_mle = , stg1_mle = list(stage, max_stage),
    mue = , cmue = list(lo, up, srch, stage, ct$tolerance, ct$max_iter,
                        ct$tail_type, ct$n, max_stage),
    umvue = , umvcue = list(lo, up, ct$eps, ct$abs_tol, ct$rel_tol, stage,
                            ct$subdivisions, max_stage),
    ubc_mle = list(lo, up, ct$eps, ct$abs_tol, ct$rel_tol, srch, stage,
                   max_stage),
    cbc_mle = if (binary) {
      list(lo, up, ct$eps, ct$abs_tol, ct$rel_tol, srch, stage, sc, max_stage)
    } else {
      list(lo, up, ct$eps, ct$abs_tol, ct$rel_tol, srch, stage, max_stage)
    },
    cmle = list(stage, sc, max_stage))

  fn <- get(fn_name, envir = asNamespace("gsEstimators"))
  # pmvnorm() uses randomised quasi Monte Carlo, so fix the seed per call
  set.seed(2026)
  do.call(fn, c(data_args, rest))
}
