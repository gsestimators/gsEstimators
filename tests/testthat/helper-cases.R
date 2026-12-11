# Shared test cases ------------------------------------------------------------
#
# Each case is one trial design with its data (given as the comma separated
# strings the Shiny app passes in), the stopping bounds and the stage reached.
# `run_case()` computes one estimator for one case. The expected values in
# test-estimators-pinned.R were recorded from the package before the refactor,
# so any change in a number means the refactor changed behaviour.

estimator_ids <- c("ovr_mle", "stg1_mle", "mue", "umvue", "ubc_mle", "cmle",
                   "cmue", "umvcue", "cbc_mle")

default_control <- list(eps = 1e-5, rel_tol = 0.0001220703,
                        abs_tol = 0.0001220703, subdivisions = 100,
                        tolerance = 0.0001220703, max_iter = 1000, n = 100,
                        tail_type = "upper")

two_stage <- list(stage = 2, max_stage = 2, lower = "-Inf", upper = "2.797",
                  stage_conditional = 2)
three_stage <- list(stage = 3, max_stage = 3, lower = "-Inf, -Inf",
                    upper = "3.471, 2.454", stage_conditional = 3)

test_cases <- list(
  binary_single_2 = c(two_stage, list(design = "binary_single", search = "-1,1",
    data = list(succ = "20, 36", n_e = "101, 143", p_0 = "0.125"))),
  binary_two_2 = c(two_stage, list(design = "binary_two", search = "-1,1",
    data = list(s_c = "12, 21", s_e = "27, 42", n_c = "97, 134",
                n_e = "101, 143"))),
  normal_single_2 = c(two_stage, list(design = "normal_single", search = "-10,10",
    data = list(mu = "5.2, 6", mu_null = "3", n_e = "34, 78", var = "25"))),
  normal_parallel_2 = c(two_stage, list(design = "normal_parallel",
    search = "-10,10",
    data = list(mu_c = "3, 2.8", mu_e = "5.2, 6", n_c = "34, 78",
                n_e = "34, 78", var_c = "25", var_e = "25"))),
  normal_crossover_2 = c(two_stage, list(design = "normal_crossover",
    search = "-10,10",
    data = list(mu_ab = "5.2, 6", mu_ba = "3, 2.8", var_ab = "25",
                var_ba = "25", n_ab = "34, 78", n_ba = "34, 78"))),

  binary_single_3 = c(three_stage, list(design = "binary_single",
    search = "-1,1",
    data = list(succ = "20, 36, 50", n_e = "101, 143, 190", p_0 = "0.125"))),
  binary_two_3 = c(three_stage, list(design = "binary_two", search = "-1,1",
    data = list(s_c = "12, 21, 30", s_e = "27, 42, 58",
                n_c = "97, 134, 180", n_e = "101, 143, 190"))),
  normal_single_3 = c(three_stage, list(design = "normal_single",
    search = "-10,10",
    data = list(mu = "5.2, 6, 5.5", mu_null = "3", n_e = "34, 78, 110",
                var = "25"))),
  normal_parallel_3 = c(three_stage, list(design = "normal_parallel",
    search = "-10,10",
    data = list(mu_c = "3, 2.8, 2.9", mu_e = "5.2, 6, 5.5",
                n_c = "34, 78, 110", n_e = "34, 78, 110", var_c = "25",
                var_e = "25"))),
  normal_crossover_3 = c(three_stage, list(design = "normal_crossover",
    search = "-10,10",
    data = list(mu_ab = "5.2, 6, 5.5", mu_ba = "3, 2.8, 2.9", var_ab = "25",
                var_ba = "25", n_ab = "34, 78, 110", n_ba = "34, 78, 110"))),

  # Trial stopped at stage 1 of 2
  normal_parallel_stop1 = list(design = "normal_parallel", stage = 1,
    max_stage = 2, lower = "-Inf", upper = "2.797", stage_conditional = 2,
    search = "-10,10", planned = "34, 78",
    data = list(mu_c = "3", mu_e = "6.5", n_c = "34", n_e = "34",
                var_c = "25", var_e = "25")),

  # Invalid inputs: these should return error messages
  binary_two_bad = c(two_stage, list(design = "binary_two", search = "1,-1",
    data = list(s_c = "12, 150", s_e = "27, 42", n_c = "97, 134",
                n_e = "101"))),
  normal_single_bad = list(design = "normal_single", stage = 3, max_stage = 2,
    lower = "-Inf", upper = "2.797, 3", stage_conditional = 1,
    search = "-10",
    data = list(mu = "5.2, 6", mu_null = "3", n_e = "34, 34", var = "-25"))
)

# Collapse whitespace so error text compares independently of line wrapping
squish <- function(x) gsub("\\s+", " ", trimws(x))
