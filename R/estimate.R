# One entry point for every estimator --------------------------------------------
#
# gs_estimate() validates the inputs, then computes one estimator for a design
# made by one of the design_*() functions in designs.R. It returns either a
# number (or numbers, the MUE can have several roots) or a character vector of
# error messages, which the Shiny app shows as they are.

#' Estimator choices, as labelled in the app
#' @noRd
estimator_labels <- c(
  "Overall MLE" = "ovr_mle",
  "Stage 1 MLE" = "stg1_mle",
  "MUE" = "mue",
  "UMVUE" = "umvue",
  "ubc-MLE" = "ubc_mle",
  "cMLE" = "cmle",
  "cMUE" = "cmue",
  "UMVCUE" = "umvcue",
  "cbc-MLE" = "cbc_mle"
)

# Which inputs each estimator needs
needs_bounds <- c("mue", "umvue", "ubc_mle", "cmue", "umvcue", "cbc_mle")
needs_search <- c("mue", "ubc_mle", "cmue", "cbc_mle")

#' Control settings for the numerical methods
#'
#' @param eps Step for the finite difference density approximation.
#' @param rel_tol,abs_tol,subdivisions Passed to [integrate()].
#' @param tolerance,max_iter,n Root finding settings for the MUE and cMUE.
#' @param tail_type "upper", "lower" or "two", for the MUE.
#' @noRd
gs_control <- function(eps = 1e-5, rel_tol = .Machine$double.eps^0.25,
                       abs_tol = .Machine$double.eps^0.25, subdivisions = 100L,
                       tolerance = .Machine$double.eps^0.25, max_iter = 1000,
                       n = 100, tail_type = "upper") {
  list(eps = eps, rel_tol = rel_tol, abs_tol = abs_tol,
       subdivisions = subdivisions, tolerance = tolerance, max_iter = max_iter,
       n = n, tail_type = tail_type)
}

check_search <- function(search) {
  if (length(search) != 2) {
    return("Search region must be of length 2")
  }
  if (search[1] >= search[2]) {
    return("Upper search limit must be greater than lower")
  }
  NULL
}

check_stage_conditional <- function(stage_conditional, stage) {
  errors <- NULL
  if (stage_conditional == 1) {
    errors <- c(errors, "Conditioning on first stage is just the stage 1 MLE")
  }
  if (stage_conditional > stage) {
    errors <- c(errors, "Conditioning on a stage greater than maximum trial stage")
  }
  errors
}

# Planned information for stages the trial did not reach ------------------------
#
# The ubc-MLE averages over every stage the trial could have stopped at, so
# after an early stop it needs the information at the stages that were never
# reached. `planned` gives the planned cumulative sample size, or the planned
# information fraction, at every stage 1 to max_stage (e.g. "200, 400" or
# "0.5, 1"). Only the ratios matter: information is taken to grow in proportion
# to it from the information observed at the stage reached.

check_planned <- function(planned, stage, max_stage) {
  if (stage >= max_stage) return(NULL)
  if (is.null(planned) || length(planned) == 0 || all(is.na(planned))) {
    return(paste0("The ubc-MLE after an early stop needs the planned ",
                  "cumulative sample size (or information fraction) at every ",
                  "stage, including the stages the trial did not reach"))
  }
  if (anyNA(planned)) {
    return("Planned sample sizes must all be numbers")
  }
  errors <- NULL
  if (length(planned) != max_stage) {
    errors <- c(errors, paste0("Planned sample sizes must have one value per ",
                               "stage (", max_stage, ")"))
  }
  if (any(planned <= 0)) {
    errors <- c(errors, "Planned sample sizes must be positive")
  }
  if (any(diff(planned) <= 0)) {
    errors <- c(errors, "Planned sample sizes must be increasing")
  }
  errors
}

# Information at every stage: observed up to `stage`, then scaled by the
# planned values for the stages not reached
full_info <- function(info_vector, planned, stage, max_stage) {
  if (stage >= max_stage) return(info_vector)
  observed <- info_vector[seq_len(stage)]
  later <- (stage + 1):max_stage
  c(observed, observed[stage] * planned[later] / planned[stage])
}

#' Compute one group sequential estimator
#'
#' @param design A design from one of the `design_*()` functions.
#' @param estimator One of `estimator_labels` (e.g. "mue").
#' @param stage Stage the trial stopped at.
#' @param max_stage Maximum number of stages in the design.
#' @param lower,upper Futility and superiority bounds on the Z scale for
#'   stages 1 to `max_stage - 1` (numbers or comma separated strings).
#' @param search Search interval for the root finding or optimisation.
#' @param stage_conditional Stage to condition on, for the cMLE.
#' @param planned Planned cumulative sample size (or information fraction) at
#'   every stage. Only used by the ubc-MLE after an early stop.
#' @param control Settings from [gs_control()].
#' @return A number (or numbers), or a character vector of error messages.
#' @noRd
gs_estimate <- function(design, estimator, stage, max_stage, lower = NULL,
                        upper = NULL, search = NULL, stage_conditional = stage,
                        planned = NULL, control = gs_control()) {

  estimator <- match.arg(estimator, unname(estimator_labels))
  lower <- vector_input(lower)
  upper <- vector_input(upper)
  search <- vector_input(search)
  planned <- suppressWarnings(vector_input(planned))

  errors <- c(design$check(stage, max_stage),
              stage_input_checks(stage = stage, max_stage = max_stage))
  if (estimator %in% needs_bounds) {
    errors <- c(errors, check_limits(lower, upper, stage, max_stage))
  }
  if (estimator %in% needs_search) {
    errors <- c(errors, check_search(search))
  }
  if (estimator == "cmle") {
    errors <- c(errors, check_stage_conditional(stage_conditional, stage))
  }
  if (estimator == "ubc_mle") {
    errors <- c(errors, check_planned(planned, stage, max_stage))
  }
  if (!is.null(errors)) {
    return(errors)
  }

  # Estimators with a closed form on the original scale
  if (estimator == "ovr_mle") return(design$mle(stage))
  if (estimator == "stg1_mle") return(design$mle(1))
  if (estimator == "cmle") return(design$cmle(stage_conditional))

  # Estimators that work on the standardised (information, Z) scale
  s <- design$stats()
  c_region <- matrix(c(lower, upper), ncol = 2, byrow = FALSE)
  ct <- control
  z <- s$z[stage]

  tryCatch(
    switch(estimator,
      mue = mue(stage = stage, max_stage = max_stage, c_region = c_region,
                info_vector = s$info_vector, z = z, tolerance = ct$tolerance,
                theta_lower = search[1], theta_upper = search[2],
                tail_type = ct$tail_type, max_iter = ct$max_iter, n = ct$n),
      umvue = umvue(stage = stage, max_stage = max_stage, c_region = c_region,
                    info_vector = s$info_vector, z = z, eps = ct$eps,
                    rel_tol = ct$rel_tol, abs_tol = ct$abs_tol,
                    subdivisions = ct$subdivisions),
      ubc_mle = ubc_MLE(mle = design$mle(stage), stage = stage,
                        max_stage = max_stage,
                        info_vector = full_info(s$info_vector, planned,
                                                stage, max_stage),
                        c_region = c_region, theta_lower = search[1],
                        theta_upper = search[2], eps = ct$eps,
                        rel_tol = ct$rel_tol, abs_tol = ct$abs_tol),
      cmue = cmue(stage = stage, max_stage = max_stage, c_region = c_region,
                  info_vector = s$info_vector, z = z,
                  tolerance = ct$tolerance, theta_lower = search[1],
                  theta_upper = search[2]),
      umvcue = umvcue(stage = stage, max_stage = max_stage,
                      c_region = c_region, info_vector = s$info_vector, z = z,
                      eps = ct$eps, rel_tol = ct$rel_tol,
                      abs_tol = ct$abs_tol, subdivisions = ct$subdivisions),
      cbc_mle = cbc_MLE(mle = design$mle(stage), stage = stage,
                        max_stage = max_stage, info_vector = s$info_vector,
                        c_region = c_region, theta_lower = search[1],
                        theta_upper = search[2], eps = ct$eps,
                        rel_tol = ct$rel_tol, abs_tol = ct$abs_tol)
    ),
    error = function(e) {
      paste0("Error when computing estimator please check input/control ",
             "parameters ", e$message)
    }
  )
}
