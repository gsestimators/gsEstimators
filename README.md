# gsEstimators

Hello and welcome to the "group sequential estimators" shiny app!

This project aims to support the calculation of multiple treatment effect estimators after a group sequential trial through a Shiny app.


## Endpoints and Trial Types
- Binary: Single-Arm, Two-Arm parallel
- Normal: Single-Arm, Two-Arm parallel, Paired, Crossover

Time to event endpoints are planned but not implemented yet.

## Estimators
Descriptions of all estimators are in Robertson et al. (2023), [Point estimation for adaptive trial designs I: A methodological review](https://doi.org/10.1002/sim.9605), *Statistics in Medicine*. Worked examples are in [Part II](https://doi.org/10.1002/sim.9734).
--Note Add more references to papers and articles used for the implementation and testing

- Overall MLE: maximum likelihood estimator using all data up to the stopping stage 
- Stage One MLE: maximum likelihood estimator using stage one data only
- MUE: median unbiased estimator
- UMVUE: uniformly minimum unbiased estimator
- ubc-MLE: unconditional bias-corrected MLE
- cMLE: conditional maximum likelihood estimator, conditional on the stopping stage
- cMUE: conditional median unbiased estimator, conditional on the stopping stage
- UMVVCUE: uniformly minimum variance conditionally unbiased estimator
- cbc-MLE: conditional bias-corrected MLE, conditional on stopping stage

## Installing The Package
```r
# Make sure devtools is installed
devtools::install_github("gsestimators/gsEstimators")
```
## Running The Package
```r
library(gsEstimators)
run_app()
```

## Code layout

| File | What it does |
------------------------------------------------------------------------------------------------------------------------------------------
| `R/designs.R` | One `design_*()` per trial type. Turns raw summary data into information levels and Z statistics, plus the naive MLEs. |
| `R/estimate.R` | `gs_estimate()`: validates inputs and computes any estimator for any design. |
| `R/est_*.R`, `R/dist_*.R` | The estimators and the group sequential densities they use, on the (information, Z) scale. |
| `R/check_*.R` | Input checks that return error messages. |
| `R/app_designs.R` | The designs offered in the app, with their input labels and defaults. Add a design here. |
| `R/app.R` | The Shiny app in one file: page layout, the inputs shown for each trial type and estimator, and the call to `gs_estimate()`. |

Example without the app:
```r
d <- gsEstimators:::design_normal_parallel(
  mu_c = c(3, 2.8), mu_e = c(5.2, 6), n_c = c(34, 78), n_e = c(34, 78),
  var_c = 25, var_e = 25)
gsEstimators:::gs_estimate(d, "mue", stage = 2, max_stage = 2,
                           lower = -Inf, upper = 2.797, search = c(-10, 10))
```
## Planned Work
- Add bootstrapped confidence intervals and p-values
- Add simulation of a 4 stage trial to show each estimator
- Add Time to event endpoints
- Add a md file with how each estimator was implemented and how trial data is converted to the canonical distribution.
