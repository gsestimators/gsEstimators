# gsEstimators

Hello and welcome to the "group sequential estimators" shiny app!

This project aims to allow a range of different estimators to be calculated for different endpoints for group sequential trials. 
## Endpoints and Trial Types
- Binary: Single-Arm, Two-Arm
- Normal: Single-Arm, 

## Trial Types
- 

Estimators for the treatment effect after a group sequential trial (MLE, MUE,
UMVUE, ubc-MLE, cMLE, cMUE, UMVCUE, cbc-MLE), with a Shiny app.

```r
library(gsEstimators)
run_app()
```

## Code layout

| File | What it does |
|---|---|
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

## Tests

`tests/testthat/expected-values.R` holds every estimator's output for a set of
cases, recorded before the refactor. Run the tests after installing:

```r
testthat::test_local()
```
