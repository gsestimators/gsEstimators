# gsEstimators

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
| `R/app.R`, `R/mod_*.R` | The Shiny app: layout, trial data module, control settings module, result module. |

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
