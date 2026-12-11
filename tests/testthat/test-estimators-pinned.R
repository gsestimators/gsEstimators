# Every estimator for every test case must reproduce the recorded output ------
source(test_path("expected-values.R"), local = TRUE)

for (case_name in names(test_cases)) {
  for (est in estimator_ids) {
    test_that(paste(case_name, est, "matches the recorded output"), {
      got <- run_case(test_cases[[case_name]], est)
      want <- expected[[case_name]][[est]]
      if (is.character(want)) {
        expect_type(got, "character")
        expect_identical(squish(got), want)
      } else {
        # 1e-6 rather than tighter: integrate() and pmvnorm() differ in the
        # 8th digit or so between machines (seen up to 1.6e-8 here)
        expect_equal(got, want, tolerance = 1e-6)
      }
    })
  }
}
