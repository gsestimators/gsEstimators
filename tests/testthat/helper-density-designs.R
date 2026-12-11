# Designs shared by test-dsnorm.R and test-zk-conditional-dsnorm.R -------------
#
# MUSEC information levels c(313, 394), with and without a finite futility
# bound, plus a 3-stage design. c_region holds the continuation region
# (lower, upper) for stages 1 to max_stage - 1.
density_designs <- list(
  musec_2_stage = list(
    max_stage   = 2,
    info_vector = c(313, 394),
    c_region    = rbind(c(-Inf, 2.797))
  ),
  musec_2_stage_futility = list(
    max_stage   = 2,
    info_vector = c(313, 394),
    c_region    = rbind(c(-1, 2.797))
  ),
  three_stage = list(
    max_stage   = 3,
    info_vector = c(313, 394, 480),
    c_region    = rbind(c(-1, 3.471),
                        c( 0, 2.454))
  )
)

density_thetas <- c(0, 0.05, 0.15)

# z values chosen to fall below, inside and above the continuation regions
density_z_values <- c(-3, -1.5, -0.5, 0.5, 1.5, 2.6, 3, 3.6, 4.5)

density_case_label <- function(design_name, ...) {
  args <- list(...)
  paste0(design_name, ": ",
         paste(names(args), signif(unlist(args), 4), sep = " = ", collapse = ", "))
}
