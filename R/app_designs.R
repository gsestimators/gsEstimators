# Trial designs usable in the app
#
# Each entry names its endpoint and trial type as shown in the sidebar, the
# design_*() function that builds it, and the data inputs it needs. Input names
# match the arguments of the design function; each input is a label and a
# default value. Adding a design to the app only needs a new entry here.

csv_hint <- "(comma separated input):"

app_designs <- list(
  binary_single = list(
    endpoint = "Binary", trial_type = "Single-arm",
    build = "design_binary_single",
    inputs = list(
      n_e = list(paste("Cumulative stagewise sample size in the Experimental arm", csv_hint), "101, 143"),
      succ = list(paste("Cumulative number of events in the Experimental arm", csv_hint), "20, 36"),
      p_0 = list("Assumed event rate under the null hypothesis:", "0.125")
    )
  ),
  binary_two_arm = list(
    endpoint = "Binary", trial_type = "Two-arm",
    build = "design_binary_two_arm",
    inputs = list(
      n_c = list(paste("Cumulative stagewise sample size in the Control arm", csv_hint), "97, 134"),
      s_c = list(paste("Cumulative number of events in the Control arm", csv_hint), "12, 21"),
      n_e = list(paste("Cumulative stagewise sample size in the Experimental arm", csv_hint), "101, 143"),
      s_e = list(paste("Cumulative number of events in the Experimental arm", csv_hint), "27, 42")
    )
  ),
  normal_single = list(
    endpoint = "Normal", trial_type = "Single-arm",
    build = "design_normal_single",
    inputs = list(
      mu = list(paste("Experimental arm mean per stage", csv_hint), "5.2, 6"),
      n_e = list(paste("Cumulative stagewise sample size in the Experimental arm", csv_hint), "34, 78"),
      var = list("Known variance in the Experimental arm:", "25"),
      mu_null = list("Mean under the null hypothesis:", "3")
    )
  ),
  normal_parallel = list(
    endpoint = "Normal", trial_type = "Parallel",
    build = "design_normal_parallel",
    inputs = list(
      mu_c = list(paste("Control arm mean per stage", csv_hint), "3, 2.8"),
      mu_e = list(paste("Experimental arm mean per stage", csv_hint), "5.2, 6"),
      n_c = list(paste("Cumulative stagewise sample size in the Control arm", csv_hint), "34, 78"),
      n_e = list(paste("Cumulative stagewise sample size in the Experimental arm", csv_hint), "34, 78"),
      var_c = list("Known variance in the Control arm:", "25"),
      var_e = list("Known variance in the Experimental arm:", "25")
    )
  ),
  normal_paired = list(
    endpoint = "Normal", trial_type = "Paired",
    build = "design_normal_paired",
    inputs = list(
      mu_c = list(paste("Control arm mean per stage", csv_hint), "3, 2.8"),
      mu_e = list(paste("Experimental arm mean per stage", csv_hint), "5.2, 6"),
      n = list(paste("Cumulative number of pairs at each stage", csv_hint), "34, 78"),
      var = list("Known variance of the within-pair differences:", "25")
    )
  ),
  normal_crossover = list(
    endpoint = "Normal", trial_type = "Two Period Crossover",
    build = "design_normal_crossover",
    inputs = list(
      mu_ab = list(paste("Mean in the AB period group at each stage", csv_hint), "5.2, 6"),
      mu_ba = list(paste("Mean in the BA period group at each stage", csv_hint), "3, 2.8"),
      n_ab = list(paste("Sample size in the AB period group at each stage", csv_hint), "34, 78"),
      n_ba = list(paste("Sample size in the BA period group at each stage", csv_hint), "34, 78"),
      var_ab = list("Variance in the AB period group:", "25"),
      var_ba = list("Variance in the BA period group:", "25")
    )
  )
)

# Endpoints in the sidebar, with each one's trial types and default type.
# Types are named vectors: the name is the label shown in the app, the value
# is the trial_type used by app_designs and find_design().
app_endpoints <- list(
  "Binary" = list(types = c("Single-arm" = "Single-arm",
                            "Two-arm parallel" = "Two-arm"),
                  selected = "Two-arm"),
  "Normal" = list(types = c("Single-arm" = "Single-arm",
                            "Two-arm parallel" = "Parallel",
                            "Paired" = "Paired",
                            "Crossover" = "Two Period Crossover"),
                  selected = "Parallel"),
  # Not implemented yet.
  # Selecting it shows a notice instead of estimators
  "Time to Event" = list(types = c("Single-arm" = "Single-arm",
                                   "Two-arm parallel" = "Two-arm"),
                         selected = "Two-arm")
)

# Look up the design id for an endpoint and trial type (NULL if none)

# This takes a trial endpoint say "binary", and a trial type say "Single-arm"
# It loops over the names of the app_designs list which returns the string name for the entries of app_designs
# eg names(app_designs) returns "binary_single"    "binary_two_arm"   "normal_single"    "normal_parallel"  "normal_paired"    "normal_crossover"
# If the endpoint and trial_type match an entry in  the app designs the app_design name is returned else returning NULL
find_design <- function(endpoint, trial_type)
{
  for (id in names(app_designs))
  {
    temp_design <- app_designs[[id]]
    if (identical(temp_design$endpoint, endpoint) && identical(temp_design$trial_type, trial_type))
    {
      return(id)
    }
  }
  NULL
}

# JavaScript condition that is true when this design is selected
design_condition <- function(design) {
  sprintf("input.endpoint_type == '%s' && input.trial_type == '%s'",
          design$endpoint, design$trial_type)
}
