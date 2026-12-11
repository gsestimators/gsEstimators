# Module: the trial data inputs for one design ------------------------------------
#
# One instance per entry of app_designs. The inputs are shown only while that
# design is selected, so values typed into one design are kept when switching.

design_data_ui <- function(id, design) {
  ns <- NS(id)
  fields <- lapply(names(design$inputs), function(name) {
    spec <- design$inputs[[name]]
    column(width = 6,
           textInput(inputId = ns(name), label = spec[[1]], value = spec[[2]]))
  })
  conditionalPanel(condition = design_condition(design),
                   do.call(fluidRow, fields))
}

# Returns a reactive that builds the design object from the current inputs
design_data_server <- function(id, design) {
  moduleServer(id, function(input, output, session) {
    reactive({
      values <- lapply(names(design$inputs), function(name) input[[name]])
      names(values) <- names(design$inputs)
      do.call(design$build, values)
    })
  })
}
