# Module: control settings for the numerical methods -------------------------------
#
# Only the settings the selected estimator uses are shown. The conditions read
# the top level `estimator` input, which lives outside this module.

shown_for <- function(estimators) {
  paste(sprintf("input.estimator == '%s'", estimators), collapse = " || ")
}

controls_ui <- function(id) {
  ns <- NS(id)
  tagList(
    p("Card for defining the control input values used within each estimator
      function. Input single values as a number (e.g. 5.5) and multiple values
      as a comma separated list (e.g. 1, 2, ..., 5)."),
    br(),

    fluidRow(column(width = 6,
      tags$h6("Arguments for Density Approximation", style = "margin-top: -8px;"),
      numericInput(ns("epsilon"), "Epsilon (argument for probability density):",
                   min = 1e-10, max = 1, value = 1e-5)
    )),

    # Search interval for the root finding (MUE, cMUE) or optimisation
    # (ubc-MLE, cbc-MLE)
    conditionalPanel(shown_for(needs_search),
      fluidRow(column(width = 6,
        tags$h6("Search Region", style = "margin-top: -8px;"),
        textInput(ns("search"), "Lower and upper search limits (csv):",
                  value = "-1,1")
      ))
    ),

    conditionalPanel(shown_for("cmle"),
      fluidRow(column(width = 6,
        tags$h6("Conditional Stopping Stage", style = "margin-top: -8px;"),
        numericInput(ns("stage_conditional"),
                     "Choose stage to condition on (at least 2, at most the stage reached):",
                     min = 2, max = 1000000, value = 2)
      ))
    ),

    conditionalPanel(shown_for(c("umvue", "umvcue", "ubc_mle", "cbc_mle")),
      tags$h6("Arguments for Integrate Function", style = "margin-top: -8px;"),
      fluidRow(
        column(width = 4,
               numericInput(ns("rel_tol"), "Relative Tolerance (argument for integrate):",
                            min = 0.0001220703, max = 1, value = 0.0001220703)),
        column(width = 4,
               numericInput(ns("abs_tol"), "Absolute Tolerance (argument for integrate):",
                            min = 0.0001220703, max = 1, value = 0.0001220703)),
        column(width = 4,
               numericInput(ns("subdivisions"), "Subdivisions (argument for integrate):",
                            min = 100, max = 10000, value = 100))
      )
    ),

    conditionalPanel(shown_for(c("mue", "cmue")),
      tags$h6("Arguments for Uniroot", style = "margin-top: -8px;"),
      fluidRow(
        column(width = 6,
               numericInput(ns("tolerance"), "Tolerance:",
                            min = 0.0001220703, max = 1, value = 0.0001220703)),
        column(width = 6,
               numericInput(ns("max_iter"), "Maximum iterations",
                            min = 1000, max = 10000, value = 1000)),
        column(width = 6,
               numericInput(ns("n"), "Maximum sub-intervals:",
                            min = 100, max = 10000, value = 100)),
        column(width = 6,
               radioButtons(ns("tail_type"), "Tail type for median unbiased estimation:",
                            choices = list("Two-tailed" = "two",
                                           "Upper tail only" = "upper",
                                           "Lower tail only" = "lower"),
                            selected = "upper"))
      )
    )
  )
}

# Returns a reactive list(control, search, stage_conditional)
controls_server <- function(id, endpoint) {
  moduleServer(id, function(input, output, session) {

    # Effects on the risk difference scale need a narrower default search
    observeEvent(endpoint(), {
      updateTextInput(session, "search",
                      value = if (endpoint() == "Binary") "-1,1" else "-10,10")
    })

    reactive(list(
      control = gs_control(eps = input$epsilon, rel_tol = input$rel_tol,
                           abs_tol = input$abs_tol,
                           subdivisions = input$subdivisions,
                           tolerance = input$tolerance,
                           max_iter = input$max_iter, n = input$n,
                           tail_type = input$tail_type),
      search = input$search,
      stage_conditional = input$stage_conditional
    ))
  })
}
