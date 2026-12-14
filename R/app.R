# The Shiny app --------------------------------------------------------------------
#
# How it fits together, top to bottom:
#
#   app_ui()      lays out the page: a sidebar (endpoint, trial type, estimator,
#                 stages, stopping bounds) and three cards (control settings,
#                 trial data, output).
#   app_server()  waits for the Calculate button, reads the inputs, calls
#                 gs_estimate() and shows the answer.
#
# Two cards change with the dropdowns, using conditionalPanel(): a panel whose
# condition is false is hidden in the browser, but its inputs keep their values.
#   - Trial data: one block of inputs per trial type in app_designs
#     (app_designs.R), each shown only while that trial type is selected.
#   - Control settings: each group is shown only for the estimators that use it.
#
# No statistics happen here: every estimate comes from gs_estimate() in
# estimate.R. To add a trial type, add an entry to app_designs.R; nothing in
# this file needs to change.


# Helpers for the page --------------------------------------------------------------

# JavaScript condition that is true while the estimator dropdown is one of `ids`
when_estimator <- function(ids) {
  paste(sprintf("input.estimator == '%s'", ids), collapse = " || ")
}

# Input id of one data field of one trial type, e.g. "normal_parallel__mu_c".
# The prefix keeps the trial types apart: several have a field called n_e.
data_input_id <- function(design_id, field) {
  paste0(design_id, "__", field)
}

# The data inputs of one trial type, shown only while it is selected
data_inputs_ui <- function(design_id) {
  design <- app_designs[[design_id]]
  fields <- lapply(names(design$inputs), function(field) {
    spec <- design$inputs[[field]]   # list(label, default value)
    column(width = 6,
           textInput(data_input_id(design_id, field),
                     label = spec[[1]],
                     value = spec[[2]]))
  })
  conditionalPanel(design_condition(design), do.call(fluidRow, fields))
}

# The control settings, each group shown only for the estimators that use it
controls_ui <- function() {
  tagList(
    p("Settings for the numerical methods. Input single values as a number
      (e.g. 5.5) and multiple values as a comma separated list (e.g. 1, 2, 5)."),

    # Search interval for the root finding (MUE, cMUE, ubc-MLE, cbc-MLE)
    conditionalPanel(when_estimator(needs_search),
      tags$h6("Search Region"),
      textInput("search", "Lower and upper search limits (csv):", value = "-1,1")
    ),

    conditionalPanel(when_estimator("cmle"),
      tags$h6("Conditional Stopping Stage"),
      numericInput("stage_conditional",
                   "Choose stage to condition on (at least 2, at most the stage reached):",
                   min = 2, max = 1000000, value = 2)
    ),

    conditionalPanel(when_estimator(c("umvue", "umvcue", "ubc_mle", "cbc_mle")),
      tags$h6("Arguments for Integrate Function"),
      fluidRow(
        column(4, numericInput("rel_tol", "Relative tolerance:",
                               min = 0.0001220703, max = 1, value = 0.0001220703)),
        column(4, numericInput("abs_tol", "Absolute tolerance:",
                               min = 0.0001220703, max = 1, value = 0.0001220703)),
        column(4, numericInput("subdivisions", "Subdivisions:",
                               min = 100, max = 10000, value = 100))
      )
    ),

    conditionalPanel(when_estimator(c("mue", "cmue")),
      tags$h6("Arguments for Root Finding"),
      fluidRow(
        column(6, numericInput("tolerance", "Tolerance:",
                               min = 0.0001220703, max = 1, value = 0.0001220703)),
        column(6, numericInput("max_iter", "Maximum iterations:",
                               min = 1000, max = 10000, value = 1000)),
        column(6, numericInput("n", "Maximum sub-intervals:",
                               min = 100, max = 10000, value = 100)),
        column(6, radioButtons("tail_type", "Tail type for median unbiased estimation:",
                               choices = list("Two-tailed" = "two",
                                              "Upper tail only" = "upper",
                                              "Lower tail only" = "lower"),
                               selected = "upper"))
      )
    )
  )
}


# The page ----------------------------------------------------------------------------

app_ui <- function() {
  page_sidebar(
    theme = bs_theme(bootswatch = "cerulean"),
    title = "Group Sequential Estimators",

    sidebar = sidebar(
      tags$h5("Estimators"),
      selectInput("endpoint_type", "Select type of endpoint:",
                  choices = names(app_endpoints), selected = "Binary"),
      selectInput("trial_type", "Choose type of trial:",
                  choices = app_endpoints$Binary$types,
                  selected = app_endpoints$Binary$selected),
      selectInput("estimator", "Choose estimator:",
                  choices = estimator_labels, selected = "ovr_mle"),

      tags$hr(),
      tags$h5("Stages"),
      numericInput("maximum_stages", "Maximum number of trial stages:",
                   min = 1, max = NA, value = 2, step = 1),
      numericInput("stage_reached", "Trial stage reached:",
                   min = 1, max = NA, value = 2, step = 1),
      # No planned-information input: the ubc-MLE after an early stop returns
      # an error asking for it (see check_planned() in estimate.R)

      tags$hr(),
      tags$h5("Stopping bounds"),
      textInput("lower_bound", "Futility bounds (csv):", value = "-Inf"),
      textInput("upper_bound", "Superiority bounds (csv):", value = "2.797")
    ),

    layout_columns(
      card(tags$h5("Control Panel"), controls_ui()),

      card(tags$h5("Trial Data"),
           p("Input single values as a number (e.g. 50) and multiple values as
             a comma separated list (e.g. 100, 200, 500)."),
           lapply(names(app_designs), data_inputs_ui),
           conditionalPanel("input.endpoint_type == 'Time to Event'",
             p("Time to event estimators are not implemented yet."))
      ),

      card(tags$h5("Output"),
           actionButton("calc_butt", "Calculate estimator"),
           uiOutput("result")),

      col_widths = c(6, 6, 12),
      row_heights = c(4, 2, 2)
    )
  )
}


# What happens when inputs change -------------------------------------------------------

app_server <- function(input, output, session) {

  # A new endpoint offers its own trial types
  observeEvent(input$endpoint_type, {
    ep <- app_endpoints[[input$endpoint_type]]
    updateSelectInput(session, "trial_type", choices = ep$types,
                      selected = ep$selected)
  }, ignoreInit = TRUE)

  # Binary effects are risk differences, so they need a narrower default search
  observeEvent(input$endpoint_type, {
    updateTextInput(session, "search",
                    value = if (input$endpoint_type == "Binary") "-1,1" else "-10,10")
  })

  # The raw data inputs of one trial type, as a named list of text values
  read_trial_data <- function(design_id) {
    fields <- names(app_designs[[design_id]]$inputs)
    values <- lapply(fields, function(field) input[[data_input_id(design_id, field)]])
    setNames(values, fields)
  }

  # Recalculate on the button, and when the endpoint, trial type or estimator
  # changes
  result <- eventReactive(
    list(input$calc_butt, input$endpoint_type,
         input$trial_type, input$estimator), {
      design_id <- find_design(input$endpoint_type, input$trial_type)
      if (is.null(design_id)) return(NULL)   # e.g. time to event

      # Build the trial data object, e.g. design_normal_parallel(mu_c = ..., ...)
      design <- do.call(app_designs[[design_id]]$build, read_trial_data(design_id))

      gs_estimate(design, input$estimator,
                  stage = input$stage_reached,
                  max_stage = input$maximum_stages,
                  lower = input$lower_bound, upper = input$upper_bound,
                  search = input$search,
                  stage_conditional = input$stage_conditional,
                  control = gs_control(rel_tol = input$rel_tol,
                                       abs_tol = input$abs_tol,
                                       subdivisions = input$subdivisions,
                                       tolerance = input$tolerance,
                                       max_iter = input$max_iter, n = input$n,
                                       tail_type = input$tail_type))
    })

  output$result <- renderUI({
    res <- result()
    req(!is.null(res))
    estimator_name <- names(estimator_labels)[estimator_labels == input$estimator]
    format_result(res, estimator_name, input$endpoint_type)
  })
}

# The estimate as a sentence, or the list of input errors
format_result <- function(result, estimator, endpoint) {
  if (is.numeric(result)) {
    if (length(result) == 1) {
      return(p(paste0("The ", estimator, " for the ", endpoint,
                      " endpoint is ", round(result, 5))))
    }
    if (length(result) == 0) {
      return(p("No estimate found in the search region; try widening it."))
    }
    lines <- paste0("The ", endpoint, " result ", seq_along(result), " is: ",
                    round(result, 5))
    return(tagList(lapply(lines, p)))
  }
  lines <- c(paste0("You have ", length(result), " Error(s):"), result)
  tagList(lapply(lines, p))
}
