# Shiny app: layout and wiring -------------------------------------------------------
#
# The app is assembled from modules:
#   mod_design_data.R  trial data inputs, one instance per design in app_designs
#   mod_controls.R     numerical settings for the selected estimator
#   mod_result.R       the estimate or the input errors
# All estimates come from gs_estimate() in estimate.R.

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
      # The ubc-MLE needs the information at stages not reached after an
      # early stop; see check_planned() in estimate.R
      conditionalPanel("input.estimator == 'ubc_mle'",
        textInput("planned",
                  "Planned cumulative sample size (or information fraction) at every stage (csv), needed after an early stop:",
                  value = "")
      ),

      tags$hr(),
      tags$h5("Stopping bounds"),
      textInput("lower_bound", "Futility bounds (csv):", value = "-Inf"),
      textInput("upper_bound", "Superiority bounds (csv):", value = "2.797")
    ),

    layout_columns(
      card(tags$h5("Control Panel"), controls_ui("controls")),

      card(tags$h5("Trial Data"),
           p("Card for inputting the realised trial data for the chosen trial
             type. Input single values as a number (e.g. 50) and multiple
             values as a comma separated list (e.g. 100, 200, ..., 500)."),
           br(),
           tags$h6("Inputs:", style = "margin-top: -8px;"),
           lapply(names(app_designs), function(id) {
             design_data_ui(id, app_designs[[id]])
           }),
           conditionalPanel("input.endpoint_type == 'Time to Event'",
             p("Time to event estimators are not implemented yet."))
      ),

      card(tags$h5("Output"),
           actionButton("calc_butt", "Calculate estimator"),
           result_ui("result")),

      col_widths = c(6, 6, 12),
      row_heights = c(4, 2, 2)
    )
  )
}


app_server <- function(input, output, session) {

  # Offer the trial types of the chosen endpoint
  observeEvent(input$endpoint_type, {
    ep <- app_endpoints[[input$endpoint_type]]
    updateSelectInput(session, "trial_type", choices = ep$types,
                      selected = ep$selected)
  }, ignoreInit = TRUE)

  designs <- lapply(setNames(nm = names(app_designs)), function(id) {
    design_data_server(id, app_designs[[id]])
  })
  controls <- controls_server("controls", endpoint = reactive(input$endpoint_type))

  # Recalculate on the button, and when the endpoint, trial type or estimator
  # changes
  result <- eventReactive(
    list(input$calc_butt, input$endpoint_type, input$trial_type,
         input$estimator), {
      id <- find_design(input$endpoint_type, input$trial_type)
      if (is.null(id)) return(NULL)
      ctl <- controls()
      gs_estimate(designs[[id]](), input$estimator,
                  stage = input$stage_reached,
                  max_stage = input$maximum_stages,
                  lower = input$lower_bound, upper = input$upper_bound,
                  search = ctl$search,
                  stage_conditional = ctl$stage_conditional,
                  planned = input$planned,
                  control = ctl$control)
    })

  result_server("result", result, label = reactive(list(
    estimator = names(estimator_labels)[estimator_labels == input$estimator],
    endpoint = input$endpoint_type
  )))
}
