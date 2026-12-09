# Module: the estimate, or the list of input errors ---------------------------------

result_ui <- function(id) {
  uiOutput(NS(id, "text"))
}

# result: reactive returning a number, numbers, a character vector of errors,
#   or NULL (nothing to show).
# label: reactive returning the estimator and endpoint names for the sentence.
result_server <- function(id, result, label) {
  moduleServer(id, function(input, output, session) {
    output$text <- renderUI({
      res <- result()
      req(!is.null(res))
      format_result(res, label()$estimator, label()$endpoint)
    })
  })
}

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
