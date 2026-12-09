#' Launch the gsEstimators Shiny App
#'
#' Runs the Shiny application bundled in the package.
#'
#' @param ... Further arguments passed to [shiny::shinyApp()], such as
#'   `options = list(port = 3838)`.
#'
#' @return A Shiny app object; printing it (or calling it at the console)
#'   starts the app.
#' @export
run_app <- function(...) {
  shiny::shinyApp(ui = app_ui(), server = app_server, ...)
}
