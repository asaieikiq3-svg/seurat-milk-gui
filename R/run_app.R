#' Start the Seurat x MILK GUI.
#'
#' @param max_upload_gb Maximum upload size in GB (browser uploads only; the
#'   folder / path options read files directly and have no limit).
#' @param launch.browser Open the app in the default browser.
#' @param ... Passed to [shiny::runApp()], e.g. `port = 8080`.
#' @export
run_app <- function(max_upload_gb = 20, launch.browser = TRUE, ...) {
  old <- options(shiny.maxRequestSize = max_upload_gb * 1024^3)
  on.exit(options(old), add = TRUE)
  app <- shiny::shinyApp(ui = app_ui(), server = app_server)
  shiny::runApp(app, launch.browser = launch.browser, ...)
}
