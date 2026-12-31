#' Run a local DUST-Explorer to query and visualize analysis results.
#' @param result.dir: the directory containing DUST analysis result files. These files can be downloaded for pre-computed TCGA results for from running DUST for user-provided mutation files.
#' @export
run_explorer <- function(result.dir = NULL, launch.browser = TRUE, ...) {
  result_dir = result.dir
  if (!is.null(result_dir)) {
    result_dir <- normalizePath(path.expand(result_dir), mustWork = TRUE)
    old <- options(result_dir = result_dir)
    on.exit(options(old), add = TRUE)
  }

  app_dir <- tryCatch(
	expr = system.file("dust-explorer", package = "DUST", mustWork = TRUE),
	error = function(e) 'dust-explorer',
	finally = {}
	)
  
  shiny::runApp(appDir = app_dir, launch.browser = launch.browser)
}

