#' Step-by-step scripts of the FLacc case studies
#'
#' FLacc ships one R script per case study of the user guide (simulated data-moderate stocks, ICES and Pacific
#' age-based stocks, and SS3 stocks converted to FLacc), with the data they need in `extdata`. Each script goes step
#' by step from reading and plotting the data to the model, its diagnostics, results and forecasts.
#' @param name optional: part of a script name (e.g. `"emperor"`) to return the path of that script only.
#' @return a data frame with the script, the case study and the path of each script; with `name`, the path.
#' @examples
#' flacc_scripts()
#' \dontrun{
#' file.edit(flacc_scripts("emperor"))   # open the emperor script, then run it step by step
#' source(flacc_scripts("snapper"), echo = TRUE)
#' }
#' @export
flacc_scripts <- function(name = NULL) {
  dir <- system.file("scripts", package = "FLacc")
  if (!nzchar(dir)) stop("no scripts found: reinstall FLacc")
  ix <- utils::read.csv(file.path(dir, "index.csv"), stringsAsFactors = FALSE)
  ix$path <- file.path(dir, ix$script)
  if (is.null(name)) return(ix[, c("script", "title", "path")])
  k <- grep(name, ix$script, ignore.case = TRUE)
  if (length(k) != 1) stop("'", name, "' matches ", length(k), " scripts: ", paste(ix$script, collapse = ", "))
  ix$path[k]
}
