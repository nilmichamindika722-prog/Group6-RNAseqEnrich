#' Export differentially expressed genes to Excel
#'
#' @description
#' This function saves the results obtained from filter_degs()
#' into an Excel workbook. The summary, significant genes,
#' upregulated genes and downregulated genes are stored in
#' separate worksheets.
#'
#' @param deg_results A list of results returned by the
#' filter_degs() function.
#'
#' @param file The name and location of the Excel file
#' where the results should be saved.
#'
#' @param overwrite A logical value indicating whether an
#' existing file can be replaced. The default is FALSE.
#'
#' @return The path to the saved Excel file, returned invisibly.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' degs <- filter_degs(de_results)
#' export_degs(degs, file = "DEGs.xlsx")
#' }




export_degs <- function(deg_results, file, overwrite = FALSE) {

  # Check the input results
  required_names <- c(
    "summary", "significant", "upregulated", "downregulated"
  )

  if (!is.list(deg_results) ||
      !all(required_names %in% names(deg_results))) {
    stop("Input must contain the results from filter_degs().")
  }

  if (!all(vapply(deg_results[required_names],
                  is.data.frame, logical(1)))) {
    stop("All result tables must be data frames.")
  }

  # Check the output file
  if (!is.character(file) || length(file) != 1 ||
      is.na(file) || !nzchar(file)) {
    stop("Provide a valid output file path.")
  }

  if (!grepl("\\.xlsx$", file, ignore.case = TRUE)) {
    stop("The output file must have an .xlsx extension.")
  }

  if (!dir.exists(dirname(file))) {
    stop("The output directory does not exist.")
  }

  # Check an existing file can be replaced
  if (!is.logical(overwrite) || length(overwrite) != 1 ||
      is.na(overwrite)) {
    stop("Overwrite must be TRUE or FALSE.")
  }

  if (file.exists(file) && !overwrite) {
    stop("The output file already exists.")
  }

  # Organize the results into separate worksheets
  sheets <- list(
    Summary = deg_results$summary,
    Significant_DEGs = deg_results$significant,
    Upregulated = deg_results$upregulated,
    Downregulated = deg_results$downregulated
  )

  # Save the results as an Excel workbook
  openxlsx::write.xlsx(
    sheets,
    file = file,
    overwrite = overwrite
  )

  return(invisible(file))
}
