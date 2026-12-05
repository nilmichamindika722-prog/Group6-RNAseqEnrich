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
