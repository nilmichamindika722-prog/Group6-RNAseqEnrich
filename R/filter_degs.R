#' Identify differentially expressed genes
#'
#' @description
#' This function selects genes based on their FDR and log2
#' fold-change values. The selected genes are then divided
#' into upregulated and downregulated groups. A summary is
#' also provided to show how many genes belong to each group.
#'
#' @param de_results The results obtained from the
#' differential_expression() function.
#'
#' @param fdr_cutoff The maximum FDR threshold used to select
#' significant genes. The default value is 0.05, and only
#' genes with an FDR below this value are selected.
#'
#' @param logfc_cutoff The minimum absolute log2 fold change
#' required to select a gene. The default value is 1.
#'
#' @return A list containing:
#' \itemize{
#'   \item significant: All genes that meet both thresholds.
#'   \item upregulated: Selected genes with increased expression.
#'   \item downregulated: Selected genes with decreased expression.
#'   \item summary: A table showing the number of genes in each group.
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' degs <- filter_degs(de_results)
#' degs$summary
#' }


filter_degs <- function(de_results,
                        fdr_cutoff = 0.05,
                        logfc_cutoff = 1) {

  # Check the input is a data frame
  if (!is.data.frame(de_results)) {
    stop("Differential expression results must be a data frame.")
  }

  # Check required columns
  required_columns <- c("Gene", "logFC", "FDR")

  if (!all(required_columns %in% colnames(de_results))) {
    stop("Required differential expression columns are missing.")
  }

  # Validate the FDR threshold
  if (!is.numeric(fdr_cutoff) ||
      length(fdr_cutoff) != 1 ||
      !is.finite(fdr_cutoff) ||
      fdr_cutoff <= 0 ||
      fdr_cutoff > 1) {
    stop("FDR cutoff must be greater than 0 and at most 1.")
  }

  # Validate the log2 fold-change threshold
  if (!is.numeric(logfc_cutoff) ||
      length(logfc_cutoff) != 1 ||
      !is.finite(logfc_cutoff) ||
      logfc_cutoff <= 0) {
    stop("LogFC cutoff must be a positive number.")
  }

  # Check logFC and FDR values are numeric
  if (!is.numeric(de_results$logFC) ||
      !is.numeric(de_results$FDR)) {
    stop("LogFC and FDR values must be numeric.")
  }

  # Check for missing or invalid values
  if (any(!is.finite(de_results$logFC)) ||
      any(!is.finite(de_results$FDR)) ||
      any(de_results$FDR < 0 | de_results$FDR > 1)) {
    stop("Invalid logFC or FDR values detected.")
  }

  # Select significant differentially expressed genes
  significant <- de_results[
    de_results$FDR < fdr_cutoff &
      abs(de_results$logFC) >= logfc_cutoff,
    , drop = FALSE
  ]

  # Select upregulated genes
  upregulated <- significant[
    significant$logFC >= logfc_cutoff,
    , drop = FALSE
  ]

  # Select downregulated genes
  downregulated <- significant[
    significant$logFC <= -logfc_cutoff,
    , drop = FALSE
  ]

  # Create a summary of the results
  summary <- data.frame(
    total_tested = nrow(de_results),
    significant_degs = nrow(significant),
    upregulated = nrow(upregulated),
    downregulated = nrow(downregulated),
    non_significant = nrow(de_results) - nrow(significant)
  )

  # Return the filtered results and summary
  return(list(
    significant = significant,
    upregulated = upregulated,
    downregulated = downregulated,
    summary = summary
  ))
}
