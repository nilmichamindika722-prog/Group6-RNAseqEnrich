
#' Perform differential expression analysis
#'
#' @description
#' Performs differential gene expression analysis using edgeR.
#' The analysis includes TMM normalization, dispersion estimation,
#' quasi-likelihood model fitting, statistical testing and
#' multiple-testing correction.
#'
#' @param filtered_data A list containing the filtered DGEList
#' object returned by filter_genes().
#'
#' @param design A numeric experimental design matrix.
#' The row names must match the sample identifiers and
#' follow the same sample order as the count data.
#'
#' @param coef A character string specifying the coefficient
#' to be tested in the design matrix.
#'
#' @return A data frame containing gene identifiers, log2 fold
#' changes, average log2 counts per million, F-statistics,
#' p-values and false discovery rates.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' results <- differential_expression(
#'   filtered_data,
#'   design,
#'   coef = "diseasecarcinoma"
#' )
#' }


differential_expression <- function(filtered_data, design, coef) {

  # Extract the filtered count data
  dge <- filtered_data$dge

  # Check, the input is a DGEList object
  if (!inherits(dge, "DGEList")) {
    stop("Input must contain a valid DGEList object.")
  }

  # Check, the design is a valid numeric matrix
  if (!is.matrix(design) || !is.numeric(design) ||
      any(!is.finite(design))) {
    stop("Design must be a finite numeric matrix.")
  }

  # Check the number of samples
  if (nrow(design) != ncol(dge$counts)) {
    stop("Design matrix and count data have different sample numbers.")
  }

  # Check whether sample names and order match
  if (!identical(rownames(design), colnames(dge$counts))) {
    stop("Design matrix and count data sample names or order do not match.")
  }

  # Check, the design matrix is full rank
  if (qr(design)$rank != ncol(design)) {
    stop("Design matrix is not full rank.")
  }

  # Check, residual degrees of freedom are available
  if (nrow(design) <= ncol(design)) {
    stop("Insufficient residual degrees of freedom.")
  }

  # Check, the coefficient exists
  if (!is.character(coef) || length(coef) != 1 ||
      is.na(coef) || !coef %in% colnames(design)) {
    stop("The selected coefficient is not in the design matrix.")
  }

  # Perform TMM normalization
  dge <- edgeR::calcNormFactors(
    dge,
    method = "TMM"
  )

  # Estimate the dispersion
  dge <- edgeR::estimateDisp(
    dge,
    design = design
  )

  # Fit the quasi-likelihood model
  fit <- edgeR::glmQLFit(
    dge,
    design = design
  )

  # Perform differential expression testing
  qlf <- edgeR::glmQLFTest(
    fit,
    coef = coef
  )

  # Extract all results and calculate FDR
  results <- edgeR::topTags(
    qlf,
    n = Inf,
    adjust.method = "BH"
  )$table

  # Add gene identifiers as a separate column
  results <- data.frame(
    Gene = rownames(results),
    results,
    row.names = NULL
  )

  # Return differential expression results
  return(results)
}
