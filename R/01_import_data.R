#' Import RNA-seq count data and sample information
#'
#' @description
#' Imports RNA-seq count data and sample information from
#' tab-separated text files. Validates the input data and
#' arranges the sample information to match the count data.
#'
#' @param counts_file Character string specifying the path
#' to the RNA-seq count file. The first column must be Gene.
#'
#' @param sample_file Character string specifying the path
#' to the sample information file. Required columns are
#' sample, individual, sex and disease.
#'
#' @return
#' A list containing two data frames:
#' \itemize{
#'   \item counts: Validated RNA-seq count data.
#'   \item samples: Sample information arranged in the
#'   same order as the count data.
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' rna_data <- import_data("counts.txt", "samples.txt")
#' head(rna_data$counts)
#' head(rna_data$samples)
#' }

import_data <- function(counts_file, sample_file) {

  # Check whether the input files exist
  if (!file.exists(counts_file)) {
    stop("Count file does not exist.")
  }

  if (!file.exists(sample_file)) {
    stop("Sample file does not exist.")
  }

  # Import the datasets
  counts <- utils::read.delim(counts_file,
                              header = TRUE,
                              check.names = FALSE)

  samples <- utils::read.delim(sample_file,
                               header = TRUE,
                               check.names = FALSE,
                               colClasses = "character")

  # Check required columns
  if (ncol(counts) < 2 || names(counts)[1] != "Gene") {
    stop("Count data must start with a Gene column.")
  }

  required_columns <- c("sample", "individual", "sex", "disease")

  if (!all(required_columns %in% colnames(samples))) {
    stop("Required sample information columns are missing.")
  }

  # Check for missing values
  if (anyNA(counts) || anyNA(samples)) {
    stop("Missing values detected.")
  }

  # Check for duplicate identifiers
  if (anyDuplicated(counts$Gene) > 0) {
    stop("Duplicate gene identifiers detected.")
  }

  if (anyDuplicated(samples$sample) > 0 ||
      anyDuplicated(colnames(counts)[-1]) > 0) {
    stop("Duplicate sample identifiers detected.")
  }

  # Check whether counts are numeric
  if (!all(sapply(counts[, -1, drop = FALSE], is.numeric))) {
    stop("Gene counts must be numeric.")
  }

  # Check for invalid count values
  count_matrix <- as.matrix(counts[, -1, drop = FALSE])

  if (any(!is.finite(count_matrix)) ||
      any(count_matrix < 0) ||
      any(count_matrix != floor(count_matrix))) {
    stop("Gene counts must be finite, non-negative integers.")
  }

  # Check whether sample names match
  if (!setequal(colnames(counts)[-1], samples$sample)) {
    stop("Sample names do not match.")
  }

  # Arrange the sample table
  samples <- samples[match(colnames(counts)[-1],
                           samples$sample), ]

  # Return both datasets
  return(list(counts = counts,
              samples = samples))
}
