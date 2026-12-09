
#' Filter lowly expressed genes from RNA-seq data
#'
#' @description
#' Removes genes with insufficient expression using the
#' filterByExpr function from the edgeR package.
#' The function also provides a summary of retained
#' and removed genes.
#'
#' @param rna_data A list containing count data and sample
#' information returned by import_data().
#'
#' @param design An optional experimental design matrix.
#' The rows must correspond to the samples in the count data.
#' If NULL, filtering is based on the disease groups.
#'
#' @return
#' A list containing three components:
#' \itemize{
#'   \item dge: Filtered edgeR DGEList object.
#'   \item samples: Original sample information.
#'   \item summary: Filtering statistics, including the
#'   original, retained and removed gene counts and
#'   the percentage of retained genes.
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' rna_data <- import_data("counts.txt", "samples.txt")
#' filtered_data <- filter_genes(rna_data)
#' filtered_data$summary
#' }



filter_genes <- function(rna_data, design = NULL) {

  # Extract count data and sample information
  counts <- rna_data$counts
  samples <- rna_data$samples

  # Convert count data into a numeric matrix
  count_matrix <- as.matrix(counts[, -1, drop = FALSE])
  rownames(count_matrix) <- counts$Gene

  # Check whether sample names are correctly aligned
  if (!identical(colnames(count_matrix), samples$sample)) {
    stop("Count data and sample information are not aligned.")
  }

  # Create experimental groups
  group <- factor(samples$disease)

  # Create an edgeR DGEList object
  dge <- edgeR::DGEList(
    counts = count_matrix,
    group = group
  )

  # Record the original number of genes
  original_genes <- nrow(dge)

  # Identify genes with sufficient expression
  if (is.null(design)) {
    keep <- edgeR::filterByExpr(dge, group = group)
  } else {
    keep <- edgeR::filterByExpr(dge, design = design)
  }

  # Check whether any genes remain
  if (!any(keep)) {
    stop("No genes remain after filtering.")
  }

  # Remove low-expression genes
  dge_filtered <- dge[keep, , keep.lib.sizes = FALSE]

  # Calculate filtering statistics
  retained_genes <- nrow(dge_filtered)
  removed_genes <- original_genes - retained_genes

  # Create a filtering summary
  filtering_summary <- data.frame(
    original_genes = original_genes,
    retained_genes = retained_genes,
    removed_genes = removed_genes,
    retained_percentage = round(
      retained_genes / original_genes * 100, 2
    )
  )

  # Return the filtered data and summary
  return(list(
    dge = dge_filtered,
    samples = samples,
    summary = filtering_summary
  ))
}
