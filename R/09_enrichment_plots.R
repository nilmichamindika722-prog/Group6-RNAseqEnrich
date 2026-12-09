# Internal helper for validating enrichment plot inputs
validate_enrichment_plot <- function(results, show_category,
                                     min_categories = 1) {

  # Check the enrichment result object
  if (!inherits(results, "enrichResult")) {
    stop("Results must be an enrichResult object.")
  }

  # Check for empty enrichment results
  n_categories <- nrow(as.data.frame(results))

  if (n_categories == 0) {
    stop("No enriched categories are available to plot.")
  }

  # Check the requested number of categories
  if (!is.numeric(show_category) ||
      length(show_category) != 1 ||
      !is.finite(show_category) ||
      show_category < 1 ||
      show_category != floor(show_category)) {
    stop("show_category must be a positive whole number.")
  }

  # Limit the number to available categories
  show_category <- min(show_category, n_categories)

  # Check the minimum number of categories
  if (show_category < min_categories) {
    stop("Too few enriched categories to create this plot.")
  }

  return(show_category)
}
#' Create an enrichment dot plot
#'
#' Visualizes enriched GO terms or KEGG pathways using
#' gene ratios, gene counts and adjusted p-values.
#'
#' @param results An enrichResult object containing enrichment results.
#' @param show_category Number of enriched categories to display.
#'   Defaults to 10.
#'
#' @return A plot object representing the enrichment dot plot.
#' @export
#'
#' @examples
#' \dontrun{
#' plot_enrichment_dotplot(go_results, show_category = 10)
#' }

plot_enrichment_dotplot <- function(results, show_category = 10) {

  # Validate the input arguments
  show_category <- validate_enrichment_plot(
    results,
    show_category
  )

  plot <- enrichplot::dotplot(
    results,
    showCategory = show_category
  )

  return(plot)
}

#' Create a gene-concept network plot
#'
#' Visualizes relationships between enriched biological
#' categories and their associated genes.
#'
#' @param results An enrichResult object containing enrichment results.
#' @param show_category Number of enriched categories to display.
#'   Defaults to 5.
#'
#' @return A plot object representing the gene-concept network.
#' @export
#'
#' @examples
#' \dontrun{
#' # Using previously generated GO enrichment results
#' plot_enrichment_cnetplot(go_results, show_category = 5)
#' }

plot_enrichment_cnetplot <- function(results, show_category = 5) {

  # Validate the input arguments
  show_category <- validate_enrichment_plot(
    results,
    show_category
  )

  plot <- enrichplot::cnetplot(
    results,
    showCategory = show_category
  )

  return(plot)
}

#' Create an enrichment tree plot
#'
#' Groups enriched GO terms or KEGG pathways into a
#' hierarchical tree based on gene-set similarity.
#'
#' @param results An enrichResult object containing enrichment results.
#' @param show_category Number of enriched categories to display.
#'   Defaults to 10. At least two enriched categories are required.
#'
#' @return A plot object representing the hierarchical enrichment tree.
#' @export
#'
#' @examples
#' \dontrun{
#' # Using previously generated GO enrichment results
#' plot_enrichment_treeplot(go_results, show_category = 10)
#' }

plot_enrichment_treeplot <- function(results, show_category = 10) {

  # Validate the input arguments
  show_category <- validate_enrichment_plot(
    results,
    show_category,
    min_categories = 2
  )

  similarity <- enrichplot::pairwise_termsim(
    results,
    showCategory = show_category
  )

  plot <- enrichplot::treeplot(
    similarity,
    showCategory = show_category,
    nCluster = min(5, show_category),
    fontsize_tiplab = 3,
    fontsize_cladelab = 3,
    hexpand = 0.5,
    cladelab_offset = 5
  )

  return(plot)
}
