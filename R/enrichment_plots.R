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

plot_enrichment_dotplot <- function(results, show_category = 10) {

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

plot_enrichment_cnetplot <- function(results, show_category = 5) {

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
#'   Defaults to 10.
#'
#' @return A plot object representing the enrichment tree.
#' @export

plot_enrichment_treeplot <- function(results, show_category = 10) {

  similarity <- enrichplot::pairwise_termsim(
    results,
    showCategory = show_category
  )

  plot <- enrichplot::treeplot(
    similarity,
    showCategory = show_category,
    fontsize_tiplab = 3,
    fontsize_cladelab = 3,
    hexpand = 0.5,
    cladelab_offset = 5
  )

  return(plot)
}
