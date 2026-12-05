#' Perform KEGG pathway enrichment analysis
#'
#' @description
#' Performs KEGG pathway over-representation analysis
#' using the clusterProfiler package to identify
#' enriched biological pathways among selected genes.
#'
#' @param genes A character vector of selected human
#'   Entrez gene IDs.
#' @param background A character vector of background
#'   Entrez gene IDs.
#'
#' @return An enrichResult object containing KEGG
#'   enrichment results, or NULL if enrichment cannot
#'   be performed because no eligible genes are found.
#'
#' @details
#' An internet connection may be required to retrieve
#' KEGG pathway annotations.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' genes <- c("7157", "672", "675")
#' background <- AnnotationDbi::keys(
#'   org.Hs.eg.db::org.Hs.eg.db,
#'   keytype = "ENTREZID"
#' )
#' kegg_enrichment(genes, background)
#' }
kegg_enrichment <- function(genes, background) {

  # Perform KEGG over-representation analysis
  results <- clusterProfiler::enrichKEGG(
    gene = genes,
    universe = background,
    organism = "hsa",
    keyType = "ncbi-geneid",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05
  )

  return(results)
}
