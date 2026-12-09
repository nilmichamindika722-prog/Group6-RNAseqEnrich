#' Perform Gene Ontology enrichment analysis
#'
#' @description
#' Performs Gene Ontology over-representation analysis
#' using the clusterProfiler package to identify
#' enriched biological functions among selected genes.
#'
#' @param genes A character vector of selected human
#'   Entrez gene IDs.
#' @param background A character vector of background
#'   Entrez gene IDs.
#' @param ontology The GO ontology to analyse:
#'   "BP" for Biological Process,
#'   "MF" for Molecular Function, or
#'   "CC" for Cellular Component.
#'   The default is "BP".
#'
#' @return An enrichResult object containing GO
#'   enrichment results, or NULL if enrichment cannot
#'   be performed because no eligible terms are found.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' go_results <- go_enrichment(
#'   genes = gene_ids,
#'   background = background_ids,
#'   ontology = "BP"
#' )
#' }

go_enrichment <- function(genes, background, ontology = "BP") {

  # Perform GO over-representation analysis
  results <- clusterProfiler::enrichGO(
    gene = genes,
    universe = background,
    OrgDb = org.Hs.eg.db::org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = ontology,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05,
    readable = TRUE
  )

  return(results)
}
