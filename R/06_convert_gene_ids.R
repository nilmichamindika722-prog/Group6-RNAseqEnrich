#' Convert human gene symbols to Entrez gene IDs
#'
#' Converts human gene symbols to Entrez gene identifiers
#' for functional enrichment analysis.
#'
#' @param genes A character vector of human gene symbols.
#'
#' @return A data frame containing SYMBOL and ENTREZID columns.
#'   Unmapped gene symbols are omitted.
#'
#' @export
#'
#' @examples
#' convert_gene_ids(c("TP53", "BRCA1"))
 convert_gene_ids <- function(genes) {

  converted_genes <- clusterProfiler::bitr(
    genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db::org.Hs.eg.db
  )

  return(converted_genes)
}
