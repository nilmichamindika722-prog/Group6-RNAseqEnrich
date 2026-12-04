convert_gene_ids <- function(genes) {

  converted_genes <- clusterProfiler::bitr(
    genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db::org.Hs.eg.db
  )

  return(converted_genes)
}
