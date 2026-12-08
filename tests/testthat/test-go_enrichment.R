# Test GO enrichment using example human genes
test_that("GO enrichment returns valid results", {

  genes <- c(
    "7157", "672", "675", "472",
    "1111", "11200", "5888", "545"
  )

  background <- AnnotationDbi::keys(
    org.Hs.eg.db::org.Hs.eg.db,
    keytype = "ENTREZID"
  )

  result <- go_enrichment(
    genes = genes,
    background = background,
    ontology = "BP"
  )

  expect_s4_class(result, "enrichResult")

  result_table <- as.data.frame(result)

  expect_true(nrow(result_table) > 0)

  expect_true(all(
    c("ID", "Description", "p.adjust", "geneID", "Count") %in%
      colnames(result_table)
  ))

  expect_true(all(result_table$p.adjust <= 0.05))

  expect_true(all(result_table$Count <= length(genes)))
})
