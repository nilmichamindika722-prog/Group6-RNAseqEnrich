test_that("Gene symbols are correctly converted to Entrez IDs", {

  genes <- c("TP53", "BRCA1")

  result <- convert_gene_ids(genes)

  expect_s3_class(result, "data.frame")

  expect_named(result, c("SYMBOL", "ENTREZID"))

  expect_equal(result$ENTREZID[match(genes, result$SYMBOL)],
               c("7157", "672"))
})
