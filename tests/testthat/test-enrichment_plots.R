# Prepare example enrichment results
genes <- c("7157", "672", "675", "472",
           "1111", "11200", "5888", "545")

background <- AnnotationDbi::keys(
  org.Hs.eg.db::org.Hs.eg.db,
  keytype = "ENTREZID"
)

results <- go_enrichment(
  genes = genes,
  background = background,
  ontology = "BP"
)

# Test dot plot
test_that("Enrichment dot plot returns a plot object", {
  plot <- plot_enrichment_dotplot(results)
  expect_s3_class(plot, "ggplot")
})

# Test gene-concept network plot
test_that("Enrichment cnetplot returns a plot object", {
  plot <- plot_enrichment_cnetplot(results)
  expect_s3_class(plot, "ggplot")
})

# Test tree plot
test_that("Enrichment tree plot returns a plot object", {
  plot <- plot_enrichment_treeplot(results)
  expect_s3_class(plot, "ggplot")
})

# Test custom number of categories
test_that("Plotting functions accept custom category numbers", {
  expect_s3_class(
    plot_enrichment_dotplot(results, show_category = 6),
    "ggplot"
  )

  expect_s3_class(
    plot_enrichment_cnetplot(results, show_category = 3),
    "ggplot"
  )

  expect_s3_class(
    plot_enrichment_treeplot(results, show_category = 8),
    "ggplot"
  )
})
# Test invalid category numbers
test_that("Plotting functions reject invalid category numbers", {

  expect_error(
    plot_enrichment_dotplot(results, show_category = 0),
    "show_category must be a positive whole number."
  )

  expect_error(
    plot_enrichment_cnetplot(results, show_category = -2),
    "show_category must be a positive whole number."
  )

  expect_error(
    plot_enrichment_treeplot(results, show_category = 2.5),
    "show_category must be a positive whole number."
  )
})
