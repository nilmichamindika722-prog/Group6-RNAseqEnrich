
# Create a small example dataset for testing
example_results <- data.frame(
  Gene = c("Gene1", "Gene2", "Gene3",
           "Gene4", "Gene5", "Gene6"),
  logFC = c(2.5, -2, 0.5, 3, 1, -1),
  FDR = c(0.001, 0.01, 0.02, 0.05, 0.03, 0.04)
)


# Check the correct genes are selected
test_that("Significant genes are selected correctly", {

  result <- filter_degs(example_results)

  expect_equal(
    result$significant$Gene,
    c("Gene1", "Gene2", "Gene5", "Gene6")
  )

  expect_equal(nrow(result$significant), 4)
})


# Check the upregulated and downregulated groups
test_that("Genes are separated by expression direction", {

  result <- filter_degs(example_results)

  expect_equal(
    result$upregulated$Gene,
    c("Gene1", "Gene5")
  )

  expect_equal(
    result$downregulated$Gene,
    c("Gene2", "Gene6")
  )
})


# Check the summary contains the correct numbers
test_that("DEG summary is correct", {

  result <- filter_degs(example_results)

  expect_equal(result$summary$total_tested, 6)
  expect_equal(result$summary$significant_degs, 4)
  expect_equal(result$summary$upregulated, 2)
  expect_equal(result$summary$downregulated, 2)
  expect_equal(result$summary$non_significant, 2)
})


# Check different thresholds can be used
test_that("Custom thresholds work correctly", {

  result <- filter_degs(
    example_results,
    fdr_cutoff = 0.02,
    logfc_cutoff = 2
  )

  expect_equal(
    result$significant$Gene,
    c("Gene1", "Gene2")
  )
})


# Check genes at the threshold boundaries
test_that("Threshold boundaries are handled correctly", {

  result <- filter_degs(example_results)

  expect_false("Gene4" %in% result$significant$Gene)
  expect_true("Gene5" %in% result$significant$Gene)
  expect_true("Gene6" %in% result$significant$Gene)
})


# Check what happens when no genes meet the thresholds
test_that("No significant genes returns empty results", {

  result <- filter_degs(
    example_results,
    logfc_cutoff = 10
  )

  expect_equal(nrow(result$significant), 0)
  expect_equal(nrow(result$upregulated), 0)
  expect_equal(nrow(result$downregulated), 0)
})


# Check missing columns are detected
test_that("Missing columns produce an error", {

  invalid_data <- example_results
  invalid_data$FDR <- NULL

  expect_error(
    filter_degs(invalid_data),
    "Required differential expression columns are missing"
  )
})


# Check invalid thresholds are rejected
test_that("Invalid thresholds produce an error", {

  expect_error(
    filter_degs(example_results, fdr_cutoff = 1.5),
    "FDR cutoff must be greater than 0 and at most 1"
  )

  expect_error(
    filter_degs(example_results, logfc_cutoff = -1),
    "LogFC cutoff must be a positive number"
  )
})


# Check missing statistical values are detected
test_that("Invalid statistical values produce an error", {

  invalid_data <- example_results
  invalid_data$FDR[1] <- NA

  expect_error(
    filter_degs(invalid_data),
    "Invalid logFC or FDR values detected"
  )
})


# Check an incorrect input type is rejected
test_that("Invalid input type produces an error", {

  expect_error(
    filter_degs("invalid_data"),
    "Differential expression results must be a data frame"
  )
})
