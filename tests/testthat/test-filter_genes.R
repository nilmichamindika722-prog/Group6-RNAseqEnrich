
# Create example RNA-seq data for testing
example_data <- list(
  counts = data.frame(
    Gene = c("Gene1", "Gene2", "Gene3"),
    Sample1 = c(100, 0, 200),
    Sample2 = c(120, 1, 180),
    Sample3 = c(150, 0, 250),
    Sample4 = c(130, 1, 220)
  ),
  samples = data.frame(
    sample = c("Sample1", "Sample2",
               "Sample3", "Sample4"),
    individual = c("Patient1", "Patient2",
                   "Patient1", "Patient2"),
    sex = c("F", "M", "F", "M"),
    disease = c("normal", "normal",
                "carcinoma", "carcinoma")
  )
)

test_that("Lowly expressed genes are removed", {

  result <- filter_genes(example_data)

  expect_equal(
    rownames(result$dge$counts),
    c("Gene1", "Gene3")
  )

  expect_equal(nrow(result$dge), 2)
})

test_that("Sample information is preserved", {

  result <- filter_genes(example_data)

  expect_equal(ncol(result$dge), 4)

  expect_equal(result$samples, example_data$samples)

  expect_identical(
    colnames(result$dge$counts),
    result$samples$sample
  )
})

test_that("Filtering summary is correct", {

  result <- filter_genes(example_data)

  expect_equal(result$summary$original_genes, 3)

  expect_equal(result$summary$retained_genes, 2)

  expect_equal(result$summary$removed_genes, 1)

  expect_equal(result$summary$retained_percentage, 66.67)
})

test_that("Mismatched sample names produce an error", {

  invalid_data <- example_data
  invalid_data$samples$sample[1] <- "WrongSample"

  expect_error(
    filter_genes(invalid_data),
    "Count data and sample information are not aligned"
  )
})

test_that("Filtering supports an experimental design", {

  design <- model.matrix(
    ~ disease,
    data = example_data$samples
  )

  result <- filter_genes(example_data, design = design)

  expect_equal(nrow(result$dge), 2)
})

test_that("Removing all genes produces an error", {

  low_data <- example_data
  low_data$counts[, -1] <- 1

  expect_error(
    filter_genes(low_data),
    "No genes remain after filtering"
  )
})
