
# Create reproducible example RNA-seq data
set.seed(123)

count_matrix <- matrix(
  rnbinom(600, mu = 100, size = 10),
  nrow = 100,
  ncol = 6
)

rownames(count_matrix) <- paste0("Gene", 1:100)
colnames(count_matrix) <- paste0("Sample", 1:6)

# Create experimental groups
group <- factor(
  rep(c("normal", "carcinoma"), each = 3),
  levels = c("normal", "carcinoma")
)

# Create a DGEList object
example_dge <- edgeR::DGEList(
  counts = count_matrix,
  group = group
)

example_filtered <- list(dge = example_dge)

# Create the experimental design matrix
example_design <- model.matrix(~ group)
rownames(example_design) <- colnames(count_matrix)


# Test 1: Valid differential expression results
test_that("Differential expression returns correct results", {

  result <- differential_expression(
    example_filtered,
    example_design,
    coef = "groupcarcinoma"
  )

  expect_s3_class(result, "data.frame")

  expect_equal(dim(result), c(100, 6))

  expect_named(
    result,
    c("Gene", "logFC", "logCPM", "F", "PValue", "FDR")
  )

  expect_setequal(result$Gene, rownames(count_matrix))

  expect_true(all(result$FDR >= 0 & result$FDR <= 1))
})


# Test 2: Invalid DGEList object
test_that("Invalid DGEList produces an error", {

  expect_error(
    differential_expression(
      list(dge = NULL),
      example_design,
      "groupcarcinoma"
    ),
    "Input must contain a valid DGEList object"
  )
})


# Test 3: Invalid design matrix
test_that("Invalid design matrix produces an error", {

  expect_error(
    differential_expression(
      example_filtered,
      "invalid_design",
      "groupcarcinoma"
    ),
    "Design must be a finite numeric matrix"
  )
})


# Test 4: Incorrect number of samples
test_that("Incorrect sample number produces an error", {

  wrong_design <- example_design[-1, , drop = FALSE]

  expect_error(
    differential_expression(
      example_filtered,
      wrong_design,
      "groupcarcinoma"
    ),
    "different sample numbers"
  )
})


# Test 5: Incorrect sample order
test_that("Incorrect sample order produces an error", {

  wrong_design <- example_design[6:1, , drop = FALSE]

  expect_error(
    differential_expression(
      example_filtered,
      wrong_design,
      "groupcarcinoma"
    ),
    "sample names or order do not match"
  )
})


# Test 6: Rank-deficient design matrix
test_that("Rank-deficient design produces an error", {

  wrong_design <- cbind(
    example_design,
    duplicate = example_design[, 2]
  )

  expect_error(
    differential_expression(
      example_filtered,
      wrong_design,
      "groupcarcinoma"
    ),
    "Design matrix is not full rank"
  )
})


# Test 7: Insufficient residual degrees of freedom
test_that("Insufficient residual degrees of freedom produces an error", {

  wrong_design <- diag(6)
  rownames(wrong_design) <- colnames(count_matrix)

  expect_error(
    differential_expression(
      example_filtered,
      wrong_design,
      "groupcarcinoma"
    ),
    "Insufficient residual degrees of freedom"
  )
})


# Test 8: Invalid coefficient
test_that("Invalid coefficient produces an error", {

  expect_error(
    differential_expression(
      example_filtered,
      example_design,
      "invalid_coefficient"
    ),
    "The selected coefficient is not in the design matrix"
  )
})
