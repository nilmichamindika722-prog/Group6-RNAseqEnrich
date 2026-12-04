test_that("Valid RNA-seq data is imported correctly", {

  # Create temporary input files
  counts_file <- tempfile(fileext = ".txt")
  sample_file <- tempfile(fileext = ".txt")

  # Create example count data
  counts <- data.frame(
    Gene = c("Gene1", "Gene2"),
    Sample1 = c(10, 20),
    Sample2 = c(30, 40)
  )

  # Create example sample information
  samples <- data.frame(
    sample = c("Sample1", "Sample2"),
    individual = c("Patient1", "Patient1"),
    sex = c("F", "F"),
    disease = c("Normal", "Carcinoma")
  )

  # Write the temporary files
  write.table(counts, counts_file,
              sep = "\t", row.names = FALSE)

  write.table(samples, sample_file,
              sep = "\t", row.names = FALSE)

  # Run the function
  result <- import_data(counts_file, sample_file)

  # Check the results
  expect_equal(result$counts, counts)
  expect_equal(result$samples, samples)

  expect_identical(
    colnames(result$counts)[-1],
    result$samples$sample
  )

  # Remove temporary files
  unlink(c(counts_file, sample_file))
})


test_that("Missing input files produce an error", {

  expect_error(
    import_data(tempfile(), tempfile()),
    "Count file does not exist"
  )

})
