# Create example differential expression results
example_de <- data.frame(
  Gene = c("Gene1", "Gene2", "Gene3"),
  logFC = c(2.5, -2.0, 0.5),
  FDR = c(0.001, 0.01, 0.2)
)

# Test the Excel file is created
test_that("Excel file is created successfully", {

  degs <- filter_degs(example_de)
  output <- tempfile(fileext = ".xlsx")

  export_degs(degs, output)

  expect_true(file.exists(output))

  unlink(output)
})

# Test the worksheet names
test_that("Excel workbook contains the correct worksheets", {

  degs <- filter_degs(example_de)
  output <- tempfile(fileext = ".xlsx")

  export_degs(degs, output)

  expect_equal(
    openxlsx::getSheetNames(output),
    c("Summary", "Significant_DEGs",
      "Upregulated", "Downregulated")
  )

  unlink(output)
})

# Test the exported results are correct
test_that("Exported gene tables contain the correct results", {

  degs <- filter_degs(example_de)
  output <- tempfile(fileext = ".xlsx")

  export_degs(degs, output)

  significant <- openxlsx::read.xlsx(
    output, sheet = "Significant_DEGs"
  )

  upregulated <- openxlsx::read.xlsx(
    output, sheet = "Upregulated"
  )

  downregulated <- openxlsx::read.xlsx(
    output, sheet = "Downregulated"
  )

  expect_equal(significant, degs$significant,
               ignore_attr = TRUE)

  expect_equal(upregulated, degs$upregulated,
               ignore_attr = TRUE)

  expect_equal(downregulated, degs$downregulated,
               ignore_attr = TRUE)

  unlink(output)
})

# Test invalid input
test_that("Invalid result input produces an error", {

  expect_error(
    export_degs(list(), tempfile(fileext = ".xlsx")),
    "Input must contain"
  )
})

# Test incorrect file extension
test_that("Incorrect file extension produces an error", {

  degs <- filter_degs(example_de)

  expect_error(
    export_degs(degs, tempfile(fileext = ".csv")),
    "xlsx extension"
  )
})

# Test a missing output directory
test_that("Missing output directory produces an error", {

  degs <- filter_degs(example_de)
  output <- file.path(tempfile(), "DEGs.xlsx")

  expect_error(
    export_degs(degs, output),
    "directory does not exist"
  )
})

# Test protection against accidental overwriting
test_that("Existing files are protected from overwriting", {

  degs <- filter_degs(example_de)
  output <- tempfile(fileext = ".xlsx")

  export_degs(degs, output)

  expect_error(
    export_degs(degs, output),
    "already exists"
  )

  expect_no_error(
    export_degs(degs, output, overwrite = TRUE)
  )

  unlink(output)
})

# Test invalid overwrite argument
test_that("Invalid overwrite argument produces an error", {

  degs <- filter_degs(example_de)

  expect_error(
    export_degs(
      degs,
      tempfile(fileext = ".xlsx"),
      overwrite = "yes"
    ),
    "Overwrite must be TRUE or FALSE"
  )
})
