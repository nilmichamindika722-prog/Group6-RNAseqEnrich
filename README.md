
# RNAseqEnrich

## Overview

RNAseqEnrich is an R package developed to simplify differential gene expression and functional enrichment analysis of RNA-seq data.

The package combines several steps of RNA-seq analysis into a single workflow, starting from gene count data and sample information and continuing through gene filtering, differential expression analysis, functional enrichment and visualization.

It also allows users to export differentially expressed genes to an Excel workbook for further investigation.

This package was developed as part of the collaborative software development assignment at the University of Skövde.

## Main Features

- Import and validate RNA-seq count data and sample information.
- Remove genes with low expression.
- Perform differential expression analysis using edgeR.
- Identify significantly upregulated and downregulated genes.
- Export differential expression results to Excel.
- Convert gene symbols to Entrez gene identifiers.
- Perform GO and KEGG enrichment analysis.
- Visualize functional enrichment results.




## Installation

RNAseqEnrich can be installed directly from GitHub.

First, install the required packages if they are not already available in your R environment.

```r
install.packages(c("remotes", "BiocManager", "openxlsx"))

BiocManager::install(c("edgeR", "clusterProfiler",
                       "org.Hs.eg.db", "enrichplot"))
```

Install RNAseqEnrich from the GitHub repository.

```r
remotes::install_github("nilmichamindika722-prog/Group6-RNAseqEnrich")
```

Once the installation is complete, load the package using:

```r
library(RNAseqEnrich)
```



## Basic Usage

The following example demonstrates how to identify differentially expressed genes between carcinoma and normal tissue using paired RNA-seq samples.

### Import data

```r
library(RNAseqEnrich)

rna_data <- import_data(
  counts_file = "E-MTAB-2523.counts.txt",
  sample_file = "E-MTAB-2523_sample table.txt"
)
```

### Select paired samples

```r
patient_table <- table(
  rna_data$samples$individual,
  rna_data$samples$disease
)

paired_patients <- rownames(patient_table)[
  patient_table[, "normal"] > 0 &
  patient_table[, "carcinoma"] > 0
]

keep_samples <- rna_data$samples$individual %in% paired_patients

paired_data <- list(
  counts = rna_data$counts[, c(TRUE, keep_samples), drop = FALSE],
  samples = rna_data$samples[keep_samples, , drop = FALSE]
)
```

### Filter low-expression genes

```r
filtered_data <- filter_genes(paired_data)
```

### Perform differential expression analysis

```r
sample_info <- filtered_data$samples

sample_info$individual <- factor(sample_info$individual)

sample_info$disease <- factor(
  sample_info$disease,
  levels = c("normal", "carcinoma")
)

design <- model.matrix(~ individual + disease, data = sample_info)

rownames(design) <- sample_info$sample

de_results <- differential_expression(
  filtered_data,
  design,
  coef = "diseasecarcinoma"
)
```

### Identify significant genes

```r
deg_results <- filter_degs(
  de_results,
  fdr_cutoff = 0.05,
  logfc_cutoff = 1
)

deg_results$summary
```

### Export results

```r
export_degs(deg_results, file = "DEGs.xlsx")
```

The results are saved in an Excel workbook containing a summary and separate worksheets for significant, upregulated and downregulated genes.


## Package Functions

### Differential Expression Analysis

 Function and Description 

 `import_data()` - Imports RNA-seq count data and sample information and validates the input data. |
 `filter_genes()` - Removes low-expression genes using the edgeR package. |
 `differential_expression()` - Performs differential expression analysis using a specified design matrix and coefficient. |
 `filter_degs()` - Identifies significant, upregulated and downregulated genes using FDR and log2 fold-change thresholds. |
 `export_degs()` - Exports differentially expressed genes and summary statistics to an Excel workbook. |

## Case Study: E-MTAB-2523

The RNAseqEnrich package was evaluated using the E-MTAB-2523 RNA-seq dataset to investigate differences in gene expression between colorectal carcinoma and normal tissue.

The original dataset contained 18 samples. Six patients with matched carcinoma and normal tissue samples were selected for paired differential expression analysis.

Differentially expressed genes were identified using an FDR threshold of 0.05 and an absolute log2 fold-change threshold of 1.

### Differential Expression Results

Description and Number 

Original samples - 18 
Selected paired samples - 12 
Original genes - 19,351 
Genes removed by filtering - 5,960 
Genes retained for analysis - 13,391 
Significant differentially expressed genes - 1,751 
Upregulated genes - 631 
Downregulated genes - 1,120 

### Functional Enrichment Results

Functional enrichment analysis was performed separately for upregulated and downregulated genes using all tested genes, after gene ID conversion, as the background.

Enrichment analysis      Upregulated      Downregulated 

 GO Biological Process        61            265 
 KEGG pathways                 1             35 

The results demonstrate how RNAseqEnrich can be used to perform a complete differential expression and functional enrichment workflow, from raw gene count data to biological interpretation and visualization.

## Documentation

RNAseqEnrich provides function reference documentation and a detailed user manual to help users understand and apply the package.

### Function Reference

Each exported function includes documentation describing its purpose, input arguments, return values and usage examples.

The documentation can be accessed directly in R using:

```r
help(package = "RNAseqEnrich")

?import_data
?filter_genes
?differential_expression
?go_enrichment
```

### User Manual

A detailed [user manual](vignettes/RNAseqEnrich.Rmd) is available in the `vignettes` directory of the GitHub repository.

The manual provides a step-by-step explanation of the complete RNA-seq analysis workflow, including:

- Data preparation and input validation.
- Gene filtering and differential expression analysis.
- Identification and export of differentially expressed genes.
- Gene ID conversion.
- GO and KEGG enrichment analysis.
- Visualization and interpretation of enrichment results.
- A practical case study using the E-MTAB-2523 dataset.

## Package Testing

RNAseqEnrich uses the `testthat` package to implement automated unit tests and verify the functionality of its analysis functions.

The tests cover:

- Data import and input validation.
- Low-expression gene filtering.
- Differential expression analysis.
- Selection of significant differentially expressed genes.
- Excel file export.
- Gene ID conversion.
- GO and KEGG enrichment analysis.
- Enrichment visualization.
- Error handling for invalid inputs.

To run the unit tests, open the package project in RStudio and execute:

```r
devtools::test()
```

To perform a comprehensive package check, run:

```r
devtools::check()
```

These tests and checks help improve the reliability, maintainability and reproducibility of the package.

## Authors and Contributions

RNAseqEnrich was developed collaboratively by Group 6 as part of the software development assignment at the University of Skövde.

### Nilmi Chamindika

- RNA-seq data import and input validation.
- Low-expression gene filtering.
- Differential expression analysis.
- Identification of significant differentially expressed genes.
- Excel file export.
- Unit testing and function reference documentation for the implemented functions.
- E-MTAB-2523 case study analysis.
- User manual and README development.

### Sandani Jayasinghe

- Gene symbol to Entrez gene ID conversion.
- Gene Ontology enrichment analysis.
- KEGG pathway enrichment analysis.
- Functional enrichment visualization.
- Unit testing and function reference documentation for the implemented functions.
- Functional enrichment sections of the user manual and README.

### Collaborative Development
Both contributors used GitHub for version control, feature branch development, commits, pull requests and code reviews. The development process was organized to support modularity, maintainability and collaboration.

## License
RNAseqEnrich is released under the MIT License. See the [LICENSE.md](LICENSE.md) file for further details.


