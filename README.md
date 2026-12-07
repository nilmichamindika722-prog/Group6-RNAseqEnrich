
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
