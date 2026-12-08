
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


### Convert gene identifiers

Gene symbols are converted to Entrez gene identifiers using the `convert_gene_ids()` function.

The upregulated and downregulated genes are analyzed separately, while all genes tested during differential expression analysis are used as the background.

```r
upregulated_genes <- deg_results$upregulated$Gene
downregulated_genes <- deg_results$downregulated$Gene
background_genes <- de_results$Gene

upregulated_converted <- convert_gene_ids(upregulated_genes)
downregulated_converted <- convert_gene_ids(downregulated_genes)
background_converted <- convert_gene_ids(background_genes)

upregulated_ids <- unique(upregulated_converted$ENTREZID)
downregulated_ids <- unique(downregulated_converted$ENTREZID)
background_ids <- unique(background_converted$ENTREZID)
```

Gene symbols that cannot be mapped are excluded from the converted gene lists, and duplicate Entrez identifiers are removed.

### Perform GO enrichment analysis

Gene Ontology (GO) enrichment analysis identifies biological processes, molecular functions or cellular components that are over-represented in a selected gene list.

The following example performs Biological Process (BP) enrichment analysis separately for upregulated and downregulated genes.

```r
go_upregulated <- go_enrichment(
  genes = upregulated_ids,
  background = background_ids,
  ontology = "BP"
)

go_downregulated <- go_enrichment(
  genes = downregulated_ids,
  background = background_ids,
  ontology = "BP"
)

head(as.data.frame(go_upregulated))
head(as.data.frame(go_downregulated))
```

The results include enriched GO terms, gene ratios, adjusted p-values and the number of associated genes.

### Perform KEGG pathway enrichment analysis

KEGG enrichment analysis identifies biological pathways that are over-represented among the selected genes.

```r
kegg_upregulated <- kegg_enrichment(
  genes = upregulated_ids,
  background = background_ids
)

kegg_downregulated <- kegg_enrichment(
  genes = downregulated_ids,
  background = background_ids
)

head(as.data.frame(kegg_upregulated))
head(as.data.frame(kegg_downregulated))
```

An internet connection is required to retrieve KEGG pathway annotations.

### Visualize enrichment results

RNAseqEnrich provides three visualization functions to help users explore and interpret functional enrichment results.

#### Dot plot

Dot plots display enriched categories, gene ratios, gene counts and adjusted p-values.

```r
plot_enrichment_dotplot(
  results = go_upregulated,
  show_category = 10
)

plot_enrichment_dotplot(
  results = kegg_downregulated,
  show_category = 10
)
```

#### Gene-concept network plot

Gene-concept network plots display relationships between enriched categories and their associated genes.

```r
plot_enrichment_cnetplot(
  results = go_upregulated,
  show_category = 5
)

plot_enrichment_cnetplot(
  results = kegg_downregulated,
  show_category = 5
)
```

#### Tree plot

Tree plots group enriched categories according to their similarity. The term similarity matrix is calculated internally by the function.

```r
plot_enrichment_treeplot(
  results = go_upregulated,
  show_category = 10
)

plot_enrichment_treeplot(
  results = kegg_downregulated,
  show_category = 10
)
```

The `show_category` argument controls the number of enriched categories displayed. Dot plots and gene-concept network plots require at least one enriched category, while tree plots require at least two enriched categories.

The plotting functions can be applied to both GO and KEGG enrichment results when sufficient enriched categories are available.

## Package Functions

### Differential Expression Analysis

 Functions 
 `import_data()` - Imports RNA-seq count data and sample information and validates the input data. 
 `filter_genes()` - Removes low-expression genes using the edgeR package. 
 `differential_expression()` - Performs differential expression analysis using a specified design matrix and coefficient. 
 `filter_degs()`  Identifies significant, upregulated and downregulated genes using FDR and log2 fold-change thresholds. 
 `export_degs()`  Exports differentially expressed genes and summary statistics to an Excel workbook. 


### Functional Enrichment Analysis

 Functions

 `convert_gene_ids()` - Converts gene symbols to Entrez gene identifiers using the human gene annotation database. |
 `go_enrichment()` - Performs Gene Ontology over-representation analysis using a specified gene list, background and ontology. |
 `kegg_enrichment()` - Performs KEGG pathway over-representation analysis using a specified gene list and background. |

### Enrichment Visualization

 Functions 

| `plot_enrichment_dotplot()` | Creates a dot plot displaying enriched categories, gene ratios, gene counts and adjusted p-values. |
| `plot_enrichment_cnetplot()` | Creates a gene-concept network plot showing relationships between enriched categories and associated genes. |
| `plot_enrichment_treeplot()` | Creates a tree plot grouping enriched categories according to term similarity. |

## Case Study: E-MTAB-2523

The RNAseqEnrich package was evaluated using the E-MTAB-2523 RNA-seq dataset to investigate differences in gene expression between colorectal carcinoma and normal tissue.

The original dataset contained 18 samples. Six patients with matched carcinoma and normal tissue samples were selected for paired differential expression analysis.

Differentially expressed genes were identified using an FDR threshold of 0.05 and an absolute log2 fold-change threshold of 1.

### Differential Expression Results

| Description and Number |

| Original samples | 18 |
| Selected paired samples | 12 |
| Original genes | 19,351 |
| Genes removed by filtering | 5,960 |
| Genes retained for analysis | 13,391 |
| Significant differentially expressed genes | 1,751 |
| Upregulated genes | 631 |
| Downregulated genes | 1,120 |


### Functional Enrichment Results

Functional enrichment analysis was performed separately for upregulated and downregulated genes using all tested genes, after gene ID conversion, as the background.

| Enrichment analysis | Upregulated | Downregulated |

| GO Biological Process | 61 | 265 |
| KEGG pathways | 1 | 35 |

Following gene ID conversion, 573 unique Entrez identifiers were obtained for the upregulated genes, 1,050 for the downregulated genes and 12,184 for the background gene list.

Gene symbols that could not be mapped accounted for 9.19% of the upregulated genes, 6.25% of the downregulated genes and 9.02% of the background genes.

GO enrichment analysis of the upregulated genes identified biological processes associated with development, nuclear division and tissue morphogenesis. The downregulated genes showed enrichment in circulatory system processes, receptor signaling, muscle-related processes and ion homeostasis.

KEGG enrichment analysis identified the Wnt signaling pathway among the upregulated genes. This pathway is relevant to colorectal carcinoma development. The downregulated genes showed enrichment in pathways associated with neuroactive ligand-receptor interactions, calcium signaling, metabolism and secretion.

These findings demonstrate the over-representation of biological processes and pathways among differentially expressed genes. However, enrichment results alone do not establish whether a pathway is activated or inhibited.

As only one significant KEGG pathway was identified for the upregulated genes, a tree plot is not applicable to this result. Dot plots and gene-concept network plots can still be generated.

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
- Initial GitHub repository setup, cloning and R package structure configuration.
- RNA-seq data import and input validation.
- Low-expression gene filtering.
- Differential expression analysis.
- Identification of significant differentially expressed genes.
- Excel file export.
- Unit testing and function reference documentation for the implemented functions.
- E-MTAB-2523 case study analysis.
- Final package testing, debugging and documentation corrections
- User manual and README development.
- Final package validation using devtools::check(), GitHub installation testing and compilation of the HTML user manual.

### Sandani Jayasinghe
- Gene symbol to Entrez gene ID conversion.
- Gene Ontology (GO) enrichment analysis.
- KEGG pathway enrichment analysis.
- Functional enrichment visualization using dotplot, cnetplot and treeplot.
- Input validation, error handling and debugging of visualization functions.
- Unit testing and function reference documentation for the implemented functions.
- Independent E-MTAB-2523 case study analysis and biological interpretation of enrichment results.
- Functional enrichment sections of the user manual and README.
- Package integration, Git merge conflict resolution and branch integration.
- Final package testing and validation using `devtools::check()`.
- Compilation of the HTML user manual.

### Collaborative Development
Both contributors used GitHub for version control, feature branch development, commits, pull requests and code reviews. The development process was organized to support modularity, maintainability and collaboration.

## License
RNAseqEnrich is released under the MIT License. See the [LICENSE.md](LICENSE.md) file for further details.


