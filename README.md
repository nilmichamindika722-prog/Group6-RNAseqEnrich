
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
remotes::install_github("nilmichamindika722-prog/RNAseqEnrich")
```

Once the installation is complete, load the package using:

```r
library(RNAseqEnrich)
```
