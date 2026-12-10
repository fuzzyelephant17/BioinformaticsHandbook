# R and Differential Gene Expression Analysis

## Overview

R is commonly used in bioinformatics to analyze gene-expression data. Differential gene expression analysis compares gene-expression levels between groups to identify genes that are significantly upregulated or downregulated.

For Mini Project 2, the comparison was between tumor and control samples:

- Tumor samples: BC-PT1, BC-PT2, and BC-PT3
- Control samples: PN1, PN2, and PN3

## Required R Packages

```r
library(edgeR)
library(limma)
library(tidyverse)
library(ggrepel)
library(pheatmap)

## Install packages only once:
install.packages(c("tidyverse", "ggrepel", "pheatmap"))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c("edgeR", "limma"))

##Load packages each time RStudio is opened:
library(edgeR)
library(limma)
library(tidyverse)
library(ggrepel)
library(pheatmap)

##Checking the Working Directory
##R must be in the folder containing the count file.

getwd()
list.files()
list.files(pattern = "GSE351089")

##If necessary, set the working directory:
setwd("~/Desktop/Bioinformatics/myminiproject2")

## import the Count Matrix; The filename must match exactly.
count_file <- "GSE351089_gene_counts_matrix.txt"

counts_table <- read.delim(
  count_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

head(counts_table)
dim(counts_table)
colnames(counts_table)


##Creating the Sample Information ; The sample information must match the order of the count-matrix columns.
sample_info <- data.frame(
  sample = c("BC-PT1", "BC-PT2", "BC-PT3", "PN1", "PN2", "PN3"),
  condition = factor(
    c("tumor", "tumor", "tumor",
      "control", "control", "control"),
    levels = c("control", "tumor")
  )
)

rownames(sample_info) <- sample_info$sample

sample_info


##Always verify the sample order:
colnames(counts_matrix)
rownames(sample_info)

##Filtering and Normalization
##Filtering removes genes with extremely low counts and reduces noise.
dge <- DGEList(
  counts = counts_matrix,
  samples = sample_info
)

keep <- filterByExpr(
  dge,
  group = sample_info$condition
)

dge_filtered <- dge[keep, , keep.lib.sizes = FALSE]

dge_filtered <- calcNormFactors(dge_filtered)


##Creating the Design Matrix
design <- model.matrix(
  ~ condition,
  data = sample_info
)

print(design)
colnames(design)


## for this example specifically, control is the reference group, the coefficient of interest is:
conditiontumor


##Save the design matrix:
write.csv(
  design,
  "GSE351089_step8_design_matrix.csv",
  row.names = TRUE
)

##Voom Quality Weights
##This produces the voom quality-weight plot.
voom_quality <- voomWithQualityWeights(
  dge_filtered,
  design = design,
  normalize.method = "none",
  plot = TRUE
)

##Fitting the Model
fit <- lmFit(
  voom_quality,
  design
)

fit <- eBayes(
  fit,
  robust = TRUE
)

colnames(fit$coefficients)


##Differential-Expression Summary Table
DE_tests <- decideTests(
  fit,
  coef = "conditiontumor",
  adjust.method = "BH",
  p.value = 0.05
)

DE_summary_table <- data.frame(
  result = c(
    "Downregulated",
    "Not significant",
    "Upregulated"
  ),
  number_of_genes = c(
    sum(DE_tests[, "conditiontumor"] == -1),
    sum(DE_tests[, "conditiontumor"] == 0),
    sum(DE_tests[, "conditiontumor"] == 1)
  )
)

print(DE_summary_table)

write.csv(
  DE_summary_table,
  "GSE351089_step12_DE_summary_table.csv",
  row.names = FALSE
)

##Top 10 Differentially Expressed Genes
top10_genes <- topTable(
  fit,
  adjust.method = "BH",
  coef = "conditiontumor",
  number = 10,
  sort.by = "P"
)

top10_genes$gene_id <- rownames(top10_genes)

write.csv(
  top10_genes,
  "GSE351089_step13_top10_genes.csv",
  row.names = FALSE
)

##Complete Results Table
##Step 14 contains results for all genes, including genes that are not statistically significant.
all_genes <- topTable(
  fit,
  adjust.method = "BH",
  coef = "conditiontumor",
  p.value = 1,
  number = Inf,
  resort.by = "P"
)

all_genes$gene_id <- rownames(all_genes)

all_genes <- all_genes[
  , c("gene_id", setdiff(names(all_genes), "gene_id"))
]

head(all_genes, 10)
dim(all_genes)

write.csv(
  all_genes,
  "GSE351089_step14_all_genes_results.csv",
  row.names = FALSE
)

##Common Errors:

##Count file not found; The filename in the R script must exactly match the filename in the folder.
getwd()
list.files()


##Package not found
install.packages("package_name")
library(package_name)

##Coefficient not found
## Check the coefficient name; Use the exact name shown in the output.
Use the exact name shown in the output.

##Plots do not appear
If a plot is stored as an object, use:
print(plot_object)


