######################## trajectory analysis ########################
library(Seurat)
library(SCP)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(BiocParallel)
register(MulticoreParam(workers = 12, progressbar = TRUE))

# need igraph version lower than 2.1.1
remove.packages("igraph")
remotes::install_version("igraph", version = "1.2.6")
library("igraph")

neu.hvkp <- neu[,neu$group %in% "17ZR101"]

##################
# Extract expression matrix, phenotype information, and gene information from Seurat

expr_matrix <- GetAssayData(neu.hvkp, assay = "RNA", slot = "counts")
expr_matrix <- as(expr_matrix, "sparseMatrix")

gene <- data.frame(gene_short_name = row.names(neu.hvkp),
                   row.names = row.names(neu.hvkp))
pd <- new('AnnotatedDataFrame', data = neu.hvkp@meta.data)
fd <- new('AnnotatedDataFrame', data = gene)

cds <- newCellDataSet(expr_matrix,
                      phenoData = pd,
                      featureData = fd,
                      lowerDetectionLimit = 0.1,
                      expressionFamily = negbinomial.size())

cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)

## Use highly variable genes identified by Seurat
express_genes <- VariableFeatures(neu.hvkp)
cds <- setOrderingFilter(cds, express_genes)

plot_ordering_genes(cds)

## Dimensionality reduction
cds <- reduceDimension(cds, max_components = 2, method = 'DDRTree')

############# CytoTRACE2 analysis
library(CytoTRACE2)

expression_data <- GetAssayData(neu.hvkp, assay = "SCT", slot = "data")
annotation <- neu.hvkp$neutrophil_subset_morphology_2

cytotrace2_result <- cytotrace2(expression_data, ncores = 30)

annotation_df <- data.frame(
  Phenotype_CT2 = as.character(annotation),
  row.names = colnames(expression_data)
)

plots <- plotData(cytotrace2_result = cytotrace2_result,
                  annotation = annotation_df,
                  expression_data = expression_data)

new_colors <- c(
  "N1" = paired_colors[9],
  "N2" = paired_colors[10],
  "N3a" = "#b5a4b4",
  "N3b" = "#a8868c"
)

plots$Phenotype_UMAP <- plots$Phenotype_UMAP +
  scale_color_manual(values = new_colors)

plots$CytoTRACE2_Relative_UMAP +
  plots$Phenotype_UMAP

ggsave("./Cytotrace.pdf", width = 3.75, height = 4.47)

plots$CytoTRACE2_Boxplot_byPheno
ggsave("./Cytotrace_boxplot.pdf", width = 3.35, height = 2.64)

## Root state was selected based on maturation score and CytoTRACE2 analysis
cds <- orderCells(cds, root_state = root_state)

## Visualization
plot_cell_trajectory(cds, color_by = "State", cell_size = 0.4)