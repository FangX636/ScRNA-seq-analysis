rm(list = ls())
library(Seurat)
setwd("/Users/fangxiang/Desktop/recently_undone/20240826/")
scobj <- readRDS(file = "hamony_seurat_unannotaion.rds")

CellDimPlot(scobj, group.by = "SCT_snn_res.0.7", reduction = "umap", label = T,  
            label.fg = "white", # color of numbers
            label.bg = "black", # color of background lines around cluster labels
            label.bg.r = 0.1) # size of background lines around cluster labels


# install.packages('devtools')
# devtools::install_github('immunogenomics/presto') # install presto package to accelerate marker identification


########################### 1. Clustering annotation

### (1) Identify cluster markers using FindAllMarkers
scobj <- PrepSCTFindMarkers(scobj, assay = "SCT", verbose = TRUE)

Idents(scobj) <- "SCT_snn_res.0.7"

all_markers <- FindAllMarkers(object = scobj)

write.csv(all_markers, "./Seurat_find_all_markers.csv")

saveRDS(scobj, file = "Seurat_find_all_markers.rds")

library(dplyr)

top_markers_p_0.05_pct.1_0.5_pct.2_0.5 <- all_markers[
  all_markers[,1] < 0.5 & 
  all_markers[,3] > 0.5 & 
  all_markers[,4] < 0.5,]

top_markers_p_0.05_pct.1_0.5_pct.2_0.5 <- top_markers_p_0.05_pct.1_0.5_pct.2_0.5 %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC)) %>%
  slice(1:5) %>%
  ungroup()


DoHeatmap(scobj, 
          features = top_markers_p_0.05_pct.1_0.5_pct.2_0.5$gene, 
          group.by = "SCT_snn_res.0.7", 
          slot = "count")


marker_heatmap <-
  GroupHeatmap(
    srt = scobj, 
    features = top5_markers$gene,
    group.by = "SCT_snn_res.0.7"
    # split.by = "Phase", cell_split_palette = "Dark2",
    # cluster_rows = TRUE, cluster_columns = TRUE
  )

marker_heatmap

openxlsx::write.xlsx(
  top_markers_p_0.05_pct.1_0.5_pct.2_0.5,
  "top_markers_p_0.05_pct.1_0.5_pct.2_0.5.xlsx"
)

# ggsave(marker_heatmap,"output/marker_heatmap.pdf",height = ,width = ,units = )


### (2) Identify cell types using CellMarker 2.0 database and reported marker genes

marker_genes <- c("Adgre1","Cd68","CD11c","CD11b","CD64","MerTK","CD64") # Alveolar macrophage markers

marker_genes <- c("Ly6g","CD11b","CD45","S100a8") # Neutrophil markers

marker_genes <- c("Cd19","B220","CD24","Cd24","CD45","Cd79a","Cd45") # B cell markers

marker_genes <- c("CD11b","Cd11b","Cd14","CD14","Ly6C","CD45",
                  "Cd45","CCR2","Ccr2","CD300E","CD68",
                  "Clec4a3","Csfr1","Emr1") # Monocyte markers

marker_genes <- c("Ly6g","Cd11b","Ifn-gamma","Il-6")


FeatureDimPlot(
  scobj,
  features = marker_genes,
  theme_use = "theme_blank",
  # legend.position = "none",
  reduction = "umap"
)


FeatureStatPlot(
  scobj,
  stat.by = marker_genes,
  group.by = "SCT_snn_res.0.7",
  add_box = TRUE,
  # add_point = TRUE,
  legend.position = "none",
  bg.by = "SCT_snn_res.0.7", 
  stack = TRUE # stack plots vertically with clusters displayed along the x-axis
)


### 2. Three-step cell annotation workflow

### (1) Confirm the number of clusters

head(Idents(scobj))

Idents(scobj) <- "SCT_snn_res.0.7"


### (2) Assign cell type annotations to each cluster

scobj <- RenameIdents(
  scobj,
  "5" = "B cell",
  "27" = "B cell",
  "3" = "Neutrophil",
  "6" = "Neutrophil",
  "8" = "Neutrophil",
  "23" = "Neutrophil",
  "13" = "Neutrophil",
  "0" = "NK cell",
  "2" = "T cell",
  "7" = "T cell",
  "9" = "T cell",
  "16" = "T cell",
  "22" = "T cell",
  "14" = "Fibroblast",
  "15" = "Fibroblast",
  "19" = "Fibroblast",
  "18" = "Epithelial cell",
  "21" = "Epithelial cell",
  "10" = "Interstitial macrophage",
  "4" = "Monocyte",
  "12" = "Dendritic cell",
  "26" = "Fibroblast",
  "1" = "Alveolar macrophage",
  "17" = "Alveolar macrophage",
  "20" = "NKT cell",
  "25" = "pDC",
  "24" = "Neutrophil",
  "11" = "Alveolar macrophage"
)


head(Idents(scobj))

cluster_letters <- Idents(scobj) # extract cluster IDs and labels

names(cluster_letters) <- colnames(scobj)

scobj <- AddMetaData(
  object = scobj,
  metadata = cluster_letters,
  col.name = "Celltype"
) # add cell type annotation to metadata


table(scobj$Celltype)


### C. Visualization and saving of annotation results

DimPlot(scobj, reduction = "umap", label = T)


CellDimPlot(
  scobj, 
  group.by = "Celltype",
  reduction = "umap",
  label = F,
  label.fg = "white", # color of numbers
  label.bg = "black", # color of background lines around labels
  label.bg.r = 0.05, # size of background lines around labels
  label.size = 4,
  stat_type = "percent"
  # label_insitu = T # display cell type names on corresponding clusters
)


ggsave(
  "output/cell_annotation_fig_non-label.pdf",
  width = 7,
  height = 5
)


metadata <- scobj@meta.data

scobj@meta.data$celltype = Idents(scobj)


saveRDS(
  scobj,
  file = "hamony_seurat_annotated.rds"
)