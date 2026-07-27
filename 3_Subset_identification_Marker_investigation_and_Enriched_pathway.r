library(Seurat)
library(SCP)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(BiocParallel)
register(MulticoreParam(workers = 12, progressbar = TRUE))


setwd("~/data/FANG/")
#### compare percentage changes of each type of cells
scobj <- readRDS("./hamony_seurat_annotated-revised.rds")

# summarize percentage
CellStatPlot(scobj, stat.by = "Celltype", group.by = "group", plot_type = "bar")
ggsave("./lymphopenia/all_cell_percentage.pdf", width = 5, height = 4.7)
# saveRDS(scobj, file="./lymphopenia/harmony_cell_annotation-4.rds")

#### immu ####           
immune_types <- c(
  "B cell",
  "Neutrophil",
  "NK cell",
  "T cell",
  "NKT cell",
  "Interstitial macrophage",
  "Alveolar macrophage",
  "Monocyte",
  "Dendritic cell",
  "pDC"
)

immu <- subset(scobj, idents = immune_types)

# revise immune cell type
Idents(immu) <- "celltype"
head(Idents(immu))
cluster_letters <- Idents(immu)#extract cell type annotation
names(cluster_letters) <- colnames(immu)
immu <- AddMetaData(object = immu,
                     metadata = cluster_letters,
                     col.name = "immune_cell")#add annotation to metadata
# statistical plot
CellStatPlot(immu, stat.by = "immune_cell", group.by = "group", plot_type = "bar")
ggsave("./lymphopenia/immune_cell_percentage.pdf", width = 5, height = 4.7)

#### neutrophil ####
neu <- immu[,immu$celltype %in% "Neutrophil"]

neu <- JoinLayers(neu, assay = "RNA")
neu[["RNA"]] <- split(neu[["RNA"]], f = neu$group)

neu <- SCTransform(neu)
neu <- RunPCA(neu)

neu <- IntegrateLayers(neu, method = HarmonyIntegration,
                        orig.reduction = "pca", new.reduction = 'harmony',
                        assay = "SCT")

neu <- RunUMAP(neu, dims = 1:30, reduction = "harmony") %>% 
  FindNeighbors(dims = 1:30, reduction = "harmony") %>% 
  FindClusters(resolution = seq(0.2,1.4,0.1))

Idents(neu) <- "SCT_snn_res.0.5"
neu <- PrepSCTFindMarkers(neu, assay = "SCT")
markers_7_subset <- FindAllMarkers(neu, assay = "SCT")

# heatmap1
marker.top_7_subset <- dplyr::filter(markers_7_subset
                                     , avg_log2FC > log2(1) & p_val_adj < 0.05
                                     )
marker.top_7_subset <- slice_max(marker.top_7_subset, by = cluster, order_by = avg_log2FC, n = 20)
paired_colors <- brewer.pal(12, "Paired")
DoHeatmap(neu, label = F , # without labels
          features = as.character(marker.top_7_subset$gene),   
          group.by = "SCT_snn_res.0.5",  
          assay = "SCT",  
          group.colors = paired_colors[1:9],
)+ #set group colors
  scale_fill_gradientn(colors = c("navy","white","firebrick3"))#set heatmap colors
neu$SCT_snn_res.0.5 <- factor(neu$SCT_snn_res.0.5, levels = c("3","5","6","7","0","4","1","2"))
DoHeatmap(neu, label = F , # without labels
          features = as.character(marker.top_7_subset$gene),   
          group.by = "SCT_snn_res.0.5",  
          assay = "SCT",  
          group.colors = paired_colors[1:9]
        
)+ #set group colors
  scale_fill_gradientn(colors = c("navy","white","firebrick3"))#set heatmap colors
ggsave("./mophology/neu_mor_doheatmap_res0.5.pdf", width=7.3, height= 4.8)
# heatmap2
neu$SCT_snn_res.0.5 <- factor(neu$SCT_snn_res.0.5, levels = c("3","6","5","0","7","4","1","2"))
GroupHeatmap(neu, features =marker.top_7_subset$gene, group.by = "SCT_snn_res.0.5", heatmap_palette = "RdBu",
             #add_dot = TRUE,
             decreasing=TRUE,
             assay="SCT",
)
ggsave("./mophology/neu_mor_groupheatmap_res0.5.pdf", width=6.6, height= 3.1)



############## recluster based on this literature (N1-N3a/N3b) ################
Idents(neu) <- 'SCT_snn_res.0.5'

neu <- RenameIdents(neu, "1" = "N3a", "2" = "N3b", "0" = "N2",
                    "4" = "N2", "3" = "N1", "5" = "N1", "6" = "N1", "7" = "N2")

cluster_letters <- Idents(neu)#extract cluster annotation
names(cluster_letters) <- colnames(neu)
neu <- AddMetaData(object = neu,
                   metadata = cluster_letters,
                   col.name = "neutrophil_subset_morphology_2")#add annotation to metadata
table(neu$neutrophil_subset_morphology_2)
neu$neutrophil_subset_morphology_2 <- factor(neu$neutrophil_subset_morphology_2, levels = c("N1","N2","N3a","N3b"))
levels(neu$neutrophil_subset_morphology_2)
# statistical analysis
display.brewer.all()
paired_colors <- brewer.pal(12, "Paired")
pastel_colors <- brewer.pal(9, "Pastel1")
prgn_colors <- brewer.pal(11, "PRGn")
CellDimPlot(neu,group.by="neutrophil_subset_morphology_2",palcolor = c(paired_colors[9:10],"#b5a4b4", "#a8868c"),
            label = T, label_repel = TRUE, label_insitu = TRUE,label_point_size= 0,
            legend.position = "none", xlab=" ",ylab=" ")




################# marker search ###################
Idents(neu) <- "neutrophil_subset_morphology_2"
neu <- PrepSCTFindMarkers(neu, assay = "SCT")
markers_mor_subset <- FindAllMarkers(neu, assay = "SCT")
markers_subset <- dplyr::filter(marker_mor_subset, pct.1 > 0.5 & p_val < 0.05)
markers_subset <- slice_max(markers_subset, by = cluster, order_by = avg_log2FC, n = 4)
Idents(neu) <- "neutrophil_subset_morphology_2"
DotPlot(neu, features=markers_subset$gene,assay="SCT",cols = c("#6090c1","#ab2428")) + RotatedAxis()+
  theme(panel.border = element_rect(color="black",size=1))





################ enrichment pathway ##################
library(clusterProfiler)
library(org.Mm.eg.db)
marker_GO_8_subset <- dplyr::filter(markers_8_subset,avg_log2FC > log2(1) & p_val_adj < 0.05)
ids=bitr(marker_GO_8_subset$gene,'SYMBOL','ENTREZID','org.Mm.eg.db') ## convert SYMBOL to ENTREZID
marker_GO_8_subset=merge(marker_GO_8_subset,ids,by.x='gene',by.y='SYMBOL')
#View(marker_GO_8_subset)
gcSample=split(marker_GO_8_subset$ENTREZID, marker_GO_8_subset$cluster) 



## KEGG
# expression pattern of N1-N3b neutrophil subsets
Idents(neu) <- "neutrophil_subset_morphology_2"
neu <- PrepSCTFindMarkers(neu, assay = "SCT")
markers_N1_N3ab_subset <- FindAllMarkers(neu, assay = "SCT")
openxlsx::write.xlsx(markers_N1_N3ab_subset,"./mophology/gene_neu_N1-N3ab.xlsx")

library(clusterProfiler)
library(org.Mm.eg.db)

marker_KEGG_N1_N3ab_subset <- dplyr::filter(markers_N1_N3ab_subset ,avg_log2FC > log2(1) & p_val_adj < 0.05)
ids=bitr(marker_KEGG_N1_N3ab_subset$gene,'SYMBOL','ENTREZID','org.Mm.eg.db') ## convert SYMBOL to ENTREZID
marker_KEGG_N1_N3ab_subset=merge(marker_KEGG_N1_N3ab_subset,ids,by.x='gene',by.y='SYMBOL')

gcSample=split(marker_KEGG_N1_N3ab_subset$ENTREZID, marker_KEGG_N1_N3ab_subset$cluster) 
## KEGG
KEGG_sub <- compareCluster(gcSample,
                           fun = "enrichKEGG",
                           organism = "mmu", pvalueCutoff = 0.05
)
p <- dotplot(KEGG_sub)
p + theme(axis.text.x = element_text(
  angle = 45,
  vjust = 0.5, hjust = 0.5
))
ggsave("./mophology/neu_N1_N3ab_kegg.pdf", width = 5, height = 7)
## GO
GO_sub <- compareCluster(gcSample,
                     fun = "enrichGO",
                     OrgDb = "org.Mm.eg.db",
                     ont = "BP",
                     pAdjustMethod = "BH",
                     pvalueCutoff = 0.01,
                     qvalueCutoff = 0.05
)
p <- dotplot(GO_sub, label_format=100)+ theme(axis.text.x = element_text(
  angle = 45,
  vjust = 0.5, hjust = 0.5
))
p <- p + scale_fill_continuous(low='#58220d', high='#ccac88')
p

ggsave("./mophology/neu_N1_N3ab_go.pdf", width = 6.7, height = 3.5)