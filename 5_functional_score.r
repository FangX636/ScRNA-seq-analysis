########## identify functional features of neutrophil subsets (based on morphology, N1-N3b)

## Read gene lists of related pathways from pathway databases

phagocytosis <- openxlsx::read.xlsx("./mophology/Phagocytosis.xlsx", colNames = F)
phagocytosis <- phagocytosis$X3 %>% unique()

Chemotaxis <- openxlsx::read.xlsx("./mophology/Chemotaxis.xlsx", colNames = F)
Chemotaxis <- Chemotaxis$X3 %>% unique()

Activation <- openxlsx::read.xlsx("./mophology/Activation.xlsx", colNames = F)
Activation <- Activation$X3 %>% unique()

ROS <- openxlsx::read.xlsx("./mophology/ROS.xlsx", colNames = F)
ROS <- ROS$X3 %>% unique()

ROS2 <- openxlsx::read.xlsx("./mophology/ROS.xlsx", colNames = F)
ROS2 <- ROS$X3 %>% unique()

Glycolysis <- openxlsx::read.xlsx("./mophology/Glycolysis.xlsx", colNames = F)
Glycolysis <- Glycolysis$X3 %>% unique()

## Calculate module scores
DefaultAssay(neu) <- "SCT"

# Phagocytosis
neu <- AddModuleScore(neu, features = list(phagocytosis), name = "phagocytosis")

FeatureStatPlot(neu, stat.by = "phagocytosis1",
                group.by = "neutrophil_subset_morphology_2",
                assay = "SCT", slot = "counts",
                xlab = "",
                fill.by = "expression",
                palette = "Blues",
                flip = TRUE,
                ylab = " ")

ggsave("./mophology/functions/phagocytosis.pdf", width = 4.5, height = 2.2)


# Chemotaxis
neu <- AddModuleScore(neu, features = list(Chemotaxis), name = "Chemotaxis")

FeatureStatPlot(neu, stat.by = "Chemotaxis1",
                group.by = "neutrophil_subset_morphology_2",
                assay = "SCT", slot = "counts",
                xlab = "",
                fill.by = "expression",
                palette = "Blues",
                flip = TRUE,
                ylab = " ")

ggsave("./mophology/functions/Chemotaxis.pdf", width = 4.5, height = 2.2)

GroupHeatmap(neu,
             features = Chemotaxis,
             assay = "SCT",
             group.by = "neutrophil_subset_morphology_2",
             heatmap_palette = "RdBu",
             decreasing = TRUE,
             show_row_names = T)


# Activation
neu <- AddModuleScore(neu, features = list(Activation), name = "Activation")

FeatureStatPlot(neu, stat.by = "Activation1",
                group.by = "neutrophil_subset_morphology_2",
                assay = "SCT", slot = "counts",
                xlab = "",
                fill.by = "expression",
                palette = "Blues",
                flip = TRUE,
                ylab = " ")

ggsave("./mophology/functions/Activation.pdf", width = 4.5, height = 2.2)


# ROS
neu <- AddModuleScore(neu, features = list(ROS), name = "ROS")

FeatureStatPlot(neu, stat.by = "ROS1",
                group.by = "neutrophil_subset_morphology_2",
                assay = "SCT", slot = "counts",
                xlab = "",
                fill.by = "expression",
                palette = "Blues",
                ylab = " ",
                multiple_method = "kruskal.test",
                multiplegroup_comparisons = T)

ggsave("./mophology/functions/ROS.pdf", width = 4.5, height = 2.2)


FeatureStatPlot(neu, stat.by = "Ly6g",
                group.by = "neutrophil_subset_morphology_2",
                assay = "SCT", slot = "counts",
                xlab = "",
                fill.by = "expression",
                palette = "Blues",
                flip = TRUE,
                ylab = " ")

# Glycolysis
neu <- AddModuleScore(neu, features = list(Glycolysis), name = "Glycolysis")

FeatureStatPlot(neu, stat.by = "Glycolysis1",
                group.by = "neutrophil_subset_morphology_2",
                assay = "SCT", slot = "counts",
                xlab = "",
                fill.by = "expression",
                palette = "Blues",
                flip = TRUE,
                ylab = " ")

ggsave("./mophology/functions/Glycolysis.pdf", width = 4.5, height = 2.2)


############## immunosuppressive score

setwd("./data/FANG/")

MDSC <- openxlsx::read.xlsx("./aay6017_table_s5.xlsx", rowNames = T)
MDSC <- list(MDSC$x)

neu <- AddModuleScore(neu,
                      features = MDSC,
                      name = "MDSC Score")


FeatureStatPlot(neu,
                stat.by = "MDSC Score1",
                group.by = "neutrophil_subset_morphology_2",
                assay = "SCT",
                slot = "counts",
                plot_type = "violin",
                xlab = "",
                palcolor = c(paired_colors[9:10],"#8290bb", "#c1cdcd"),
                show_features = "MDSC Score",
                legend.position = "none")

ggsave("./mophology/functions/N1-N3b_MDSC_Score_featurestatplot.pdf",
       width = 2.5,
       height = 3)


FeatureStatPlot(neu,
                stat.by = "MDSC Score1",
                group.by = "neutrophil_subset_morphology_2",
                assay = "SCT",
                slot = "counts",
                xlab = "",
                fill.by = "expression",
                palette = "Blues",
                show_features = "MDSC Score",
                flip = TRUE,
                ylab = " ")

ggsave("./mophology/functions/N1-N3b_MDSC_Score_featurestatplot-2.pdf",
       width = 4.5,
       height = 2.2)


# Heatmap of MDSC signature genes

library(dplyr)

MDSC_Gene <- openxlsx::read.xlsx("./aay6017_table_s5.xlsx",
                                 rowNames = T)

MDSC_Gene <- MDSC_Gene$x

GroupHeatmap(neu,
             features = MDSC_Gene,
             group.by = "neutrophil_subset_morphology_2",
             heatmap_palette = "RdBu")

ggsave("./mophology/functions/heatmap_MDSC_N1-N3b_subset.pdf",
       width = 6,
       height = 3.5)


##### inflammatory markers

FeatureStatPlot(neu,
                stat.by = c("Ngp","Cd177"),
                group.by = "neutrophil_subset_morphology_2",
                assay = "SCT",
                slot = "counts",
                plot_type = "violin",
                xlab = "",
                palcolor = c(paired_colors[9:10],"#8290bb", "#c1cdcd"),
                stack = T,
                legend.position = "none")

ggsave("./mophology/functions/Ngp_Cd177_N1-N3b_subset.pdf",
       width = 3.5,
       height = 3)


FeatureStatPlot(neu,
                stat.by = c("Ngp","Cd177"),
                group.by = "neutrophil_subset_morphology_2",
                assay = "SCT",
                slot = "counts",
                plot_type = "violin",
                xlab = "",
                palcolor = c(paired_colors[9:10],"#8290bb", "#c1cdcd"),
                stack = T,
                legend.position = "none")

GroupHeatmap(neu,
             features = c("Ngp","Cd177"),
             group.by = "neutrophil_subset_morphology_2",
             heatmap_palette = "RdBu",
             add_dot = TRUE)