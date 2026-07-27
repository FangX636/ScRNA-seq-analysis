########################### libary packages
# BiocManager::install("glmGamPoi")
# install.packages("clustree")
library(SCP)
library(Seurat)
library(sctransform)
library(clustree)

########################### 1. data preparation
workpath <- "/Users/fangxiang/Desktop/recently_undone/20240826/"
setwd(workpath)
dir.create(paste(workpath,"/output")) # create new output

############# (1) Read10X data
rm(list = ls())
scdata <- Read10X(data.dir = "GSE220594_RAW/Sham/")
# creat Seurat Object
scobj_sham <- CreateSeuratObject(counts = scdata, 
                            project = "Lung_cells_Sham", 
                            min.cells = 3,  # default setting
                            min.features = 200) # default setting
# add group information
metadata = scobj_sham@meta.data
scobj_sham@meta.data$group = "Sham" 
saveRDS(scobj_sham,file = "Sham_seurat.rds") # save original Seurate Object with group name

# same process in preparing other samples
rm(list = ls())
scdata <- Read10X(data.dir = "GSE220594_RAW/17ZR101/")
scobj_17ZR101 <- CreateSeuratObject(counts = scdata, 
                            project = "Lung_cells_17ZR101", 
                            min.cells = 3, # default setting
                            min.features = 200) # default setting
metadata = scobj_17ZR101@meta.data
scobj_17ZR101@meta.data$group = "17ZR101"
saveRDS(scobj_17ZR101,file = "17ZR101_seurat.rds") # save original Seurate Object with group name



########################### 2. Intergrate data
rm(list = ls())

# read all the data
data1 <- readRDS(file = "Sham_seurat.rds")
data2 <- readRDS(file = "17ZR101_seurat.rds")

# merge data
data <- list(data1,data2) # create list
scobj <- merge(x=data[[1]], y = data[-1]) # merge the data in list
rm(list =  ls(pattern="data.*")) # release the data space


########################### 3. quality control
############# (1) virtualize nFeature_RNA, nCount_RNA, percent.mt
# calculate the percentage of MT
scobj[["percent.mt"]] <- PercentageFeatureSet(scobj, pattern = "^mt-") # add MT percentage in metadata
VlnPlot(scobj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
pdf("output/QC.pdf", width = 12 , height = 8 )
VlnPlot(scobj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3) # virtualization-1
dev.off()
# FeatureStatPlot(scobj,
#                 stat.by = c("nCount_RNA", "nFeature_RNA","percent.mt"),
#                 # group.by = "Annotation",
#                 add_box = TRUE,
#                 add_point = TRUE
# ) # virtualization-2



############# (2) perform quility control
scobj <- subset(scobj, subset = nFeature_RNA > 500 & nFeature_RNA < 4000 & percent.mt < 5) # quality control as the above result


########################### 4. NFS, Run pca
############# (1) run NFS
scobj <- SCTransform(scobj, verbose = FALSE) # defult setting 

############# (2) run PCA
scobj <- RunPCA(scobj, features = VariableFeatures(object = scobj),reduction.name = "pca")
ElbowPlot(scobj)
pdf("output/PC_SD.pdf", width = 6 , height = 4.4 )
ElbowPlot(scobj) # visualization of pc effect   
dev.off()

########################### 5. batch correction 
scobj <- IntegrateLayers(object = scobj, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony",
                         verbose = FALSE) # it would be better to evaluate all methods using python package "scIB"
scobj <- RunUMAP(scobj, reduction = "harmony", dims = 1:30, reduction.name = "umap")
CellDimPlot(scobj,reduction = "umap",group.by = "group",theme_use = "theme_blank") # vitulization
pdf("output/nFeature>500<4000mt<5_UMAP.pdf", width = 6 , height = 4.4 )
CellDimPlot(scobj,reduction = "umap",group.by = "group",theme_use = "theme_blank") # vitulization
dev.off()

########################### 6. divide cell groups
# "FF"
scobj <- FindNeighbors(scobj, reduction = "harmony", dims = 1:30) # calculate the distance between each cell
scobj <- FindClusters(scobj, resolution = seq(0.2,1.2,0.1)) # set various resolutions to compare the grouping effects
clustree(scobj)
pdf("output/resolution_test.pdf", width = 14 , height = 10)
clustree(scobj) +
  theme(legend.position = "bottom") + 
  scale_color_brewer(palette = "Set3") +
  scale_edge_color_continuous(low = "grey80", high = "red")
dev.off()

# activate the group
scobj@meta.data$seurat_clusters <- scobj@meta.data$SCT_snn_res.0.7 # choose proper resolution according to clustree
Idents(scobj) <- "seurat_clusters" # activation

# # vitulization
# CellDimPlot(scobj, group.by = "SCT_snn_res.0.5", reduction = "umap", label = T,  
#             label.fg = "white", # color of numbers
#             label.bg = "black", # color of bg lines around label numbers
#             label.bg.r = 0.1) # size of bg lines around label numbers
# CellDimPlot(scobj, group.by = "group", reduction = "umap")
# CellDimPlot(scobj, group.by = "SCT_snn_res.0.5", split.by = "group", reduction = "umap")

pdf("output/res0.7_umap_group.by.pdf", width = 12 , height = 9)
CellDimPlot(scobj, group.by = "SCT_snn_res.0.7", split.by = "group", reduction = "umap")
dev.off()
pdf("output/res0.7_umap.pdf", width = 6 , height = 4.5)
CellDimPlot(scobj, group.by = "SCT_snn_res.0.7", reduction = "umap", label = T,  
            label.fg = "white", # color of numbers
            label.bg = "black", # color of bg lines around label numbers
            label.bg.r = 0.1) # size of bg lines around label numbers
dev.off()
pdf("output/umap_group.by.pdf", width = 6 , height = 4.5)
CellDimPlot(scobj, group.by = "group", reduction = "umap")
dev.off()


########################### 7. slim the data
scobj@assays$RNA@layers$scale.data <- matrix()
scobj@assays$SCT@scale.data <- matrix()
names(scobj@reductions) # check the reduction types

### if conduct other useless reduction
# FeatureDimPlot(scobj, features =  "MS4A1", reduction = "umap")
# FeatureDimPlot(scobj, features = "MS4A1", order = TRUE, reduction = "umap_naive")
# FeatureDimPlot(scobj, features = "MS4A1", order = TRUE, reduction = "umap")
# ### delete excessive reduction information
# scobj@reductions$umap_naive <- NULL
# FeatureDimPlot(scobj, features = "MS4A1", reduction = "umap") # make sure
### save rds

saveRDS(scobj,file = "hamony_seurat_unannotaion.rds")