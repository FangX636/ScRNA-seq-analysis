##################################### CellChat analysis #####################################

library(CellChat)
library(patchwork)
library(Seurat)
library(future)

future::plan("multisession", workers=8)

data.dir <- "~/data/FANG/mophology/cellchat"
dir.create(data.dir, showWarnings=FALSE)
setwd(data.dir)

######################## Cell annotation ########################

# Replace neutrophil annotation with N1-N3b subsets
immu@meta.data$cellchat <- NA

neu_anno <- dplyr::select(neu@meta.data, neutrophil_subset_morphology_2)
neu_anno$neutrophil_subset_morphology_2 <- as.character(neu_anno$neutrophil_subset_morphology_2)

for(i in rownames(immu@meta.data)){
  immu@meta.data[i,"cellchat"] <- neu_anno[i,"neutrophil_subset_morphology_2"]
}

immu$Celltype <- as.character(immu$Celltype)

for(i in rownames(immu@meta.data)){
  if(is.na(immu@meta.data[i,"cellchat"])){
    immu@meta.data[i,"cellchat"] <- immu@meta.data[i,"Celltype"]
  }
}

table(immu$cellchat)

# Remove original neutrophil annotation
immu <- immu[,!immu$cellchat %in% "Neutrophil"]

######################## Create CellChat objects ########################

data_sham <- immu[,immu$group=="Sham"][["SCT"]]@data
data_17ZR101 <- immu[,immu$group=="17ZR101"][["SCT"]]@data

meta_sham <- immu[,immu$group=="Sham"]@meta.data
meta_17ZR101 <- immu[,immu$group=="17ZR101"]@meta.data

colnames(meta_sham)[1] <- "samples"
colnames(meta_17ZR101)[1] <- "samples"

cellChat.sham <- createCellChat(object=data_sham, meta=meta_sham)
cellChat.17ZR101 <- createCellChat(object=data_17ZR101, meta=meta_17ZR101)

object.list <- list(Sham=cellChat.sham, `17ZR101`=cellChat.17ZR101)

######################## Define identities ########################

cellchat_levels <- c(
  "N1","N2","N3a","N3b",
  "B cell","T cell","NK cell","NKT cell",
  "Dendritic cell","Alveolar macrophage",
  "Interstitial macrophage","Mast cell",
  "Monocyte","pDC"
)

for(i in seq_along(object.list)){
  object.list[[i]]@meta$cellchat <- factor(
    object.list[[i]]@meta$cellchat,
    levels=cellchat_levels
  )
  object.list[[i]] <- setIdent(object.list[[i]], ident.use="cellchat")
}

######################## Infer communication ########################

CellChatDB <- CellChatDB.mouse

for(i in seq_along(object.list)){
  object.list[[i]]@DB <- CellChatDB
  object.list[[i]] <- subsetData(object.list[[i]])
  object.list[[i]] <- identifyOverExpressedGenes(object.list[[i]])
  object.list[[i]] <- identifyOverExpressedInteractions(object.list[[i]])
  object.list[[i]] <- computeCommunProb(object.list[[i]], type="triMean")
  object.list[[i]] <- filterCommunication(object.list[[i]], min.cells=10)
  object.list[[i]] <- computeCommunProbPathway(object.list[[i]])
  object.list[[i]] <- aggregateNet(object.list[[i]])
  object.list[[i]] <- netAnalysis_computeCentrality(object.list[[i]])
}

######################## Global communication visualization ########################

par(mfrow=c(1,2), xpd=TRUE)

for(i in 1:2){
  groupSize <- as.numeric(table(object.list[[i]]@idents))
  
  netVisual_circle(
    object.list[[i]]@net$count,
    vertex.weight=groupSize,
    weight.scale=TRUE,
    label.edge=FALSE,
    title.name="Number of interactions",
    sources.use=c("N1","N2","N3a","N3b"),
    targets.use=c(
      "B cell","T cell","NK cell","NKT cell",
      "Dendritic cell",
      "Alveolar macrophage",
      "Interstitial macrophage",
      "Mast cell",
      "Monocyte",
      "pDC"
    )
  )
}


pdf("./netvisual_allcelltype_interaction_strength.pdf", width=12, height=6)

for(i in 1:2){
  groupSize <- as.numeric(table(object.list[[i]]@idents))
  
  netVisual_circle(
    object.list[[i]]@net$weight,
    vertex.weight=groupSize,
    weight.scale=TRUE,
    label.edge=FALSE,
    title.name="Interaction strength",
    sources.use=c("N1","N2","N3a","N3b"),
    targets.use=c(
      "B cell","T cell","NK cell","NKT cell",
      "Dendritic cell",
      "Alveolar macrophage",
      "Interstitial macrophage",
      "Mast cell",
      "Monocyte",
      "pDC"
    )
  )
}

dev.off()


######################## Compare communication networks ########################

cellchat <- mergeCellChat(
  object.list,
  add.names=names(object.list)
)

gg1 <- compareInteractions(
  cellchat,
  show.legend=FALSE,
  group=c(1,2)
)

gg2 <- compareInteractions(
  cellchat,
  show.legend=FALSE,
  group=c(1,2),
  measure="weight"
)

gg1 + gg2

ggsave(
  "./compareinteraction.pdf",
  width=4.3,
  height=2.5
)


######################## Neutrophil-lymphocyte communication ########################

# Select neutrophil subsets and lymphocytes
object.list2 <- list()

for(i in 1:2){
  idents.use <- c(
    "T cell",
    "B cell",
    "N1",
    "N2",
    "N3a",
    "N3b"
  )
  
  object.list2[[i]] <- subsetCellChat(
    object.list[[i]],
    idents.use=idents.use
  )
}

names(object.list2) <- names(object.list)


for(i in 1:2){
  object.list2[[i]]@meta$cellchat <- factor(
    object.list2[[i]]@meta$cellchat,
    levels=c(
      "B cell",
      "T cell",
      "N1",
      "N2",
      "N3a",
      "N3b"
    )
  )
  
  object.list2[[i]] <- setIdent(
    object.list2[[i]],
    ident.use="cellchat"
  )
}


######################## Recalculate communication ########################

for(i in 1:2){
  object.list2[[i]]@DB <- CellChatDB
  
  object.list2[[i]] <- subsetData(object.list2[[i]])
  object.list2[[i]] <- identifyOverExpressedGenes(object.list2[[i]])
  object.list2[[i]] <- identifyOverExpressedInteractions(object.list2[[i]])
  
  object.list2[[i]] <- computeCommunProb(
    object.list2[[i]],
    type="triMean"
  )
  
  object.list2[[i]] <- filterCommunication(
    object.list2[[i]],
    min.cells=10
  )
  
  object.list2[[i]] <- computeCommunProbPathway(
    object.list2[[i]]
  )
  
  object.list2[[i]] <- aggregateNet(
    object.list2[[i]]
  )
  
  object.list2[[i]] <- netAnalysis_computeCentrality(
    object.list2[[i]]
  )
}


######################## Signaling role analysis ########################

num.link <- sapply(
  object.list2,
  function(x){
    rowSums(x@net$count) +
      colSums(x@net$count) -
      diag(x@net$count)
  }
)

weight.MinMax <- c(min(num.link), max(num.link))

gg <- list()

for(i in 1:2){
  gg[[i]] <- netAnalysis_signalingRole_scatter(
    object.list2[[i]],
    title=names(object.list2)[i],
    weight.MinMax=weight.MinMax
  )
}

patchwork::wrap_plots(plots=gg)

######################## Ligand-receptor analysis ########################

cellchat2 <- mergeCellChat(object.list2, add.names=names(object.list2))

cellchat2 <- computeNetSimilarityPairwise(cellchat2, type="functional")
cellchat2 <- netEmbedding(cellchat2, type="functional")
cellchat2 <- netClustering(cellchat2, type="functional")


# Differential expression analysis between Sham and 17ZR101

pos.dataset <- "17ZR101"
features.name <- paste0(pos.dataset, ".merged")

cellchat2 <- identifyOverExpressedGenes(
  cellchat2,
  group.dataset="datasets",
  pos.dataset=pos.dataset,
  features.name=features.name,
  only.pos=FALSE,
  thresh.pc=0.1,
  thresh.fc=0.05,
  thresh.p=0.05,
  group.DE.combined=FALSE
)

net <- netMappingDEG(
  cellchat2,
  features.name=features.name,
  variable.all=TRUE
)


# Extract altered ligand-receptor pairs

net.up <- subsetCommunication(
  cellchat2,
  net=net,
  datasets="17ZR101",
  ligand.logFC=0.05,
  receptor.logFC=NULL
)

net.down <- subsetCommunication(
  cellchat2,
  net=net,
  datasets="Sham",
  ligand.logFC=-0.05,
  receptor.logFC=NULL
)


gene.up <- extractGeneSubsetFromPair(net.up, cellchat2)
gene.down <- extractGeneSubsetFromPair(net.down, cellchat2)


# Bubble plot

pairLR.use.up <- net.up[, "interaction_name", drop=FALSE]

gg1 <- netVisual_bubble(
  cellchat2,
  pairLR.use=pairLR.use.up,
  sources.use=c("N1","N2","N3a","N3b"),
  targets.use=c("B cell","T cell"),
  comparison=c(2,1),
  angle.x=90,
  remove.isolate=TRUE,
  title.name=paste0(
    "Up-regulated L-R pairs in ",
    names(object.list2)[2]
  )
)


pairLR.use.down <- net.down[, "interaction_name", drop=FALSE]

gg2 <- netVisual_bubble(
  cellchat2,
  pairLR.use=pairLR.use.down,
  sources.use=c("N1","N2","N3a","N3b"),
  targets.use=c("B cell","T cell"),
  comparison=c(2,1),
  angle.x=90,
  remove.isolate=TRUE,
  title.name=paste0(
    "Down-regulated L-R pairs in ",
    names(object.list2)[2]
  )
)

gg1 + gg2

ggsave(
  "./netVisual_bubble_up_down.pdf",
  width=10,
  height=5
)


# Chord plot

par(mfrow=c(1,2), xpd=TRUE)

netVisual_chord_gene(
  object.list2[[2]],
  sources.use=c("N1","N2","N3a","N3b"),
  targets.use=c("B cell","T cell"),
  slot.name="net",
  net=net.up,
  lab.cex=0.8,
  small.gap=3.5,
  title.name=paste0(
    "Up-regulated L-R pairs in ",
    names(object.list2)[2]
  )
)