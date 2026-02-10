
#install.packages
library(Seurat)
library(ggplot2)
library(DoubletFinder)
library(dplyr)
library(cowplot)
library(reshape2)
library(MAST)

#load in data from Cell Ranger or other counts data ====

#for loading Cell Ranger counts:
setwd("/athena/ganlab/scratch/lif4001/LG24_TDI/DF_2ndRound")

LG180_NY_746_SC <- readRDS(file = "LG180_NY_746_SC_singlets_PCA.rds")
LG180_NY_746_SC[["Condition"]] = c('SC_WT_std')
LG180_NY_746_SC[["Sample_Name"]] = c('SC_WT_std_1')
LG180_NY_747_SC <- readRDS(file = "LG180_NY_747_SC_singlets_PCA.rds")
LG180_NY_747_SC[["Condition"]] = c('SC_WT_std')
LG180_NY_747_SC[["Sample_Name"]] = c('SC_WT_std_2')
LG180_NY_755_SC <- readRDS(file = "LG180_NY_755_SC_singlets_PCA.rds")
LG180_NY_755_SC[["Condition"]] = c('SC_WT_std')
LG180_NY_755_SC[["Sample_Name"]] = c('SC_WT_std_3')
LG180_NY_756_SC <- readRDS(file = "LG180_NY_756_SC_singlets_PCA.rds")
LG180_NY_756_SC[["Condition"]] = c('SC_WT_std')
LG180_NY_756_SC[["Sample_Name"]] = c('SC_WT_std_4')

LG24_NY_15_SC <- readRDS(file = "LG24_NY_15_SC_singlets_PCA.rds")
LG24_NY_15_SC[["Condition"]] = c('SC_Q331K_Ctrl')
LG24_NY_15_SC[["Sample_Name"]] = c('SC_Q331K_Ctrl_1')
LG24_NY_17_SC <- readRDS(file = "LG24_NY_17_SC_singlets_PCA.rds")
LG24_NY_17_SC[["Condition"]] = c('SC_Q331K_Ctrl')
LG24_NY_17_SC[["Sample_Name"]] = c('SC_Q331K_Ctrl_2')
LG24_NY_18_SC <- readRDS(file = "LG24_NY_18_SC_singlets_PCA.rds")
LG24_NY_18_SC[["Condition"]] = c('SC_Q331K_Ctrl')
LG24_NY_18_SC[["Sample_Name"]] = c('SC_Q331K_Ctrl_3')
LG24_NY_25_SC <- readRDS(file = "LG24_NY_25_SC_singlets_PCA.rds")
LG24_NY_25_SC[["Condition"]] = c('SC_Q331K_Ctrl')
LG24_NY_25_SC[["Sample_Name"]] = c('SC_Q331K_Ctrl_4')

LG24_NY_6_SC <- readRDS(file = "LG24_NY_6_SC_singlets_PCA.rds")
LG24_NY_6_SC[["Condition"]] = c('SC_Q331K_TDI')
LG24_NY_6_SC[["Sample_Name"]] = c('SC_Q331K_TDI_1')
LG24_NY_7_SC <- readRDS(file = "LG24_NY_7_SC_singlets_PCA.rds")
LG24_NY_7_SC[["Condition"]] = c('SC_Q331K_TDI')
LG24_NY_7_SC[["Sample_Name"]] = c('SC_Q331K_TDI_2')
LG24_NY_12_SC <- readRDS(file = "LG24_NY_12_SC_singlets_PCA.rds")
LG24_NY_12_SC[["Condition"]] = c('SC_Q331K_TDI')
LG24_NY_12_SC[["Sample_Name"]] = c('SC_Q331K_TDI_3')
LG24_NY_13_SC <- readRDS(file = "LG24_NY_13_SC_singlets_PCA.rds")
LG24_NY_13_SC[["Condition"]] = c('SC_Q331K_TDI')
LG24_NY_13_SC[["Sample_Name"]] = c('SC_Q331K_TDI_4')

setwd("/athena/ganlab/scratch/lif4001/LG24_TDI/integration_SC")

SC_WT_std <- c(LG180_NY_746_SC,LG180_NY_747_SC, LG180_NY_755_SC, LG180_NY_756_SC)
anchors_SC_WT_std <- FindIntegrationAnchors(object.list = SC_WT_std, dims = 1:30)
SC_WT_std_integrated <- IntegrateData(anchorset = anchors_SC_WT_std, dims = 1:30)
rm(LG180_NY_746_SC,LG180_NY_747_SC, LG180_NY_755_SC, LG180_NY_756_SC, SC_WT_std)

SC_Q331K_Ctrl <- c(LG24_NY_15_SC, LG24_NY_17_SC, LG24_NY_18_SC,LG24_NY_25_SC)
anchors_SC_Q331K_Ctrl <- FindIntegrationAnchors(object.list = SC_Q331K_Ctrl, dims = 1:30)
SC_Q331K_Ctrl_integrated <- IntegrateData(anchorset = anchors_SC_Q331K_Ctrl, dims = 1:30)
rm(LG24_NY_15_SC, LG24_NY_17_SC, LG24_NY_18_SC,LG24_NY_25_SC, SC_Q331K_Ctrl)

SC_Q331K_TDI <- c(LG24_NY_6_SC, LG24_NY_7_SC, LG24_NY_12_SC,LG24_NY_13_SC)
anchors_SC_Q331K_TDI <- FindIntegrationAnchors(object.list = SC_Q331K_TDI, dims = 1:30)
SC_Q331K_TDI_integrated <- IntegrateData(anchorset = anchors_SC_Q331K_TDI, dims = 1:30)
rm(LG24_NY_6_SC, LG24_NY_7_SC, LG24_NY_12_SC,LG24_NY_13_SC, SC_Q331K_TDI)

LG24_TDI <- c(SC_WT_std_integrated, SC_Q331K_Ctrl_integrated, SC_Q331K_TDI_integrated)
anchors_LG24_TDI <- FindIntegrationAnchors(object.list = LG24_TDI, dims = 1:30)
LG24_TDI_integrated <- IntegrateData(anchorset = anchors_LG24_TDI, dims = 1:30)
rm(SC_WT_std_integrated, SC_Q331K_Ctrl_integrated, SC_Q331K_TDI_integrated, LG24_TDI)

#saveRDS(LG24_TDI_integrated, file = "LG24_TDI_integrated.rds")

DefaultAssay(LG24_TDI_integrated) <- 'integrated'

# LG24_TDI_integrated <- NormalizeData(LG24_TDI_integrated, normalization.method = "LogNormalize", scale.factor = 10000)
# LG24_TDI_integrated <- FindVariableFeatures(LG24_TDI_integrated, selection.method = "vst", nfeatures = 3000)

LG24_TDI_integrated <- ScaleData(LG24_TDI_integrated, verbose = FALSE)
LG24_TDI_integrated <- RunPCA(LG24_TDI_integrated, features = VariableFeatures(object = LG24_TDI_integrated), verbose = FALSE)

LG24_TDI_integrated <- FindNeighbors(LG24_TDI_integrated, dims = 1:15)
LG24_TDI_integrated <- FindClusters(LG24_TDI_integrated, resolution = 0.1)
LG24_TDI_integrated <- RunUMAP(LG24_TDI_integrated, dims = 1: 15)

DefaultAssay(LG24_TDI_integrated) <- 'RNA'
LG24_TDI_integrated <- NormalizeData(LG24_TDI_integrated, normalization.method = "LogNormalize", scale.factor = 10000)
LG24_TDI_integrated <- ScaleData(LG24_TDI_integrated, features = rownames(LG24_TDI_integrated))

LG24_TDI_integrated <- JoinLayers(LG24_TDI_integrated)
#saveRDS(LG24_TDI_integrated, file = 'LG24_TDI_integrated_PCA_0.1.rds')
#LG24_TDI_integrated <- readRDS(file = "LG24_TDI_integrated_PCA_0.1.rds")

LG24_TDI_integrated$Condition <- factor(x = LG24_TDI_integrated$Condition, levels = c("SC_WT_std","SC_Q331K_Ctrl","SC_Q331K_TDI"))
LG24_TDI_integrated$Sample_Name <- factor(x = LG24_TDI_integrated$Sample_Name, levels = c("SC_WT_std_1","SC_WT_std_2","SC_WT_std_3","SC_WT_std_4",
                                                                                          "SC_Q331K_Ctrl_1","SC_Q331K_Ctrl_2","SC_Q331K_Ctrl_3","SC_Q331K_Ctrl_4",
                                                                                          "SC_Q331K_TDI_1","SC_Q331K_TDI_2","SC_Q331K_TDI_3","SC_Q331K_TDI_4"))

pdf("LG24_TDI_SC_QC_further_filter.pdf", width=9, height=4)
Idents(LG24_TDI_integrated) <- "Condition"
VlnPlot(object = LG24_TDI_integrated, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size=0, idents=NULL)
dev.off()


Idents(LG24_TDI_integrated) <- "Sample_Name"
pdf("LG24_TDI_SC_QC_Sample_further_filter.pdf", width=18, height=4)

VlnPlot(object = LG24_TDI_integrated, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size=0, idents=NULL)
dev.off()

Idents(LG24_TDI_integrated) <- "seurat_clusters"
pdf("LG24_TDI_SC_integrated_umap.pdf", width=5, height=4)
DimPlot(LG24_TDI_integrated, reduction = 'umap', label = T)
dev.off()
pdf("LG24_TDI_SC_integrated_umap_split_individual.pdf", width=10, height=7.5)
DimPlot(LG24_TDI_integrated, reduction = "umap", split.by = "Sample_Name", label = T, ncol = 4)
dev.off()
pdf("LG24_TDI_SC_integrated_umap_split_Condition.pdf", width=7.5, height=2.5)
DimPlot(LG24_TDI_integrated, reduction = "umap", split.by = "Condition", label = T, ncol = 3)
dev.off()

write.csv(table(LG24_TDI_integrated$seurat_clusters, LG24_TDI_integrated$Sample_Name), "LG24_TDI_SC_cell_counts_cluster_by_sample.csv")

DefaultAssay(LG24_TDI_integrated) <- 'RNA'
#Add marker genes
pdf("LG24_TDI_SC_annotation_combine.pdf", width=20, height=5)
DotPlot(object = LG24_TDI_integrated, features = c("Plp1", "Mbp", "Mobp","Snap25","Slc17a7", "Nrgn", "Gad1", "Gad2", "Clu", "Aldoc", 
                                                   "Pla2g7", "Cx3cr1", "P2ry12", "Csf1r","Scrg1", "Pdgfra", "Vtn", "Igfbp7",
                                                   "Bnc2", "Slc47a1", "Ttr")) + RotatedAxis()
dev.off()


LG24_TDI_markers <- FindAllMarkers(LG24_TDI_integrated, only.pos = TRUE, min.pct = 0.5, logfc.threshold = 1, test.use = "MAST")
write.csv(LG24_TDI_markers, "LG24_TDI_SC_markers.csv")


saveRDS(LG24_TDI_integrated, file = 'LG24_TDI_SC_integrated_PCA_0.1.rds')

#LG24_TDI_integrated <- readRDS(file = "LG24_TDI_integrated_PCA_0.1.rds")
#LG24_TDI_markers <- read.csv(file = "LG24_TDI_markers.csv", header=T,row.names =1)
#top5 <- LG24_TDI_markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
#top5$gene <- as.character(top5$gene)
#pdf("LG24_TDI_HeatMapTop5_0.1_new.pdf", width=24, height=16)
#DoHeatmap(LG24_TDI_integrated, features = top5$gene) + NoLegend()
#dev.off()




