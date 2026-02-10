
#install.packages
library(Seurat)
library(ggplot2)
library(DoubletFinder)
library(dplyr)
library(cowplot)
library(reshape2)
library(MAST)
setwd("/athena/ganlab/scratch/lif4001/LG24_TDI/integration_SC")
LG24_TDI_SC_integrated <- readRDS("LG24_TDI_SC_integrated_PCA_0.1.rds")

# remove cluster 16 doublets of OL and neurons
LG24_TDI_SC_integrated <- subset(LG24_TDI_SC_integrated, idents=c("16"), invert=T)
Idents(LG24_TDI_SC_integrated) <- "seurat_clusters"
LG24_TDI_SC_integrated <- RenameIdents(LG24_TDI_SC_integrated,
                                `0` = "mOligo", `1`="neurons", `2`="immOligo", `3`="AST",
                                `4`="MG", `5`="vascular", `6`="neurons", `7`="neurons",
                                `8`="OPCs",`9`="Schwann",`10`="neurons", `11`="neurons",
                                `12`="activeAST",`13`="pericytes",`14`="ependymal",`15`="neurons"
)

pdf("LG24_TDI_SC_integrated_umap_annotation_test.pdf", width=7, height=5)
DimPlot(LG24_TDI_SC_integrated, reduction = 'umap', label = T)
dev.off()

#LG24_TDI_SC_integrated$celltype.orig.ident <- paste(Idents(LG24_TDI_SC_integrated), LG24_TDI_SC_integrated$orig.ident, sep = "_")
LG24_TDI_SC_integrated$celltype <- Idents(LG24_TDI_SC_integrated)
LG24_TDI_SC_integrated$celltype <- factor(LG24_TDI_SC_integrated$celltype, levels = c("neurons","mOligo","immOligo","AST","activeAST",
                                                                                      "MG","OPCs","Schwann","vascular","ependymal","pericytes"))
Idents(LG24_TDI_SC_integrated) <- "celltype"
#markers for annotation
pdf("annotation_1.pdf", width=9, height=4)
DotPlot(LG24_TDI_SC_integrated, features = c("Snap25","Syt1","Slc17a7", "Nrgn","Gad1","Gad2","Plp1", "Mbp", "Mobp","Enpp6","Klk6", "Slc7a10", "Clu",
                                      "Pla2g7","Aqp4","Gfap", "Cx3cr1", "P2ry12", "Csf1r","Vcan", "Pdgfra", "Mpz","Art3","Prx",
                                      "Cped1","Pde1a","Spag16","Dnah12","Flt1","Ptprb")) + RotatedAxis() + scale_colour_gradient2(low = "darkblue", mid = "white", high = "darkred")
dev.off()


saveRDS(LG24_TDI_SC_integrated, file = "LG24_TDI_SC_integrated_Annotation.rds")

# calculate ratio of each genotype in each cell type cluster
a<-as.data.frame(table(LG24_TDI_SC_integrated$Condition,LG24_TDI_SC_integrated$celltype))
colnames(a)<-c("clusters","cell.type","cell.no")
agg<-aggregate(cell.no~clusters,a,sum)
a$cluster.total <- agg$cell.no[match(a$clusters,agg$clusters)]
a$ratio<-a$cell.no/a$cluster.total

ggplot(a,aes(x=clusters, y=ratio, fill=cell.type))+
  geom_bar(stat="identity")+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 90, hjust = 1))+
  xlab("Genotype")+
  ylab("Cell type ratio per genotype") + RotatedAxis()

ggsave("genotype_celltype_distribution.pdf",plot=last_plot(), width=4,height=4,units="in")


# calculate ratio of each sample in each cell type cluster
a<-as.data.frame(table(LG24_TDI_SC_integrated$Sample_Name,LG24_TDI_SC_integrated$celltype))
colnames(a)<-c("clusters","cell.type","cell.no")
agg<-aggregate(cell.no~clusters,a,sum)
a$cluster.total <- agg$cell.no[match(a$clusters,agg$clusters)]
a$ratio<-a$cell.no/a$cluster.total

ggplot(a,aes(x=clusters, y=ratio, fill=cell.type))+
  geom_bar(stat="identity")+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 90, hjust = 1))+
  xlab("Sample")+
  ylab("Cell type ratio per sample") + RotatedAxis()

ggsave("sample_celltype_distribution.pdf",plot=last_plot(), width=6,height=4,units="in")

Idents(LG24_TDI_SC_integrated) <- "celltype"
DefaultAssay(LG24_TDI_SC_integrated) <- 'RNA'
pdf("LG24_TDI_SC_integrated_umap_annotation_noLabel.pdf", width=7, height=5)
DimPlot(LG24_TDI_SC_integrated, reduction = 'umap', label = F)
dev.off()
pdf("LG24_TDI_SC_integrated_umap_annotation_split_individual.pdf", width=12, height=7.5)
DimPlot(LG24_TDI_SC_integrated, reduction = "umap", split.by = "Sample_Name", label = F, ncol = 4)
dev.off()
pdf("LG24_TDI_SC_integrated_umap_annotation_split_Condition.pdf", width=9.5, height=2.5)
DimPlot(LG24_TDI_SC_integrated, reduction = "umap", split.by = "Condition", label = F, ncol = 3)
dev.off()


Cluster_neuron <- subset(LG24_TDI_SC_integrated, idents = "neurons")
Cluster_MG <- subset(LG24_TDI_SC_integrated, idents = "MG")
Cluster_AST <- subset(LG24_TDI_SC_integrated, idents = "AST")
Cluster_activeAST <- subset(LG24_TDI_SC_integrated, idents = "activeAST")
Cluster_allAST <- subset(LG24_TDI_SC_integrated, idents = c("AST", "activeAST"))
Cluster_mOL <- subset(LG24_TDI_SC_integrated, idents = "mOligo")
Cluster_immOL <- subset(LG24_TDI_SC_integrated, idents = "immOligo")
Cluster_allOL <- subset(LG24_TDI_SC_integrated, idents = c("mOligo", "immOligo"))
Cluster_OPC <- subset(LG24_TDI_SC_integrated, idents = "OPCs")
Cluster_VC <- subset(LG24_TDI_SC_integrated, idents = c("vascular"))
Cluster_EC <- subset(LG24_TDI_SC_integrated, idents = c("ependymal"))
Cluster_pericytes <- subset(LG24_TDI_SC_integrated, idents = c("pericytes"))
Cluster_Schwann <- subset(LG24_TDI_SC_integrated, idents = c("Schwann"))

saveRDS(Cluster_neuron, file = "LG24_TDI_SC_neuron_subset.rds")
saveRDS(Cluster_MG, file = "LG24_TDI_SC_MG_subset.rds")
saveRDS(Cluster_AST, file = "LG24_TDI_SC_AST_subset.rds")
saveRDS(Cluster_activeAST, file = "LG24_TDI_SC_activeAST_subset.rds")
saveRDS(Cluster_allAST, file = "LG24_TDI_SC_allAST_subset.rds")
saveRDS(Cluster_mOL, file = "LG24_TDI_SC_mOligo_subset.rds")
saveRDS(Cluster_immOL, file = "LG24_TDI_SC_immOligo_subset.rds")
saveRDS(Cluster_allOL, file = "LG24_TDI_SC_allOligo_subset.rds")
saveRDS(Cluster_OPC, file = "LG24_TDI_SC_OPC_subset.rds")
saveRDS(Cluster_VC, file = "LG24_TDI_SC_VC_subset.rds")
saveRDS(Cluster_EC, file = "LG24_TDI_SC_ependymal_subset.rds")
saveRDS(Cluster_pericytes, file = "LG24_TDI_SC_pericytes_subset.rds")
saveRDS(Cluster_Schwann, file = "LG24_TDI_SC_Schwann_subset.rds")


