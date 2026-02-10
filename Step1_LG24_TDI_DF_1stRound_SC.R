#set working directory ====
setwd("/athena/ganlab/scratch/lif4001/LG24_TDI/DF_1stRound")
#install.packages
library(Seurat)
library(ggplot2)
library(DoubletFinder)
library(SoupX)

sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG180_NY_746_SC/outs')
sc = autoEstCont(sc)
LG180_NY_746_SC.counts = adjustCounts(sc)
LG180_NY_746_SC <- CreateSeuratObject(counts = LG180_NY_746_SC.counts, project = "LG180_NY_746_SC", min.cells = 3, min.features = 200)
rm(LG180_NY_746_SC.counts)
#vizualize QC metrics and filtering====
LG180_NY_746_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG180_NY_746_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG180_NY_746_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG180_NY_746_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG180_NY_746_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG180_NY_746_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG180_NY_746_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################
sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG180_NY_747_SC/outs')
sc = autoEstCont(sc)
LG180_NY_747_SC.counts = adjustCounts(sc)
LG180_NY_747_SC <- CreateSeuratObject(counts = LG180_NY_747_SC.counts, project = "LG180_NY_747_SC", min.cells = 3, min.features = 200)
rm(LG180_NY_747_SC.counts)
#vizualize QC metrics and filtering====
LG180_NY_747_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG180_NY_747_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG180_NY_747_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG180_NY_747_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG180_NY_747_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG180_NY_747_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG180_NY_747_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################
sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG180_NY_755_SC/outs')
sc = autoEstCont(sc)
LG180_NY_755_SC.counts = adjustCounts(sc)
LG180_NY_755_SC <- CreateSeuratObject(counts = LG180_NY_755_SC.counts, project = "LG180_NY_755_SC", min.cells = 3, min.features = 200)
rm(LG180_NY_755_SC.counts)
#vizualize QC metrics and filtering====
LG180_NY_755_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG180_NY_755_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG180_NY_755_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG180_NY_755_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG180_NY_755_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG180_NY_755_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG180_NY_755_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################
sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG180_NY_756_SC/outs')
sc = autoEstCont(sc)
LG180_NY_756_SC.counts = adjustCounts(sc)
LG180_NY_756_SC <- CreateSeuratObject(counts = LG180_NY_756_SC.counts, project = "LG180_NY_756_SC", min.cells = 3, min.features = 200)
rm(LG180_NY_756_SC.counts)
#vizualize QC metrics and filtering====
LG180_NY_756_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG180_NY_756_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG180_NY_756_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG180_NY_756_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG180_NY_756_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG180_NY_756_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG180_NY_756_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################
sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG24_NY_12_SC/outs')
sc = autoEstCont(sc)
LG24_NY_12_SC.counts = adjustCounts(sc)
LG24_NY_12_SC <- CreateSeuratObject(counts = LG24_NY_12_SC.counts, project = "LG24_NY_12_SC", min.cells = 3, min.features = 200)
rm(LG24_NY_12_SC.counts)
#vizualize QC metrics and filtering====
LG24_NY_12_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG24_NY_12_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG24_NY_12_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG24_NY_12_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG24_NY_12_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG24_NY_12_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG24_NY_12_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################
sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG24_NY_13_SC/outs')
sc = autoEstCont(sc)
LG24_NY_13_SC.counts = adjustCounts(sc)
LG24_NY_13_SC <- CreateSeuratObject(counts = LG24_NY_13_SC.counts, project = "LG24_NY_13_SC", min.cells = 3, min.features = 200)
rm(LG24_NY_13_SC.counts)
#vizualize QC metrics and filtering====
LG24_NY_13_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG24_NY_13_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG24_NY_13_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG24_NY_13_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG24_NY_13_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG24_NY_13_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG24_NY_13_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################
sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG24_NY_15_SC/outs')
sc = autoEstCont(sc)
LG24_NY_15_SC.counts = adjustCounts(sc)
LG24_NY_15_SC <- CreateSeuratObject(counts = LG24_NY_15_SC.counts, project = "LG24_NY_15_SC", min.cells = 3, min.features = 200)
rm(LG24_NY_15_SC.counts)
#vizualize QC metrics and filtering====
LG24_NY_15_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG24_NY_15_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG24_NY_15_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG24_NY_15_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG24_NY_15_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG24_NY_15_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG24_NY_15_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################
sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG24_NY_17_SC/outs')
sc = autoEstCont(sc)
LG24_NY_17_SC.counts = adjustCounts(sc)
LG24_NY_17_SC <- CreateSeuratObject(counts = LG24_NY_17_SC.counts, project = "LG24_NY_17_SC", min.cells = 3, min.features = 200)
rm(LG24_NY_17_SC.counts)
#vizualize QC metrics and filtering====
LG24_NY_17_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG24_NY_17_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG24_NY_17_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG24_NY_17_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG24_NY_17_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG24_NY_17_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG24_NY_17_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################
sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG24_NY_18_SC/outs')
sc = autoEstCont(sc)
LG24_NY_18_SC.counts = adjustCounts(sc)
LG24_NY_18_SC <- CreateSeuratObject(counts = LG24_NY_18_SC.counts, project = "LG24_NY_18_SC", min.cells = 3, min.features = 200)
rm(LG24_NY_18_SC.counts)
#vizualize QC metrics and filtering====
LG24_NY_18_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG24_NY_18_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG24_NY_18_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG24_NY_18_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG24_NY_18_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG24_NY_18_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG24_NY_18_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################
sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG24_NY_25_SC/outs')
sc = autoEstCont(sc)
LG24_NY_25_SC.counts = adjustCounts(sc)
LG24_NY_25_SC <- CreateSeuratObject(counts = LG24_NY_25_SC.counts, project = "LG24_NY_25_SC", min.cells = 3, min.features = 200)
rm(LG24_NY_25_SC.counts)
#vizualize QC metrics and filtering====
LG24_NY_25_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG24_NY_25_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG24_NY_25_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG24_NY_25_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG24_NY_25_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG24_NY_25_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG24_NY_25_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################
sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG24_NY_6_SC/outs')
sc = autoEstCont(sc)
LG24_NY_6_SC.counts = adjustCounts(sc)
LG24_NY_6_SC <- CreateSeuratObject(counts = LG24_NY_6_SC.counts, project = "LG24_NY_6_SC", min.cells = 3, min.features = 200)
rm(LG24_NY_6_SC.counts)
#vizualize QC metrics and filtering====
LG24_NY_6_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG24_NY_6_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG24_NY_6_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG24_NY_6_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG24_NY_6_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG24_NY_6_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG24_NY_6_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################
sc = load10X('/athena/ganlab/scratch/lif4001/LG24_TDI/cellranger/LG24_NY_7_SC/outs')
sc = autoEstCont(sc)
LG24_NY_7_SC.counts = adjustCounts(sc)
LG24_NY_7_SC <- CreateSeuratObject(counts = LG24_NY_7_SC.counts, project = "LG24_NY_7_SC", min.cells = 3, min.features = 200)
rm(LG24_NY_7_SC.counts)
#vizualize QC metrics and filtering====
LG24_NY_7_SC[["percent.mt"]] <- PercentageFeatureSet(object = LG24_NY_7_SC, pattern = "^mt-") #recognize mitochondrial transcripts
all <- LG24_NY_7_SC
#plot of correlation between number of genes detected and number of transcripts detected - you generally want this to be 1:1
pdf("LG24_NY_7_SC_FeatureScatter.pdf", width=12, height=4)
plot1 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(all, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))
dev.off()
#initial filtering step - usually you want cells with detected gene counts over 300 and mitochondrial transcripts below 1%
all <- subset(x = all, subset = nFeature_RNA > 300 & nFeature_RNA < 6000 & nCount_RNA < 35000 & percent.mt < 5)
#normalize counts=====
all <- NormalizeData(all, normalization.method = "LogNormalize", scale.factor = 10000)
all <- FindVariableFeatures(all, selection.method = "vst", nfeatures = 2000)
all <- ScaleData(object = all)
all <- RunPCA(object = all, features = rownames(x = all), verbose = FALSE)
pdf("LG24_NY_7_SC_Elbow_1.pdf", width=8, height=6)
ElbowPlot(all)
dev.off()
all <- FindNeighbors(all, dims = 1:15)
all <- FindClusters(all, resolution = 0.1)
all <- RunUMAP(all, dims = 1:15)
saveRDS(all,"LG24_NY_7_SC_QC.rds")
#Doublet finder (no ground-truth) - please reference https://github.com/chris-mcginnis-ucsf/DoubletFinder for more information on parameters====
sweep.pbmc <- paramSweep(all,PCs=1:15,sct=FALSE)
sweep.stats_pbmc <- summarizeSweep(sweep.pbmc,GT=FALSE)
bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
pdf("LG24_NY_7_SC_ggplot_pK.pdf", width=18, height=6)
ggplot(bcmvn_pbmc, aes(x=bcmvn_pbmc$pK, y=bcmvn_pbmc$BCmetric))+geom_bar(stat="identity") #look for pK at the initial peak
dev.off()
###############################################################################################

