### Based on T.brucei.Neutrophils - CREATED BY HIEN PHAM - EMAIL: ptthien3108@gmail.com
### edited with reference to https://satijalab.org/seurat/articles/integration_introduction, 
### https://biostatsquid.com/doubletfinder-tutorial/, 
### and https://hbctraining.github.io/scRNA-seq_online/lessons/08_SC_clustering_quality_control.html


### 1 establish environment: load libraries and set working directory
# hdf5r is required to read in h5 files
library(hdf5r)
library(Seurat)
library(dplyr)
library(tidyverse)
library(DoubletFinder)
setwd("")

### 2 load in 10X data
#for simplicity, KO always refers to Cyrib^mut samples
WTinf.data <- Read10X_h5("") #demultiplexed cell ranger output
WTni.data <- Read10X_h5("") #demultiplexed cell ranger output
KOinf.data <- Read10X_h5("") #demultiplexed cell ranger output
KOni.data <- Read10X_h5("") #demultiplexed cell ranger output

### 3 create Seurat Object of each dataset and inspect it
# min.cells: include features detected in at least 3 cells
# min.features: Include cells where at least 20 features are detected.
# "assay" corresponds to the initial input data
WTinf <- CreateSeuratObject(counts = WTinf.data, project = "CyriB", min.cells = 3, min.features = 20, assay = "RNA")
WTinf
WTni <- CreateSeuratObject(counts = WTni.data, project = "CyriB", min.cells = 3, min.features = 20, assay = "RNA")
WTni
KOni <- CreateSeuratObject(counts = KOni.data, project = "CyriB", min.cells = 3, min.features = 20, assay = "RNA")
KOni
KOinf <- CreateSeuratObject(counts = KOinf.data, project = "CyriB", min.cells = 3, min.features = 20, assay = "RNA")
KOinf

# View Seurat Object meta data to confirm data loaded well
head(WTni@meta.data,10)

### 4 Identify sample groupings of interest
# Add columns to data frame identifying the original identity of the dataset(sample), 
# the condition (non-infected vs infected), and the genotype (WT vs KO)
WTni$orig.ident= "WTni"
KOni$orig.ident= "KOni"
WTinf$orig.ident= "WTinf"
KOinf$orig.ident= "KOinf"

WTni$condition= "ni" 
KOni$condition= "ni"
WTinf$condition= "inf"
KOinf$condition= "inf"

WTni$genotype= "WT"
KOni$genotype= "KO"
WTinf$genotype= "WT"
KOinf$genotype= "KO"

head(WTinf@meta.data,10)
head(KOinf@meta.data,10)

### 5 Identify mitochondrial content of cells
# Standard pre-processing workflow, perform for all Seurat object separately
# The [[ operator can add columns to object metadata. This is a great place to stash QC stats
WTni[["percent.mt"]] <- PercentageFeatureSet(WTni, pattern = "^mt-")
KOni[["percent.mt"]] <- PercentageFeatureSet(KOni, pattern = "^mt-")
WTinf[["percent.mt"]] <- PercentageFeatureSet(WTinf, pattern = "^mt-")
KOinf[["percent.mt"]] <- PercentageFeatureSet(KOinf, pattern = "^mt-")

head(WTinf@meta.data,10)
head(KOinf@meta.data,10)

### 6 Visualize QC metrics as violin plots and scatter plots
VlnPlot(WTni, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave("filename", width = 4.8)
VlnPlot(KOni, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave("filename", width = 4.8)
VlnPlot(WTinf, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave("filename", width = 4.8)
VlnPlot(KOinf, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave("filename", width = 4.8)

plot1 <- FeatureScatter(WTni, feature1 = "nCount_RNA", feature2 = "percent.mt", pt.size =  0.5) + NoLegend()
plot2 <- FeatureScatter(WTni, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size =  0.5) + NoLegend()
plot1 + plot2
ggsave("filename", width = 11)

plot1 <- FeatureScatter(KOni, feature1 = "nCount_RNA", feature2 = "percent.mt", pt.size =  0.5) + NoLegend()
plot2 <- FeatureScatter(KOni, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size =  0.5) + NoLegend()
plot1 + plot2
ggsave("filename", width = 11)

plot1 <- FeatureScatter(WTinf, feature1 = "nCount_RNA", feature2 = "percent.mt", pt.size =  0.5) + NoLegend()
plot2 <- FeatureScatter(WTinf, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size =  0.5) + NoLegend()
plot1 + plot2
ggsave("filename", width = 11)

plot1 <- FeatureScatter(KOinf, feature1 = "nCount_RNA", feature2 = "percent.mt", pt.size =  0.5) + NoLegend()
plot2 <- FeatureScatter(KOinf, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size =  0.5) + NoLegend()
plot1 + plot2
ggsave("filename", width = 11)

### 7 filter low quality cells and exclude potential doublets
# ni: cells that have unique feature counts over 7500 or less than 50 and >5% mitochondrial counts
WTni <- subset(WTni, subset = nFeature_RNA > 50 & nFeature_RNA < 7500 & percent.mt < 5)
KOni <- subset(KOni, subset = nFeature_RNA > 50 & nFeature_RNA < 7500 & percent.mt < 5)
# inf: cells that have unique feature counts over 7500 or less than 50 and >5% mitochondrial counts
WTinf <- subset(WTinf, subset = nFeature_RNA > 50 & nFeature_RNA < 7500 & percent.mt < 5)
KOinf <- subset(KOinf, subset = nFeature_RNA > 50 & nFeature_RNA < 7500 & percent.mt < 5)

### 8 Visualize QC metrics after filtering to confirm it worked
VlnPlot(WTni, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave("filename", width = 4.8)
VlnPlot(KOni, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave("filename", width = 4.8)
VlnPlot(WTinf, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave("filename", width = 4.8)
VlnPlot(KOinf, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave("filename", width = 4.8)

plot1 <- FeatureScatter(WTni, feature1 = "nCount_RNA", feature2 = "percent.mt", pt.size =  0.5) + NoLegend()
plot2 <- FeatureScatter(WTni, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size =  0.5) + NoLegend()
plot1 + plot2
ggsave("filename", width = 11)

plot1 <- FeatureScatter(KOni, feature1 = "nCount_RNA", feature2 = "percent.mt", pt.size =  0.5) + NoLegend()
plot2 <- FeatureScatter(KOni, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size =  0.5) + NoLegend()
plot1 + plot2
ggsave("filename", width = 11)

plot1 <- FeatureScatter(WTinf, feature1 = "nCount_RNA", feature2 = "percent.mt", pt.size =  0.5) + NoLegend()
plot2 <- FeatureScatter(WTinf, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size =  0.5) + NoLegend()
plot1 + plot2
ggsave("filename", width = 11)

plot1 <- FeatureScatter(KOinf, feature1 = "nCount_RNA", feature2 = "percent.mt", pt.size =  0.5) + NoLegend()
plot2 <- FeatureScatter(KOinf, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size =  0.5) + NoLegend()
plot1 + plot2
ggsave("filename", width = 11)

### 9 Merge data sets
# Creating list of 4 data sets:
CyriB.list <- list(WTni, WTinf, KOni, KOinf)

# merge PBS and STm into one object
WT.combined = merge(CyriB.list[[1]], CyriB.list[[2]], add.cell.ids = c("PBS", "STm"))
WT.combined@meta.data
KO.combined = merge(CyriB.list[[3]], CyriB.list[[4]], add.cell.ids = c("PBS", "STm"))
KO.combined@meta.data
# merge WT and KO into one object
all.combined = merge(WT.combined, KO.combined, add.cell.ids = c("WT", "KO"))
tail(all.combined)

all.norm <- NormalizeData(all.combined)
all.norm <- FindVariableFeatures(all.norm, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(all.norm), 10)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(all.norm)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 + plot2
all.genes <- rownames(all.norm)
all.scale <- ScaleData(all.norm, features = all.genes)
all.pca <- RunPCA(all.scale, features = VariableFeatures(object = all.scale))
# Examine and visualize PCA results a few different ways
print(all.pca[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(all.pca, dims = 1:2, reduction = "pca")
DimPlot(all.pca, reduction = "pca") + NoLegend()
DimHeatmap(all.pca, dims = 4, cells = 50, balanced = TRUE)
ElbowPlot(all.pca)
all.pca <- FindNeighbors(all.pca, dims = 1:20)
all.pca <- FindClusters(all.pca, resolution = 0.5)
# Look at cluster IDs of the first 5 cells
head(Idents(all.pca), 5)
all.umap <- RunUMAP(all.pca, dims = 1:20)
DimHeatmap(all.umap, dims = 1:5, cells = 500, balanced = TRUE)
DimPlot(all.umap, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()
saveRDS(all.umap, file = "")
all.umap@meta.data

# Determine metrics to plot present in seurat_integrated@meta.data
metrics <-  c("nCount_RNA", "nFeature_RNA","percent.mt")

FeaturePlot(all.umap, 
            reduction = "umap", 
            features = metrics,
            pt.size = 0.4, 
            order = TRUE,
            min.cutoff = 'q10',
            label = TRUE)

## DoubletFinder -------------------------------
#code from https://biostatsquid.com/doubletfinder-tutorial/
# DoubletFinder should be run on a per sample basis
all.umap@meta.data$SampleID <- all.umap@meta.data$orig.ident
samp_split <- SplitObject(all.umap, split.by = "SampleID") 

# Get Doublet/Singlet IDs by DoubletFinder()
# get singlet/doublet assigned to each of the cell IDs (each element of the list is a different sample)
#this takes 20-30min
samp_split <- lapply(samp_split, run_doubletfinder_custom) 

# merge to a single dataframe
sglt_dblt_metadata <- data.frame(bind_rows(samp_split)) 
# assign cell IDs to row names to ensure match
rownames(sglt_dblt_metadata) <- sglt_dblt_metadata$row_names 
sglt_dblt_metadata$row_names <- NULL
head(sglt_dblt_metadata)
all.umap.doublets <- AddMetaData(all.umap, sglt_dblt_metadata, col.name = 'doublet_finder')
all.umap.doublets@meta.data

# Check how doublets singlets differ in QC measures per sample.
VlnPlot(all.umap.doublets, group.by = 'SampleID ', split.by = "doublet_finder",
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
        ncol = 3, pt.size = 0) + theme(legend.position = 'right')

VlnPlot(all.umap.doublets, group.by = 'seurat_clusters', split.by = "doublet_finder",
        features = c("nFeature_RNA", "nCount_RNA"), 
        ncol = 3, pt.size = 0) + theme(legend.position = 'right')

# Get doublets per sample
doublets_summary <- all.umap.doublets@meta.data %>% 
  group_by(SampleID, doublet_finder) %>% 
  summarise(total_count = n(),.groups = 'drop') %>% as.data.frame() %>% ungroup() %>%
  group_by(SampleID) %>%
  mutate(countT = sum(total_count)) %>%
  group_by(doublet_finder, .add = TRUE) %>%
  mutate(percent = paste0(round(100 * total_count/countT, 2),'%')) %>%
  dplyr::select(-countT)
doublets_summary
write.csv(doublets_summary,"filename", row.names = FALSE)

# Removing doublets ============================================================
# If all is ok subset and remove doublets
all.umap_dblt <- subset(all.umap.doublets, doublet_finder == "Singlet")
all.umap_dblt@meta.data$SampleID <- NULL
all.umap_dblt@meta.data

saveRDS(all.umap_dblt, file = "")
all.umap_dblt@meta.data


DimHeatmap(all.umap_dblt, dims = 1:5, cells = 50, balanced = TRUE)
DimPlot(all.umap_dblt, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()
DimPlot(all.umap, reduction = "umap", label = TRUE, pt.size = 0.5, split.by = "genotype") + NoLegend()

FeaturePlot(all.umap_dblt_norm, 
            reduction = "umap", 
            features = c("Itgam", "Adgre1"), 
            order = TRUE, 
            label = TRUE)

# Select the RNA counts slot to be the default assay
DefaultAssay(all.umap_dblt) <- "RNA"

f# List of known celltype markers
markers <- list()
markers[["CD14+ monocytes"]] <- c("Cd14", "Ccr2")
markers[["Macrophages"]] <- c("Itgam", "Adgre1")
markers[["Conventional dendritic"]] <- c("Fcer1a", "Cst3","Flt3")
markers[["Plasmacytoid dendritic"]] <- c("Il3ra", "Gzmb", "Itm2c")
markers[["Neutrophils"]] <- c("Ly6g","Cxcr2")
markers[["B cells"]] <- c("Cd79a","Ms4a1")
markers[["T cells"]] <- c("Cd3d","Ccr7","Cd4","Cd8a")
markers[["NK cells"]] <- c("Klrg1", "Nkg7")
markers[["MKC and Ery"]] <- c("Hbb", "Hba2","ppbp")

# Create dotplot based on RNA expression
DotPlot(all.umap_dblt_norm, markers, assay="RNA")
DotPlot(all.umap, markers, assay="RNA")

