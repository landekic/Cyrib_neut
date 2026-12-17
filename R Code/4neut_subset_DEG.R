###### 1 establish environment: load libraries and set working directory ######
library(Seurat)
library(dplyr)
library(tidyverse)
library(ggpubr)
library(DESeq2)
setwd("")

myeloid.annotated <- readRDS("")

############  Subset Neutrophils  ############

Neutrophils.subset <- subset(myeloid.annotated, idents = "Neutrophils")

DefaultAssay(Neutrophils.subset) <- "integrated"
all.genes <- rownames(Neutrophils.subset)
Neutrophils.subset <- ScaleData(Neutrophils.subset, verbose = FALSE, features = all.genes)
# Perform linear dimensional reduction and Run non-linear dimensional reduction (UMAP)
Neutrophils.subset.pca <- RunPCA(Neutrophils.subset, npcs = 100, verbose = FALSE)
ElbowPlot(Neutrophils.subset.pca, ndims = 50, reduction = "pca")

### 9 Determine dimensionality of dataset
JackStraw.integrated<-JackStraw(Neutrophils.subset.pca, dims = 50)
JackStraw.integrated<- ScoreJackStraw(JackStraw.integrated, dims = 1:50)
JackStrawPlot(JackStraw.integrated, dims = 10:35) + theme(legend.text=element_text(size=8))
ggsave("filename", width = 8)

#save Seurat object
saveRDS(Neutrophils.subset.pca,"filename")

DimHeatmap(Neutrophils.subset.pca, dims = 1:10, cells = 50, balanced = TRUE, nfeatures = 10, fast = FALSE)
ggsave("filename", width = 8, height = 6)
DimHeatmap(Neutrophils.subset.pca, dims = 11:20, cells = 50, balanced = TRUE, nfeatures = 10, fast = FALSE)
ggsave("filename", width = 8, height = 6)
neut.14dim <- RunUMAP(Neutrophils.subset.pca, reduction = "pca", dims = 1:14)
neut.14dim <- FindNeighbors(neut.17dim, reduction = "pca", dims = 1:14)
#test different resolutions
neut.14dim.umap <- FindClusters(neut.14dim, resolution = 0.1)

DimPlot(neut.14dim.umap, reduction = "umap", repel = TRUE) + ggtitle("Neutrophils")
ggsave("filename", width = 10, height = 8)
neut.umap <- neut.14dim.umap

saveRDS(neut.umap,"filename")

############  Perform Differential Expressed Genes (DEGs) test  ############
# find markers for every cluster compared to all remaining cells, report all
DefaultAssay(neut.umap) <- "RNA"
neut.norm <- NormalizeData(neut.umap)

head(neut.norm@meta.data)
neut.norm@meta.data$Identity  <- neut.norm@meta.data$seurat_clusters  

#Add new Identity as SeuratObject level
Idents(neut.norm)
head(neut.norm)
#make a table with the number of cells per subcluster
table <- table(Idents(neut.norm), neut.norm$orig.ident)
write.csv(table,"filename", row.names = TRUE)

############## organize clusters and rename them ############

DimPlot(neut.norm, reduction = "umap", label = TRUE, repel = TRUE)+ ggtitle("UMAP Projection")
new.cluster.ids <- c("4","3","0","2","5","1")
names(new.cluster.ids) <- levels(neut.norm)
neut.norm <- RenameIdents(neut.norm, new.cluster.ids)
DimPlot(neut.norm, reduction = "umap", label = TRUE, repel = TRUE)+ theme(legend.position = "none")+ggtitle("UMAP Projection")
ggsave("filename", width = 6, height = 4.5)
DimPlot(neut.norm, reduction = "umap", label = TRUE, repel = TRUE, split.by = "condition")+ theme(legend.position = "none")+ggtitle("UMAP Projection")
ggsave("filename", width = 10, height = 4.5)

neut.norm$cluster_sample <- paste(neut.norm$seurat_clusters, neut.norm$orig.ident, sep = "_")
head(neut.norm)
dim(neut.norm)
sqrt(14096)

saveRDS(neut.norm, file = "filename")

# visualize gene expression in a violin plot
neut.norm$genotype <- factor(neut.norm$genotype , levels=c("WT", "KO")) 
neut.norm$condition <- factor(neut.norm$condition , levels=c("ni", "inf")) #re-organizes condition
neut.norm$orig.ident <- factor(neut.norm$orig.ident , levels=c("WTni","KOni", "WTinf","KOinf"))
neut.norm$cluster_sample <- factor(neut.norm$cluster_sample , levels=c("0_WTni","1_WTni", "2_WTni","3_WTni","4_WTni","5_WTni","0_KOni","1_KOni", "2_KOni","3_KOni","4_KOni","5_KOni","0_WTinf","1_WTinf","2_WTinf","3_WTinf","4_WTinf","5_WTinf","0_KOinf","1_KOinf","2_KOinf","3_KOinf","4_KOinf","5_KOinf"))
Idents(neut.norm) <- "cluster_sample"
levels(neut.norm)


######################## 11 show gene expression on UMAP ######################################   

DefaultAssay(neut.norm) <- "RNA"

FeaturePlot(neut.norm, features = c("Cxcr2","Ly6g","Cxcr4","Cd101","Icam1","Ccr7","Cd86","Cd14"), 
            max.cutoff = 1, 
            cols = c("orange","cyan"), reduction = "umap"
)
FeaturePlot(neut.norm, features = c("Csf1r", "Cd16","Hmox1","Klf1"), 
            max.cutoff = 5, 
            cols = c("orange","cyan"), reduction = "umap"
)
VlnPlot(neut.norm, features = c("mCherry-probe"))

saveRDS(neut.norm, file = "filename")
####### remove cluster 4 as it is precursor cells ######
Idents(neut.norm) <- 'Identity'
idents <- c("0","1","2","3","5")
neut_subset <- subset(neut.norm, idents = idents)
levels(neut_subset)
#Add new Identity as SeuratObject level
Idents(neut.norm)
head(neut_subset)
table <- table(Idents(neut_subset), neut_subset$orig.ident)
write.csv(table,"filename", row.names = TRUE)

DefaultAssay(neut_subset) <- "integrated"
all.genes <- rownames(neut_subset)
neut_subset <- ScaleData(neut_subset, verbose = FALSE, features = all.genes)
# Perform linear dimensional reduction and Run non-linear dimensional reduction (UMAP)
neut_subset.pca <- RunPCA(neut_subset, npcs = 50, verbose = FALSE)
ElbowPlot(neut_subset.pca, ndims = 50, reduction = "pca")
#JackStraw.integrated<-JackStraw(neut_subset.pca, dims = 50)
#JackStraw.integrated<- ScoreJackStraw(JackStraw.integrated, dims = 1:50)
#JackStrawPlot(JackStraw.integrated, dims = 1:20) + theme(legend.text=element_text(size=8))
#ggsave("filename", width = 8)


#A common way for choosing k for nearest neighbours is using the square root of the number of cells = 63
DefaultAssay(neut_subset.pca) <- "integrated"
neut_subset.umap <- RunUMAP(neut_subset.pca, reduction = "pca", dims = 1:8)
neut_subset.umap
# calculate the square root of total number of cells
sqrt(15841)
# the K parameter changes the size of clusters by changing the starting nodes input into the Louvain network
neut_subset.umap <- FindNeighbors(neut_subset.umap, reduction = "pca", dims = 1:8, k.param = 126)
#test different resolutions
neut_subset.umap <- FindClusters(neut_subset.umap, resolution = c(0.25,0.5,0.75,1) )

#Visualize the UMAP of the different cluster resolutions
res <- c(0.25,0.5,0.75,1)
resolutions <- paste("integrated_snn_res.", res, sep="")

for(r in resolutions){
  print(DimPlot(neut_subset.umap, group.by = r))
}

Idents(neut_subset.umap) <- "integrated_snn_res.0.25"
DimPlot(neut_subset.umap, reduction = "umap", repel = TRUE) + ggtitle("Neutrophil Subsets")

head(neut_subset.umap@meta.data)

neut_subset.umap$cluster_sample <- paste(neut_subset.umap$integrated_snn_res.0.25, neut_subset.umap$orig.ident, sep = "_")
head(neut_subset.umap)
dim(neut_subset.umap)

#save Seurat object
saveRDS(neut_subset.umap,"filename")

################ Check overview of enriched pathways in each cluster #################
#install.packages("BiocManager") # Needed to install all Bioconductor packages
BiocManager::install("MAST")
# MAST: a flexible statistical framework for assessing transcriptional changes and characterizing heterogeneity in single-cell RNA sequencing data G Finak, A McDavid, M Yajima, J Deng, V Gersuk, AK Shalek, CK Slichter et al Genome biology 16 (1), 278
library(enrichR)
library(scClassify)
library(SingleCellExperiment)
library(Matrix)

ClusterMarkers <- FindAllMarkers(neut_subset.umap, only.pos = TRUE, test.use = "MAST")
# optional: save the cluster markers
write.csv(ClusterMarkers,"filename")

#See the top cluster markers
head(ClusterMarkers)
top2 <- ClusterMarkers %>% group_by(cluster) %>% top_n(n=2, wt =avg_log2FC)
DoHeatmap(neut_subset.umap, features = top2$gene, size = 3, angle = 90, group.by = "integrated_snn_res.0.5")

#Now we can look at the cluster markers for cluster using EnrichR to compare to reference libraries
setEnrichrSite("Enrichr") # Human genes
# list of all the databases
dbs <- listEnrichrDbs()

# to get all the databased for mouse
dbs_selection <- unique(dbs$libraryName)[grep("Mouse",unique(dbs$libraryName))]

# this will list the possible libraries
dbs_selection
# select libraries with cell types
db <- 'Azimuth_Cell_Types_2021'

#Here is a small function to run easily on each cluster and find the cell type library predictions (specific to the libraries I selected)
checkCelltypes <- function(cluster_num = 0){
  clusterX <- ClusterMarkers %>% filter(cluster == cluster_num & avg_log2FC > 0.25)
  genes <- clusterX$gene
  # the cell type libraries
  # get the results for each library
  clusterX.cell <- enrichr(genes, databases = dbs_selection)
  # visulize the results
  print(plotEnrich(clusterX.cell[[2]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value", title = 'Azimuth_Cell_Types_2021'))
  
}

#Run the function for each cluster to see if we can identify cell types
cluster0 <- checkCelltypes(cluster_num = 0)
cluster1 <- checkCelltypes(cluster_num = 1)
cluster2 <- checkCelltypes(cluster_num = 2)
cluster3 <- checkCelltypes(cluster_num = 3)
cluster4 <- checkCelltypes(cluster_num = 4)
cluster5 <- checkCelltypes(cluster_num = 5)
cluster6 <- checkCelltypes(cluster_num = 6)

# arrange into a figure
figure_dim <- ggarrange(cluster0,cluster1,cluster2,cluster3,cluster4,cluster5,
                        labels = c("cluster0","cluster1","cluster2","cluster3","cluster4","cluster5"),
                        ncol = 2, nrow = 3,
                        common.legend = TRUE, legend = "bottom")
figure_dim
ggexport(figure_dim, filename = "filename", width = 10, height = 20)

########################  Perform Differential Expressed Genes (DEGs) test comparing clusters############
#For cluster identification use FindAllMarkers as this gives the genes that distinguish one cluster from all others.

#check which identities will be compared
neut_subset.umap@meta.data
Idents(neut_subset.umap) <- "integrated_snn_res.0.25"
Idents(neut_subset.umap)
neut_subset.umap$integrated_snn_res.0.25 <- factor(neut_subset.umap$integrated_snn_res.0.25, levels=c("0","1","2","3","4","5")) 
neut_subset.umap$Identity <- neut_subset.umap$integrated_snn_res.0.25
neut.cluster_id <- FindAllMarkers(neut_subset.umap, only.pos = FALSE, group.by = "Identity", test.use = "MAST")
head(neut.cluster_id)

neut.cluster_id_filter<- subset(neut.cluster_id, subset = neut.cluster_id$p_val_adj < 0.05)
nrow(neut.cluster_id_filter)
nrow(neut.cluster_id)
neut.cluster_id_filter

write.csv(neut.cluster_id_filter,"filename", row.names = FALSE)
top20 <- neut.cluster_id_filter %>% group_by(cluster) %>% slice_max(n = 20, order_by = avg_log2FC)
write.csv(top20,"filename", row.names = FALSE)

new.cluster.ids <- c("preNeu","immNeu","intNeu","iaNeu","caNeu","spNeu")
names(new.cluster.ids) <- levels(neut_subset.umap)
neut_subset.umap <- RenameIdents(neut_subset.umap, new.cluster.ids)
DimPlot(neut_subset.umap, reduction = "umap", label = TRUE, repel = TRUE)+ggtitle("Neutrophil Subsets")
ggsave("filename", width = 6, height = 4, dpi = 300)
DimPlot(neut_subset.umap, reduction = "umap", label = F, repel = TRUE, split.by = "orig.ident", ncol = 2)
ggsave("filename", width = 6.5, height = 5, dpi = 300)

neut_subset.umap$Identity <- Idents(neut_subset.umap)
head(neut_subset.umap@meta.data)
Idents(neut_subset.umap) <- "Identity"

#save Seurat object
saveRDS(neut_subset.umap,"filename")

########### find unique differences between total neutrophil populations
# one condition vs one other
neut.markers_WT<- FindMarkers(neut_subset.umap,ident.1 = "WTni",ident.2 = "WTinf",only.pos = FALSE, test.use = "MAST",group.by="orig.ident") 
neut.markers_WT_filter <- subset(neut.markers_WT, subset = neut.markers_WT$p_val_adj < 0.05)
nrow(neut.markers_WT)
nrow(neut.markers_WT_filter)
neut.markers_WT_filter
write.csv(neut.markers_WT_filter,"filename")
DE_top20_WT <- neut.markers_WT_filter %>% slice_max(n = 20, order_by = avg_log2FC)

neut.markers_ni <- FindMarkers(neut_subset.umap,ident.1 = "WTni",ident.2 = "KOni",only.pos = FALSE, test.use = "MAST",group.by="orig.ident") 
neut.markers_ni_filter <- subset(neut.markers_ni, subset = neut.markers_ni$p_val_adj < 0.05)
nrow(neut.markers_ni)
nrow(neut.markers_ni_filter)
neut.markers_ni_filter
write.csv(neut.markers_ni_filter,"filename")
DE_top20_ni <- neut.markers_ni_filter %>% slice_max(n = 20, order_by = avg_log2FC)

neut.markers_KO<- FindMarkers(neut_subset.umap,ident.1 = "KOni",ident.2 = "KOinf",only.pos = FALSE, test.use = "MAST",group.by="orig.ident") 
neut.markers_KO_filter <- subset(neut.markers_KO, subset = neut.markers_KO$p_val_adj < 0.05)
nrow(neut.markers_KO)
nrow(neut.markers_KO_filter)
neut.markers_KOinf_filter
write.csv(neut.markers_KO_filter,"filename")
DE_top20_KO <- neut.markers_KO_filter %>% slice_max(n = 20, order_by = avg_log2FC)

neut.markers_inf<- FindMarkers(neut_subset.umap,ident.1 = "WTinf",ident.2 = "KOinf",only.pos = FALSE, test.use = "MAST",group.by="orig.ident") 
neut.markers_inf_filter <- subset(neut.markers_inf, subset = neut.markers_inf$p_val_adj < 0.05)
nrow(neut.markers_KOinf)
nrow(neut.markers_inf_filter)
neut.markers_inf_filter
write.csv(neut.markers_inf_filter,"filename")

DE_top20_inf <- neut.markers_inf_filter %>% slice_max(n = 20, order_by = avg_log2FC)
neut_subset.umap@meta.data

Idents(neut_subset.umap) <- "integrated_snn_res.0.25"
DimPlot(neut_subset.umap, reduction = "umap", repel = TRUE)+ ggtitle("Neutrophil Subsets")
DimPlot(neut_subset.umap, reduction = "umap", repel = TRUE, split.by = "orig.ident", ncol = 2)+ ggtitle("Neutrophil Subsets")


