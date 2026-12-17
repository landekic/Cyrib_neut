###### 1 establish environment: load libraries and set working directory ######

library(Seurat)
library(dplyr)
library(tidyverse)
library(ggpubr)
setwd("")
CyriB.integrated <- readRDS("")

######################### Subsetting #########################  

CyriB.integrated@meta.data

Idents(CyriB.integrated) <- 'seurat_clusters'
DimPlot(CyriB.integrated, reduction = "umap", label = TRUE) + ggtitle("UMAP Projection")
# the order of labels matters and corresponds with clusters 0-25 in order.
new.cluster.ids <- c("Lymphocytes", "Myeloid cells", "Lymphocytes", "Myeloid cells", "Myeloid cells", "Lymphocytes", "Myeloid cells","Myeloid cells","Myeloid cells","Lymphocytes","Myeloid cells","Lymphocytes", "Lymphocytes", "Myeloid cells", "Lymphocytes", "Lymphocytes", "Myeloid cells", "Myeloid cells")
names(new.cluster.ids) <- levels(CyriB.integrated)
CyriB.lymph.mye <- RenameIdents(CyriB.integrated, new.cluster.ids)
DimPlot(CyriB.lymph.mye, reduction = "umap", label = TRUE, repel = TRUE)+ ggtitle("UMAP Projection")
ggsave("filename", width = 8, height = 6)

#### subset myeloid cells
CyriB.lymph.mye@meta.data
myeloid.subset <- subset(CyriB.lymph.mye, idents = "Myeloid cells")
DefaultAssay(myeloid.subset) <- "RNA"

######################### Clean Myeloid Cells ######################### 
#remove cells that express lymphocyte genes
head(myeloid.subset)
Zap70_pos <- GetAssayData(object = myeloid.subset, layer = "data")["Zap70",]>0
myeloid.subset$Zap70_pos <- paste(Zap70_pos)
Idents(myeloid.subset) <- "Zap70_pos"
myeloid.subset <- subset(myeloid.subset, idents = FALSE)
head(myeloid.subset)
Cd79a_pos <- GetAssayData(object = myeloid.subset, layer = "data")["Cd79a",]>0
myeloid.subset$Cd79a_pos <- paste(Cd79a_pos)
Idents(myeloid.subset) <- "Cd79a_pos"
myeloid.subset <- subset(myeloid.subset, idents = FALSE)
head(myeloid.subset)
Lck_pos <- GetAssayData(object = myeloid.subset, layer = "data")["Lck",]>0
myeloid.subset$Lck_pos <- paste(Lck_pos)
Idents(myeloid.subset) <- "Lck_pos"
myeloid.subset <- subset(myeloid.subset, idents = FALSE)
head(myeloid.subset)

#check for any key lymphocyte markers
DefaultAssay(myeloid.subset) <- "RNA"
#neutrophil precursors
FeaturePlot(myeloid.subset, features = c("Elane","Mpo","Prtn3"), 
            max.cutoff = 3, 
            cols = c("orange","cyan"), reduction = "umap")
#BM neutrophils
FeaturePlot(myeloid.subset, features = c("Cxcr2","Ly6g","Ltf"), 
            max.cutoff = 3, 
            cols = c("orange","cyan"), reduction = "umap")
#Bm monocytes
FeaturePlot(myeloid.subset, features = c("Fn1","Ccr2","F13a1"), 
            max.cutoff = 3, 
            cols = c("orange","cyan"), reduction = "umap")
FeaturePlot(myeloid.subset, features = c("Fcgr3","Isg15"), 
            max.cutoff = 3, 
            cols = c("orange","cyan"), reduction = "umap")

DefaultAssay(myeloid.subset) <- "integrated"
myeloid.subset <- ScaleData(myeloid.subset, verbose = FALSE)

# Perform linear dimensional reduction and Run non-linear dimensional reduction (UMAP)
myeloid.subset.pca <- RunPCA(myeloid.subset, npcs = 100, verbose = FALSE)

ElbowPlot(myeloid.subset.pca, ndims = 50, reduction = "pca")
ggsave("QC__mye_ElbowPlot.png", width = 8, height = 9)

DimHeatmap(myeloid.subset.pca, dims = 1:10, cells = 50, balanced = TRUE, nfeatures = 10, fast = FALSE)
ggsave("QC_PCA1-10_myeloid.png", width = 8, height = 6)
DimHeatmap(myeloid.subset.pca, dims = 11:20, cells = 50, balanced = TRUE, nfeatures = 10, fast = FALSE)
ggsave("QC_PCA11-20_myeloid.png", width = 8, height = 6)

### 9 Determine dimensionality of dataset
JackStraw.integrated<-JackStraw(myeloid.subset.pca, dims = 50)
JackStraw.integrated<- ScoreJackStraw(JackStraw.integrated, dims = 1:50)
JackStrawPlot(JackStraw.integrated, dims = 10:35) + theme(legend.text=element_text(size=8))
ggsave("filename", width = 8)

#save Seurat object
saveRDS(myeloid.subset.pca,"filename")

##########################################################################################
# Pull Info for 20 features, balanced positive/negative, for PC1
TopFeatures(object = myeloid.subset.pca[["pca"]], dim = 1, nfeatures = 10, balanced = TRUE)

# Pull info for 20 features, balanced positive/negative, for all PCs in given object
feature_list <- list()

for (i in 1:length(x = myeloid.subset.pca@reductions$pca)) {
  feature_list[[i]] <- TopFeatures(object = myeloid.subset.pca[["pca"]], dim = i, nfeatures = 20, balanced = T)
}

feature_list
write.csv(feature_list,"filename", row.names = FALSE)

###############################################################
#test different resolutions
myeloid.25dim <- RunUMAP(myeloid.subset.pca, reduction = "pca", dims = 1:25)
myeloid_umap_025res <- FindClusters(myeloid.25dim, resolution = 0.25)
DimPlot(myeloid_umap_01res, reduction = "umap", label = TRUE, repel = TRUE)+ theme(legend.text=element_text(size=10))
DimPlot(myeloid_025res, reduction = "umap", label = TRUE, repel = TRUE, split.by = "condition")+ ggtitle("0.25")+ theme(legend.text=element_text(size=10))

CyriB.myeloid <- myeloid_025res
CyriB.myeloid@meta.data
CyriB.myeloid$Cd79a_pos <- NULL
CyriB.myeloid$Zap70_pos <- NULL
CyriB.myeloid$Lck_pos <- NULL

Idents(CyriB.myeloid) <- 'sctype_classification'
DimPlot(CyriB.myeloid, reduction = "umap", label = TRUE) + ggtitle("UMAP Projection")

saveRDS(CyriB.myeloid,"filename")

#########################  15 Auto-Annotation with scType ######################### 

# Citation: Ianevski, A., Giri, A. K., & Aittokallio, T. (2022). Fully-automated and ultra-fast cell-type identification using specific marker combinations from single-cell transcriptomic data. Nature communications, 13(1), 1246. https://doi.org/10.1038/s41467-022-28803-w

# load libraries and functions
lapply(c("dplyr","Seurat","HGNChelper","openxlsx"), library, character.only = T)
# load gene set preparation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")
# load cell type annotation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")

# DB file
db_ <- "https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_full.xlsx";
tissue <- "Immune system" # e.g. Immune system,Pancreas,Liver,Eye,Kidney,Brain,Lung,Adrenal,Heart,Intestine,Muscle,Placenta,Spleen,Stomach,Thymus 

# prepare gene sets
gs_list <- gene_sets_prepare(db_, tissue)

# check Seurat object version (scRNA-seq matrix extracted differently in Seurat v4/v5)
seurat_package_v5 <- isFALSE('counts' %in% names(attributes(CyriB.myeloid[["RNA"]])));
print(sprintf("Seurat object %s is used", ifelse(seurat_package_v5, "v5", "v4")))

# extract scaled scRNA-seq matrix
scRNAseqData_scaled <- if (seurat_package_v5) as.matrix(CyriB.myeloid[["RNA"]]$scale.data) else as.matrix(CyriB.myeloid[["RNA"]]@scale.data)

# run ScType
es.max <- sctype_score(scRNAseqData = scRNAseqData_scaled, scaled = TRUE, gs = gs_list$gs_positive, gs2 = gs_list$gs_negative)

# NOTE: scRNAseqData parameter should correspond to your input scRNA-seq matrix. For raw (unscaled) count matrix set scaled = FALSE
# When using Seurat, we use "RNA" slot with 'scale.data' by default. Please change "RNA" to "SCT" for sctransform-normalized data,
# or to "integrated" for joint dataset analysis. To apply sctype with unscaled data, use e.g. pbmc[["RNA"]]$counts or pbmc[["RNA"]]@counts, with scaled set to FALSE.

# merge by cluster
cL_resutls <- do.call("rbind", lapply(unique(CyriB.myeloid@meta.data$seurat_clusters), function(cl){
  es.max.cl = sort(rowSums(es.max[ ,rownames(CyriB.myeloid@meta.data[CyriB.myeloid@meta.data$seurat_clusters==cl, ])]), decreasing = !0)
  head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl, ncells = sum(CyriB.myeloid@meta.data$seurat_clusters==cl)), 10)
}))
sctype_scores <- cL_resutls %>% group_by(cluster) %>% top_n(n = 1, wt = scores)  

# set low-confident (low ScType score) clusters to "unknown"
sctype_scores$type[as.numeric(as.character(sctype_scores$scores)) < sctype_scores$ncells/4] <- "Unknown"
print(sctype_scores[,1:3])

CyriB.myeloid@meta.data$sctype_classification = ""
for(j in unique(sctype_scores$cluster)){
  cl_type = sctype_scores[sctype_scores$cluster==j,]; 
  CyriB.myeloid@meta.data$sctype_classification[CyriB.myeloid@meta.data$seurat_clusters == j] = as.character(cl_type$type[1])
}

# view UMAP
DimPlot(CyriB.myeloid, reduction = "umap", label = TRUE, repel = TRUE, group.by = 'sctype_classification', split.by = "genotype")        
DimPlot(CyriB.myeloid, reduction = "umap", label = TRUE, repel = TRUE, group.by = 'sctype_classification')        

ggsave("filename", width = 12, height = 7)

# Visualize the cell types detected and their ranked importance by scType in cluster assignment
# load libraries
lapply(c("ggraph","igraph","tidyverse", "data.tree"), library, character.only = T)

# prepare edges
cL_resutls <- cL_resutls[order(cL_resutls$cluster),]; edges = cL_resutls; edges$type = paste0(edges$type,"_",edges$cluster); edges$cluster = paste0("cluster ", edges$cluster); edges = edges[,c("cluster", "type")]; colnames(edges) = c("from", "to"); rownames(edges) <- NULL

# prepare nodes
nodes_lvl1 <- sctype_scores[,c("cluster", "ncells")]; nodes_lvl1$cluster = paste0("cluster ", nodes_lvl1$cluster); nodes_lvl1$Colour = "#f1f1ef"; nodes_lvl1$ord = 1; nodes_lvl1$realname = nodes_lvl1$cluster; nodes_lvl1 = as.data.frame(nodes_lvl1); nodes_lvl2 = c(); 
ccolss <- c("#5f75ae","#92bbb8","#64a841","#e5486e","#de8e06","#eccf5a","#b5aa0f","#e4b680","#7ba39d","#b15928","#ffff99", "#6a3d9a","#cab2d6","#ff7f00","#fdbf6f","#e31a1c","#fb9a99","#33a02c","#b2df8a","#1f78b4","#a6cee3")
for (i in 1:length(unique(cL_resutls$cluster))){
  dt_tmp = cL_resutls[cL_resutls$cluster == unique(cL_resutls$cluster)[i], ]; nodes_lvl2 = rbind(nodes_lvl2, data.frame(cluster = paste0(dt_tmp$type,"_",dt_tmp$cluster), ncells = dt_tmp$scores, Colour = ccolss[i], ord = 2, realname = dt_tmp$type))
}
nodes <- rbind(nodes_lvl1, nodes_lvl2); nodes$ncells[nodes$ncells<1] = 1;
files_db <- openxlsx::read.xlsx(db_)[,c("cellName","shortName")]; files_db = unique(files_db); nodes = merge(nodes, files_db, all.x = T, all.y = F, by.x = "realname", by.y = "cellName", sort = F)
nodes$shortName[is.na(nodes$shortName)] = nodes$realname[is.na(nodes$shortName)]; nodes = nodes[,c("cluster", "ncells", "Colour", "ord", "shortName", "realname")]

#this for loop takes care of duplicates
for( i in unique(nodes$realname)){
  a<-subset(nodes, realname == i)
  if( length(unique(a$shortName)) > 1){
    nodes[nodes["realname"] == i,"shortName"]<-min(char(unique(a$shortName)))
  }
}
nodes<-nodes[!duplicated(nodes),]

mygraph <- graph_from_data_frame(edges, vertices=nodes)

# Make the graph
gggr <- ggraph(mygraph, layout = 'circlepack', weight=I(ncells)) + 
  geom_node_circle(aes(filter=ord==1,fill=I("#F5F5F5"), colour=I("#D3D3D3")), alpha=0.9) + geom_node_circle(aes(filter=ord==2,fill=I(Colour), colour=I("#D3D3D3")), alpha=0.9) +
  theme_void() + geom_node_text(aes(filter=ord==2, label=shortName, colour=I("#ffffff"), fill="white", repel = !1, parse = T, size = I(log(ncells,25)*1.5)))+ geom_node_label(aes(filter=ord==1,  label=shortName, colour=I("#000000"), size = I(3), fill="white", parse = T), repel = !0, segment.linetype="dotted")

DimPlot(CyriB.myeloid, reduction = "umap", label = TRUE, repel = TRUE, cols = ccolss)+ gggr
ggsave("filename", width = 24, height = 12)

saveRDS(CyriB.myeloid,"filename")
CyriB.myeloid@meta.data
Idents(CyriB.myeloid) <- "integrated_snn_res.0.25"
DimPlot(CyriB.myeloid, reduction = "umap", label = TRUE, repel = TRUE, split.by = "condition")        
ggsave("filename", width = 10, height = 8)

######################## 11 show gene expression on UMAP ######################################   

DefaultAssay(CyriB.myeloid) <- "RNA"
FeaturePlot(CyriB.myeloid, features = c("Mpo","Ly6g","Ccr2","Cxcr2"), 
            max.cutoff = 3, 
            cols = c("orange","cyan"), reduction = "umap")

FeaturePlot(CyriB.myeloid, features = c("Cxcr2", "Cd101"), 
            max.cutoff = 3, 
            cols = c("orange","cyan"), reduction = "umap",
            split.by = "condition")

Idents(CyriB.myeloid) <- 'seurat_clusters'
levels(CyriB.myeloid) <- c("0","1","2","3","4","5","6","7","8","9","10","11","12")
new.cluster.ids <- c("Neutrophils","Neutrophils","Neutrophils","Neutrophils","MNP","Neutrophils","HSPC","MNP","Basophils","DC","Neutrophils","Progenitors","Neutrophils")
names(new.cluster.ids) <- levels(CyriB.myeloid)
myeloid.annotated <- RenameIdents(CyriB.myeloid, new.cluster.ids)
DimPlot(myeloid.annotated, reduction = "umap", label = TRUE, repel = TRUE) + ggtitle("Myeloid Compartment")
tail(myeloid.annotated@meta.data, n=20)
ggsave("filename", width = 10, height = 8)
