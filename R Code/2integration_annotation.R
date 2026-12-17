###Based on T.brucei.Neutrophils - CREATED BY HIEN PHAM - EMAIL: ptthien3108@gmail.com
### editted with reference to https://satijalab.org/seurat/articles/integration_introduction
### https://biostatsquid.com/doubletfinder-tutorial/, 
### and https://hbctraining.github.io/scRNA-seq_online/lessons/08_SC_clustering_quality_control.html

###### 1 establish environment: load libraries and set working directory ######

library(Seurat)
library(dplyr)
library(tidyverse)
library(ggpubr)
setwd("")

###### 2 load in data and confirm ######

#load files 
#In Seurat order of integration does not matter as each layer is treated independently during integration i.e. A>B>C>D = ABC > D
all.umap_dblt <- readRDS("") #batch 1
all.dblt1 <- all.umap_dblt
all.dblt1@meta.data
top10 <- head(VariableFeatures(all.dblt1), 10)
print(top10)

all.umap_dblt2 <- readRDS("") #batch 2
all.dblt2 <- all.umap_dblt2
all.dblt2@meta.data
top10 <- head(VariableFeatures(all.dblt2), 10)
print(top10)
all.dblt1
all.dblt2
DefaultAssay(all.dblt1) <- "RNA"
DefaultAssay(all.dblt2) <- "RNA"

###### 3 Preprocess and Integration ######

all.dblt1[["RNA"]] <- JoinLayers(all.dblt1[["RNA"]])
all.dblt2[["RNA"]] <- JoinLayers(all.dblt2[["RNA"]])
# Create list of 2 data sets:
CyriB.list <- list(all.dblt1,all.dblt2)

# Normalize and identify variable features for each dataset independently
# for details on selection.method, see https://satijalab.org/seurat/reference/findvariablefeatures
# lapply lets you apply the functions to each dataset in the list
CyriB.norm <- lapply(X = CyriB.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

# Select features that are repeatedly variable across datasets for integration 
# run PCA on each dataset using these features
features <- SelectIntegrationFeatures(object.list = CyriB.norm)
CyriB.scaled <- lapply(X = CyriB.norm, FUN = function(x) {
  x <- ScaleData(x, features = features, verbose = FALSE)
  x <- RunPCA(x, features = features, verbose = FALSE)
})
CyriB.scaled

# first find anchors between the data sets based on the variable features identified
CyriB.anchors <- FindIntegrationAnchors(object.list = CyriB.scaled, 
                                        anchor.features = features, reduction = "rpca")

# Create a list of common genes to keep fyi
to_integrate <- lapply(CyriB.scaled, rownames)
to_integrate

# Integrate data, keep full geneset, and create an 'integrated' data assay
CyriB.integrated <- IntegrateData(anchorset = CyriB.anchors)
CyriB.integrated

# join layers
CyriB.integrated[["RNA"]] <- JoinLayers(CyriB.integrated[["RNA"]])
CyriB.integrated

saveRDS(CyriB.integrated,"")

# check post integration, scaling and pcr results should be the same
DefaultAssay(CyriB.integrated) <- "integrated"
CyriB.integrated.scaled <- ScaleData(CyriB.integrated, verbose = FALSE)
### 8 linear dimensional reduction (PCR), (takes time ~5min)
CyriB.pca <- RunPCA(CyriB.integrated.scaled, npcs = 100, verbose = FALSE)
DimHeatmap(CyriB.pca, dims = 1:10, cells = 50, balanced = TRUE, nfeatures = 10, fast = FALSE)
ggsave("filename", width = 8, height = 6)
DimHeatmap(CyriB.pca, dims = 11:20, cells = 50, balanced = TRUE, nfeatures = 10, fast = FALSE)
ggsave("filename", width = 8, height = 6)

###### 4 Determine dimensionality of dataset ###### 

ElbowPlot(CyriB.pca, ndims = 50, reduction = "pca")
ggsave("filename", width = 8, height = 9)

### 9 Determine dimensionality of dataset
# JackStraw protocol takes ~30min min
# identifies variables that are significantly associated with PCs 
# results in a p-value for each gene's association with each principal component
# these p-values help improve clustering
JackStraw.integrated<-JackStraw(CyriB.pca, dims = 50)
# Identify significant p-values via ScoreJackStraw: sig PCs should show a p-value distribution that is strongly skewed to the left compared to the null distribution
# p-value for each PC is based on a proportion test comparing the number of features with a p-value 
# below a particular threshold (score.thresh), compared with the proportion of features expected under a uniform distribution of p-values.
JackStraw.integrated<- ScoreJackStraw(JackStraw.integrated, dims = 1:50)
# Significant PCs should show a p-value distribution (black curve) that is strongly skewed to the left compared to the null distribution (dashed line) 
JackStrawPlot(JackStraw.integrated, dims = 10:35) + theme(legend.text=element_text(size=8))
ggsave("filename", width = 8)

# Pull Info for 20 features, balanced positive/negative, for PC1
TopFeatures(object = CyriB.pca[["pca"]], dim = 1, nfeatures = 10, balanced = TRUE)

# Pull info for 20 features, balanced positive/negative, for all PCs in given object
feature_list <- list()

for (i in 1:length(x = CyriB.pca@reductions$pca)) {
  feature_list[[i]] <- TopFeatures(object = CyriB.pca[["pca"]], dim = i, nfeatures = 20, balanced = T)
}

feature_list
write.csv(feature_list,"filename", row.names = FALSE)


############ 5 Generate UMAP and cluster data ############  
#try multiple resolutions to find the best solution for your dataset
CyriB.umap36 <- RunUMAP(CyriB.pca, reduction = "pca", dims = 1:36)
CyriB.umap36 <- FindNeighbors(CyriB.umap36, reduction = "pca", dims = 1:36)
CyriB.umap36 <- FindClusters(CyriB.umap36, resolution = 0.25)
CyriB.umap <- CyriB.umap36
DimPlot(CyriB.umap36, reduction = "umap", label = TRUE) + theme(legend.text=element_text(size=10))

CyriB.umap@meta.data

#save Seurat object 
saveRDS(CyriB.umap,"filename")

############ 6 explore gene expression on UMAP ############

DefaultAssay(CyriB.umap) <- "RNA"
FeaturePlot(CyriB.umap, features = c("Mmp9","Ltf","Mpo"), 
            split.by = "genotype",
            max.cutoff = 3, 
            cols = c("orange","cyan"), reduction = "umap")

# visualize gene expression in a violin plot
# Create a named vector for labels, using bquote for the superscript
head(CyriB.umap@meta.data)
CyriB.umap$orig.ident <- factor(CyriB.umap$orig.ident , levels=c("WTni", "KOni","WTinf","KOinf"))

x_labels <- c(
  "WTni" = "WT PBS",
  "KOni" = bquote("Cyrib"^"mut"~"PBS"),
  "WTinf" = "WT STm",
  "KOinf" = bquote("Cyrib"^"mut"~"STm")
)

VlnPlot(CyriB.umap, features = c("mCherry-probe"), group.by = "orig.ident", split.by = "condition")+
  xlab(" ") +
  scale_x_discrete(labels = x_labels)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

ggsave("filename", width = 4, height = 4, dpi = 300)

# List of known celltype markers
markers <- list()
markers[["MKC and Ery"]] <- c("Cd34", "Hba-a2","Gata1","Flt3")
markers[["Myeloid"]] <- c("Cd33","Lyz2","Itgam")
markers[["CD14+ monocytes"]] <- c("Cd14", "Ccr2","Fn1","Tifab","Ctsc")
markers[["Macrophages"]] <- c("Itgam", "Adgre1")
markers[["Conventional dendritic"]] <- c("Fcer1a", "Cst3","Flt3")
markers[["Plasmacytoid dendritic"]] <- c("Il3ra", "Gzmb", "Itm2c")
markers[["Neutrophils"]] <- c("Ly6g","Cxcr2")
markers[["B cells"]] <- c("Cd79a","Ms4a1","Cd19","Pax5")
markers[["T/NK lineage"]] <- c("Cd7")
markers[["T cells"]] <- c("Cd3d","Ccr7","Cd4","Cd8a","Trac")
markers[["NK cells"]] <- c("Klrg1", "Nkg7")
markers[["GMP/NeuP"]] <- c("Cebpa","Cebpd","Cebpe","Cebpb","Mmp9","Ltf","Mpo","Irf8")
#Mmp9 = tertiary granules
#Mpo = primary granules
#Ltf = secondary granules
#Cebpe = required for 2nd granules
#Cebpb = up in demand-adaptive granulopoiesis

markers[["Neutrophils"]] <- c("Mpo","Lyz2","Mmp9","Ltf","Actn1","Ly6g","Cxcr2")
markers[["GMP/NeuP"]] <- c("Mpo","Elane","Azu1","Prtn3","Calr","Cfd","Ctsg","Mgst1","Prss57")
# Create dotplot based on RNA expression
DotPlot(CyriB.umap, markers, assay="RNA")
DotPlot(CyriB.umap20, markers, assay="RNA")
##########################################################################################

#########################  7 Manual Inspection of Clusters for Annotation-Informative Markers #########################  
CyriB.integrated <- CyriB.umap
Idents(CyriB.integrated) <- 'seurat_clusters'
# make sure it's using data from the RNA column not integrated column when plotting data
DefaultAssay(CyriB.integrated) <- "RNA"

#Note that gene list for AddModuleScore must be supplied in list class or coerced as part of function to list otherwise score will be created for each gene and not the gene set.
#Also note that you must add "1" to the end of whatever name you provided in AddModuleScore as this is automatically appended to the name provided in the new metadata column which stores the score.

Myeloid_gene_list <- list(c("Cd33","Lyz2","Itgam","Cd14","Irf8","Cebpa","Cebpd","Cebpe","Cebpb"))
object <- AddModuleScore(object = CyriB.integrated, features = Myeloid_gene_list, name = "Myeloid_gene_list")
FeaturePlot(object = object, features = "Myeloid_gene_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("Myeloid Cells")
ggsave("filename", width = 7, height = 6)

# T cells markers
T_list <- list(c("Cd3d","Ccr7","Cd4","Cd8a","Trac"))
object <- AddModuleScore(object = CyriB.integrated, features = T_list, name = "T_list")
FeaturePlot(object = object, features = "T_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("T Cells")
ggsave("filename", width = 7, height = 6)

# NK cell markers
NK_list <- list(c("Klrg1","Nkg7"))
object <- AddModuleScore(object = CyriB.integrated, features = NK_list, name = "NK_list")
FeaturePlot(object = object, features = "NK_list1", 
            max.cutoff = 2, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("NK Cells")
ggsave("filename", width = 7, height = 6)

# T cells Central memory include a small double-positive population, are CD44 positive.
DotPlot(CyriB.integrated, features = c("Zap70","Il7r","Cd27","Cd28","Cd44","Cd4","Cd8a"), 
        cols = c("cyan", "orange"), dot.scale = 8) + scale_x_discrete(guide = guide_axis(angle = 45))

Tcm_list <- list(c("Zap70","Il7r","Cd27","Cd28","Cd44","Cd4","Cd8a"))
object <- AddModuleScore(object = CyriB.integrated, features = Tcm_list, name = "Tcm_list")
FeaturePlot(object = object, features = "Tcm_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("Tcm Cells")
ggsave("filename", width = 7, height = 6)

# B cells markers
B_list <- list(c("Cd19","Cd79a","Cd79b","Pax5","Ly6d","Ms4a1","Irf4","Jchain"))
object <- AddModuleScore(object = CyriB.integrated, features = B_list, name = "B_list")
FeaturePlot(object = object, features = "B_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("B Cells")
ggsave("filename", width = 7, height = 6)

# Neutrophil markers
Neut_list <- list(c("Mpo","Lyz2","Mmp9","Ltf","Actn1","Lcn2","Cd33","Cxcr2"))
object <- AddModuleScore(object = CyriB.integrated, features = Neut_list, name = "Neut_list")
FeaturePlot(object = object, features = "Neut_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("Neutrophils")
ggsave("filename", width = 7, height = 6)

# Macrophages, Monocytes, Erythroid and HSPC markers
DotPlot(CyriB.integrated, features = c("Lst1","Itgam","Ccr2","Ms4a6c","Adgre1","Fcgr1","Irf8", "Cd34", "Kit","Gata1","Tal1","Gypa",
                                       "Hbb-bt","Tfrc","Itgax","Cd8a","Clec9a","Siglech","Cebpb","Cybb"), 
        cols = c("cyan", "orange"), dot.scale = 8) + scale_x_discrete(guide = guide_axis(angle = 45))

Mono_list <- list(c("Irf8","Ccr2","Fn1","Tifab","Ctsc"))
object <- AddModuleScore(object = CyriB.integrated, features = Mono_list, name = "Mono_list")
FeaturePlot(object = object, features = "Mono_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("Monocytes")
ggsave("filename", width = 7, height = 6)

Mac_list <- list(c("Adgre1",""))
object <- AddModuleScore(object = CyriB.integrated, features = Mac_list, name = "Mac_list")
FeaturePlot(object = object, features = "Mac_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("Macrophages")
ggsave("filename", width = 7, height = 6)

# DCs and pDCs markers
DC_list <- list(c("Itgax","Flt3","Clec9a"))
object <- AddModuleScore(object = CyriB.integrated, features = DC_list, name = "DC_list")
FeaturePlot(object = object, features = "DC_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("cDC")
ggsave("filename", width = 7, height = 6)

pDC_list <- list(c("Il3ra","Irf8","Siglech","Itgax","Itm2c"))
object <- AddModuleScore(object = CyriB.integrated, features = pDC_list, name = "pDC_list")
FeaturePlot(object = object, features = "pDC_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("pDC")
ggsave("filename", width = 7, height = 6)

Ery_list <- list(c("Hba-a2","Gata1","Flt3"))
object <- AddModuleScore(object = CyriB.integrated, features = Ery_list, name = "Ery_list")
FeaturePlot(object = object, features = "Ery_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("Erythrocyte and MK lineage")
ggsave("filename", width = 7, height = 6)

# ILC markers
DotPlot(CyriB.integrated, features = c("Il7r","Tcf7","Id2","Zbtb16","Prf1","Ifng","Cd4","Cd8a","Ccr7","Ctla4",
                                       "Icos","Maf","Tnfrsf18","Cd27","Gzmb","Cd160","Trib2","Car2","Ebf1",
                                       "Mki67","Cdk1","Cdc20","Pcna","Pclaf","Ube2c"), 
        cols = c("cyan", "orange"), dot.scale = 8) + scale_x_discrete(guide = guide_axis(angle = 45))

ILC_list <- list(c("Il7r","Id2","Zbtb16","Prf1","Maf"))
object <- AddModuleScore(object = CyriB.integrated, features = ILC_list, name = "ILC_list")
FeaturePlot(object = object, features = "ILC_list1", 
            max.cutoff = 2, min.cutoff = 0,
            cols = c("orange","cyan"), reduction = "umap")+ ggtitle("ILC lineage")
ggsave("filename", width = 7, height = 6)

##########################################################################################
#########################  8 Auto-Annotation with scType ######################### 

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
seurat_package_v5 <- isFALSE('counts' %in% names(attributes(CyriB.integrated[["RNA"]])));
print(sprintf("Seurat object %s is used", ifelse(seurat_package_v5, "v5", "v4")))

# extract scaled scRNA-seq matrix
scRNAseqData_scaled <- if (seurat_package_v5) as.matrix(CyriB.integrated[["RNA"]]$scale.data) else as.matrix(CyriB.integrated[["RNA"]]@scale.data)

# run ScType
es.max <- sctype_score(scRNAseqData = scRNAseqData_scaled, scaled = TRUE, gs = gs_list$gs_positive, gs2 = gs_list$gs_negative)

# NOTE: scRNAseqData parameter should correspond to your input scRNA-seq matrix. For raw (unscaled) count matrix set scaled = FALSE
# When using Seurat, we use "RNA" slot with 'scale.data' by default. Please change "RNA" to "SCT" for sctransform-normalized data,
# or to "integrated" for joint dataset analysis. To apply sctype with unscaled data, use e.g. pbmc[["RNA"]]$counts or pbmc[["RNA"]]@counts, with scaled set to FALSE.

# merge by cluster
cL_resutls <- do.call("rbind", lapply(unique(CyriB.integrated@meta.data$seurat_clusters), function(cl){
  es.max.cl = sort(rowSums(es.max[ ,rownames(CyriB.integrated@meta.data[CyriB.integrated@meta.data$seurat_clusters==cl, ])]), decreasing = !0)
  head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl, ncells = sum(CyriB.integrated@meta.data$seurat_clusters==cl)), 10)
}))
sctype_scores <- cL_resutls %>% group_by(cluster) %>% top_n(n = 1, wt = scores)  

# set low-confident (low ScType score) clusters to "unknown"
sctype_scores$type[as.numeric(as.character(sctype_scores$scores)) < sctype_scores$ncells/4] <- "Unknown"
print(sctype_scores[,1:3])

CyriB.integrated@meta.data$sctype_classification = ""
for(j in unique(sctype_scores$cluster)){
  cl_type = sctype_scores[sctype_scores$cluster==j,]; 
  CyriB.integrated@meta.data$sctype_classification[CyriB.integrated@meta.data$seurat_clusters == j] = as.character(cl_type$type[1])
}

# view UMAP
DimPlot(CyriB.integrated, reduction = "umap", label = TRUE, repel = TRUE, group.by = 'sctype_classification', split.by = "condition")        
DimPlot(CyriB.integrated, reduction = "umap", label = TRUE, repel = TRUE, group.by = 'sctype_classification')        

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

DimPlot(CyriB.integrated, reduction = "umap", label = TRUE, repel = TRUE, cols = ccolss)+ gggr
ggsave("filename", width = 40, height = 20)


######################### 9 Manually Rename UMAP clusters based on annotations #########################  
CyriB.integrated <- CyriB_umap
CyriB.integrated@meta.data
Idents(CyriB.integrated) <- 'seurat_clusters'
DimPlot(CyriB.integrated, reduction = "umap", label = TRUE) + ggtitle("UMAP Projection")
# the order of labels matters and corresponds with clusters 0-25 in order.
new.cluster.ids <- c("T cells - CD4", "Neutrophils", "T cells - CD8", "Neutrophils", "Neutrophils", "NK cells", "HSPC","MNP","MNP","B cells","Neutrophils","B cells - Naive", "cmT cells", "Basophils", "NKT cells", "gdT cells", "Neutrophils", "MNP")
#cmT cells are central memory, gdT are gamma-delta
#cluster 10 are Bcells with an antibacterial humoral response
names(new.cluster.ids) <- levels(CyriB.integrated)
CyriB.annotated <- RenameIdents(CyriB.integrated, new.cluster.ids)
DimPlot(CyriB.annotated, reduction = "umap", label = TRUE, repel = TRUE)+ ggtitle("UMAP Projection")
ggsave("filename", width = 8, height = 6)

#visualize
DimPlot(CyriB.annotated, reduction = "umap", label = TRUE, repel = TRUE, split.by = "orig.ident") + ggtitle("UMAP Projection")
ggsave("filename", width = 20, height = 6)

#save Seurat object
saveRDS(CyriB.annotated,"filename")

##########################################################################################