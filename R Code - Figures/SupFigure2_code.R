#=================== Set up environment ============================================
setwd("")
library(Seurat)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggpubr)

#=================== Load data ============================================
df_sort <- read.csv("")

CyriB_umap <- readRDS("") #Seurat Object

#=================== Prep and confirm data ============================================
df_sort$genotype <- factor(df_sort$genotype , levels=c("wt", "ko")) #re-organizes genotype so wt is listed first
CyriB_umap$orig.ident <- factor(CyriB_umap$orig.ident , levels=c("WTni", "KOni","WTinf","KOinf"))
head(CyriB_umap@meta.data)

DefaultAssay(CyriB_umap) <- "RNA"
DimPlot(CyriB_umap, reduction = "umap", label = TRUE, repel = TRUE)

#=================== SupFigure 2A Table of # of cells captured ====================================================================
#table made in excel ==============================================================================================================
#numbers are from the Cellranger websummaries

#=================== SupFigure 2B Table list of cell type specific genes =========================================================
#table made in excel =============================================================================================================

#=================== SupFigure 2C Visual of identifying gene expression ==========================================================
#Featureplots of cell-identifying genes ==========================================================================================

#Neutrophils
DefaultAssay(CyriB_umap) <- "RNA"
Neut_gene_list <- list(c("Lcn2","Ltf","Cxcr2","Ly6g","Camp","Cd101"))
object <- AddModuleScore(object = CyriB_umap, features = Neut_gene_list, name = "Neut_gene_list")
FeaturePlot(object = object, features = "Neut_gene_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("darkorange","darkblue"), reduction = "umap") + 
  labs(title = "Neutrophils")+
  theme(plot.title = element_text(size = 30),
        axis.text = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        legend.text = element_text(size = 15)
  )
ggsave("filename", width = 7, height = 6, dpi = 300, path = "")

#Monocytes
DefaultAssay(CyriB_umap) <- "RNA"
Mono_gene_list <- list(c("Ccr2","Csf1r","Ly86","Adgre1","Cd68","Fcgr1","Irf8","Lrp1","Fn1","Flt3"))
object <- AddModuleScore(object = CyriB_umap, features = Mono_gene_list, name = "Mono_gene_list")
FeaturePlot(object = object, features = "Mono_gene_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("darkorange","darkblue"), reduction = "umap") + 
  labs(title = "Mononuclear Phagocytes")+
  theme(plot.title = element_text(size = 30),
        axis.text = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        legend.text = element_text(size = 15)
  )
ggsave("filename", width = 7, height = 6, dpi = 300, path = "")

#B cells
Bcell_gene_list <- list(c("Cd79a","Cd79b","Jchain"))
object <- AddModuleScore(object = CyriB_umap, features = Bcell_gene_list, name = "Bcell_gene_list")
FeaturePlot(object = object, features = "Bcell_gene_list1", 
            max.cutoff = 3, min.cutoff = 0,
            cols = c("darkorange","darkblue"), reduction = "umap") + 
  labs(title = "B cells")+
  theme(plot.title = element_text(size = 30),
        axis.text = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        legend.text = element_text(size = 15)
  )
ggsave("filename", width = 7, height = 6, dpi = 300, path = "")

#T cells
Tcell_gene_list <- list(c("Zap70","Cd4","Cd8a","Cd3g","Cd5"))
object <- AddModuleScore(object = CyriB_umap, features = Tcell_gene_list, name = "Tcell_gene_list")
FeaturePlot(object = object, features = "Tcell_gene_list1", 
            max.cutoff = 2,
            cols = c("darkorange","darkblue"), reduction = "umap") + 
  labs(title = "T cells")+
  theme(plot.title = element_text(size = 30),
        axis.text = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        legend.text = element_text(size = 15)
  )
ggsave("filename", width = 7, height = 6, dpi = 300, path = "")

#HSPC
HSPC_gene_list <- list(c("Cd34","Kit","Mpo","Car2","Procr","Gata1","Hba-a1"))
object <- AddModuleScore(object = CyriB_umap, features = HSPC_gene_list, name = "HSPC_gene_list")
FeaturePlot(object = object, features = "HSPC_gene_list1", 
            max.cutoff = 1, min.cutoff = 0,
            cols = c("darkorange","darkblue"), reduction = "umap")+ 
  labs(title = "HSPC") +
  theme(plot.title = element_text(size = 30),
        axis.text = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        legend.text = element_text(size = 15)
  )
ggsave("filename", width = 7, height = 6, dpi = 300, path = "")

#NK cells
NK_gene_list <- list(c("Klrd1","Ncr1","Klre1","Klrc1","Trdc"))
object <- AddModuleScore(object = CyriB_umap, features = NK_gene_list, name = "NK_gene_list")
FeaturePlot(object = object, features = "NK_gene_list1", 
            max.cutoff = 2, min.cutoff = 0,
            cols = c("darkorange","darkblue"), reduction = "umap") + 
  labs(title = "NK cells") +
  theme(plot.title = element_text(size = 30),
        axis.text = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        legend.text = element_text(size = 15)
  )
ggsave("filename", width = 7, height = 6, dpi = 300, path = "")

#=================== SupFigure 2D Top 5 DEG per cluster ========================================================================
#Dotplot of DEG =================================================================================================================

#set order of clusters
CyriB_umap@active.ident <- factor(CyriB_umap@active.ident, 
                                  levels=c("HSPC",
                                           "T cells - CD4", 
                                           "T cells - CD8",
                                           "gdT cells",
                                           "cmT cells", 
                                           "NKT cells",
                                           "NK cells",
                                           "B cells - Naive",
                                           "B cells",
                                           "Basophils",
                                           "MNP",
                                           "Neutrophils"
                                  ))

top5DEG = c("Prok2","Saa2","Ly6g","Retnlg","Ltf","Ms4a8a","Mafb","Ptpro","Lrp1","Fn1",
            "Cd200r3","Fcer1a","Ms4a2","Cyp11a1","Cpa3",
            "Fcer2a","Fcmr","Scd1","Pax5","Ms4a1","Jchain","Igha","Igkc","Iglc1","Derl3",
            "Klra4","Klrb1a","Ncr1","Adamts14","Klre1",
            "Cep55","Mxd3","Troap","Pclaf","Pimreg",
            "Cd101","Cd300lb","Slc9a3r2","Cass4","Ccl6",
            "Abi3bp","Il17a","Lingo4","Tcrg-V6","Kcnk1",
            "Cd8b1","Dapl1","Klk8","Ctsw",
            "Izumo1r","Igfbp4","Trib2","Cd5","Cd8a","Cd4",
            "Sh3tc2","Rhd","Klf1","Rhag","Car1"
            ) #copy-pasted from DEG list generated by FindMarkers function

filtered_top5DEG <- unique(top5DEG) #just in case you copied duplicates
DefaultAssay(CyriB_umap) <- "RNA"
DotPlot(CyriB_umap, features = filtered_top5DEG,
        cluster.idents = FALSE,cols = c("darkorange","darkblue"), dot.scale = 6) + 
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"),limits = c(-3, 3), breaks = c(-2,0,2))+
  xlab("")+ylab("")+
  theme(axis.text = element_text(size = 18),
        legend.title = element_text(size = 16),legend.text = element_text(size = 14))+ 
  scale_x_discrete(guide = guide_axis(angle = 90)) + ggtitle("Top 5 DEG per Cell Type")

ggsave("filename", width = 18, height = 6, dpi = 300,  path = "")