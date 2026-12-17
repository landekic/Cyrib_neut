#=================== Set up environment ============================================
setwd("")

library(Seurat)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggpubr)

#=================== Load data ============================================
df_sort <- read.csv("FACS_data.csv") #data from sorting live, mChe+ cells

CyriB_umap <- readRDS("filename.rds") #Seurat file

#=================== Prep and confirm data ============================================
df_sort$genotype <- factor(df_sort$genotype , levels=c("wt", "ko")) #re-organizes genotype so wt is listed first
CyriB_umap$orig.ident <- factor(CyriB_umap$orig.ident , levels=c("WTni", "KOni","WTinf","KOinf"))
head(CyriB_umap@meta.data)

DefaultAssay(CyriB_umap) <- "RNA"
DimPlot(CyriB_umap, reduction = "umap", label = TRUE, repel = TRUE)

#=================== Figure 2A Workflow ====================================================================
#schematic of workflow for experiment created in Biorender.com

#=================== Figure 2B # of mCherry+ cells collected at sort =====================================================
# Box&whisker plot =======================================================================================================

as.data.frame(colnames(df_sort)) #view names of y factor
# Create a named vector for labels, using bquote for the superscript
x_labels <- c(
  "wt" = "WT",
  "ko" = bquote("Cyrib"^"mut")
)

ggplot(data = df_sort, aes(x=as.factor(condition), y=mChe_pos_sorted, fill = genotype)) +
  geom_point(size = 1, position = position_dodge(width = 0.75)) +
  geom_boxplot(alpha=0.7,outlier.color = "darkgrey",outlier.shape = 19) + 
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)),trans = "log10",labels = trans_format("log10", math_format(10^.x)),limits=c(1,80000),breaks = trans_breaks("log10", function(x) 10^x))+
  scale_fill_manual(values = c("wt" = "darkblue", "ko" = "darkorange"), labels = x_labels, name = "")+
  xlab("") +
  ylab("# of recovered mCherry+ live cells")+
  theme(axis.title.y = element_text(size = 14),
        axis.title.x = element_text(size = 14),
        axis.text.x=element_text(size=14,vjust = 0.2, color = "black"), #changes axis text size, vjust adjusts the height of labels to align
        axis.text.y=element_text(size=14, color = "black"),
        legend.position = "none",
        panel.background = element_rect(fill = "white", colour = "black")
  )

ggsave("filename", path = "save_location", width = 3.5, height = 4, dpi = 300)

#=================== Figure 2C mCherry mRNA detection ======================================================================
#Violin plot ===============================================================================================================

# Create a named vector for labels, using bquote for the superscript
x_labels <- c(
  "WTni" = "WT PBS",
  "KOni" = bquote("Cyrib"^"mut"~"PBS"),
  "WTinf" = "WT STm",
  "KOinf" = bquote("Cyrib"^"mut"~"STm")
)
#use integrated data for vizualizations (RNA is for DEG analysis)
DefaultAssay(CyriB_umap) <- "integrated"
VlnPlot(CyriB_umap, features = c("mCherry-probe"), group.by = "orig.ident", split.by = "condition")+
  xlab("") +
  labs(title = "mCherry-probe mRNA")+
  scale_x_discrete(labels = x_labels)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

ggsave("filename", width = 4, height = 4, dpi = 300, path = "save_location")

#=================== Figure 2D UMAP of full integrated data set ====================================================================
#Dimplot UMAP vizualizations================================================================================================================

library(RColorBrewer)
# Create a smooth palette without the center
Spectral_minus <- brewer.pal(11, "Spectral")
Spectral_minus <- Spectral_minus[-ceiling(length(Spectral_minus) / 2)]
Spec12 <- colorRampPalette(Spectral_minus)(12) #need 12 colours

DimPlot(CyriB_umap, reduction = "umap", cols = Spec12,label = F, repel = T, label.size = 6.5, order = c("HSPC","T cells - CD4","T cells - CD8","gdT cells","cmT cells","NKT cells","NK cells","MNP","Neutrophils","B cells - Naive","B cells","Basophils"))+
  theme(text = element_text(size = 18))#+ NoLegend()

ggsave("filename", width = 8, height = 6, dpi = 300, path = "save_location")

#=================== Figure 2E UMAP of mCherry expression =======================================================================
#FeaturePlot UMAP expression pattern ===========================================================================================

DefaultAssay(CyriB_umap) <- "integrated"
FeaturePlot(CyriB_umap, features = c("mCherry-probe"),
            max.cutoff = 0.31, min.cutoff = 0, #show every cell with detectable mCherry probe
            cols = c("lightgrey","darkblue"), reduction = "umap", pt.size = 0.7, order = TRUE) +# NoLegend()+
  theme(text = element_text(size = 18), plot.title = element_blank())

ggsave("filename", width = 7, height = 6, dpi = 300, path = "save_location")

#=================== Figure 2F Split UMAPs of mCherry expression ====================================================================
#FeaturePlot UMAP expression pattern ================================================================================================

DefaultAssay(CyriB_umap) <- "integrated"
FeaturePlot(CyriB_umap, features = c("mCherry-probe"),
            max.cutoff = 0.31, min.cutoff = 0,split.by = "orig.ident",
            cols = c("lightgrey","darkblue"), reduction = "umap", pt.size = 0.8, order = TRUE)

#lapply(p, function(x){x + labs(title = NULL) + theme(axis.text=element_text(size=16))}) #removes titles and changes axis text size for each featureplot "p"
#otherwise, crop manually
ggsave("filename", width = 15, height = 4, dpi = 300, path = "save_location")
