#=================== Set up environment ============================================
setwd("")
library(Seurat)
library(dplyr)
library(tidyverse)
library(ggpubr)
library(DESeq2)
library(enrichR)
library(ggplot2)
library(RColorBrewer)
library(EnhancedVolcano)

#=================== Load data ============================================
neut_umap <- LoadSeuratRds(file = "")
head(neut_umap@meta.data)

#rename metadata for Identity to reflect new caNeu label
neut_umap$Identity <- neut_umap$integrated_snn_res.0.25
Idents(neut_umap) <- "integrated_snn_res.0.25"
new.cluster.ids <- c("preNeu","immNeu","intNeu","iaNeu","caNeu","spNeu")
names(new.cluster.ids) <- levels(neut_umap)
neut_umap <- RenameIdents(neut_umap, new.cluster.ids)
neut_umap$Identity <- Idents(neut_umap)
head(neut_umap@meta.data)

#=================== SupFig3A Gene set Expression in Neut Subset ========================================================================
#Vlnplot of gene set module expression per subclster per genotype =======================================================================

#=================== SupFig3 A-C Neu maturation =========================================================================================
#Vlnplots of Neutrophil prolif, maturation, and aging with gene sets from Xie  et al. ====================v==============================
DefaultAssay(neut_umap) <- "RNA"
DefaultLayer(object[["RNA"]]) <- 'data' #specify slot

#cell proliferation
cell_prolif <- readLines("")
neut_umap <- AddModuleScore(neut_umap, features = list(cell_prolif),ctrl.size = 5, name = "cell_prolif")
neut_umap[['cell_prolifModule']] <- CreateAssayObject(data = t(x = FetchData(object = neut_umap,vars = 'cell_prolif1')))
#warning message for layer is expected. Code still executes.
VlnPlot(object = neut_umap, features = "cell_prolif1", group.by = "Identity")+
  scale_fill_brewer(palette="BuPu") + xlab(NULL)+NoLegend()+
  theme(plot.title = element_text(size = 20),
        axis.text = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        legend.text = element_text(size = 15))+
  ggtitle("Cell Proliferation Score")
ggsave("filename", width = 4, height = 4, dpi =300, path = "")

#Neutrophil maturation
Maturation <- c("Retnlg","Ccl6","S100a6","Clec4d","Prr13","Cebpb","Slpi","S100a11","Btg1","Cxcr2","Fth1","Grina","Mmp8","Fxyd5","Msrb1","H2-D1","Anxa2","Mmp9","Ftl1","Map1lc3b","Tmcc1","Sat1","Cyp4f18","Junb","Mxd1","Stk17b","Ypel3","Selplg","Il1f9","Dusp1","Slc16a3","Ccr1","Rdh12","Clec4e","Arg2","Cd300ld","Amica1","Ctsd","Gda","Hacd4","Timp2","Fpr1","Ifi27l2a","Slc7a11","Stfa2l1","Il1b","Asprv1","Cxcl2","Gm5483","Ifitm1")
neut_umap <- AddModuleScore(neut_umap, features = list(Maturation),ctrl.size = 5,name = "Maturation") 
neut_umap[['MaturationModule']] <- CreateAssayObject(data = t(x = FetchData(object = neut_umap,vars = 'Maturation1')))
VlnPlot(object = neut_umap, features = "Maturation1", group.by = "Identity")+
  scale_fill_brewer(palette="BuPu") + xlab(NULL)+ NoLegend()+
  theme(plot.title = element_text(size = 20),
        axis.text = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        legend.text = element_text(size = 15))+
  ggtitle("Maturation Score")
ggsave("filename", width = 4, height = 4, dpi =300, path = "")

#Neutrophil aging
Aging <- c("Sell","Itgam","Itga4","Cxcr4","Cxcr2","Cd47","Cd24a","Tlr4","Icam1","Itgax")
neut_umap <- AddModuleScore(neut_umap, features = list(Aging),ctrl.size = 5, name = "Aging")
neut_umap[['AgingModule']] <- CreateAssayObject(data = t(x = FetchData(object = neut_umap,vars = 'Aging1')))
VlnPlot(object = neut_umap, features = "Aging1", group.by = "Identity")+
  scale_fill_brewer(palette="BuPu") + xlab(NULL)+NoLegend()+
  theme(plot.title = element_text(size = 20),
        axis.text = element_text(size = 15),
        axis.title.x = element_text(size = 20),
        legend.text = element_text(size = 15))+
  ggtitle("Aging Score")
ggsave("filename", width = 4, height = 4, dpi =300, path = "")

#=================== SupFig3C WT vs Cyrib spNeu DEG =============================================================================================
# find DEG  ================================================================================================================
neut.markers_ni <- FindMarkers(neut_umap,ident.1 = "SpNeu_KOni",ident.2 = "SpNeu_WTni",only.pos = FALSE, test.use = "MAST",group.by="cluster_sample") 
neut.markers_ni_filter <- subset(neut.markers_ni, subset = neut.markers_ni$p_val_adj < 0.05)
nrow(neut.markers_ni)
nrow(neut.markers_ni_filter)
head(neut.markers_ni_filter)
write.csv(neut.markers_ni_filter,"filename")

#number of DEG
head(neut.markers_ni_filter)
a<- nrow(neut.markers_ni_filter[neut.markers_ni_filter$avg_log2FC > 1, ])
b<- nrow(neut.markers_ni_filter[neut.markers_ni_filter$avg_log2FC < -1, ])
DEG <- c(a, b, a+b)
print(DEG)

# filter DEG ===================================================
DE_ni<- read.csv("")
dim(DE_ni)
DE_ni_filter <- DE_ni %>% filter(avg_log2FC > 1 | avg_log2FC < -1) %>% filter(p_val_adj < 0.05)
dim(DE_ni_filter)
de_ni <- DE_ni_filter %>% filter(pct.1 > 0.1 | pct.2 >0.1)
dim(de_ni)
de_ni$p_val <- NULL
write.csv(de_ni,"filename")
write.csv(DE_ni_filter,"filename")

#number of DEG
head(de_ni)
a<- nrow(de_ni[de_ni$avg_log2FC > 2, ])
b<- nrow(de_ni[de_ni$avg_log2FC < -2, ])
DEG <- c(a, b, a+b)
print(DEG)
de_ni[de_ni$avg_log2FC > 2, ]

#Volcano plot  ===================================================
de_ni<- read.csv("")
de_ni_filter <- de_ni %>% filter(avg_log2FC > 1 | avg_log2FC < -1) %>% filter(p_val_adj < 0.05)
de_ni_filter <- de_ni_filter %>% filter(pct.1 > 0.1 | pct.2 >0.1)
head(de_ni_filter)
de_ni <-de_ni_filter
#make custom colours for up regulated and down regulated genes
keyvals <- ifelse(
  de_ni$avg_log2FC < -1, 'darkblue', # Negative FC
  ifelse(de_ni$avg_log2FC > 1, 'darkmagenta', 'darkmagenta') # Positive FC
)
keyvals[is.na(keyvals)] <- 'grey50'
names(keyvals)[keyvals == 'darkblue'] <- 'Negative'
names(keyvals)[keyvals == 'darkmagenta'] <- 'Positive'
names(keyvals)[keyvals == 'grey50'] <- 'NS'

labels <- c("Camkk1","Dhx40","Chac1","Ngp","Camp","Fam49b")
head(de_ni)
EnhancedVolcano(de_ni,
                lab = de_ni$gene,
                #selectLab = labels,
                x = 'avg_log2FC',
                y = 'p_val_adj',
                title = bquote(~Cyrib^mut ~ "vs WT non-infected spNeu"), subtitle = "Differential expression",
                pCutoff = 0.05, FCcutoff = 1,
                colCustom = keyvals, 
                #caption = bquote("FC guidelines at +/-1; Adj.P-val > 0.05"), captionLabSize = 12,
                pointSize = 3.0,
                labSize = 4.0, drawConnectors = TRUE, widthConnectors = 0.5, colConnectors = 'black',boxedLabels = TRUE,
                legendPosition = 'none')+ coord_flip()
ggsave("filename", width = 6, height = 5, dpi = 300, path="")

#=================== SupFig3C WT vs Cyrib spNeu GSEA on DEG list =============================================================================================
#=================== Load data ============================================
df = read.csv("", header=TRUE)
df

library(gprofiler2)
converted <- gconvert(
  df$gene,
  organism = "mmusculus",
  target = "ENSG",
  mthreshold = 1,
  filter_na = FALSE
)
genes_ENSL = data.frame(converted$input, converted$target) 
genes_ENSL$gene <- genes_ENSL$converted.input
genes_ENSL$ENSEMBL <- genes_ENSL$converted.target
genes_ENSL$converted.input <- NULL
genes_ENSL$converted.target <- NULL
head(genes_ENSL)
df <- merge(df,genes_ENSL, by = "gene")
head(df)
View(df)

# sort the list in decreasing order (required for clusterProfiler)
df_sort <- df[order(df$avg_log2FC, decreasing = TRUE),]
head(df_sort)
nrow(df_sort)
df_filter <- na.omit(df_sort)

df_filter<- unique(df_filter)
nrow(df_filter)
head(df_filter)

go_enrich <- enrichGO(gene = df_filter$ENSEMBL,
                      OrgDb = "org.Mm.eg.db", 
                      keyType = 'ENSEMBL',
                      readable = T,
                      ont = "ALL",
                      pvalueCutoff = 0.05, 
                      qvalueCutoff = 0.10)
go_enrich
dotplot(go_enrich, showCategory=5)
write.csv(go_enrich,"filename")

library(dplyr)
#require(DOSE)
top10 <- go_enrich %>% filter(ONTOLOGY == "BP") %>%
  arrange(p.adjust) %>%
  head(10)

#Column plot  ===============================================================================
ggplot(top10,aes(x=Count, fct_reorder(Description, Count), fill=p.adjust)) +
  geom_col() +#scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours = c("darkorange","darkmagenta","darkblue"),limits  = c(0,0.01)) +
  labs(fill = bquote(p.adjust))+
  xlab(bquote("Count")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16))+
  ggtitle("WT vs Cyrib-mut GSEA")

ggsave("filename", width = 8, height = 4, dpi =300)

#Column plot of migration and actin specific GSEA Go terms ===================================
if (!require(readxl)) {
  install.packages("readxl")
  library(readxl)
}
file_path <- ""
gsea_migration <- read_excel(file_path, sheet = "GSEA_migration_highlighted")
head(gsea_migration)
gsea_migration$p.adjust <- as.numeric(gsea_migration$p.adjust)
class(gsea_migration$p.adjust)
top10 <- gsea_migration %>% arrange(p.adjust) %>%
  head(10)
head(top10)

ggplot(top10,aes(x=Count, fct_reorder(Description, Count), fill=p.adjust)) +
  geom_col() +#scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours = c("darkorange","darkmagenta","darkblue"),limits  = c(0,0.01)) +
  labs(fill = bquote(p.adjust))+
  xlab(bquote("Count")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16))+
  ggtitle("WT vs Cyrib-mut GSEA")
ggsave("filename", width = 8, height = 4, dpi =300, path="")

#=================== SupFig3F UMAP of mCherry expression level per genotype ===================================================
#FeaturePlot of mCherry expression per genotype ===============================================================================

FeaturePlot(neut_umap, features = c("mCherry-probe"),
            max.cutoff = 0.3, min.cutoff = 0,split.by = "orig.ident",
            cols = c("lightgrey","darkblue"), reduction = "umap", pt.size = 0.8, order = TRUE)
ggsave("filename", width = 15, height = 4, dpi = 300, path = "")
#Dimplot image is manually made from copying Fig3A

#================================================================================ Sup Figure 3-2 =============================
#=============================================================================================================================

#=================== SupFig3A Top 5 DEG of subsets ===========================================================================
#Load and prep data===========================================================================================================

clustermarkers <- read.csv("")
View(clustermarkers)
dim(clustermarkers)

#save top 5 DEG in each cluster to a variable
top5 <- clustermarkers %>% group_by(cluster) %>% slice_max(n = 5, order_by = avg_log2FC) %>% arrange(factor(cluster, levels = c('preNeu', 'immNeu', 'intNeu', 'iaNeu', 'caNeu', 'spNeu')))
top5_markers <- top5$gene
top5_markers

#set Seurat object with correct order
DefaultAssay(neut_umap) <- "RNA"
neut_umap$Identity <- factor(neut_umap$Identity, levels=c("preNeu","immNeu","intNeu","iaNeu","caNeu","spNeu"))

#Dotplots to Top 5 DEG ==========================================================================================================
DotPlot(neut_umap, features = top5$gene, group.by = "Identity", cluster.idents = FALSE, cols = c("white","darkblue")) + 
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"),limits = c(-2.2, 2.2), breaks = c(-2,0,2))+
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 16),legend.text = element_text(size = 14)) + 
  scale_size(range = c(1, 10))+
  scale_x_discrete(guide = guide_axis(angle = 45)) + 
  labs(x=NULL,y=NULL)

ggsave("filename", width = 14, height = 4.3, dpi = 300,  path = "")


#=================== SupFig3B-D Lit comparisons =================================================================================
#Load gene lists ================================================================================================================
Xie <- readLines("neut_id_genes_Xie.csv") #from Xie et al.
Pham <- readLines("neut_id_genes_Pham.csv") #from Pham et al.
Edvard <- readLines("Edvard_TF.csv") #from Edvard et al.
Edvard_p <- readLines("Edvard_phagocytosis.csv") #from Edvard et al.

#Dotplots of gene list ==============================================================================================

#SupFig3B Pham et al.
DefaultAssay(neut_umap) <- "RNA"
DotPlot(neut_umap, features = Pham, group.by = "Identity",
        cols = c("darkblue", "darkorange"))+ylab(NULL)+ xlab(NULL)+  
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"),limits = c(-2.2, 2.2), breaks = c(-2,0,2))+
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 16),legend.text = element_text(size = 14)) + 
  scale_x_discrete(guide = guide_axis(angle = 45)) + scale_size(range = c(0, 8)) +
  ggtitle("Pham et al. Gene List")
ggsave("filename", width = 10.5, height = 3.7, dpi =300, path = "")

#SupFig3C Xie et al.
DefaultAssay(neut_umap) <- "RNA"
DotPlot(neut_umap, features = Xie, group.by = "Identity",
        cols = c("darkblue","darkorange"))+ylab(NULL)+ xlab(NULL)+
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"),limits = c(-2.2, 2.2), breaks = c(-2,0,2))+
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 16),legend.text = element_text(size = 14)) + 
  scale_x_discrete(guide = guide_axis(angle = 45)) + scale_size(range = c(0, 8)) +
  ggtitle("Xie et al. Gene List")
ggsave("filename", width = 10, height = 3.7, dpi =300, path = "")

#SupFig3D Edvard et al. transcription factors
DefaultAssay(neut_umap) <- "RNA"
DotPlot(neut_umap, features = Edvard, group.by = "Identity",
        cols = c("darkblue", "darkorange")) + ggtitle("Edvard et al.")+ylab(NULL)+ xlab(NULL)+
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"),limits = c(-2.2, 2.2), breaks = c(-2,0,2))+
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 16),legend.text = element_text(size = 14)) + 
  scale_x_discrete(guide = guide_axis(angle = 45)) + 
  scale_size(range = c(3, 8))+
  scale_x_discrete(guide = guide_axis(angle = 0)) + 
  scale_y_discrete(guide = guide_axis(angle = 45))+ 
  coord_flip()
ggsave("filename", width = 5, height = 4, dpi =300, path = "")


#Edvard et al. phagocytosis
DefaultAssay(neut_umap) <- "RNA"
DotPlot(neut_umap, features = Edvard_p, group.by = "Identity",
        cols = c("darkblue", "darkorange")) + ggtitle("Edvard et al. Phagocytosis")+ylab(NULL)+ xlab(NULL)+
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"),limits = c(-2.2, 2.2), breaks = c(-2,0,2))+
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 16),legend.text = element_text(size = 14)) + 
  scale_size(range = c(3, 8))+
  scale_x_discrete(guide = guide_axis(angle = 0)) + 
  scale_y_discrete(guide = guide_axis(angle = 45))+ 
  coord_flip()
ggsave("filename", width = 5.5, height = 10, dpi =300, path = "")

#=================== SupFig3E Table of naming convention =================================================================================
#this is a manually created table done in excel
