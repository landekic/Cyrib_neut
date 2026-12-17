#=================== Set up environment ============================================================================
setwd("")
library(readr)
library(readxl)
library(tidyverse)
library(Seurat)
library(EnhancedVolcano)

#=================== Load data =======================================================================================
neut_umap <- LoadSeuratRds(file = "") #Seurat object of subset neutrophils
head(neut_umap@meta.data)

#=================== Fig4A Table of subset numbers ===================================================================
#Process data ========================================================================================================
#make a table of subsets per sample and save
table <- table(neut_umap$orig.ident, neut_umap$Identity)
write.csv(table,"save_location", row.names = TRUE)
#percentages were calculated in excel spread sheet and graphs made in Prism

#=================== Fig4B WT pathway enrichment during infection ====================================================
# read in and prep data  ============================================================================================= UP
df_totalNeu_up <- read_excel("filename", sheet = 3) #metascape file
head(df_totalNeu_up)
df_unique_totalNeu_up <- df_totalNeu_up%>% filter(str_detect(df_totalNeu_up$GroupID, "_Summary"))
head(df_unique_totalNeu_up)
top10_totalNeu_up <- df_unique_totalNeu_up%>% slice_min(n = 10, order_by = LogP)

#Column graph of top pathways  ======================================================================================= UP
ggplot(top10_totalNeu_up,aes(x=LogP, fct_reorder(Description, LogP), fill=Logq)) +
  geom_col() +scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours=c("darkblue","darkmagenta","darkorange"),limits = c(-25, 0)) +
  labs(fill = bquote(~Log[10]~ "q-value"))+
  xlab(bquote(~Log[10]~ "Pval")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16))+
  ggtitle("Pathway Enrichment", subtitle = "Infected Neutrophils")

ggsave("filename", width = 7.5, height = 3.2,dpi =300, path = "save_location")

#=================== Fig4C WT int vs ia DEG ==========================================================================
# read in data  ======================================================================================================

de_wt_ia_vs_int <- read.csv("filename") 
head(de_wt_ia_vs_int)
dim(de_wt_ia_vs_int)

#Volcano plot  ======================================================================================================= 
#highlight important genes
labels <-c("Cd14","Icam1","Cxcl10","Il1rn","Saa3","Ccrl2","Gbp5","Cxcl9","Ccl3","Mmp25","Ckap4","Cd177","Mmp8","Camp","Ltf","Serpinb1a","Olfm4")

#make custom colours for up regulated and down regulated genes
keyvals <- ifelse(
  de_wt_ia_vs_int$avg_log2FC < -1, 'darkblue', # Negative FC
  ifelse(de_wt_ia_vs_int$avg_log2FC > 1, 'darkmagenta', 'darkmagenta') # Positive FC
)
keyvals[is.na(keyvals)] <- 'grey50'
names(keyvals)[keyvals == 'darkblue'] <- 'Negative'
names(keyvals)[keyvals == 'darkmagenta'] <- 'Positive'
names(keyvals)[keyvals == 'grey50'] <- 'NS'

EnhancedVolcano(de_wt_ia_vs_int,
                lab = de_wt_ia_vs_int$gene,
                selectLab = labels,
                x = 'avg_log2FC', y = 'p_val_adj',
                title = "intNeu vs iaNeu", subtitle = "Differential expression",
                pCutoff = 0.05, FCcutoff = 1,
                colCustom = keyvals, 
                #caption = bquote("FC guidelines at +/-1; Adj.P-val > 0.05"), captionLabSize = 12,
                pointSize = 3.0,
                labSize = 4.0, drawConnectors = TRUE, widthConnectors = 0.5, colConnectors = 'black',boxedLabels = TRUE,
                legendPosition = 'none')+ coord_flip()

ggsave("filename", width = 7, height = 5,dpi =300, path = "save_location")

#=================== Fig4D WT int vs ia pathway enrichment =============================================================
# read in and prep data for iaNeu ====================================================================================== Down
df_WT_int_ia_d <- read_excel("filename", sheet = 2) #metascape file
df_WT_int_ia_d_unique <- df_WT_int_ia_d%>% filter(str_detect(df_WT_int_ia_d$GroupID, "_Summary"))
head(df_WT_int_ia_d_unique)
top_WT_int_ia_down <- df_WT_int_ia_d_unique%>% slice_min(n = 5, order_by = LogP)

#Column plot  =========================================================================================================
ggplot(top_WT_int_ia_down,aes(x=LogP, fct_reorder(Description, LogP), fill=Logq)) +
  geom_col() +scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours=c("darkblue","darkmagenta","darkorange"),limits = c(-10, 0)) +
  labs(fill = bquote(~Log[10]~ "q-value"))+
  xlab(bquote(~Log[10]~ "Pval")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16))+
  ggtitle("iaNeu Pathway Enrichment")
ggsave("filename", width = 7.5, height = 2.5)

#read in and prep data for intNeu  ======================================================================================= UP
df_WT_int_ia <- read_excel("filename", sheet = 2) #metascape file
head(df_WT_int_ia)
df_WT_int_ia_unique <- df_WT_int_ia%>% filter(str_detect(df_WT_int_ia$GroupID, "_Summary"))
head(df_WT_int_ia_unique)
top_WT_int_ia_up <- df_WT_int_ia_unique%>% slice_min(n = 5, order_by = LogP)

#Column plot  =============================================================================================================
ggplot(top_WT_int_ia_up,aes(x=LogP, fct_reorder(Description, LogP), fill=Logq)) +
  geom_col() +scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours=c("darkblue","darkmagenta","darkorange"),limits = c(-3, 0)) +
  labs(fill = bquote(~Log[10]~ "q-value"))+
  xlab(bquote(~Log[10]~ "Pval")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16))+
  ggtitle("intNeu Pathway Enrichment")

ggsave("filename", width = 7.5, height = 2.5)

#=================== Fig4E&F WT int vs ia genes of interest ================================================================
#Prep Seurat file and gene list (manual curation) ========================================================================
DefaultAssay(neut_umap) <- "RNA"
head(neut_umap@meta.data)
Idents(neut_umap) <- "Identity"
levels(neut_umap)
Reactome_neut_degran <- c("Mmp25","Ckap4","Cd177","Mmp8","Camp","Ltf","Serpinb1a","Olfm4")
GOBP_inflam_res <- c("Cd14","Icam1","Cxcl10","Il1rn","Saa3","Ccrl2","Gbp5","Cxcl9","Ccl3")

#Dotplot for degranulation genes ==========================================================================================
DotPlot(neut_umap, features = Reactome_neut_degran, group.by = "Identity", idents = c("iaNeu","intNeu"),
        cols = c("darkblue","darkorange")) +ylab(NULL)+xlab(NULL)+ 
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"),limits = c(-1, 1), breaks = c(-1,0,1))+
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        axis.title.y.left = element_text(size = 16)) + 
  scale_x_discrete(guide = guide_axis(angle = 45)) + scale_size(range = c(0, 10))#+coord_flip()

ggsave("filename", width = 6, height = 3.8,dpi =300, path = "save_location")

#Dotplot for inflammation genes ===========================================================================================
DotPlot(neut_umap, features = GOBP_inflam_res, group.by = "Identity", idents = c("iaNeu","intNeu"),
        cols = c("darkblue","darkorange")) +
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"),limits = c(-1, 1), breaks = c(-1,0,1))+
  ylab(NULL)+ xlab(NULL)+
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        axis.title.y.left = element_text(size = 16)) + 
  scale_x_discrete(guide = guide_axis(angle = 45)) + scale_size(range = c(0, 10))#+coord_flip()

ggsave("filename", width = 6.5, height = 3.8,dpi =300, path = "save_location")

