#=================== Set up environment ======================================================================
setwd("")
library(readr)
library(readxl)
library(tidyverse)
library(Seurat)
library(ggvenn)
library(EnhancedVolcano)

#Load data ====================================================================================================
neut_umap <- LoadSeuratRds(file = "") #Seurat object of subset neutrophils

#=================== Fig5A DEG of caNeu compared to spNeu ================================================================
#Load data ===============================================================================================================
de_caN_sp <- read.csv("")

#Volcano plot for caNeu DEG ==============================================================================================
#highlight important genes
labels <- c("Ccl6","Cd244a","Cd101","Fosb","Cd93","Carns1","Thbd","Ptgs2","Rab11fip4","Saa2","Nos2","Cxcl10","Il1a","Gbp2","Irak3","Cyfip1","Mmp8","Ras","Tlr1","Tnf","Sod2","Nod1","Nfkbib")

#make custom colours for up regulated and down regulated genes
keyvals <- ifelse(
  de_caN_sp$avg_log2FC < -1, 'darkblue', # Negative FC
  ifelse(de_caN_sp$avg_log2FC > 1, 'darkmagenta', 'darkmagenta') # Positive FC
)
keyvals[is.na(keyvals)] <- 'grey50'
names(keyvals)[keyvals == 'darkblue'] <- 'Negative'
names(keyvals)[keyvals == 'darkmagenta'] <- 'Positive'
names(keyvals)[keyvals == 'grey50'] <- 'NS'

EnhancedVolcano(de_caN_sp,
                lab = de_caN_sp$gene,
                selectLab = labels,
                x = 'avg_log2FC',
                y = 'p_val_adj',
                title = bquote(~Cyrib^mut ~ "caNeu vs WT spNeu"), subtitle = "Differential expression",
                pCutoff = 0.05, FCcutoff = 1,
                colCustom = keyvals, 
                #caption = bquote("FC guidelines at +/-1; Adj.P-val > 0.05"), captionLabSize = 12,
                pointSize = 3.0,
                labSize = 4.0, drawConnectors = TRUE, widthConnectors = 0.5, colConnectors = 'black',boxedLabels = TRUE,
                legendPosition = 'none')+ coord_flip()

ggsave("filename", width = 7, height = 4, dpi =300, path = "save_location")

#=================== Fig5B caNeu pathway enrichment vs NI spNeu =========================================================================================
# read in and prep data  =============================================================================================================================== UP
df_caN_vs_sp <- read_excel("filename", sheet = 2) #metascape file
head(df_caN_vs_sp)
df_unique_caN_vs_sp <- df_caN_vs_sp%>% filter(str_detect(df_caN_vs_sp$GroupID, "_Summary"))
head(df_unique_caN_vs_sp)

#take top smallest P values
top10_caN_sp <- df_unique_caN_vs_sp%>% slice_min(n = 10, order_by = LogP)

#Column graph for enriched pathways in infected caNeu ================================================================================================================= UP
ggplot(top10_caN_sp,aes(x=LogP, fct_reorder(Description, LogP), fill=Logq)) +
  geom_col() +scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours=c("darkblue","darkmagenta","darkorange"),limits = c(-25, 0)) +
  labs(fill = bquote(~Log[10]~ "q-value"))+
  xlab(bquote(~Log[10]~ "Pval")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16))+
  ggtitle("caNeu Pathway Enrichment")

ggsave("filename", width = 8, height = 4, dpi =300, path = "save_location")

#=================== Fig5C Comparison of DEG and pathway overlap bw iaNeu and caNeu ===========================================================================
# read in and prep data for DEG ================================================================================================================================

DE_WT_Sp_ia<- read.csv("filename")
dim(DE_WT_Sp_ia) 

DE_KO_ca <- read.csv("filename")
dim(DE_KO_ca)

DE_WT_Sp_ia <- DE_WT_Sp_ia %>% filter(-2 > avg_log2FC | avg_log2FC > 2)
DE_KO_ca <- DE_KO_ca %>% filter(-2 > avg_log2FC | avg_log2FC > 2)
dim(DE_WT_Sp_ia)
dim(DE_KO_ca)

set1 <- DE_WT_Sp_ia$gene
set2 <- DE_KO_ca$gene

#Venn diagram for DEG ================================================================================================================
venn_DEG_data <- list("iaNeu" = set1, "caNeu" = set2)
ggvenn(venn_DEG_data,
  fill_color = c("darkorange", "darkblue"),
  stroke_size = 0.5,
  set_name_size = 7, text_size = 9,
  auto_scale = T,
  digits = 0, show_percentage = F) + 
  ggtitle("Shared DEG", subtitle = "2< Log2FC < -2" )+
  theme(plot.title = element_text(size = 20, hjust = 0.5),plot.subtitle = element_text(size = 16,hjust = 0.5))

ggsave("filename", width = 8, height = 5, dpi =300, path = "save_location")

# read in and prep data for pathways ================================================================================================

DE_WT_Sp_ia <- read_excel("filename", sheet = 2)
DE_KO_caN <- read_excel("filename", sheet = 2)

DE_WT_Sp_ia_sig <- DE_WT_Sp_ia %>% filter(Logq < -0.13)
DE_KO_caN_sig <- DE_KO_caN %>% filter(Logq < -0.13)

set1 <- DE_WT_Sp_ia_sig$Term
set2 <- DE_KO_caN_sig$Term

#Venn diagram for pathways ===========================================================================================================
venn_data <- list("iaNeu" = set1, "caNeu" = set2)

ggvenn(venn_data,
  fill_color = c("darkblue", "darkorange","darkmagenta"),
  stroke_size = 0.5,
  set_name_size = 8, text_size = 9,
  digits = 0,
  auto_scale = T, show_percentage = F) + 
  ggtitle("Shared Enriched Pathways", subtitle = "(Metascape)")+
  theme(plot.title = element_text(size = 20, hjust = 0.5),plot.subtitle = element_text(size = 16,hjust = 0.5))

ggsave("filename", width = 8, height = 5, dpi =300, path = "save_location")

#=================== Fig5D DEG of comparison bw caNeu and iaNeu =====================================================================
#read in data =======================================================================================================================
de_caN_wtia <- read.csv("filename")

#Volcano plot =======================================================================================================================

#highlight important genes
labels <-c("Atp6v0c","Ccl4","Il1a","Ccl3","Tnfrsf1b","Rab27a","Cstb","Cstz","Isg15","Cyld","Slc11a1","Slpi","Cd68","Il12a","Ifit3b","Cxcl10","Ifit2","Ifit3","Pglyrp1","Ifit1","Mgam","Retnlg","Cstb","Csf3")

#make custom colours for up regulated and down regulated genes
keyvals <- ifelse(
  de_caN_wtia$avg_log2FC < -1, 'darkblue', # Negative FC
  ifelse(de_caN_wtia$avg_log2FC > 1, 'darkmagenta', 'darkmagenta') # Positive FC
)
keyvals[is.na(keyvals)] <- 'grey50'
names(keyvals)[keyvals == 'darkblue'] <- 'Negative'
names(keyvals)[keyvals == 'darkmagenta'] <- 'Positive'
names(keyvals)[keyvals == 'grey50'] <- 'NS'

EnhancedVolcano(de_caN_wtia,
                lab = de_caN_wtia$gene,
                selectLab = labels,
                x = 'avg_log2FC',
                y = 'p_val_adj',
                title = bquote(~Cyrib^mut ~ "caNeu vs WT iaNeu"), subtitle = "Differential expression",
                pCutoff = 0.05, FCcutoff = 1,
                colCustom = keyvals, 
                #caption = bquote("FC guidelines at +/-1; Adj.P-val > 0.05"), captionLabSize = 12,
                pointSize = 3.0,
                labSize = 4.0, drawConnectors = TRUE, widthConnectors = 0.5, colConnectors = 'black',boxedLabels = TRUE,
                legendPosition = 'none')+ coord_flip()

ggsave("filename", width = 7, height = 4, dpi =300, path = "save_location")

#=================== Fig5E Pathway enrichment for caNeu vs iaNeu DEG =========================================================
# read in data for UP in caNeu ============================================================================================== UP
de_caN_wtia_top_path <- read_excel("filename", sheet = 2) #metascape file
head(de_caN_wtia_top_path)
de_caN_wtia_top_path <- de_caN_wtia_top_path%>% filter(str_detect(de_caN_wtia_top_path$GroupID, "_Summary"))
head(de_caN_wtia_top_path)
top_paths <- de_caN_wtia_top_path%>% slice_min(n = 7, order_by = LogP)
head(top_paths)

#Column plot ================================================================================================================= UP

ggplot(top_paths,aes(x=LogP, fct_reorder(Description, LogP), fill=Logq)) +
  geom_col() +scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours=c("darkblue","darkmagenta","darkorange"),limits = c(-10, 0)) +
  labs(fill = bquote(~Log[10]~ "q-value"))+
  xlab(bquote(~Log[10]~ "Pval")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16))+
  ggtitle("Pathway Enrichment of DEG higher in caNeu")

ggsave("filename", width = 8, height = 3, dpi=300)

#read in data for DOWN in caNeu ============================================================================================== DOWN
de_caN_wtia_bottom_path <- read_excel("filename", sheet = 2)
head(de_caN_wtia_bottom_path)
de_caN_wtia_bottom_path <- de_caN_wtia_bottom_path%>% filter(str_detect(de_caN_wtia_bottom_path$GroupID, "_Summary"))
head(de_caN_wtia_bottom_path)
bottom_paths <- de_caN_wtia_bottom_path%>% slice_min(n = 7, order_by = LogP)
head(bottom_paths)

#Column plot ================================================================================================================ DOWN
ggplot(bottom_paths,aes(x=LogP, fct_reorder(Description, LogP), fill=Logq)) +
  geom_col() +scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours=c("darkblue","darkmagenta","darkorange"),limits = c(-11, 0)) +
  labs(fill = bquote(~Log[10]~ "q-value"))+
  xlab(bquote(~Log[10]~ "Pval")) +
  ylab(NULL) +  
  theme(plot.title = element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16))+
  ggtitle("Pathway Enrichment of DEG lower in caNeu")

ggsave("filename", width = 8.5, height = 3, dpi=300)

#=================== Fig5F Degranulation genes =========================================================
#Prep Seurat file and gene list (manual curation) ========================================================================
DefaultAssay(neut_umap) <- "RNA"
Idents(neut_umap) <- "Identity"
levels(neut_umap)
neut_umap$Identity <- factor(neut_umap$Identity, levels=c("spNeu","iaNeu","caNeu","intNeu","immNeu","preNeu"))
neut_umap_degran_path <- c("Atp6v0c","Cd68","Cstb","Ctsb","Fth1","Lcn2","Slc11a1","Psap","Slpi","Tnfrsf1b","Bri3","Ctsz","Pycard","Fuca2","Atp6ap2","Gpr84","Serpina3f","Creg1")
neut_degran_bottom_path <- c("Cnn2","Mapk14","Gyg","Cxcr2","Rab27a","S100a11","Dgat1","Mgam","Pglyrp1","Snap29","Fgl2","Atp11a","Arhgap45","Bin2","Cmtm6","Cd177","Lrg1")

#Dotplot for upper degranulation genes ==========================================================================================
DotPlot(neut_umap, features = neut_umap_degran_path, group.by = "Identity", idents = c("spNeu","iaNeu","caNeu"),
        cols = c("darkblue","darkorange")) +
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"), breaks = c(-1,0,1))+ylab(NULL)+xlab(NULL)+ 
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12),
        axis.title.x = element_text(size = 14),
        axis.title.y.left = element_text(size = 14)) + 
  scale_x_discrete(guide = guide_axis(angle = 45)) + scale_size(range = c(0, 8))#+coord_flip()

ggsave("filename", width = 8.5, height = 4,dpi = 300, path = "save_location")

#Dotplot for bottom degranulation genes ==========================================================================================
DotPlot(neut_umap, features = neut_degran_bottom_path, group.by = "Identity", idents = c("spNeu","iaNeu","caNeu"),
        cols = c("darkblue","darkorange")) + 
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"), breaks = c(-1,0,1))+ylab(NULL)+xlab(NULL)+ 
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12),
        axis.title.x = element_text(size = 14),
        axis.title.y.left = element_text(size = 14)) + 
  scale_x_discrete(guide = guide_axis(angle = 45)) + scale_size(range = c(0, 8))+NoLegend()#+coord_flip()

ggsave("filename", width = 7, height = 3.5,dpi = 300, path = "save_location")

#=================== Fig5G OxPos genes =============================================================================================
#Prep gene list (manual curation) ==================================================================================================
oxphos_path <- c("Atp6v1b2","Atp6v0c","Cox17","mt-Atp6","mt-Atp8","mt-Co2","mt-Co3")

#Dotplot for bottom OxPhos genes ============================================================================================
DotPlot(neut_umap, features = oxphos_path, group.by = "Identity", idents = c("spNeu","iaNeu","caNeu"),
        cols = c("darkblue","darkorange")) + 
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"), breaks = c(-1,0,1))+ylab(NULL)+xlab(NULL)+ 
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12),
        axis.title.x = element_text(size = 14),
        axis.title.y.left = element_text(size = 14)) + 
  scale_x_discrete(guide = guide_axis(angle = 45)) + scale_size(range = c(0, 8))+NoLegend()#+coord_flip()

ggsave("filename", width = 3.5, height = 3,dpi = 300, path = "save_location")

#=================== Fig5H migration genes =========================================================================================
#Prep gene list (manual curation) ==================================================================================================
migration <- c("Ccl3","Ccl4","Cxcl2","Cxcl10","Itgb7","Cd177","Bin2","Prex1","Jaml","Cxcr2")

#Dotplot for migration genes ======================================================================================================
DotPlot(neut_umap, features = migration, group.by = "Identity", idents = c("spNeu","iaNeu","caNeu"),
        cols = c("darkblue","darkorange")) + 
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"), breaks = c(-1,0,1))+ylab(NULL)+xlab(NULL)+ 
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12),
        axis.title.x = element_text(size = 14),
        axis.title.y.left = element_text(size = 14)) + 
  scale_x_discrete(guide = guide_axis(angle = 45)) + scale_size(range = c(0, 8))+NoLegend()#+coord_flip()

ggsave("filename", width = 4.5, height = 3,dpi = 300, path = "save_location")

#=================== Fig5I neg reg of inflam genes ==================================================================================
#Prep gene list (manual curation) ==================================================================================================
neg_reg <- c("Ddx58","Ifih1","Gbp2b","Gbp2","Stat2","Isg15","Trafd1","Tspo","Tgtp2","Cyld","Zbtb7b","Pglyrp1","Tnfaip8l2","Nlrp12","Cnn2","Rara","Fgl2","Mapk14","Ulk1","Anxa1")

#Dotplot for neg reg of inflam genes ============================================================================================
DotPlot(neut_umap, features = neg_reg, group.by = "Identity", idents = c("spNeu","iaNeu","caNeu"),
        cols = c("darkblue","darkorange")) + 
  scale_color_gradientn(colors = c("darkblue","lightgrey","darkorange"), breaks = c(-1,0,1))+ylab(NULL)+xlab(NULL)+ 
  theme(axis.text = element_text(size = 18, face = "italic"),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12),
        axis.title.x = element_text(size = 14),
        axis.title.y.left = element_text(size = 14)) + 
  scale_x_discrete(guide = guide_axis(angle = 45)) + scale_size(range = c(0, 8))+NoLegend()#+coord_flip()
ggsave("filename", width = 7.5, height = 3, dpi = 300, path = "save_location")