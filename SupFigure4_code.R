#=================== Set up environment ============================================================================
library(readr)
library(readxl)
library(tidyverse)
library(Seurat)
library(EnhancedVolcano)
#devtools::install_github("yanlinlin82/ggvenn")
library(ggvenn)

# Create a named vector for labels, using bquote for the superscript
x_labels <- c(
  "wt" = "WT",
  "ko" = bquote("Cyrib"^"mut")
)

#=================== Load data =======================================================================================
neut_umap <- LoadSeuratRds(file = "")
head(neut_umap@meta.data)

#=================== SupFig4A Recovered Cells ========================================================================
#Numbers were generated for main figure and saved in excel sheet

#=================== SupFig4B Total infected Neu vs spNeu ===========================================================
#read in data =======================================================================================================
de_wt <- read.csv("")
head(de_wt)
dim(de_wt)

#Volcano plot =======================================================================================================
#highlight important genes
labels <-c("Prok2","Gbp5","Gbp8","Cxcl10","Saa3","Gbp4","Gbp6","Gbp3","Cd101","Egr1","Akt1","Cebpd",
           "Thbd","Slc43a2","Itgax","Cd93","Atf3","Ptgs2","Ccl6","Itga4","Rhob","Myadm","Cxcr4")

#make custom colours for up regulated and down regulated genes
keyvals <- ifelse(
  de_wt$avg_log2FC < -1, 'darkblue', # Negative FC
  ifelse(de_wt$avg_log2FC > 1, 'darkmagenta', 'darkmagenta') # Positive FC
)
keyvals[is.na(keyvals)] <- 'grey50'
names(keyvals)[keyvals == 'darkblue'] <- 'Negative'
names(keyvals)[keyvals == 'darkmagenta'] <- 'Positive'
names(keyvals)[keyvals == 'grey50'] <- 'NS'

EnhancedVolcano(de_wt,
                lab = de_wt$gene,
                selectLab = labels,
                x = 'avg_log2FC',
                y = 'p_val_adj',
                title = "WT infNeu vs spNeu", 
                subtitle = "Differential expression",
                pCutoff = 0.05, FCcutoff = 1,
                colCustom = keyvals, 
                #caption = bquote("FC guidelines at +/-1; Adj.P-val > 0.05"), captionLabSize = 12,
                pointSize = 3.0,
                labSize = 4.0, drawConnectors = TRUE, widthConnectors = 0.5, colConnectors = 'black', boxedLabels = TRUE,
                legendPosition = 'none')+ coord_flip()

ggsave("filename", width = 7, height = 5,dpi =300, path = "")

#=================== SupFig4C Enriched Pathways in spNeu ===========================================================
#read in and prep data  ============================================================================================
df_totalNeu_d <- read_excel("", sheet = 2) #metascape file
df_unique_totalNeu_d <- df_totalNeu_d%>% filter(str_detect(df_totalNeu_d$GroupID, "_Summary"))
head(df_unique_totalNeu_d)
top5_totalNeu_d <- df_unique_totalNeu_d%>% slice_min(n = 5, order_by = LogP)

#Column plot =========================================================================================================
ggplot(top5_totalNeu_d,aes(x=LogP, fct_reorder(Description, LogP), fill=Logq)) +
  geom_col() +scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours=c("darkblue","darkmagenta","darkorange"),limits = c(-4, 0)) +
  labs(fill = bquote(~Log[10]~ "q-value"))+
  xlab(bquote(~Log[10]~ "Pval")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 14),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14))+
  ggtitle("Pathway Enrichment of DEG higher in WT SpNeu")

ggsave("filename", width = 8, height = 3, dpi =300, path = "")

#=================== SupFig4D Comparing DEG and pathway overlap between intNeu and iaNeu ============================================
#Load data ===========================================================================================================================
de_int <- read_excel("", sheet = 1) #metascape file
de_ia <- read_excel("", sheet = 2) #metascape file
de_int <- de_int %>% filter(avg_log2FC > 2 | avg_log2FC < -2)
de_ia <- de_ia %>% filter(avg_log2FC > 2 | avg_log2FC < -2)

#number of DEG in each comparison
a<- nrow(de_int)
b<- nrow(de_ia) 
print(c(a, b))

#intNeu numbers
a<- nrow(de_int[de_int$avg_log2FC > 2, ]) #number of up regulated DEG
b<- nrow(de_int[de_int$avg_log2FC < -2, ]) #number of down regulated DEG
DEG <- c(a, b, a+b) 
print(DEG)

#iaNeu numbers
a<- nrow(de_ia[de_ia$avg_log2FC > 2, ]) #number of up regulated DEG
b<- nrow(de_ia[de_ia$avg_log2FC < -2, ]) #number of down regulated DEG
DEG <- c(a, b, a+b) 
print(DEG)

#Venn for DEG =======================================================================================================================
set1 <- de_ia$gene
set2 <- de_int$gene

venn_data <- list("iaNeu DEG" = set1, "intNeu DEG" = set2)

ggvenn(
  venn_data,
  fill_color = c("darkorange", "darkblue","darkmagenta"), # Custom fill colors
  stroke_size = 0.5,
  set_name_size = 8,
  text_size = 9,
  digits = 0,
  auto_scale = T,
  show_percentage = T # Hide percentages if desired
) + ggtitle("Shared DEG")+theme(plot.title = element_text(size = 20, hjust = 0.5))

ggsave("filename", width = 8, height = 5, dpi =300, path = "")

#Venn for pathway enrichments =======================================================================================================
df_WT_Sp_ia <- read_excel("", sheet = 2) #metascape file
df_WT_Sp_ia_sig <- df_WT_Sp_ia %>% filter(Logq < -0.13)
set1 <- df_WT_Sp_ia_sig$Term

df_WT_Sp_int <- read_excel("", sheet = 2)  #metascape file
df_WT_Sp_int_sig <- df_WT_Sp_int %>% filter(Logq < -0.13)
set2 <- df_WT_Sp_int_sig$Term

venn_data <- list("iaNeu" = set1, "intNeu" = set2)

ggvenn(
  venn_data,
  fill_color = c("darkorange", "darkblue","darkmagenta"), # Custom fill colors
  stroke_size = 0.5,
  set_name_size = 8,
  text_size = 9,
  digits = 0,
  auto_scale = T,
  show_percentage = F # Hide percentages if desired
) + ggtitle("Shared Enriched Pathways")+theme(plot.title = element_text(size = 20, hjust = 0.5))

ggsave("filename", width = 8, height = 5, dpi =300, path = "")

#=================== SupFig4E WT iaNeu vs spNeu Pathways ============================================
# read in data  ===================================================================================== UP
df_ia_vs_sp <- read_excel("", sheet = 2)  #metascape file
df_ia_vs_sp_unique <- df_ia_vs_sp%>% filter(str_detect(df_ia_vs_sp$GroupID, "_Summary"))
head(df_ia_vs_sp_unique)
top5_int_vs_sp_unique <- df_ia_vs_sp_unique%>% slice_min(n = 5, order_by = LogP)

#Column plot  ======================================================================================= UP
ggplot(top5_int_vs_sp_unique,aes(x=LogP, fct_reorder(Description, LogP), fill=Logq)) +
  geom_col() +scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours=c("darkblue","darkmagenta","darkorange"),limits = c(-10, 0)) +
  labs(fill = bquote(~Log[10]~ "q-value"))+
  xlab(bquote(~Log[10]~ "Pval")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 14),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14))+
  ggtitle("iaNeu vs SpNeu: Pathway Enrichment")

ggsave("filename", width = 7.5, height = 3, dpi =300, path = "")

#=================== SupFig4F WT intNeu vs SpNeu ====================================================
# read in data ===================================================================================== UP
df_int_vs_sp <- read_excel("", sheet = 2)  #metascape file
df_int_vs_sp_unique <- df_int_vs_sp%>% filter(str_detect(df_int_vs_sp$GroupID, "_Summary"))
head(df_int_vs_sp_unique)
top5_int_vs_sp_unique <- df_int_vs_sp_unique%>% slice_min(n = 5, order_by = LogP)

#Column plot ======================================================================================= UP
ggplot(top5_int_vs_sp_unique,aes(x=LogP, fct_reorder(Description, LogP), fill=Logq)) +
  geom_col() +scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours=c("darkblue","darkmagenta","darkorange"),limits = c(-4, 0)) +
  labs(fill = bquote(~Log[10]~ "q-value"))+
  xlab(bquote(~Log[10]~ "Pval")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 14),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14))+
  ggtitle("intNeu vs SpNeu: Pathway Enrichment")

ggsave("filename", width = 7, height = 3, dpi =300, path = "")

#=================== SupFig4G WT preNeu STm vs PBS DEG ============================================
# read in data  ===================================================
de_wt_preNeu <- read.csv("")

#Volcano plot for preNeu ===================================================
#highlight important genes
labels <-c("Stxbp1", "Upp1", "Cxcl10", "Fcgr1", "Bst2", "Gbp2b","Kit", "Usp18", "Gbp5", "Isg15", "Nupr1", "CYTB", "C4b","Lap3","Hdc","Atp1b1")

#make custom colours for up regulated and down regulated genes
keyvals <- ifelse(
  de_wt_preNeu$avg_log2FC < -1, 'darkblue', # Negative FC
  ifelse(de_wt_preNeu$avg_log2FC > 1, 'darkmagenta', 'darkmagenta') # Positive FC
)
keyvals[is.na(keyvals)] <- 'grey50'
names(keyvals)[keyvals == 'darkblue'] <- 'Negative'
names(keyvals)[keyvals == 'darkmagenta'] <- 'Positive'
names(keyvals)[keyvals == 'grey50'] <- 'NS'

EnhancedVolcano(de_wt_preNeu,
                lab = de_wt_preNeu$gene,
                selectLab = labels,
                x = 'avg_log2FC',
                y = 'p_val_adj',
                title = 'STm vs PBS preNeu', subtitle = "Differential expression",
                pCutoff = 0.05, FCcutoff = 1,
                colCustom = keyvals, 
                pointSize = 3.0,
                labSize = 4.0, drawConnectors = TRUE, widthConnectors = 0.5, colConnectors = 'black',boxedLabels = TRUE,
                legendPosition = 'none')+ coord_flip()

ggsave("filename", width = 6, height = 4.5, dpi =300, path = "")

#=================== SupFig4H WT immNeu STm vs PBS DEG ==========================================================================================
# read in data  =================================================================================================================================
de_wt_immNeu <- read.csv(".csv")

#Volcano plot for immNeu =================================================================================================================================
#highlight important genes
labels <-c("Gbp2b", "Ifit1", "Isg15", "Il12a", "Lgals1", "Oasl2", "Csta2", "Pbk","Cdk6","Pgp","Gbp5","Serpina3f","C4b","Cad")

#make custom colours for up regulated and down regulated genes
keyvals <- ifelse(
  de_wt_immNeu$avg_log2FC < -1, 'darkblue', # Negative FC
  ifelse(de_wt_immNeu$avg_log2FC > 1, 'darkmagenta', 'darkmagenta') # Positive FC
)
keyvals[is.na(keyvals)] <- 'grey50'
names(keyvals)[keyvals == 'darkblue'] <- 'Negative'
names(keyvals)[keyvals == 'darkmagenta'] <- 'Positive'
names(keyvals)[keyvals == 'grey50'] <- 'NS'

EnhancedVolcano(de_wt_immNeu,
                lab = de_wt_immNeu$gene,
                selectLab = labels,
                x = 'avg_log2FC',
                y = 'p_val_adj',
                title = 'STm vs PBS immNeu', subtitle = "Differential expression",
                pCutoff = 0.05, FCcutoff = 1,
                colCustom = keyvals, 
                #caption = bquote("FC guidelines at +/-1; Adj.P-val > 0.05"), captionLabSize = 12,
                pointSize = 3.0,
                labSize = 4.0, drawConnectors = TRUE, widthConnectors = 0.5, colConnectors = 'black',boxedLabels = TRUE,
                legendPosition = 'none')+ coord_flip()

ggsave("filename", width = 6, height = 4.5, dpi =300, path = "")

#=================== SupFig4I WT preNeu and immNeu STm vs PBS pathways ============================================================ 
# read in data for preNeu  =================================================================================================================== UP

df_pre <- read_excel("", sheet = 2)  #metascape file
df_unique_pre <- df_pre%>% filter(str_detect(df_pre$GroupID, "_Summary"))
head(df_unique_pre)
top5_pre <- df_unique_pre%>% slice_min(n = 5, order_by = LogP)

#Column plot for preNeu =================================================================================================================== UP

ggplot(top5_pre,aes(x=LogP, fct_reorder(Description, LogP), fill=Logq)) +
  geom_col() +scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours=c("darkblue","darkmagenta","darkorange"),limits = c(-5, 0)) +
  labs(fill = bquote(~Log[10]~ "q-value"))+
  xlab(bquote(~Log[10]~ "Pval")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16))+
  ggtitle("preNeu Pathway Enrichment")

ggsave("filename", width = 7.5, height = 2.5, dpi=300)

# read in data for immNeu ================================================================================================================== UP
df_imm <- read_excel("", sheet = 2)  #metascape file
df_unique_imm <- df_imm%>% filter(str_detect(df_imm$GroupID, "_Summary"))
head(df_unique_imm)
top5_imm <- df_unique_imm%>% slice_min(n = 6, order_by = LogP)

#Column plot immNeu pathways =================================================================================================================== UP
ggplot(top5_imm,aes(x=LogP, fct_reorder(Description, LogP), fill=Logq)) +
  geom_col() +scale_y_discrete(limits=rev)+
  scale_fill_gradientn(colours=c("darkblue","darkmagenta","darkorange"),limits = c(-6, 0)) +
  labs(fill = bquote(~Log[10]~ "q-value"))+
  xlab(bquote(~Log[10]~ "Pval")) +
  ylab(NULL) +  
  theme(plot.title=element_text(size = 16),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16))+
  ggtitle("immNeu Pathway Enrichment")

ggsave("filename", width = 7.5, height = 2.5, dpi = 300)
