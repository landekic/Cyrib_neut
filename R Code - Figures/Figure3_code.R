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

#=================== Load data ============================================
neut_umap <- LoadSeuratRds(file = "filename.rds") #Seurat object of subset neutrophils
head(neut_umap@meta.data)

#rename metadata for subcluster Identity
neut_umap$Identity <- neut_umap$integrated_snn_res.0.25
Idents(neut_umap) <- "integrated_snn_res.0.25"
new.cluster.ids <- c("preNeu","immNeu","intNeu","iaNeu","caNeu","spNeu")
names(new.cluster.ids) <- levels(neut_umap)
neut_umap <- RenameIdents(neut_umap, new.cluster.ids)
neut_umap$Identity <- Idents(neut_umap)
head(neut_umap@meta.data)

#=================== Fig3A UMAP of Neutrophil Subclusters ========================================================================
#Dimplot of neutrophil subset ====================================================================================================

#Create a smooth palette without the center
Spectral_minus <- brewer.pal(11, "Spectral")
Spectral_minus <- Spectral_minus[-ceiling(length(Spectral_minus) / 2)]
Spec6 <- colorRampPalette(Spectral_minus)(6) #need 6 colours

DimPlot(neut_umap, reduction = "umap", cols = Spec6,label = T,repel = T, label.size = 6.5)+ 
  theme(legend.text = element_text(size = 18),axis.text = element_text(size = 18),axis.title = element_text(size = 18))

ggsave("filename", width = 6, height = 4, dpi = 300, path = "save_location")

#=================== Fig3B UMAP of Neut Subclusters per sample ========================================================================
#Dimplot of neut subsets per condition and genotype ===================================================================================

DimPlot(neut_umap, reduction = "umap", cols = Spec6, label = F, repel = TRUE, split.by = "orig.ident", ncol = 2)+
  theme(legend.text = element_text(size = 18),axis.text = element_text(size = 18),axis.title = element_text(size = 18))+NoLegend()

ggsave("filename", width = 6.5, height = 6, dpi = 300,  path = "save_location")

#=================== Fig3C GSEA of subcluster enriched pathways ========================================================================
#GSEA done with enrichr below but column plots generated using Prism ===================================================================
#adapted from https://github.com/wjawaid/enrichR
library(enrichR)
library(scClassify)
library(SingleCellExperiment)
library(Matrix)
library(ggpubr)
#look at the cluster markers for cluster using EnrichR to compare to reference libraries
setEnrichrSite("Enrichr") # Human genes
# list of all the databases
dbs <- listEnrichrDbs()
dbs$libraryName
# to get all the databased for mouse
dbs_selection <- c("GO_Molecular_Function_2025", "GO_Cellular_Component_2025","GO_Biological_Process_2025",
                   "Reactome_Pathways_2024","KEGG_2019_Mouse","WikiPathways_2024_Mouse",
                   "MSigDB_Hallmark_2020","Transcription_Factor_PPIs")
dbs_selection #selected only libraries with relevant information

#p vals had some formating issues, so prepare the dataframe by making it consistent with rstatix package
library(rstatix)
#use a new variable in case of error
df3 <- clustermarkers
df3$p_val_adj<- as.numeric(df3$p_val_adj)
df3$p_val <- NULL
head(df3)
df3$p_val_adj <- format(df3$p_val_adj, scientific = TRUE)
#make a function that will run over all clusters
Full_list <- function(cluster_num = 0){
  clusterX <- df3 %>% filter(cluster == cluster_num & avg_log2FC > 1)
  genes <- clusterX$gene
  # the cell type libraries
  # get the results for each library
  clusterX.cell <- enrichr(genes, databases = dbs_selection)
  for (i in seq_along(clusterX.cell)) {
    #Replace the pattern in the 'Term' column
    clusterX.cell[[i]]$Term <- gsub("\\(GO:.*?\\)", "", clusterX.cell[[i]]$Term)#deletes the GO term
    clusterX.cell[[i]]$Term <- gsub("WP\\s*[0-9]+", "", clusterX.cell[[i]]$Term)#deletes the WP term
  }
  return(clusterX.cell)
}

#run it and save results
cluster0_full <- Full_list(cluster_num = "preNeu")
cluster1_full <- Full_list(cluster_num = "immNeu")
cluster2_full <- Full_list(cluster_num = "intNeu")
cluster3_full <- Full_list(cluster_num = "iaNeu")
cluster4_full <- Full_list(cluster_num = "caNeu")
cluster5_full <- Full_list(cluster_num = "spNeu")
#make sure it worked
View(cluster0_full$GO_Biological_Process_2025)

library(scales)
cl0_GOBP <- plotEnrich(cluster0_full[[3]], showTerms = 5, numChar = 60, y = "Count", orderBy = "Adjusted.P.value", title = 'preNeu') +scale_x_discrete(labels = label_wrap(40))+ scale_fill_continuous(low = "darkorange", high = "lightgrey", limits = c(0, 0.05),labels = scales::label_pvalue())+ theme(plot.title = element_text(size = 16), legend.text = element_text(angle = 45, hjust = 1, size=14), legend.title=element_text(margin = margin(r = 30, unit = "pt"), size = 14),axis.text.x=element_text(size=16), axis.text.y=element_text(size=16))+labs(x=NULL)
cl1_GOBP <- plotEnrich(cluster1_full[[3]], showTerms = 5, numChar = 60, y = "Count", orderBy = "Adjusted.P.value", title = 'immNeu') +scale_x_discrete(labels = label_wrap(40))+ scale_fill_continuous(low = "darkorange", high = "lightgrey", limits = c(0, 0.05),labels = scales::label_pvalue())+theme(plot.title = element_text(size = 16),legend.text = element_text(angle = 45, hjust = 1, size=14), legend.title=element_text(margin = margin(r = 30, unit = "pt"), size = 14),axis.text.x=element_text(size=16), axis.text.y=element_text(size=16))+labs(x=NULL)
cl2_GOBP <- plotEnrich(cluster2_full[[3]], showTerms = 5, numChar = 60, y = "Count", orderBy = "Adjusted.P.value", title = 'intNeu') +scale_x_discrete(labels = label_wrap(40))+ scale_fill_continuous(low = "darkorange", high = "lightgrey", limits = c(0, 0.05),labels = scales::label_pvalue())+theme(plot.title = element_text(size = 16),legend.text = element_text(angle = 45, hjust = 1, size=14), legend.title=element_text(margin = margin(r = 30, unit = "pt"), size = 14),axis.text.x=element_text(size=16), axis.text.y=element_text(size=16))+labs(x=NULL)
cl3_GOBP <- plotEnrich(cluster3_full[[3]], showTerms = 5, numChar = 60, y = "Count", orderBy = "Adjusted.P.value", title = 'iaNeu') +scale_x_discrete(labels = label_wrap(40))+ scale_fill_continuous(low = "darkorange", high = "lightgrey", limits = c(0, 0.05),labels = scales::label_pvalue())+theme(plot.title = element_text(size = 16),legend.text = element_text(angle = 45, hjust = 1, size=14), legend.title=element_text(margin = margin(r = 30, unit = "pt"), size = 14),axis.text.x=element_text(size=16), axis.text.y=element_text(size=16))+labs(x=NULL)
cl4_GOBP <- plotEnrich(cluster4_full[[3]], showTerms = 5, numChar = 60, y = "Count", orderBy = "Adjusted.P.value", title = 'caNeu') +scale_x_discrete(labels = label_wrap(40))+ scale_fill_continuous(low = "darkorange", high = "lightgrey", limits = c(0, 0.05),labels = scales::label_pvalue())+theme(plot.title = element_text(size = 16),legend.text = element_text(angle = 45, hjust = 1, size=14), legend.title=element_text(margin = margin(r = 30, unit = "pt"), size = 14),axis.text.x=element_text(size=16), axis.text.y=element_text(size=16))+labs(x=NULL)
cl5_GOBP <- plotEnrich(cluster5_full[[3]], showTerms = 5, numChar = 60, y = "Count", orderBy = "Adjusted.P.value", title = 'spNeu') +scale_x_discrete(labels = label_wrap(40))+ scale_fill_continuous(low = "darkorange", high = "lightgrey", limits = c(0, 0.05),labels = scales::label_pvalue())+theme(plot.title = element_text(size = 16),legend.text = element_text(angle = 45, hjust = 1, size=14), legend.title=element_text(margin = margin(r = 30, unit = "pt"), size = 14),axis.text.x=element_text(size=16), axis.text.y=element_text(size=16))+labs(x=NULL)
# arrange into a figure
figure_cl <- ggarrange(cl0_GOBP,cl1_GOBP,cl2_GOBP,cl3_GOBP,cl4_GOBP,cl5_GOBP, #labels = c("GOBP","Reactome","MSigDB","WikiPath","TF"),
                       ncol = 2, nrow = 3,common.legend = T, legend = "bottom")

#save figures as pdf for each cluster
figure_cl
ggsave(figure_cl, filename = "filename.pdf", width = 15, height = 11, dpi =300, path = "save_location")

#Prism file: manually created graphs of top 5 results.

#=================== Fig3D UMAP of STm in neutrophils ==================================================================================
#Featureplot of bacteria expression pattern ============================================================================================
DefaultAssay(neut_umap) <- "integrated"
FeaturePlot(neut_umap, features = c("mCherry-probe"),
            max.cutoff = 0.31, min.cutoff = 0,
            cols = c("lightgrey","darkblue"), reduction = "umap", pt.size = 0.7, order = TRUE) +# NoLegend()+
  theme(text = element_text(size = 18), plot.title = element_blank(),axis.text = element_text(size = 18),axis.title = element_text(size = 18))

ggsave("filename", width = 6, height = 4.5, dpi = 300, path = "save_location")

#=================== Fig3E mCherry expression level per subcluster ============================================================================
#Vlnplot of mCherry gene expression per subcluster per genotype ===============================================================================

# Create a named vector for labels, using bquote for the superscript
x_labels <- c(
  "WT" = "WT",
  "KO" = bquote("Cyrib"^"mut"~"STm")
)

DefaultAssay(neut_umap) <- "integrated" #use integrated data for vizualizations (RNA is for DEG analysis)
VlnPlot(neut_umap, features = c("mCherry-probe"), group.by = "genotype", split.by = "Identity")+
  xlab("") +
  labs(title = "mCherry-probe mRNA")+
  scale_x_discrete(labels = x_labels)+
  scale_y_continuous(expand = expansion(add = 2.5))+
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text = element_text(size = 20),
        axis.title.y = element_text(size=20),
        legend.position = "none")

ggsave("filename", width = 6, height = 4, dpi = 300, path = "save_location")
