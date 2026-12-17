#=================== Set up environment ============================================
setwd("")
library(readr)
library(readxl)
library(tidyverse)
library(Seurat)
library(ggvenn)
library(EnhancedVolcano)

#=================== Fig5 ============================================
#caNeu vs iaNeu Filter for 50% expression and +/-2fold change
DE_ca_ia<- read.csv("")
DE_ca_ia$pct.1
DE_ca_ia_filter <- DE_ca_ia %>% filter(avg_log2FC > 1 | avg_log2FC < -1) %>% filter(pct.1 >= 0.5 | pct.2 >= 0.5)
head(DE_ca_ia_filter)
dim(DE_ca_ia_filter)
write.csv(DE_ca_ia_filter,"", row.names = FALSE)

#=================== Fig5 ============================================
#Venn diagram showing both up and down DEG overlaps

DE_WT_Sp_ia<- read.csv("")
dim(DE_WT_Sp_ia) 

DE_KO_caN <- read.csv("")
dim(DE_KO_caN)

##### UP vs DOWN DEG Venn for KO caN vs WT iaNeu DEG ####
DE_WT_Sp_ia_up <- DE_WT_Sp_ia %>% filter(avg_log2FC > 2)
DE_WT_Sp_ia_down <- DE_WT_Sp_ia %>% filter(avg_log2FC < -2)
DE_KO_caN_up <- DE_KO_caN %>% filter(avg_log2FC > 2)
DE_KO_caN_down <- DE_KO_caN %>% filter(avg_log2FC < -2)
dim(DE_WT_Sp_ia_up)
dim(DE_WT_Sp_ia_down)
dim(DE_KO_caN_up)
dim(DE_KO_caN_down)

set1 <- DE_WT_Sp_ia_up$gene
set2 <- DE_WT_Sp_ia_down$gene
set3 <- DE_KO_caN_up$gene
set4 <- DE_KO_caN_down$gene

venn_DEG_data <- list("iaNeu Up" = set1, "iaNeu Down" = set2, "caNeu Up" = set3, "caNeu Down" = set4)
ggvenn(
  venn_DEG_data,
  fill_color = c("darkorange", "darkblue","darkmagenta","gold"), # Custom fill colors
  stroke_size = 0.5,
  set_name_size = 7,
  text_size = 9,
  digits = 0,
  show_percentage = F # Hide percentages if desired
) + ggtitle("Shared DEG", subtitle = "2< Log2FC < -2" )+theme(plot.title = element_text(size = 20, hjust = 0.5),plot.subtitle = element_text(size = 16,hjust = 0.5))
ggsave("filename", width = 8, height = 5, dpi =300, path = "")