#=================== Set up environment ============================================
setwd("")

library(readr) #reads in csv
library(ggplot2)
library(dplyr)
library(stringr) #makes working with strings as easy as possible
library(gridExtra) #to arrange multiple grid-based plots on a page, and draw tables. NB: a grob is a graphical object
library(ggpubr) #provides some easy-to-use functions for creating and customizing 'ggplot2'- based publication ready plots
library(rstatix) #pipe-friendly framework, coherent with the ‘tidyverse’, for performing basic statistical tests and visualization
require(scales) # for pretty axis breaks

# Create a named vector for labels, using bquote for the superscript
x_labels <- c(
  "wt" = "WT",
  "ko" = bquote("Cyrib"^"mut")
)

#=================== Load data ============================================

df <- read.csv("")
df_mChe <- read.csv("")
df_CFU <- read.csv("") #for Fig1F

df$genotype <- factor(df$genotype , levels=c("wt", "ko")) #re-organizes genotype so wt is listed first
df_mChe$genotype <- factor(df_mChe$genotype , levels=c("wt", "ko"))
df_CFU$genotype <- factor(df_CFU$genotype , levels=c("wt", "ko"))

#=================== Clean Data in df ============================================
dim(df)
dim(df)

df <- df %>%
  mutate(Days.Infected = ifelse(condition == "PBS", "0", Days.Infected)) #pool PBS controls to make a Sham group
df$Days.Infected <- as.numeric(df$Days.Infected) #convert the 0 to a number

df <- df %>% filter(!(sp_per_neut_of_live == "NA")) #get rid of rows with no values
dim(df)

df_STm <- df %>% filter(condition == "STm") #create variable with infected cells only
as.data.frame(colnames(df)) #view names of y factor

#=================== Clean Data in df_mChe ============================================
dim(df_mChe)
df_mChe <- df_mChe %>% filter(df_mChe$sp_count_live_mChe > 20) #filter for noise
dim(df_mChe)
df_mCheSTm <- df_mChe %>% filter(condition == "STm") #for infected condition only
as.data.frame(colnames(df_mChe)) #view names of y factor

#=================== SupFigure 1A Splenic index ====================================================================
# Box&whisker plot with facet ==========================================================================================

ggplot(data = df_STm, aes(x=as.factor(genotype), y=splenic.index, fill = genotype)) +
  geom_point(size = 1, position = position_dodge(width = 0.75)) +
  geom_boxplot(alpha=0.7,outlier.color = "lightgrey",outlier.shape = 19) + 
  facet_wrap(~Days.Infected, labeller = labeller(Days.Infected = c("1" = "Day 1", "3" = "Day 3", "5" = "Day 5"))) +
  #stat_compare_means(label = "p.format", aes(label=..p.adj..), size = 4, color = "red", method = "wilcox.test",label.y = Inf, vjust = 2, label.x.npc = 0.25) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) + #below adds space between the end of the yaxis and the top of the graph
  scale_fill_manual(values = c("wt" = "darkblue", "ko" = "darkorange"))+
  xlab("") +
  scale_x_discrete(labels = x_labels)+
  ylab("Splenic index")+ ylim(0,0.018)+
  theme(plot.title = element_text(size = 20), panel.background = element_rect(fill = "white", colour = "black"),
        axis.text.x=element_text(size= 20,vjust = 0.2, color="black"),axis.text.y=element_text(size= 20, color = "black"),
        axis.title.y = element_text(size = 20), axis.title.x = element_text(size = 20),
        strip.text = element_text(size = 14), # changes facet wrap title sizes
        legend.position = "none"
  )

ggsave("filename", path = "", width = 7, height = 5, dpi = 300)

#=================== SupFigure 1B %CD11b+ cells of CD45+ ====================================================================
# Box&whisker plot with facet =============================================================================================
ggplot(data = df, aes(x=as.factor(genotype), y=sp_per_CD11b_of_CD45, fill = genotype)) +
  geom_point(size = 1,position = position_dodge(width = 0.75)) +
  geom_boxplot(alpha=0.7,outlier.color = "lightgrey",outlier.shape = 19) + 
  facet_wrap(~Days.Infected, labeller = labeller(Days.Infected = c("0"="Sham","1" = "Day 1", "3" = "Day 3", "5" = "Day 5")), ncol=4) +
  #stat_compare_means(label = "p.format", aes(label=..p.adj..), size = 3, color = "red", method = "wilcox.test",label.y = Inf, vjust = 2, label.x.npc = 0.25) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  scale_fill_manual(values = c("wt" = "darkblue", "ko" = "darkorange"))+
  xlab("") +
  scale_x_discrete(labels = x_labels)+
  ylab("% CD11b+ cells") + ylim(0,60)+
  theme(plot.title = element_text(size = 20), panel.background = element_rect(fill = "white", colour = "black"),
        axis.text.x=element_text(size= 20,vjust = 0.2, color="black"),axis.text.y=element_text(size= 20, color = "black"),
        axis.title.y = element_text(size = 20), axis.title.x = element_text(size = 20),
        strip.text = element_text(size = 14), # changes facet wrap title sizes
        legend.position = "none")

ggsave("filename", path = "", width = 8, height = 5, dpi = 300)

#=================== SupFigure 1C %CD11b- cells of CD45+ ====================================================================
# Box&whisker plot with facet =============================================================================================
ggplot(data = df, aes(x=as.factor(genotype), y=sp_per_CD11bneg_of_CD45, fill = genotype)) +
  geom_point(size = 1,position = position_dodge(width = 0.75)) +
  geom_boxplot(alpha=0.7,outlier.color = "lightgrey",outlier.shape = 19) + 
  facet_wrap(~Days.Infected, labeller = labeller(Days.Infected = c("0"="Sham","1" = "Day 1", "3" = "Day 3", "5" = "Day 5")), ncol=4) +
  #stat_compare_means(label = "p.format", aes(label=..p.adj..), size = 3, color = "red", method = "wilcox.test",label.y = Inf, vjust = 2, label.x.npc = 0.25) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  scale_fill_manual(values = c("wt" = "darkblue", "ko" = "darkorange"))+
  xlab("") +
  scale_x_discrete(labels = x_labels)+
  ylab("% CD11b- cells") + ylim(50,110)+
  theme(plot.title = element_text(size = 20), panel.background = element_rect(fill = "white", colour = "black"),
        axis.text.x=element_text(size= 20,vjust = 0.2, color="black"),axis.text.y=element_text(size= 20, color = "black"),
        axis.title.y = element_text(size = 20), axis.title.x = element_text(size = 20),
        strip.text = element_text(size = 14), # changes facet wrap title sizes
        legend.position = "none")

ggsave("filename", path = "", width = 8, height = 5, dpi = 300)
