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

df <- read.csv("flow_immcell.csv")
df_mChe <- read.csv("flow_mChe.csv")
df_CFU <- read.csv("spleen_burden_cfu.csv") #for Fig1F

df$genotype <- factor(df$genotype , levels=c("wt", "ko")) #re-organizes genotype so wt is listed first
df_mChe$genotype <- factor(df_mChe$genotype , levels=c("wt", "ko"))
df_CFU$genotype <- factor(df_CFU$genotype , levels=c("wt", "ko"))

#=================== Clean Data in df ============================================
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

#=================== Figure 1A %neut of CD45 kinetic ====================================================================
# Box&whisker plot with facet ==========================================================================================

ggplot(data = df, aes(x=as.factor(genotype), y=sp_per_Neut_of_CD45, fill = genotype)) +
  geom_point(size = 1,position = position_dodge(width = 0.75)) +
  geom_boxplot(alpha=0.7,outlier.color = "lightgrey",outlier.shape = 19) + 
  facet_wrap(~Days.Infected, labeller = labeller(Days.Infected = c("0"="Sham","1" = "Day 1", "3" = "Day 3", "5" = "Day 5")), ncol=4) +
  #stat_compare_means(label = "p.format", aes(label=..p.adj..), size = 3, color = "red", method = "wilcox.test",label.y = Inf, vjust = 2, label.x.npc = 0.25) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  scale_fill_manual(values = c("wt" = "darkblue", "ko" = "darkorange"))+
  xlab("") +
  scale_x_discrete(labels = x_labels)+
  ylab("% neutrophils of CD45+ cells") + ylim(0,25)+
  theme(plot.title = element_text(size = 20), panel.background = element_rect(fill = "white", colour = "black"),
        axis.text.x=element_text(size= 20,vjust = 0.2, color="black"),axis.text.y=element_text(size= 20, color = "black"),
        axis.title.y = element_text(size = 20), axis.title.x = element_text(size = 20),
        strip.text = element_text(size = 14), # changes facet wrap title sizes
        legend.position = "none")

ggsave("filename", path = "save_location", width = 6, height = 3, dpi = 300)

#=================== Figure 1B rate of increase % neut of live cells ====================================================================
# linear regression plot  ===============================================================================================================

#find slope
slopes_data <- df %>%
  group_by(genotype) %>%
  do({
    model <- lm(sp_per_neut_of_live ~ Days.Infected, data = .)
    data.frame(
      group = unique(.$genotype),
      slope = coef(model)["Days.Infected"]
    )
  })
print(slopes_data)

#calculate anova to compare slopes
fm1 <- lm(sp_per_neut_of_live ~ genotype + Days.Infected, data = df) # linear regression where the groups are constrained to be the same
fm2<- lm(sp_per_neut_of_live ~ genotype + Days.Infected + genotype:Days.Infected, data = df) #where the groups are allowed to differ
View(anova(fm1,fm2)) #manually add P-value to figure in ppt

# Prepare data for labeling the graph via geom_text
label_data <- data.frame(
  x = c(0, 0), # X-coordinate for labels
  y = c(17, 15), # Y-coordinate for labels
  group = c("wt", "ko"),
  label_text = c("Slope: 0.818", "Slope: 1.48")
)

ggplot(data = df, aes(x = Days.Infected, y = sp_per_neut_of_live, color = genotype)) +
  scale_color_manual(values = c("darkblue", "darkorange")) +
  geom_smooth(method = "lm")+
  geom_point(position = position_jitter(width = 0.15), size =1) +
  geom_text(data = label_data, aes(x = x, y = y, label = label_text, color = group), size = 4, hjust = 0) +
  scale_x_continuous(breaks = c(0,1,3,5))+
  xlab("Days Post-Infection") +
  ylab("% neutrophils of live cells") + ylim(0,22) +
  theme(plot.title = element_text(size = 12),
        axis.text.x=element_text(size=12,vjust = 0.2),axis.text.y=element_text(size=12),
        axis.title.y = element_text(size = 12), axis.title.x = element_text(size = 12),
        legend.position = "none")

ggsave("filename", path = "save_location", width = 3.5, height = 3, dpi = 300)

#=================== Figure 1C column plot for % of total mCherry + cells ====================================================================
#this is an excel file
#data is from df_mChe

#=================== Figure 1D Flow gating of mCherry+ cells ====================================================================
#image from experiment

#=================== Figure 1 E absolute # of neut per spleen kinetic ====================================================================
# Box&whisker plot with facet ===========================================================================================================

#calculate total infected neutrophils and add a column with those values
df_neut <- df_mCheSTm$sp_total.live * (df_mCheSTm$sp_per_neut_mChe.of.live)/100
df_mCheSTm$total_neut <- df_neut

ggplot(data = df_mCheSTm, aes(x=as.factor(genotype), y=total_neut, fill = genotype)) +
  geom_point(size = 1) +
  geom_boxplot(alpha=0.7,outlier.color = "darkgrey",outlier.shape = 19) + 
  facet_wrap(~Days.Infected, labeller = labeller(Days.Infected = c("1" = "Day 1", "3" = "Day 3", "5" = "Day 5"))) +
  #stat_compare_means(label = "p.format", aes(label=..p.adj..), size = 4, color = "red", method = "wilcox.test",label.y = Inf, vjust = 2, label.x.npc = 0.25) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)),trans = "log10",labels = trans_format("log10", math_format(10^.x)),limits=c(100,100000),breaks = trans_breaks("log10", function(x) 10^x)) +  #adds space between the end of the yaxis and the top of the graph
  scale_fill_manual(values = c("wt" = "darkblue", "ko" = "darkorange"))+
  xlab("") +
  scale_x_discrete(labels = x_labels)+
  ylab("# of mCherry+ neutrophils/spleen") +
  theme(plot.title = element_text(size = 20), panel.background = element_rect(fill = "white", colour = "black"),
        axis.text.x=element_text(size= 20,vjust = 0.2, color="black"),axis.text.y=element_text(size= 20, color = "black"),
        axis.title.y = element_text(size = 20), axis.title.x = element_text(size = 20),
        strip.text = element_text(size = 14), # changes facet wrap title sizes
        legend.position = "none")

ggsave("filename", path = "save_location", width = 6, height = 5, dpi = 300)


#=================== Figure 1F CFU/g spleen D5 only ===================================================================================
# box&whisker plot ===================================================================================================================

ggplot(data = df_CFU, aes(x=as.factor(genotype), y=CFUper_g_sp, fill = genotype)) +
  geom_point(size = 1,position = position_jitter(width = 0.12)) +
  geom_boxplot(alpha=0.7,outliers =F) + 
  #stat_compare_means(label = "p.format", aes(label=..p.adj..),size = 4, color = "red", method = "wilcox.test",label.y = Inf, vjust = 1, label.x.npc = 0.25) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)),trans = "log10",labels = trans_format("log10", math_format(10^.x)),limits=c(10000,10000000),breaks = trans_breaks("log10", function(x) 10^x)) +  #adds space between the end of the yaxis and the top of the graph
  scale_fill_manual(values = c("wt" = "darkblue", "ko" = "darkorange"))+
  xlab("") +  scale_x_discrete(labels = x_labels)+
  ylab("CFU/g")+
  theme(plot.title = element_text(size = 20), panel.background = element_rect(fill = "white", colour = "black"),
        axis.text.x=element_text(size= 20,vjust = 0.2, color="black"),axis.text.y=element_text(size= 20, color = "black"),
        axis.title.y = element_text(size = 20), axis.title.x = element_text(size = 20),
        legend.position = "none")

ggsave("filename", path = "save_location", width = 3, height = 5, dpi = 300)
