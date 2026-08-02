# install.packages("lme4")
# install.packages("haven")
# install.packages("tidyverse")
# install.packages("RColorBrewer")
# install.packages("lmerTest")
# install.packages("car")
# install.packages("rsq")
# install.packages("emmeans")



library(rsq)
library(lme4) # for the analysis
library(haven) # to load the SPSS .sav file
library(tidyverse) # needed for data manipulation.
library(RColorBrewer) # needed for some extra colours in one of the graphs
library(lmerTest)# to get p-value estimations that are not part of the standard lmer4 packages
library(car)
library(emmeans)
library(ggplot2)

setwd("E:/EBP-CBP-ERGA/CBP/HMW")


####copia la teva taula amb Crtl+C######


HMW <- read.table(file = "GLMM_Table.txt", 
                  sep = "\t", header=TRUE)
HMW <- HMW[-25,]



pdf("DNA_KitxHomogen.pdf", height=5, width=4.5)
ggplot(HMW, aes(x=Kit, y=DNA_conc, fill=Homogen, color=Homogen))+
  geom_boxplot(alpha=0.5, position = position_dodge(width=0.9), width=0.8, outliers = F)+
  geom_jitter(position = position_jitterdodge( jitter.width = 0.3, dodge.width = 0.85), size = 2.5)+
  scale_color_manual(values=c("#27AAE1", "#BE1E2D"))+
  scale_fill_manual(values=c("#27AAE1", "#BE1E2D"))+
  theme_classic()+
  theme(legend.position = "bottom") 
dev.off()

pdf("DNA_KitxSpecies.pdf", height=5, width=4.5)
ggplot(HMW, aes(x=Kit, y=DNA_conc, fill=Species, color=Species))+
  geom_boxplot(alpha=0.5, position = position_dodge(width=0.85), width=0.75, outliers = F)+
  geom_jitter(position = position_jitterdodge( jitter.width = 0.2, dodge.width = 0.85), size = 2.5)+
  scale_fill_manual(values=c("#FFDE17", "#f26522","#58595b"))+
  scale_color_manual(values=c("#FFDE17", "#f26522","#58595b"))+
  theme_classic()+
  theme(legend.position = "bottom") 
dev.off()




pdf("Integrity_KitxHomogen.pdf", height=5, width=4.5)
ggplot(HMW, aes(x=Kit, y=GQN, fill=Homogen, color=Homogen))+
  geom_boxplot(alpha=0.5, position = position_dodge(width=0.85), width=0.75, outliers = F)+
  geom_jitter(position = position_jitterdodge( jitter.width = 0.3, dodge.width = 0.85), size = 2.5)+
  scale_color_manual(values=c("#27AAE1", "#BE1E2D"))+
  scale_fill_manual(values=c("#27AAE1", "#BE1E2D"))+
  theme_classic()+
  theme(legend.position = "bottom") 
dev.off()

pdf("Integrity_KitxSpecies.pdf", height=5, width=4.5)
ggplot(HMW, aes(x=Kit, y=GQN, fill=Species, color=Species))+
  geom_boxplot(alpha=0.5, position = position_dodge(width=0.85), width=0.75, outliers = F)+
  geom_jitter(position = position_jitterdodge( jitter.width = 0.2, dodge.width = 0.85), size = 2.5)+
  scale_fill_manual(values=c("#FFDE17", "#f26522","#58595b"))+
  scale_color_manual(values=c("#FFDE17", "#f26522","#58595b"))+
  theme_classic()+
  theme(legend.position = "bottom") 
dev.off()




pdf("260_280_KitxHomogen.pdf", height=5, width=4.5)
ggplot(HMW, aes(x=Kit, y=mean_260_280, fill=Homogen, color=Homogen))+
  geom_hline(yintercept=1.6, linetype="dotted", color = "black") +
  geom_boxplot(alpha=0.5, position = position_dodge(width=0.85), width=0.75, outliers = F)+
  geom_jitter(position = position_jitterdodge( jitter.width = 0.3, dodge.width = 0.85), size = 2.5)+
  scale_color_manual(values=c("#27AAE1", "#BE1E2D"))+
  scale_fill_manual(values=c("#27AAE1", "#BE1E2D"))+
  theme_classic()+
  theme(legend.position = "bottom") 
dev.off()

pdf("260_280_KitxSpecies.pdf", height=5, width=4.5)
ggplot(HMW, aes(x=Kit, y=mean_260_280, fill=Species, color=Species))+
  geom_hline(yintercept=1.6, linetype="dotted", color = "black") +
  geom_boxplot(alpha=0.5, position = position_dodge(width=0.85), width=0.75, outliers = F)+
  geom_jitter(position = position_jitterdodge( jitter.width = 0.2, dodge.width = 0.85), size = 2.5)+
  scale_fill_manual(values=c("#FFDE17", "#f26522","#58595b"))+
  scale_color_manual(values=c("#FFDE17", "#f26522","#58595b"))+
  theme_classic()+
  theme(legend.position = "bottom") 
dev.off()




pdf("260_230_KitxHomogen.pdf", height=5, width=4.5)
ggplot(HMW, aes(x=Kit, y=mean_260_230, fill=Homogen, color=Homogen))+
  geom_hline(yintercept=1.6, linetype="dotted", color = "black") +
  geom_boxplot(alpha=0.5, position = position_dodge(width=0.85), width=0.75, outliers = F)+
  geom_jitter(position = position_jitterdodge( jitter.width = 0.3, dodge.width = 0.85), size = 2.5)+
  scale_color_manual(values=c("#27AAE1", "#BE1E2D"))+
  scale_fill_manual(values=c("#27AAE1", "#BE1E2D"))+
  theme_classic()+
  theme(legend.position = "bottom") 
dev.off()

pdf("260_230_KitxSpecies.pdf", height=5, width=4.5)
ggplot(HMW, aes(x=Kit, y=mean_260_230, fill=Species, color=Species))+
  geom_hline(yintercept=1.6, linetype="dotted", color = "black") +
  geom_boxplot(alpha=0.5, position = position_dodge(width=0.85), width=0.75, outliers = F)+
  geom_jitter(position = position_jitterdodge( jitter.width = 0.2, dodge.width = 0.85), size = 2.5)+
  scale_fill_manual(values=c("#FFDE17", "#f26522","#58595b"))+
  scale_color_manual(values=c("#FFDE17", "#f26522","#58595b"))+
  theme_classic()+
  theme(legend.position = "bottom") 
dev.off()

