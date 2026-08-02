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

setwd("F:/EBP-CBP-ERGA/CBP/HMW")


####copia la teva taula amb Crtl+C######


HMW <- read.table(file = "GLMM_Table.txt", 
                  sep = "\t", header=TRUE)
HMW <- HMW[-25,]


######  DNA concentration  ######

DNA <- glm(sqrt(DNA_conc) ~ 
             Species*Homogen*Kit, # + (1|Weight),
           data    = HMW)


#qqnorm(resid(DNA)) + qqline(resid(DNA))
hist(resid(DNA))
shapiro.test(residuals(DNA))
DNA_Anova <- Anova(DNA, test="F")
write.table(DNA_Anova, file="DNA_Anova.txt")
rsq(DNA,adj=TRUE,type=c('v','kl','sse','lr','n'))


Triple <- emmeans(DNA,  ~ Species*Homogen*Kit , adjust = "tuckey")

emmip(Triple, ~ Species, CIs=TRUE)
emmip(Triple, ~ Homogen, CIs=T)
emmip(Triple, ~ Kit, CIs=T)

emmip(Triple, Species ~ Kit, CIs=T)
emmip(Triple, Species ~ Kit|Homogen, CIs=T)

contrast(Triple, method="pairwise", simple="each", combine = TRUE, adjust="tukey")
DNA_contrast <- as.data.frame(contrast(Triple, method="pairwise", simple="each", combine = TRUE, adjust="tukey"))
write.table(DNA_contrast, file="DNA_contrast.txt")


######  DNA integrity  ######

Integ <- glm(sqrt(GQN) ~ 
               Species*Homogen*Kit, # + (1|Weight),
             data    = HMW)


#qqnorm(resid(Integ)) + qqline(resid(Integ))
hist(resid(Integ))
shapiro.test(residuals(Integ))
Integ_Anova <- Anova(Integ, test="F")
write.table(Integ_Anova, file="Integrity_Anova.txt")
rsq(Integ,adj=TRUE,type=c('v','kl','sse','lr','n'))


Triple <- emmeans(Integ,  ~ Species*Homogen*Kit , adjust = "tuckey")

emmip(Triple, ~ Species, CIs=TRUE)
emmip(Triple, ~ Homogen, CIs=T)
emmip(Triple, ~ Kit, CIs=T)

emmip(Triple, Species ~ Kit, CIs=T)
emmip(Triple, Species ~ Kit|Homogen, CIs=T)

contrast(Triple, method="pairwise", simple="each", combine = TRUE, adjust="tukey")
Integ_contrast <- as.data.frame(contrast(Triple, method="pairwise", simple="each", combine = TRUE, adjust="tukey"))
write.table(Integ_contrast, file="Integrity_contrast.txt")



######  DNA 260/280  ######

#impossible to reach normality with all samples.

Q68 <- glm((mean_260_280) ~ 
             Species*Homogen*Kit, # + (1|Weight),
           data    = HMW)


#qqnorm(resid(Q68)) + qqline(resid(Q68))
hist(resid(Q68))
shapiro.test(residuals(Q68))
Q68_Anova <- Anova(Q68, test="F")
write.table(Q68_Anova, file="260_280_Anova.txt")
rsq(Q68,adj=TRUE,type=c('v','kl','sse','lr','n'))


Doble <- emmeans(Q68,  ~ Species*Kit , adjust = "tuckey")

emmip(Doble, ~ Species, CIs=TRUE)
emmip(Doble, ~ Kit, CIs=T)

emmip(Doble, Species ~ Kit, CIs=T)

contrast(Doble, method="pairwise", simple="each", combine = TRUE, adjust="tukey")
Q260_280_contrast <- as.data.frame(contrast(Doble, method="pairwise", simple="each", combine = TRUE, adjust="tukey"))
write.table(Q260_280_contrast, file="260_280_contrast.txt")

######  DNA 260/230  ######

#impossible to reach normality with all samples.

Q63 <- glm((mean_260_230) ~ 
             Species*Homogen*Kit, # + (1|Weight),
           data    = HMW)


#qqnorm(resid(Q63)) + qqline(resid(Q63))
hist(resid(Q63))
shapiro.test(residuals(Q63))
Q63_Anova <- Anova(Q63, test="F")
write.table(Q63_Anova, file="260_230_Anova.txt")
rsq(Q63,adj=TRUE,type=c('v','kl','sse','lr','n'))


Triple <- emmeans(Q63,  ~ Species*Homogen*Kit , adjust = "tuckey")

emmip(Triple, ~ Species, CIs=TRUE)
emmip(Triple, ~ Homogen, CIs=T)
emmip(Triple, ~ Kit, CIs=T)

emmip(Triple, Species ~ Kit, CIs=T)
emmip(Triple, Species ~ Kit|Homogen, CIs=T)

contrast(Triple, method="pairwise", simple="each", combine = TRUE, adjust="tukey")
Q260_230_contrast <- as.data.frame(contrast(Triple, method="pairwise", simple="each", combine = TRUE, adjust="tukey"))
write.table(Q260_230_contrast, file="260_230_contrast.txt")
