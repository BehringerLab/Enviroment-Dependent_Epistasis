library("ggplot2")
library("dplyr")
library("ggpubr")
library("ggpattern")
library("stats")
library("car")
library("effectsize")

#setwd("<Path to>/GitHub/Figure_3_S3_Table_2_3_S2")

AB_Mutants<- read.table("Mutants_10_day_AMR.txt",sep="\t",header=TRUE)
AB_Mutants

##Table 2 - Estimates of effect sizes 

###Type 3 ANOVA

###Erythromycin

#Ans_Mut_and 10-day clones
options(contrasts = c("contr.sum", "contr.poly"))

AB_Mutants_ERY<-AB_Mutants[which(AB_Mutants$Drug=="ERY"),]
model_ERY <- lm(Difference ~ Acr_AB_Background * OmpF_Background + Evolved_Clone, data = AB_Mutants_ERY)
type3_anova_ERY <- Anova(model_ERY, type = "III")
print(type3_anova_ERY)
variance_partition_ERY <- eta_squared(type3_anova_ERY, partial = TRUE,ci = 0.95)
print(variance_partition_ERY)
summary(model_ERY)

ss_acr_ERY   <- type3_anova_ERY["Acr_AB_Background", "Sum Sq"]
ss_ompf_ERY  <- type3_anova_ERY["OmpF_Background", "Sum Sq"]
ss_int_ERY   <- type3_anova_ERY["Acr_AB_Background:OmpF_Background", "Sum Sq"]
ss_evo_ERY   <- type3_anova_ERY["Evolved_Clone", "Sum Sq"]
ss_res_ERY   <- type3_anova_ERY["Residuals", "Sum Sq"]


ss_total_ERY <- ss_acr_ERY + ss_ompf_ERY + ss_int_ERY + ss_evo_ERY + ss_res_ERY

pct_acr_ERY   <- ss_acr_ERY  / ss_total_ERY
pct_ompf_ERY  <- ss_ompf_ERY / ss_total_ERY
pct_int_ERY  <- ss_int_ERY  / ss_total_ERY
pct_evo_ERY <- ss_evo_ERY  / ss_total_ERY
pct_res_ERY   <- ss_res_ERY  / ss_total_ERY

pct_acr_ERY
pct_ompf_ERY
pct_int_ERY 
pct_evo_ERY
pct_res_ERY

##Nalidixic Acid

#Ans_Mut_and 10-day clones
options(contrasts = c("contr.sum", "contr.poly"))

AB_Mutants_NAL<-AB_Mutants[which(AB_Mutants$Drug=="NAL"),]
model_NAL <- lm(Difference ~ Acr_AB_Background * OmpF_Background + Evolved_Clone, data = AB_Mutants_NAL)
type3_anova_NAL <- Anova(model_NAL, type = "III")
print(type3_anova_NAL)
variance_partition_NAL <- eta_squared(type3_anova_NAL, partial = TRUE,ci = 0.95)
print(variance_partition_NAL)
summary(model_NAL)

ss_acr_NAL   <- type3_anova_NAL["Acr_AB_Background", "Sum Sq"]
ss_ompf_NAL  <- type3_anova_NAL["OmpF_Background", "Sum Sq"]
ss_int_NAL   <- type3_anova_NAL["Acr_AB_Background:OmpF_Background", "Sum Sq"]
ss_evo_NAL   <- type3_anova_NAL["Evolved_Clone", "Sum Sq"]
ss_res_NAL   <- type3_anova_NAL["Residuals", "Sum Sq"]


ss_total_NAL <- ss_acr_NAL + ss_ompf_NAL + ss_int_NAL + ss_evo_NAL + ss_res_NAL

pct_acr_NAL   <- ss_acr_NAL  / ss_total_NAL
pct_ompf_NAL  <- ss_ompf_NAL / ss_total_NAL
pct_int_NAL  <- ss_int_NAL  / ss_total_NAL
pct_evo_NAL <- ss_evo_NAL  / ss_total_NAL
pct_res_NAL   <- ss_res_NAL  / ss_total_NAL

pct_acr_NAL
pct_ompf_NAL
pct_int_NAL 
pct_evo_NAL
pct_res_NAL

##Penicillin

#Ans_Mut_and 10-day clones
options(contrasts = c("contr.sum", "contr.poly"))

AB_Mutants_PEN<-AB_Mutants[which(AB_Mutants$Drug=="PEN"),]
model_PEN <- lm(Difference ~ Acr_AB_Background * OmpF_Background + Evolved_Clone, data = AB_Mutants_PEN)
type3_anova_PEN <- Anova(model_PEN, type = "III")
print(type3_anova_PEN)
variance_partition_PEN <- eta_squared(type3_anova_PEN, partial = TRUE,ci = 0.95)
print(variance_partition_PEN)
summary(model_PEN)


ss_acr_PEN   <- type3_anova_PEN["Acr_AB_Background", "Sum Sq"]
ss_ompf_PEN  <- type3_anova_PEN["OmpF_Background", "Sum Sq"]
ss_int_PEN   <- type3_anova_PEN["Acr_AB_Background:OmpF_Background", "Sum Sq"]
ss_evo_PEN   <- type3_anova_PEN["Evolved_Clone", "Sum Sq"]
ss_res_PEN   <- type3_anova_PEN["Residuals", "Sum Sq"]


ss_total_PEN <- ss_acr_PEN + ss_ompf_PEN + ss_int_PEN + ss_evo_PEN + ss_res_PEN

pct_acr_PEN   <- ss_acr_PEN  / ss_total_PEN
pct_ompf_PEN  <- ss_ompf_PEN / ss_total_PEN
pct_int_PEN  <- ss_int_PEN  / ss_total_PEN
pct_evo_PEN <- ss_evo_PEN  / ss_total_PEN
pct_res_PEN   <- ss_res_PEN  / ss_total_PEN

pct_acr_PEN
pct_ompf_PEN
pct_int_PEN 
pct_evo_PEN
pct_res_PEN


#Streptomycin
#Ans_Mut_and 10-day clones

#Ans_Mut_and 10-day clones
options(contrasts = c("contr.sum", "contr.poly"))

AB_Mutants_STR<-AB_Mutants[which(AB_Mutants$Drug=="STR"),]
model_STR <- lm(Difference ~ Acr_AB_Background * OmpF_Background + Evolved_Clone, data = AB_Mutants_STR)
type3_anova_STR <- Anova(model_STR, type = "III")
print(type3_anova_STR)
variance_partition_STR <- eta_squared(type3_anova_STR, partial = TRUE,ci = 0.95)
print(variance_partition_STR)
summary(model_STR)

ss_acr_STR   <- type3_anova_STR["Acr_AB_Background", "Sum Sq"]
ss_ompf_STR  <- type3_anova_STR["OmpF_Background", "Sum Sq"]
ss_int_STR   <- type3_anova_STR["Acr_AB_Background:OmpF_Background", "Sum Sq"]
ss_evo_STR   <- type3_anova_STR["Evolved_Clone", "Sum Sq"]
ss_res_STR   <- type3_anova_STR["Residuals", "Sum Sq"]


ss_total_STR <- ss_acr_STR + ss_ompf_STR + ss_int_STR + ss_evo_STR + ss_res_STR

pct_acr_STR   <- ss_acr_STR  / ss_total_STR
pct_ompf_STR  <- ss_ompf_STR / ss_total_STR
pct_int_STR  <- ss_int_STR  / ss_total_STR
pct_evo_STR <- ss_evo_STR  / ss_total_STR
pct_res_STR   <- ss_res_STR  / ss_total_STR

pct_acr_STR
pct_ompf_STR
pct_int_STR 
pct_evo_STR
pct_res_STR

#Tetracycline
#Ans_Mut_and 10-day clones
options(contrasts = c("contr.sum", "contr.poly"))

AB_Mutants_TET<-AB_Mutants[which(AB_Mutants$Drug=="TET"),]
model_TET <- lm(Difference ~ Acr_AB_Background * OmpF_Background + Evolved_Clone, data = AB_Mutants_TET)
type3_anova_TET <- Anova(model_TET, type = "III")
print(type3_anova_TET)
variance_partition_TET <- eta_squared(type3_anova_TET, partial = TRUE,ci = 0.95)
print(variance_partition_TET)
summary(model_TET)

ss_acr_TET   <- type3_anova_TET["Acr_AB_Background", "Sum Sq"]
ss_ompf_TET  <- type3_anova_TET["OmpF_Background", "Sum Sq"]
ss_int_TET   <- type3_anova_TET["Acr_AB_Background:OmpF_Background", "Sum Sq"]
ss_evo_TET   <- type3_anova_TET["Evolved_Clone", "Sum Sq"]
ss_res_TET   <- type3_anova_TET["Residuals", "Sum Sq"]


ss_total_TET <- ss_acr_TET + ss_ompf_TET + ss_int_TET + ss_evo_TET + ss_res_TET

pct_acr_TET   <- ss_acr_TET  / ss_total_TET
pct_ompf_TET  <- ss_ompf_TET / ss_total_TET
pct_int_TET  <- ss_int_TET  / ss_total_TET
pct_evo_TET <- ss_evo_TET  / ss_total_TET
pct_res_TET   <- ss_res_TET  / ss_total_TET

pct_acr_TET
pct_ompf_TET
pct_int_TET 
pct_evo_TET
pct_res_TET


##Trimethoprim

#Ans_Mut_and 10-day clones
options(contrasts = c("contr.sum", "contr.poly"))

AB_Mutants_TMS<-AB_Mutants[which(AB_Mutants$Drug=="TMS"),]
model_TMS <- lm(Difference ~ Acr_AB_Background * OmpF_Background + Evolved_Clone, data = AB_Mutants_TMS)
type3_anova_TMS <- Anova(model_TMS, type = "III")
summary(model_TMS)

variance_partition_TMS <- eta_squared(type3_anova_TMS, partial = TRUE,ci = 0.95)
print(variance_partition_TMS)

ss_acr_TMS   <- type3_anova_TMS["Acr_AB_Background", "Sum Sq"]
ss_ompf_TMS  <- type3_anova_TMS["OmpF_Background", "Sum Sq"]
ss_int_TMS   <- type3_anova_TMS["Acr_AB_Background:OmpF_Background", "Sum Sq"]
ss_evo_TMS   <- type3_anova_TMS["Evolved_Clone", "Sum Sq"]
ss_res_TMS   <- type3_anova_TMS["Residuals", "Sum Sq"]


ss_total_TMS <- ss_acr_TMS + ss_ompf_TMS + ss_int_TMS + ss_evo_TMS + ss_res_TMS

pct_acr_TMS   <- ss_acr_TMS  / ss_total_TMS
pct_ompf_TMS  <- ss_ompf_TMS / ss_total_TMS
pct_int_TMS  <- ss_int_TMS  / ss_total_TMS
pct_evo_TMS <- ss_evo_TMS  / ss_total_TMS
pct_res_TMS   <- ss_res_TMS  / ss_total_TMS

pct_acr_TMS
pct_ompf_TMS
pct_int_TMS 
pct_evo_TMS
pct_res_TMS
