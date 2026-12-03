###Figure_3

#setwd("<Path To>/GitHub/Figure_3_S3_Table_2_3_S2")

###Figure 3AB Plot OmpF and AcrRAB Mutations

#BiocManager::install("trackViewer")
library(trackViewer)
library(cowplot)

##Draw acrRAB and mutations

features <- GRanges("chr1", IRanges(c(481254,484426,485761), 
                                    width=c(3150,1194,648),
                                    names=c("acrB","acrA","acrR")),
                    fill = c("#AA0000","#AA0000","#888888"),
                    height = c(0.2))
SNP <- c(485710,485630,485406,485341,485037,484367,484234,484228,484157,483406,483376,483368,483367,483352,483343,483332,483206,483183,483162,482834,482771,482720,482362,482035,481928,481927,481618,481615,481504)
SNPName<-c("Mut_1","Mut_2","Mut_3","Mut_4","Mut_5","Mut_6","Mut_7","Mut_8","Mut_9","Mut_10","Mut_11","Mut_12","Mut_13","Mut_14","Mut_15","Mut_16","Mut_17","Mut_18","Mut_19","Mut_20","Mut_21","Mut_22","Mut_23","Mut_24","Mut_25","Mut_26","Mut_27","Mut_28","Mut_29")
SNPCount<-c(1,1,1,3,1,2,1,1,1,1,1,1,1,1,1,1,3,1,1,1,2,1,1,1,1,2,1,1,2)
SNPType<-c("grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey","grey")
Populations <- GRanges("chr1", IRanges(SNP, width=1, names=(SNPName)),
                       color = (SNPType),
                       score = SNPCount)
ranges <- GRanges("chr1", IRanges(481000, 487000))


Populations$label.parameter.gp <- gpar(fontsize=10)

ranges$label.parameter.gp <- gpar(fontsize=10)

acrRAB_locus<-lolliplot(Populations, features,ranges,ylab="", yaxis=FALSE, xaxis.gp = gpar(fontsize = 10))

#Draw ompF and Mutations

ompF_features <- GRanges("chr1", IRanges(c(985894), 
                                         width=c(1089),
                                         names=c("ompF")),
                         fill = c("#0000AA"),
                         height = c(0.2))
ompF_SNP <- c(987098,986580,986579,986567,986549,986550)
ompF_SNPName<-c("Mut_1","Mut_2","Mut_3","Mut_4","Mut_5","Mut_6")
ompF_SNPCount<-c(2,12,4,16,1,1)
ompF_SNPType<-c("grey","grey","grey","grey","grey","grey")
ompF_Populations <- GRanges("chr1", IRanges(ompF_SNP, width=1, names=(ompF_SNPName)),
                            color = (ompF_SNPType),
                            score = ompF_SNPCount)
ompF_ranges <- GRanges("chr1", IRanges(985550, 987350))


ompF_Populations$label.parameter.gp <- gpar(fontsize=10)

ompF_ranges$label.parameter.gp <- gpar(fontsize=10)

ompF_locus<-lolliplot(ompF_Populations, ompF_features,ompF_ranges,ylab="", yaxis=FALSE, xaxis.gp = gpar(fontsize = 10))

#Figure 3C Antimicrobial Susceptibility Reconstructed Mutants
library(ggplot2)
library(ggpubr)
library(ggpattern)
library(dplyr)

AB_Mutants<- read.table("Mutants_10_day_AMR.txt",sep="\t",header=TRUE)
AB_Mutants

AB_Ans_only<-AB_Mutants[which(AB_Mutants$Background=="Ancestor"),]

AB_Ans_Drug<-AB_Ans_only %>% group_by(Drug) %>% summarise(mean.drug=mean(Difference))
AB_Mutants

AB_Mutants$Clone<-factor(AB_Mutants$Clone,levels=c("Ancestor","403-FR-A","403-FR-B","408-FR-A","408-FR-B","ompF","AcrB","AcrB/OmpF"))
AB_Mutants$Background<-factor(AB_Mutants$Background,levels=c("Ancestor","P403","P408","ompF","AcrB","AcrB/OmpF"))

AB_Mutants

Test.compare <- list(c("P403","AcrB/OmpF"),c("P408","AcrB"), c("Ancestor","AcrB"), c("Ancestor","ompF"), c("Ancestor","AcrB/OmpF"))
compare_means(data=AB_Mutants,Difference~Background,comparisons = Test.compare,method = "t.test",p.adjust.method = "holm")

AB_Mutants %>% group_by(Drug, Background) %>% summarise(clone_count=n())

ggplot(data=AB_Mutants, aes(x=Background,y=Difference,group=Background,fill=Background,pattern=Background))+
  #geom_point(alpha=0.4)+
  #geom_boxplot(color="black", alpha=0.4)+
  #stat_summary(fun = "mean", geom = "point", size=3, pch=21, color="black")+
  stat_summary(fun = "mean", geom = "bar", color="black", alpha=1)+
  stat_summary(fun = "mean",geom = ggpattern::GeomColPattern, pattern = "stripe", color="black",pattern_spacing=0.2,pattern_size=0.5,aes(pattern_color=Background,pattern_fill = Background))+
  stat_summary(fun.data = "mean_cl_boot", geom = "errorbar", width=0.2, color="black")+
  geom_hline(data=AB_Ans_Drug, aes(yintercept=mean.drug),color="black",size=0.7, linetype="dashed")+
  stat_compare_means(comparisons = Test.compare,label.y = c(19,18,22,21,23),size=2.5,method = "t.test",p.adjust.method = "holm")+
  scale_y_continuous(limits=c(0,24))+
  scale_fill_manual(values=c("#888888","#f68b26","#f68b26","#0999aa","#f68b26","#f68b26"),name="Strain")+
  scale_pattern_color_manual(values=c("#888888","#0999aa","#f68b26","#0999aa","#f68b26","#0999aa"))+
  scale_pattern_fill_manual(values=c("#888888","#0999aa","#f68b26","#0999aa","#f68b26","#0999aa"))+
  #xlab("Genotypes")+
  ylab("Radius of Clearence (mm)")+
  theme_bw()+
  theme(axis.text.x = element_text(angle=45,hjust=1), panel.grid.minor = element_blank(),panel.grid.major = element_blank(),axis.title.x = element_blank(),legend.position = "none")+
  facet_grid(~Drug)


#Figure 3D Plot Selection Rate for Reconstructed Mutants.

library(readr)
library(ggplot2)
library(ggpubr)
library(ggpattern)
library(reshape2)
library(cowplot)
library(dbplyr)
library(scales)
library(BSDA)
library(tidyverse)


acrB_ompF_comp_data<-read.table("Mutant_Competition_Data_New.txt", sep="\t", header=TRUE)
acrB_ompF_comp_data

acrB_ompF_comp_data$Mutant <- factor(acrB_ompF_comp_data$Mutant, levels = c("ompF", "acrB", "ompF/acrB"))


ggplot(data=acrB_ompF_comp_data, aes(x=Mutant, y=s, fill=Mutant,pattern=Mutant))+
  stat_summary(fun=mean, geom="bar", color="black")+
  stat_summary(fun = "mean",geom = ggpattern::GeomColPattern, pattern = "stripe", color="black",pattern_spacing=0.2,pattern_size=0.5,aes(pattern_color=Mutant,pattern_fill = Mutant))+
  stat_summary(fun.data = "mean_cl_boot", geom = "errorbar", color="black")+
  scale_fill_manual(values=c("#0F99AA","#F68B26","#F68B26"))+
  scale_pattern_color_manual(values=c("#0999aa","#f68b26","#0999aa"))+
  scale_pattern_fill_manual(values=c("#0999aa","#f68b26","#0999aa"))+
  geom_point(alpha=0.5)+
  ylab("Selection Rate (s)")+
  theme_bw()+
  theme(axis.text.x=element_text(angle=45,hjust=1),legend.position="none", panel.grid = element_blank())+
  facet_wrap(~DayPair)

###Table 3 - Calculation of Epistasis

##Error Propagation Epistasis
Mutant_Comp.selection<-acrB_ompF_comp_data %>% group_by(Mutant, DayPair) %>% summarise(avg.s=mean(s),se.s=(sd(s)/sqrt(n())))
Mutant_Comp.selection
Mutant_Comp.selection %>% filter(Mutant %in% c("ompF", "acrB")) %>% pivot_wider(names_from = Mutant, values_from = c(avg.s, se.s)) %>%  mutate(combined_mean = avg.s_ompF + avg.s_acrB,combined_se   = sqrt(se.s_ompF^2 + se.s_acrB^2))

##Timepoint 1
n_Exp_OmpF_AcrB_T1<- 3
mean_Exp_OmpF_AcrB_T1<- 0.0789
sd_Exp_OmpF_AcrB_T1<- 0.170 *sqrt(n_Exp_OmpF_AcrB_T1)

n_Obs_OmpF_AcrB_T1<- 3
mean_Obs_OmpF_AcrB_T1<- 0.895
sd_Obs_OmpF_AcrB_T1<- 0.170 *sqrt(n_Obs_OmpF_AcrB_T1)

tsum.test(
  mean.x = mean_Exp_OmpF_AcrB_T1, s.x = sd_Exp_OmpF_AcrB_T1, n.x = n_Exp_OmpF_AcrB_T1,
  mean.y = mean_Obs_OmpF_AcrB_T1, s.y = sd_Obs_OmpF_AcrB_T1, n.y = n_Obs_OmpF_AcrB_T1,
  var.equal = FALSE)

##Timepoint 10
n_Exp_OmpF_AcrB_T10<- 3
mean_Exp_OmpF_AcrB_T10<-  -0.868 
sd_Exp_OmpF_AcrB_T10<- 0.0860 *sqrt(n_Exp_OmpF_AcrB_T1)

n_Obs_OmpF_AcrB_T10<- 3
mean_Obs_OmpF_AcrB_T10<- 0.490
sd_Obs_OmpF_AcrB_T10<- 0.172 *sqrt(n_Obs_OmpF_AcrB_T1)

tsum.test(
  mean.x = mean_Exp_OmpF_AcrB_T10, s.x = sd_Exp_OmpF_AcrB_T10, n.x = n_Exp_OmpF_AcrB_T10,
  mean.y = mean_Obs_OmpF_AcrB_T10, s.y = sd_Obs_OmpF_AcrB_T10, n.y = n_Obs_OmpF_AcrB_T10,
  var.equal = FALSE)


#Figure 3E ---New
#Here Arrival_Time_for_Plotting has no mutation entered as 1000 for the purposes of plotting the data.

Mut_Timeline<- read.table("Mutant_Timeline_Data.txt",sep="\t",header=TRUE)
Mut_Timeline
Mut_Timeline$Treatment<-factor(Mut_Timeline$Treatment,levels=c("100-day","10-day","1-day"))

Mut_Timeline_10<-Mut_Timeline[which(Mut_Timeline$Treatment=="10-day"),]

Mut_10_plot<-ggplot(data=Mut_Timeline_10, aes(x=Arrival_Time_for_Plotting,y=Sample,group=Locus,color=Locus,shape=Locus,size=Locus))+
  geom_point()+
  scale_color_manual(values=c("#f68b26","#0999aa"),name="Locus")+
  scale_size_manual(values=c(2,1.5))+
  xlab("Arrival Time (d)")+
  ylab("10-day F/F Population")+
  scale_x_continuous(limits=c(0,1000))+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),legend.background = element_rect(color="black"),legend.position="none", axis.title=element_text(face="bold"), axis.text.y = element_text(size=8))

Mut_Timeline_1<-Mut_Timeline[which(Mut_Timeline$Treatment=="1-day"),]

Mut_1_plot<-ggplot(data=Mut_Timeline_1, aes(x=Arrival_Time_for_Plotting,y=Sample,group=Locus,color=Locus,shape=Locus,size=Locus))+
  geom_point()+
  scale_color_manual(values=c("#f68b26","#0999aa"),name="Locus")+
  scale_size_manual(values=c(2,1.5))+
  xlab("Arrival Time (d)")+
  ylab("1-day F/F Population")+
  scale_x_continuous(limits=c(0,1000))+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),legend.background = element_rect(color="black"),legend.position="none", axis.title=element_text(face="bold"), axis.text.y = element_text(size=8))


Mut_Timeline_100<-Mut_Timeline[which(Mut_Timeline$Treatment=="100-day"),]

Mut_100_plot<-ggplot(data=Mut_Timeline_100, aes(x=Arrival_Time_for_Plotting,y=Sample,group=Sample,color=Locus,shape=Locus, size=Locus))+
  geom_point()+
  scale_color_manual(values=c("#f68b26","#0999aa"),name="Locus")+
  scale_size_manual(values=c(2,1.5))+
  xlab("Arrival Time (d)")+
  ylab("100-day F/F Population")+
  scale_x_continuous(limits=c(0,1000))+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),legend.background = element_rect(color="black"),legend.position="none",axis.title=element_text(face="bold"), axis.text.y = element_text(size=8))
Mut_100_plot

plot_grid(Mut_1_plot,Mut_10_plot,Mut_100_plot,nrow=3)


####Supplemental Figure S3 - correllation between mutations
Mut_Timeline$Treatment <- factor(Mut_Timeline$Treatment , levels = c("1-day", "10-day", "100-day"))


Mut_TL_short<-reshape2::dcast(Mut_Timeline[-7], Sample+Treatment~Locus, value.var="Arrival_Time",  id_vars=c("Sample","Background", "Background2", "Treatment"))


ggplot(Mut_TL_short, aes(x=acrAB, y=ompF, col=Treatment))+
  geom_point()+
  geom_smooth(method="lm", se=FALSE, color="black",linetype="dashed")+
  stat_cor(method = "pearson", label.x = 100, label.y = 1100, color="black")+
  scale_color_manual(values=c("#DCBC77","#4e74aa","#bb6a8e"))+
  theme_bw()+
  facet_wrap(~Treatment)



