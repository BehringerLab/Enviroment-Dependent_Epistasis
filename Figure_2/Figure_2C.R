library("ggplot2")
library("dplyr")
library("ggpubr")

#setwd("<Path to>/GitHub/Figure_2")

AMR_Clones<- read.table("Evolved_Clones_AMR.txt",sep="\t",header=TRUE)
AMR_Clones

AMR_Clones$Background<-factor(AMR_Clones$Background,levels=c("Ancestor","P103","P108","P403","P408","P503","P508"))
AMR_Clones_Ans_only<-AMR_Clones[which(AMR_Clones$Background=="Ancestor"),]

AMR_Clones_Ans_Drug<-AMR_Clones_Ans_only %>% group_by(Drug) %>% summarise(mean.drug=mean(Difference))

AMR_Clones$Clone<-factor(AMR_Clones$Clone,levels=c("Ancestor","103-FR-A","103-FR-B","108-FR-A","108-FR-B","403-FR-A","403-FR-B","408-FR-A","408-FR-B","503-FR-A","503-FR-B","508-FR-A","508-FR-B"))

ggplot(data=AMR_Clones, aes(x=Clone,y=Difference,group=Clone,fill=Background))+
  #geom_point(alpha=0.4)+
  #geom_boxplot(color="black", alpha=0.4)+
  #stat_summary(fun = "mean", geom = "point", size=3, pch=21, color="black")+
  stat_summary(fun = "mean", geom = "bar", color="black", alpha=1)+
  stat_summary(fun.data = "mean_cl_boot", geom = "errorbar", width=0.2, color="black")+
  #stat_pwc(ref.group = "Ancestor",label="p.format",size=0.5,label.size=2.5,method = "t.test",p.adjust.method = "holm")+
  #stat_pwc(ref.group = "1"Ancestor,label="p.adj",y.position = c(18,19,20,21,22,23),size=0.5,label.size=2.5,method = "t.test",p.adjust.method = "holm")+
  geom_hline(data=AMR_Clones_Ans_Drug, aes(yintercept=mean.drug),color="black",size=0.7, linetype="dashed")+
  #scale_color_manual(values=c("#888888","#E69F00","#E69F00","#56b4e9","#56b4e9","#009e73","#009e73"),name="Strain")+
  scale_fill_manual(values=c("#888888","#DCBC77","#DCBC77","#4e74aa","#4e74aa","#bb6a8e","#bb6a8e"),name="Strain")+
  scale_y_continuous(limits=c(0,23))+
  ylab("Radius of Clearence (mm)")+
  #scale_x_discrete(breaks=c("Ancestor","P103","P108","P403","P408","P503","P508"),labels=c("WT","1-day Pop A","1-day Pop B","10-day Pop A","10-day Pop B","100-day Pop A","100-day Pop B"))+
  theme_bw()+
  theme(axis.text.x = element_text(angle=45,hjust=1,size=6), panel.grid.minor = element_blank(),panel.grid.major = element_blank(),axis.title.x = element_blank(),legend.position = "none")+
  facet_grid(~Drug)


compare_means(data=AMR_Clones,Difference~Evo_Round_1, group.by = "Drug", ref.group = "Ancestor", method="t.test",p.adjust.method = "holm")

###Test for Normality
ERY<-AMR_Clones[which(AMR_Clones$Drug=="ERY"),]
NAL<-AMR_Clones[which(AMR_Clones$Drug=="NAL"),]
PEN<-AMR_Clones[which(AMR_Clones$Drug=="PEN"),]
STR<-AMR_Clones[which(AMR_Clones$Drug=="STR"),]
TET<-AMR_Clones[which(AMR_Clones$Drug=="TET"),]
TMS<-AMR_Clones[which(AMR_Clones$Drug=="TMS"),]


ERY %>%
  group_by(Background) %>%
  summarise(
    w_statistic = shapiro.test(Difference)$statistic,
    p_value = shapiro.test(Difference)$p.value
  )

NAL %>%
  group_by(Background) %>%
  summarise(
    w_statistic = shapiro.test(Difference)$statistic,
    p_value = shapiro.test(Difference)$p.value
  )

STR %>%
  group_by(Background) %>%
  summarise(
    w_statistic = shapiro.test(Difference)$statistic,
    p_value = shapiro.test(Difference)$p.value
  )

TET %>%
  group_by(Background) %>%
  summarise(
    w_statistic = shapiro.test(Difference)$statistic,
    p_value = shapiro.test(Difference)$p.value
  )

TMS %>%
  group_by(Background) %>%
  summarise(
    w_statistic = shapiro.test(Difference)$statistic,
    p_value = shapiro.test(Difference)$p.value
  )


