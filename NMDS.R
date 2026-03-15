##=====博士期间--江苏省农田和对比样微生物群落组成差异分析--NMDS--以下为新代码--20240713

#加载???
library(vegan)#计算距离时需要
library(ggplot2)#绘图

setwd("C:/Users/Thinkpad/Desktop")

#====Bacteria====
otu_raw<-read.csv("CC1.csv",head=T,row.names = 1)

otu <- t(otu_raw)

otu.distance <- vegdist(otu, method = 'bray')
otu.distance
BC<-as.data.frame(as.matrix(otu.distance))
write.csv(BC,"16抽平.csv")


df_nmds <- metaMDS(otu.distance, k = 2)

df_nmds_stress <- df_nmds$stress
df_nmds_stress

#提取作图数据
df_points <- as.data.frame(df_nmds$points)


######
df_points<-read.csv("AA.csv",head=T,row.names = 1)
df_points=df_points[,c(1:2)]
#添加samp1es变量
# df_points$samples <- row.names(df_points)
df<-df_points
#修改列名
names(df_points)[1:2] <- c('NMDS1', 'NMDS2')
head(df_points)

# 添加分组数据并进行个性化展示

group <- read.csv("group.csv",head=T,row.names = 1)
#修改列名
colnames(group) <- c("samples","group")
#将绘图数据和分组合并
df <- merge(df_points,group,by="samples")
head(df)

合并表直接这里开始
#直接读入合并的表
AA <- read.csv("AA.csv",head=T,row.names = 1)
library(ggplot2)
#使用ggplot2包绘???
color=c("#2ECC71","#1E88E5","#B67350")
p1<-ggplot(data=AA,aes(x=NMDS1,y=NMDS2))+
  theme_bw()+#主题设置
  geom_point(aes(color = factor(group,levels = c("upstream","midstream","downstream")), shape = factor(group,levels = c("upstream","midstream","downstream"))), size=3)+
  theme(panel.grid = element_blank())+
  geom_vline(xintercept = 0,lty="dashed", linewidth = 0.5, color = 'grey50')+
  geom_hline(yintercept = 0,lty="dashed", linewidth = 0.5, color = 'grey50')+
  stat_ellipse(data=AA,
               geom = "polygon",level=0.95,
               linetype = 2,size=0.5,
               aes(fill=factor(group,levels = c("upstream","midstream","downstream"))),
               alpha=0.2)+
  guides(shape=guide_legend(title = "group"),color=guide_legend(title = "group"),fill=guide_legend(title = "group"))+
  scale_color_manual(values = color) +
  scale_fill_manual(values = color)+
  theme(axis.title.x=element_text(size=12),
        axis.title.y=element_text(size=12,angle=90),
        axis.text.y=element_text(size=10),
        axis.text.x=element_text(size=10),
        panel.grid=element_blank())+
  theme(legend.position = c(0.86,0.86))
p1


library(ggpubr)
library(ggsignif)
# 绘制y轴为PC2值的分组箱线???
p2 <- ggplot(AA,aes(x = factor(group,levels = c("upstream","midstream","downstream")),y=NMDS2))+  
  stat_boxplot(geom = "errorbar", width=0.1,size=0.5)+
  geom_boxplot(aes(fill=group), 
               outlier.colour="white",size=0.5)+
  theme(panel.background =element_blank(), 
        axis.line=element_line(color = "white"),
        axis.text.y = element_blank(),
        panel.grid = element_blank(),
        axis.ticks = element_blank(),
        legend.position = 'none')+
  xlab("") + ylab("")+
  scale_fill_manual(values=c("#B67350","#1E88E5","#2ECC71"))+
  geom_signif(comparisons = list(c("upstream","midstream"),c("midstream","downstream"),c("upstream","downstream")),
              map_signif_level = T, 
              test = t.test, 
              y_position = c(1.20,1.40,1.6),
              tip_length = c(c(0,0),
                             c(0,0),
                             c(0,0)),
              size=0.8,color="black")
p2
# 绘制y轴为PC1值的分组箱线???
p3 <- ggplot(AA,aes(x = factor(group,levels = c("upstream","midstream","downstream")),y=NMDS1))+
  stat_boxplot(geom = "errorbar", width=0.1,size=0.5)+
  coord_flip()+
  geom_boxplot(aes(fill=group), 
               outlier.colour="white",size=0.5)+
  theme(panel.background =element_blank(), 
        axis.line=element_line(color = "white"),
        axis.text.x = element_blank(),
        panel.grid = element_blank(),
        axis.ticks = element_blank(),
        legend.position = 'none')+
  xlab("") + ylab("")+
  scale_fill_manual(values=c("#B67350","#1E88E5","#2ECC71"))+
  geom_signif(comparisons = list(c("upstream","midstream"),c("midstream","downstream"),c("upstream","downstream")),
              map_signif_level = T,
              test = t.test,
              y_position = c(1.95,1.60,1.8),
              tip_length = c(c(0,0),
                             c(0,0),
                             c(0,0)),
              size=0.8,color="black")
p3


# ggpubr::ggarrange()函数对图进行拼接
ggarrange(p3, NULL, p1, p2, widths = c(7,3.5), heights = c(3.2,7.1), align = "hv")

ggsave("水体.pdf", width = 7.5, height = 6.5,units = "in")




#单独沉积物和水
#合并表格
######
AA<-read.csv("AA.csv",head=T,row.names = 1)





#使用ggplot2包绘???
color=c("#2ECC71","#8B4513")
p1<-ggplot(data=AA,aes(x=NMDS1,y=NMDS2))+
  theme_bw()+#主题设置
  geom_point(aes(color = factor(group,levels = c("Water","Sediment")), shape = factor(group,levels = c("Water","Sediment"))), size=3)+
  theme(panel.grid = element_blank())+
  geom_vline(xintercept = 0,lty="dashed", linewidth = 0.5, color = 'grey50')+
  geom_hline(yintercept = 0,lty="dashed", linewidth = 0.5, color = 'grey50')+
  stat_ellipse(data=AA,
               geom = "polygon",level=0.95,
               linetype = 2,size=0.5,
               aes(fill=factor(group,levels = c("Water","Sediment"))),
               alpha=0.2)+
  guides(shape=guide_legend(title = "group"),color=guide_legend(title = "group"),fill=guide_legend(title = "group"))+
  scale_color_manual(values = color) +
  scale_fill_manual(values = color)+
  theme(axis.title.x=element_text(size=12),
        axis.title.y=element_text(size=12,angle=90),
        axis.text.y=element_text(size=10),
        axis.text.x=element_text(size=10),
        panel.grid=element_blank())+
  theme(legend.position = c(0.17,0.17))
p1


library(ggpubr)
library(ggsignif)
# 绘制y轴为PC2值的分组箱线???
p2 <- ggplot(AA,aes(x = factor(group,levels = c("Water","Sediment")),y=NMDS2))+  
  stat_boxplot(geom = "errorbar", width=0.1,size=0.5)+
  geom_boxplot(aes(fill=group), 
               outlier.colour="white",size=0.5)+
  theme(panel.background =element_blank(), 
        axis.line=element_line(color = "white"),
        axis.text.y = element_blank(),
        panel.grid = element_blank(),
        axis.ticks = element_blank(),
        legend.position = 'none')+
  xlab("") + ylab("")+
  scale_fill_manual(values=c("#8B4513","#2ECC71"))+
  geom_signif(comparisons = list(c("Water","Sediment")),
              map_signif_level = T, 
              test = t.test, 
              y_position = c(1.20,1.40),
              tip_length = c(c(0,0),
                             c(0,0)),
              size=0.8,color="black")
p2
# 绘制y轴为PC1值的分组箱线???
p3 <- ggplot(AA,aes(x = factor(group,levels = c("Water","Sediment")),y=NMDS1))+
  stat_boxplot(geom = "errorbar", width=0.1,size=0.5)+
  coord_flip()+
  geom_boxplot(aes(fill=group), 
               outlier.colour="white",size=0.5)+
  theme(panel.background =element_blank(), 
        axis.line=element_line(color = "white"),
        axis.text.x = element_blank(),
        panel.grid = element_blank(),
        axis.ticks = element_blank(),
        legend.position = 'none')+
  xlab("") + ylab("")+
  scale_fill_manual(values=c("#8B4513","#2ECC71"))+
  geom_signif(comparisons = list(c("Water","Sediment")),
              map_signif_level = T,
              test = t.test,
              y_position = c(1.95,1.60),
              tip_length = c(c(0,0),
                             c(0,0)),
              size=0.8,color="black")
p3


# ggpubr::ggarrange()函数对图进行拼接
ggarrange(p3, NULL, p1, p2, widths = c(7,3.5), heights = c(3.2,7.1), align = "hv")

ggsave("z游水+沉积物.pdf", width = 7.5, height = 6.5,units = "in")
