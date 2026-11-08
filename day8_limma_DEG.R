library(limma)
#1.读入数据
my_data <- read.csv("D:/Bioinformatics/GSE1009_log2_sorted.csv")
#2.前3个样本是Control，后3个是Disease
group <- factor(c("Control", "Control", "Control", "Disease", "Disease", "Disease"))
#3.构建设计矩阵
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
#4.构建对比(要找Disease相对于Control上调或下调的基因)
contrast.matrix<-makeContrasts(Disease-Control,levels = design)
#5.拟合线性模型
fit<-lmFit(my_data,design)
fit2<-contrasts.fit(fit,contrast.matrix)
fit2<-eBayes(fit2)#贝叶斯平滑，小样本找差异基因
#6.提取所有基因的统计结果
DEG<-topTable(fit2,coe=1,number = Inf)
head(DEG)
