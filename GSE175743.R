rm(list = ls())

setwd("F://GSE175743")
#library(remotes)
#install_version("ggplot2", version = "3.5.2", repos = "https://cran.r-project.org")
library(ggplot2)
library(Seurat)

#1
# 加载stringr包
library(stringr)# 加载所有的样本
sample_list = c(basename(list.dirs("F://GSE175743_RAW",recursive = F)))
#Object_list = list()

filedir = str_c("F://GSE175743_RAW//",sample_list)

counts <- Read10X(data.dir = filedir)
a = CreateSeuratObject(counts, min.cells=3,min.features=200)
dim(a)   #查看基因数和细胞总数
table(a@meta.data$orig.ident)  #查看每个样本的细胞数

#Seuratall<-Acaca
#rm(list="scRNA1")
#此处需要将tissue导入
#saveRDS(a,file = "a_01.RDS")
#a<-readRDS( file = "./a_01.RDS")
#细胞总数9499

library(dplyr)
#library(Seurat)
library(patchwork)
library(Hmisc)
packageVersion("Seurat")
packageVersion("Matrix")
library(data.table)

a$day=ifelse(a$orig.ident == "1"|a$orig.ident == "2", "day7", 
             ifelse(a$orig.ident == "3"|a$orig.ident == "4", "day21","day44"))
#Idents(a)=a$group

#细胞过滤
# 添加线粒体基因的比例,加到meta.data里面的percent.mt
a[["percent.mt"]] <- PercentageFeatureSet(a, pattern = "^mt-") #mt鼠
Hb.genes <- c("Hba-a1","Hba-a2","Hbb-b1","Hbb-y","Hbb-bh1","Hba-x")
Hb_m <- match(Hb.genes, rownames(a@assays$RNA)) ##匹配，看有多少红细胞基因在数据里，得到的是位置
Hb.genes <- rownames(a@assays$RNA)[Hb_m]
Hb.genes <- Hb.genes[!is.na(Hb.genes)]  ##提取基因的表达量，并删除NA
a[["percent.Hb"]]<-PercentageFeatureSet(a, features=Hb.genes) 

a$dummy<-"all"

VlnPlot(a, 
        features = c("nFeature_RNA",
                     "nCount_RNA", 
                     "percent.mt",
                     "percent.Hb"), 
        ncol = 2,
        pt.size = 0.25,group.by = "dummy")
plot1 <- FeatureScatter(a,  feature1 = "nCount_RNA",  feature2 = "percent.mt")+
  theme(legend.position = "none") 
plot2 <- FeatureScatter(a,  feature1 = "nCount_RNA",  feature2 = "nFeature_RNA")
plot1+plot2

# 筛选cells and features
a <- subset(a, subset = nFeature_RNA > 250 & nCount_RNA > 100 & nCount_RNA < 20000 & percent.mt < 10 & percent.Hb < 0.001)


library(ggplot2)
# 可视化QC
VlnPlot(a, 
        features = c("nFeature_RNA", 
                     "nCount_RNA", 
                     "percent.mt"), 
        ncol = 3,pt.size = 0.1)  
plot1 <- FeatureScatter(a,  feature1 = "nCount_RNA",  feature2 = "percent.mt")+
  theme(legend.position = "none") 
plot2 <- FeatureScatter(a,  feature1 = "nCount_RNA",  feature2 = "nFeature_RNA")
plot1+plot2

saveRDS(a,file = "a_02.RDS")
#a<-readRDS(file = "a_02.RDS")
#细胞总数9076


#normalize data
a <- NormalizeData(a, normalization.method = "LogNormalize", scale.factor = 10000)
a <- FindVariableFeatures(a, selection.method = "vst", nfeatures = 2000)
{#先前发现HVG存在G2M与S期基因，需要手动去除
  mouse_g2m_genes <- c(
    "Hmgb2", "Cdk1", "Nusap1", "Ube2c", "Top2a", "Ndc80", "Cks2", "Cks1b",
    "Aurkb", "Tpx2", "Cenpf", "Lbr", "Ckap2l", "Ckap2", "Cenpe", "Cdca3",
    "Cdc20", "Ttk", "Kif11", "Kif20a", "Rangap1", "Ncapd2", "Smc4", "Ccnb2",
    "Ckap5", "Aurka", "Bub1", "Bub1b", "Kif2c", "Kif23", "Rab6a", "Anln",
    "Lgals3bp", "Cbx5", "Cenpa", "Esco2", "Pimreg", "Sgo1", "Cdc25c" #, "Mki67" #后续研究需要
  )
  mouse_s_genes <- c(
    "Mcm5", "Pcna", "Tyms", "Fen1", "Mcm2", "Mcm4", "Rrm1", "Ung", 
    "Gins2", "Mcm6", "Cdca7", "Dtl", "Prim1", "Uhrf1", "Cenpu", "Hells",
    "Rrm2", "Nasp", "Rad51ap1", "Wdr76", "Slbp", "Ccne2", "Ubr7", "Pold3",
    "Msh2", "Atad2", "Rad51", "Rrm2", "Cdc45", "Cdc6", "Exo1", "Tipin",
    "Donson", "Blm", "Pola1", "Chaf1b", "Brip1", "E2f8"
  )
  intersect(mouse_g2m_genes, VariableFeatures(Acaca))
  intersect(mouse_s_genes, VariableFeatures(Acaca))
  hvg <- VariableFeatures(Acaca)
  cell_cycle_genes <- union(mouse_s_genes, mouse_g2m_genes)
  hvg_filtered <- setdiff(hvg, cell_cycle_genes)
  VariableFeatures(Acaca) <- hvg_filtered}


# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(a), 10)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(a)+theme(legend.position = "none")
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1+plot2

saveRDS(a, file = "a_03.RDS")
#Acaca<-readRDS( file = "./a_03.RDS")


g2m_genes<-cc.genes$g2m.genes #获取G2M期marker基因
head(g2m_genes)
g2m_genes<-g2m_genes %>%tolower() %>% capitalize()

s_genes<-cc.genes$s.genes #获取S期marker基因
s_genes<-s_genes %>%tolower() %>% capitalize()

g2m_genes<-CaseMatch(search = g2m_genes,match = rownames(Acaca)) #提取a矩阵中的G2M期marker基因
s_genes<-CaseMatch(search = s_genes,match = rownames(Acaca)) #提取a矩阵中S期marker基因


#通过提取到的g2m期基因和s期基因，使用CellCycleScoring函数，对Acaca进行细胞周期评分
a<-CellCycleScoring(a,g2m.features = g2m_genes,s.features = s_genes,set.ident = T)
head(a[[]])

#visualize
RidgePlot(a,features = c(top10),ncol = 2) #基因选top10的

#saveRDS(a, file = "a_04.RDS")
#Acaca<-readRDS( file = "./Acaca_04.RDS")

{
  # 周期评分与RNA量的关系
  FeatureScatter(a, feature1 = "S.Score", feature2 = "G2M.Score", 
                 group.by = "Phase", pt.size = 0.5)
  
  
  all.genes <- rownames(a)
  #Acaca <- ScaleData(Acaca, features = all.genes)
  a <- ScaleData(a,vars.to.regress = c("S.Score", "G2M.Score"))
  
  #a<-RunPCA(a,features = c(s_genes,g2m_genes)) #确认校正后周期基因是否不再主导变异（理想情况：PC1/2无周期阶段分离）。
  a<-RunPCA(a,features = VariableFeatures(object = a)
                #,npcs = 100
  ) #需利用高变基因的全局信号，避免仅关注周期相关变异。
  
  
  DimPlot(a,group.by = "Phase",reduction = "pca")
  
  # Examine and visualize PCA results a few different ways
  print(a[["pca"]], dims = 1:5, nfeatures = 5)
  VizDimLoadings(a, dims = 1:2, reduction = "pca")
  DimPlot(a,reduction = "pca")
  DimPlot(a,group.by = "day")
}


{
  library(devtools)
  #install_github("immunogenomics/harmony")
  library(harmony)
  library(cowplot)
  #remove.packages("Matrix")
  #remotes::install_version("Matrix", version = "1.6-1.1")
  packageVersion("Matrix")
  
  options(repr.plot.height=2.5,repr.plot.width=6)
  data<-data %>%
    RunHarmony("patient_ID", plot_convergence = TRUE, 
               lambda = 1)
  #harmony converged after 8 iterations
  #Harmony运行后数据在data@reductions$harmony
  #使用Embeddings访问新的Harmony embeddings
  #harmony_embeddings<-Embeddings(data,'harmony')
  #harmony_embeddings[1:5,1:5]
  
  #降维聚类
  data <- data %>%
    RunUMAP(reduction = "harmony", dims = 1:30,n.neighbors = 30L) %>%
    FindNeighbors(reduction = "harmony", dims = 1:20) %>% 
    FindClusters(resolution = 1.2) %>%
    identity()
  
  ##作图
  #确认数据集在Harmony运行之后的前两个维度得到很好整合
  options(repr.plot.height=5,repr.plot.width=12)
  p1<-DimPlot(object = data,reduction = "harmony",pt.size = .1,group.by = "orig.ident")
  p2<-VlnPlot(object = data,features = "harmony_1",group.by = "orig.ident",pt.size = .1)
  plot_grid(p1,p2)
  
  p <- DimPlot(data, reduction = "umap", 
               group.by = "RNA_snn_res.1.2",   
               pt.size=0.5, label = TRUE,repel = TRUE)+theme(
                 axis.line = element_blank(),
                 axis.ticks = element_blank(),axis.text = element_blank()
               )
  p <-p+ theme(legend.position = "none",
               title = element_blank())
  p
  
  
  saveRDS(data, file = "data_06.RDS")
  #data<-readRDS( file = "data_06.RDS")
}

#DimHeatmap(Acaca, dims = 1, cells = 500, balanced = TRUE)
DimHeatmap(a, dims = 1:15, cells = 500, balanced = TRUE)
ElbowPlot(a,ndims=20) #计算数据维度
#Acaca <- JackStraw(Acaca, num.replicate = 100, dims = 20)
#Acaca <- ScoreJackStraw(Acaca, dims = 1:20)
#JackStrawPlot(Acaca, dims = 1:20)  # 选择p值显著的PC

saveRDS(a, file = "a_06.RDS")
#a<-readRDS( file = "a_06.RDS")

Idents(a)<-a$day
#UMAP
a <- RunUMAP(a, dims = 1:15, label = T)
#head(Acaca@reductions$umap@cell.embeddings) # 提取UMAP坐标值。
#note that you can set `label = TRUE` or use the LabelClusters function to help label individual clusters
p1 <- DimPlot(a, reduction = "umap",label = F)
DimPlot(a, reduction = "umap",group.by="Phase")+p1
#DimPlot(a, reduction = "umap",group.by="Phase")+p1+FeaturePlot(Acaca,features = "Mki67")

a <- FindNeighbors(a,dims = 1:15)


#install.packages("clustree")
library(clustree)
a <- FindClusters(
  object = a,
  resolution = c(seq(.1,.8,.1))
) #可以看到不同的resolution ，分群的变化情况
clustree(a@meta.data, prefix = "RNA_snn_res.")
colnames(a@meta.data)

a <- FindClusters(a,resolution = 0.2)
DimPlot(a, reduction = "umap",label = T)+DimPlot(a,reduction = "umap",group.by = "day")
head(Idents(a),5)

a.markers <- FindAllMarkers(a, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(a.markers,file = "/a.markers_dim15res0.2.csv")

saveRDS(a, file = "/a_07.RDS")
#a<-readRDS( file = "a_07.RDS")


library(tidyverse)
# find markers for every cluster compared to all remaining cells, report only the positive
CD4T.markers<-c(
  "Tcf7","Sell","Ccr7","Lef1","Il7r", #naive
  "Il7r","Cxcr4","Cd44","Gzmk","Cxcr3", #Tem
  "Tbx21","Ifng","Cxcr3","Stat4","Il12rb2", #Th1
  "Gata3","Il4","Il5","Il13","Irf4","Stat6", #Th2
  "Rorc","Il17a","Il22","Ccr6","Stat3","Batf", #Th17
  "Foxp3","Il2ra","Ctla4","Ikzf2","Tnfrsf18","Tigit","Lag3", #Treg
  "Bcl6","Pdcd1","Cxcr5","Il21","Tox","Icos","Batf", #Tfh
  "Cd69","Itgae","Cxcr6","Zfp683","Klf2" #Trm
)
VlnPlot(a,features = unique(c(CD4T.markers)),pt.size = 0,ncol = 4)

genes_tfh <- c("Tcf7", "Asap1", "Nt5e", "Rgs10", "Tnfsf8", "Cxcr4", "Cxcr5", "Bcl6", "S100a11")
genes_th1 <- c("Ephx1", "Ccr5", "Ahnak", "Plek", "S100a4", "Ifngr1", "Lgals3", "Gzmb", "Cxcr6", "Nkg7", "Chsy1")
FeaturePlot(a,features = genes_tfh,cols = c("lightgray", "blue"))
FeaturePlot(a,features = genes_th1,cols = c("lightgray", "red"))

define_gene<-unique(c("Ptprc","Cd3d","Cd4",
                      "Tbx21","Ifng","Cxcr3","Stat4","Il12rb2", #Th1
                      "Bcl6","Pdcd1","Cxcr5","Il21","Tox","Icos","Batf" #Tfh
                      #"Tcf7","Sell","Ccr7","Lef1","Il7r"
))
DotPlot(a,features = define_gene)+
  scale_color_gradientn(
    colours = c("#FFF7EC", "#FEE8C8", "#FDBB84", "#E6550D", "#A63603"),  # 添加中间过渡
    values = scales::rescale(c(0, 0.3, 0.6, 0.8, 1))
  )+
  theme(axis.text.x = element_text(angle = 45,hjust = 1))
  
#AUC
library(AUCell)
library(msigdbr) #提供基因集
DefaultAssay(Acaca) <- "RNA"

# 手动输入基因向量，并转为list形式 
Th1_marker_score <- list(c(
  "Ephx1","Ccr5","Ahnak","Plek","Ifng","S100a4","Ifngr1","Lgals3","Gzmb","Cxcr6","Nkg7","Chsy1" 
))
Tfh_marker_score <- list(c(
  "Tcf7","Asap1","Nt5e","Rgs10","Tnfsf8","Cxcr4","Cxcr5","Bcl6","Ifng","S100a11" 
))

#直接使用文件中基因向量，并转为list形式
#Mus_KEGG = msigdbr(species = "Mus musculus",
#                     category = "C2",
#                     #subcategory = "KEGG"
#                   ) %>% 
#  dplyr::select(gs_name,gene_symbol)#这里可以选择gene symbol，也可以选择ID
#Mus_KEGG_Set = Mus_KEGG %>% split(x = .$gene_symbol, f = .$gs_name)#基因集是list

#随意选择其中一条通路，转为list
#Th1_marker_score <- list(Mus_KEGG_Set$KEGG_WNT_SIGNALING_PATHWAY)

a <- AddModuleScore(a,
                        features = Tfh_marker_score,
                        #ctrl = 100,
                        name = "Tfh_marker_feature")
head(a@meta.data)
#这里就得到了基因集评分结果，但是注意列名为 _features1
colnames(a@meta.data)[21] <- 'Tfh_marker_feature'

a <- AddModuleScore(a,
                        features = Th1_marker_score,
                        #ctrl = 100,
                        name = "Th1_marker_feature")
head(a@meta.data)
#这里就得到了基因集评分结果，但是注意列名为 _features1
colnames(a@meta.data)[22] <- 'Th1_marker_feature'

library(ggplot2)
Tfh<- FetchData(a,vars = c("UMAP_1","UMAP_2","Tfh_marker_feature"))
pTfh <- ggplot(Tfh,aes(x = UMAP_1,y =UMAP_2,colour = Tfh_marker_feature))+
  geom_point(size = 1)+scale_color_gradientn(values = seq(0,1,0.2),
                                             colours = c("#D4DFF1","#94B3DF","#5392CE"))
P7<-pTfh + theme_classic() + 
  labs(title = "Tfh_marker_feature")+
  theme(plot.title = element_text(size = 18,hjust = 0.5),
        panel.grid.major = element_blank(),panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.title = element_blank(),
        axis.text = element_text(size = 14),axis.title = element_text(size = 16)
  )


Th1<- FetchData(a,vars = c("UMAP_1","UMAP_2","Th1_marker_feature"))
pTh1 <- ggplot(Th1,aes(x = UMAP_1,y =UMAP_2,colour = Th1_marker_feature))+
  geom_point(size = 1)+scale_color_gradientn(values = seq(0,1,0.2),
                                             colours = c("#E8DAEB","#CDA3CB","#B266A5"))
P8<-pTh1 + theme_classic() + 
  labs(title = "Th1_marker_feature")+
  theme(plot.title = element_text(size = 18,hjust = 0.5),
        panel.grid.major = element_blank(),panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.title = element_blank(),
        axis.text = element_text(size = 14),axis.title = element_text(size = 16)
  )

P7+P8


FeaturePlot(
  a,
  features = c("Tfh_marker_feature","Th1_marker_feature"),
  blend = TRUE,  # 混合显示两种颜色
  cols = c("#5392CE", "#CC3333")
)

# 手动绘制小提琴图
library(ggplot2)
plot_data <- FetchData(a, vars = c("Tfh_marker_feature", "Th1_marker_feature", "ident"))
ggplot(plot_data) +
  geom_violin(aes(x = ident, y = Tfh_marker_feature, fill = "Tfh")) +
  geom_violin(aes(x = ident, y = Th1_marker_feature, fill = "Th1"), 
              position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = c(Tfh = "#3366CC", Th1 = "#CC3333"))+theme_classic()


#VlnPlot(Acaca,features = c("Cd19","Cd80"),pt.size = 0,ncol = 2)
#FeaturePlot(Acaca,features = "Acaca")+VlnPlot(Acaca,features = c("Acaca"),pt.size = 0,group.by = "group")


new.cluster.ids <- c(rep("TFH",2), rep("TH1",5), rep("TFH",3))
names(new.cluster.ids) <- levels(a)
a <- RenameIdents(a, new.cluster.ids)
DimPlot(a, reduction = "umap", label = F, pt.size = 0.5,cols = c("TH1"= "#CC3333",
                                                                     "TFH"= "#5392CE",
                                                                     "c3_Tcm_Sell"="#FFD92F")) #+ NoLegend()
saveRDS(a, file = "/a_08.RDS")
#a<-readRDS( file = "/a_08.RDS")



# 假设我们要对  T细胞进一步细分
day7 <- subset(a, subset=day == "day7")  # 按cluster ID提取
DimPlot(day7,reduction = "umap")

# 重新标准化数据（重要！）
day7 <- NormalizeData(day7, normalization.method = "LogNormalize", scale.factor = 1e4) 
day7 <- FindVariableFeatures(day7, selection.method = 'vst', nfeatures = 2000)
# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(day7), 10)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(day7)+theme(legend.position = "none")
plot2 <- LabelPoints(plot = VariableFeaturePlot(day7), points = top10, repel = TRUE)
plot1+plot2

day7 <- ScaleData(day7#, vars.to.regress = "percent.mt"
)
day7 <- RunPCA(day7, features = VariableFeatures(object = day7)) 
DimPlot(day7,reduction = "pca")

DimHeatmap(day7, dims = 1:15, cells = 500, balanced = TRUE)
ElbowPlot(day7,ndims=20) #计算数据维度
day7 <- RunUMAP(day7, dims = 1:14)
DimPlot(day7, reduction = 'umap')

day7 <- FindNeighbors(day7, dims = 1:14)
day7 <- FindClusters(
  object = day7,
  resolution = c(seq(.1,.8,.1))
) #可以看到不同的resolution ，分群的变化情况
clustree(day7@meta.data, prefix = "RNA_snn_res.",)
day7 <- FindClusters(day7, resolution = 0.3)
# Look at cluster IDs of the first 5 cells
head(Idents(day7), 5)
table(day7$seurat_clusters) 

DimPlot(day7, reduction = 'umap',label = T)



genes_to_check = c("Bcl6","Pdcd1","Cxcr5","Il21","Tox","Icos","Batf" #Tfh
)
#DotPlot(Tfh, group.by = 'seurat_clusters',
#        features = unique(genes_to_check)) + RotatedAxis()
FeaturePlot(day7,features = unique(genes_to_check))
#FeaturePlot(day7,features = "Acaca")

day7.markers <- FindAllMarkers(day7, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(day7.markers,file = "day7.markers.csv")
#DimPlot(day7,reduction = "umap")

saveRDS(day7, file = "./day7_01.RDS")
#day7<-readRDS( file = "./day7_01.RDS")
#细胞数量2108

day7$group<- Idents(day7)
define_gene<-unique(c("Ptprc","Cd3d","Cd4",
                      "Tbx21","Ifng","Cxcr3","Stat4","Il12rb2", #Th1
                      "Bcl6","Pdcd1","Cxcr5","Il21","Tox","Icos","Batf" #Tfh
                      #"Tcf7","Sell","Ccr7","Lef1","Il7r"
))
DotPlot(day7,features = define_gene,group.by = "group")+
  scale_color_gradientn(
    colours = c("#FFF7EC", "#FEE8C8", "#FDBB84", "#E6550D", "#A63603"),  # 添加中间过渡
    values = scales::rescale(c(0, 0.3, 0.6, 0.8, 1))
  )+
  theme(axis.text.x = element_text(angle = 45,hjust = 1))

new.cluster.ids <- c(rep("TH1",4),rep("TFH",3),"TH1"
)

names(new.cluster.ids) <- levels(day7)
day7 <- RenameIdents(day7, new.cluster.ids)
DimPlot(day7, reduction = "umap", label = F, pt.size = 0.5,cols = c("TH1"= "#CC3333",
                                                                    "TFH"= "#5392CE"
)) + labs(title = "day7")+
  theme(plot.title = element_text(hjust = 0.5, face = "bold") )#+ NoLegend()



FeaturePlot(day7,features = "Tfh_marker_feature",cols = c("lightgrey", "#5392CE"))
day7$clu<-Idents(day7)

saveRDS(day7, file = "day7_02.RDS")
#Tfh<-readRDS( file = "./Tfh_02.RDS")


#1+
# 加载必要的包
library(Seurat)
library(clusterProfiler)
library(org.Mm.eg.db)
library(msigdbr)
library(ReactomePA)
library(ggplot2)
library(openxlsx)
library(dplyr)
library(ggrepel)

# 0. 数据准备 ------------------------------------------------------------
# 假设已有Seurat对象 seurat_obj，且包含分组信息"group"（"AcKO"和"WT"）
#Tfh<-readRDS( file = "./Tfh_02(dim12res0.3).RDS")
#Idents(day7) <- "group"  # 设置分组变量

logfc.threshold=0.25
# 1. 差异表达分析 -------------------------------------------------------
deg <- FindMarkers(day7,
                   ident.1 = "TFH",
                   ident.2 = "TH1",
                   test.use = "wilcox",  # 默认方法
                   min.pct = 0.1,        # 在至少10%的细胞中表达
                   logfc.threshold = 0 # 对数倍变化阈值
)

# 添加基因符号列
deg$gene <- rownames(deg)

setwd("F://GSE175743//TFH_vs_TH1")
# 保存DEG结果
write.csv(deg, "DEG_results_all.csv", row.names = FALSE)
#deg<-read.csv("DEG_results_all.csv",header=T,row.names = 1)

# 2. 火山图可视化 -------------------------------------------------------
volcano_plot <- function(deg_df, 
                         title = "TFH vs TH1",
                         p_cutoff = 0.05,
                         lfc_cutoff = logfc.threshold) {
  
  deg_df <- deg_df %>%
    mutate(color = case_when(
      p_val_adj < p_cutoff & avg_log2FC > lfc_cutoff ~ "firebrick3",
      p_val_adj < p_cutoff & avg_log2FC < -lfc_cutoff ~ "navyblue",
      TRUE ~ "gray"
    ))
  
  top_up <- deg_df %>% 
    filter(color == "firebrick3") %>% 
    arrange(p_val_adj) #%>% 
  #head(10)
  
  top_down <- deg_df %>% 
    filter(color == "navyblue") %>% 
    arrange(p_val_adj) #%>% 
  #head(10)
  
  ggplot(deg_df, aes(x = avg_log2FC, y = -log10(p_val_adj), color = color)) +
    geom_point(size = 1.5, alpha = 0.7) +
    scale_color_identity() +
    geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed") +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed") +
    geom_text_repel(data = rbind(top_up, top_down),
                    aes(label = gene),
                    max.overlaps = 20,
                    size = 3) +
    labs(title = title,
         x = "Log2 Fold Change (TFH/TH1)",
         y = "-Log10(Adjusted p-value)") +
    #theme_minimal() +
    theme_classic()+
    theme(legend.position = "none")
}

# 生成火山图
p_volcano <- volcano_plot(deg)
print(p_volcano)
ggsave("Volcano_plot.pdf", plot = p_volcano, width = 8, height = 6)

# 4. 准备通路分析数据 ----
# 转换基因ID为EntrezID
# 上调基因
up_genes <- deg %>% filter(avg_log2FC >0) %>% pull(gene)
up_entrez <- bitr(up_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)

# 下调基因
down_genes <- deg %>% filter(avg_log2FC <0) %>% pull(gene)
down_entrez <- bitr(down_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)

perform_pathway_analysis <- function(entrez_ids, name, organism = "mmu") {
  # KEGG
  kegg <- enrichKEGG(gene = entrez_ids$ENTREZID,
                     organism = organism,
                     pvalueCutoff = 0.05)
  
  # GO (BP)
  go_bp <- enrichGO(gene = entrez_ids$ENTREZID,
                    OrgDb = org.Mm.eg.db,
                    ont = "BP",
                    pvalueCutoff = 0.05)
  
  # Reactome (需要安装ReactomePA)
  if (!requireNamespace("ReactomePA", quietly = TRUE)) BiocManager::install("ReactomePA")
  library(ReactomePA)
  reactome <- enrichPathway(gene = entrez_ids$ENTREZID,
                            organism = "mouse",
                            pvalueCutoff = 0.05)
  
  # Hallmark (需要msigdbr包)
  if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr")
  library(msigdbr)
  hallmark <- enricher(gene = entrez_ids$ENTREZID,
                       TERM2GENE = msigdbr(species = "Mus musculus", category = "H"))
  
  # 保存结果
  write.csv(as.data.frame(kegg), paste0(name, "_KEGG.csv"), row.names = FALSE)
  write.csv(as.data.frame(go_bp), paste0(name, "_GO_BP.csv"), row.names = FALSE)
  write.csv(as.data.frame(reactome), paste0(name, "_Reactome.csv"), row.names = FALSE)
  write.csv(as.data.frame(hallmark), paste0(name, "_Hallmark.csv"), row.names = FALSE)
  
  # 绘制KEGG和GO的dotplot
  if (nrow(as.data.frame(kegg)) > 0) {
    pdf(paste0(name, "_KEGG_dotplot.pdf"), width = 8, height = 6)
    print(dotplot(kegg, showCategory = 15, title = paste(name, "KEGG Pathway")))
    dev.off()
  }
  
  if (nrow(as.data.frame(go_bp)) > 0) {
    pdf(paste0(name, "_GO_BP_dotplot.pdf"), width = 8, height = 8)
    print(dotplot(go_bp, showCategory = 15, title = paste(name, "GO Biological Process")))
    dev.off()
  }
  
  if (nrow(as.data.frame(reactome)) > 0) {
    pdf(paste0(name, "_Reactome_dotplot.pdf"), width = 8, height = 6)
    print(dotplot(reactome, showCategory = 15, title = paste(name, "Reactome Pathway")))
    dev.off()
  }
  
  if (nrow(as.data.frame(hallmark)) > 0) {
    pdf(paste0(name, "_Hallmark_dotplot.pdf"), width = 8, height = 6)
    print(dotplot(hallmark, showCategory = 15, title = paste(name, "Hallmark Gene Sets")))
    dev.off()
  }
  
  return(list(kegg = kegg, go_bp = go_bp, reactome = reactome, hallmark = hallmark))
}

# 上调基因通路分析
if (nrow(up_entrez) > 0) {
  up_pathways <- perform_pathway_analysis(up_entrez, "Upregulated")
}

# 下调基因通路分析
if (nrow(down_entrez) > 0) {
  down_pathways <- perform_pathway_analysis(down_entrez, "Downregulated")
}

# 保存Entrez ID转换结果
write.csv(up_entrez, "Upregulated_genes_entrezID.csv", row.names = FALSE)
write.csv(down_entrez, "Downregulated_genes_entrezID.csv", row.names = FALSE)

# 将所有结果打包成列表保存
all_results <- list(
  DEG_all = deg,
  DEG_significant = subset(deg, p_val_adj < 0.05 & abs(avg_log2FC) > logfc.threshold),
  Upregulated_entrez = up_entrez,
  Downregulated_entrez = down_entrez,
  Upregulated_pathways = up_pathways,
  Downregulated_pathways = down_pathways
)

saveRDS(all_results, "Complete_Analysis_Results.rds")


####
library(clusterProfiler)
library(org.Mm.eg.db)
library(tidyr)
all_results<-readRDS("Complete_Analysis_Results.rds")
kegg_up_results<-all_results$Upregulated_pathways$kegg@result
pathways<-c("mmu04141","mmu04714","mmu00190","mmu01200","mmu00511","mmu00562",
            "mmu00030","mmu00270","mmu00564","mmu00020","mmu01230"
)
# Filter to include only selected pathways
kegg_selected <- kegg_up_results %>%
  filter(ID %in% pathways) %>%
  mutate(Pathway = gsub("mmu\\d+\\s", "", Description)) # Clean pathway names
kegg_selected <- kegg_selected %>%
  separate(GeneRatio, into = c("numerator", "denominator"), sep = "/") %>%
  mutate(
    numerator = as.numeric(numerator),
    denominator = as.numeric(denominator),
    GeneRatio_numeric = numerator / denominator
  )

# 绘制条形图
p<-ggplot(kegg_selected, aes(x = GeneRatio_numeric, y = reorder(Pathway, -log10(p.adjust)))) +
  geom_col(aes(fill = -log10(p.adjust)), width = 0.7) +  # 填充颜色基于 p 值
  scale_fill_gradient(low = "skyblue3", high = "tomato3", name = "-log10(p.adjust)") +
  labs(
    x = "GeneRatio",
    y = "",
    title = "Upregulated Metabolic KEGG Pathways"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.y = element_text(color = "black", size = 12),
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid.major.y = element_blank()
  )
pdf("1KEGG_up_barplot.pdf", width = 10, height = 4)
print(p)
dev.off()


####
# Select pathways to visualize (modify based on your interest)
selected_pathways <- c(
  "mmu04660", # T cell receptor signaling pathway
  "mmu04210", # Apoptosis
  "mmu04066", # HIF-1 signaling pathway
  "mmu00010", # Glycolysis / Gluconeogenesis
  "mmu04150", # mTOR signaling pathway
  "mmu01230"  # Biosynthesis of amino acids
)

# Filter to include only selected pathways
kegg_selected <- kegg_up_results %>%
  filter(ID %in% selected_pathways) %>%
  mutate(Pathway = gsub("mmu\\d+\\s", "", Description)) # Clean pathway names

library(tidyr)
kegg_selected <- kegg_selected %>%
  separate(GeneRatio, into = c("numerator", "denominator"), sep = "/") %>%
  mutate(
    numerator = as.numeric(numerator),
    denominator = as.numeric(denominator),
    GeneRatio_numeric = numerator / denominator
  )

p<-ggplot(kegg_selected, aes(x = GeneRatio_numeric, y = reorder(Pathway, GeneRatio_numeric), 
                             size = Count, color = p.adjust)) +
  geom_point() +
  scale_color_gradient(low = "firebrick3", high = "navyblue") +
  labs(title = "GSE175743-KEGG Pathway Enrichment (TFH vs TH1)",
       x = "GeneRatio",
       y = "") +
  theme_minimal() +
  theme(axis.text = element_text(size = 14),axis.title = element_text(size = 16),
        legend.title = element_text(size = 16),plot.title = element_text(size = 18,hjust = 0.5))
pdf("0KEGG_up_dotplot.pdf", width = 10, height = 4)
print(p)
dev.off()

####
kegg_down_results<-all_results$Downregulated_pathways$kegg@result
# Select pathways to visualize (modify based on your interest)
selected_pathways <- c(
  "mmu00190", # Oxidative phosphorylation
  "mmu04110", # Cell cycle
  "mmu00020"  # Citrate cycle (TCA cycle)
)

# Filter to include only selected pathways
kegg_selected <- kegg_down_results %>%
  filter(ID %in% selected_pathways) %>%
  mutate(Pathway = gsub("mmu\\d+\\s", "", Description)) # Clean pathway names

library(tidyr)
kegg_selected <- kegg_selected %>%
  separate(GeneRatio, into = c("numerator", "denominator"), sep = "/") %>%
  mutate(
    numerator = as.numeric(numerator),
    denominator = as.numeric(denominator),
    GeneRatio_numeric = numerator / denominator
  )

p<-ggplot(kegg_selected, aes(x = GeneRatio_numeric, y = reorder(Pathway, GeneRatio_numeric), 
                             size = Count, color = p.adjust)) +
  geom_point() +
  scale_color_gradient(low = "firebrick3", high = "navyblue") +
  labs(title = "GSE175743-KEGG Pathway Enrichment (TFH vs TH1)",
       x = "GeneRatio",
       y = "") +
  theme_minimal() +
  theme(axis.text = element_text(size = 14),axis.title = element_text(size = 16),
        legend.title = element_text(size = 16),plot.title = element_text(size = 18,hjust = 0.5))
pdf("0KEGG_down_dotplot.pdf", width = 10, height = 2.5)
print(p)
dev.off()

####
library(clusterProfiler)
library(msigdbr)
library(ggplot2)
library(stringr)
library(enrichplot)

# Get your ranked gene list (from previous steps)
de_results<-read.csv("DEG_results_all.csv",header = T)
entrez <- bitr(de_results$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
gene_list <- sort(na.omit(de_results$avg_log2FC), decreasing = TRUE)
names(gene_list) <- entrez$ENTREZID
gene_list <- sort(gene_list, decreasing = TRUE)
# Run KEGG GSEA
kegg_gsea <- gseKEGG(geneList = gene_list,
                     organism = "mmu", # "hsa" for human
                     pvalueCutoff = 1, # Relaxed threshold for selection
                     pAdjustMethod = "BH",
                     eps = 0)

# Create directory for plots
dir.create("Pathway_Plots")
setwd("./Pathway_Plots")

selected_pathways <- c(
  "mmu04210", # Apoptosis
  "mmu04066"  # HIF-1 signaling pathway
)
# Filter to include only selected pathways
kegg_selected <- kegg_gsea %>%
  filter(ID %in% selected_pathways) %>%
  mutate(Pathway = gsub("mmu\\d+\\s", "", Description)) # Clean pathway names

#if (!require("gridExtra")) install.packages("gridExtra")
library(gridExtra)
library(grid)
library(ggpmisc)  # 加载ggpmisc包提供表格功能
# Plot function for individual pathways
plot_kegg_pathway <- function(pathway_id) {
  pathway_name <- kegg_selected$Pathway[kegg_selected$ID == pathway_id]
  gseaplot2(kegg_gsea, 
            geneSetID = pathway_id,
            title = paste("GSE175743-KEGG:", pathway_name),
            color = "green4",
            base_size = 11,
            pvalue_table = TRUE)
}

# Generate and save plots
for (pathway in selected_pathways) {
  pdf(paste0("KEGG_", pathway, ".pdf"), width = 8, height = 6)
  print(plot_kegg_pathway(pathway))
  dev.off()
}

p <- gseaplot2(kegg_gsea,geneSetID = c("mmu00010","mmu00020","mmu00190"),
               base_size = 12,
               color = c("#E495A5", "#86B875", "#7DB0DD"),
               title = "GSE175743-Integrated Metabolic Pathways Analysis",
               pvalue_table = TRUE
)

pdf("KEGG_Metabolic_Pathways_Integrated.pdf", width=10, height=8)
print(p)
dev.off()
write.csv(kegg_gsea@result,"kegg_gsea_result.csv")

####
# Get your ranked gene list (from previous steps)
# Run GO GSEA
go_gsea <- gseGO(geneList = gene_list,
                 OrgDb = org.Mm.eg.db, # Use org.Hs.eg.db for human
                 ont = "BP",           # Biological Process (or "MF", "CC")
                 pvalueCutoff = 1,     # Relaxed threshold for selection
                 pAdjustMethod = "BH",
                 eps = 0)

# Select GO terms of interest (replace with your terms)
selected_terms <- c(
  #"GO:0006915", # Apoptotic process
  #"GO:0042981", # regulation of apoptotic process
  "GO:2000107", # negative regulation of leukocyte apoptotic process
  "GO:0070232", # regulation of T cell apoptotic process
  "GO:0070231", # T cell apoptotic process
  "GO:0071887", # leukocyte apoptotic process
  "GO:2000106", # regulation of leukocyte apoptotic process
  "GO:0070228", # regulation of lymphocyte apoptotic process
  "GO:0070227", # lymphocyte apoptotic process
  "GO:0070229", # negative regulation of lymphocyte apoptotic process
  "GO:0070233", # negative regulation of T cell apoptotic process
  "GO:2001233", #	Regulation of apoptotic signaling pathway
  "GO:0001666", # Response to hypoxia
  "GO:0071456"  # cellular response to hypoxia
)
selected_terms <- c("GO:0140053", "GO:0006096")
selected_terms <- c("GO:0043043", "GO:0044283")

# Filter to include only selected terms
go_selected <- go_gsea %>%
  filter(ID %in% selected_terms) %>%
  mutate(Description = gsub("(GO:\\d+\\s)", "", Description)) # Clean term names

# Plot function for individual GO terms
plot_go_term <- function(term_id) {
  term_name <- go_selected$Description[go_selected$ID == term_id]
  gseaplot2(go_gsea,
            geneSetID = term_id,
            title = paste("GSE175743-GO:", term_name),
            color = "steelblue",
            base_size = 11,
            pvalue_table = F)
}

# Generate and save plots
for (term in selected_terms) {
  pdf(paste0("GO_", gsub(":", "_", term), ".pdf"), width = 8, height = 6)
  print(plot_go_term(term))
  dev.off()
}
write.csv(go_gsea@result,"go_gsea_result.csv")

library(patchwork)
selected_terms <- c("GO:0140053")
selected_terms <- c("GO:0070231")
go_selected <- go_gsea %>%
  filter(ID %in% selected_terms) %>%
  mutate(Description = gsub("(GO:\\d+\\s)", "", Description)) # Clean term names

# Plot function for individual GO terms
term_name <- go_selected$Description[go_selected$ID == "GO:0140053"]
term_name <- go_selected$Description[go_selected$ID == "GO:0070231"]
p<-gseaplot2(go_gsea, geneSetID = "GO:0140053",
             title = paste("GSE175743-GO:", term_name),
             color = "steelblue",
             base_size = 11,
             pvalue_table = F)
p<-gseaplot2(go_gsea, geneSetID = "GO:0070231",
             title = paste("GSE175743-GO:", term_name),
             color = "steelblue",
             base_size = 11,
             pvalue_table = F)

rank_pos <- go_selected@result$rank  # 需要标注的rank位置
# 在Enrichment Profile子图(p[[1]])中添加标记
p[[1]] <- p[[1]] + 
  geom_vline(xintercept = rank_pos, 
             linetype = "dashed", 
             color = "red",
             linewidth = 0.5) +
  theme(plot.title = element_text(face = "bold",size = 18),
        axis.title.y = element_text(size = 14),
        axis.text.y = element_text(size = 12))
# 在Running Score子图(p[[2]])中添加标记
p[[2]] <- p[[2]] + 
  geom_vline(xintercept = rank_pos, 
             linetype = "dashed", 
             color = "red",
             linewidth = 0.5)
print(p)

# 获取目标通路结果
res <- go_selected@result[go_selected$ID == "GO:0140053"]
res <- go_selected@result[go_selected$ID == "GO:0070231"]
peak_idx <- res$rank
# 输入数据
entrez_ids <- gene_list[1:peak_idx]  # 你的Entrez ID列表
# 从GO结果中提取Entrez ID列表
go_entrez <- unlist(strsplit(go_selected@result$core_enrichment, "/"))
# 取交集
overlap_genes <- intersect(names(entrez_ids), go_entrez)

# Entrez转Symbol
id_map <- select(org.Mm.eg.db, 
                 keys = overlap_genes,
                 columns = "SYMBOL",
                 keytype = "ENTREZID")
q<-DotPlot(a,features = id_map$SYMBOL,
           group.by = "clu",  # 替换为您的分组列名
           cols = c("lightgrey", "red"),  # 颜色梯度
           dot.scale = 6) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(size = 14)) +
  ggtitle("top genes")

combined_plot <- (p[[1]] / p[[2]] / q) + 
  plot_layout(heights = c(2, 0.5, 1))  # 调整子图高度比例
# 显示组合图
print(combined_plot)


####
# Run Reactome Pathway Analysis
reactome_gsea <- gsePathway(geneList = gene_list,
                            organism = "mouse", # Use "human" for human data
                            pvalueCutoff = 1,
                            pAdjustMethod = "BH",
                            eps = 0)

# Select Reactome pathways of interest (replace with your pathways)
selected_pathways <- c(
  "R-MMU-109581", # Apoptosis
  #"R-MMU-8953897", # Cellular responses to external stimuli
  "R-MMU-1234176", #Oxygen-dependent proline hydroxylation of Hypoxia-inducibl
  "R-MMU-1234174" #Cellular response to hypoxia
)

# Filter to include only selected pathways
reactome_selected <- reactome_gsea %>%
  filter(ID %in% selected_pathways) %>%
  mutate(Description = gsub("^.*: ", "", Description)) # Clean pathway names

# Plot function for individual pathways
plot_reactome_pathway <- function(pathway_id) {
  pathway_name <- reactome_selected$Description[reactome_selected$ID == pathway_id]
  gseaplot2(reactome_gsea,
            geneSetID = pathway_id,
            title = paste("GSE175743-Reactome:", pathway_name),
            color = "firebrick",  # Distinct color for Reactome
            base_size = 11,
            pvalue_table = TRUE)
}

# Generate and save plots
for (pathway in selected_pathways) {
  pdf(paste0("","Reactome_", pathway, ".pdf"), width = 8, height = 6)
  print(plot_reactome_pathway(pathway))
  dev.off()
}
write.csv(reactome_gsea@result,"reactome_gsea_result.csv")


####
#AUC
library(AUCell)
library(msigdbr) #提供基因集
a<-readRDS( file = "day7_02.RDS")
DefaultAssay(a) <- "RNA"

#直接使用文件中基因向量，并转为list形式
Mus_KEGG = msigdbr(species = "Mus musculus",
                   category = "C2",
                   #subcategory = "KEGG"
) %>% 
  dplyr::select(gs_name,gene_symbol)#这里可以选择gene symbol，也可以选择ID
Mus_KEGG_Set = Mus_KEGG %>% split(x = .$gene_symbol, f = .$gs_name)#基因集是list

#随意选择其中一条通路，转为list
score <- c(list(Mus_KEGG_Set$KEGG_CITRATE_CYCLE_TCA_CYCLE,
                Mus_KEGG_Set$KEGG_GLYCOLYSIS_GLUCONEOGENESIS,
                Mus_KEGG_Set$KEGG_OXIDATIVE_PHOSPHORYLATION))
names(score)<-c("TCA_cycle","Glycolysis/Gluconeogenesis","OXPHOS")

a <- AddModuleScore(a,
                    features = score,
                    #ctrl = 100,
                    name = "Metabolism")
head(a@meta.data)
#这里就得到了基因集评分结果，但是注意列名为 _features1
colnames(a@meta.data)[25:27] <- c("TCA_cycle_score","Glycolysis/Gluconeogenesis_score","OXPHOS_score")

p<-VlnPlot(a,features = c("TCA_cycle_score","Glycolysis/Gluconeogenesis_score","OXPHOS_score"),
           cols = c("TH1"= "#CC3333", "TFH"= "#5392CE"),pt.size = 0)
pdf("Vlnplot_Metabolic_Pathways_Integrated.pdf", width=10, height=4)
print(p)
dev.off()
#saveRDS(a,"day7_03.RDS")


####
mt_genesets <- list(
  "Mitochondrial_central_dogma"=c("2810006K23Rik", "Aars2", "Alkbh1", "Angel2", "Apex1", "Atad3a", "Aurkaip1", "Cars2", "Cdk5rap1", "Chchd1", "Coa3", "Cox14", 
                                  "Dap3", "Dars2", "Ddx28", "Dhx30", "Dna2", "Dus2", "Ears2", "Elac2", "Endog", "Eral1", "Exd2", "Exog", "Fars2", "Fastk", "Fastkd1", 
                                  "Fastkd2", "Fastkd3", "Fastkd5", "Gadd45gip1", "Gars", "Gatb", "Gatc", "Gfm1", "Gfm2", "Grsf1", "Gtpbp10", "Gtpbp3", "Guf1", 
                                  "Hars2", "Hemk1", "Hsd17b10", "Iars2", "Kars", "Lactb2", "Lars2", "Lig3", "Lrpprc", "Malsu1", "Mars2", "Metap1d", "Mettl15", 
                                  "Mettl17", "Mettl4", "Mettl5", "Mettl8", "Mgme1", "Mief1", "Mpv17l2", "Mrm1", "Mrm2", "Mrm3", "Mrpl1", "Mrpl10", "Mrpl11", "Mrpl12", 
                                  "Mrpl13", "Mrpl14", "Mrpl15", "Mrpl16", "Mrpl17", "Mrpl18", "Mrpl19", "Mrpl2", "Mrpl20", "Mrpl21", "Mrpl22", "Mrpl23", "Mrpl24",
                                  "Mrpl27", "Mrpl28", "Mrpl3", "Mrpl30", "Mrpl32", "Mrpl33", "Mrpl34", "Mrpl35", "Mrpl36", "Mrpl37", "Mrpl38", "Mrpl39", "Mrpl4",
                                  "Mrpl40", "Mrpl41", "Mrpl42", "Mrpl43", "Mrpl44", "Mrpl45", "Mrpl46", "Mrpl47", "Mrpl48", "Mrpl49", "Mrpl50", "Mrpl51", "Mrpl52",
                                  "Mrpl53", "Mrpl54", "Mrpl55", "Mrpl57", "Mrpl58", "Mrpl9", "Mrps10", "Mrps11", "Mrps12", "Mrps14", "Mrps15", "Mrps16", "Mrps17",
                                  "Mrps18a", "Mrps18b", "Mrps18c", "Mrps2", "Mrps21", "Mrps22", "Mrps23", "Mrps24", "Mrps25", "Mrps26", "Mrps27", "Mrps28", 
                                  "Mrps30", "Mrps31", "Mrps33", "Mrps34", "Mrps35", "Mrps36", "Mrps5", "Mrps6", "Mrps7", "Mrps9", "Mrrf", "Mterf1a", "Mterf1b",
                                  "Mterf2", "Mterf3", "Mterf4", "Mtfmt", "Mtg1", "Mtg2", "Mtif2", "Mtif3", "Mto1", "Mtpap", "Mtres1", "Mtrf1", "Mtrf1l", "Mutyh",
                                  "Myg1", "Nars2", "Ngrn", "Noa1", "Nsun2", "Nsun3", "Nsun4", "Ogg1", "Osgepl1", "Oxa1l", "Pars2", "Pde12", "Pdf", "Pif1", "Pnpt1",
                                  "Polb", "Poldip2", "Polg", "Polg2", "Polq", "Polrmt", "Ppa2", "Primpol", "Prorp", "Ptcd1", "Ptcd2", "Ptcd3", "Pus1", "Pusl1", 
                                  "Qrsl1", "Qtrt1", "Rars2", "Rbfa", "Rcc1l", "Recql4", "Rexo2", "Rmnd1", "Rnaseh1", "Rpusd3", "Rpusd4", "Sars2", "Slirp", "Ssbp1",
                                  "Supv3l1", "Taco1", "Tars2", "Tbrg4", "Tefm", "Tfam", "Tfb1m", "Tfb2m", "Thg1l", "Timm21", "Top1mt", "Top3a", "Trit1", "Trmt1",
                                  "Trmt10c", "Trmt2b", "Trmt5", "Trmu", "Trnt1", "Trub2", "Tsfm", "Tufm", "Twnk", "Ung", "Vars2", "Wars2", "Yars2", "Ybey", "Yrdc"),
  "Protein_import_sorting_and_homeostasis"=c("Afg1l", "Afg3l1", "Afg3l2", "Agk", "Aifm1", "Atad1", "Atp23", "Casp3", "Casp8", "Casp9", "Chchd4", "Clpb", "Clpp",
                                             "Clpx", "Dnaja3", "Dnajc11", "Dnajc15", "Dnajc19", "Dnajc4", "Dnlz", "Fkbp10", "Gfer", "Grpel1", "Grpel2", "Hspd1",
                                             "Hspe1", "Htra2", "Ide", "Immp1l", "Immp2l", "Lactb", "Lap3", "Lonp1", "Maip1", "Metap1d", "Mipep", "Mtx1", "Mtx2",
                                             "Mul1", "Nln", "Nrd1", "Oma1", "Oxa1l", "Pam16", "Park7", "Parl", "Pdf", "Phb", "Phb2", "Pitrm1", "Pmpca", "Pmpcb",
                                             "Prss35", "Romo1", "Samm50", "Spg7", "Stoml2", "Timm10", "Timm10b", "Timm13", "Timm17a", "Timm17b", "Timm21",
                                             "Timm22", "Timm23", "Timm29", "Timm44", "Timm50", "Timm8a1", "Timm8a2", "Timm8b", "Timm9", "Tomm20", "Tomm20l", 
                                             "Tomm22", "Tomm34", "Tomm40", "Tomm40l", "Tomm5", "Tomm6", "Tomm7", "Tomm70a", "Trap1", "Uqcrc1", "Uqcrc2", "Usp30",
                                             "Xpnpep3", "Yme1l1"),	
  "OXPHOS"=c("Acad9", "Aifm1", "Atp5a1", "Atp5b", "Atp5c1", "Atp5d", "Atp5e", "Atp5g1", "Atp5g2", "Atp5g3", "Atp5h", "Atp5j", "Atp5j2", "Atp5k", "Atp5l", 
             "Atp5md", "Atp5mpl", "Atp5o", "Atp5pb", "Atpaf1", "Atpaf2", "Atpif1", "Atpsckmt", "Bcs1l", "Cep89", "Cmc1", "Cmc2", "Coa3", "Coa4", "Coa5", "Coa6",
             "Coa7", "Coa8", "Cox10", "Cox11", "Cox14", "Cox15", "Cox16", "Cox17", "Cox18", "Cox19", "Cox20", "Cox4i1", "Cox4i2", "Cox5a", "Cox5b", "Cox6a1",
             "Cox6a2", "Cox6b1", "Cox6b2", "Cox6c", "Cox7a1", "Cox7a2", "Cox7a2l", "Cox7b", "Cox7c", "Cox8a", "Cox8b", "Cox8c", "Cyc1", "Cycs", "Cyct", "Dmac1",
             "Dmac2", "Dmac2l", "Ecsit", "Fmc1", "Foxred1", "Hccs", "Higd1a", "Higd2a", "Lyrm2", "Lyrm7", "mt-Atp6", "mt-Atp8", "mt-Co1", "mt-Co2", "mt-Co3",
             "mt-Cytb", "mt-Nd1", "mt-Nd2", "mt-Nd3", "mt-Nd4", "mt-Nd4l", "mt-Nd5", "mt-Nd6", "Ndufa1", "Ndufa10", "Ndufa11", "Ndufa12", "Ndufa13", "Ndufa2",
             "Ndufa3", "Ndufa4", "Ndufa5", "Ndufa6", "Ndufa7", "Ndufa8", "Ndufa9", "Ndufab1", "Ndufaf1", "Ndufaf2", "Ndufaf3", "Ndufaf4", "Ndufaf5", "Ndufaf6",
             "Ndufaf7", "Ndufaf8", "Ndufb10", "Ndufb11", "Ndufb2", "Ndufb3", "Ndufb4", "Ndufb5", "Ndufb6", "Ndufb7", "Ndufb8", "Ndufb9", "Ndufc1", "Ndufc2",
             "Ndufs1", "Ndufs2", "Ndufs3", "Ndufs4", "Ndufs5", "Ndufs6", "Ndufs7", "Ndufs8", "Ndufv1", "Ndufv2", "Ndufv3", "Nubpl", "Pet100", "Pet117", "Pnkd",
             "Rab5if", "Sco1", "Sco2", "Sdha", "Sdhaf1", "Sdhaf2", "Sdhaf3", "Sdhaf4", "Sdhb", "Sdhc", "Sdhd", "Smim20", "Surf1", "Taco1", "Timm21", "Timmdc1",
             "Tmem126a", "Tmem126b", "Tmem177", "Tmem186", "Tmem70", "Ttc19", "Uqcc1", "Uqcc2", "Uqcc3", "Uqcr10", "Uqcr11", "Uqcrb", "Uqcrc1", "Uqcrc2",
             "Uqcrfs1", "Uqcrh", "Uqcrq"),
  "Metabolism"=c("Aadat", "Aass", "Abat", "Abcb10", "Abcb6", "Abcb7", "Abhd10", "Abhd11", "Acaa1a", "Acaa1b", "Acaa2", "Acaca", "Acacb", "Acad10", "Acad11",
                 "Acad12", "Acad8", "Acadl", "Acadm", "Acads", "Acadsb", "Acadvl", "Acat1", "Acly", "Aco2", "Acod1", "Acot10", "Acot11", "Acot13", "Acot2",
                 "Acot7", "Acot9", "Acp6", "Acsf2", "Acsf3", "Acsl1", "Acsl6", "Acsm1", "Acsm2", "Acsm3", "Acsm4", "Acsm5", "Acss1", "Acss3", "Adhfe1", "Agk",
                 "Agmat", "Agpat4", "Agpat5", "Agxt", "Agxt2", "Aifm2", "Aifm3", "Ak2", "Ak3", "Ak4", "Akr1b10", "Akr1b7", "Akr7a5", "Alas1", "Alas2", "Aldh18a1",
                 "Aldh1b1", "Aldh1l1", "Aldh1l2", "Aldh2", "Aldh3a2", "Aldh4a1", "Aldh5a1", "Aldh6a1", "Aldh7a1", "Aldh9a1", "Amacr", "Amt", "Antkmt", "Arg2", 
                 "Auh", "Bcat2", "Bckdha", "Bckdhb", "Bckdk", "Bco2", "Bdh1", "Bola1", "Bola3", "Bphl", "Car5a", "Car5b", "Cat", "Cbr2", "Cbr3", "Cbr4", "Chchd7",
                 "Chdh", "Chpt1", "Cisd1", "Cisd3", "Ckmt1", "Ckmt2", "Clybl", "Cmpk2", "Coasy", "Comt", "Coq10a", "Coq10b", "Coq2", "Coq3", "Coq4", "Coq5", 
                 "Coq6", "Coq7", "Coq8a", "Coq8b", "Coq9", "Cox10", "Cox11", "Cox15", "Cox17", "Cox19", "Cpox", "Cps1", "Cpt1a", "Cpt1b", "Cpt1c", "Cpt2", 
                 "Crat", "Crls1", "Crot", "Cs", "Cyb5b", "Cyb5r3", "Cyc1", "Cycs", "Cyct", "Cyp11a1", "Cyp11b1", "Cyp11b2", "Cyp24a1", "Cyp27a1", "Cyp27b1",
                 "D2hgdh", "Dbi", "Dbt", "Dcxr", "Decr1", "Dglucy", "Dguok", "Dhodh", "Dhrs1", "Dhrs2", "Dhrs4", "Dhtkd1", "Dlat", "Dld", "Dlst", "Dmgdh",
                 "Dna2", "Dut", "Ech1", "Echdc1", "Echs1", "Eci1", "Eci2", "Ehhadh", "Ephx2", "Etfa", "Etfb", "Etfbkmt", "Etfdh", "Etfrf1", "Ethe1", "Fabp1",
                 "Fahd1", "Fam210b", "Fasn", "Fdps", "Fdx1", "Fdx2", "Fdxr", "Fech", "Fh1", "Fhit", "Flad1", "Fpgs", "Fth1", "Ftmt", "Fxn", "Gatm", "Gcat",
                 "Gcdh", "Gcsh", "Gldc", "Glrx2", "Glrx5", "Gls", "Gls2", "Glud1", "Glyat", "Glyctk", "Gm4952", "Gm4984", "Got2", "Gpam", "Gpat2", "Gpd2", 
                 "Gpt2", "Gpx1", "Gpx4", "Grhpr", "Grpel1", "Grpel2", "Gsr", "Gstk1", "Gstz1", "Gtpbp3", "Guk1", "H2-Ke6", "Hadh", "Hadha", "Hadhb", "Hagh", 
                 "Hao2", "Hccs", "Hibadh", "Hibch", "Hint1", "Hint2", "Hmgcl", "Hmgcs2", "Hoga1", "Hscb", "Hsd17b10", "Hsd17b4", "Hspa9", "Htd2", "Iba57", "Idh2", 
                 "Idh3a", "Idh3b", "Idh3g", "Idi1", "Isca1", "Isca2", "Iscu", "Ivd", "Kmo", "Kyat3", "L2hgdh", "Lactb", "Ldhal6b", "Ldhb", "Ldhd", "Lias",
                 "Lipt1", "Lipt2", "Lypla1", "Lyplal1", "Lyrm4", "Maoa", "Maob", "Mcat", "Mccc1", "Mccc2", "Mcee", "Mdh2", "Me2", "Me3", "Mecr", "Mgst1", "Mgst3",
                 "Mlycd", "Mmaa", "Mmab", "Mmadhc", "Mmut", "Mocs1", "Mpc1", "Mpc2", "Mpst", "Mrps36", "Msra", "Msrb2", "Msrb3", "mt-Co1", "mt-Cytb", "Mtarc1", 
                 "Mtarc2", "Mtfmt", "Mthfd1l", "Mthfd2", "Mthfd2l", "Mthfs", "Mthfsl", "Mto1", "Nadk2", "Nags", "Nat8l", "Naxd", "Naxe", "Ndufab1", "Ndufs1",
                 "Ndufs2", "Ndufs7", "Ndufs8", "Ndufv1", "Ndufv2", "Neu4", "Nfs1", "Nfu1", "Nit1", "Nit2", "Nme3", "Nme4", "Nme6", "Nmnat3", "Nnt", "Noct",
                 "Nt5dc2", "Nt5m", "Nthl1", "Nubpl", "Nudt13", "Nudt19", "Nudt2", "Nudt5", "Nudt8", "Nudt9", "Oat", "Ogdh", "Ogdhl", "Osbpl1a", "Otc", "Oxct1", 
                 "Oxct2a", "Oxr1", "Oxsm", "Paics", "Pank2", "Pcbd2", "Pcca", "Pccb", "Pck2", "Pcx", "Pdha1", "Pdha2", "Pdhb", "Pdhx", "Pdk1", "Pdk2", "Pdk3",
                 "Pdk4", "Pdp1", "Pdp2", "Pdpr", "Pdss1", "Pdss2", "Pgs1", "Phyh", "Pisd", "Pld6", "Plpbp", "Plscr3", "Pnpla8", "Pnpo", "Ppa2", "Ppm1k", "Ppox",
                 "Prdx2", "Prdx3", "Prdx4", "Prdx5", "Prdx6", "Prelid1", "Prelid3a", "Prelid3b", "Prodh", "Prodh2", "Prxl2a", "Ptges2", "Ptpmt1", "Pycr1",
                 "Pycr2", "Qdpr", "Rdh13", "Rdh14", "Rfk", "Rpia", "Rsad1", "Sardh", "Sco1", "Sco2", "Scp2", "Sdha", "Sdhb", "Sdhc", "Sdhd", "Sdsl", "Selenoo",
                 "Serac1", "Sfxn1", "Sfxn3", "Sfxn5", "Shmt2", "Sirt3", "Sirt4", "Sirt5", "Slc25a1", "Slc25a10", "Slc25a11", "Slc25a12", "Slc25a13", "Slc25a14",
                 "Slc25a15", "Slc25a19", "Slc25a2", "Slc25a20", "Slc25a21", "Slc25a23", "Slc25a24", "Slc25a25", "Slc25a28", "Slc25a29", "Slc25a3", "Slc25a30",
                 "Slc25a31", "Slc25a32", "Slc25a33", "Slc25a36", "Slc25a37", "Slc25a38", "Slc25a4", "Slc25a41", "Slc25a42", "Slc25a44", "Slc25a5", "Slc25a51",
                 "Sod1", "Sod2", "Sphk2", "Spr", "Sptlc2", "Sqor", "Star", "Stard7", "Sucla2", "Suclg1", "Suclg2", "Sugct", "Suox", "Tamm41", "Taz", "Them4", 
                 "Them5", "Tk2", "Tmlhe", "Triap1", "Tspo", "Tst", "Tstd1", "Txn2", "Txnrd1", "Txnrd2", "Uqcrfs1", "Zadh2"),	
  "Carbohydrate_metabolism"=c("Abhd11", "Acaa2", "Acat1", "Acly", "Aco2", "Acod1", "Auh", "Bdh1", "Clybl", "Cs", "D2hgdh", "Dcxr", "Dlat", "Dld", "Dlst",
                              "Fahd1", "Fh1", "Glyctk", "Gm4984", "Got2", "Gpd2", "Hadhb", "Hmgcl", "Hmgcs2", "Idh2", "Idh3a", "Idh3b", "Idh3g", "L2hgdh", 
                              "Ldhal6b", "Ldhd", "Mcee", "Mdh2", "Me2", "Me3", "Mmut", "Mpc1", "Mpc2", "Mrps36", "Neu4", "Ogdh", "Ogdhl", "Oxct1", "Oxct2a", 
                              "Pcca", "Pccb", "Pck2", "Pcx", "Pdha1", "Pdha2", "Pdhb", "Pdhx", "Pdk1", "Pdk2", "Pdk3", "Pdk4", "Pdp1", "Pdp2", "Pdpr", "Rpia",
                              "Sdha", "Sdhb", "Sdhc", "Sdhd", "Sfxn5", "Slc25a1", "Slc25a10", "Slc25a11", "Slc25a12", "Slc25a13", "Sucla2", "Suclg1", "Suclg2"),		
  "Lipid_metabolism"=c("Acaa1a", "Acaa1b", "Acaa2", "Acaca", "Acacb", "Acad10", "Acad11", "Acad12", "Acadl", "Acadm", "Acads", "Acadsb", "Acadvl", "Acat1", 
                       "Acot10", "Acot11", "Acot13", "Acot2", "Acot7", "Acot9", "Acp6", "Acsf2", "Acsf3", "Acsl1", "Acsl6", "Acsm1", "Acsm2", "Acsm3", "Acsm4",
                       "Acsm5", "Acss1", "Acss3", "Agk", "Agpat4", "Agpat5", "Akr1b7", "Amacr", "Cbr4", "Chpt1", "Cpt1a", "Cpt1b", "Cpt1c", "Cpt2", "Crat",
                       "Crls1", "Crot", "Cyb5r3", "Cyp11a1", "Cyp11b1", "Cyp11b2", "Cyp27a1", "Dbi", "Decr1", "Dhrs1", "Ech1", "Echdc1", "Echs1", "Eci1", 
                       "Eci2", "Ehhadh", "Ephx2", "Etfa", "Etfb", "Etfdh", "Fabp1", "Fasn", "Fdps", "Fdx1", "Fdxr", "Gcsh", "Gpam", "Gpat2", "H2-Ke6", "Hadh",
                       "Hadha", "Hadhb", "Hao2", "Hint2", "Hsd17b10", "Hsd17b4", "Htd2", "Idi1", "Lactb", "Lias", "Lipt1", "Lipt2", "Lypla1", "Lyplal1", "Mcat",
                       "Mcee", "Mecr", "Mgst3", "Mlycd", "Mmut", "Ndufab1", "Osbpl1a", "Oxsm", "Pcca", "Pccb", "Pgs1", "Phyh", "Pisd", "Pld6", "Plscr3",
                       "Pnpla8", "Prdx6", "Prelid1", "Prelid3a", "Prelid3b", "Ptges2", "Ptpmt1", "Scp2", "Serac1", "Slc25a1", "Slc25a20", "Sphk2", "Sptlc2",
                       "Star", "Stard7", "Tamm41", "Taz", "Them4", "Them5", "Triap1", "Tspo", "Zadh2"),
  "Amino_acid_metabolism"=c("Aadat", "Aass", "Abat", "Acaa2", "Acad8", "Acadsb", "Acat1", "Adhfe1", "Agmat", "Agxt", "Agxt2", "Akr7a5", "Aldh18a1", "Aldh4a1",
                            "Aldh5a1", "Aldh6a1", "Aldh7a1", "Aldh9a1", "Amt", "Arg2", "Auh", "Bcat2", "Bckdha", "Bckdhb", "Bckdk", "Car5a", "Car5b", "Chdh",
                            "Comt", "Cps1", "Dbt", "Dglucy", "Dhtkd1", "Dld", "Dlst", "Dmgdh", "Echs1", "Etfa", "Etfb", "Etfdh", "Gcat", "Gcdh", "Gcsh",
                            "Gldc", "Gls", "Gls2", "Glud1", "Glyat", "Got2", "Gpt2", "Grhpr", "Hadh", "Hadha", "Hadhb", "Hibadh", "Hibch", "Hmgcl", "Hoga1",
                            "Hsd17b10", "Ivd", "Kmo", "Kyat3", "Ldhb", "Maoa", "Maob", "Mccc1", "Mccc2", "Nags", "Nat8l", "Oat", "Otc", "Ppm1k", "Prodh",
                            "Prodh2", "Pycr1", "Pycr2", "Sardh", "Sdsl", "Sfxn1", "Sfxn3", "Shmt2", "Slc25a12", "Slc25a13", "Slc25a15", "Slc25a2", "Slc25a21",
                            "Slc25a29", "Slc25a38", "Slc25a44", "Sugct"),		
  "Nucleotide_metabolism"=c("Ak2", "Ak3", "Ak4", "Antkmt", "Ckmt1", "Ckmt2", "Cmpk2", "Dguok", "Dhodh", "Dut", "Fhit", "Gatm", "Guk1", "Hint1", "Nme3", "Nme4",
                            "Nme6", "Nt5dc2", "Nt5m", "Nudt2", "Nudt5", "Nudt9", "Paics", "Ppa2", "Slc25a23", "Slc25a24", "Slc25a25", "Slc25a31", "Slc25a33",
                            "Slc25a36", "Slc25a4", "Slc25a41", "Slc25a5", "Sucla2", "Suclg1", "Tk2"),
  "Metals_and_cofactors"=c("Abat", "Abcb10", "Abcb6", "Abcb7", "Aco2", "Aifm3", "Alas1", "Alas2", "Bola1", "Bola3", "Chchd7", "Cisd1", "Cisd3", "Coasy",
                           "Coq10a", "Coq10b", "Coq2", "Coq3", "Coq4", "Coq5", "Coq6", "Coq7", "Coq8a", "Coq8b", "Coq9", "Cox10", "Cox11", "Cox15", "Cox17",
                           "Cox19", "Cpox", "Cpt1a", "Cpt1b", "Cpt1c", "Cpt2", "Cyb5b", "Cyc1", "Cycs", "Cyp11a1", "Cyp11b2", "Cyp24a1", "Cyp27a1", "Cyp27b1",
                           "Dna2", "Etfdh", "Fabp1", "Fam210b", "Fdx1", "Fdx2", "Fdxr", "Fech", "Fth1", "Ftmt", "Fxn", "Glrx2", "Glrx5", "Grpel1", "Grpel2",
                           "Hccs", "Hscb", "Hspa9", "Iba57", "Isca1", "Isca2", "Iscu", "Kmo", "Kyat3", "Lias", "Lyrm4", "Mocs1", "mt-Co1", "mt-Cytb",
                           "Mtarc1", "Mtarc2", "Nadk2", "Naxd", "Naxe", "Ndufab1", "Ndufs1", "Ndufs2", "Ndufs7", "Ndufs8", "Ndufv1", "Ndufv2", "Nfs1", "Nfu1",
                           "Nmnat3", "Nnt", "Noct", "Nthl1", "Nubpl", "Nudt13", "Nudt19", "Nudt8", "Pank2", "Pcbd2", "Pdss1", "Pdss2", "Ppox", "Qdpr",
                           "Rsad1", "Sco1", "Sco2", "Sdhb", "Sdhc", "Sdhd", "Sirt3", "Sirt4", "Sirt5", "Slc25a20", "Slc25a28", "Slc25a3", "Slc25a37",
                           "Slc25a38", "Slc25a42", "Slc25a51", "Spr", "Suox", "Tmlhe", "Uqcrfs1"),	
  "Vitamin_metabolism"=c("Acaca", "Acacb", "Akr1b10", "Aldh1l1", "Aldh1l2", "Aldh7a1", "Amt", "Bco2", "Chdh", "Cyp24a1", "Cyp27b1", "Dhrs4", "Dmgdh",
                         "Etfa", "Etfb", "Etfdh", "Fdx1", "Fdxr", "Flad1", "Fpgs", "Glrx2", "Gtpbp3", "Mccc1", "Mmaa", "Mmab", "Mmadhc", "Mmut", "Mtfmt",
                         "Mthfd1l", "Mthfd2", "Mthfd2l", "Mthfs", "Mthfsl", "Mto1", "Pcca", "Pcx", "Plpbp", "Pnpo", "Qdpr", "Rdh13", "Rdh14", "Rfk", "Sardh",
                         "Sfxn1", "Sfxn3", "Shmt2", "Slc25a19", "Slc25a32", "Slc25a38", "Txn2"),	
  "Detoxification"=c("Abhd10", "Acsm2", "Acsm5", "Aifm2", "Akr1b10", "Akr7a5", "Aldh1b1", "Aldh2", "Aldh3a2", "Aldh7a1", "Aldh9a1", "Bphl", "Cat", "Cbr3",
                     "Cyb5b", "Cyb5r3", "Dhrs2", "Ephx2", "Glrx2", "Glyat", "Gpx1", "Gpx4", "Gsr", "Gstk1", "Gstz1", "Hagh", "Maoa", "Maob", "Mgst1", "Mpst",
                     "Msra", "Msrb2", "Msrb3", "Mtarc1", "Mtarc2", "Nit1", "Nit2", "Oxr1", "Prdx2", "Prdx3", "Prdx4", "Prdx5", "Prdx6", "Prxl2a", "Selenoo",
                     "Sod1", "Sod2", "Tst", "Txn2", "Txnrd1", "Txnrd2"),
  "Electron_carriers"=c("Chdh", "Cyb5b", "Cyc1", "Cycs", "Cyct", "Dhodh", "Etfa", "Etfb", "Etfbkmt", "Etfdh", "Etfrf1", "Gpd2", "mt-Cytb", "Prodh", "Prodh2", "Sqor"),	
  "Sulfur_metabolism"=c("Ethe1", "Got2", "Mpst", "Msra", "Msrb2", "Slc25a14", "Slc25a30", "Sqor", "Suox", "Tst", "Tstd1"),		
  "Small_molecule_transport"=c("Abca9", "Abcb10", "Abcb6", "Abcb7", "Abcb8", "Abcd1", "Abcd2", "Abcd3", "Ccdc51", "Gm4984", "Letmd1", "Mcu", "Mcub", "Micu1",
                               "Micu2", "Micu3", "Mpc1", "Mpc2", "Mpv17", "Mpv17l", "Mrs2", "Mtch1", "Mtch2", "Romo1", "Sfxn1", "Sfxn2", "Sfxn3", "Sfxn4", "Sfxn5",
                               "Slc25a1", "Slc25a10", "Slc25a11", "Slc25a12", "Slc25a13", "Slc25a14", "Slc25a15", "Slc25a16", "Slc25a18", "Slc25a19", "Slc25a2",
                               "Slc25a20", "Slc25a21", "Slc25a22", "Slc25a23", "Slc25a24", "Slc25a25", "Slc25a26", "Slc25a27", "Slc25a28", "Slc25a29", "Slc25a3",
                               "Slc25a30", "Slc25a31", "Slc25a32", "Slc25a33", "Slc25a34", "Slc25a35", "Slc25a36", "Slc25a37", "Slc25a38", "Slc25a39", "Slc25a4",
                               "Slc25a40", "Slc25a41", "Slc25a42", "Slc25a43", "Slc25a44", "Slc25a45", "Slc25a46", "Slc25a47", "Slc25a48", "Slc25a5", "Slc25a51",
                               "Slc25a53", "Slc25a54", "Slc30a9", "Slc8b1", "Smdt1", "Stard7", "Ucp1", "Ucp2", "Ucp3", "Vdac1", "Vdac2", "Vdac3"),	
  "Signaling"=c("Acod1", "Adcy10", "Akap1", "Akap10", "Bloc1s1", "C1qbp", "Cstad", "Dele1", "Efhd1", "Fundc2", "Ifi27", "Letm1", "Lypla1", "Macrod1", "Mavs",
                "Mcrip2", "Mcu", "Mcub", "Micu1", "Micu2", "Micu3", "Mrs2", "Mul1", "Nlrx1", "Ociad2", "Pde2a", "Pink1", "Ppif", "Pptc7", "Prkaca", "Rhot1",
                "Rhot2", "Sirt3", "Slc25a12", "Slc25a13", "Slc25a23", "Slc25a24", "Slc25a25", "Slc25a3", "Slc25a31", "Slc25a4", "Slc25a5", "Slc8b1", "Smdt1",
                "Sphkap", "Vdac1", "Vdac3"),	
  "Mitochondrial_dynamics_and_surveillance"=c("Ahcyl1", "Aifm1", "Aifm2", "Aifm3", "Apoo", "Apool", "Arl2", "Armc10", "Armcx1", "Armcx3", "Atad3a", "Atp5k",
                                              "Atp5l", "Atp5md", "Bad", "Bak1", "Bax", "Bbc3", "Bcl2", "Bcl2a1d", "Bcl2l1", "Bcl2l10", "Bcl2l11", "Bcl2l13",
                                              "Bcl2l2", "Bid", "Bik", "Bnip3", "Bnip3l", "Bok", "Casp3", "Casp8", "Casp9", "Chchd2", "Chchd3", "Chchd6", "Cycs",
                                              "Diablo", "Dnajc11", "Dnm1l", "Endog", "Fis1", "Fkbp8", "Fundc1", "Fundc2", "Ghitm", "Htra2", "Ifi27", "Immt",
                                              "Marchf5", "Mcl1", "Mff", "Mfn1", "Mfn2", "Mgarp", "Micos10", "Micos13", "Mief1", "Mief2", "Miga1", "Miga2",
                                              "Mtch2", "Mtfp1", "Mtfr1", "Mtfr2", "Mtx1", "Mtx2", "Mtx3", "Mul1", "Myo19", "Nbr1", "Nipsnap1", "Nipsnap2",
                                              "Oma1", "Opa1", "Park7", "Parl", "Pgam5", "Pigbos1", "Pink1", "Pld6", "Pmaip1", "Prkn", "Rab24", "Rhot1", "Rhot2",
                                              "Rmdn3", "Samm50", "Septin4", "Slc25a46", "Snap29", "Sphk2", "Spire1", "Stx17", "Styxl1", "Synj2bp", "Tmem11",
                                              "Tomm20", "Tomm7", "Usp30", "Vdac1", "Vps13d")	,
  "MtRNA_metabolism"=c("Alkbh1", "Angel2", "Cdk5rap1", "Ddx28", "Dhx30", "Dus2", "Elac2", "Endog", "Eral1", "Fastk", "Fastkd1", "Fastkd2", "Fastkd3", 
                       "Fastkd5", "Grsf1", "Gtpbp3", "Hsd17b10", "Lactb2", "Lrpprc", "Mettl15", "Mettl17", "Mettl5", "Mettl8", "Mrm1", "Mrm2", "Mrm3",
                       "Mrpl12", "Mrpl47", "Mrps7", "Mrps9", "Mterf1a", "Mterf1b", "Mto1", "Mtpap", "Mtres1", "Myg1", "Ngrn", "Noa1", "Nsun2", "Nsun3",
                       "Nsun4", "Osgepl1", "Pde12", "Pnpt1", "Polrmt", "Ppa2", "Prorp", "Ptcd1", "Ptcd2", "Pus1", "Qtrt1", "Rcc1l", "Rexo2", "Rmnd1", "Rnaseh1",
                       "Rpusd3", "Rpusd4", "Slirp", "Supv3l1", "Tbrg4", "Tefm", "Tfam", "Tfb1m", "Tfb2m", "Thg1l", "Top1mt", "Trit1", "Trmt1", "Trmt10c",
                       "Trmt2b", "Trmt5", "Trmu", "Trnt1", "Trub2", "Ybey", "Yrdc")
)

# 将基因符号转换为ENTREZID
term2gene <- lapply(names(mt_genesets), function(pathway){
  genes <- mt_genesets[[pathway]]
  converted <- bitr(genes, "SYMBOL", "ENTREZID", org.Mm.eg.db)
  data.frame(term = pathway, gene = converted$ENTREZID)
}) %>% bind_rows() %>% na.omit()

# 方法1：使用clusterProfiler
gsea_result <- GSEA(
  geneList = gene_list,
  TERM2GENE = term2gene,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  seed = 123
)

# 点图
p<-dotplot(gsea_result,x="NES",color="p.adjust",showCategory = 13)+
  labs(title = "GSE175743-Mitochondria-Related Pathways",x="NES Score")+
  theme(plot.title = element_text(size = 16),axis.title.x = element_text(size = 14))
pdf("Dotplot_Mitochondria-Related_Pathways_Integrated.pdf", width=7, height=6)
print(p)
dev.off()

# 保存结果表格
write.csv(gsea_result@result, "MT_gsea_results.csv")

# 修正后的循环
for (pathway in names(mt_genesets)) {
  # 检查通路是否存在，不存在则跳过
  if (!pathway %in% rownames(gsea_result@result)) next  # 使用next跳过而非break
  pdf_file <- paste0("GSEA_MT_", pathway, ".pdf")
  # 绘图
  pdf(pdf_file, width = 8, height = 6)
  p<-gseaplot2(gsea_result,
               geneSetID = pathway,
               title = paste("GSE175743_GSEA_MT:", pathway),
               color = "#6D65A3",
               pvalue_table = TRUE)
  print(p)
  dev.off()
} 


####
#AUC
#a<-readRDS( file = "/day7_03.RDS")
#DefaultAssay(a) <- "RNA"
# 手动输入基因向量，并转为list形式 
MT_score <- c(
  list(c("Acad9", "Aifm1", "Dmac1", "Dmac2", "Ecsit", "Foxred1", "Lyrm2", "mt-Nd1", "mt-Nd2",
         "mt-Nd3", "mt-Nd4", "mt-Nd4l", "mt-Nd5", "mt-Nd6", "Ndufa1", "Ndufa10", "Ndufa11",
         "Ndufa12", "Ndufa13", "Ndufa2", "Ndufa3", "Ndufa5", "Ndufa6", "Ndufa7", "Ndufa8",
         "Ndufa9", "Ndufab1", "Ndufaf1", "Ndufaf2", "Ndufaf3", "Ndufaf4", "Ndufaf5", "Ndufaf6",
         "Ndufaf7", "Ndufaf8", "Ndufb10", "Ndufb11", "Ndufb2", "Ndufb3", "Ndufb4", "Ndufb5",
         "Ndufb6", "Ndufb7", "Ndufb8", "Ndufb9", "Ndufc1", "Ndufc2", "Ndufs1", "Ndufs2",
         "Ndufs3", "Ndufs4", "Ndufs5", "Ndufs6", "Ndufs7", "Ndufs8", "Ndufv1", "Ndufv2",
         "Ndufv3", "Nubpl", "Timmdc1", "Tmem126a", "Tmem126b", "Tmem186", "Tmem70"),
       c("Sdha", "Sdhaf1", "Sdhaf2", "Sdhaf3", "Sdhaf4", "Sdhb", "Sdhc", "Sdhd"),
       c("Bcs1l", "Cyc1", "Lyrm7", "mt-Cytb", "Ttc19", "Uqcc1", "Uqcc2", "Uqcc3",
         "Uqcr10", "Uqcr11", "Uqcrb", "Uqcrc1", "Uqcrc2", "Uqcrfs1", "Uqcrh", "Uqcrq"),
       c("Cep89", "Cmc1", "Cmc2", "Coa3", "Coa4", "Coa5", "Coa6", "Coa7", "Coa8",
         "Cox10", "Cox11", "Cox14", "Cox15", "Cox16", "Cox17", "Cox18", "Cox19",
         "Cox20", "Cox4i1", "Cox4i2", "Cox5a", "Cox5b", "Cox6a1", "Cox6a2", "Cox6b1",
         "Cox6b2", "Cox6c", "Cox7a1", "Cox7a2", "Cox7a2l", "Cox7b", "Cox7c", "Cox8a", "Cox8b",
         "Cox8c", "Higd1a", "mt-Co1", "mt-Co2", "mt-Co3", "Ndufa4", "Pet100", "Pet117",
         "Pnkd", "Sco1", "Sco2", "Smim20", "Surf1", "Taco1", "Timm21", "Tmem177"),
       c("Atp5a1", "Atp5b", "Atp5c1", "Atp5d", "Atp5e", "Atp5g1", "Atp5g2", "Atp5g3",
         "Atp5h", "Atp5j", "Atp5j2", "Atp5k", "Atp5l", "Atp5md", "Atp5mpl", "Atp5o", "Atp5pb",
         "Atpaf1", "Atpaf2", "Atpif1", "Atpsckmt", "Dmac2l", "Fmc1", "mt-Atp6", "mt-Atp8", "Tmem70"),
       c("Aifm1", "Aifm2", "Aifm3", "Bad", "Bak1", "Bax", "Bbc3", "Bcl2", "Bcl2a1d", "Bcl2l1",
         "Bcl2l10", "Bcl2l11", "Bcl2l13", "Bcl2l2", "Bid", "Bik", "Bnip3", "Bnip3l", "Bok",
         "Casp3", "Casp8", "Casp9", "Chchd2", "Cycs", "Diablo", "Endog", "Ghitm", "Htra2",
         "Ifi27", "Mcl1", "Pmaip1", "Septin4", "Sphk2", "Styxl1"))
)

names(MT_score)<-c("OXPHOS_Complex_I","OXPHOS_Complex_II","OXPHOS_Complex_III",
                   "OXPHOS_Complex_IV","OXPHOS_Complex_V","Apoptosis")

a <- AddModuleScore(a,
                    features = MT_score,
                    #ctrl = 100,
                    name = "MT_score")
head(a@meta.data)
#这里就得到了基因集评分结果，但是注意列名为 _features1
colnames(a@meta.data)[28:33] <- c("OXPHOS_Complex_I_score","OXPHOS_Complex_II_score","OXPHOS_Complex_III_score",
                                  "OXPHOS_Complex_IV_score","OXPHOS_Complex_V_score","Apoptosis_score")

p<-VlnPlot(a,features = c("OXPHOS_Complex_I_score","OXPHOS_Complex_II_score","OXPHOS_Complex_III_score",
                          "OXPHOS_Complex_IV_score","OXPHOS_Complex_V_score","Apoptosis_score"),
           cols = c("TH1"= "#CC3333", "TFH"= "#5392CE"),pt.size = 0)
pdf("Vlnplot_MT_Pathways_Integrated.pdf", width=10, height=5)
print(p)
dev.off()
saveRDS(a,"day7_03.RDS")


####
library(ggpubr)
#a<-readRDS("day7_03.RDS")
# 创建示例数据框（替换为你实际的数据）
# 假设a是你的Seurat对象，metadata包含分组信息
Idents(a)
library(ggplot2)
library(scales)  # 用于科学计数法显示
a$clu<-Idents(a)
# 1. 数据预处理（确保TH1在前）
plot_data <- FetchData(a, vars = c("clu", 
                                   "OXPHOS_Complex_I_score",
                                   "OXPHOS_Complex_II_score",
                                   "OXPHOS_Complex_III_score",
                                   "OXPHOS_Complex_IV_score",
                                   "OXPHOS_Complex_V_score",
                                   "Apoptosis_score")) %>%
  mutate(clu = factor(clu, levels = c("TH1", "TFH"))) %>% # 强制顺序
  pivot_longer(-clu, names_to = "Pathway", values_to = "Score") %>%
  mutate(Pathway = str_replace_all(Pathway, "_", " ") %>% 
           str_remove(" score") %>% 
           factor(levels = c("OXPHOS Complex I", "OXPHOS Complex II", 
                             "OXPHOS Complex III", "OXPHOS Complex IV",
                             "OXPHOS Complex V", "Apoptosis"))) # 固定通路顺序

# 2. 绘图
ggplot(plot_data, aes(x = clu, y = Score, fill = clu)) +
  # 核心几何对象
  geom_boxplot(width = 0.7, outlier.shape = NA, 
               lwd = 0.3,        # 更细的边框线
               alpha = 0.8) +    # 适度透明度
  ggbeeswarm::geom_quasirandom(
    aes(color = clu, fill = clu), # 边框和填充都映射分组
    shape = 21,
    size = 1.5,
    stroke = 0.3,
    alpha = 0.3,
    width = 0.2
  ) +
  # 统计检验
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("TH1", "TFH")),
    label = "p.signif",              # 显示具体p值
    label.size = 3.5,                # 字号
    bracket.size = 0.3,              # 括号粗细
    tip.length = 0.02,               # 括号尖长度
    vjust = -0.5                     # 垂直位置调整
  ) +
  # 颜色与分面
  scale_color_manual(values = c("TH1" = alpha("#CC3333",0.4), "TFH" = alpha("#5392CE",0.4))) +
  scale_fill_manual(values = c("TH1" = alpha("#CC3333", 0.4), 
                               "TFH" = alpha("#5392CE", 0.4))) +
  facet_wrap(~Pathway, ncol = 3, scales = "free_y") +
  # 主题精修
  theme_classic(base_size = 10) +
  theme(
    legend.position = "none",              # 移除图例
    axis.line = element_line(size = 0.3),  # 更细的轴线
    strip.background = element_blank(),    # 透明分面标题背景
    strip.text = element_text(face = "bold", size = 9.5), # 分面标题格式
    axis.title.y = element_text(margin = margin(r = 5)),  # y轴标题间距
    panel.spacing = unit(1, "lines")       # 分面间距
  ) +
  # 轴标签美化
  labs(x = NULL, y = "Pathway activity score") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) # 顶部留白给p值

# 3. 导出高分辨率图片
ggsave("./TFH_vs_TH1/Pathway_Plots/Vlnbox_MT_Pathways_Integrated.tiff", 
       width = 18, height = 10, 
       units = "cm", dpi = 600, 
       compression = "lzw")  

####
# 手动输入基因向量，并转为list形式 
MT_score <- c(
  list("OXPHOS_Complex_I"=c("Acad9","Aifm1","Dmac1","Dmac2","Ecsit","Foxred1","Lyrm2","Ndufa1","Ndufa10","Ndufa11",
         "Ndufa12","Ndufa13","Ndufa2","Ndufa3","Ndufa5","Ndufa6","Ndufa7","Ndufa8","Ndufa9","Ndufab1",
         "Ndufaf1","Ndufaf2","Ndufaf3","Ndufaf4","Ndufaf5","Ndufaf6","Ndufaf7","Ndufaf8","Ndufb10",
         "Ndufb11","Ndufb2","Ndufb3","Ndufb4","Ndufb5","Ndufb6","Ndufb7","Ndufb8","Ndufb9","Ndufc1",
         "Ndufc2","Ndufs1","Ndufs2","Ndufs3","Ndufs4","Ndufs5","Ndufs6","Ndufs7","Ndufs8","Ndufv1",
         "Ndufv2","Ndufv3","Nubpl","Timmdc1","Tmem126a","Tmem126b","Tmem186","Tmem70"),
       "OXPHOS_Complex_II"=c("Sdha","Sdhaf1","Sdhaf2","Sdhaf3","Sdhaf4","Sdhb","Sdhc","Sdhd"),
       "OXPHOS_Complex_III"=c("Bcs1l","Cyc1","Lyrm7","Ttc19","Uqcc1","Uqcc2","Uqcc3","Uqcr10",
                              "Uqcr11","Uqcrb","Uqcrc1","Uqcrc2","Uqcrfs1","Uqcrh","Uqcrq"),
       "OXPHOS_Complex_IV"=c("Cep89","Cmc1","Cmc2","Coa3","Coa4","Coa5","Coa6","Coa7","Coa8","Cox10","Cox11",
                             "Cox14","Cox15","Cox16","Cox17","Cox18","Cox19","Cox20","Cox4i1","Cox4i2","Cox5a",
                             "Cox5b","Cox6a1","Cox6a2","Cox6b1","Cox6b2","Cox6c","Cox7a1","Cox7a2","Cox7a2l",
                             "Cox7b","Cox7c","Cox8a","Cox8b","Cox8c","Higd1a","Ndufa4","Pet100","Pet117","Pnkd",
                             "Sco1","Sco2","Smim20","Surf1","Taco1","Timm21","Tmem177"),
       "OXPHOS_Complex_IV"=c("Atp5a1","Atp5b","Atp5c1","Atp5d","Atp5e","Atp5g1","Atp5g2","Atp5g3","Atp5h","Atp5j",
                             "Atp5j2","Atp5k","Atp5l","Atp5md","Atp5mpl","Atp5o","Atp5pb","Atpaf1","Atpaf2",
                             "Atpif1","Atpsckmt","Dmac2l","Fmc1","Tmem70"),
       "Mt_RNA"=c("mt-Nd1","mt-Nd2","mt-Nd3","mt-Nd4","mt-Nd4l","mt-Nd5","mt-Nd6","mt-Cytb","mt-Co1","mt-Co2",
                  "mt-Co3","mt-Atp6","mt-Atp8"))
)

a <- AddModuleScore(a,
                    features = MT_score,
                    #ctrl = 100,
                    name = "MT_score")
head(a@meta.data)
#这里就得到了基因集评分结果，但是注意列名为 _features1
colnames(a@meta.data)[34:39] <- c("Complex_I_score","Complex_II_score","Complex_III_score",
                                  "Complex_IV_score","Complex_V_score","Mt_RNA")

p<-VlnPlot(a,features = c("Complex_I_score","Complex_II_score","Complex_III_score",
                          "Complex_IV_score","Complex_V_score","Mt_RNA"),
           cols = c("TH1"= "#CC3333", "TFH"= "#5392CE"),pt.size = 0)
pdf("Vlnplot_MT_Complex.pdf", width=10, height=5)
print(p)
dev.off()
saveRDS(a,"day7_04.RDS")


####
library(ggpubr)
#a<-readRDS("day7_04.RDS")
# 创建示例数据框（替换为你实际的数据）
# 假设a是你的Seurat对象，metadata包含分组信息
Idents(a)
library(ggplot2)
library(scales)  # 用于科学计数法显示
a$clu<-Idents(a)
# 1. 数据预处理（确保TH1在前）
plot_data <- FetchData(a, vars = c("clu", 
                                   "Complex_I_score","Complex_II_score","Complex_III_score",
                                   "Complex_IV_score","Complex_V_score","Mt_RNA")) %>%
  mutate(clu = factor(clu, levels = c("TH1", "TFH"))) %>% # 强制顺序
  pivot_longer(-clu, names_to = "Pathway", values_to = "Score") %>%
  mutate(Pathway = str_replace_all(Pathway, "_", " ") %>% 
           str_remove(" score") %>% 
           factor(levels = c("Complex I", "Complex II", "Complex III",
                             "Complex IV", "Complex V", "Mt RNA"))) # 固定通路顺序

# 2. 绘图
ggplot(plot_data, aes(x = clu, y = Score, fill = clu)) +
  # 核心几何对象
  geom_boxplot(width = 0.7, outlier.shape = NA, 
               lwd = 0.3,        # 更细的边框线
               alpha = 0.8) +    # 适度透明度
  ggbeeswarm::geom_quasirandom(
    aes(color = clu, fill = clu), # 边框和填充都映射分组
    shape = 21,
    size = 0.1,
    stroke = 0.3,
    alpha = 0.3,
    width = 0.2
  ) +
  # 统计检验
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("TH1", "TFH")),
    label = "p.signif",              # 显示具体p值
    label.size = 3.5,                # 字号
    bracket.size = 0.3,              # 括号粗细
    tip.length = 0.02,               # 括号尖长度
    vjust = -0.5                     # 垂直位置调整
  ) +
  # 颜色与分面
  scale_color_manual(values = c("TH1" = alpha("#CC3333",0.4), "TFH" = alpha("#5392CE",0.4))) +
  scale_fill_manual(values = c("TH1" = alpha("#CC3333", 0.4), 
                               "TFH" = alpha("#5392CE", 0.4))) +
  facet_wrap(~Pathway, ncol = 6, scales = "free_y") +
  # 主题精修
  theme_classic(base_size = 10) +
  theme(
    legend.position = "none",              # 移除图例
    axis.line = element_line(size = 0.3),  # 更细的轴线
    strip.background = element_blank(),    # 透明分面标题背景
    strip.text = element_text(face = "bold", size = 9.5), # 分面标题格式
    axis.title.y = element_text(margin = margin(r = 5)),  # y轴标题间距
    panel.spacing = unit(1, "lines")       # 分面间距
  ) +
  # 轴标签美化
  labs(x = NULL, y = "Pathway activity score") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) # 顶部留白给p值

# 3. 导出
ggsave("Vlnbox_MT_Complex.pdf", 
       width = 20, height = 8, 
       units = "cm", dpi = 600
       #compression = "lzw"
)  


####
# 手动输入基因向量，并转为list形式 
RI_score <- c(
  list("Ribosome"=c("Rpl13-ps6","Rpl28","Rpl3","Rpl11","Gm5451","Rplp0","Gm15793","Rpl13a","Rpl10a","Rpl8",
                    "Rpl23","Rpl5","Gm14439","Rpl26","Rpl35","Rpl7","Gm10224","Rpl18","Rpl19","Gm46142",
                    "118568368","Gm46415","Gm15067","Uba52","Rpl41","Gm13194","Rpl31","Rpl32","Rpl34-ps1",
                    "Gm11810","Rpl37rt","Rpl37a","Rpl6","Rpl18a","Rpl22","Rpl27","Gm10913","Rpl36","Rpl38",
                    "Rpl4","Gm17415","Rpl10","Rpl14","Gm13149","Rplp2","Rps20","Rpsa","Rps14","Rps18",
                    "Gm15483","Rps11","Rps15","Gm45855","Rps5","Rps15a-ps5","Rps16","Rps3","Rps9","Rps6",
                    "Gm15501","Rps17","Rps19","Rps7","Rps10","Rps12-ps18","Rps4x","Rps3a1","Rps23",
                    "Gm20620","Gm46494","118568281","Rps27rt","Gm5928","Gm12643","Rps26","Rps28","Rack1",
                    "Fau","Mrpl20","Mrpl21","Mrpl22","Mrpl23","Mrpl24","Mrpl30","Mrpl27","Mrpl28","Mrpl32",
                    "Mrpl33","Mrpl34","Mrpl35","Mrpl36","Mrpl10","Mrpl11","Mrpl13","Mrpl2","Mrpl3","Mrpl14",
                    "Mrpl15","Mrpl18","Mrpl4","Mrpl9","Mrpl12","Mrpl16","Mrpl17","Mrpl19","Mrpl1","Mrpl37",
                    "Mrpl38","Mrpl39","Mrpl40","Mrpl41","Mrpl42","Mrpl45","Mrpl44","Mrpl43","Mrpl46",
                    "Mrpl47","Mrpl48","Mrpl49","Mrpl50","Mrpl51","Mrpl52","Mrpl53","Mrpl54","Mrpl55",
                    "Mrps7","Mrps9","Mrps10","Mrps11","Mrps12","Mrps14","Mrps15","Mrps17","Mrps16","Gm141",
                    "Gm143","Mrps22","Mrps23","Mrps24","Mrps25","Mrps26","Mrps27","Mrps28","Dap3","Mrps30",
                    "Mrps31","Mrps36","Mrps35","Mrps34","Mrps33","Mrps18b"))
)

a <- AddModuleScore(a,
                    features =RI_score,
                    #ctrl = 100,
                    name = "RI_score")
head(a@meta.data)
#这里就得到了基因集评分结果，但是注意列名为 _features1
colnames(a@meta.data)[40] <- c("Ribosome_score")

p<-VlnPlot(a,features = c("Ribosome_score"),
           cols = c("TH1"= "#CC3333", "TFH"= "#5392CE"),pt.size = 0)
pdf("Vlnplot_RI_Complex.pdf", width=10, height=5)
print(p)
dev.off()
saveRDS(a,"day7_04.RDS")


####
library(ggpubr)
#a<-readRDS("day7_04.RDS")
# 创建示例数据框（替换为你实际的数据）
# 假设a是你的Seurat对象，metadata包含分组信息
Idents(a)
library(ggplot2)
library(scales)  # 用于科学计数法显示
a$clu<-Idents(a)
# 1. 数据预处理（确保TH1在前）
plot_data <- FetchData(a, vars = c("clu", 
                                   "Ribosome_score")) %>%
  mutate(clu = factor(clu, levels = c("TH1", "TFH"))) %>% # 强制顺序
  pivot_longer(-clu, names_to = "Pathway", values_to = "Score") %>%
  mutate(Pathway = str_replace_all(Pathway, "_", " ") %>% 
           str_remove("Score") %>% 
           factor(levels = c("Ribosome score"))) # 固定通路顺序

# 2. 绘图
ggplot(plot_data, aes(x = clu, y = Score, fill = clu)) +
  # 核心几何对象
  geom_boxplot(width = 0.7, outlier.shape = NA, 
               lwd = 0.3,        # 更细的边框线
               alpha = 0.8) +    # 适度透明度
  ggbeeswarm::geom_quasirandom(
    aes(color = clu, fill = clu), # 边框和填充都映射分组
    shape = 21,
    size = 0.1,
    stroke = 0.3,
    alpha = 0.3,
    width = 0.2
  ) +
  # 统计检验
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("TH1", "TFH")),
    label = "p.signif",              # 显示具体p值
    label.size = 3.5,                # 字号
    bracket.size = 0.3,              # 括号粗细
    tip.length = 0.02,               # 括号尖长度
    vjust = -0.5                     # 垂直位置调整
  ) +
  # 颜色与分面
  scale_color_manual(values = c("TH1" = alpha("#CC3333",0.4), "TFH" = alpha("#5392CE",0.4))) +
  scale_fill_manual(values = c("TH1" = alpha("#CC3333", 0.4), 
                               "TFH" = alpha("#5392CE", 0.4))) +
  facet_wrap(~Pathway, ncol = 6, scales = "free_y") +
  # 主题精修
  theme_classic(base_size = 10) +
  theme(
    legend.position = "none",              # 移除图例
    axis.line = element_line(size = 0.3),  # 更细的轴线
    strip.background = element_blank(),    # 透明分面标题背景
    strip.text = element_text(face = "bold", size = 9.5), # 分面标题格式
    axis.title.y = element_text(margin = margin(r = 5)),  # y轴标题间距
    panel.spacing = unit(1, "lines")       # 分面间距
  ) +
  # 轴标签美化
  labs(x = NULL, y = "Pathway activity score") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) # 顶部留白给p值

# 3. 导出
ggsave("Vlnbox_RI_Complex.pdf", 
       width = 6, height = 8, 
       units = "cm", dpi = 600
       #compression = "lzw"
)  


####
#基因点图
#直接使用文件中基因向量，并转为list形式
library(dplyr)
library(msigdbr)
library(Seurat)
library(ggplot2)

Mus_KEGG = msigdbr(species = "Mus musculus",
                   category = "C2",
                   #subcategory = "KEGG"
) %>% 
  dplyr::select(gs_name,gene_symbol)#这里可以选择gene symbol，也可以选择ID
Mus_KEGG_Set = Mus_KEGG %>% split(x = .$gene_symbol, f = .$gs_name)#基因集是list

meta <- c(list(Mus_KEGG_Set$KEGG_GLYCOLYSIS_GLUCONEOGENESIS,
                Mus_KEGG_Set$KEGG_CITRATE_CYCLE_TCA_CYCLE,
                Mus_KEGG_Set$KEGG_OXIDATIVE_PHOSPHORYLATION))
names(meta)<-c("Glycolysis_Gluconeogenesis","TCA_cycle","OXPHOS")

# 创建分组点图
for (path in names(meta)) {
  p<-DotPlot(a,features = unique(meta[[path]] ),
        group.by = "clu",  # 替换为您的分组列名
        cols = c("lightgrey", "red"),  # 颜色梯度
        dot.scale = 6) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle(paste0("GSE175743: ",path," Pathway Activity by Cluster"))
  pdf(file=paste0("2.KEGG_",path,"_dotplot.pdf"), width=24, height=3.2)
  print(p)
  dev.off()
}

p1<-DotPlot(a,features = c("Hk1", "Hk2", "Hk3", "Pfkl", "Pfkm", "Pfkp", "Pkm", "Ldha"),
            group.by = "clu",  # 替换为您的分组列名
            cols = c("lightgrey", "red"),  # 颜色梯度
            dot.scale = 6) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("GSE175743: key genes of Glycolysis/Gluconeogenesis by cluster")
p2<-DotPlot(a,features = c("Cs", "Aco2", "Idh3a", "Idh3b", "Idh3g", "Idh2", "Ogdh", "Dlst",
                           "Suclg1", "Sucla2", "Suclg2", "Sdha", "Sdhb", "Sdhc", "Sdhd",
                           "Fh1", "Mdh2", "Mdh1"),
            group.by = "clu",  # 替换为您的分组列名
            cols = c("lightgrey", "red"),  # 颜色梯度
            dot.scale = 6) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("key genes of TCA cycle by cluster")
pdf(file=paste0("3.KEGG_key_dotplot.pdf"), width=12, height=3.2)
combined_plot <- (p1 + p2) + 
  plot_layout(widths = c(1, 2))  # 调整子图高度比例
# 显示组合图
print(combined_plot)
dev.off()

