rm(list = ls())

setwd("G://CDL//Acaca")

#BiocManager::install(c("ShortRead", "Biostrings", "DropletUtils"))
#library(ShortRead)
# 读取单端FASTQ文件
#fastq <- readFastq("E:/scRNAseq_Papss1_TILs/Rawdata/FK2/FK2-1_S1_L005_R1_001.fastq.gz")  # 支持gzip压缩格式
# 获取序列信息
#sequences <- sread(fastq)  # 获取序列
#qualities <- quality(fastq)  # 获取质量分数
#ids <- id(fastq)  # 获取序列ID


library(Seurat)

#1
# 加载stringr包
library(stringr)# 加载所有的样本
sample_list = c(basename(list.dirs("E://Acaca-scRNAseq//data/matrix",recursive = F)))
#Object_list = list()

filedir = str_c("E://Acaca-scRNAseq//data/matrix/",sample_list)

counts <- Read10X(data.dir = filedir)
Acaca = CreateSeuratObject(counts, min.cells=3,min.features=200)
dim(Acaca)   #查看基因数和细胞总数
table(Acaca@meta.data$orig.ident)  #查看每个样本的细胞数

#Seuratall<-Acaca
#rm(list="scRNA1")
#此处需要将tissue导入
saveRDS(Acaca,file = "Acaca_01.RDS")
#Acaca<-readRDS( file = "./Acaca_01.RDS")
#细胞总数27693

library(dplyr)
#library(Seurat)
library(patchwork)
library(Hmisc)
packageVersion("Seurat")
packageVersion("Matrix")
library(data.table)

Acaca$group=ifelse(Acaca$orig.ident == "1", "AcKO", "Ctrl")
Idents(Acaca)=Acaca$group

#细胞过滤
# 添加线粒体基因的比例,加到meta.data里面的percent.mt
Acaca[["percent.mt"]] <- PercentageFeatureSet(Acaca, pattern = "^mt-") #mt鼠
#Hb.genes <- c("Hba-a1","Hba-a2","Hbb-b1","Hbb-y","Hbb-bh1","Hba-x")
#Hb_m <- match(Hb.genes, rownames(Acaca@assays$RNA)) ##匹配，看有多少红细胞基因在数据里，得到的是位置
#Hb.genes <- rownames(Acaca@assays$RNA)[Hb_m]
#Hb.genes <- Hb.genes[!is.na(Hb.genes)]  ##提取基因的表达量，并删除NA
#Acaca[["percent.Hb"]]<-PercentageFeatureSet(Acaca, features=Hb.genes) 

VlnPlot(Acaca, 
        features = c("nFeature_RNA",
                     "nCount_RNA", 
                     "percent.mt"), 
        ncol = 3,
        pt.size = 0.25)
plot1 <- FeatureScatter(Acaca,  feature1 = "nCount_RNA",  feature2 = "percent.mt")+
  theme(legend.position = "none") 
plot2 <- FeatureScatter(Acaca,  feature1 = "nCount_RNA",  feature2 = "nFeature_RNA")
plot1+plot2

# 筛选cells and features
Acaca <- subset(Acaca, subset = nFeature_RNA > 1500 & nCount_RNA > 3000 & nCount_RNA < 20000 & percent.mt < 4 & percent.Hb == 0)


library(ggplot2)
# 可视化QC
VlnPlot(Acaca, 
        features = c("nFeature_RNA", 
                     "nCount_RNA", 
                     "percent.mt"), 
        ncol = 3,pt.size = 0.1)  
plot1 <- FeatureScatter(Acaca,  feature1 = "nCount_RNA",  feature2 = "percent.mt")+
  theme(legend.position = "none") 
plot2 <- FeatureScatter(Acaca,  feature1 = "nCount_RNA",  feature2 = "nFeature_RNA")
plot1+plot2

saveRDS(Acaca,file = "Acaca_02.RDS")
#Acaca<-readRDS(file = "Acaca_02.RDS")
#细胞总数24272


#normalize data
Acaca <- NormalizeData(Acaca, normalization.method = "LogNormalize", scale.factor = 10000)
Acaca <- FindVariableFeatures(Acaca, selection.method = "vst", nfeatures = 2000)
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
#Acaca <- FindVariableFeatures(Acaca, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(Acaca), 10)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(Acaca)+theme(legend.position = "none")
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1+plot2

saveRDS(Acaca, file = "Acaca_03.RDS")
#Acaca<-readRDS( file = "./Acaca_03.RDS")


g2m_genes<-cc.genes$g2m.genes #获取G2M期marker基因
head(g2m_genes)
g2m_genes<-g2m_genes %>%tolower() %>% capitalize()

s_genes<-cc.genes$s.genes #获取S期marker基因
s_genes<-s_genes %>%tolower() %>% capitalize()

g2m_genes<-CaseMatch(search = g2m_genes,match = rownames(Acaca)) #提取Acaca矩阵中的G2M期marker基因
s_genes<-CaseMatch(search = s_genes,match = rownames(Acaca)) #提取Acaca矩阵中S期marker基因


#通过提取到的g2m期基因和s期基因，使用CellCycleScoring函数，对Acaca进行细胞周期评分
Acaca<-CellCycleScoring(Acaca,g2m.features = g2m_genes,s.features = s_genes,set.ident = T)
head(Acaca[[]])

#visualize
RidgePlot(Acaca,features = c(top10),ncol = 2) #基因选top10的

#saveRDS(Acaca, file = "Acaca_04.RDS")
#Acaca<-readRDS( file = "./Acaca_04.RDS")

{
# 周期评分与RNA量的关系
FeatureScatter(Acaca, feature1 = "S.Score", feature2 = "G2M.Score", 
               group.by = "Phase", pt.size = 0.5)


all.genes <- rownames(Acaca)
#Acaca <- ScaleData(Acaca, features = all.genes)
Acaca <- ScaleData(Acaca,vars.to.regress = c("S.Score", "G2M.Score"))

#Acaca<-RunPCA(Acaca,features = c(mouse_s_genes,mouse_g2m_genes)) #确认校正后周期基因是否不再主导变异（理想情况：PC1/2无周期阶段分离）。
Acaca<-RunPCA(Acaca,features = VariableFeatures(object = Acaca)
              #,npcs = 100
              ) #需利用高变基因的全局信号，避免仅关注周期相关变异。


DimPlot(Acaca,group.by = "Phase",reduction = "pca")

# Examine and visualize PCA results a few different ways
print(Acaca[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(Acaca, dims = 1:2, reduction = "pca")
DimPlot(Acaca,reduction = "pca")
#DimPlot(Acaca,group.by = "group")


}
saveRDS(Acaca, file = "Acaca_05.RDS")
#Acaca<-readRDS( file = "Acaca_05.RDS")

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
DimHeatmap(Acaca, dims = 1:15, cells = 500, balanced = TRUE)
ElbowPlot(Acaca,ndims=50) #计算数据维度
Acaca <- JackStraw(Acaca, num.replicate = 100, dims = 20)
Acaca <- ScoreJackStraw(Acaca, dims = 1:20)
JackStrawPlot(Acaca, dims = 1:20)  # 选择p值显著的PC

# 准备label相关数据（假如已经定义好每一个cluster的细胞）
# 注意以下只是为了示范，用了该文章提供的数据
# 我们在实际分析过程中，并没有找到文章的参数情况，因此无法完全炮制

#DimPlot(data,  label = F)
#DimPlot(data, group.by = "labels", label = TRUE, reduction = "tsne")

#p1 <- DimPlot(pbmc_all, reduction = "tsne", group.by = "orig.ident")
#p2 <- DimPlot(pbmc_all, reduction = "umap", group.by = "orig.ident")
#p1
#p2

saveRDS(Acaca, file = "./Acaca_09.RDS")
#Acaca<-readRDS( file = "./Acaca_09.RDS")

Idents(Acaca)<-Acaca$group
#UMAP
Acaca <- RunUMAP(Acaca, dims = 1:15, label = T)
#head(Acaca@reductions$umap@cell.embeddings) # 提取UMAP坐标值。
#note that you can set `label = TRUE` or use the LabelClusters function to help label individual clusters
p1 <- DimPlot(Acaca, reduction = "umap",label = F)
DimPlot(Acaca, reduction = "umap",group.by="Phase")+p1
DimPlot(Acaca, reduction = "umap",group.by="Phase")+p1+FeaturePlot(Acaca,features = "Mki67")

Acaca <- FindNeighbors(Acaca,dims = 1:15)


#install.packages("clustree")
library(clustree)
Acaca <- FindClusters(
  object = Acaca,
  resolution = c(seq(.1,1,.1))
) #可以看到不同的resolution ，分群的变化情况
clustree(Acaca@meta.data, prefix = "RNA_snn_res.")
colnames(Acaca@meta.data)

Acaca <- FindClusters(Acaca,resolution = 1)
DimPlot(Acaca, reduction = "umap",label = T)
head(Idents(Acaca),5)

Acaca.markers <- FindAllMarkers(Acaca, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(Acaca.markers,file = "Acaca.markers.csv")

saveRDS(Acaca, file = "./Acaca_11.RDS")
#Acaca<-readRDS( file = "./Acaca_11.RDS")


AcacaK = Acaca[,Acaca@meta.data$group %in% c("AcKO")]
p5<-DimPlot(AcacaK, reduction = "umap")+ 
  ggtitle("AcacaKO") +
  theme(legend.position = "none")
p3<-FeaturePlot(AcacaK,features = c("Acaca"))+ 
  labs(title = "Acaca", subtitle = "AcacaKO") + 
  theme(plot.title = element_text(size = 16, face = "bold"))

AcacaW = Acaca[,Acaca@meta.data$group %in% c("Ctrl")]
p6<-DimPlot(AcacaW, reduction = "umap")+ 
  ggtitle("Ctrl")
p4<-FeaturePlot(AcacaW,features = c("Acaca"))+ 
  labs(title = "Acaca", subtitle = "Ctrl") + 
  theme(plot.title = element_text(size = 16, face = "bold"))



library(tidyverse)
# find markers for every cluster compared to all remaining cells, report only the positive
#推荐用常见的marker先区分一下，大概能知道cluster对应什么类型。这里用到的marker都是在文献里面经常出现的
celltype_marker=c(
  #"Epcam",#上皮细胞 epithelial
  #"Pecam1",#内皮细胞 endothelial
  #"Col3a1",#成纤维细胞 fibroblasts
  #"Cd163",
  "Aif1",#髓系细胞 myeloid
  "Cd79a",#B细胞
  #"Jchain",#浆细胞 plasma cell
  "Cd3d","Cd8a","Cd4",#T细胞
  "Gnly","Nkg7",#NK细胞
  "Ptprc", #免疫细胞
  "Cd68"#巨噬细胞
)

VlnPlot(Acaca,features = celltype_marker,pt.size = 0,ncol = 2)
#ggsave(filename = "marker.png",device = "png",width = 44,height = 33,units = "cm")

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
VlnPlot(Acaca,features = c(CD4T.markers),pt.size = 0,ncol = 4)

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

Acaca <- AddModuleScore(Acaca,
                       features = Tfh_marker_score,
                       #ctrl = 100,
                       name = "Tfh_marker_feature")
head(Acaca@meta.data)
#这里就得到了基因集评分结果，但是注意列名为 _features1
colnames(Acaca@meta.data)[25] <- 'Tfh_marker_feature'

Acaca <- AddModuleScore(Acaca,
                        features = Th1_marker_score,
                        #ctrl = 100,
                        name = "Th1_marker_feature")
head(Acaca@meta.data)
#这里就得到了基因集评分结果，但是注意列名为 _features1
colnames(Acaca@meta.data)[26] <- 'Th1_marker_feature'

library(ggplot2)
Tfh<- FetchData(Acaca,vars = c("UMAP_1","UMAP_2","Tfh_marker_feature"))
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


Th1<- FetchData(Acaca,vars = c("UMAP_1","UMAP_2","Th1_marker_feature"))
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
  Acaca,
  features = c("Tfh_marker_feature","Th1_marker_feature"),
  blend = TRUE,  # 混合显示两种颜色
  cols = c("#5392CE", "#CC3333")
)
# 手动绘制小提琴图
library(ggplot2)
plot_data <- FetchData(Acaca, vars = c("Tfh_marker_feature", "Th1_marker_feature", "ident"))
ggplot(plot_data) +
  geom_violin(aes(x = ident, y = Tfh_marker_feature, fill = "Tfh")) +
  geom_violin(aes(x = ident, y = Th1_marker_feature, fill = "Th1"), 
              position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = c(Tfh = "#3366CC", Th1 = "#CC3333"))+theme_classic()




VlnPlot(Acaca,features = c("Cd19","Cd80"),pt.size = 0,ncol = 2)
#FeaturePlot(Acaca,features = "Acaca")+VlnPlot(Acaca,features = c("Acaca"),pt.size = 0,group.by = "group")

Acaca.KO<-Acaca[,Acaca@meta.data$group %in% c("AcKO")]
Acaca.Cl<-Acaca[,Acaca@meta.data$group %in% c("Ctrl")]


new.cluster.ids <- c("c1_Th1", rep("c2_Tfh",5), rep("c1_Th1",3),
                     rep("c1_Th1",6),"c3_Tcm_Sell")
names(new.cluster.ids) <- levels(Acaca)
Acaca <- RenameIdents(Acaca, new.cluster.ids)
DimPlot(Acaca, reduction = "umap", label = F, pt.size = 0.5,cols = c("c1_Th1"= "#CC3333",
                                                                        "c2_Tfh"= "#5392CE",
                                                                        "c3_Tcm_Sell"="#FFD92F")) #+ NoLegend()



# 假设我们要对  T细胞进一步细分
Tfh <- subset(Acaca, idents = "T2_Tfh")  # 按cluster ID提取
# 或者按细胞类型注释提取
#cd4_cells <- subset(seurat_obj, subset = CellType == "CD4_T")

# 重新标准化数据（重要！）
Tfh <- NormalizeData(Tfh, normalization.method = "LogNormalize", scale.factor = 1e4) 
Tfh <- FindVariableFeatures(Tfh, selection.method = 'vst', nfeatures = 2000)
# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(Tfh), 10)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(Tfh)+theme(legend.position = "none")
plot2 <- LabelPoints(plot = VariableFeaturePlot(Tfh), points = top10, repel = TRUE)
plot1+plot2

Tfh <- ScaleData(Tfh#, vars.to.regress = "percent.mt"
                 )
Tfh <- RunPCA(Tfh, features = VariableFeatures(object = Tfh)) 
DimPlot(Tfh,reduction = "pca")

DimHeatmap(Tfh, dims = 1:15, cells = 500, balanced = TRUE)
ElbowPlot(Tfh,ndims=50) #计算数据维度
Tfh <- RunUMAP(Tfh, dims = 1:12)
DimPlot(Tfh, reduction = 'umap',group.by = "group")

Tfh <- FindNeighbors(Tfh, dims = 1:12)
Tfh <- FindClusters(
  object = Tfh,
  resolution = c(seq(.1,1,.1))
) #可以看到不同的resolution ，分群的变化情况
clustree(Tfh@meta.data, prefix = "RNA_snn_res.",)
Tfh <- FindClusters(Tfh, resolution = 0.4)
# Look at cluster IDs of the first 5 cells
head(Idents(Tfh), 5)
table(Tfh$seurat_clusters) 

DimPlot(Tfh, reduction = 'umap',label = T)



genes_to_check = c("Bcl6","Pdcd1","Cxcr5","Il21","Tox","Icos","Batf" #Tfh
                   )
#DotPlot(Tfh, group.by = 'seurat_clusters',
#        features = unique(genes_to_check)) + RotatedAxis()
FeaturePlot(Tfh,features = unique(genes_to_check))
FeaturePlot(Tfh,features = "Acaca")

Tfh.markers <- FindAllMarkers(Tfh, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(Tfh.markers,file = "Tfh.markers.csv")
DimPlot(Tfh,reduction = "umap",group.by = "group")

saveRDS(Tfh, file = "./Tfh_01.RDS")
#Tfh<-readRDS( file = "./Tfh_01.RDS")

new.cluster.ids <- c("c21_Tfh_Ccr7", "c22_Tfh_Izumo1r", "c23_Tfh_Cd69"
                   # "T204_Tfh_Klf2","T205_Tfh_Izumo1r","T206_Tfh_Isg15"
                   )
new.cluster.ids <- c("c21_pre-Tfh_Ccr7", "c22_pre-Tfh_Tbx21","c23_classical-Tfh_Izumo1r",
                     "c24_classical-Tfh_Tnfrsf4", "c25_effector-Tfh_Cd69"
)
names(new.cluster.ids) <- levels(Tfh)
Tfh <- RenameIdents(Tfh, new.cluster.ids)
DimPlot(Tfh, reduction = "umap", label = F, pt.size = 0.5,cols = c("c21_pre-Tfh_Ccr7"="#0072B2",
                                                                   "c22_pre-Tfh_Tbx21"="#9932CC", 
                                                                   "c23_classical-Tfh_Izumo1r"="#FF7F50",
                                                                   "c24_classical-Tfh_Tnfrsf4"="#A0522D",
                                                                   "c25_effector-Tfh_Cd69"="#009E73"
)) #+ NoLegend()

DimPlot(Tfh, reduction = "umap", label = F, pt.size = 0.5,cols = c("c21_Tfh_Ccr7"="#0072B2", 
                                                                   #"T202_Tfh_Tnfrsf4"="#5D8AA8", 
                                                                   "c22_Tfh_Izumo1r"="#FF7F50",
                                                                   #"T204_Tfh_Klf2"="#7AC5CD",
                                                                   "c23_Tfh_Cd69"="#009E73"
                                                                   #"T206_Tfh_Isg15"="#6A5ACD"
                                                                   )) #+ NoLegend()
FeaturePlot(Tfh,features = "Tfh_marker_feature",cols = c("lightgrey", "#5392CE"))
Tfh$Tfh_clu<-Idents(Tfh)

saveRDS(Tfh, file = "Tfh_02.RDS")
#Tfh<-readRDS( file = "./Tfh_02.RDS")



# 假设我们要对  T细胞进一步细分
Th1 <- subset(Acaca, idents = "T1_Th1")  # 按cluster ID提取
# 或者按细胞类型注释提取
#cd4_cells <- subset(seurat_obj, subset = CellType == "CD4_T")

# 重新标准化数据（重要！）
Th1 <- NormalizeData(Th1, normalization.method = "LogNormalize", scale.factor = 1e4) 
Th1 <- FindVariableFeatures(Th1, selection.method = 'vst', nfeatures = 2000)
# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(Th1), 10)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(Th1)+theme(legend.position = "none")
plot2 <- LabelPoints(plot = VariableFeaturePlot(Th1), points = top10, repel = TRUE)
plot1+plot2

Th1 <- ScaleData(Th1#, vars.to.regress = "percent.mt"
)
Th1 <- RunPCA(Th1, features = VariableFeatures(object = Th1)) 
DimPlot(Th1,reduction = "pca",group.by = "Phase")
plot1<-DimPlot(Tfh,reduction = "pca",group.by = "Phase")+ggtitle("Tfh - Phase")+theme(legend.position = "none")
plot2<-DimPlot(Th1,reduction = "pca",group.by = "Phase")+ggtitle("Th1 - Phase")
plot1+plot2

DimHeatmap(Th1, dims = 1:15, cells = 500, balanced = TRUE)
ElbowPlot(Th1,ndims=50) #计算数据维度
Th1 <- RunUMAP(Th1, dims = 1:10)
DimPlot(Th1, reduction = 'umap')

Th1 <- FindNeighbors(Th1, dims = 1:10)
Th1 <- FindClusters(
  object = Th1,
  resolution = c(seq(.1,1,.1))
) #可以看到不同的resolution ，分群的变化情况
clustree(Th1@meta.data, prefix = "RNA_snn_res.",)
Th1 <- FindClusters(Th1, resolution = 0.4)
# Look at cluster IDs of the first 5 cells
head(Idents(Th1), 5)
table(Th1$seurat_clusters) 

DimPlot(Th1, reduction = 'umap',label = T)



genes_to_check = c("Tbx21","Ifng","Cxcr3","Stat4","Il12rb2" #Th1
)
#DotPlot(Tfh, group.by = 'seurat_clusters',
#        features = unique(genes_to_check)) + RotatedAxis()
FeaturePlot(Th1,features = unique(genes_to_check))
FeaturePlot(Th1,features = "Acaca")

Th1.markers <- FindAllMarkers(Th1, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top10markers<-Th1.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.csv(Th1.markers,file = "Th1.markers.csv")
DimPlot(Th1,reduction = "umap",group.by = "group")

saveRDS(Th1, file = "./Th1_01.RDS")
#Th1<-readRDS( file = "./Th1_01.RDS")

DoHeatmap(Th1,features = top10markers$gene, size = 3)
new.cluster.ids <- c("c11_Th1_Ccl5", "c12_Th1_Vim", "c13_Th1_Cenpa",
                     "c14_Th1_Hist1h1b","c15_Th1_Tcf7_Inpp4b","c16_Th1_Gzma",
                     "c17_Th1_Lig1","c18_Th1_Ccl4",
                     "c19_Th1_Isg15","c110_Th1_Tcf7_Asap1")
new.cluster.ids <- c("c11_Th1_Ccl5", "c12_Th1_Vim", "c13_Th1_Cenpa",
                     "c14_Th1_Hist1h1b","c15_Th1_Ccl5","c16_Th1_Tcf7",
                     "c17_Th1_Lig1","c18_Th1_Rgs1","c18_Th1_Rgs1","c16_Th1_Tcf7")
names(new.cluster.ids) <- levels(Th1)
Th1 <- RenameIdents(Th1, new.cluster.ids)
DimPlot(Th1, reduction = "umap", label = F, pt.size = 0.5,cols = c("c11_Th1_Ccl5"="#1F77B4", 
                                                                   "c12_Th1_Vim"="#FF7F0E", 
                                                                   "c13_Th1_Cenpa"="#2CA02C",
                                                                   "c14_Th1_Hist1h1b"="#D62728",
                                                                   "c15_Th1_Ccl5"="#8C564B",
                                                                   "c16_Th1_Tcf7"="#9467BD",
                                                                   "c17_Th1_Lig1"="#E377C2",
                                                                   "c18_Th1_Rgs1"="#ECA123",
                                                                   "c19_Th1_Isg15"="#BCBD22",
                                                                   "c110_Th1_Tcf7_Asap1"="#7F7F7F")) #+ NoLegend()
FeaturePlot(Th1,features = "Th1_marker_feature",cols = c("lightgrey", "#CC3333"))
Th1$Th1_clu<-Idents(Th1)
Th1.markers <- FindAllMarkers(Th1, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(Th1.markers,file = "Th1.markers(dim10res0.6)8.csv")



saveRDS(Th1, file = "Th1_02.RDS")
#Th1<-readRDS( file = "./Th1_02.RDS")


#放回
metadata <- Acaca@meta.data
metadata$cell_type <- NA
#metadata$cell_type <- Tfh@meta.data[match(rownames(Acaca@meta.data), rownames(Tfh@meta.data)), "Tfh_clu"]
#metadata$cell_type <- Th1@meta.data[match(rownames(Acaca@meta.data), rownames(Th1@meta.data)), "Th1_clu"]
#直接合并（当细胞完全不重叠时）
metadata$cell_type <- coalesce(
  Th1@meta.data[match(rownames(Acaca@meta.data), rownames(Th1@meta.data)), "Th1_clu"],
  Tfh@meta.data[match(rownames(Acaca@meta.data), rownames(Tfh@meta.data)), "Tfh_clu"],
  "c31_Tcm_Sell"  # 默认值
)
print(table(metadata$cell_type))

celltype_names <- NULL
for(i in 1:dim(metadata)[1]) {
  sub_data <- metadata[i,]
  if(is.na(sub_data$cell_type)) {
    sub_data$cell_type <- sub_data$cluster
    celltype_names <- c(celltype_names, sub_data$cell_type)
  } else {
    celltype_names <- c(celltype_names, sub_data$cell_type)
  }
}
print(table(celltype_names))

metadata$cell_type <- celltype_names
metadata$cell_type <- factor(metadata$cell_type)
print(table(metadata$cell_type))

Acaca@meta.data <- metadata

cols=c("T101_Th1_Ccl5"="#FF0000","T102_Th1_Vim"="#FF6666","T103_Th1_Cenpa"="#FFB6C1",
                 "T104_Th1_Hist1h1b"="#D4A0FF","T105_Th1_Gzma"="#5E1914","T106_Th1_Tcf7_Inpp4b"="#C71585",
                 "T107_Th1_Lig1"="#FF69B4","T108_Th1_Ccl4"="#FFAA5C","T109_Th1_Isg15"="#B22222",
                 "T110_Th1_Tcf7_Asap1"="#CD5B45",
                 "T201_Tfh_Nkg7"="#63B8FF", "T202_Tfh_Tnfrsf4"="#5D8AA8","T203_Tfh_Gm2682"="#008B8B",
                 "T204_Tfh_Klf2"="#7AC5CD","T205_Tfh_Izumo1r"="#4682B4","T206_Tfh_Isg15"="#6A5ACD",
                 "T301_Tcm_Sell"="#FFD92F")
cols=c("c21_pre-Tfh_Ccr7"="#17BECF","c22_pre-Tfh_Tbx21"="#FFBB78",  "c23_classical-Tfh_Izumo1r"="#98DF8A",
       "c24_classical-Tfh_Tnfrsf4"="#C5B0D5","c25_effector-Tfh_Cd69"="#8C564B",
       "c11_Th1_Ccl5"="#1F77B4",  "c12_Th1_Vim"="#FF7F0E", "c13_Th1_Cenpa"="#2CA02C",
       "c14_Th1_Hist1h1b"="#D62728", "c15_Th1_Tcf7_Inpp4b"="#AEC7E8", "c16_Th1_Gzma"="#9467BD",
       "c17_Th1_Lig1"="#E377C2", #"T108_Th1_Ccl4"="",
       "c18_Th1_Isg15"="#BCBD22",
       "c19_Th1_Tcf7_Asap1"="#7F7F7F",
       "c31_Tcm_Sell"="#FFD92F")
cols=c("c21_Tfh_Ccr7"="#17BECF","c22_Tfh_Izumo1r"="#FFBB78",  "c23_Tfh_Cd69"="#98DF8A",
       "c11_Th1_Ccl5"="#1F77B4",  "c12_Th1_Vim"="#FF7F0E", "c13_Th1_Cenpa"="#2CA02C",
       "c14_Th1_Hist1h1b"="#D62728", "c15_Th1_Tcf7_Inpp4b"="#AEC7E8", "c16_Th1_Gzma"="#9467BD",
       "c17_Th1_Lig1"="#E377C2", "c18_Th1_Ccl4"="#ECA123",
       "c19_Th1_Isg15"="#BCBD22",
       "c110_Th1_Tcf7_Asap1"="#7F7F7F",
       "c31_Tcm_Sell"="#FFD92F")
cols = c("c21_Tfh_Ccr7"="#17BECF","c22_Tfh_Izumo1r"="#FFBB78",  "c23_Tfh_Cd69"="#98DF8A",
         "c11_Th1_Ccl5"="#1F77B4","c12_Th1_Vim"="#FF7F0E","c13_Th1_Cenpa"="#2CA02C",
         "c14_Th1_Hist1h1b"="#D62728","c15_Th1_Ccl5"="#8C564B","c16_Th1_Tcf7"="#9467BD",
         "c17_Th1_Lig1"="#E377C2","c18_Th1_Rgs1"="#ECA123","c19_Th1_Isg15"="#BCBD22",
         "c110_Th1_Tcf7_Asap1"="#7F7F7F",
         "c31_Tcm_Sell"="#FFD92F")


DimPlot(Acaca, reduction ='umap', label = TRUE, label.size = 5, pt.size = 1, group.by ="big_clu") + ggtitle('original celltype')
DimPlot(Acaca, reduction ='umap', label = TRUE, label.size = 5, pt.size = 1, group.by ='cell_type') + ggtitle('new celltype')
DimPlot(Acaca, reduction ='umap', label = F, label.size = 5, pt.size = 1, group.by ='cell_type',
        cols = cols) 
Acaca$big_clu<-Idents(Acaca)

Acaca.KO<-Acaca[,Acaca@meta.data$group %in% c("AcKO")]
Acaca.Cl<-Acaca[,Acaca@meta.data$group %in% c("Ctrl")]
plot3<-DimPlot(Acaca.KO, reduction ='umap', label = F, label.size = 5, pt.size = 1, group.by ='cell_type',
               cols = cols) +theme(legend.position = "none")+ ggtitle('Acaca.KO') 
plot4<-DimPlot(Acaca.Cl, reduction ='umap', label = F, label.size = 5, pt.size = 1, group.by ='cell_type',
               cols = cols) + ggtitle('Ctrl') 
plot3+plot4

Idents(Acaca)<-Acaca$big_clu
define_gene<-unique(c("Ptprc","Cd3d","Cd4",
                      "Tbx21","Ifng","Cxcr3","Stat4","Il12rb2", #Th1
                      "Bcl6","Pdcd1","Cxcr5","Il21","Tox","Icos","Batf", #Tfh
                      "Tcf7","Sell","Ccr7","Lef1","Il7r",
                      
                      "Ccl5","Malat1","Btg1",
                      "Lgals1","Vim","Lgals3",
                      "Cenpa","Ccnb2","Hmgb2",
                      "Hist1h1b","Hist1h4d","Hist1h2ae",
                      "Cx3cr1","Zeb2","Gzma",
                      "Tcf7","Tnfsf8","Inpp4b",
                      "Lig1","Mcm3","Hells",
                      "Tnfrsf4","Srgn","Ccl4",
                      "Ifit1","Ifit3","Isg15",
                      "Nsg2","Tcf7","Asap1",
                      
                      "Nkg7","S100a4","Ctla2a",
                      "Tnfrsf4","Batf","Mif",
                      "Gm2682","Rflnb","Itga4",
                      "Klf2","Emp3","Ripor2",
                      "Izumo1r","Sostdc1","Malt1"
                      ))
define_gene<-unique(c(#Th1 associated：
                      "Tbx21", "Ifng", "Gzmb", "Ccl5", "Cxcr6", "Ccr5", "Ifngr1",
                      "Il18r1", "Il18rap", "Havcr2", "Klrg1",  "Selplg",
                      #Tfh associated：
                      "Bcl6", "Tcf7", "Ascl2", "Tox2", "Cxcr5", "Cxcr4",
                      "Pdcd1", "Icos",  "Izumo1r", "Tnfsf8",  "Il21",
                      #memory:
                      "Lef1", "Sell", "Ccr7", "Il7r"))
DotPlot(Acaca,features = define_gene)+
  scale_color_gradientn(
    colours = c("#FFF7EC", "#FEE8C8", "#FDBB84", "#E6550D", "#A63603"),  # 添加中间过渡
    values = scales::rescale(c(-0.5, 0, 0.3, 0.6, 1))
  )+
  theme(axis.text.x = element_text(angle = 45,hjust = 1))

# 假设 define_gene 是需要展示的基因列表
gene_groups <- data.frame(
  gene = define_gene,
  group = c(rep("Th1", 12), rep("Tfh", 11), rep("Memory",4))  # 按实际分组修改
)

library(forcats)

# 1. 确保基因分组顺序正确（反转原顺序）
gene_groups <- gene_groups %>%
  mutate(group = fct_rev(factor(group)))  # 关键步骤：反转因子顺序

# 合并到原始数据
dotplot_data <- DotPlot(Acaca, features = define_gene)$data %>%
  left_join(gene_groups, by = c("features.plot" = "gene"))
dotplot_data$id <- factor(dotplot_data$id,levels = c("Th1","Tfh","Tcm"),ordered = T)
dotplot_data$features.plot <- factor(dotplot_data$features.plot,levels = c(#Th1 associated：
  "Tbx21", "Ifng", "Gzmb", "Ccl5", "Cxcr6", "Ccr5", "Ifngr1",
  "Il18r1", "Il18rap", "Havcr2", "Klrg1",  "Selplg",
  #Tfh associated：
  "Bcl6", "Tcf7", "Ascl2", "Tox2", "Cxcr5", "Cxcr4",
  "Pdcd1", "Icos",  "Izumo1r", "Tnfsf8",  "Il21",
  #memory:
  "Lef1", "Sell", "Ccr7", "Il7r"),ordered = T)
# 2. 绘图（调整字体和背景）
ggplot(dotplot_data, aes(x = features.plot, y = id, size = pct.exp, color = avg.exp.scaled)) +
  geom_point() +
  scale_color_gradientn(
    colours = c("#FFF7EC", "#FEE8C8", "#FDBB84", "#E6550D", "#A63603"),
    values = scales::rescale(c(0, 0.3, 0.6, 0.8, 1))
  ) +
  facet_grid(~ group, scales = "free_x", space = "free_x") +
  theme_bw(base_size = 16) +  # 基础字体16pt
   theme(
    # 字体调整
    axis.text.x = element_text(angle = 45, hjust = 1, size = 16,face = "italic"),  # 基因名放大
    axis.text.y = element_text(size = 16),                          # 细胞类群放大
    axis.title.y = element_text(size = 18),                         # y轴标题更大
    strip.text = element_text(face = "bold", size = 18),            # 分面标签加粗放大
    
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    
    # 背景优化
    panel.background = element_rect(fill = "white"),                # 强制白背景
    panel.grid.major = element_line(color = "grey95"),              # 浅灰色网格线
    panel.border = element_blank(),                                 # 去除分面边框
    strip.background = element_rect(fill = "white"),                # 分面标签白底
    
    # 间距调整
    panel.spacing = unit(0.1, "lines"),                             # 分面间距微调
    plot.margin = unit(c(1, 1, 1, 1), "cm")                         # 整体边距
  ) +
  labs(x = NULL, y = "Cell Cluster")


saveRDS(Acaca, file = "Acaca_13(new).RDS")
#Acaca<-readRDS( file = "./Acaca_13.RDS")

# Load required packages
library(Seurat)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

# 1. Load the Acaca.RDS data
#Acaca <- readRDS("Acaca_13.RDS")


# 1. 定义基因和颜色
genes_tfh <- c("Tcf7", "Asap1", "Nt5e", "Rgs10", "Tnfsf8", "Cxcr4", "Cxcr5", "Bcl6", "S100a11")
genes_th1 <- c("Ephx1", "Ccr5", "Ahnak", "Plek", "S100a4", "Ifngr1", "Lgals3", "Gzmb", "Cxcr6", "Nkg7", "Chsy1")
genes_shared <- "Ifng"
genes_tcm <- "Sell"
all_genes <- c(genes_tfh, genes_th1, genes_shared, genes_tcm)

group_colors <- c(
  "Tfh" = "#5392CE", "Th1" = "#B266A5", "Shared" = "#66C2A5", "Tcm" = "#FFD92F"
)

# 2. 提取表达矩阵
expr_matrix <- as.matrix(GetAssayData(Acaca, assay = "RNA", slot = "data")[all_genes, ])
expr_matrix<- t(scale(t(expr_matrix)))  # 按行（基因）Z-score归一化
expr_matrix[expr_matrix > 3] <- 3   # 高于5的值截断为5
expr_matrix[expr_matrix < -3] <- -3 # 低于-5的值截断为-5

# 3. 创建注释
annotation_col <- data.frame(
  CellType = factor(Acaca$big_clu),
  row.names = colnames(Acaca)
)
row_annotation <- data.frame(
  GeneGroup = factor(c(
    rep("Tfh", length(genes_tfh)),
    rep("Th1", length(genes_th1)),
    rep("Shared", length(genes_shared)),
    rep("Tcm", length(genes_tcm))
  ), levels = c("Tfh", "Th1", "Shared", "Tcm")),
  row.names = all_genes
)
annotation_colors <- list(
  CellType = c("c1_Th1" = "#CC3333", "c2_Tfh" = "#5392CE", "c3_Tcm" = "#FFD92F"),
  GeneGroup = group_colors
)

# 4. 细胞排序（按 big_clu 分组）
set.seed(124)
sampled_cells <- sample(colnames(expr_matrix), 1000)  # 先抽样
cell_order <- order(annotation_col[sampled_cells, "CellType"])  # 按 CellType 排序
sampled_cells <- sampled_cells[cell_order]  # 应用排序

# 5. 绘制热图（无聚类，按分群排序）
pheatmap(
  mat = expr_matrix[, sampled_cells],
  annotation_col = annotation_col[sampled_cells, , drop = FALSE],
  annotation_row = row_annotation,
  annotation_colors = annotation_colors,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),  # 红蓝渐变适合Z-score
  breaks = seq(-2, 2, length.out = 100),  # 固定颜色范围
  show_colnames = FALSE,
  cluster_rows = FALSE,
  cluster_cols = FALSE,  # 关键：取消聚类，按提供的顺序显示
  fontsize_row = 8,
  gaps_col = cumsum(table(annotation_col[sampled_cells, "CellType"])),  # 添加分群间隔线
  main = "Gene Expression"
)

library(pheatmap)
library(RColorBrewer)

# 3. 获取表达矩阵（全数据）
expr_matrix <- as.matrix(GetAssayData(Acaca, assay = "RNA", slot = "data")[all_genes, ])

# 4. 创建注释
## 细胞注释（按big_clu分组）
annotation_col <- data.frame(
  CellType = factor(Acaca$big_clu,
                    levels = c("c1_Th1", "c2_Tfh", "c3_Tcm")), # 指定顺序
  row.names = colnames(Acaca)
)

## 基因注释
row_annotation <- data.frame(
  GeneGroup = factor(c(
    rep("Tfh", length(genes_tfh)),
    rep("Th1", length(genes_th1)),
    rep("Shared", length(genes_shared)),
    rep("Tcm", length(genes_tcm))
  ), levels = c("Tfh", "Th1", "Shared", "Tcm")),
  row.names = all_genes
)

# 5. 颜色映射
annotation_colors <- list(
  CellType = c("c1_Th1" = "#CC3333", 
               "c2_Tfh" = "#5392CE", 
               "c3_Tcm" = "#FFD92F"),
  GeneGroup = group_colors
)

# 6. 按细胞类型排序（取消聚类）
cell_order <- order(annotation_col$CellType) # 获取排序索引
expr_matrix <- expr_matrix[, cell_order] # 按分群排序表达矩阵
annotation_col <- annotation_col[cell_order, , drop = FALSE] # 同步排序注释

# 7. Z-score归一化（行归一化）
scale_rows <- function(x) {
  t(scale(t(x)))
}
expr_matrix_norm <- expr_matrix[rowSums(expr_matrix) > 0, ] # 过滤全零基因
expr_matrix_norm <- scale_rows(expr_matrix_norm)

# 8. 绘制热图
pheatmap(
  mat = expr_matrix_norm,
  annotation_col = annotation_col,
  annotation_row = row_annotation,
  annotation_colors = annotation_colors,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks = seq(-2, 2, length.out = 100),
  show_colnames = FALSE,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  gaps_col = cumsum(table(annotation_col$CellType)), # 分群间隔线
  fontsize_row = 8,
  main = "Normalized Expression"
)
