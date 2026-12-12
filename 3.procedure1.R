library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)

cols=c("T101_Th1_Ccl5"="#FF0000","T102_Th1_Vim"="#FF6666","T103_Th1_Cenpa"="#FFB6C1",
       "T104_Th1_Hist1h1b"="#D4A0FF","T105_Th1_Gzma"="#5E1914","T106_Th1_Tcf7_Inpp4b"="#C71585",
       "T107_Th1_Lig1"="#FF69B4","T108_Th1_Ccl4"="#FFAA5C","T109_Th1_Isg15"="#B22222",
       "T110_Th1_Tcf7_Asap1"="#CD5B45",
       "T201_Tfh_Nkg7"="#63B8FF", "T202_Tfh_Tnfrsf4"="#5D8AA8","T203_Tfh_Gm2682"="#008B8B",
       "T204_Tfh_Klf2"="#7AC5CD","T205_Tfh_Izumo1r"="#4682B4","T206_Tfh_Isg15"="#6A5ACD",
       "T301_Tcm_Sell"="#FFD92F")
cols = c("T201_Tfh_Ccr7"="#63B8FF", #"T202_Tfh_Tnfrsf4"="#5D8AA8", 
         "T202_Tfh_Izumo1r"="#008B8B",#"T204_Tfh_Klf2"="#7AC5CD",
         "T203_Tfh_Cd69"="#4682B4",#"T206_Tfh_Isg15"="#6A5ACD"
        "T101_Th1_Ccl5"="#1F77B4",  "T102_Th1_Vim"="#FF7F0E", "T103_Th1_Cenpa"="#2CA02C",
          "T104_Th1_Hist1h1b"="#D62728", "T105_Th1_Tcf7_Inpp4b"="#8C564B", "T106_Th1_Gzma"="#9467BD",
          "T107_Th1_Lig1"="#E377C2", #"T108_Th1_Ccl4"="",
          "T108_Th1_Isg15"="#BCBD22",
          "T109_Th1_Tcf7_Asap1"="#7F7F7F")
cols=c("c21_pre-Tfh_Ccr7"="#17BECF","c22_pre-Tfh_Tbx21"="#FFBB78",  "c23_classical-Tfh_Izumo1r"="#98DF8A",
       "c24_classical-Tfh_Tnfrsf4"="#C5B0D5","c25_effector-Tfh_Cd69"="#8C564B",
       "T101_Th1_Ccl5"="#1F77B4",  "T102_Th1_Vim"="#FF7F0E", "T103_Th1_Cenpa"="#2CA02C",
       "T104_Th1_Hist1h1b"="#D62728", "T105_Th1_Tcf7_Inpp4b"="#AEC7E8", "T106_Th1_Gzma"="#9467BD",
       "T107_Th1_Lig1"="#E377C2", #"T108_Th1_Ccl4"="",
       "T108_Th1_Isg15"="#BCBD22",
       "T109_Th1_Tcf7_Asap1"="#7F7F7F",
       "T301_Tcm_Sell"="#FFD92F")
cols = c("c11_Th1_Ccl5"="#1F77B4","c12_Th1_Vim"="#FF7F0E","c13_Th1_Cenpa"="#2CA02C",
         "c14_Th1_Hist1h1b"="#D62728","c15_Th1_Ccl5"="#8C564B","c16_Th1_Tcf7"="#9467BD",
         "c17_Th1_Lig1"="#E377C2","c18_Th1_Rgs1"="#ECA123","c19_Th1_Isg15"="#BCBD22",
         "c110_Th1_Tcf7_Asap1"="#7F7F7F") #+ NoLegend()



#百分比堆叠条形图
# 假设Acaca是您的Seurat对象，且已包含细胞亚群分类（存储在meta.data的"celltype"列）
# 计算各样本（sample_id）中细胞亚群的百分比
percent_data <- Acaca@meta.data %>%
  group_by(group, cell_type) %>%  # 按样本和细胞类型分组
  summarise(count = n()) %>%         # 计算每组的细胞数
  mutate(percentage = count / sum(count) * 100)  # 计算百分比

percent_data$bigclu<-ifelse(substr(percent_data$cell_type,2,2)==1,"c1_Th1",
                            ifelse(substr(percent_data$cell_type,2,2)==2,"c2_Tfh","c3_Tcm"))

# 检查数据结构
head(percent_data)

percent_data$group <- factor(percent_data$group, levels = c("Ctrl","AcKO" ))
a1<-ggplot(percent_data, aes(x = group, y = percentage, fill = cell_type)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  labs(x = "Group", y = "Percentage (%)", fill = "Cell Type") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),  # 去除主网格线
    panel.grid.minor = element_blank(),   # 去除次要网格线
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
  ) + scale_fill_manual(values = cols) 
a3<-a1+facet_grid(. ~ bigclu, scales = "free_x", space = "free_x")

a2<-ggplot(percent_data, aes(x = group, y = count, fill = cell_type)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  labs(x = "Group", y = "Count", fill = "Cell Type") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),  # 去除主网格线
    panel.grid.minor = element_blank(),   # 去除次要网格线
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
  ) + scale_fill_manual(values = cols)
a4<-a2+facet_grid(. ~ bigclu, scales = "free_x", space = "free_x")
a1+a2+cowplot::get_legend(ggplot(percent_data, aes(x = group, y = count, fill = cell_type)) +
                            geom_bar(stat = "identity", position = "stack", width = 0.7) +
                            labs(x = "Group", y = "Count", fill = "Cell Type") +
                            theme_minimal(base_size = 14) +
                            theme(
                              panel.grid.major = element_blank(),  # 去除主网格线
                              panel.grid.minor = element_blank(),   # 去除次要网格线
                              axis.text.x = element_text(angle = 45, hjust = 1),
                              legend.position = "right",
                              panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
                            ) + scale_fill_manual(values = cols)
)
a3+a4+cowplot::get_legend(ggplot(percent_data, aes(x = group, y = count, fill = cell_type)) +
                            geom_bar(stat = "identity", position = "stack", width = 0.7) +
                            labs(x = "Group", y = "Count", fill = "Cell Type") +
                            theme_minimal(base_size = 14) +
                            theme(
                              panel.grid.major = element_blank(),  # 去除主网格线
                              panel.grid.minor = element_blank(),   # 去除次要网格线
                              axis.text.x = element_text(angle = 45, hjust = 1),
                              legend.position = "right",
                              panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
                            ) + scale_fill_manual(values = cols)
                          )


Th1_percent <- Th1@meta.data %>%
  group_by(group, Th1_clu) %>%  # 按样本和细胞类型分组
  summarise(count = n()) %>%         # 计算每组的细胞数
  mutate(percentage = count / sum(count) * 100)  # 计算百分比

a5<-ggplot(Th1_percent, aes(x = group, y = percentage, fill = Th1_clu)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7#,color="black"
           ) +
  labs(x = "Group", y = "Percentage (%)", fill = "Cell Type") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),  # 去除主网格线
    panel.grid.minor = element_blank(),   # 去除次要网格线
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
  ) + scale_fill_manual(values = cols) 

a6<-ggplot(Th1_percent, aes(x = group, y = count, fill = Th1_clu)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7#,color="black"
           ) +
  labs(x = "Group", y = "Count", fill = "Cell Type") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),  # 去除主网格线
    panel.grid.minor = element_blank(),   # 去除次要网格线
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right", #legend.key = element_rect(fill = "black", size = 0.1),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
  ) + scale_fill_manual(values = cols) 
a5+a6+labs(fill="T1_Th1")



Tfh_percent <- Tfh@meta.data %>%
  group_by(group, Tfh_clu) %>%  # 按样本和细胞类型分组
  summarise(count = n()) %>%         # 计算每组的细胞数
  mutate(percentage = count / sum(count) * 100)  # 计算百分比

# 调整因子水平确保Ctrl组在前
Tfh_percent$group <- factor(Tfh_percent$group, levels = c("Ctrl","AcKO" ))
a7 <- ggplot(Tfh_percent, aes(x = group, y = percentage, fill = Tfh_clu)) +
  geom_bar(stat = "identity", 
           position = "stack", 
           width = 0.7,
           color = "black",        # 添加黑框
           linewidth = 0.5) +      # 边框粗细
  labs(x = "Group", y = "Percentage (%)", fill = "Cell Type") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1)
  ) + 
  scale_fill_manual(values = cols)

a8 <- ggplot(Tfh_percent, aes(x = group, y = count, fill = Tfh_clu)) +
  geom_bar(stat = "identity", 
           position = "stack", 
           width = 0.7,
           color = "black",        # 添加黑框
           linewidth = 0.5) +      # 边框粗细
  labs(x = "Group", y = "Count", fill = "T2_Tfh") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right",
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    legend.key = element_rect(color = "black", linewidth = 0.5)  # 图例加黑框
  ) + 
  scale_fill_manual(values = cols)
a7+a8+labs(fill="T2_Tfh")



#R(o/e)
library(Startrac)
library(ggplot2)
library(tictoc)
library(ggpubr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(tidyverse)
library(sscVis)

in.dat<-Acaca@meta.data
# 计算OR比值比时可改为method = "fisher"
R_oe <- calTissueDist(in.dat,
                      byPatient = F,
                      colname.cluster = "cell_type",
                      #colname.patient = "group",
                      colname.tissue = "group",
                      method = "chisq", 
                      min.rowSum = 0) 
R_oe

col_fun <- colorRamp2(
  breaks = c(0.25, 1, 1.75),  # 数值范围
  colors = c("#2166AC", "white", "#B2182B")  # 蓝-白-红
)

Heatmap(as.matrix(R_oe),
        show_heatmap_legend = T, 
        cluster_rows = T, 
        cluster_columns = T,
        row_names_side = 'right', 
        show_column_names = T,
        show_row_names = T,
        col = col_fun,
        row_names_gp = gpar(fontsize = 10),
        column_names_gp = gpar(fontsize = 10),
        heatmap_legend_param = list(
          title = "R_o/e",
          at =  seq(0.25, 1.75, by = 0.5),
          labels =  seq(0.25, 1.75, by = 0.5)
          #legend_gp = gpar(fill = col_fun(at))
        ),
        cell_fun = function(j, i, x, y, width, height, fill) {
          grid.text(sprintf("%.2f", R_oe[i, j]), x, y, gp = gpar(fontsize = 8))
        }
)



#MiloR
rm(list = ls())
library(stringr)
library(Seurat)
#BiocManager:: install ("miloR") 
library(miloR)
library(scater)
library(scran)
library(dplyr)
library(patchwork)
library(qs)
library(BiocParallel)
register(MulticoreParam(workers = 4, progressbar = TRUE))


Acaca<-readRDS("Acaca_13.RDS")
# 由于需要输入SingleCellExperiment对象
# 因此先进行转化一下
Acaca_pre <- as.SingleCellExperiment(Acaca)
# 构建miloR对象
Acaca_pre <- Milo(Acaca_pre)
Acaca_pre

# d值与降维时选定的pca值一致
# k值与FindNeighbors时选定的值一致
reducedDims(Acaca_pre)
# List of length 4
# names(4): PCA HARMONY UMAP TSNE
Acaca_pre <- buildGraph(Acaca_pre, k = 15, d = 15,reduced.dim = "PCA")

# 定义数据点的值(Prop)
# 对于小于3万细胞的数据集,Prop设为0.1
# 对于超过3万细胞的数据集,prop设为0.05。
Acaca_pre <- makeNhoods(Acaca_pre, prop = 0.1, k = 15, d = 15, 
                        refined = TRUE, reduced_dims = "PCA")
plotNhoodSizeHist(Acaca_pre)

Acaca_pre<- countCells(Acaca_pre, 
                    meta.data = as.data.frame(colData(Acaca_pre)),
                    sample="group")

# colData(scRNA_pre) 相当于代表了metadata的信息
# sample代表了样本数
head(nhoodCounts(Acaca_pre))
# 这个步骤能够给scRNA_pre数据中增加一个n*m的matrix
# n代表不同的neighborhood数量,m代表实验样本


traj_design <- data.frame(colData(Acaca_pre))[,c("group","orig.ident")]
traj_design <- distinct(traj_design)
rownames(traj_design) <- traj_design$group
#重新排序行名以匹配nhoodCounts（milo）的列
traj_design <- traj_design[colnames(nhoodCounts(Acaca_pre)), , drop=FALSE]
traj_design$group <- factor(traj_design$group, level = c("AcKO", "Ctrl"))
traj_design


# Milo使用cydar引入的Spatial FDR校正的变体，该校正考虑了邻域之间的重叠。具体来说，每个假设检验的P值都通过k个最近邻距离的倒数进行加权。要使用这个统计量，首先需要在Milo对象中存储最近邻之间的距离。
Acaca_pre <- calcNhoodDistance(Acaca_pre, d=15, reduced.dim = "PCA")


# 把批次和分组信息加到design中去
da_results <- testNhoods(Acaca_pre,design = ~ group, design.df = traj_design)
da_results %>%
  arrange(SpatialFDR) %>%
  head()

# 可以看一下柱状图和点图
ggplot(da_results, aes(PValue)) + geom_histogram(bins=50)
ggplot(da_results, aes(logFC, -log10(SpatialFDR))) + 
  geom_point() +
  geom_hline(yintercept = 1) ## Mark significance threshold (10% FDR)


scRNA_milo <- buildNhoodGraph(scRNA_milo)

## Plot single-cell UMAP
umap_pl <- plotReducedDim(Acaca_pre, dimred = "UMAP", 
                          colour_by="orig.ident", text_by = "cell_type", 
                          text_size = 3, point_size=0.5) + guides(fill="none")
umap_pl

## Plot neighbourhood graph
nh_graph_pl <- plotNhoodGraphDA(Acaca_pre, da_results,
                                layout="UMAP",alpha=0.9)  #alpha默认0.1

umap_pl + nh_graph_pl +
  plot_layout(guides="collect")


da_results <- annotateNhoods(Acaca_pre, 
                             da_results, 
                             coldata_col = "cell_type")
head(da_results)

ggplot(da_results, aes(cell_type_fraction)) + geom_histogram(bins=50)

str(da_results)
table(da_results$cell_type)
range(da_results$SpatialFDR)
plotDAbeeswarm(da_results, group.by = "celltype",alpha = 0.9) # alpha默认0.1


## Add log normalized count to Milo object
Acaca_pre <- logNormCounts(Acaca_pre)

# alpha默认0.1,所以SpatialFDR < 0.9是修改过的
da_results$NhoodGroup <- as.numeric(da_results$SpatialFDR < 0.9 & da_results$logFC < 0)
da_nhood_markers <- findNhoodGroupMarkers(Acaca_pre, da_results, 
                                          subset.row = rownames(Acaca_pre), 
                                          aggregate.samples = TRUE, # 建议设置为TRUE
                                          sample_col = "orig.ident")
head(da_nhood_markers)

#在许多情况下，DA邻域位于KNN图的不同区域，将所有重要的 DA 群体分组在一起可能并不理想,因为它们可能包括非常不同细胞类型的细胞。
# 对于这种场景,开发者用了一个邻里函数,它使用社区检测根据(1)两个邻域之间共享的小区数量将邻域划分为组;(2)DA 社区的倍数变化方向;(3)折叠变化的差异。

## Run buildNhoodGraph to store nhood adjacency matrix
Acaca_pre <- buildNhoodGraph(Acaca_pre)

## Find groups
da_results <- groupNhoods(Acaca_pre, da_results, 
                          max.lfc.delta = 2,da.fdr = 0.9)#da.fdr默认0，1
head(da_results)

plotNhoodGroups(Acaca_pre, da_results, layout="UMAP") 
plotDAbeeswarm(da_results, "NhoodGroup",alpha = 0.9) #alpha默认是0.1

