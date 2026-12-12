rm(list = ls())
setwd("D://Acaca")

library(Seurat)
library(stringr)# 加载所有的样本
library(dplyr)
library(patchwork)
library(Hmisc)
library(data.table)

cols=c("T101_Th1_Ccl5"="#FF0000","T102_Th1_Vim"="#FF6666","T103_Th1_Cenpa"="#FFB6C1",
       "T104_Th1_Hist1h1b"="#D4A0FF","T105_Th1_Gzma"="#5E1914","T106_Th1_Tcf7_Inpp4b"="#C71585",
       "T107_Th1_Lig1"="#FF69B4","T108_Th1_Ccl4"="#FFAA5C","T109_Th1_Isg15"="#B22222",
       "T110_Th1_Tcf7_Asap1"="#CD5B45",
       "T201_Tfh_Nkg7"="#63B8FF", "T202_Tfh_Tnfrsf4"="#5D8AA8","T203_Tfh_Gm2682"="#008B8B",
       "T204_Tfh_Klf2"="#7AC5CD","T205_Tfh_Izumo1r"="#4682B4","T206_Tfh_Isg15"="#6A5ACD",
       "T301_Tcm_Sell"="#FFD92F")

#saveRDS(Th1, file = "Th1_02.RDS")
Th1<-readRDS( file = "./Th1_02(dim10res0.6).RDS")

#CytoTRACE（干性评估）
library(CytoTRACE)

table(is.na(Th1$Th1_clu))
####提取表型文件
table(Th1$Th1_clu)
phe <- Th1$Th1_clu
phe = as.character(phe)
names(phe) <- rownames(Th1@meta.data)
####提取表达矩阵
mat_Th1 <- as.matrix(Th1@assays$RNA@counts)
#mat_Th1[1:4,1:4]

#过滤低表达基因（可选）
#mat_Th1 <- mat_Th1[rowSums(mat_Th1 > 0) >= 10, ]

results_Th1 <- CytoTRACE(mat = mat_Th1,enableFast = TRUE)  # 显式启用快速模式

# 将CytoTRACE分数添加到Seurat元数据
Th1$cytoTRACE_score <- results_Th1$CytoTRACE[match(colnames(Th1), names(results_Th1$CytoTRACE))]

# 检查添加是否成功
head(Th1@meta.data[, c("Th1_clu", "cytoTRACE_score")])
saveRDS(Th1, file = "Th1_03.RDS")
#Th1<-readRDS( file = "./Th1_03.RDS")


plotCytoGenes(results_Th1, numOfGenes = 10,outputDir = "Th1")
plotCytoTRACE(results_Th1, phenotype = phe,gene = "Ifng",outputDir = "Th1")
plotCytoTRACE(results_Th1, phenotype = phe,gene = "Gzma",outputDir = "Th1")
plotCytoTRACE(results_Th1, phenotype = phe,gene = "Ccl5",outputDir = "Th1")

library(ggplot2)

# 按实验组（Acaca KO vs WT）比较干性
ggplot(Th1@meta.data, aes(x = group, y = cytoTRACE_score, fill = group)) +
  geom_violin(scale = "width") +
  geom_boxplot(width = 0.1, fill = "white") +
  labs(title = "CytoTRACE Score by Group", y = "Differentiation Potential (CytoTRACE)") +
  theme_classic()

FeaturePlot(Th1, features = "cytoTRACE_score", reduction = "umap", 
            pt.size = 1, order = TRUE) +
  viridis::scale_color_viridis(option = "A", name = "CytoTRACE Score") +
  ggtitle("CytoTRACE Score on UMAP")

# 按cell_type比较干性
ggplot(Th1@meta.data, aes(x = Th1_clu, y = cytoTRACE_score, fill = Th1_clu)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.6) +  # 移除异常值点
  # 散点 - 关键修改点
  geom_jitter(aes(color = Th1_clu, fill = Th1_clu), 
              shape = 21,          # 带边框的圆形
              alpha = 0.6, 
              size = 1.5, 
              width = 0.2) +
  # 颜色设置
  scale_fill_manual(values = cols[1:10]) +
  scale_color_manual(values = cols[1:10]) +  
  labs(
    title = "Predicted ordering by CytoTRACE",
    x = "Cell phenotypes",
    y = "Predicted ordering by CytoTRACE"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.position = "none"
  ) +
  scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1.0, 0.2))


#Slingshot（轨迹构建）
# 加载R包
# 首先你需要把这些包安装好
#BiocManager::install("slingshot")
suppressPackageStartupMessages({
  library(slingshot)
  library(SingleCellExperiment)
  library(qs)
  library(tidyverse)
  library(RColorBrewer)
})

# 加载数据


# 在这里为了减少计算压力，我们把高变基因提取出来
# 你可以跟我一样从 scale.data 中提取，也可以直接在 seurat 对象中找出来
scale.data <- Th1@assays$RNA@scale.data
scale.gene <- rownames(scale.data)

counts <- Th1@assays$RNA@counts
counts <- counts[scale.gene,]

# 将表达矩阵转换为SingleCellExperiment对象
# 输入需要counts矩阵，否则影响下游分析
sim <- SingleCellExperiment(assays = List(counts = counts)) 

# umap reduction
umap = Th1@reductions$umap@cell.embeddings
colnames(umap) = c('UMAP-1', 'UMAP-2')
# 将降维的结果添加到SingleCellExperiment对象中
reducedDims(sim) = SimpleList(UMAP = umap)

# metadata
meta = Th1@meta.data
# colData(sim)相当于meta.data，但他不是data.frame格式
# 所以需要分步赋予
colData(sim)$sampleId = meta$group
colData(sim)$celltype = meta$Th1_clu

rd = umap
plot(rd, col = rgb(0,0,0,.5), pch=16, asp = 1)

# 一行命令就可生成，这里计算是比较快的
sim <- slingshot(sim, 
                 clusterLabels = 'celltype',  # 选择colData中细胞注释的列名
                 reducedDim = 'UMAP',  
                 start.clus= "T104_Th1_Hist1h1b",  # 选择起点
                 end.clus = NULL     # 指定终点
)     
colnames(colData(sim))

plot(reducedDims(sim)$UMAP, pch=16, asp = 1)
lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1")) #使用RColorBrewer包的"Set1"调色板中的9种颜色
legend("right",
       legend = paste0("lineage",1:4), #图例文本为"lineage1"到"lineage6"
       col = unique(brewer.pal(4,"Set1")), # 图例颜色，取"Set1"调色板前6种不重复颜色
       inset=0.8,
       pch = 16)

# 假设 sim 是 Slingshot 的输出
saveRDS(sim, file = "Th1_slingshot_results_01.rds")
#sim <- readRDS("Th1_slingshot_results_01.rds")






#saveRDS(Tfh, file = "Tfh_02.RDS")
Tfh<-readRDS( file = "./Tfh_02(dim12res0.7).RDS")

#CytoTRACE（干性评估）
library(CytoTRACE)

table(is.na(Tfh$Tfh_clu))
####提取表型文件
table(Tfh$Tfh_clu)
phe <- Tfh$Tfh_clu
phe = as.character(phe)
names(phe) <- rownames(Tfh@meta.data)
####提取表达矩阵
mat_Tfh <- as.matrix(Tfh@assays$RNA@counts)
#mat_Tfh[1:4,1:4]

#过滤低表达基因（可选）
#mat_Tfh <- mat_Tfh[rowSums(mat_Tfh > 0) >= 10, ]

results_Tfh <- CytoTRACE(mat = mat_Tfh,enableFast = TRUE)  # 显式启用快速模式

# 将CytoTRACE分数添加到Seurat元数据
Tfh$cytoTRACE_score <- results_Tfh$CytoTRACE[match(colnames(Tfh), names(results_Tfh$CytoTRACE))]

# 检查添加是否成功
head(Tfh@meta.data[, c("Tfh_clu", "cytoTRACE_score")])
saveRDS(Tfh, file = "Tfh_03.RDS")
#Th1<-readRDS( file = "./Tfh_03.RDS")


plotCytoGenes(results_Tfh, numOfGenes = 10,outputDir = "Tfh")
plotCytoTRACE(results_Tfh, phenotype = phe,gene = "Bcl6",outputDir = "TFH")
plotCytoTRACE(results_Tfh, phenotype = phe,gene = "Tbx21",outputDir = "Tfh")
plotCytoTRACE(results_Tfh, phenotype = phe,gene = "CCR7",outputDir = "Tfh")

library(ggplot2)

# 按实验组（Acaca KO vs WT）比较干性
ggplot(Tfh@meta.data, aes(x = group, y = cytoTRACE_score, fill = group)) +
  geom_violin(scale = "width") +
  geom_boxplot(width = 0.1, fill = "white") +
  labs(title = "CytoTRACE Score by Group", y = "Differentiation Potential (CytoTRACE)") +
  theme_classic()

FeaturePlot(Tfh, features = "cytoTRACE_score", reduction = "umap", 
            pt.size = 1, order = TRUE) +
  viridis::scale_color_viridis(option = "A", name = "CytoTRACE Score") +
  ggtitle("CytoTRACE Score on UMAP")

# 按cell_type比较干性
ggplot(Tfh@meta.data, aes(x = Tfh_clu, y = cytoTRACE_score, fill = Tfh_clu)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.6) +  # 移除异常值点
  # 散点 - 关键修改点
  geom_jitter(aes(color = Tfh_clu, fill = Tfh_clu), 
              shape = 21,          # 带边框的圆形
              alpha = 0.6, 
              size = 1.5, 
              width = 0.2) +
  # 颜色设置
  scale_fill_manual(values = cols[11:16]) +
  scale_color_manual(values = cols[11:16]) +  
  labs(
    title = "Predicted ordering by CytoTRACE",
    x = "Cell phenotypes",
    y = "Predicted ordering by CytoTRACE"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.position = "none"
  ) +
  scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1.0, 0.2))


#Slingshot（轨迹构建）
# 加载R包
# 首先你需要把这些包安装好
#BiocManager::install("slingshot")
suppressPackageStartupMessages({
  library(slingshot)
  library(SingleCellExperiment)
  library(qs)
  library(tidyverse)
  library(RColorBrewer)
})

# 加载数据


# 在这里为了减少计算压力，我们把高变基因提取出来
# 你可以跟我一样从 scale.data 中提取，也可以直接在 seurat 对象中找出来
scale.data <- Tfh@assays$RNA@scale.data
scale.gene <- rownames(scale.data)

counts <- Tfh@assays$RNA@counts
counts <- counts[scale.gene,]

# 将表达矩阵转换为SingleCellExperiment对象
# 输入需要counts矩阵，否则影响下游分析
sim <- SingleCellExperiment(assays = List(counts = counts)) 

# umap reduction
umap = Tfh@reductions$umap@cell.embeddings
colnames(umap) = c('UMAP-1', 'UMAP-2')
# 将降维的结果添加到SingleCellExperiment对象中
reducedDims(sim) = SimpleList(UMAP = umap)

# metadata
meta = Tfh@meta.data
# colData(sim)相当于meta.data，但他不是data.frame格式
# 所以需要分步赋予
colData(sim)$sampleId = meta$group
colData(sim)$celltype = meta$Tfh_clu

rd = umap
plot(rd, col = rgb(0,0,0,.5), pch=16, asp = 1)

# 一行命令就可生成，这里计算是比较快的
sim <- slingshot(sim, 
                 clusterLabels = 'celltype',  # 选择colData中细胞注释的列名
                 reducedDim = 'UMAP',  
                 start.clus= "T202_Tfh_Tnfrsf4",  # 选择起点
                 end.clus = c("T204_Tfh_Klf2","T203_Tfh_Gm2682","T206_Tfh_Isg15")   # 指定终点
                 #omega=T,omega_scale=1
)     
colnames(colData(sim))

plot(reducedDims(sim)$UMAP, pch=16, asp = 1)
lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1")) #使用RColorBrewer包的"Set1"调色板中的9种颜色
legend("right",
       legend = paste0("lineage",1:3), #图例文本为"lineage1"到"lineage6"
       col = unique(brewer.pal(3,"Set1")), # 图例颜色，取"Set1"调色板前6种不重复颜色
       inset=0.8,
       pch = 16)

# 假设 sim 是 Slingshot 的输出
saveRDS(sim, file = "Tfh_slingshot_results_01.rds")
#sim <- readRDS("Tfh_slingshot_results_01.rds")


colors <- colorRampPalette(brewer.pal(11,'Spectral')[-6])(100) # 我们把这些颜色变成100个梯度，模拟渐变色
plotcol <- colors[cut(sim$slingPseudotime_3, breaks=100)] # 这里我们用cut函数把 lineage2 分割成100个区间，同一区间的细胞给与同一个颜色
plotcol[is.na(plotcol)] <- "lightgrey" # 不属于 lineage3 的点为NA，我们把他们变成灰色
plotcol
plot(reducedDims(sim)$UMAP, col = plotcol, pch=16, asp = 1)
lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
legend("right",
       legend = paste0("lineage",1:3),
       col = unique(brewer.pal(3,"Set1")),
       inset=0.8,
       pch = 16)


#tradeSeq
BiocManager::install("tradeSeq")

library(tradeSeq)
library(RColorBrewer)
library(SingleCellExperiment)
library(slingshot)

#1、预处理：准备输入数据
# 提取计数矩阵（SCE对象的assay数据）
diff.wilcox<-FindAllMarkers(Tfh,only.pos = T,min.pct = 0.1,thresh.use=0.1)
all.markes<-diff.wilcox %>% dplyr::select(gene,everything()) %>% subset(p_val<0.05)
diff.genes<-subset(all.markes,p_val_adj<0.001)$gene
counts <- Tfh@assays$RNA@counts
counts <- counts[unique(diff.genes),]
# 转换为SlingshotDataSet对象（tradeSeq的标准输入）
SDS <- SlingshotDataSet(sim)

set.seed(5)
icMat <- evaluateK(counts = counts, sds = SDS, k = 3:10, 
                   nGenes = 200, verbose = T)
#输出图形分为四个面板。
#左侧面板为我们想要评估的每个结数绘制了一个箱线图。绘制的值是该特定结值处基因的 AIC 与该基因在所有正在评估的结中的平均 AIC 的偏差。通常，对于节数较少，AIC 值会稍高，我们预计它们会随着节数的增加而降低。中间的两个面板绘制了所有基因中 AIC 的平均下降。左中面板简单地绘制了平均 AIC，而右中面板绘制了 AIC 相对于最低结数处平均 AIC 的变化
#最后，右图仅绘制了 AIC 值在评估的结数中显着变化的基因子集。
#对于基因的子集，将显示一个条形图，显示在特定结值下具有最低 AIC 的基因数量。

set.seed(7)
pseudotime <- slingPseudotime(sim, na = FALSE)
cellWeights <- slingCurveWeights(sim)
sce <- fitGAM(counts = counts, pseudotime = pseudotime, cellWeights = cellWeights,
              nknots = 6, verbose = FALSE)
saveRDS(sce,file="Tfh_sce_slingshot.RDS")

table(rowData(sce)$tradeSeq$converged)

assoRes <- associationTest(sce) # 拟时序相关基因
head(assoRes)
write.csv(assoRes,file = "Tfh_sc_tradeSeq_assoRes.csv")

plotSmoothers(sce,counts,gene=c("Il7r"))+ggtitle(c("Il7r"))+
  plotSmoothers(sce,counts,gene=c("Nkg7"))+ggtitle(c("Nkg7"))+
  plotSmoothers(sce,counts,gene=c("Crip2"))+ggtitle(c("Crip2"))




startRes <- startVsEndTest(sce)
oStart <- order(startRes$waldStat, decreasing = TRUE)
sigGeneStart <- names(sce)[oStart[3]]
plotSmoothers(sce, counts, gene = sigGeneStart) #单基因拟时序趋势
plotGeneCount(SDS, counts, gene = sigGeneStart)

customRes <- startVsEndTest(sce, pseudotimeValues = c(0.1, 0.8))

endRes <- diffEndTest(sce) #终点差异基因
o <- order(endRes$waldStat, decreasing = TRUE)
sigGene <- names(sce)[o[1]]
plotSmoothers(sce, counts, sigGene)
plotGeneCount(SDS, counts, gene = sigGene)

patternRes <- patternTest(sce)
oPat <- order(patternRes$waldStat, decreasing = TRUE)
head(rownames(patternRes)[oPat])

plotSmoothers(sce, counts, gene = rownames(patternRes)[oPat][4])
plotGeneCount(SDS, counts, gene = rownames(patternRes)[oPat][4])


library(ggplot2)

patternRes$Gene <- rownames(patternRes)
patternRes$pattern <- patternRes$waldStat
patternRes <- patternRes[, c("Gene", "pattern")]

endRes$Gene <- rownames(endRes)
endRes$end <- endRes$waldStat
endRes <- endRes[, c("Gene", "end")]

compare <- merge(patternRes, endRes, by = "Gene", all = FALSE)
compare$transientScore <- 
  rank(-compare$end, ties.method = "min")^2 + rank(compare$pattern, ties.method = "random")^2

ggplot(compare, aes(x = log(pattern), y = log(end))) +
  geom_point(aes(col = transientScore)) +
  labs(x = "patternTest Wald Statistic (log scale)",
       y = "diffEndTest Wald Statistic (log scale)") +
  scale_color_continuous(low = "yellow", high = "red") +
  theme_classic()

topTransient <- compare[which.max(compare$transientScore), "Gene"]
plotSmoothers(sce, counts, gene = topTransient)
plotGeneCount(SDS, counts, gene = topTransient)

head(compare[order(compare$transientScore, decreasing = TRUE), "Gene"],n = 5)

plotSmoothers(sce, counts, gene = "Akap13")
plotGeneCount(SDS, counts, gene = "Akap13")


plotGeneCount(curve = SDS, counts = counts,
              clusters = apply(slingClusterLabels(SDS), 1, which.max),
              models = sce)

earlyDERes <- earlyDETest(sce, knots = c(1, 2))
oEarly <- order(earlyDERes$waldStat, decreasing = TRUE)
head(rownames(earlyDERes)[oEarly])

plotSmoothers(sce, counts, gene = rownames(earlyDERes)[oEarly][2])
plotGeneCount(SDS, counts, gene = rownames(earlyDERes)[oEarly][2])


yhat <- predictCells(models = sce, gene = "Il7r")
ysmooth <- predictSmooth(models = sce, gene = "Il7r", nPoints = 40)

#BiocManager::install("clusterExperiment")
#install.packages("https://cran.r-project.org/src/contrib/Archive/howmany/howmany_0.3-1.tar.gz", 
#                 repos = NULL, type = "source")
library(clusterExperiment)
nPointsClus <- 20
clusPat <- clusterExpressionPatterns(sce, nPoints = nPointsClus,
                                     genes = rownames(counts)[1:100])

clusterLabels <- primaryCluster(clusPat$rsec)

cUniq <- unique(clusterLabels)
cUniq <- cUniq[!cUniq == -1] # remove unclustered genes

for (xx in cUniq[1:4]) {
  cId <- which(clusterLabels == xx)
  p <- ggplot(data = data.frame(x = 1:nPointsClus,
                                y = rep(range(clusPat$yhatScaled[cId, ]),
                                        nPointsClus / 2)),
              aes(x = x, y = y)) +
    geom_point(alpha = 0) +
    labs(title = paste0("Cluster ", xx),  x = "Pseudotime", y = "Normalized expression") +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5))
  for (ii in 1:length(cId)) {
    geneId <- rownames(clusPat$yhatScaled)[cId[ii]]
    p <- p +
      geom_line(data = data.frame(x = rep(1:nPointsClus, 3), #几条轨迹
                                  y = clusPat$yhatScaled[geneId, ],
                                  lineage = rep(0:2, each = nPointsClus)), #对应轨迹数量-1
                aes(col = as.character(lineage), group = lineage), lwd = 1.5)
  }
  p <- p + guides(color = "none") +
    scale_color_manual(values = c("orange", "darkseagreen3","steelblue"),
                       breaks = c("0", "1","2"))  
  print(p)
}


# 创建一个空数据框存储所有数据
plot_data <- data.frame()

# 遍历每个cluster
for (xx in cUniq[1:4]) {
  cId <- which(clusterLabels == xx)
  
  # 获取当前cluster的所有基因
  for (ii in 1:length(cId)) {
    geneId <- rownames(clusPat$yhatScaled)[cId[ii]]
    
    # 为每个基因创建数据框
    gene_data <- data.frame(
      x = rep(1:nPointsClus, 3),  # 伪时间点
      y = clusPat$yhatScaled[geneId, ],  # 表达值
      lineage = rep(paste0("T", 1:3), each = nPointsClus),  # 轨迹标签
      cluster = paste0("Cluster ", xx),  # cluster标签
      gene = geneId  # 基因名
    )
    
    # 合并数据
    plot_data <- rbind(plot_data, gene_data)
  }
}

ggplot(plot_data, aes(x = x, y = y, color = lineage, group = interaction(gene, lineage))) +
  geom_line(alpha = 0.6, linewidth = 0.8) +
  facet_wrap(~ cluster, ncol = 2) +  # 按cluster分面，2列排列
  scale_color_manual(
    values = c("orange", "darkseagreen3", "steelblue"),
    name = "Trajectory"
  ) +
  labs(
    x = "Pseudotime",
    y = "Normalized expression",
    title = "Expression Trends Across Clusters"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.background = element_rect(fill = "grey90"),  # 分面标签背景色
    strip.text = element_text(face = "bold")  # 分面标签文字
  )

# 计算每个cluster的平均趋势
mean_data <- aggregate(y ~ x + lineage + cluster, data = plot_data, mean)

ggplot(plot_data, aes(x = x, y = y)) +
  geom_line(
    aes(group = interaction(gene, lineage), color = lineage),
    alpha = 0.2, linewidth = 0.5
  ) +
  geom_line(  # 添加平均线
    data = mean_data,
    aes(color = lineage),
    linewidth = 1.5, alpha = 0.8
  ) +
  facet_wrap(~ cluster, ncol = 2) +
  scale_color_manual(
    values = c("orange", "darkseagreen3", "steelblue"),
    name = "Trajectory"
  ) +
  labs(
    x = "Pseudotime",
    y = "Normalized expression",
    title = "Expression Trends Across Clusters"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.background = element_rect(fill = "grey90"),  # 分面标签背景色
    strip.text = element_text(face = "bold")  # 分面标签文字
  )# ...其他美化参数同上

ggplot(plot_data, aes(x = x, y = y, color = cluster)) +
  geom_line(
    aes(group = interaction(gene, lineage, cluster)),
    alpha = 0.4, linewidth = 0.7
  ) +
  scale_color_brewer(palette = "Set1") +
  labs(color = "Cluster")
