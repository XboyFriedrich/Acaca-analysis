setwd("G:\\CDL\\Acaca\\metabolic_data\\result")

data<-read.csv("data.csv",header = T,row.names = 1)

#Heatmap <- data[grepl("PE|PC", rownames(data)), 1:14, drop = FALSE]

Heatmap <- data[grepl("PE|PC", rownames(data)) & !grepl("Lyso", rownames(data), ignore.case = TRUE), 1:14, drop = FALSE]
a<-row.names(Heatmap)
Heatmap <- as.matrix(sapply(Heatmap, as.numeric))
rownames(Heatmap)<-a

Heatmap<-Heatmap[c(1,2,4,7,8,10:18,21,23),]
Heatmap<-Heatmap[c(6,8:13,16,1:5,7,14,15),]

library(ComplexHeatmap)
library(circlize)      # 颜色渐变
library(grid)          # 字体

# ---------- 1. 按行计算 Z-score ----------
# scale() 默认按列，所以需要转置后 scale，再转回来
# 注意：scale() 返回矩阵，且行名会保留
Heatmap_z <- t(scale(t(Heatmap)))   # 对每一行（基因）标准化

# 检查是否有 NA（某些行标准差为0），如果有，可以用以下方法处理：
# Heatmap_z[is.na(Heatmap_z)] <- 0   # 或者直接删除这些行

# ---------- 2. 颜色设置（基于 Z-score 范围） ----------
# 通常 Z-score 范围在 -3~3 之间，但最好根据实际数据动态设定断点
# 使用分位数法让颜色映射更合理
#install.packages("quantmod")
library(quantmod)  # 可选，但这里用 base R
breaks_auto <- quantile(Heatmap_z, c(0.1, 0.5, 0.9), na.rm = TRUE)
col_fun <- colorRamp2(
  breaks = breaks_auto,
  colors = c("navyblue", "white", "firebrick")
)
# 如果您想固定为 -2, 0, 2，可以改为：
# col_fun <- colorRamp2(c(-2, 0, 2), c("Navyblue", "white", "Firebrick"))

# ---------- 3. 列分组注释 ----------
col_anno_df <- data.frame(
  Group = factor(c(rep("AcKO", 7), rep("Ctrl", 7)), levels = c("AcKO", "Ctrl"))
)
col_anno_colors <- list(
  Group = c("AcKO" = "#E69F00", "Ctrl" = "#999999")  # 可替换为您喜欢的颜色
)

top_annotation <- HeatmapAnnotation(
  df = col_anno_df,
  col = col_anno_colors,
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 14, fontface = "bold"),
  simple_anno_size = unit(0.3, "cm"),
  gap = unit(0.5, "mm")
)

# ---------- 4. 绘制热图（不显示聚类树） ----------
ht <- Heatmap(
  matrix = Heatmap_z,
  name = "Z-score",                     # 图例标题
  # 颜色
  col = col_fun,
  # ---- 聚类设置 ----
  cluster_rows = F,                  # 仍对行聚类（展示基因表达模式）
  cluster_columns = FALSE,              # 列不聚类，保持 AcKO/Ctrl 顺序
  show_row_dend = FALSE,                # 不显示行聚类树状图
  show_column_dend = FALSE,             # 不显示列聚类树状图（本来也没有）
  # ---- 行标签 ----
  row_names_gp = gpar(fontsize = 12),
  row_names_side = "left",
  row_title = "Phospholipids",
  row_title_gp = gpar(fontsize = 16, fontface = "bold"),
  column_split = rep(c("AcKO","Ctrl"),each=7),
  show_column_names = FALSE,
  # ---- 顶部注释 ----
  top_annotation = top_annotation,
  
  # ---- 图例 ----
  heatmap_legend_param = list(
    title = "Z-score",
    title_position = "topcenter",
    legend_height = unit(4, "cm"),
    legend_width = unit(0.8, "cm"),
    title_gp = gpar(fontsize = 14, fontface = "bold"),
    labels_gp = gpar(fontsize = 12),
    grid_height = unit(0.6, "cm"),
    grid_width = unit(0.6, "cm")
  ),
  # ---- 边框 ----
  border = F
)

# ---------- 5. 绘制 ----------
draw(ht, 
     heatmap_legend_side = "right", 
     annotation_legend_side = "right",
     legend_gap = unit(2, "cm"))

