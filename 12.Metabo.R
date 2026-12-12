#代谢组学
setwd("G:\\CDL\\MWY-26-7966-a8个样本LipiQuant4K结题报告_2026-10-27-17-34-30")

# 加载必要包
library(tidyverse)
library(FactoMineR)
library(factoextra)
library(ggrepel)
library(dplyr)
library(ggsci)
#BiocManager::install("ropls")
library(ropls)  # 用于OPLS-DA分析
library(pheatmap) # 热图绘制
#BiocManager::install("pcaMethods")
library(pcaMethods)
#devtools::install_github("cran/metabolomics")
library(metabolomics) # 代谢组学专用分析

# 读取预处理后的数据（样本为行，代谢物为列）
met<-t(read.csv("data.csv",header = T,row.names = 1))
met<-as.data.frame(met)
met_numeric <- met[4:14,] %>%
  dplyr::mutate(dplyr::across(-group,as.numeric))  # 除了 group 列，其余全转数值

# 3. PQN 归一化函数（显式使用 dplyr:: 和 stringr::）
pqn_normalize <- function(df, qc_label = "QC") {
  # 提取 QC 样本（去掉 group 列）
  qc_samples <- df %>%
    dplyr::filter(stringr::str_detect(group, qc_label)) %>%
    dplyr::select(-group)
  # 计算每个代谢物的参考中位数（基于 QC 样本）
  reference <- apply(qc_samples, 2, median, na.rm = TRUE)
  # 计算每个样本每个代谢物相对于参考的比值
  quotient <- sweep(dplyr::select(df, -group), 2, reference, "/")
  # 计算每个样本的归一化因子（所有代谢物比值的中位数）
  norm_factor <- apply(quotient, 1, median, na.rm = TRUE)
  # 进行归一化
  normalized <- sweep(dplyr::select(df, -group), 1, norm_factor, "/")
  # 将归一化后的数据与分组信息合并
  normalized <- normalized %>%
    dplyr::mutate(Group = df$group, .before = 1)   # 将 Group 列置于第一列
  return(normalized)
}

# 4. 执行归一化
data_norm <- pqn_normalize(met_numeric)
data_norm<-data_norm[1:11,]
data_anno_norm<-rownames_to_column(as.data.frame(t(data_norm)))
data_anno_norm<-merge(data_anno_norm,met_anno[,1:4],by.x = "rowname",by.y = "rowname")
write.csv(data_anno_norm,"data_anno_norm.csv")

# 执行PCA分析
pca_result <- PCA(data_norm %>% dplyr::select(-Group), graph = FALSE)

fviz_pca_ind(pca_result,
             geom.ind = "point",
             col.ind = data_norm$Group,
             palette = "npg",  # Nature期刊配色
             addEllipses = TRUE) +
  ggtitle("PCA Score Plot") +
  theme_minimal()

# 计算各主成分解释率
get_eigenvalue(pca_result) %>% 
  head(5) %>%
  knitr::kable(digits = 2)

# 保存PCA结果
write_csv(as.data.frame(pca_result$ind$coord), "pca_scores(NoemPQN).csv")

# 计算Fold Change和p值（t检验）
diff_analysis <- function(df, group1 = "Ctrl", group2 = "AcKO") {
  # 1. 只保留要比较的两组
  df <- df[df$Group %in% c(group1, group2), ]
  df$Group <- factor(df$Group, levels = c(group1, group2))
  
  metabolite_names <- setdiff(colnames(df), "Group")
  # 去掉非数值列（如行名列 X）
  metabolite_names <- metabolite_names[sapply(df[metabolite_names], is.numeric)]
  
  # 使用map_dfr替代map_df，更安全的方式
  map_dfr(metabolite_names, function(metab) {
    vals <- df[[metab]]
    grp <- df$Group
    
    # 执行t检验
    test <- tryCatch(
      t.test(vals ~ grp),
      error = function(e) list(p.value = NA)
    )
    
    # 计算fold change
    mean_group2 <- mean(vals[grp == group2], na.rm = TRUE)
    mean_group1 <- mean(vals[grp == group1], na.rm = TRUE)
    fc <- ifelse(mean_group1 == 0, NA, mean_group2 / mean_group1)
    
    data.frame(
      metabolite = metab,
      fold_change = fc,
      p_value = test$p.value
    )
  }) %>% 
    mutate(
      log2FC = log2(fold_change),
      fdr = p.adjust(p_value, method = "BH")
    )
}
diff_results <- diff_analysis(data_norm)

# 添加显著性标记
diff_results$significant <- "Not sig"
diff_results$significant[diff_results$p_value < 0.05 & diff_results$log2FC > 0.5] <- "Up"
diff_results$significant[diff_results$p_value < 0.05 & diff_results$log2FC < -0.5] <- "Down"
  
  # 选择top基因标记
  top_up <- diff_results %>% 
    filter(significant == "Up") %>% 
    arrange(p_value) %>% 
    head(10)
  
  top_down <- diff_results %>% 
    filter(significant == "Down") %>% 
    arrange(p_value) %>% 
    head(10)
  
# 火山图可视化
ggplot(diff_results, aes(x = log2FC, y = -log10(p_value), color = significant)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Down" = "navyblue", "Not sig" = "gray", "Up" = "firebrick3")) +
  geom_text_repel(data = rbind(top_up, top_down), 
                  aes(label = metabolite), size = 3.5, max.overlaps = 20) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "DEMs (AcKO vs Ctrl)",
       x = "Log2 Fold Change (AcKO/Ctrl)", 
       y = "-Log10 p_value") +
  theme_minimal() +
  theme(legend.position = "bottom",
        axis.title = element_text(size = 16),
        title = element_text(size = 18))

met_anno<-as.data.frame(t(met))
met_anno<-rownames_to_column(met_anno)
diff_anno_results<-merge(diff_results,met_anno,by.x = "metabolite",by.y = "rowname")
# 选择top基因标记
top_up <- diff_anno_results %>% 
  filter(significant == "Up") %>% 
  arrange(p_value) %>% 
  head(10)

top_down <- diff_anno_results %>% 
  filter(significant == "Down") %>% 
  arrange(p_value) %>% 
  head(10)
ggplot(diff_anno_results, aes(x = log2FC, y = -log10(p_value), color = significant)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Down" = "navyblue", "Not sig" = "gray", "Up" = "firebrick3")) +
  geom_text_repel(data = rbind(top_up, top_down), 
                  aes(label = Compounds), size = 3.5, max.overlaps = 20) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "DEMs (AcKO vs Ctrl)",
       x = "Log2 Fold Change (AcKO/Ctrl)", 
       y = "-Log10 p_value") +
  theme_minimal() +
  theme(legend.position = "bottom",
        axis.title = element_text(size = 16),
        title = element_text(size = 18))

write.csv(file = "DEM(ex)_0.5_pval.csv",diff_anno_results)

# PLS-DA分析
plsda_model <- opls(dplyr::select(data_norm, -Group), 
                    data_norm$Group)

# 可视化得分图
plot(plsda_model, typeVc = "x-score")

library(ggplot2)
library(ropls)
library(ggrepel)

# 1. 提取PLS-DA结果数据
plsda_scores <- as.data.frame(plsda_model@scoreMN)  # 提取主成分得分
colnames(plsda_scores) <- c("Component1", "Component2")
plsda_scores$Group <- data_norm$Group  # 添加分组信息

# 2. 计算95%置信椭圆（按分组）
library(ellipse)
calc_ellipse <- function(x, y, group) {
  df <- data.frame(x = x, y = y, group = group)
  do.call(rbind, lapply(unique(df$group), function(g) {
    mat <- cov.wt(cbind(df$x[df$group==g], df$y[df$group==g]))
    ell <- ellipse(mat$cov, centre = mat$center, level = 0.95)
    data.frame(Component1 = ell[,1], Component2 = ell[,2], Group = g)
  }))
}
ellipse_data <- calc_ellipse(plsda_scores$Component1, 
                             plsda_scores$Component2,
                             plsda_scores$Group)

# 3. 绘制高级版得分图
ggplot(plsda_scores, aes(x = Component1, y = Component2, color = Group)) +
  # 置信椭圆
  geom_polygon(data = ellipse_data, 
               aes(fill = Group), 
               alpha = 0.2, 
               show.legend = FALSE) +
  # 样本点
  geom_point(size = 4, alpha = 0.8) +
  # 样本标签（避免重叠）
  geom_text_repel(aes(label = rownames(plsda_scores)),
                  size = 3,
                  box.padding = 0.5,
                  show.legend = FALSE) +
  # 坐标轴比例尺（等比例）
  coord_fixed(ratio = 1) +
  # 颜色和填充设置
  scale_color_manual(values = c("tomato", "skyblue", "#4DAF4A")) +
  scale_fill_manual(values = c("tomato", "skyblue", "#4DAF4A")) +
  # 参考线
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  # 标题和标签
  labs(title = "PLS-DA Score Plot",
       x = paste("Component 1 (", round(plsda_model@modelDF$R2X[1]*100, 1), "%)", sep = ""),
       y = paste("Component 2 (", round(plsda_model@modelDF$R2X[2]*100, 1), "%)", sep = "")) +
  # 主题美化
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right",
    aspect.ratio = 1
  )
  #coord_fixed(ratio = 1, ylim = c(-50, 50),xlim=c(-40,40))   # 将纵轴限制


x_all <- data_norm %>% select(where(is.numeric)) %>% as.data.frame()
x_all <- x_all[, apply(x_all, 2, var, na.rm = TRUE) > 0, drop = FALSE]
x_all[] <- lapply(x_all, function(v) { v[is.na(v)] <- mean(v, na.rm = TRUE); v })

y_all <- factor(data_norm$Group)   # Ctrl / AcKO / QC 三水平

plsda_model <- opls(x_all, y_all, orthoI = 0)   # 多分类 PLS-DA
# 可视化得分图
plot(plsda_model, typeVc = "x-score")

# install.packages(c("ComplexHeatmap", "circlize"))
library(ComplexHeatmap)
library(circlize)
library(grid)

# ---------- 1. 读数据 ----------
df <- read.csv("data_anno_norm.csv", row.names = 1, check.names = FALSE)

sample_cols <- c("Ctrl_1","Ctrl_2","Ctrl_3","Ctrl_4",
                 "AcKO_1","AcKO_2","AcKO_3","AcKO_4")

# 因子水平决定行切片顺序：Ctrl 在上，AcKO 在下
group <- factor(rep(c("Ctrl","AcKO"), each = 4),
                levels = c("Ctrl","AcKO"))

# ---------- 2. z-score（NA 安全） ----------
zscore <- function(x) {
  mu <- mean(x, na.rm = TRUE)
  s  <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  (x - mu) / s
}

# ---------- 3. 单张热图（输出 PDF） ----------
make_heatmap <- function(metab_df, class_name) {
  # 行 = 样本，列 = 代谢物
  m <- t(as.matrix(metab_df[, sample_cols]))        # 8 x n_metab
  rownames(m) <- sample_cols
  colnames(m) <- make.unique(as.character(metab_df$Compounds))
  # 至少 4 个样本有值的代谢物才保留（按列判断）
  valid <- colSums(!is.na(m)) >= 4
  m <- m[, valid, drop = FALSE]
  if (ncol(m) == 0) return(invisible(NULL))
  # 按列（每个代谢物跨样本）z-score
  m_z <- apply(m, 2, zscore)
  m_z <- as.matrix(m_z)
  dimnames(m_z) <- dimnames(m)
  # 截断到 [-2, 2]，NA 填 0
  m_z[m_z >  2] <-  2
  m_z[m_z < -2] <- -2
  m_z[is.na(m_z)] <- 0
#  col_fun <- colorRamp2(c(-2, 0, 2),
#                        c("navyblue", "white", "firebrick3"))
  col_fun <- colorRamp2(
    c(-2,  0,  2),
    c("#C4D8F3", "#FFFFFF", "#FFCC9E")   # 低(浅蓝) - 中(白) - 高(浅橙)
  )
  # 左侧行注释：Ctrl skyblue / AcKO tomato
  left_ha <- rowAnnotation(
    Group = group,
    col = list(Group = c(Ctrl = "skyblue", AcKO = "tomato")),
    annotation_legend_param = list(
      title_gp = gpar(fontsize = 14)          # 图注标题 14
    )
  )
  ht <- Heatmap(
    m_z,
    name = "Z-score",
    col = col_fun,
    cluster_rows = FALSE,                      # 样本不聚类
    cluster_columns = TRUE,                    # 仅代谢物聚类
    show_row_dend = FALSE,
    show_column_dend = FALSE,                  # 隐藏列聚类树
    row_names_side = "right",
    column_names_side = "bottom",
    row_names_gp = gpar(fontsize = 12),        # 正文 12
    column_names_gp = gpar(fontsize = 12),
    column_title = paste0(class_name, " (n = ", ncol(m_z), ")"),
    column_title_gp = gpar(fontsize = 16, fontface = "bold"),  # 标题 16
    width  = unit(ncol(m_z) * 0.8, "cm"),      # 格子 0.8 x 0.8 cm
    height = unit(nrow(m_z) * 0.8, "cm"),
    left_annotation = left_ha,
    row_split = group,                         # Ctrl | AcKO 两组
    cluster_row_slices = FALSE,                # Ctrl 在上、AcKO 在下
    row_gap = unit(0.5, "mm"),                 # 组间间隔 0.5
    heatmap_legend_param = list(
      title_gp = gpar(fontsize = 14)           # 图注标题 14
    )
  )
  # 导出 PDF
  fname <- paste0("heatmaps_ClassII/",
                  gsub("[^A-Za-z0-9_-]", "_", class_name), ".pdf")
  w <- ncol(m_z) * 0.8 / 2.54 + 2     # 宽度：格子 + 左侧注释/右侧样本名
  h <- nrow(m_z) * 0.8 / 2.54 + 3     # 高度：格子 + 底部化合物名
  pdf(fname, width = w, height = h)
  draw(ht, merge_legend = TRUE)
  dev.off()
  invisible(ht)
}

# ---------- 4. 按 Class.II 循环出图 ----------
dir.create("heatmaps_ClassII", showWarnings = FALSE)
for (cl in unique(df[["Class.II"]])) {
  if (is.na(cl)) next
  sub <- df[df[["Class.II"]] == cl, ]
  cat(sprintf("%-12s n = %d\n", cl, nrow(sub)))
  make_heatmap(sub, cl)
}


library(ropls)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(ellipse)

# ---------- 1. 只保留 Ctrl vs AcKO，删掉 QC ----------
df2 <- data_norm %>%
  filter(Group %in% c("Ctrl", "AcKO")) %>%
  mutate(Group = factor(Group, levels = c("Ctrl", "AcKO")))

# ---------- 2. 样本名 ----------
# data_norm 第一列通常是样本名（Ctrl_1 ... AcKO_4）；若为空/数值列则退回行名
sample_names <- df2[[1]]
if (!is.character(sample_names) || all(sample_names == "")) {
  sample_names <- rownames(df2)
}

# ---------- 3. x 只取数值列，去零方差，处理 NA ----------
x_all <- df2 %>% select(where(is.numeric)) %>% as.data.frame()
x_all <- x_all[, apply(x_all, 2, var, na.rm = TRUE) > 0, drop = FALSE]
x_all[] <- lapply(x_all, function(v) { v[is.na(v)] <- mean(v, na.rm = TRUE); v })
rownames(x_all) <- sample_names

y_all <- df2$Group   # Ctrl / AcKO 二水平

# ---------- 4. PLS-DA（二分类，orthoI = 0） ----------
plsda_model <- opls(x_all, y_all,
                    orthoI = 0,      # 0 = PLS-DA，不提取正交成分
                    predI  = 2,      # 提取 2 个预测成分用于得分图
                    permI  = 200)    # 200 次置换检验
plsda_model

# ---------- 5. 提取得分 ----------
plsda_scores <- as.data.frame(plsda_model@scoreMN)
if (ncol(plsda_scores) < 2) {
  stop("只建成了 ", ncol(plsda_scores), " 个预测成分，无法画二维得分图；",
       "可把 predI 改为 2 强制提取，或改用一维得分图。")
}
colnames(plsda_scores) <- c("Component1", "Component2")
plsda_scores$Group  <- y_all
plsda_scores$Sample <- rownames(plsda_scores)

# ---------- 6. 95% 置信椭圆 ----------
calc_ellipse <- function(x, y, group) {
  df <- data.frame(x = x, y = y, group = group)
  do.call(rbind, lapply(unique(df$group), function(g) {
    pts <- cbind(df$x[df$group == g], df$y[df$group == g])
    if (nrow(pts) < 3) return(NULL)          # 少于 3 个点画不了椭圆
    mat <- cov.wt(pts)
    ell <- ellipse(mat$cov, centre = mat$center, level = 0.95)
    data.frame(Component1 = ell[,1], Component2 = ell[,2], Group = g)
  }))
}
ellipse_data <- calc_ellipse(plsda_scores$Component1,
                             plsda_scores$Component2,
                             plsda_scores$Group)

# ---------- 7. 得分图 ----------
r2x1 <- round(plsda_model@modelDF$R2X[1] * 100, 1)
r2x2 <- if (nrow(plsda_model@modelDF) >= 2 && !is.na(plsda_model@modelDF$R2X[2]))
  round(plsda_model@modelDF$R2X[2] * 100, 1) else NA
p <- ggplot(plsda_scores, aes(x = Component1, y = Component2, color = Group)) +
  geom_polygon(data = ellipse_data,
               aes(fill = Group),
               alpha = 0.2,
               show.legend = FALSE) +
  geom_point(size = 4, alpha = 0.8) +
  geom_text_repel(aes(label = Sample),
                  size = 3,
                  box.padding = 0.5,
                  show.legend = FALSE) +
  coord_fixed(ratio = 1) +
  scale_color_manual(values = c(Ctrl = "skyblue", AcKO = "tomato")) +
  scale_fill_manual(values  = c(Ctrl = "skyblue", AcKO = "tomato")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  labs(title = "PLS-DA Score Plot (Ctrl vs AcKO)",
       x = paste0("Component 1 (", r2x1, "%)"),
       y = paste0("Component 2 (", ifelse(is.na(r2x2), "NA", r2x2), "%)")) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right",
    aspect.ratio = 1
  )+ 
  coord_fixed(ratio = 1, ylim = c(-60, 60),xlim=c(-20,20))   # 将纵轴限制
print(p)
ggsave("PLSDA_score_Ctrl_vs_AcKO.pdf", p, width = 4, height = 4)


library(readxl)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(grid)

# ---------- 1. 读入差异表 ----------
df <- read_excel("./MWY-26-7966-a/2.Basic_Analysis/Difference_analysis/AcKO_vs_Ctrl/AcKO_vs_Ctrl_filter.xlsx", sheet = 1)
colnames(df) <- make.names(colnames(df))   # Class II -> Class.II

down <- df %>%
  filter(tolower(Type) == "down") %>%
  filter(!is.na(Class.II), Class.II != "") %>%
  arrange(Class.II, Compounds)

class_levels <- unique(down$Class.II)

# ---------- 2. 构造矩阵：行=样本，列=代谢物 ----------
# Ctrl 在上、AcKO 在下
sample_cols <- c("Ctrl_1","Ctrl_2","Ctrl_3","Ctrl_4",
                 "AcKO_1","AcKO_2","AcKO_3","AcKO_4")

m <- t(as.matrix(down[, sample_cols]))          # 8 x n_metab
storage.mode(m) <- "numeric"
colnames(m) <- make.unique(as.character(down$Compounds))
rownames(m) <- sample_cols

# ---------- 3. 按列 z-score（每个代谢物跨样本） ----------
zscore <- function(x) {
  mu <- mean(x, na.rm = TRUE)
  s  <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  (x - mu) / s
}
m_z <- apply(m, 2, zscore)
m_z <- as.matrix(m_z)
dimnames(m_z) <- dimnames(m)

m_z[m_z >  2] <-  2
m_z[m_z < -2] <- -2
m_z[is.na(m_z)] <- 0

# ---------- 4. 配色 ----------
col_fun <- colorRamp2(c(-2, 0, 2),
                      c("#C4D8F3", "#FFFFFF", "#FFCC9E"))

# Ctrl / AcKO 颜色
group <- factor(c(rep("Ctrl", 4), rep("AcKO", 4)),
                levels = c("Ctrl", "AcKO"))

# 左侧 Group 注释
left_ha <- rowAnnotation(
  Group = group,
  col = list(Group = c(Ctrl = "skyblue", AcKO = "tomato")),
  annotation_name_gp = gpar(fontsize = 12),
  annotation_legend_param = list(
    title_gp = gpar(fontsize = 14),
    labels_gp = gpar(fontsize = 11)
  )
)

# 顶部 Class II 注释
class_colors <- setNames(
  rainbow(length(class_levels), s = 0.7, v = 0.9),
  class_levels
)
top_ha <- HeatmapAnnotation(
  ClassII = factor(down$Class.II, levels = class_levels),
  col = list(ClassII = class_colors),
  annotation_name_gp = gpar(fontsize = 12),
  annotation_legend_param = list(
    title_gp = gpar(fontsize = 14),
    labels_gp = gpar(fontsize = 11)
  )
)

# ---------- 5. 热图 ----------
cell_cm <- 0.35   # 每格 0.8 cm（若代谢物过多请改小，如 0.35）

ht <- Heatmap(
  m_z,
  name = "Z-score",
  col = col_fun,
  cluster_rows = FALSE,               # 样本不聚类
  cluster_columns = FALSE,            # 代谢物不聚类
  show_row_dend = FALSE,
  show_column_dend = FALSE,
  row_names_side = "right",           # 样本名放右侧
  column_names_side = "bottom",
  row_names_gp = gpar(fontsize = 12),
  column_names_gp = gpar(fontsize = 10),
  #column_names_rot = 45,              # 代谢物名太多，旋转 45°
  row_split = group,                  # Ctrl 上、AcKO 下
  cluster_row_slices = FALSE,
  row_gap = unit(0.5, "mm"),          # 组间 0.5
  row_title_gp = gpar(fontsize = 12),
  column_split = factor(down$Class.II, levels = class_levels),
  cluster_column_slices = FALSE,      # 按 Class II 顺序排列
  column_gap = unit(0.5, "mm"),       # Class II 间 0.5
  left_annotation = left_ha,          # 左侧 Group 注释
  top_annotation  = top_ha,           # 顶部 Class II 注释
  width  = unit(ncol(m_z) * cell_cm, "cm"),
  height = unit(nrow(m_z) * cell_cm, "cm"),
  column_title = "Down metabolites (Ctrl vs AcKO)",
  column_title_gp = gpar(fontsize = 16, fontface = "bold"),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 14),
    labels_gp = gpar(fontsize = 11)
  )
)

# ---------- 6. 输出 PDF ----------
pdf(
  "Down_metabolites_heatmap.pdf",
  width  = max(8, ncol(m_z) * cell_cm / 2.54 + 6),
  height = max(6, nrow(m_z) * cell_cm / 2.54 + 6)
)
draw(ht, merge_legend = TRUE)
dev.off()
