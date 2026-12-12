#代谢组学
setwd("D://Acaca//metabolic_data//result")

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
met_numeric <- met %>%
  dplyr::mutate(dplyr::across(-group, as.numeric))  # 除了 group 列，其余全转数值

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
data_norm<-data_norm[1:14,]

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
  # 获取代谢物名称
  metabolite_names <- colnames(df)[colnames(df) != "Group"]
  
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

write.csv(file = "DEM(ex)_0.5_pval.csv",diff_results)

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
  )+ 
  coord_fixed(ratio = 1, ylim = c(-50, 50),xlim=c(-40,40))   # 将纵轴限制


oplsda_model <- opls(dplyr::select(data_norm, -Group), 
                    data_norm$Group,orthoI = NA)
# 可视化得分图
plot(oplsda_model, typeVc = "x-score")


# 变量重要性（VIP）筛选
vip_scores <- getVipVn(oplsda_model)
significant_metabolites <- names(vip_scores[vip_scores > 1.5])

# 选择差异代谢物绘制热图
heatmap_data <- data_norm %>% 
  select(all_of(significant_metabolites)) %>% 
  scale()  # Z-score标准化


annotation_row<-data.frame(Group = data_norm$Group)
row.names(annotation_row) <- rownames(heatmap_data)
rownames(annotation_row) <- rownames(heatmap_data)
pheatmap(heatmap_data,
         #annotation_row = annotation_row,
         #annotation_row = group_colors,
         show_rownames = T,
         cutree_rows = 2,
         cutree_cols = 2)

vip_data <- data.frame(
  Metabolite = names(vip_scores),
  VIP = vip_scores,
  Significant = ifelse(vip_scores >= 1.5, "VIP≥1.5", "VIP<1.5") #小样本1.5，常规1，探索0.8
)
# 将VIP值合并到差异分析结果中
diff_results<-merge(diff_results, vip_data, by.x = "metabolite", by.y = "Metabolite")

ggplot(vip_data[vip_data$Significant=="VIP≥1.5",], aes(x = reorder(Metabolite, VIP), y = VIP, fill = Significant)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 1.5, linetype = "dashed", color = "red") +
  labs(x = "Metabolites", y = "VIP Score") +
  coord_flip() +  # 横向显示
  theme_minimal()

library(ggplot2)
library(ggrepel)

ggplot(diff_results, aes(x = log2FC, y = -log10(p_value), color = Significant)) +
  geom_point(alpha = 0.6, size = 3) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_text_repel(
    data = subset(diff_results, VIP >= 1 & p_value < 0.05),
    aes(label = metabolite),
    size = 3,
    box.padding = 0.5
  ) +
  scale_color_manual(
    values = c("VIP<1.5" = "gray", "VIP≥1.5" = "red")
    #labels = c("VIP<1.5", "VIP≥1.5"
    ) +
  labs(
    title = "Volcano Plot with VIP Values",
    x = "log2(Fold Change)",
    y = "-log10(p-value)",
    color = "VIP Significance"
  ) +
  theme_bw()
write.csv(diff_results,file = "DEM(ex)_0.5_pval_vip.csv")


diff_results<-read.csv("DEM(ex)_0.5_pval.csv",header = T,row.names = 1)
# Define metabolites to label
highlight_metabolites <- c(
  "Glucaric acid", "ADP-D-ribose", 
  "PE(18:2(9Z,12Z)/18:2(9Z,12Z))", "NAD",
  "D-Fructose", "Succinic Acid", "L-Malate", "Palmitic acid",
  "PC(18:2(9Z,12Z)/18:2(9Z,12Z))", "CDP-ethanolamine",
  "D-Fructose-6-phosphate", "D-Glycerate 2-phosphate",
  "D-(-)-3-PHOSPHOGLYCERIC ACID", "beta-Glycerophosphate"
)
# 按 log2FC 原始值排序（从正到负）
diff_results <- diff_results %>%
  arrange(desc(log2FC)) %>%  # 单纯按log2FC降序
  mutate(rank = row_number())
# Create plot
ggplot(diff_results, aes(x = rank, y = log2FC, color = significant)) +
  # Points colored by significance
  geom_point(size = 3, alpha = 0.5) +
  # Color scheme (modify as needed)
  scale_color_manual(values = c(
    "Up" = "firebrick3",    # Red for upregulated
    "Down" = "navyblue",  # Blue for downregulated
    "Not sig" = "gray60"    # Gray for non-significant
  )) +
  # Highlighted labels with bold text
  geom_text_repel(
    data = diff_results %>% filter(metabolite %in% highlight_metabolites),
    aes(label = metabolite),
    fontface = "bold",size = 4,box.padding = 0.5,point.padding = 0.3,max.overlaps = Inf,
    #nudge_x=400, 
    direction="y", hjust=0
    #color = "black",segment.color = "grey50"
  ) +
  # Horizontal line at y=0
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  # Clean theme
  theme_classic() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title = element_text(colour = 'black', size = 15),
    axis.text = element_text(colour = 'black', size = 12),
    legend.position = "none"  # Remove legend if not needed
  ) +
  labs(x = 'Rank', y = 'Log2FC')


###
# 计算各组log2均值
met[, -1] <- lapply(met[, -1], function(x) as.numeric(as.character(x)))
ctrl_means <- apply(met[met$group == "Ctrl", sapply(met, is.numeric)], 2, 
                    function(x) mean(log2(x), na.rm = TRUE))
acko_means <- apply(met[met$group == "AcKO", sapply(met, is.numeric)], 2, 
                    function(x) mean(log2(x), na.rm = TRUE))
# 合并到差异结果中
diff_results$Ctrl_log2 <- ctrl_means[match(diff_results$metabolite, names(ctrl_means))]
diff_results$AcKO_log2 <- acko_means[match(diff_results$metabolite, names(acko_means))]


# 设置显著代谢物的颜色
diff_results$color <- ifelse(diff_results$significant == "Up", "firebrick3",
                             ifelse(diff_results$significant == "Down", "navyblue", "gray"))

# 绘制散点图
ggplot(diff_results, aes(x = Ctrl_log2, y = AcKO_log2, color = color)) +
  geom_point(alpha = 0.7) +
  scale_color_identity() +  # 使用自定义颜色
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black") +  # 添加对角线
  geom_text_repel(data = subset(diff_results, #significant %in% c("Up", "Down")
                                metabolite %in% highlight_metabolites ),
                  aes(label = metabolite), 
                  size = 5,fontface = "bold",
                  box.padding = 0.5,
                  max.overlaps = 25) +  # 标记显著代谢物
  labs(x = "log2 Mean Expression (Ctrl)",
       y = "log2 Mean Expression (AcKO)",
       title = "Differential Metabolites Scatter Plot") +
  theme_minimal() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5,size = 18),
        axis.title = element_text(size = 14))




library(tidyverse)
library(KEGGREST)
library(lipidr)

# 读取数据
df <- read_csv("name.csv") %>% 
  mutate(
    # 标准化Lipidmaps ID格式
    Lipidmaps_ID = ifelse(str_detect(Lipidmaps_ID, "^LM"), Lipidmaps_ID, NA),
    # 提取多个KEGG通路
    KEGG_Pathways = str_split(KEGG_MapID, ";")
  )

# 查看数据结构
glimpse(df)

df <- df %>%
  mutate(
    Metabolite_Type = case_when(
      !is.na(Lipidmaps_ID) ~ "Lipid",
      !is.na(KEGG_ID) ~ "Regular",
      TRUE ~ "Unknown"
    )
  )

fill_kegg_ids <- function(names, hmdb_ids) {
  map2_chr(names, hmdb_ids, ~{
    if(!is.na(.y) && .y != "-") {
      res <- keggFind("compound", paste0("hmdb:", .y))
      if(length(res) > 0) names(res)[1] else NA
    } else if(!is.na(.x)) {
      res <- keggFind("compound", .x)
      if(length(res) > 0) names(res)[1] else NA
    } else NA
  })
}

df <- df %>%
  mutate(KEGG_ID = ifelse(is.na(KEGG_ID), 
                          fill_kegg_ids(Name, HMDB_ID), 
                          KEGG_ID))

regular_metabolites <- df %>% 
  filter(Metabolite_Type == "Regular")

library(tidyverse)
library(ggrepel)

# 读取差异分析结果
diff_results <- diff_results %>%
  mutate(
    # 标识上下调
    Regulation = case_when(
      log2FC > 1 & fdr < 0.05 ~ "Up",
      log2FC < -1 & fdr < 0.05 ~ "Down",
      TRUE ~ "NS"
    ),
    # 添加代谢物类型
    Metabolite_Type = ifelse(str_detect(metabolite, "Lipid"), "Lipid", "Regular")
  )

# 统计上下调数量
regulation_summary <- diff_results %>%
  group_by(Regulation, Metabolite_Type) %>%
  summarise(Count = n(), .groups = 'drop')

# 可视化
ggplot(regulation_summary, aes(x = Metabolite_Type, y = Count, fill = Regulation)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(values = c("Down" = "navyblue", "NS" = "gray", "Up" = "firebrick3")) +
  labs(title = "Distribution of DEMs")+
  theme_classic()

library(clusterProfiler)
path<-merge(diff_results,df,by.x = "metabolite",by.y = "Name")
# 准备KEGG ID
up_kegg <- path %>%
  filter(Regulation == "Up", Metabolite_Type.x == "Regular", !is.na(KEGG_ID)) %>%
  pull(KEGG_ID)

down_kegg <- path %>%
  filter(Regulation == "Down", Metabolite_Type.x == "Regular", !is.na(KEGG_ID)) %>%
  pull(KEGG_ID)

# KEGG富集分析
kegg_enrich <- compareCluster(
  geneList = list(Up = up_kegg, Down = down_kegg),
  fun = "enrichKEGG",
  organism = "mmu"
)
kegg_enrich <- compareCluster(
  geneClusters = list(Up = up_kegg, Down = down_kegg),
  fun = "enrichKEGG",
  organism = "mmu",
  pvalueCutoff = 0.5,
  pAdjustMethod = "BH"
)

# 可视化
dotplot(kegg_enrich, showCategory = 10) +
  labs(title = "上下调常规代谢物KEGG通路富集")


library(readxl)
library(ggplot2)
library(dplyr)
library(tidyr)


# 读取文件（假设第一列为通路名，列名自动识别）
up <- read_excel("upregulated.xlsx", sheet = 1)
down <- read_excel("downregulated.xlsx", sheet = 1)

# 添加方向标签
up$Direction <- "Upregulated"
down$Direction <- "Downregulated"

# 合并，并统一列名（确保通路名列名为 "Pathway"）
colnames(up)[1] <- "Pathway"
colnames(down)[1] <- "Pathway"

# 合并数据框
all_pathways <- bind_rows(up, down)

# 查看列名（确认有 total, expected, hits, Raw p, Holm p, FDR）
head(all_pathways)

plot_enrichment_ratio <- function(data,
                                  pathway_list,
                                  p_value_col = "FDR",
                                  sort_by = "ratio",
                                  descending = TRUE,
                                  bar_width = 0.7,
                                  label_size = 3.5,
                                  border_color = "black",
                                  border_size = 1,
                                  x_break_step = 5) {
  
  # 确保通路列表唯一
  pathway_list <- unique(pathway_list)
  
  # 筛选通路
  df_plot <- data %>%
    dplyr::filter(Pathway %in% pathway_list)
  
  if (nrow(df_plot) == 0) {
    stop("未找到指定的通路，请检查名称是否完全一致（大小写/空格）。")
  }
  
  # 转为字符，避免因子干扰
  df_plot$Pathway <- as.character(df_plot$Pathway)
  
  # 计算富集比和 -log10(p)
  df_plot <- df_plot %>%
    dplyr::mutate(
      Ratio = hits / expected,
      neg_log10_p = -log10(!!sym(p_value_col) + 1e-10)
    )
  
  # 排序
  if (sort_by == "ratio") {
    if (descending) {
      df_plot <- df_plot %>% dplyr::arrange(dplyr::desc(Ratio))
    } else {
      df_plot <- df_plot %>% dplyr::arrange(Ratio)
    }
  } else if (sort_by == "p") {
    if (descending) {
      df_plot <- df_plot %>% dplyr::arrange(dplyr::desc(neg_log10_p))
    } else {
      df_plot <- df_plot %>% dplyr::arrange(neg_log10_p)
    }
  } else {
    stop("sort_by 必须为 'ratio' 或 'p'")
  }
  
  # 因子化，保持顺序
  df_plot$Pathway <- factor(df_plot$Pathway, levels = unique(df_plot$Pathway))
  
  # 计算 x 轴范围，以便设置 breaks
  max_ratio <- max(df_plot$Ratio, na.rm = TRUE)
  x_breaks <- seq(0, ceiling(max_ratio / x_break_step) * x_break_step, by = x_break_step)
  
  # 绘图
  p <- ggplot(df_plot, aes(x = Ratio, y = Pathway, fill = neg_log10_p)) +
    geom_col(width = bar_width, 
             color = border_color, 
             size = border_size) +   # 边框黑色 1pt
    scale_fill_gradient(
      low = "yellow", 
      high = "red", 
      name = paste0("-log10(", p_value_col, ")"),
      guide = guide_colorbar(reverse = FALSE)
    ) +
    # x 轴刻度间隔
    scale_x_continuous(
      breaks = x_breaks,
      expand = expansion(mult = c(0, 0.1))   # 右侧留空
    ) +
    labs(
      title = "Pathway Enrichment Ratio",
      x = "Enrichment Ratio",
      y = NULL
    ) +
    theme_classic(base_size = 12) +          # 经典主题
    theme(
      # 标题加粗
      plot.title = element_text(hjust = 0.5, face = "bold"),
      # y 轴不显示轴线，但保留刻度标签和刻度线
      axis.line.y = element_blank(),
      # 其他美化
      axis.text.y = element_text(size = 10),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  return(p)
}

# 定义感兴趣的通路（请确保名称与表中完全一致）
my_pathways <- c("Krebs cycle disorders", 
                 "Galactose Metabolism", 
                 "Trans-sulfuration, one-carbon metabolism and related pathways",
                 "Butyrate-induced histone acetylation",
                 "Sulfur amino acid metabolism",
                 "Amino acid metabolism",
                 "Metabolism of amino acids and derivatives",
                 "Lipid metabolism pathway",
                 "Threonine and 2-Oxobutanoate Degradation",
                 "GABA synthesis, release, reuptake and degradation",
                 "Thiamine metabolic pathways",
                 "Phosphatidylcholine catabolism",
                 "Degradation of cysteine and homocysteine",
                 "Branched-chain amino acid catabolism")

# 绘图（使用 FDR 作为颜色映射）
p1 <- plot_enrichment_ratio(
  data = up,
  pathway_list = my_pathways,
  p_value_col = "Raw p",
  sort_by = "ratio",
  descending = F,
  border_color = "black",
  border_size = 1,
  x_break_step = 20
)
print(p1)


# 定义感兴趣的通路（请确保名称与表中完全一致）
my_pathways <- c("Glycolysis and gluconeogenesis", 
                 "Trans-sulfuration, one-carbon metabolism and related pathways", 
                 "Phosphatidylethanolamine (PE) biosynthesis, ethanolamine => PE",
                 "Synthesis of PE",
                 "Kennedy pathway from sphingolipids",
                 "Glycerolipids and glycerophospholipids",
                 "Sphingosine degradation",
                 "Glycerophospholipid metabolism",
                 "Glycerophospholipid biosynthetic pathway",
                 "Glycerophospholipid biosynthesis",
                 "Phospholipid metabolism",
                 "Sphingolipid signaling pathway",
                 "Carnitine metabolism",
                 "Synthesis of UDP-N-acetyl-glucosamine",
                 "Sphingolipid catabolism",
                 "Pyrimidine biosynthesis",
                 "Sphingolipid pathway",
                 "Alanine and aspartate metabolism")

# 绘图（使用 FDR 作为颜色映射）
p2 <- plot_enrichment_ratio(
  data = down,
  pathway_list = my_pathways,
  p_value_col = "Raw p",
  sort_by = "ratio",
  descending = F,
  border_color = "black",
  border_size = 1,
  x_break_step = 40
)
print(p2)
