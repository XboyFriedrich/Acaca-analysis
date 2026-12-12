# 加载必要的R包
library(Seurat)        # 单细胞分析
library(DESeq2)        # 差异分析
library(clusterProfiler) # 通路分析
library(org.Mm.eg.db)  # 小鼠注释数据库
library(msigdbr)       # MSigDB数据库
library(ggplot2)       # 绘图
library(pheatmap)      # 热图绘制
library(ggrepel)       # 标签防重叠
library(dplyr)         # 数据处理
library(tidyr)         # 数据整理
library(enrichplot)    # 富集结果可视化
# 通过Bioconductor安装ReactomePA
#BiocManager::install("ReactomePA")
library(ReactomePA)
library(DOSE)

Tfh<-readRDS( file = "./Tfh_02(dim12res0.4).RDS")

# 使用Seurat的FindMarkers进行差异分析
perform_DE_seurat <- function(seurat_obj, cluster) {
  sub_obj <- subset(seurat_obj, idents = cluster)
  Idents(sub_obj) <- "group"  # 设置分组变量为ident
  
  markers <- FindMarkers(sub_obj, 
                         ident.1 = "AcKO", 
                         ident.2 = "Ctrl",
                         test.use = "DESeq2",  # 也可以使用"wilcox"或"MAST"
                         logfc.threshold = 0)
  
  markers$gene <- rownames(markers)
  markers$cluster <- cluster
  return(markers)
}

# 运行分析
de_results <- lapply(c("T201_Tfh_Ccr7", "T202_Tfh_Izumo1r", "T203_Tfh_Cd69"), 
                     perform_DE_seurat, seurat_obj = Tfh) %>%
  bind_rows()
colnames(de_results)[c(2,5,6)]<-c("log2FoldChange","padj","symbol")
saveRDS(de_results, "Tfh_DE_results_seurat.rds")

# 定义通路分析函数
lfc_cutoff = 0.25 #
perform_pathway_analysis <- function(de_results, cluster, p_cutoff = 0.05, lfc_cutoff = 0.25) {
  # 提取特定亚群的差异基因
  cluster_data <- de_results[de_results$cluster == cluster, ]
  
  # 获取上调基因(在AcKO中高表达)
  up_genes <- cluster_data %>% 
    filter(padj < p_cutoff, log2FoldChange > lfc_cutoff) %>% 
    pull(symbol) %>% 
    na.omit()
  
  # 获取下调基因(在AcKO中低表达)
  down_genes <- cluster_data %>% 
    filter(padj < p_cutoff, log2FoldChange < -lfc_cutoff) %>% 
    pull(symbol) %>% 
    na.omit()
  
  # 转换为Entrez ID
  up_entrez <- bitr(up_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                    OrgDb = "org.Mm.eg.db")$ENTREZID
  down_entrez <- bitr(down_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                      OrgDb = "org.Mm.eg.db")$ENTREZID
  
  # 1. KEGG通路分析
  kegg_up <- enrichKEGG(gene = up_entrez, organism = "mmu", pvalueCutoff = 0.05)
  kegg_down <- enrichKEGG(gene = down_entrez, organism = "mmu", pvalueCutoff = 0.05)
  
  # 2. GO分析
  go_up <- enrichGO(gene = up_genes, OrgDb = org.Mm.eg.db, 
                    keyType = "SYMBOL", ont = "BP", pvalueCutoff = 0.05)
  go_down <- enrichGO(gene = down_genes, OrgDb = org.Mm.eg.db, 
                      keyType = "SYMBOL", ont = "BP", pvalueCutoff = 0.05)
  
  # 3. Reactome通路分析
  reactome_up <- enrichPathway(gene = up_entrez, organism = "mouse", pvalueCutoff = 0.05)
  reactome_down <- enrichPathway(gene = down_entrez, organism = "mouse", pvalueCutoff = 0.05)
  
  # 4. Hallmark基因集分析
  # 获取小鼠Hallmark基因集
  mm_hallmark <- msigdbr(species = "Mus musculus", category = "H")
  
  # 转换为list格式
  hallmark_list <- split(mm_hallmark$gene_symbol, mm_hallmark$gs_name)
  
  # 富集分析
  hallmark_up <- enricher(up_genes, TERM2GENE = mm_hallmark[,c("gs_name", "gene_symbol")])
  hallmark_down <- enricher(down_genes, TERM2GENE = mm_hallmark[,c("gs_name", "gene_symbol")])
  
  # 返回结果
  return(list(
    cluster = cluster,
    up_genes = up_genes,
    down_genes = down_genes,
    kegg = list(up = kegg_up, down = kegg_down),
    go = list(up = go_up, down = go_down),
    reactome = list(up = reactome_up, down = reactome_down),
    hallmark = list(up = hallmark_up, down = hallmark_down)
  ))
}

# 对三个亚群分别进行通路分析
pathway_results <- lapply(c("T201_Tfh_Ccr7", "T202_Tfh_Izumo1r", "T203_Tfh_Cd69"), 
                          function(x) perform_pathway_analysis(de_results, x))
names(pathway_results) <- c("T201_Tfh_Ccr7", "T202_Tfh_Izumo1r", "T203_Tfh_Cd69")

# 为每个亚群绘制火山图
plot_volcano <- function(de_df, cluster, p_cutoff = 0.05, lfc_cutoff = 0.25) {
  de_df <- de_df[de_df$cluster == cluster, ]
  
  # 添加显著性标记
  de_df$significant <- "Not sig"
  de_df$significant[de_df$padj < p_cutoff & de_df$log2FoldChange > lfc_cutoff] <- "Up"
  de_df$significant[de_df$padj < p_cutoff & de_df$log2FoldChange < -lfc_cutoff] <- "Down"
  
  # 选择top基因标记
  top_up <- de_df %>% 
    filter(significant == "Up") %>% 
    arrange(padj) %>% 
    head(10)
  
  top_down <- de_df %>% 
    filter(significant == "Down") %>% 
    arrange(padj) %>% 
    head(10)
  
  ggplot(de_df, aes(x = log2FoldChange, y = -log10(padj), color = significant)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = c("Down" = "blue", "Not sig" = "gray", "Up" = "red")) +
    geom_text_repel(data = rbind(top_up, top_down), 
                    aes(label = symbol), size = 3, max.overlaps = 20) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed") +
    geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed") +
    labs(title = paste(cluster, "DEGs (AcKO vs Ctrl)"),
         x = "Log2 Fold Change (AcKO/Ctrl)", 
         y = "-Log10 adjusted p-value") +
    theme_minimal() +
    theme(legend.position = "bottom")
}

# 绘制并保存火山图
walk(names(pathway_results), function(x) {
  p <- plot_volcano(de_results, x)
  ggsave(paste0("251.Tfh_sc_volcano_", x,"(",lfc_cutoff,")(dim12res0.3)", ".pdf"), p, width = 8, height = 6)
})

# 通用富集结果绘图函数
plot_enrichment <- function(enrich_result, title = "") {
  # 如果输入为空或无效，返回NULL
  if (is.null(enrich_result) || nrow(enrich_result) == 0) {
    return(NULL)
  }
  
  # 处理S4对象（clusterProfiler结果）
  if (inherits(enrich_result, "enrichResult")) {
    plot_data <- as.data.frame(enrich_result)
  } 
  # 处理普通数据框
  else if (is.data.frame(enrich_result)) {
    plot_data <- enrich_result
  }
  else {
    stop("输入必须是enrichResult对象或数据框，实际类型：", class(enrich_result))
  }
  
  # 检查必要列是否存在
  required_cols <- c("Description", "p.adjust", "Count")
  missing_cols <- setdiff(required_cols, colnames(plot_data))
  if (length(missing_cols) > 0) {
    stop("缺少必要列：", paste(missing_cols, collapse = ", "),
         "\n现有列：", paste(colnames(plot_data), collapse = ", "))
  }
  
  # 准备绘图数据
  plot_data <- plot_data %>%
    arrange(p.adjust) %>%
    slice_head(n = 15) %>%  # 取最显著的15条通路
    mutate(
      Description = factor(Description, levels = rev(Description)),  # 保持排序
      `-log10(p.adjust)` = -log10(p.adjust)
    )
  
  # 绘制条形图
  ggplot(plot_data, aes(x = `-log10(p.adjust)`, y = Description, 
                        fill = Count)) +
    geom_col(width = 0.7) +
    scale_fill_gradient(low = "blue", high = "red", name = "Gene Count") +
    labs(title = title, 
         x = "-Log10(Adjusted P-value)", 
         y = "") +
    theme_minimal() +
    theme(
      axis.text.y = element_text(size = 10),
      plot.title = element_text(size = 12, face = "bold"),
      legend.position = "right"
    )
}

# 对每个亚群绘制通路富集结果
for (cluster in names(pathway_results)) {
  res <- pathway_results[[cluster]]
  
  # KEGG通路
  p1 <- plot_enrichment(res$kegg$up, paste(cluster, "AcKO Up - KEGG"))
  p2 <- plot_enrichment(res$kegg$down, paste(cluster, "AcKO Down - KEGG"))
  
  # GO分析
  p3 <- plot_enrichment(res$go$up, paste(cluster, "AcKO Up - GO BP"))
  p4 <- plot_enrichment(res$go$down, paste(cluster, "AcKO Down - GO BP"))
  
  # Reactome
  p5 <- plot_enrichment(res$reactome$up, paste(cluster, "AcKO Up - Reactome"))
  p6 <- plot_enrichment(res$reactome$down, paste(cluster, "AcKO Down - Reactome"))
  
  # Hallmark
  p7 <- plot_enrichment(res$hallmark$up, paste(cluster, "AcKO Up - Hallmark"))
  p8 <- plot_enrichment(res$hallmark$down, paste(cluster, "AcKO Down - Hallmark"))
  
  # 组合并保存图形
  all_plots <- list(p1, p2, p3, p4, p5, p6, p7, p8)
  all_plots <- all_plots[!sapply(all_plots, is.null)]
  
  pdf(paste0("252.Tfh_sc_pathway_", cluster, ".pdf"), width = 10, height = 6)
  for (p in all_plots) {
    print(p)
  }
  dev.off()
}

# 提取所有亚群的上调通路进行比较
extract_top_pathways <- function(pathway_results, db = "kegg", n = 5) {
  all_pathways <- list()
  
  for (cluster in names(pathway_results)) {
    up <- pathway_results[[cluster]][[db]]$up
    down <- pathway_results[[cluster]][[db]]$down
    
    if (!is.null(up) && nrow(up) > 0) {
      up$cluster <- cluster
      up$direction <- "Up"
      all_pathways[[paste(cluster, "Up")]] <- up[1:min(n, nrow(up)), ]
    }
    
    if (!is.null(down) && nrow(down) > 0) {
      down$cluster <- cluster
      down$direction <- "Down"
      all_pathways[[paste(cluster, "Down")]] <- down[1:min(n, nrow(down)), ]
    }
  }
  
  bind_rows(all_pathways)
}

# 对KEGG通路创建热图数据
kegg_compare <- extract_top_pathways(pathway_results, "kegg", 5)

# 准备热图数据
heatmap_data <- kegg_compare %>%
  mutate(pathway = paste(cluster, direction, Description, sep = "|")) %>%
  select(pathway, pvalue) %>%
  mutate(log_pvalue = -log10(pvalue)) %>%
  pivot_wider(names_from = pathway, values_from = log_pvalue)

# 绘制热图
pheatmap(as.matrix(heatmap_data),
         color = colorRampPalette(c("white", "red"))(50),
         cluster_rows = FALSE,
         show_rownames = FALSE,
         main = "KEGG Pathway Comparison Across Clusters",
         filename = "kegg_pathway_heatmap.pdf",
         width = 10,
         height = 6)

# 保存所有结果
saveRDS(de_results, "Tfh_DE_results(dim12res0.3).rds")
saveRDS(pathway_results, "Tfh_pathway_results(dim12res0.3).rds")

# 保存表格结果
write.csv(de_results, "Tfh_DE_results(dim12res0.3).csv", row.names = FALSE)

# 保存每个亚群的通路结果
for (cluster in names(pathway_results)) {
  res <- pathway_results[[cluster]]
  
  # 创建Excel工作簿
  wb <- createWorkbook()
  
  # 添加各个数据库结果
  addWorksheet(wb, "KEGG_up")
  writeData(wb, "KEGG_up", res$kegg$up@result)
  
  addWorksheet(wb, "KEGG_down")
  writeData(wb, "KEGG_down", res$kegg$down@result)
  
  addWorksheet(wb, "GO_up")
  writeData(wb, "GO_up", res$go$up@result)
  
  addWorksheet(wb, "GO_down")
  writeData(wb, "GO_down", res$go$down@result)
  
  addWorksheet(wb, "Reactome_up")
  writeData(wb, "Reactome_up", res$reactome$up@result)
  
  addWorksheet(wb, "Reactome_down")
  writeData(wb, "Reactome_down", res$reactome$down@result)
  
  addWorksheet(wb, "Hallmark_up")
  writeData(wb, "Hallmark_up", res$hallmark$up@result)
  
  addWorksheet(wb, "Hallmark_down")
  writeData(wb, "Hallmark_down", res$hallmark$down@result)
  
  # 保存Excel文件
  saveWorkbook(wb, file = paste0("Pathway_Results_", cluster, ".xlsx"), overwrite = TRUE)
}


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
Tfh<-readRDS( file = "./Tfh_02(dim12res0.3).RDS")
Idents(Tfh) <- "group"  # 设置分组变量

logfc.threshold=0.25
# 1. 差异表达分析 -------------------------------------------------------
deg <- FindMarkers(Tfh,
                   ident.1 = "AcKO",
                   ident.2 = "Ctrl",
                   test.use = "wilcox",  # 默认方法
                   min.pct = 0.1,        # 在至少10%的细胞中表达
                   logfc.threshold = 0 # 对数倍变化阈值
)

# 添加基因符号列
deg$gene <- rownames(deg)

setwd("D:/Acaca/Tfh(AcKOvsCtrl)")
# 保存DEG结果
write.csv(deg, "DEG_results_all.csv", row.names = FALSE)
#deg<-read.csv("DEG_results_all.csv",header=T)

mouse_genes <- c(
  "Bcl6", "Batf", "Irf4", "Prdm1", "Foxo1", "Klf2", "Bach2", "Tbx21",
  "Stat5", "Atf3", "Id2", "Foxp1", "Ctla4", "Il2", "Il7", "Stat3", "Stat1",
  "Tcf7", "Lef1", "Tox2", "Ascl2", "Cxcr5", "Icos", "Pdcd1", "Cd40lg",
  "Sh2d1a", "Btla", "Cd226", "Tigit", "Cd28", "Il6", "Il21", "Il12b",
  "Il1b", "Il23a", "Tgfb1"
)
# 2. 火山图可视化 -------------------------------------------------------
volcano_plot <- function(deg_df, 
                         title = "AcKO vs Ctrl in Tfh",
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
  
  label_data <- deg_df %>% filter(gene %in% mouse_genes)
  
  ggplot(deg_df, aes(x = avg_log2FC, y = -log10(p_val_adj), color = color)) +
    geom_point(size = 1.5, alpha = 0.7) +
    #scale_color_manual(values = c("DOWN" = "navyblue", "NO" = "gray", "UP" = "firebrick")) +
    scale_color_identity() +
    geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed") +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed") +
   # geom_text_repel(data = rbind(top_up, top_down),
  #                  aes(label = gene),
   #                 max.overlaps = 20,
  #                  size = 3) +
    ggrepel::geom_label_repel(data = label_data, 
                              aes(label = gene), 
                              size = 5, fontface = "italic",
                              max.overlaps = 20,
                              show.legend = FALSE) +
    labs(title = title,
         x = "Log2 Fold Change (AcKO/Ctrl)",
         y = "-Log10(Adjusted p-value)") +
    #theme_minimal() +
    theme_classic()+
    #xlim(-2,2)+
    ylim(0,100)+
    theme(legend.position = "bottom",title = element_text(size = 20),legend.text = element_text(size = 16),
          axis.title = element_text(size = 18),axis.text = element_text(size = 14))
}

# 生成火山图
p_volcano <- volcano_plot(deg)
print(p_volcano)
ggsave("Volcano_plot_label.pdf", plot = p_volcano, width = 8, height = 6)

# 4. 准备通路分析数据 ----
# 转换基因ID为EntrezID
# 上调基因
up_genes <- deg %>% filter(diffexpressed == "UP") %>% pull(gene)
up_entrez <- bitr(up_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)

# 下调基因
down_genes <- deg %>% filter(diffexpressed == "DOWN") %>% pull(gene)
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




#2
# 加载必要的包
library(Seurat)        # 单细胞分析
library(DESeq2)        # 差异分析
library(clusterProfiler) # 通路分析
library(org.Mm.eg.db)  # 小鼠注释数据库
library(msigdbr)       # MSigDB数据库
library(ggplot2)       # 绘图
library(pheatmap)      # 热图绘制
library(ggrepel)       # 标签防重叠
library(dplyr)         # 数据处理
library(tidyr)         # 数据整理
library(enrichplot)    # 富集结果可视化
# 通过Bioconductor安装ReactomePA
#BiocManager::install("ReactomePA")
library(ReactomePA)
library(DOSE)

# 假设你的Seurat对象名为Tfh
seurat_obj<-Tfh
# 确保已经正确设置了细胞聚类和细胞类型标识

# 1. 差异基因分析 -----------------------------------------------------------

# 定义三个Tfh亚群
tfh_clusters <- c("T201_pre-Tfh_Ccr7", "T202_pre-Tfh_Tbx21", "T203_classical-Tfh_Izumo1r",
                  "T204_classical-Tfh_Tnfrsf4","T205_effector-Tfh_Cd69")

# 创建结果存储列表
diff_results <- list()
volcano_plots <- list()
pathway_results <- list()


logfc.threshold = 0.25
for(cluster in tfh_clusters){
  # 定义对比组
  other_clusters <- setdiff(tfh_clusters, cluster)
  
  # 使用Seurat进行差异分析
  diff_genes <- FindMarkers(
    object = seurat_obj,
    ident.1 = cluster,
    ident.2 = other_clusters,
    min.pct = 0.25,
    logfc.threshold = 0,
    test.use = "wilcox" # 可以使用其他方法如MAST
  )
  
  # 添加基因名列
  diff_genes$gene <- rownames(diff_genes)
  
  # 保存结果
  diff_results[[cluster]] <- diff_genes
  
  # 2. 火山图绘制 ---------------------------------------------------------
  
  # 准备火山图数据
  volcano_data <- diff_genes
  volcano_data$diffexpressed <- "NO"
  volcano_data$diffexpressed[volcano_data$avg_log2FC >= logfc.threshold & volcano_data$p_val_adj <= 0.05] <- "UP"
  volcano_data$diffexpressed[volcano_data$avg_log2FC <= -logfc.threshold & volcano_data$p_val_adj <= 0.05] <- "DOWN"
  
  # 选择要标记的基因 (前10上调和下调基因)
  top_up <- head(volcano_data$gene[volcano_data$diffexpressed == "UP"], 10)
  top_down <- head(volcano_data$gene[volcano_data$diffexpressed == "DOWN"], 10)
  
  p <- ggplot(data = volcano_data, 
              aes(x = avg_log2FC, y = -log10(p_val_adj), 
                  col = diffexpressed, label = gene)) +
    geom_point(size = 1) +
    theme_minimal() +
    scale_color_manual(values = c("skyblue", "grey", "tomato"),
                       name = "Expression",
                       labels = c(paste0("Lower in ", cluster), "NS", paste0("Higher in ", cluster))) +
    geom_vline(xintercept = c(-logfc.threshold, logfc.threshold), col = "gray", linetype = "dashed") + #注意数值
    geom_hline(yintercept = -log10(0.05), col = "gray", linetype = "dashed") +
    ggtitle(paste("Differential expression:", cluster, "vs other Tfh clusters")) +
    theme(plot.title = element_text(hjust = 0.5))
  
  # 添加基因标签
  if(length(top_up) > 0){
    p <- p + geom_text_repel(data = subset(volcano_data, gene %in% top_up), 
                             aes(label = gene), 
                             color = "black",
                             size = 3,
                             max.overlaps = Inf)
  }
  
  if(length(top_down) > 0){
    p <- p + geom_text_repel(data = subset(volcano_data, gene %in% top_down), 
                             aes(label = gene), 
                             color = "black",
                             size = 3,
                             max.overlaps = Inf)
  }
  
  volcano_plots[[cluster]] <- p
  
  # 3. 通路富集分析 -------------------------------------------------------
  
  # 准备基因列表 (使用logFC排序)
  genelist <- volcano_data$avg_log2FC
  names(genelist) <- volcano_data$gene
  genelist <- sort(genelist, decreasing = TRUE)
  
  # 去除重复基因名
  genelist <- genelist[!duplicated(names(genelist))]
  
  # 转换为Entrez ID
  ids <- bitr(names(genelist), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Mm.eg.db")
  genelist <- genelist[ids$SYMBOL]
  names(genelist) <- ids$ENTREZID
  
  # 保留有ENTREZID的基因
  genelist <- na.omit(genelist)
  
  # KEGG分析
  kegg <- gseKEGG(geneList     = genelist,
                  organism     = 'mmu',
                  nPerm        = 10000,
                  minGSSize    = 10,
                  maxGSSize    = 500,
                  pvalueCutoff = 0.05,
                  verbose      = FALSE)
  
  # GO分析 (生物过程)
  go_bp <- gseGO(geneList     = genelist,
                 OrgDb        = org.Mm.eg.db,
                 ont          = "BP",
                 nPerm        = 10000,
                 minGSSize    = 10,
                 maxGSSize    = 500,
                 pvalueCutoff = 0.05,
                 verbose      = FALSE)
  
  # Reactome分析
  reactome <- gsePathway(geneList     = genelist,
                         organism     = "mouse",
                         nPerm        = 10000,
                         minGSSize    = 10,
                         maxGSSize    = 500,
                         pvalueCutoff = 0.05,
                         verbose      = FALSE)
  
  # Hallmark分析 (从MSigDB获取)
  mm_h <- msigdbr(species = "Mus musculus", category = "H")
  hallmark <- GSEA(genelist, 
                   TERM2GENE = mm_h[, c("gs_name", "entrez_gene")], 
                   minGSSize = 10,
                   maxGSSize = 500,
                   pvalueCutoff = 0.05)
  
  # 保存通路结果
  pathway_results[[cluster]] <- list(
    KEGG = kegg,
    GO_BP = go_bp,
    Reactome = reactome,
    Hallmark = hallmark
  )
  
  # 4. 通路结果可视化 -----------------------------------------------------
  
  # 为每个通路类型创建绘图函数
  plot_pathway <- function(gsea_result, title) {
    if(is.null(gsea_result) || nrow(gsea_result) == 0) return(NULL)
    
    # 提取上调和下调通路
    up_pathways <- gsea_result[gsea_result$NES > 0, ]
    down_pathways <- gsea_result[gsea_result$NES < 0, ]
    
    # 选择前5个上调和下调通路
    top_pathways <- rbind(
      head(up_pathways[order(up_pathways$p.adjust), ], 10),
      head(down_pathways[order(down_pathways$p.adjust), ], 10)
    )
    
    # 创建点图
    p <- ggplot(top_pathways, aes(x = NES, y = reorder(Description, NES), 
                                  color = p.adjust, size = -log10(p.adjust))) +
      geom_point() +
      scale_color_gradient(low = "tomato", high = "skyblue") +
      theme_minimal() +
      labs(x = "Normalized Enrichment Score (NES)", 
           y = NULL, 
           title = title,
           color = "Adjusted p-value",
           size = "-log10(p.adjust)") +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
      theme(plot.title = element_text(hjust = 0.5))
    
    return(p)
  }
  
  # 绘制并保存各种通路图
  pathway_plots <- list()
  
  if(!is.null(pathway_results[[cluster]]$KEGG) && nrow(pathway_results[[cluster]]$KEGG) > 0){
    pathway_plots$KEGG <- plot_pathway(pathway_results[[cluster]]$KEGG, 
                                       paste("253.Tfh_sc_cluster_KEGG(dim12res0.3)-", cluster))
  }
  
  if(!is.null(pathway_results[[cluster]]$GO_BP) && nrow(pathway_results[[cluster]]$GO_BP) > 0){
    pathway_plots$GO_BP <- plot_pathway(pathway_results[[cluster]]$GO_BP, 
                                        paste("253.Tfh_sc_cluster_GOBP(dim12res0.3)-", cluster))
  }
  
  if(!is.null(pathway_results[[cluster]]$Reactome) && nrow(pathway_results[[cluster]]$Reactome) > 0){
    pathway_plots$Reactome <- plot_pathway(pathway_results[[cluster]]$Reactome, 
                                           paste("253.Tfh_sc_cluster_Reactome(dim12res0.3)-", cluster))
  }
  
  if(!is.null(pathway_results[[cluster]]$Hallmark) && nrow(pathway_results[[cluster]]$Hallmark) > 0){
    pathway_plots$Hallmark <- plot_pathway(pathway_results[[cluster]]$Hallmark, 
                                           paste("253.Tfh_sc_cluster_Hallmark(dim12res0.3)-", cluster))
  }
  
  # 保存绘图结果
  pathway_results[[cluster]]$plots <- pathway_plots
}

# 5. 结果输出 -------------------------------------------------------------

# 查看差异基因结果
head(diff_results$`T201_pre-Tfh_Ccr7`)

# 查看火山图
print(volcano_plots$`T201_pre-Tfh_Ccr7`)

# 查看KEGG通路结果
head(pathway_results$`T201_pre-Tfh_Ccr7`$KEGG)

# 查看KEGG通路图
print(pathway_results$`T201_pre-Tfh_Ccr7`$plots$KEGG)

# 创建输出目录
output_dir <- "Tfh_sc_analysis_results"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

# 6. 输出结果到文件 -------------------------------------------------------

for(cluster in tfh_clusters){
  cluster_dir <- file.path(output_dir, cluster)
  if (!dir.exists(cluster_dir)) {
    dir.create(cluster_dir)
  }
  
  # 6.1 输出差异基因结果CSV
  diff_file <- file.path(cluster_dir, paste0(cluster, "_diff_genes.csv"))
  write.csv(diff_results[[cluster]], file = diff_file, row.names = TRUE)
  
  # 6.2 输出火山图PDF
  volcano_file <- file.path(cluster_dir, paste0(cluster, "_volcano.pdf"))
  pdf(volcano_file, width = 10, height = 8)
  print(volcano_plots[[cluster]])
  dev.off()
  
  # 6.3 输出通路结果CSV和PDF
  pathway_dir <- file.path(cluster_dir, "pathway_results")
  if (!dir.exists(pathway_dir)) {
    dir.create(pathway_dir)
  }
  
  # 定义保存通路结果的函数
  save_pathway_results <- function(gsea_result, file_prefix) {
    if (!is.null(gsea_result) && nrow(gsea_result) > 0) {
      # 保存CSV
      csv_file <- file.path(pathway_dir, paste0(file_prefix, "_pathway.csv"))
      write.csv(as.data.frame(gsea_result), file = csv_file, row.names = FALSE)
      
      # 保存PDF
      pdf_file <- file.path(pathway_dir, paste0(file_prefix, "_pathway.pdf"))
      pdf(pdf_file, width = 10, height = 7)
      print(plot_pathway(gsea_result, paste(file_prefix, "Pathways -", cluster)))
      dev.off()
      
      # 保存GSEA plot (前3个上调和下调通路)
      top_pathways <- c(
        head(gsea_result$ID[gsea_result$NES > 0], 3),
        head(gsea_result$ID[gsea_result$NES < 0], 3)
      )
      
      for (pathway_id in top_pathways) {
        gseaplot_file <- file.path(
          pathway_dir, 
          paste0(file_prefix, "_gseaplot_", gsub("/", "_", pathway_id), ".pdf")
        )
        pdf(gseaplot_file, width = 10, height = 8)
        print(gseaplot2(gsea_result, geneSetID = pathway_id, title = pathway_id))
        dev.off()
      }
    }
  }
  
  # 保存各类通路结果
  save_pathway_results(pathway_results[[cluster]]$KEGG, "KEGG")
  save_pathway_results(pathway_results[[cluster]]$GO_BP, "GO_BP")
  save_pathway_results(pathway_results[[cluster]]$Reactome, "Reactome")
  save_pathway_results(pathway_results[[cluster]]$Hallmark, "Hallmark")
}

# 7. 汇总所有结果 --------------------------------------------------------

# 7.1 创建汇总的Excel文件（需要openxlsx包）
if (!requireNamespace("openxlsx", quietly = TRUE)) {
  install.packages("openxlsx")
}
library(openxlsx)

# 创建Excel工作簿
wb <- createWorkbook()

# 添加每个集群的差异基因表
for(cluster in tfh_clusters){
  addWorksheet(wb, sheetName = paste0(cluster, "_diff_genes"))
  writeData(wb, sheet = paste0(cluster, "_diff_genes"), 
            x = diff_results[[cluster]], rowNames = TRUE)
}

# 添加每个集群的通路汇总表
pathway_types <- c("KEGG", "GO_BP", "Reactome", "Hallmark")

for(ptype in pathway_types){
  # 创建工作表
  addWorksheet(wb, sheetName = ptype)
  
  # 收集所有集群的该类型通路结果
  all_pathways <- data.frame()
  
  for(cluster in tfh_clusters){
    if(!is.null(pathway_results[[cluster]][[ptype]]) && 
       nrow(pathway_results[[cluster]][[ptype]]) > 0){
      temp_df <- as.data.frame(pathway_results[[cluster]][[ptype]])
      temp_df$Cluster <- cluster
      all_pathways <- rbind(all_pathways, temp_df)
    }
  }
  
  if(nrow(all_pathways) > 0){
    # 按p值排序
    all_pathways <- all_pathways[order(all_pathways$pvalue), ]
    writeData(wb, sheet = ptype, x = all_pathways, rowNames = FALSE)
  }
}

# 保存Excel文件
excel_file <- file.path(output_dir, "Tfh_diff_analysis_summary.xlsx")
saveWorkbook(wb, excel_file, overwrite = TRUE)

# 7.2 创建README文件说明结果
readme_content <- paste(
  "Tfh亚群差异分析结果说明\n",
  "========================\n\n",
  "目录结构:\n",
  "- 每个Tfh亚群有单独的子目录\n",
  "- 每个子目录包含:\n",
  "  * <cluster>_diff_genes.csv - 差异基因列表\n",
  "  * <cluster>_volcano.pdf - 火山图\n",
  "  * pathway_results/ - 通路分析结果\n",
  "    - 各类通路CSV和PDF\n",
  "- Tfh_diff_analysis_summary.xlsx - 所有结果的Excel汇总\n\n",
  "分析参数:\n",
  "- 差异分析: Seurat FindMarkers (wilcox test)\n",
  "- 通路分析: GSEA方法\n",
  "- 调整p值<0.05为显著\n\n",
  "创建时间: ", Sys.time(), "\n"
)

writeLines(readme_content, file.path(output_dir, "README.txt"))

# 完成提示
message(paste0("分析完成！结果已保存到: ", normalizePath(output_dir)))


# 重新注释

# 1. 定义函数：将Entrez ID转换为Gene Symbol --------------------------------

convert_entrez_to_symbol <- function(entrez_ids) {
  # 分割字符串为单独的Entrez ID
  entrez_list <- strsplit(entrez_ids, split = "/")[[1]]
  
  # 转换Entrez ID为Gene Symbol
  symbol_df <- bitr(entrez_list, 
                    fromType = "ENTREZID", 
                    toType = "SYMBOL", 
                    OrgDb = "org.Mm.eg.db")
  
  # 合并为字符串，用"/"分隔
  if(nrow(symbol_df) > 0) {
    return(paste(symbol_df$SYMBOL, collapse = "/"))
  } else {
    return(NA)
  }
}

# 2. 处理所有已输出的通路CSV文件 ------------------------------------------

# 设置工作目录到之前的输出文件夹
output_dir <- "Tfh_sc_analysis_results"  # 确保这与之前设置的输出目录一致

# 获取所有Tfh亚群目录
tfh_dirs <- list.dirs(path = output_dir, full.names = TRUE, recursive = FALSE)

for(cluster_dir in tfh_dirs) {
  # 获取通路结果目录
  pathway_dir <- file.path(cluster_dir, "pathway_results")
  
  if(dir.exists(pathway_dir)) {
    # 获取所有通路CSV文件
    pathway_files <- list.files(path = pathway_dir, 
                                pattern = "_pathway\\.csv$", 
                                full.names = TRUE)
    
    for(csv_file in pathway_files) {
      # 读取CSV文件
      pathway_data <- read.csv(csv_file, stringsAsFactors = FALSE)
      
      # 检查是否有core_enrichment列
      if("core_enrichment" %in% colnames(pathway_data)) {
        # 转换core_enrichment列
        pathway_data$core_enrichment_symbol <- sapply(
          pathway_data$core_enrichment, 
          convert_entrez_to_symbol
        )
        
        # 重新排列列，将symbol列放在entrez列旁边
        cols <- colnames(pathway_data)
        core_idx <- which(cols == "core_enrichment")
        new_order <- c(cols[1:core_idx], "core_enrichment_symbol", 
                       cols[(core_idx+1):length(cols)][-length(cols[core_idx:length(cols)])])
        pathway_data <- pathway_data[, new_order]
        
        # 定义新文件名
        new_csv_file <- sub(".csv", "_with_symbols.csv", csv_file)
        
        # 保存新CSV文件
        write.csv(pathway_data, file = new_csv_file, row.names = FALSE)
        
        message(paste("已转换并保存:", new_csv_file))
      } else {
        warning(paste("文件没有core_enrichment列:", csv_file))
      }
    }
  }
}

# 3. 更新Excel汇总文件（可选）----------------------------------------------

# 如果需要更新之前创建的Excel汇总文件
if(file.exists(file.path(output_dir, "Tfh_diff_analysis_summary.xlsx"))) {
  library(openxlsx)
  
  # 创建新的Excel工作簿
  wb <- createWorkbook()
  
  # 添加每个集群的差异基因表（不变）
  for(cluster in basename(tfh_dirs)) {
    diff_data <- diff_results[[cluster]]
    addWorksheet(wb, sheetName = paste0(cluster, "_diff_genes"))
    writeData(wb, sheet = paste0(cluster, "_diff_genes"), 
              x = diff_data, rowNames = TRUE)
  }
  
  # 添加更新后的通路结果
  pathway_types <- c("KEGG", "GO_BP", "Reactome", "Hallmark")
  
  for(ptype in pathway_types) {
    # 创建工作表
    addWorksheet(wb, sheetName = paste0(ptype, "_with_symbols"))
    
    # 收集所有集群的该类型通路结果（包含symbol）
    all_pathways <- data.frame()
    
    for(cluster_dir in tfh_dirs) {
      cluster <- basename(cluster_dir)
      pathway_dir <- file.path(cluster_dir, "pathway_results")
      csv_file <- file.path(pathway_dir, paste0(ptype, "_pathway_with_symbols.csv"))
      
      if(file.exists(csv_file)) {
        temp_df <- read.csv(csv_file, stringsAsFactors = FALSE)
        temp_df$Cluster <- cluster
        all_pathways <- rbind(all_pathways, temp_df)
      }
    }
    
    if(nrow(all_pathways) > 0) {
      # 按p值排序
      all_pathways <- all_pathways[order(all_pathways$pvalue), ]
      writeData(wb, sheet = paste0(ptype, "_with_symbols"), 
                x = all_pathways, rowNames = FALSE)
    }
  }
  
  # 保存新的Excel文件
  new_excel_file <- file.path(output_dir, "Tfh_diff_analysis_summary_with_symbols.xlsx")
  saveWorkbook(wb, new_excel_file, overwrite = TRUE)
  message(paste("已更新Excel汇总文件:", new_excel_file))
}

# 完成提示
message("所有core_enrichment列已成功转换为Gene Symbol形式！")


#GSEA
# 加载
library(clusterProfiler)
library(msigdbr)
library(enrichplot)
library(ggplot2)
library(dplyr)
library(tidyr)
library(fgsea)

entrez <- bitr(deg$gene, fromType = "SYMBOL", toType = "ENTREZID", 
               OrgDb = "org.Mm.eg.db")
entrez<-merge(entrez,deg,by.x="SYMBOL",by.y="gene")
genelist<-entrez$avg_log2FC
names(genelist)<-entrez$ENTREZID
genelist<-sort(genelist,decreasing = T)


Tfh_up<-c('Tnfsf8', 'Rgs10', 'Tcf7', 'Ccr7', 'Izumo1r', 'Slamf6', 'Bcl2', '2310001H17Rik', 'Asap1', 'Adk', 'Ighm', 'Zfp36l1', 'Tbc1d4', 'Nsg2', 'Tespa1', 'Smco4', 'Malat1', 'Tox2', 'Tox', 'Prkca', 'Rps28', 'Ypel3', 'Tnfsf11', 'Inpp4b', 'Evl', 'Rpl12', 'Actn1', 'Tspan32', 'Utrn', 'Ptrh1', 'Cxcr5', 'Gstp3', 'Rplp1', 'Cd200', 'Ftl1', 'Rps20', 'Emb', 'Tnfrsf26', 'Trbc1', 'Mrpl52', 'Sesn3', 'Rps18', 'Rpl36a', 'Hpcal1', 'Lpp', 'Tspan3', 'Rpl13', 'Rps7', 'Crlf3', 'mt-Co1', 'Pim2', 'Nrip1', 'Ppp1r14b', 'Rpl15', 'Rpl17', 'Rplp0', 'Rps24', 'Limd2', 'Eef1b2', 'Rnf19a', 'Rpl23', 'Ddx24', 'Hif1a', 'Farsb', 'Retreg1', 'Pdlim1', 'Camk2d', 'Rplp2', 'Ltb', 'Wdr26', 'Ssh2', 'Ctss', 'Rps27a', 'Hivep2', 'Gstt2', 'Pou2f2', 'Rpl22', 'Ifi27l2a', 'Tnfaip8', 'Lamp1', 'Mgst2', 'Spint2', 'mt-Nd5', 'Itpr2', 'Tcf12', 'Rpl18', 'mt-Nd4', 'Mrps6', 'Rpl35', 'Ablim1', 'Il16', 'Rpl27a', 'Fam162a', 'Rps17', 'Rps3', 'Kcnq1ot1', 'Rpl23a', 'Rps26', 'Itpkb', 'Map4k4', 'Rps25', 'Rps16', 'Rpl10a', 'Tesc', 'mt-Co3', 'Sat1', 'Rpl21', 'Rps3a1', 'Elk4', 'Nisch', 'Dennd2d', 'Rps10', 'Batf', 'Rpl35a', 'Tspan13', 'Hmgn1', 'Gpx1', 'mt-Atp6', 'Rpl19', 'Rnaset2a', 'Cd9', 'Rpl9', 'Esyt2', 'Eef1a1', 'Socs1', 'Ikzf2', 'Ccdc28b', 'Dgka', 'mt-Nd1', 'Cd82', 'Fos', 'Rpl32', 'Msi2', 'Rps8', 'mt-Nd2', 'Chd3', 'Cbr1', 'Rab37', 'Psen2', 'Rpl28', 'Ash1l', 'Anp32a', 'Max', 'Eml4', 'Grcc10')  
Tfh_down<-c('Ccl5', 'Gzmb', 'Lgals3', 'Lgals1', 'Cxcr6', 'Stmn1', 'Serpinb9', 'Ly6c2', 'Nkg7', 'Plac8', 'Hmgb2', 'Rgs1', 'Ifng', 'Vim', 'Serpinb6b', 'Ifngr1', 'Cd48', 'Ptma', 'Ube2c', 'Crip1', 'S100a10', 'Emp3', '1500009L16Rik', 'Bhlhe40', 'Ccr2', 'Id2', 'H2afz', 'Dnajc15', 'Ctla2a', 'Epsti1', 'Glrx', 'Ctsd', 'Gna15', 'Anxa2', 'S100a6', 'Glipr2', 'Sub1', 'Klrd1', 'Klrc1', 'Lmnb1', 'Selplg', 'Plek', 'AW112010', 'Cd47', 'Anxa6', 'Hmgn2', 'Furin', 'Tmsb4x', 'D16Ertd472e', 'S100a4', 'Rasgrp2', 'Serinc3', 'Nabp1', 'Anxa1', 'Calm1', 'Rpa2', 'Dusp5', 'Dusp2', 'Tpm4', 'Pycard', 'Reep5', 'Dut', 'Mki67', 'Lsp1', 'Cyba', 'Gimap7', 'Krtcap2', '11-Sep', 'Lsm5', 'Rap1b', 'Actg1', 'Cenpw', 'Hsp90b1', 'Abracl', 'Top2a', 'Zyx', 'Pglyrp1', 'Anp32e', 'Cenpa', 'Srsf3', 'Dek', 'Ppp3ca', 'Cox5a', 'Tubb4b', 'S100a13', 'Slbp', 'S1pr4', 'Selenoh', 'Ctsw', 'Ndufb7', 'Ran', 'Ahnak', 'Racgap1', 'Tpm3', 'Itgb7', 'H2afv', 'Ccnd2', 'Fkbp2', 'Rbm3', 'Cks2', 'Stk24', 'Sh3bgrl3', 'Ctsc', 'Lbr', 'Ube2s', 'Gbp7', 'Cmtm7', 'Tuba1c', 'Il2rb', 'Atxn1', 'Mrpl33', 'Dctpp1', 'Podnl1', 'Ppp1ca', 'Cox7a2', 'Cuta', 'Pik3r1', 'Sec11c', 'Esyt1', 'Mtpn', 'Ech1', 'Gzmk', 'Lfng', 'Samsn1', 'Atp5k', 'Nptn', 'Clta', 'Capn2', 'Cox5b', 'Snrpd1', 'Eef1d', 'Arl6ip1', 'Cyth4', 'Runx3', 'Cwc15', 'Plp2', 'Jpt1', 'Cd96', 'Pdcd10', 'Ywhae', 'Atp5h', 'Npm3', 'Pomp', 'Efhd2', 'Hsd11b1', 'Mrpl20', 'Hist1h1e', 'Ostf1', 'Psmb3', 'Fam204a', 'St3gal6', 'Slamf7', 'Csnk2b', 'Il18rap', 'Dok2', 'Arpc2', 'Mien1', 'Itgb2', 'Gpr171', 'H2afy', 'Arpc5', 'Anapc5', 'Il18r1', 'Sms', 'Srsf2', 'Anapc11', 'Lamtor5', 'Dnmt1', 'Pim1', 'Ehd1', 'Rdx', 'Psma1', 'Lcp1', 'Tbx21', 'Sec61g', 'Snrpc', 'Rab8a', 'Hspa8', 'Glipr1', 'Arl6ip5', 'Rhoa', 'Txndc5', 'Myl6', 'Cox6b1', 'Gm17018', 'Ap2s1', 'Bag1', 'Raly', 'Slamf1', 'Atox1', 'Sec61b', 'Irf1', 'Supt4a', 'Npc2', 'Fxyd5', 'Atp5j2', 'Cmc2', 'Aprt', 'Prelid1', 'Adgre5', 'B4galt1', 'Gramd3', 'Ppp1r12a', 'Srp19', 'Dnajb6')

library(org.Mm.eg.db)

convert_geneset <- function(symbol_vec) {
  df <- bitr(symbol_vec, fromType = "SYMBOL", 
             toType = "ENTREZID", OrgDb = org.Mm.eg.db)
  return(df$ENTREZID)
}

# 转换两个基因集
Tfh_up_entrez <- convert_geneset(Tfh_up)
Tfh_down_entrez <- convert_geneset(Tfh_down)

term2gene <- data.frame(
  term = c(rep("Tfh_up", length(Tfh_up_entrez)),
           rep("Tfh_down", length(Tfh_down_entrez))),
  gene = c(Tfh_up_entrez, Tfh_down_entrez)
)

gsea_res<-GSEA(genelist,TERM2GENE = term2gene,
               minGSSize = 10,maxGSSize = 1000,
               pvalueCutoff = 1,
               pAdjustMethod = "BH",
               seed = 000)

# 绘制 Tfh_up 通路的富集图（指定 geneSetID = "Tfh_up" 或序号 1）
gseaplot2(gsea_res, 
          geneSetID = "Tfh_up",        # 或使用 1（第一个通路）
          pvalue_table = TRUE, 
          title = "Tfh cell upregulated",
          color = "firebrick", 
          base_size = 20)

gseaplot2(gsea_res, 
          geneSetID = "Tfh_down", 
          pvalue_table = TRUE, 
          title = "Tfh cell downregulated",
          color = "navyblue", 
          base_size = 20)

