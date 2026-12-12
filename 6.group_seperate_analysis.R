# 1. 加载必要包 ------------------------------------------------------------
library(clusterProfiler)
library(org.Mm.eg.db)
library(ggplot2)
library(enrichplot)
library(msigdbr)
library(DOSE)
library(ReactomePA)
library(openxlsx)
library(dplyr)

# 2. 设置参数和目录 -------------------------------------------------------
output_dir <- "Tfh_analysis_separated"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

# 3. 定义函数 -------------------------------------------------------------

# 将基因符号转换为Entrez ID
symbol_to_entrez <- function(symbols) {
  eg <- bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Mm.eg.db")
  return(eg$ENTREZID)
}

# 通路富集分析函数
run_pathway_analysis <- function(gene_list, prefix, output_subdir) {
  # 创建结果列表
  results <- list()
  
  # KEGG分析
  kegg <- enrichKEGG(
    gene = gene_list,
    organism = 'mmu',
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.2
  )
  if(!is.null(kegg)) results$KEGG <- kegg
  
  # GO分析 (BP)
  go_bp <- enrichGO(
    gene = gene_list,
    OrgDb = org.Mm.eg.db,
    ont = "BP",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.2,
    readable = TRUE  # 自动转换为SYMBOL
  )
  if(!is.null(go_bp)) results$GO_BP <- go_bp
  
  # Reactome分析
  reactome <- enrichPathway(
    gene = gene_list,
    organism = "mouse",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.2,
    readable = TRUE  # 自动转换为SYMBOL
  )
  if(!is.null(reactome)) results$Reactome <- reactome
  
  # Hallmark分析
  mm_h <- msigdbr(species = "Mus musculus", category = "H")
  hallmark <- enricher(
    gene = gene_list,
    TERM2GENE = mm_h[, c("gs_name", "entrez_gene")],
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.2
  )
  if(!is.null(hallmark)) {
    # 手动添加SYMBOL
    hallmark <- setReadable(hallmark, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
    results$Hallmark <- hallmark
  }
  
  # 保存结果
  if(length(results) > 0) {
    # 创建子目录
    if (!dir.exists(output_subdir)) {
      dir.create(output_subdir, recursive = TRUE)
    }
    
    # 保存每种通路的CSV和PDF
    for (ptype in names(results)) {
      res <- results[[ptype]]
      
      # 转换为数据框并保存CSV
      res_df <- as.data.frame(res)
      csv_file <- file.path(output_subdir, paste0(prefix, "_", ptype, ".csv"))
      write.csv(res_df, file = csv_file, row.names = FALSE)
      
      # 生成并保存PDF图
      pdf_file <- file.path(output_subdir, paste0(prefix, "_", ptype, ".pdf"))
      
      if (nrow(res_df) > 0) {
        pdf(pdf_file, width = 10, height = 6)
        
        # 点图
        p1 <- dotplot(res, showCategory=15, title=paste(prefix, ptype))
        print(p1)
        
        # 网络图 (基因-通路关系)
        if (nrow(res_df) > 1 && nrow(res_df) <= 30) {
          p2 <- cnetplot(res, categorySize="pvalue", 
                         showCategory = min(5, nrow(res_df)))
          print(p2)
        }
        
        # 基因概念网络图 (如果条目较少)
        if (nrow(res_df) <= 10) {
          p3 <- heatplot(res, showCategory=5)
          print(p3)
        }
        
        dev.off()
      } else {
        # 如果没有显著通路，创建空文件通知
        writeLines("No significant pathways found", con = pdf_file)
      }
    }
  }
  
  return(results)
}

# 4. 主分析流程 -----------------------------------------------------------

# 获取所有差异基因文件
deg_files <- list.files(path = "Tfh_sc_analysis_results(dim12res0.4)", 
                        pattern = "_diff_genes.csv$", 
                        recursive = TRUE, 
                        full.names = TRUE)

# 创建工作簿用于汇总结果
wb <- createWorkbook()

for (deg_file in deg_files) {
  # 获取集群名称
  #cluster <- gsub(".*/(T[0-9]+_Tfh_.+?)/.*", "\\1", deg_file) #0.3
  cluster <- gsub(".*/(T[0-9]+_.+?-Tfh_.+?)/.*", "\\1", deg_file) #0.4
  
  # 读取差异基因文件
  deg_data <- read.csv(deg_file, row.names = 1, stringsAsFactors = FALSE)
  
  # 添加上下调标记
  deg_data$direction <- ifelse(deg_data$avg_log2FC > 0 & deg_data$p_val_adj < 0.05, 
                               "Up", 
                               ifelse(deg_data$avg_log2FC < 0 & deg_data$p_val_adj < 0.05, 
                                      "Down", "NS"))
  
  # 创建集群输出目录
  cluster_dir <- file.path(output_dir, cluster)
  if (!dir.exists(cluster_dir)) {
    dir.create(cluster_dir)
  }
  
  # 分别分析上调和下调基因
  for (dir_type in c("Up", "Down")) {
    # 筛选基因
    dir_genes <- deg_data[deg_data$direction == dir_type, ]
    
    if (nrow(dir_genes) >= 5) {  # 至少5个基因才进行分析
      # 获取基因列表
      gene_symbols <- rownames(dir_genes)
      entrez_ids <- symbol_to_entrez(gene_symbols)
      
      # 运行通路分析
      subdir <- file.path(cluster_dir, dir_type)
      results <- run_pathway_analysis(
        gene_list = entrez_ids,
        prefix = paste(cluster, dir_type, sep = "_"),
        output_subdir = subdir
      )
      
      # 将结果添加到Excel汇总
      for (ptype in names(results)) {
        sheet_name <- paste(cluster, dir_type, ptype, sep = "_")
        # 截断至 31 字符（确保不以 "_" 结尾）
        short_sheet_name <- substr(sheet_name, 1, 31)
        short_sheet_name <- sub("_+$", "", short_sheet_name)  # 移除末尾下划线
        addWorksheet(wb, sheetName = short_sheet_name)
        
        
        res_df <- as.data.frame(results[[ptype]])
        if (nrow(res_df) > 0) {
          res_df$Cluster <- cluster
          res_df$Direction <- dir_type
          writeData(wb, sheet = short_sheet_name, x = res_df)
        }
      }
    } else {
      message(paste("Not enough genes for", cluster, dir_type, "regulation (n =", nrow(dir_genes), ")"))
    }
  }
}

# 保存Excel汇总文件
excel_file <- file.path(output_dir, "Tfh_separated_pathways_summary.xlsx")
saveWorkbook(wb, excel_file, overwrite = TRUE)

# 5. 生成README文件 --------------------------------------------------------
readme_content <- paste(
  "Tfh亚群分上下调基因通路分析结果说明\n",
  "===================================\n\n",
  "分析描述:\n",
  "- 对每个Tfh亚群的上调和下调基因分别进行通路富集分析\n",
  "- 包含KEGG、GO_BP、Reactome和Hallmark四种分析\n",
  "- 所有结果均包含基因符号(SYMBOL)注释\n\n",
  "目录结构:\n",
  "- 每个Tfh亚群有单独的子目录\n",
  "- 每个子目录包含Up和Down两个子目录\n",
  "- 每个上下调目录包含:\n",
  "  * <cluster>_<direction>_<type>.csv - 通路结果表格\n",
  "  * <cluster>_<direction>_<type>.pdf - 通路可视化\n\n",
  "文件命名说明:\n",
  "- <cluster>: Tfh亚群名称(如T201_Tfh_Ccr7)\n",
  "- <direction>: Up(上调)或Down(下调)\n",
  "- <type>: 通路类型(KEGG, GO_BP, Reactome, Hallmark)\n\n",
  "分析参数:\n",
  "- 差异基因筛选: avg_log2FC > 0 & p_val_adj < 0.05 (上调)\n",
  "-             avg_log2FC < 0 & p_val_adj < 0.05 (下调)\n",
  "- 通路分析p值阈值: p < 0.05 (校正后)\n\n",
  "创建时间: ", Sys.time(), "\n"
)

writeLines(readme_content, file.path(output_dir, "README.txt"))

# 完成提示
message(paste0("分析完成！结果已保存到: ", normalizePath(output_dir)))