
my_DEG<-read.csv("Tfh.markers(dim12res0.4).csv",header = T,row.names = 1)
table(my_DEG[,6])

# 示例数据结构
my_clusters <- list(
  T201 = data.frame(gene = my_DEG$gene[1:134], logFC = my_DEG$avg_log2FC[1:134]),
  T202 = data.frame(gene = my_DEG$gene[135:220], logFC = my_DEG$avg_log2FC[135:220]),
  T203 = data.frame(gene = my_DEG$gene[221:380], logFC = my_DEG$avg_log2FC[221:380]),
  T204 = data.frame(gene = my_DEG$gene[381:571], logFC = my_DEG$avg_log2FC[381:571]),
  T205 = data.frame(gene = my_DEG$gene[572:744], logFC = my_DEG$avg_log2FC[572:744])
)

paper_DEG1<-read.csv("0005_merged_DEG_sgNTC_01.csv",header = T)
paper_DEG2<-read.csv("0005_merged_DEG_sgNTC_02.csv",header = T)
paper_DEG3<-read.csv("0005_merged_DEG_sgNTC_03.csv",header = T)
paper_DEG4<-read.csv("0005_merged_DEG_sgNTC_04.csv",header = T)
paper_DEG5<-read.csv("0005_merged_DEG_sgNTC_05.csv",header = T)

paper_clusters <- list(
  c1 = data.frame(gene = paper_DEG1$gene[paper_DEG1$avg_log2FC>=0.5], logFC = paper_DEG1$avg_log2FC[paper_DEG1$avg_log2FC>=0.5]),
  c2 = data.frame(gene = paper_DEG2$gene[paper_DEG2$avg_log2FC>=0.5], logFC = paper_DEG2$avg_log2FC[paper_DEG2$avg_log2FC>=0.5]),
  c3 = data.frame(gene = paper_DEG3$gene[paper_DEG3$avg_log2FC>=0.5], logFC = paper_DEG3$avg_log2FC[paper_DEG3$avg_log2FC>=0.5]),
  c4 = data.frame(gene = paper_DEG4$gene[paper_DEG4$avg_log2FC>=0.5], logFC = paper_DEG4$avg_log2FC[paper_DEG4$avg_log2FC>=0.5]),
  c5 = data.frame(gene = paper_DEG5$gene[paper_DEG5$avg_log2FC>=0.5], logFC = paper_DEG5$avg_log2FC[paper_DEG5$avg_log2FC>=0.5])
)


# 获取基因交集而不是并集
get_common_genes <- function(my_clusters, paper_clusters) {
  # 获取所有出现的基因
  my_genes <- unique(unlist(lapply(my_clusters, function(x) x$gene)))
  paper_genes <- unique(unlist(lapply(paper_clusters, function(x) x$gene)))
  
  # 返回交集
  return(intersect(my_genes, paper_genes))
}

common_genes <- get_common_genes(my_clusters, paper_clusters)

# 修改后的创建表达矩阵函数
create_exp_matrix <- function(cluster_list, common_genes) {
  mat <- matrix(0, nrow = length(common_genes), ncol = length(cluster_list),
                dimnames = list(common_genes, names(cluster_list)))
  
  for(cluster in names(cluster_list)) {
    # 只保留共有的基因
    cluster_data <- cluster_list[[cluster]]
    cluster_data <- cluster_data[cluster_data$gene %in% common_genes, ]
    
    idx <- match(cluster_data$gene, common_genes)
    mat[idx, cluster] <- cluster_data$logFC
  }
  return(mat)
}

# 2. 创建加权表达矩阵（考虑基因重要性）
create_weighted_matrix <- function(cluster_list, common_genes) {
  mat <- matrix(0, nrow = length(common_genes), ncol = length(cluster_list),
                dimnames = list(common_genes, names(cluster_list)))
  
  for(cluster in names(cluster_list)) {
    cluster_data <- cluster_list[[cluster]]
    cluster_data <- cluster_data[cluster_data$gene %in% common_genes, ]
    
    if(nrow(cluster_data) > 0) {
      idx <- match(cluster_data$gene, common_genes)
      
      # 加权方案1：使用logFC的绝对值作为权重
      weights <- abs(cluster_data$logFC)
      mat[idx, cluster] <- cluster_data$logFC * weights
    }
  }
  return(mat)
}

# 使用共有基因创建矩阵
my_mat <- create_exp_matrix(my_clusters, common_genes)
paper_mat <- create_exp_matrix(paper_clusters, common_genes)

my_mat <- create_weighted_matrix(my_clusters, common_genes)
paper_mat <- create_weighted_matrix(paper_clusters, common_genes)


# 检查基因数量
cat("共有基因数量:", length(common_genes), "\n") #423

# 计算两个矩阵之间的相关性
cor_matrix <- cor(my_mat, paper_mat)

# 可视化相关性热图
library(pheatmap)
pheatmap(cor_matrix, 
         cluster_rows = TRUE, 
         cluster_cols = TRUE,
         display_numbers = TRUE,
         number_format = "%.2f",
         main = "Weighted correlation between our clusters and published clusters by Zhang. et al")
