# 安装必要包（若未安装）
library(devtools)
#BiocManager::install("pcaMethods")  # 从Bioconductor安装
library(pcaMethods)
library(Rcpp)
#install.packages("D:/R/velocyto.R/", repos = NULL, type = "source")
# 加载包
library(Seurat)
#library(SeuratWrappers)
library(Matrix)
library(velocyto.R)
library(ggplot2)
#install.packages("remotes")
#remotes::install_github("mojaveazure/seurat-disk")
library(SeuratDisk)
library(magrittr)

setwd("D:/Acaca")
Acaca<-readRDS( file = "./Acaca_13.RDS")

#BiocManager::install("LoomExperiment")
# 转换 Seurat 对象为 loom
library(LoomExperiment)
#library(reticulate)
#py_install("anndata")     # 安装 anndata
#py_install("loompy")      # 安装 loompy
#py_install("numpy")       # 依赖项

a=Acaca@reductions$umap@cell.embeddings %>%
  as.data.frame() %>% 
  cbind(tx = Acaca@meta.data$seurat_clusters) # tx可替换为你所希望的列名
Acaca$UMAP_1<-a$UMAP_1
Acaca$UMAP_2<-a$UMAP_2
saveRDS(file = "Acaca_14(scvelo).RDS",Acaca)

# 转换为Velocyto对象
# 转换为loom文件
SaveH5Seurat(Acaca,filename = "Acaca_14.h5Seurat")
Convert("Acaca_14.h5Seurat",dest = "h5ad")



#tfh
Tfh<-readRDS( file = "./Tfh_02(dim12res0.4).RDS")

b=Tfh@reductions$umap@cell.embeddings %>%
  as.data.frame() %>% 
  cbind(tx = Tfh@meta.data$seurat_clusters) # tx可替换为你所希望的列名
Tfh$UMAP_41<-b$UMAP_1
Tfh$UMAP_42<-b$UMAP_2
saveRDS(file = "Tfh_04(scvelo)(dim12res0.4).RDS",Tfh)

Tfh_p<-Tfh

Tfh<-readRDS( file = "./Tfh_02(dim12res0.3).RDS")

c=Tfh@reductions$umap@cell.embeddings %>%
  as.data.frame() %>% 
  cbind(tx = Tfh@meta.data$seurat_clusters) # tx可替换为你所希望的列名
Tfh$UMAP_31<-b$UMAP_1
Tfh$UMAP_32<-b$UMAP_2
saveRDS(file = "Tfh_04(scvelo)(dim12res0.3).RDS",Tfh)


Tfh$UMAP_1<-Tfh_p$UMAP_41
Tfh$UMAP_2<-Tfh_p$UMAP_42
Tfh$Tfh_clu_dim12res0.4<-Tfh_p$Tfh_clu
head(Tfh@meta.data)
# 转换为Velocyto对象
# 转换为loom文件
SaveH5Seurat(Tfh,filename = "Tfh_04.h5Seurat")
Convert("Tfh_04.h5Seurat",dest = "h5ad")
