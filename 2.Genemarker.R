library(Seurat)
Tfh<-readRDS("Tfh_02(dim12res0.4).RDS")

define_gene<-unique(c("Btla","Cd160","Ctla4","Lag3","Havcr2","Pdcd1", #Co-inhibitory
                      "Tnfrsf9","Tnfrsf14","Tnfrsf4","Cd226","Cd28","Icos", #Co-stimulatory
                      "Fasl","Prf1","Tnf", "Ifng","Gzmk","Gzmb","Gzma","Il2", #Effector molecules
                      "Lef1","Prdm1","Id3","Id2","Junb","Fos","Fosb","Jun","Tbx21","Egr1","Tox2","Tox","Tcf7","Bcl6",#Transcription factors
                      "Izumo1r","Cx3cr1","Cxcr6","Klrg1","Slamf6","Ccr7","Icam1","Cd69","Nt5e","Cxcr5", #Surface receptors
                      "Selplg","Il21","Il6","Il4","Il10","Tgfb","Cxcr6","Slamf6","Sell","Ets1","Irf7ly","Nt5e","Il17ra"
))
define_gene<-unique(c("Ccr7","Il7r","Tcf7","Tigit","Selplg","Sell","Bcl2", #pre/记忆相关基因
                      "Cxcr5","Bcl6","Pdcd1","Slamf6","Icos","Fuca1","Ly6c1","Stat1","Stat4","Stat5a","Foxo1","Prdm1",
                      "Tbx21","Tox","Tox2","Il21","Il4","Il10","Ifng","Gzmb","Gzmk","Il6ra","Il4ra","Il21r","Cxcr6", #Tfh/Th1相关
                      "Mtor","Myc","Maf","Hif1a","Plekho1","Pik3cd", #代谢相关调节基因
                      "Hk2", "Pfkp","Gapdh", #糖酵解
                      "Pdha1", "Cs", "Idh3a", "Ogdh", "Idh2", "Suclg1", #TCA
                      "Cd36","Slc27a3","Cpt1a","Hadhb", #脂肪酸氧化
                      "Slc25a1","Acly","Acaca","Fasn", #脂肪酸合成
                      "Gpam","Pcyt1a","Pcyt2","G6pdx" #生物合成相关
                      ))
define_gene<-unique(c("Bcl6","Cxcr5","Pdcd1","Icos","Tox","Batf",
                      "Izumo1r", "Il21","Tnfrsf4", "Lag3", #Tfh
                      
                      "Tcf7","Bcl2", "Klf2", "Lef1", "Ccr7", "S1pr1", "Selplg", 
                      "Itga4", "Itgb1", "Itgb7", "Gpr183", #migration/stem-like
                      
                      "Stat1", "Stat2", "Isg15", "Ifi27l2a", "Irf7",  "Ifit1",
                      "Ifit3", "Isg20", "Cxcl10", #interferon response
                      
                      "Ifng", "Tbx21"  #others
))

DotPlot(Tfh,features = define_gene)+
  scale_color_gradientn(
    colours = c("#FFF7EC", "#FEE8C8", "#FDBB84", "#E6550D", "#A63603"),  # 添加中间过渡
    values = scales::rescale(c(0, 0.3, 0.6, 0.8, 1))
  )+
  theme(axis.text.x = element_text(angle = 45,hjust = 1))+ theme_classic()+
  theme_bw(base_size = 16) +  # 基础字体16pt
  theme(
    # 字体调整
    axis.text.x = element_text(angle = 45, hjust = 1, size = 16),  # 基因名放大
    axis.text.y = element_text(size = 16),                          # 细胞类群放大
    axis.title.y = element_text(size = 18),                         # y轴标题更大
    strip.text = element_text(face = "bold", size = 18),            # 分面标签加粗放大
    
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    
    # 背景优化
    panel.background = element_rect(fill = "white"),                # 强制白背景
    panel.grid.major = element_line(color = "grey95"),              # 浅灰色网格线
    #panel.border = element_blank(),                                 # 去除分面边框
    strip.background = element_rect(fill = "white"),                # 分面标签白底
    
    # 间距调整
    panel.spacing = unit(0.1, "lines"),                             # 分面间距微调
    plot.margin = unit(c(1, 1, 1, 1), "cm")                         # 整体边距
  ) +
  labs(x = NULL, y = "Cell Cluster")

# 假设 define_gene 是需要展示的基因列表
gene_groups <- data.frame(
  gene = define_gene,
  group = c(rep("Pre/Memory-associated genes", 7), rep("Th1/Tfh markers", 25), rep("Metabolic regulatory genes", 6), 
            rep("Glycolysis", 3),rep("TCA",6),rep("Fatty acid oxidation", 4),rep("Fatty acid synthesis",4),rep("Biosynthesis",4))  # 按实际分组修改
)

library(forcats)

# 1. 确保基因分组顺序正确（反转原顺序）
gene_groups <- gene_groups %>%
  mutate(group = fct_rev(factor(group)))  # 关键步骤：反转因子顺序

# 合并到原始数据
dotplot_data <- DotPlot(Tfh, features = define_gene)$data %>%
  left_join(gene_groups, by = c("features.plot" = "gene"))
# 2. 绘图（调整字体和背景）
ggplot(dotplot_data, aes(x = features.plot, y = id, size = pct.exp, color = avg.exp.scaled)) +
  geom_point() +
  scale_color_gradientn(
    colours = c( #"#FDCF9E", 
      "#E7BCC6", "#B8A8CF", "#8A8CBF","#4E659B"),  # 添加中间过渡
    values = scales::rescale(c(-1, -0.5, -0, 0.5, 1))
  ) +
  facet_grid(~ group, scales = "free_x", space = "free_x") +
  theme_bw(base_size = 16) +  # 基础字体16pt
  theme(
    # 字体调整
    axis.text.x = element_text(angle = 45, hjust = 1, size = 16),  # 基因名放大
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






