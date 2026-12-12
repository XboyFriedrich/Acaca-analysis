#install.packages("Seurat","4.4.0")
#install.packages("SeuratObject","4.1.4")
setwd("G://CDL//Acaca")
library("Seurat")

gc()

Acaca<-readRDS( file = "./Acaca_11(dim10res0.5)(CCS).RDS")

#if (!requireNamespace("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

#BiocManager::install("DESeq2")
#BiocManager::install("clusterProfiler")
#BiocManager::install("org.Mm.eg.db")
#install.packages("msigdbr")
#install.packages("pheatmap")
#BiocManager::install("ReactomePA")
#BiocManager::install("reactome.db")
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

# 使用Seurat的FindMarkers进行差异分析
perform_DE_seurat <- function(seurat_obj) {
  sub_obj <- seurat_obj
  Idents(sub_obj) <- "group"  # 设置分组变量为ident
  
  markers <- FindMarkers(sub_obj, 
                         ident.1 = "AcKO", 
                         ident.2 = "Ctrl",
                         #test.use = "DESeq2",  # 也可以使用"wilcox"或"MAST"
                         logfc.threshold = 0)
  
  markers$gene <- rownames(markers)
  #markers$cluster <- cluster
  return(markers)
}

# 运行分析
de_results <- perform_DE_seurat(seurat_obj = Acaca)
colnames(de_results)[c(2,5,6)]<-c("log2FoldChange","padj","symbol")
saveRDS(de_results, "Acaca_DE_results_seurat.rds")
#de_results<-readRDS("Acaca_DE_results_seurat.rds")

# 定义通路分析函数
lfc_cutoff = 0.25 #
p_cutoff = 0.05
  # 提取特定亚群的差异基因
  cluster_data <- de_results
  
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
  pathway_results <- list(
    
    up_genes = up_genes,
    down_genes = down_genes,
    kegg = list(up = kegg_up, down = kegg_down),
    go = list(up = go_up, down = go_down),
    reactome = list(up = reactome_up, down = reactome_down),
    hallmark = list(up = hallmark_up, down = hallmark_down)
  )

# 通路分析
pathway_results <- perform_pathway_analysis(de_results)

mouse_genes <- c(
  "Bcl6", "Batf", "Irf4", "Prdm1", "Foxo1", "Klf2", "Bach2", "Tbx21",
  "Stat5", "Atf3", "Id2", "Foxp1", "Ctla4", "Il2", "Il7", "Stat3", "Stat1",
  "Tcf7", "Lef1", "Tox2", "Ascl2", "Cxcr5", "Icos", "Pdcd1", "Cd40lg",
  "Sh2d1a", "Btla", "Cd226", "Tigit", "Cd28", "Il6", "Il21", "Il12b",
  "Il1b", "Il23a", "Tgfb1"
)

plot_volcano <- function(de_df, p_cutoff = 0.05, lfc_cutoff = 0.25, genes_to_label = NULL) {
  # 添加显著性标记
  de_df <- de_df %>%
    mutate(
      significant = case_when(
        padj < p_cutoff & log2FoldChange > lfc_cutoff ~ "Up",
        padj < p_cutoff & log2FoldChange < -lfc_cutoff ~ "Down",
        TRUE ~ "Not sig"
      )
    )
  # 确定需要标注的基因数据框
  if (!is.null(genes_to_label)) {
    # 只保留存在于 de_df 中的基因
    label_data <- de_df %>% filter(symbol %in% genes_to_label)
  } else {
    # 原逻辑：选 top10 上下调
    top_up <- de_df %>%
      filter(significant == "Up") %>%
      arrange(padj) %>%
      head(10)
    top_down <- de_df %>%
      filter(significant == "Down") %>%
      arrange(padj) %>%
      head(10)
    label_data <- bind_rows(top_up, top_down)
  }
  # 绘图
  p <- ggplot(de_df, aes(x = log2FoldChange, y = -log10(padj), color = significant)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = c("Down" = "navyblue", "Not sig" = "gray", "Up" = "firebrick")) +
    #geom_label(aes(label=symbol),label_data,alpha=0,nudge_y = 3)+
    ggrepel::geom_label_repel(data = label_data, 
                    aes(label = symbol), 
                    size = 5, fontface = "italic",
                    max.overlaps = 20,
                    show.legend = FALSE) +   # 避免图例出现文字标签
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed") +
    geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed") +
    labs(title = "Acaca DEGs (AcKO vs Ctrl)",
         x = "Log2 Fold Change (AcKO/Ctrl)", 
         y = "-Log10 adjusted p-value") +
    theme_minimal() +
    xlim(-2,2)+
    ylim(0,100)+
    theme(legend.position = "bottom",title = element_text(size = 20),legend.text = element_text(size = 16),
          axis.title = element_text(size = 18),axis.text = element_text(size = 14))
  return(p)
}
  p<-plot_volcano(de_results,genes_to_label = mouse_genes)
  p
  ggsave(paste0("A.sc_volcano_label_(",lfc_cutoff,").pdf"), p, width = 8, height = 6)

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


  res <- pathway_results
  
  # KEGG通路
  p1 <- plot_enrichment(res$kegg$up, "AcKO Up - KEGG")
  p2 <- plot_enrichment(res$kegg$down, "AcKO Down - KEGG")
  
  # GO分析
  p3 <- plot_enrichment(res$go$up, "AcKO Up - GO BP")
  p4 <- plot_enrichment(res$go$down, "AcKO Down - GO BP")
  
  # Reactome
  p5 <- plot_enrichment(res$reactome$up,"AcKO Up - Reactome")
  p6 <- plot_enrichment(res$reactome$down, "AcKO Down - Reactome")
  
  # Hallmark
  p7 <- plot_enrichment(res$hallmark$up,"AcKO Up - Hallmark")
  p8 <- plot_enrichment(res$hallmark$down, "AcKO Down - Hallmark")
  
  # 组合并保存图形
  all_plots <- list(p1, p2, p3, p4, p5, p6, p7, p8)
  all_plots <- all_plots[!sapply(all_plots, is.null)]
  
  pdf(paste0("A.sc_pathway_.pdf"), width = 10, height = 6)
  for (p in all_plots) {
    print(p)
  }
  dev.off()



# 保存所有结果
#saveRDS(de_results, "Tfh_DE_results(dim12res0.3).rds")
saveRDS(pathway_results, "Acaca_pathway_results.rds")

# 保存表格结果
write.csv(de_results, "Acaca_DE_results.csv", row.names = FALSE)
#de_results<-read.csv("Acaca_DE_results.csv")

# 保存每个亚群的通路结果
#install.packages("openxlsx")
library(openxlsx)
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
  saveWorkbook(wb, file = paste0("Acaca_Pathway_Results_.xlsx"), overwrite = TRUE)


#GSEA
# 加载
library(clusterProfiler)
library(msigdbr)
library(enrichplot)
library(ggplot2)
library(dplyr)
library(tidyr)
library(fgsea)

  entrez <- bitr(de_results$symbol, fromType = "SYMBOL", toType = "ENTREZID", 
                    OrgDb = "org.Mm.eg.db")
  entrez<-merge(entrez,de_results,by.x="SYMBOL",by.y="symbol")
  genelist<-entrez$log2FoldChange
  names(genelist)<-entrez$ENTREZID
  genelist<-sort(genelist,decreasing = T)
  
   
Tfh_up<-c('Scd2','Smpdl3a','Spata13','Ipmk','Dhrs3','Arl5c','BC018473','Rab37','Nt5e','Tmco6','Cpt1a','Evi2a','Jakmip1','Sash3','Aldoc','Slc4a8','Rnaset2a','Slc9a9','Tspan32','AI467606','Nsmaf','Inpp5k','Dock6','Neil1','Frmd8','Serinc5','AB124611','Dhrs1','Hmha1','Ypel3','Asap1','Mxd4','Zfp831','Sec14l1','Mapk3','Slc28a2','Dck','Dnase1l3','Plcb4','D330028D13Rik','Rassf2','Arhgap4','Man2a1','D18Ertd653e','Cd19','Gm14085','Gtf2i','Gpx4','Ces2','Ica1l','Ly96','Stard10','Mir15a','Rabgap1l','Slc12a6','Nipal3','Kif21b','Tbc1d10c','Cd99l2','Ctdsp2','Ehd3','1500035H01Rik','Ddit4','Popdc2','Rnf125','Gng2','Hmox1','Fut8','Sh2d1a','Ctps2','Nav2','Orai2','Sccpdh','F830223B06Rik','Zfp169','Itfg3','Slc43a2','Abhd4','Slc26a11','Tcf7','Pou6f1','Sgsh','Cited2','Wdr45','Wdfy2','Hpcal1','Klhl4','Slc25a24','Cabc1','Ccdc28a','Fam20a','Tox2','Rpa1','Dennd4c','Tnfrsf26','S1pr1','S100a11','Snx14','Ngly1','Tcp11l2','Pde3b','Ulk1','Akna','Hpgds','Fbxl20','Nfkbil2','Fam78a','Hip1r','St8sia1','Fam46c','Fbxo32','Gpr155','Pcmtd2','Impa2','Klhl24','Carf','Matk','Cdc25b','Dnase2a','Plcl1','Tnfrsf23','Gm12474','Scd1','Endod1','Pqlc3','Ntrk3','Snx30','Fam63b','Slc22a15','Sec22c','Ptrh1','Themis','Clec2i','Cd79a','Appl2','A630023P12Rik','Hacl1','Slc25a45','Gm10673','Art2a','Susd3','Prrt2','Idh1','Entpd5','Sepp1','Ankrd12','Acp5','Fam101b','Kif3a','B4galnt4','BC017612','1110018J18Rik','Snx32','Ssh2','Fuca2','H2afv','Coro2b','Ralgps1','Ms4a1','Timp2','Tubb2b','Ptpn13','Cxcr5','Slc9a7','Trerf1','Gpcpd1','Hsdl1','Unkl','Dennd2d','Klrb1c','Lpar6','Lipa','Pecam1','Wdr67','Lpin1','Ccdc126','Nfia','Myo1f','Spock2','Cdkn1b','Rras','D730005E14Rik','Emb','Cxcr4','Zfyve28','Pank1','Prr13','Nsg2','Apobec3','Haus4','Hbp1','Tmem194b','Fbxl8','Syt11','Ldlrap1','Vdr','Klf3','Cep97','Tigit','Padi4','H1f0','Nlrc4','Ispd','Ccng2','Olfr60','Ascl2','Uevld','Lpxn','Pear1','Prex1','Ebf1','Pde2a','Tsg101','Mir16‐1','Sostdc1','Tubb2a','Insr','Cd22','Pitpnm1','Vsig10','Celf2','Cstad','Rnf32','Crot','Bcl6','Slc35d2','Cd9','F2rl1','Olfr46','Tmc3','Arhgap26','Gm10483','Tmem71','Cebpa','Hexb','Slamf6','Tmem2','Mtap1b','Neurl3','2410066E13Rik','St6galnac1','Pde7a','Cd79b','D130040H23Rik','Ston2','Slc39a4','Abcc3','Vamp1','4932425I24Rik','Rnf144a','Acpp','A930002I21Rik','Ncapd2','Cdkn2c','Casp1','Atp1a3','Kif22','Ifnz','Fcer2a','Lyz2','Speer4d','Cenpa','Gm7735','Stmn1','Olfr1333','Ssty1','Vmn1r213','Gm2173','Speer4e','Arhgap19','Ccnb2','Ect2','Nusap1','Olfr1381','Vmn1r196','4930408F14Rik','Mki67','9430053O09Rik','LOC100041992','Aspm','Cdkn3','Vmn1r191','Vmn2r34','LOC665346','Dleu2','LOC100039753','Sgol2','C79407','Mir680‐2','LOC665746','Vmn2r51','LOC100042196','Vmn1r101','Vmn1r132','LOC434960','Gm10679','Snord116','Gm3994','Ssty2','MGC107098','Speer8‐ps1','1700024B05Rik','Kif2c','LOC382133','Gm7609','Trdn','Ccnb1','Gm3079','Snord115','4930467E23Rik','Vmn1r‐ps79','Vmn1r100')  
Tfh_down<-c('Iltifb','Csf2','Mpzl2','Actg2','F2rl2','Ccl20','Plscr1','Furin','Tnip3','Il22','Pdzk1ip1','Zbtb32','Il17f','Ccl1','Atp1b1','Cpd','Ifng','Ifih1','Serpina3f','Il3','Agpat4','2610318N02Rik','Eif2ak2','Il10','Ahr','Il17a','BC023105','Cd160','Cd180','Myo1e','Cybrd1','Itgae','Havcr2','Plek','Nkg7','Slc15a3','Mx2','Entpd1','Glipr2','Ifitm3','Cobll1','Ell2','Prdm1','Il2','Areg','Ccl3','Gm1966','Gbp3','Fscn1','Gapt','Penk','Rln3','Il13','Anxa3','Nek6','Gria3','Serpinb9b','Gbp5','Dnajb4','Ttc28','Pira1','Capg','Il12rb1','Amica1','Ccr5','Gbp1','Havcr1','Rnf130','Oas3','Gzmb','AI451617','Nrp2','Slc16a6','Mrpl47','Arhgap20','Gm6545','Dll4','Sik1','Cxcl10','Alox5ap','Lair1','Tnfrsf9','Kynu','Xaf1','Gem','Dclk2','Irgm2','Cysltr2','Ccr4','Irgm1','P2ry14','Mir27b','Zbp1','Parp14','Wars','Gbp4','Gbp2','9330175E14Rik','Gm12250','Ccr2','Lilrb4','Il4i1','Gm5574','Neb','Ctsh','Serpinb6b','Apol7c','Car13','Il2ra','Tnfsf10','Rnf19b','Bcl2l1','Gp49a','Lgals3bp','Zc3h12c','Isg20','Pgm3','Sirpa','Utf1','Gbp8','Dhx58','F630111L10Rik','Trim25','Snord58b','Dusp4','Sdf2l1','Foxp3','Tspan6','Mpa2l','Gm4759','Prelid2','Il7r','Ccr8','Klra17','Clcn5','Ccdc109b','Anxa6','Chst2','Map3k8','Zbtb10','Pml','Rbpj','Phlda1','Iigp1','Ifi47','Tmem109','Fmnl2','Ifit3','Tbx21','Lta','Gm12185','Tbc1d8','Fnbp1l','Frrs1','Gpr65','Cd8a','Bcat1','Exosc2','Creld2','Sidt1','Cybb','Tgtp1','Nudt19','Itgb8','Rtp4','Tnf','Rcc1','Mak16','Cinp','Il1rl1','Ptger4','Gm4951','Plk2','Nckap1','F2r','Gimap5','Ifit1','Gbp6','Hopx','Mctp2','Qser1','Gramd1b','I830077J02Rik','Magi3','E430029J22Rik','Dennd5a','Mrpl20','Fabp5','Snora26','Tnfaip2','Cdca7','Il12rb2','Prkd3','Pltp','Gimap7','Tfrc','Gm6907','Ak2','Sult2b1','Lgals9','Abcg3','Pold2','Coro2a','Irf1','Rgs1','Pdcd1lg2','Pole2','Eef1d','Mecr','Timm10','Snora16a','Trim13','Snord38a','Crtam','Nampt','Prep','Hdgfrp3','Slc14a1','Ly86','Gadd45g','Irf7','Cish','Frmd4b','Serpinb9','Obfc2a','Gata3','Gar1','Noc4l','Cd209a','Nop16','Amigo2','Ipo7','Nfix','1600012F09Rik','Alcam','Ppif','Wdr3','Lifr','Thop1','Phlpp1','Cnksr3','Plk3','D16Ertd472e','Pros1','Chchd4','Fosl1','Gmppb','Mett10d','Chst15','Clic4','Xbp1','Txnrd3','Slc2a1','Mki67ip','Csf2rb','Dus4l','Ccdc115','Fastkd2','Socs2','Rpf2','Itm2a','Ifi35','2610028A01Rik','Mir155','2610024G14Rik','Slfn8','1810029B16Rik','Lif','Tmem97','Adsl','Slco4a1','Ada','Larp1','Nufip1','Hspd1','Kbtbd8','Eif2b3','Ppa1','Brix1','Snora41','Hk2','Ly6d','Timm17a','Prpf31','Ccnd2','Slamf7','Hpdl','Pno1','Cd80','Pdss1','Parp12','Slc5a6','Plaur','Utp14a','Ifi44','Cacybp','Wdr55','Egr3','Znrf3','4930572J05Rik','Rnf213','Rars','Tnfrsf10b','Rragd','Impdh2','Nme1','Gcsh','Rrp1b','Gas5','Rsl1d1','Rpp40','Socs1','Siglech','Eif1a','Gtpbp4','Hectd2','Slc35f2','Znhit6','H2‐T24','Cd274','Tnfrsf18','Tars','Pdia6','Shmt1','Hars','Kars','Pa2g4','Nol10','Dctd','1700001P01Rik','Impdh1','Zfp593','Jun',
            'Snord49a','Nolc1','Hivep3','Cdkn1a','Il4ra','Ltv1','Boll','Btg3','Srfbp1','Cd209d','Nup43','Slc39a10','Gm16516','Snord37','Nr4a3','Fam82a2','Slc30a4','Pop1','Igk‐V28','Myc','Suv39h2','Gfod1','Mtap','Lynx1','Cd86','Igfbp4','St3gal4','Dkc1','EG634650','Smyd5','11-Sep','Rpp38','Urb2','Ncs1','Myadm','Bhlhe40','Snord14e','Ddx27','Gvin1','Srm','Hsp90b1','Med7','Bcl2','Slc29a3','Scin','Agpat5','Kcnk6','Igj','Car12','Ebna1bp2','Fam136a','Eef1e1','A630091E08Rik','Snord96a','Gpr68','Mfsd2a','Swap70','Tomm5','Nip7','Snora20','Snord14a','Ubash3b','Polr1e','Ptpla','Oas2','Tcrg‐V3','Mphosph10','Tsr2','Ppan','Gpr18','Dip2c','Polr2l','Snord1c','Spred1','Rangrf','Pld4','Irf8','Magohb','Airn','Dnajc11','Cycs','Tcf4','Iars','Psmg4','Osm','Ccl22','Snora75','Eprs','Tomm40','Ddx56','Rnase6','Rrs1','Snora23','Rnmtl1','Pus7l','Mrps28','Cct6a','Cd226','Snord22','Uck2','Dimt1','BC049807','Pus3','Slc35d1','Snord16a','Lyar','Tyrobp','Gnl3','Snhg1','Dis3','Zfp828','Ints2','Yars2','Shq1','Top1mt','Hyou1','Litaf','Dennd4a','Ppat','Utp15','Mir19b‐1','Uap1','Ttc27','Cacnb3','Nop58','Taf1d','Npas2','Prps1','Lap3','Abcb1b','Mogs','Insl6','Ipo11','Cnn3','Rrp12','Lrpprc','Rbm19','D19Bwg1357e','Aen','Zdhhc13','Nop56','Rrp15','Rnu73b','E030037K03Rik','Plxdc2','Mettl2','Nudc','Wdr43','Rasgef1b','Ece2','Ftsjd1','Nr4a1','2310001A20Rik','Hspe1','Gm4955','Crabp2','Nus1','Esf1','Slc7a5','Ccdc86','Timm8a1','Kmo','Tmem64','Aatf','St6galnac4','Fam98a','2410016O06Rik','Mir18','Nhp2','4930524L23Rik','Ruvbl2','Ppid','Car2','Tbrg4','Mettl1','Ctps','Wdr74','Usp18','Tsr1','Erap1','Mreg','Timm9','Snora70','Aimp2','Smyd2','Gsto1','Tagap','Nomo1','Nop2','Cad','Krr1','Shmt2','Mafk','Ddx18','Gart','Zmynd19','Mybbp1a','Igk','Mrto4','Ankrd49','Elac2','Ccdc137','Pdcd11','Heatr3','Gdap10','Mtrr','Dot1l','Sssca1','Polr1b','Hspa9','Ncf1','Gnl2','Utp18','Wdr36','C1qbp','Heatr1','Cirh1a','Ube2l6','Bysl','Myo19','Nol6','Rrp9','Sema4a','Rara','Ddx21','Otud6b','Mthfd1','Sdad1','Myo10','Ipo5','E2f5','2010204K13Rik','Dnajc27','Brp16','Dnahc12','Gfi1','Cetn4','Stap1','Mxd1','Errfi1','Cct8','Nol11','Ccr9','Trmt11','Neto2','Casp6','Mettl13','Tnfrsf21','Ppp1r15a','Wdr75','Pwp2','Cxcl9','Prmt7','Snord14d','Cd40','Xcl1','Fam185a','Dnahc7b','Pus7','Dusp6','Rpl12','Naa25','Aoc2','Mrpl17','Rcl1','Ets2','Extl3','Slc25a33','Il4','Nat10','Ifi205','Grwd1','Fosb','Trmt61a','Fbl','Noc3l','Pfas','Utp20','Polr3e','Mrps18b','Ftsj3','Adarb1','Pecr','Ubtd2','Prrg4','Slc19a1','Tbl3','Urb1','Wdr5','Fasl','Slamf1','Cdkl5','BC016423','Umps','Snord52','Ms4a4c','Nsun2','Hsph1','1300001I01Rik','Mthfd1l','Nrn1','Ifrd2','Atad3a','Pes1','Tes','Ier2','Ddx60','Camkk2','Prmt1','Pprc1','Eomes','Naf1','Polr3d','Aim1','Gemin5','Wdr18','Adpgk','Mgat4a','Dapl1','Usp36','Polr1a','Pitrm1','Rnu73a','Ddx31','Plac8','Ndufaf4','Homer1','Gemin4','Taf4b','Sema7a','Nfkbid','Bach2','Notch2','Irf4','Gpatch4',
            '9430008C03Rik','Qtrtd1','Slc16a1','Syp','Rcn1','Snord53','Trib1','Akr1c18','Chsy1','Lrrc32','Klf9','Tlr7','Rps12','Fcer1g','Dohh','Akap1','Fosl2','Slc25a32','Slc7a1','Wls','Chd7','Fntb','Fkbp4','Thumpd1','Ikzf4','Snora7a','Samd9l','2410002F23Rik','Slc39a14','Mir92‐1','Klrg1','Pwp1','Bop1','Gm10661','Mdn1','Arl5b','Il15ra','Atp8b4','Nr4a2','Snora21','Smad7','Spin4','Slc35a4','Rhoq','Npas4','Snora3','Mir20a','4732471D19Rik','Set','Mir363','Tpst1','Atf3','Foxred2','1110032F04Rik','1810032O08Rik','Plcxd2','Dnajc15','Surf2','Ccl17','Spata5','Ube2cbp','Trmt1','Mbnl3','Mir19a','Adamts6','Itgb3','Oasl2','Cd24a','Zdhhc23','Dhx33','Dusp5','Yrdc','Ipo4','Nob1','Itih5','Nkrf','Bag5','Traf6','Csrnp1','Kdm6b','Snord68','Mirhg1','Glt25d1','Gm129','Dph2','Grasp','Ydjc','Csf2rb2','Setd6','Maff','BC094916','Fam46a','Snora31','Cd7','Snord95','Treml2','2310016C08Rik','Bst2','Per2','Pusl1','Polr2h','Lrrc33','Fos','Wdr46','Mmp25','Ctsw','Slc29a1','Nop14','Tuba4a','Nsun5','Arrdc4','Bmyc','Gng12','Kpna1','Snora65','Ptgs2','Hspbp1','Rpl23a','Spry1','Snora69','AI607873','Dusp2','Mpeg1','Npm3','Fam132a','Ly6c2','Ecm1','Sh3bp2','Pdxp','Pla2g12a','Cd69','Ly6c1','Tmem41a','Dgat2','Npm3‐ps1','Mir17','Gpd2','Nle1','Masp2','Ddx51','Tex2','Ccl5','Gpr83','Lhfp','Abhd11','Lad1','Phb','Nefh','2210010C17Rik')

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
               seed = 567)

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
