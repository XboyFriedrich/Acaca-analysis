#导入
#pip install scvelo
#pip install --upgrade loompy
#pip install umap-learn
import matplotlib.pyplot as plt
import scvelo as scv
import scanpy as sc
#import anndata
import pandas as pd
import numpy as np
import os
#import umap


#设置绘图风格
sc.set_figure_params(dpi=100,frameon=False)
sc.settings.verbosity = 3 #显示详细日志
os.chdir("D:/Acaca")

# 1读取你的 loom 文件
#读取数据
adata_AcKO = sc.read("E:/Acaca-scRNAseq/data/loom/25080667_AcKO/AcKO.loom", cache=True)
adata_Ctrl = sc.read("E:/Acaca-scRNAseq/data/loom/25080667_Ctrl/Ctrl.loom", cache=True)

# 使用Scanpy内置函数处理重复基因名
adata_AcKO.var_names_make_unique()  # 为重复基因添加后缀
adata_Ctrl.var_names_make_unique()
#合并
# 找出共同基因
common_genes = adata_AcKO.var_names.intersection(adata_Ctrl.var_names)
#print(f"共同基因数: {len(common_genes)}")

# 过滤出共同基因
adata_AcKO_common = adata_AcKO[:, common_genes].copy()
adata_Ctrl_common = adata_Ctrl[:, common_genes].copy()

# 合并
Acaca = adata_AcKO_common.concatenate(adata_Ctrl_common, 
                                     batch_key='batch', 
                                     batch_categories=['AcKO', 'Ctrl'],
                                     join='inner')  # 确保只保留共同基因
#loompy.create("Acaca_py01.loom", Acaca)
#Acaca = sc.read("Acaca_py01.loom", sparse=True)


print(f"合并后: {Acaca.n_obs} cells, {Acaca.n_vars} genes") #合并后: 27714 cells, 32285 genes

#print(adata)
print(Acaca.obs)
# barcode名字去重后缀x，与seurat导出的barcode名称一致
Acaca.obs = Acaca.obs.rename(index = lambda x: x.replace('x-Ctrl', '').replace('x-AcKO', '').replace('AcKO:','1_').replace('Ctrl:','2_'))
Acaca.obs.head()

del adata_AcKO, adata_AcKO_common, adata_Ctrl, adata_Ctrl_common

adata=sc.read_h5ad("Acaca_14.h5ad")
# 对细胞文件和RNA剪切速率文件取交集，保留关注的细胞类型
Acaca_merge = Acaca[np.isin(Acaca.obs.index, adata.obs.index)]
Acaca_merge.obs.head()
Acaca_merge.obs

Acaca_merge.obs = pd.concat([adata.obs,Acaca_merge.obs],axis=1)
print(Acaca_merge)

# 构建umap坐标, cluster, celltype信息数据框
Acaca_merge_index = pd.DataFrame(Acaca_merge.obs.index)
Acaca_merge_index = Acaca_merge_index.rename(columns = {0:'Cell ID'})

# save model to file
Acaca_merge.write('Acaca_celltype_dynamicModel.h5ad', compression = 'gzip')
del Acaca, common_genes, adata
# read h5ad file
#Acaca_merge= sc.read('Acaca_celltype_dynamicModel.h5ad')

# 检查obs列名（Seurat导出的UMAP坐标通常在这里）
print(Acaca_merge.obs.columns)  # 查找UMAP_1和UMAP_2

# 如果UMAP坐标在obs中，提取到obsm中（scVelo标准格式）
if "UMAP_1" in Acaca_merge.obs and "UMAP_2" in Acaca_merge.obs:
    Acaca_merge.obsm["X_umap"] = Acaca_merge.obs[["UMAP_1", "UMAP_2"]].values

# 使用Scanpy绘制UMAP（按Seurat的聚类或分组着色）
sc.settings.set_figure_params(figsize=(12, 6), dpi=100)
sc.pl.umap(
    Acaca_merge,
    color="cell_type",          # 替换为你的分组列名（如cell_type）
    frameon=False,            # 去除边框
    #legend_loc="right margin", # 图例位置调整
    legend_fontsize=10,       # 图例字体大小
    size=30,                  # 点的大小
    #figsize=(12, 6),
    title="UMAP from Seurat"
    #edgesize=0.1              # 避免点重叠
)
plt.tight_layout()  # 自动调整子图间距
plt.show()

# 2预处理
# Running RNA Velocity
scv.pp.filter_and_normalize(Acaca_merge,min_shared_counts=30, n_top_genes=2000)
scv.pp.moments(Acaca_merge, n_pcs=30, n_neighbors=30)
scv.tl.velocity(Acaca_merge, mode = "stochastic")
scv.tl.velocity_graph(Acaca_merge)

scv.pl.velocity_embedding(Acaca_merge, basis='X_umap', arrow_size=5)
ident_colours = [
    '#00FF55','#FF8000','#5500FF','#FF0000','#AAFF00','#FFAA00','#00FFFF','#D4FF00','#FFD500','#2BFF00',  # 深青绿
    '#00FF00','#FF5500','#80FF00','#AA00FF','#FFFF00','#00FFAA','#FF2B00','#55FF00'   # 青绿
]
scv.pl.velocity_embedding_stream(Acaca_merge, basis='X_umap',color = "cell_type", palette = ident_colours)
scv.pl.velocity_embedding_stream(Acaca_merge, basis='X_umap',color = "cell_type", palette = ident_colours, size = 20,alpha =0.8)
scv.pl.velocity_embedding_stream(Acaca_merge, basis='X_umap',color = "cell_type", palette = ident_colours, size = 20,alpha =0.8, save="UMAP_stream.png", figsize=(7,5), legend_fontsize = 9, show=False, title='')
scv.pl.velocity_embedding_stream(Acaca_merge, basis='X_umap',color = "cell_type", palette = ident_colours, size = 20,alpha =0.8, save="UMAP_stream.pdf", figsize=(7,5), legend_fontsize = 9, show=False, title='')

scv.pl.velocity_embedding(Acaca_merge, basis='umap', frameon=False, save='embedding.pdf')
scv.pl.velocity_embedding_grid(Acaca_merge, basis='umap', color='big_clu', legend_loc='right margin',  # 图例位置
                               save='embedding_grid_bigclu.pdf', title='RNA velocity', scale=0.25)
scv.pl.velocity_embedding_grid(Acaca_merge, basis='umap', color='cell_type', legend_loc='right margin',  # 图例位置
                               save='embedding_grid.pdf', title='RNA velocity', scale=0.25,palette = ident_colours)
scv.pl.velocity_embedding_stream(Acaca_merge, basis='umap', color=['cell_type', 'group'], save='embedding_stream.pdf', title='')

Acaca_merge.write('Acaca_RNA_velocity_02.h5ad', compression = 'gzip')
#Acaca_merge= sc.read('Acaca_RNA_velocity_02.h5ad')



#Tfh
# 假设Acaca是包含UMAP和big_clu的Anndata对象
# 提取Tfh细胞（假设Tfh在big_clu中的标注为1）
adata_Tfh=sc.read_h5ad("Tfh_04.h5ad")
Acaca_merge_Tfh= sc.read('Acaca_celltype_dynamicModel.h5ad')
Acaca_merge_Tfh.obs.head()
tfh_mask = Acaca_merge_Tfh.obs['big_clu'] == 1
Acaca_merge_Tfh = Acaca_merge_Tfh[tfh_mask].copy()  # 创建子集副本
Acaca_merge_Tfh.obs.drop(['UMAP_1','UMAP_2'], axis=1, inplace=True)
Acaca_merge_Tfh.obs.columns

# 找出两个DataFrame的重复列名
duplicate_cols = set(adata_Tfh.obs.columns) & set(Acaca_merge_Tfh.obs.columns)
# 从其中一个DataFrame中去除重复列（例如保留Acaca_merge_Tfh的列）
adata_Tfh_obs_filtered = adata_Tfh.obs.drop(columns=duplicate_cols)

# 合并非重复列
Acaca_merge_Tfh.obs = pd.concat([adata_Tfh_obs_filtered, Acaca_merge_Tfh.obs], axis=1)
print(Acaca_merge_Tfh.obs.columns)

# 构建umap坐标, cluster, celltype信息数据框
Acaca_merge_Tfh_index = pd.DataFrame(Acaca_merge_Tfh.obs.index)
Acaca_merge_Tfh_index = Acaca_merge_Tfh_index.rename(columns = {0:'Cell ID'})

# 定义映射关系
tfh_clu_mapping = {
    0: "c21_Tfh_Ccr7",
    1: "c22_Tfh_Izumo1r",
    2: "c23_Tfh_Cd69"
}
# 应用映射
Acaca_merge_Tfh.obs['Tfh_clu'] = Acaca_merge_Tfh.obs['Tfh_clu'].map(tfh_clu_mapping)

# 定义映射关系
dim12_mapping = {
    0: "c21_pre-Tfh_Ccr7",
    1: "c22_pre-Tfh_Tbx21",
    2: "c23_classical-Tfh_Izumo1r",
    3: "c24_classical-Tfh_Tnfrsf4",
    4: "c25_effector-Tfh_Cd69"
}
# 应用映射
Acaca_merge_Tfh.obs['Tfh_clu_dim12res0.4'] = Acaca_merge_Tfh.obs['Tfh_clu_dim12res0.4'].map(dim12_mapping)

# save model to file
Acaca_merge_Tfh.write('Tfh_celltype_dynamicModel.h5ad', compression = 'gzip')
#del Acaca, common_genes, adata
# read h5ad file
#Acaca_merge_Tfh= sc.read('Tfh_celltype_dynamicModel.h5ad')

# 检查obs列名（Seurat导出的UMAP坐标通常在这里）
print(Acaca_merge_Tfh.obs.columns)  # 查找UMAP_1和UMAP_2

# 如果UMAP坐标在obs中，提取到obsm中（scVelo标准格式）
if "UMAP_31" in Acaca_merge_Tfh.obs and "UMAP_32" in Acaca_merge_Tfh.obs:
    Acaca_merge_Tfh.obsm["X_umap"] = Acaca_merge_Tfh.obs[["UMAP_31", "UMAP_32"]].values

# 使用Scanpy绘制UMAP（按Seurat的聚类或分组着色）
sc.settings.set_figure_params(figsize=(12, 6), dpi=100)
sc.pl.umap(
    Acaca_merge_Tfh,
    color="Tfh_clu_dim12res0.4",          # 替换为你的分组列名（如cell_type）
    frameon=False,            # 去除边框
    #legend_loc="right margin", # 图例位置调整
    legend_fontsize=10,       # 图例字体大小
    size=30,                  # 点的大小
    #figsize=(12, 6),
    title="UMAP from Seurat"
    #edgesize=0.1              # 避免点重叠
)
plt.tight_layout()  # 自动调整子图间距
plt.show()

# 2预处理
# Running RNA Velocity
scv.pl.proportions(Acaca_merge_Tfh, groupby='Tfh_clu_dim12res0.4')
scv.pp.filter_and_normalize(Acaca_merge_Tfh,min_shared_counts=30, n_top_genes=2000)
scv.pp.moments(Acaca_merge_Tfh, n_pcs=30, n_neighbors=30)
scv.tl.velocity(Acaca_merge_Tfh, mode = "stochastic")
scv.tl.velocity_graph(Acaca_merge_Tfh)

scv.pl.velocity_embedding(Acaca_merge_Tfh, basis='X_umap', arrow_size=5)
ident_colours = ["#F8766D", "#A3A500", "#00BF7D", "#00B0F6", "#E76BF3"]

scv.pl.velocity_embedding_stream(Acaca_merge_Tfh, basis='X_umap',color = "Tfh_clu_dim12res0.4", palette = ident_colours)
scv.pl.velocity_embedding_stream(Acaca_merge_Tfh, basis='X_umap',color = "Tfh_clu_dim12res0.4", palette = ident_colours, size = 20,alpha =0.8)
#scv.pl.velocity_embedding_stream(Acaca_merge_Tfh, basis='X_umap',color = "cell_type", palette = ident_colours, size = 20,alpha =0.8, save="UMAP_stream.png", figsize=(7,5), legend_fontsize = 9, show=False, title='')
#scv.pl.velocity_embedding_stream(Acaca_merge_Tfh, basis='X_umap',color = "cell_type", palette = ident_colours, size = 20,alpha =0.8, save="UMAP_stream.pdf", figsize=(7,5), legend_fontsize = 9, show=False, title='')

sc.settings.set_figure_params(figsize=(6, 5), dpi=100)
scv.pl.velocity_embedding(Acaca_merge_Tfh, basis='umap', frameon=False, save='Tfh_embedding.pdf')
scv.pl.velocity_embedding_grid(Acaca_merge_Tfh, basis='umap', color='Tfh_clu_dim12res0.4', legend_loc='right margin',  # 图例位置
                               save='Tfh_embedding_grid_dim12res0.4.pdf', title='RNA velocity', scale=0.25)
scv.pl.velocity_embedding_grid(Acaca_merge_Tfh, basis='umap', color='Tfh_clu', legend_loc='right margin',  # 图例位置
                               save='Tfh_embedding_grid.pdf', title='RNA velocity', scale=0.25,palette = ident_colours)
scv.pl.velocity_embedding_stream(Acaca_merge_Tfh, basis='umap', color=["Tfh_clu",'Tfh_clu_dim12res0.4', 'group'], save='Tfh_embedding_stream.pdf', title='')

Acaca_merge_Tfh.write('Tfh_RNA_velocity_02.h5ad', compression = 'gzip')
#Acaca_merge_Tfh= sc.read('Tfha_RNA_velocity_02.h5ad')

# plot velocity of a selected gene
scv.pl.velocity(Acaca_merge_Tfh, var_names=['Hif1a'], color='Tfh_clu_dim12res0.4')

scv.tl.rank_velocity_genes(Acaca_merge_Tfh, groupby='Tfh_clu', min_corr=.3)
# 直接从 uns 中获取 rank_velocity_genes 的名字
velocity_genes_df = pd.DataFrame(Acaca_merge_Tfh.uns['rank_velocity_genes']['names'])
velocity_genes_df.to_csv('Tfh_velocity_genes.csv', index=False)

# 定义通用绘图参数
kwargs = dict(
    frameon=False,
    size=10,
    linewidth=1.5,
    legend_loc='right margin',
    color='Tfh_clu',  # 假设 Tfh_clu 是分群列
    alpha=0.8
)

# 提取目标基因列表（确保是 list 类型）
genes_c21 = velocity_genes_df['c21_Tfh_Ccr7'].tolist()[:5]  # 前5个基因
genes_c22 = velocity_genes_df['c22_Tfh_Izumo1r'].tolist()[:5]

# 绘制 c21_Tfh_Ccr7 的基因
for gene in genes_c21:
    scv.pl.scatter(
        Acaca_merge_Tfh,
        gene,
        ylabel=f'c21_Tfh_Ccr7: {gene}',
        add_outline='c21_Tfh_Ccr7',  # 仅轮廓化 c21
        **kwargs
    )
    plt.show()

# 绘制 c22_Tfh_Izumo1r 的基因
for gene in genes_c22:
    scv.pl.scatter(
        Acaca_merge_Tfh,
        gene,
        ylabel=f'c22_Tfh_Izumo1r: {gene}',
        add_outline='c22_Tfh_Izumo1r',  # 仅轮廓化 c22
        **kwargs
    )
    plt.show()