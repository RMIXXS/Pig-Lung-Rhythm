####################PAGA&marker
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import scanpy.external as sce
import os
import operator
import time
import re
from collections import Counter,OrderedDict
import sys

sc.settings.verbosity = 3 ##输出日志的详细程度
sc.logging.print_header() ##日志标题
sc.settings.set_figure_params(dpi=300, facecolor='white') ##图片参数
os.environ["HDF5_USE_FILE_LOCKING"] = 'FALSE'
##########
file_path = "./"
each_re_dir = file_path + "/louvain/"

results_file = file_path + '/scrna.h5ad' ##设置结果文件保存路径
idtogene_file = 'pig.human.ortholog.113.one2one.txt'


my_colormap = LinearSegmentedColormap.from_list("", ["#BAB8BC", "#0000FF"])
#my_colormap = LinearSegmentedColormap.from_list("", ["#ACC7E7", "#CF383D"])

########PAGA
scrna = sc.read_h5ad(results_file)

sc.pp.neighbors(scrna, n_neighbors=40, n_pcs=25, use_rep='X_pca_harmony')
sc.tl.paga(scrna, groups='cell_class')
sc.pl.paga(scrna, color='cell_class',fontsize=4,show=False)
sc.pl.paga_compare(scrna,color='cell_class',legend_fontsize=4,node_size_scale=1.5,edge_width_scale=1,threshold=0.05,show=False)
plt.savefig(each_re_dir + "/Cell_class_PAGA.pdf", dpi=300, bbox_inches='tight')

#######marker
#####映射到人同源的gene名
idtogenename = (
    pd.read_table(idtogene_file, usecols=[0, 3])
      .rename(columns={'Gene stable ID': 'gene_id', 'Human gene name': 'gene_name'})
)
idtogenename['gene_id'] = (
    idtogenename['gene_id'].astype(str).str.strip()
      .str.replace(r'\.\d+$', '', regex=True)
)
idtogenename = (
    idtogenename.sort_values('gene_name', na_position='last')
                .drop_duplicates(subset='gene_id', keep='first')
)
id2name = dict(zip(idtogenename['gene_id'], idtogenename['gene_name']))
raw_adata = scrna.raw.to_adata()
keys = raw_adata.var['gene_ids'].astype(str).str.replace(r'\.\d+$', '', regex=True)
mapped = pd.Series(keys.values).map(id2name)                # RangeIndex，不对齐
mapped = mapped.where(mapped.notna() & (mapped != ''), keys.values)  # NA/空串→回退 gene_id
raw_adata.var['gene_names'] = mapped.to_numpy(dtype=object)  # 位置写入
scrna.raw = raw_adata

gene_list=["ENSSSCG00000001945","ENSSSCG00000025652","ENSSSCG00000010908","ENSSSCG00000017277","ENSSSCG00000002795","ENSSSCG00000008841"]
sc.pl.umap(scrna, color=gene_list, color_map=my_colormap, vmax=5, use_raw=True, show=False)
plt.savefig(each_re_dir + "/Each_Marker/Linage_Marker_Umap.pdf", dpi=300, bbox_inches='tight')

#######Dendrogram
sc.tl.dendrogram(scrna, groupby='cell_class', n_pcs=25, use_rep='X_pca_harmony',linkage_method="average")
sc.pl.dendrogram(scrna, 'cell_class',orientation='left', show=False)
plt.savefig(each_re_dir + "/Cell_class_Dendrogram.pdf", dpi=300, bbox_inches='tight')

ax = plt.gca()
ytxts = ax.get_yticklabels()
ypos = np.array([t.get_position()[1] for t in ytxts])
##计算“枝末端”的 x 坐标
x_min, x_max = ax.get_xlim()
x_leaf = 0.0
eps = 0.01 * (x_max - x_min)
xpos = np.full_like(ypos, x_leaf + eps, dtype=float)

cell_color_map = {
    "AT1":        "#2D5A27",
    "AT2":        "#5ABA62",
    "B_Cell":     "#E69A8D",
    "Ciliated":   "#58B893",
    "Club":       "#8CC08B",
    "Endo_Blo":   "#3C7BC0",
    "Endo_Lym":   "#3C489E",
    "Fibroblast": "#FBB050",
    "Macrophage": "#D55E5E",
    "SMC":        "#98694E",
    "T_Cell":     "#E48B9A",
}

labels = [t.get_text() for t in ax.get_yticklabels()]
point_colors = [cell_color_map.get(lbl, "#666666") for lbl in labels]

## 叠加彩色散点（枝末端处）
ax.scatter(
    xpos, ypos,
    s=100,                 # 点大小可调
    c=point_colors,       # 每个点对应自己的颜色
    edgecolors="white",   # 边框更醒目
    linewidths=0.6,
    zorder=10,
    clip_on=False
)

## 保存
plt.savefig(each_re_dir + "/Cell_class_Dendrogram.pdf", dpi=300, bbox_inches='tight')
plt.close()

###############################scVI correlation
file_path = "./"
scrna_h5ad = file_path + "scrna.h5ad"          # 猪
human_h5ad = file_path + "Public.fetal.human.lung/Assembled10DomainsFiltered.h5ad"           # 人
idtogene_file = 'pig.human.ortholog.113.one2one.txt'
out_rect_csv  = file_path + "Public.fetal.human.lung/corr_rectangular_pig_vs_human.csv"
out_rect_png  = file_path + "Public.fetal.human.lung/corr_rectangular_pig_vs_human.png"
out_symm_png  = file_path + "Public.fetal.human.lung/corr_scanpy_pl_symmetric.png"

import scanpy as sc
import anndata as ad
import pandas as pd
import numpy as np
import scvi
from scipy import sparse
import matplotlib.pyplot as plt
import torch
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

scrna = sc.read_h5ad(scrna_h5ad)
human = sc.read_h5ad(human_h5ad)

merge_map = {
    # Endothelial
    "Vas endothelial":    "Endothelial",
    "Lymph endothelial":  "Endothelial",
    # Epithelial
    "Distal epithelial":  "Epithelial",
    "Proximal epithelial":"Epithelial",
    # Immune（含红/巨核谱系）
    "T & ILC":            "Immune",
    "B":                  "Immune",
    "NK":                 "Immune",
    "Other myeloid":      "Immune",
    "Meg-ery":            "Immune",
    # Mesenchyme
    "Fibroblast":         "Mesenchyme",
    "Mesothelial":        "Mesenchyme",
    "Myofibro & SMC":     "Mesenchyme",
    "Chondrocyte":        "Mesenchyme",
    "PNS":                "Mesenchyme",
}

human.obs["broad_celltype_merge"] = (
    human.obs["broad_celltype"].astype(str).map(merge_map)
)

###标签列
scrna.obs['my_type']  = scrna.obs['cell_class'].astype(str)
human.obs['ref_type'] = human.obs['broad_celltype_merge'].astype(str)
scrna.obs['batch'] = scrna.obs['batch'].astype(str)
human.obs['batch'] = human.obs['batch'].astype(str)

idtogenename = (
    pd.read_table(idtogene_file, usecols=[0, 3])
      .rename(columns={'Gene stable ID': 'gene_id', 'Human gene name': 'gene_name'})
)
idtogenename['gene_id'] = (
    idtogenename['gene_id'].astype(str).str.strip()
      .str.replace(r'\.\d+$', '', regex=True)
)
idtogenename = (
    idtogenename.sort_values('gene_name', na_position='last')
                .drop_duplicates(subset='gene_id', keep='first')
)
id2name = dict(zip(idtogenename['gene_id'], idtogenename['gene_name']))

v = pd.Series(scrna.var_names, index=scrna.var_names, dtype=str)
mapped = v.map(id2name)  # -> human gene symbol 或 NaN
keep = mapped.notna().values
scrna = scrna[:, keep].copy()
scrna.var['human_symbol'] = mapped[keep].astype(str).values
scrna.var_names = scrna.var['human_symbol'].values

X = scrna.layers['counts']
if not sparse.issparse(X): X = sparse.csr_matrix(X)
uniq, inv = np.unique(scrna.var_names.values, return_inverse=True)
M = sparse.csr_matrix((np.ones(len(inv)), (np.arange(len(inv)), inv)),
                      shape=(len(inv), len(uniq)))  # (n_genes × n_unique)
X_new = X @ M  # (cells × unique_genes)
scrna = ad.AnnData(X=X_new, obs=scrna.obs.copy(), var=pd.DataFrame(index=uniq))
scrna.layers['counts'] = scrna.X.copy()

if pd.Index(human.var_names).has_duplicates:
    Xh = human.layers['counts']
    if not sparse.issparse(Xh): Xh = sparse.csr_matrix(Xh)
    uniq_h, inv_h = np.unique(human.var_names.values, return_inverse=True)
    Mh = sparse.csr_matrix((np.ones(len(inv_h)), (np.arange(len(inv_h)), inv_h)),
                           shape=(len(inv_h), len(uniq_h)))
    Xh_new = Xh @ Mh
    human = ad.AnnData(X=Xh_new, obs=human.obs.copy(), var=pd.DataFrame(index=uniq_h))
    human.layers['counts'] = human.X.copy()


common = human.var_names.intersection(scrna.var_names)
human = human[:, common].copy()
scrna = scrna[:, common].copy()

scrna.obs['species'] = 'pig'
human.obs['species'] = 'human'
adata = ad.concat({"human": human, "pig": scrna}, label="__src__", join="inner", index_unique=None)
if 'counts' not in adata.layers:
    adata.layers['counts'] = adata.X.copy()
adata.obs['my_type'] = scrna.obs['my_type'].reindex(adata.obs_names)
adata.obs['ref_type'] = human.obs['ref_type'].reindex(adata.obs_names)


scvi.settings.seed = 0
scvi.model.SCVI.setup_anndata(    adata,batch_key="species",layer="counts",categorical_covariate_keys=["batch"])
model = scvi.model.SCVI(adata,n_latent=30,encode_covariates=True,dropout_rate=0.2,n_layers=2)
model.train()

###拿潜在向量
Z = model.get_latent_representation()
Z = pd.DataFrame(Z, index=adata.obs_names)
###各类型质心
is_pig   = (adata.obs['species'] == 'pig')
is_human = (adata.obs['species'] == 'human')
Z_pig   = Z.loc[is_pig].groupby(adata.obs.loc[is_pig, 'my_type'].astype(str)).mean()
Z_human = Z.loc[is_human].groupby(adata.obs.loc[is_human, 'ref_type'].astype(str)).mean()
###Pearson 相关矩阵
cmap3 = LinearSegmentedColormap.from_list(
    "blue_white_red",
    ["#519CBA", "#FFFFFF", "#E05B5B"], N=256
)
norm_01 = TwoSlopeNorm(vmin=-1.0, vcenter=0.0, vmax=1.0)  # 让0对应白色

Xp = (Z_pig - Z_pig.mean(axis=1).values[:, None]) / Z_pig.std(axis=1, ddof=0).replace(0, np.nan).values[:, None]
Xh = (Z_human - Z_human.mean(axis=1).values[:, None]) / Z_human.std(axis=1, ddof=0).replace(0, np.nan).values[:, None]
corr_rect = Xp.values @ Xh.values.T / Xp.shape[1]
corr_rect = pd.DataFrame(corr_rect, index=Z_pig.index, columns=Z_human.index)

row_order = ["AT1","AT2","Ciliated","Club","B_Cell","T_Cell","Macrophage","Endo_Blo","Endo_Lym","Fibroblast","SMC"]
col_order = ["Epithelial","Immune","Endothelial","Mesenchyme"]
rows_keep = [r for r in row_order if r in corr_rect.index]
cols_keep = [c for c in col_order if c in corr_rect.columns]
corr_rect = corr_rect.loc[rows_keep, cols_keep]

corr_rect.to_csv(out_rect_csv, encoding="utf-8-sig")
plt.figure(figsize=(max(6, 0.35*len(cols_keep)), max(6, 0.35*len(rows_keep))))
im = plt.imshow(
    corr_rect.values,
    aspect='auto',
    cmap=cmap3,
    norm=norm_01)
cbar = plt.colorbar(im, fraction=0.046, pad=0.04)
cbar.set_label("Pearson r (scVI latent)")

plt.xticks(range(len(cols_keep)), cols_keep, rotation=60, ha='right')
plt.yticks(range(len(rows_keep)), rows_keep)
plt.title("Rectangular correlations (My cell_class × Human broad_celltype_merge)")
plt.tight_layout()
plt.savefig(out_rect_png, dpi=300)
plt.close()

in_rect_csv  = file_path + "Public.fetal.human.lung/corr_rectangular_pig_vs_human.csv"
out_rect_pdf = file_path + "Public.fetal.human.lung/Rectangular_correlations.pdf"