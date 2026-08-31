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
from collections import Counter
import sys

sc.settings.verbosity = 3 ##输出日志的详细程度
sc.logging.print_header() ##日志标题
sc.settings.set_figure_params(dpi=300, facecolor='white') ##图片参数
os.environ["HDF5_USE_FILE_LOCKING"] = 'FALSE'
##########
file_path = './'
results_file = file_path + 'scrna.h5ad' ##设置结果文件保存路径
nonormal_results_file = file_path + 'nonormal_scrna.h5ad'

dir_name = '/louvain'
#####找细胞间差异基因
scrna = sc.read_h5ad(results_file)
scrna.uns['log1p']["base"] = None ###读数据需要重置一下，是包的问题
sc.tl.rank_genes_groups(scrna, 'cell_class', method='wilcoxon')
sc.pl.rank_genes_groups(scrna, n_genes=30, sharey=False, fontsize=5, show=False)
plt.savefig(file_path + dir_name + "/Cell_class_Diff.pdf", dpi=300, bbox_inches='tight')
scrna.write(results_file)
celltype = scrna.obs['cell_class'].unique().tolist()
df = sc.get.rank_genes_groups_df(scrna,group=celltype)
df.to_csv(file_path + dir_name + "/Cell_Class_Diff.csv", index=False, header=True, sep='\t')