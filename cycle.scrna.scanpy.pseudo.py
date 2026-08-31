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

file_path = "./"

#######Mean Pseudo
nonormal_scrna = sc.read_h5ad(file_path + 'nonormal_scrna.h5ad')
scrna = sc.read_h5ad(file_path + 'scrna.h5ad')

sc.pp.normalize_total(nonormal_scrna, target_sum=1e4)

pseudo_cols = {}
for cell_name in list(set(scrna.obs['cell_class'])):
	for samples_name in list(set(scrna.obs['sample'])):
		idx = scrna[(scrna.obs['cell_class'] == cell_name) & (scrna.obs['sample'] == samples_name)].obs.index
		subX = nonormal_scrna[idx, :].X
		mean_exp = np.asarray(subX.mean(axis=0)).ravel()
		colname = f"{samples_name}_{cell_name}"
		pseudo_cols[colname] = mean_exp
pseudo_df = pd.DataFrame(pseudo_cols, index=nonormal_scrna.var_names)
pseudo_df.to_csv(file_path + "/Pseudo.sample.cell.mean.matrix", index=True, header=True, sep='\t')
#######Sum Pseudo
#nonormal_scrna = sc.read_h5ad(nonormal_results_file)
#pseudo_df = pd.DataFrame()
#expression_mat = pd.DataFrame(data=nonormal_scrna.X.todense(),index=nonormal_scrna.obs_names,columns=nonormal_scrna.var_names)
#for samples_name in list(set(nonormal_scrna.obs['sample'])):
#        each_sample = nonormal_scrna[nonormal_scrna.obs['sample'] == samples_name].obs.index
#        each_mat = expression_mat[expression_mat.index.isin(each_sample)]
#        pseudo_df[samples_name] = each_mat.sum(axis=0)
#pseudo_df.to_csv(file_path + '/01.annotation/' + tissue + "/Pseudo.sample.sum.matrix", index=True, header=True, sep='\t')




