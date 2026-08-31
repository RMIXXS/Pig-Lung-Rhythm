import scanpy as sc
import os
import matplotlib.pyplot as plt
import pandas as pd


sc.settings.verbosity = 3 ##输出日志的详细程度
sc.logging.print_header() ##日志标题
sc.settings.set_figure_params(dpi=300, facecolor='white') ##图片参数
os.environ["HDF5_USE_FILE_LOCKING"] = 'FALSE'

##########UMAP
file_path = "."
each_re_dir = file_path + "/louvain/"
results_file = file_path + '/scrna.h5ad' ##设置结果文件保存路径
scrna = sc.read_h5ad(results_file)

cell_class_colors = {
  "AT1": "#355f79","AT2": "#2b7a90","Ciliated": "#0c95ae","Club": "#4dbbd5",
  "Macrophage": "#9f3867","B_Cell": "#d96e99","T_Cell": "#f0bfd6",
  "Endo_Blo": "#6f9175","Endo_Lym": "#c7d6c2",
  "Fibroblast": "#9f756d","SMC": "#d7c1b7"
}

time_color = {
    f"ZT{i}": color
    for i, color in zip(
        range(0, 24, 2),
        ["#4dbbd5", "#46b2d7", "#48a7d8", "#519dd6", "#5f91d1", "#6c86ca",
         "#7a7ac1", "#866eb5", "#9160a5", "#995292", "#9e457d", "#9f3867"]
    )
}

treat_color = {"norm":"#4dbbd5","shift":"#9f3867"}

sc.pl.umap(scrna, color=['time'],palette=time_color, legend_loc='right margin', legend_fontsize=7, legend_fontoutline=1, show=False,add_outline=False,outline_color=("black", "white"),outline_width=(0.8, 0.3))
plt.savefig(each_re_dir + "/For_Figure/Umap_time.pdf", dpi=300, bbox_inches='tight')
sc.pl.umap(scrna, color=['cell_class'],palette=cell_class_colors, legend_loc='right margin', legend_fontsize=7, legend_fontoutline=1, show=False,add_outline=False,outline_color=("black", "white"),outline_width=(0.8, 0.3))
plt.savefig(each_re_dir + "/For_Figure/Umap_cell_class.pdf", dpi=300, bbox_inches='tight')
sc.pl.umap(scrna, color=['treat'],palette=treat_color, legend_loc='right margin', legend_fontsize=7, legend_fontoutline=1, show=False,add_outline=False,outline_color=("black", "white"),outline_width=(0.8, 0.3))
plt.savefig(each_re_dir + "/For_Figure/Umap_treat.pdf", dpi=300, bbox_inches='tight')
