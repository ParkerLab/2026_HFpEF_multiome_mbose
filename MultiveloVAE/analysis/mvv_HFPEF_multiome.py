# srun --nodes=1 --cpus-per-task=1 --gres=gpu:1 --partition=gpu_mig40 --time=20:00:00 --mem=240GB --pty bash -i

# srun --nodes=1 --time=24:00:00 --partition=largemem --mem=120GB --pty bash -i

# mls

# singularity exec --nv docker://ncarrut/multivelovae:20260404 python

import numpy as np
import scanpy as sc
import scvelo as scv
import torch
import matplotlib.pyplot as plt
import umap
import os
import multivelovae as vv
from datetime import datetime
import seaborn as sns
import pandas as pd
#import plotnine as p9
import matplotlib.colors as mcolors
import scipy.sparse as sp
from scipy.stats import ks_2samp
import pickle
import sys
import gc
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import config
from target_gene_plots import (
    plot_chat_uhat_shat_vs_time,
    plot_kc_rho_velocity_vs_time,
    plot_decoupling_coupling_vs_time,
    plot_decoupling_coupling_vs_time_by_celltype,
    plot_rho_vs_time_by_celltype,
    plot_rho_vs_time_by_coupling,
    plot_kc_vs_time_by_coupling,
    plot_velocity_vs_time_by_celltype,
    plot_target_gene_umap_coupling,
    test_coupling_decoupling_ks,
)

torch.cuda.is_available()

now = datetime.now()
date = now.strftime("%m_%d_%Y")
print(os.getcwd())
dataset = "Multiome"

## Read in processed data and define places to store output

adata = sc.read_h5ad(config.ADATA_RNA_H5AD)
adata_atac = sc.read_h5ad(config.ADATA_ATAC_H5AD)

model_path_base = str(config.ANALYSIS_OUTPUT_DIR / dataset)
figure_path_base = str(config.ANALYSIS_OUTPUT_DIR / dataset)
data_path_base = str(config.ANALYSIS_OUTPUT_DIR / dataset)
os.makedirs(figure_path_base, exist_ok=True)


figure_path = figure_path_base+'/'+date
model_path = model_path_base+'/'+date
data_path = data_path_base
dpi = 300

key = 'vae'

os.makedirs(figure_path, exist_ok=True)


scv.pl.scatter(adata, basis='umap', color='sct.coarse', legend_loc='right margin')
#| ExecuteTime: {end_time: '2023-01-30T01:40:47.681098Z', start_time: '2023-01-30T01:40:47.663600Z'}
gene_plot = ['CAMK2D', 'CASQ2', 'CCR3', 'ITPR2', 'MCU']
np.all(np.isin(gene_plot, adata.var_names))


print(adata)
print(adata_atac)
all(adata.obs_names == adata_atac.obs_names)

metadata = pd.read_csv(config.METADATA_CSV, index_col=0)
metadata['barcodename'] = metadata['library'] + ".:" + metadata['atac']
umap_embeddings = pd.read_csv(config.UMAP_EMBEDDINGS_CSV, index_col = 0)
metadata = metadata.join(umap_embeddings)
all(adata.obs_names.isin(metadata['barcodename']))
metadata = metadata.drop(columns=['atac_pass'])

metadata = metadata.set_index('barcodename')
adata.obs = adata.obs.join(metadata.drop(columns=['library']))
adata.obsm['X_umap'] = adata.obs[['HarmonyIntegrationumapdim25_1', 'HarmonyIntegrationumapdim25_2']].to_numpy()


out_adata_path = os.path.join(data_path, "out_multiome.h5ad")
if os.path.exists(out_adata_path):
    adata = sc.read_h5ad(out_adata_path)
else:
    torch.manual_seed(2022)
    np.random.seed(2022)
    model = vv.VAEChrom(adata,
                        adata_atac,
                        batch_key='batch_labels',
                        ref_batch=0,
                        var_to_regress=['total_unspliced3'],
                        device='cuda:0',
                        plot_init=False,
                        gene_plot=gene_plot,
                        cluster_key="sct.coarse",
                        figure_path=figure_path,
                        embed="umap",
                        early_stop_thred=80)
    model.train(plot=False,
                gene_plot=gene_plot,
                figure_path=figure_path,
                embed="umap",
                n_epochs=150)

    model.save_model(model_path)
    model.save_anndata(data_path, file_name="out_multiome.h5ad")


#adata = sc.read_h5ad(f'{data_path}/out_multiome.h5ad')
#adata_atac = sc.read_h5ad(config.ADATA_ATAC_H5AD)

z = adata.obsm[f'{key}_z']
t = adata.obs[f'{key}_time'].to_numpy()
rho = adata.layers[f'{key}_rho']
kc = adata.layers[f'{key}_kc']
adata.layers[f'{key}_decoupling'] = adata.layers[f'{key}_kc'] - adata.layers[f'{key}_rho']
adata.layers[f'{key}_coupling'] = adata.layers[f'{key}_kc'] + adata.layers[f'{key}_rho'] - 1

# UMAP embedding from latent cell space using reference label
umap_obj = umap.UMAP(n_neighbors=30, n_components=2, min_dist=0.25, random_state=2022)
z_umap = umap_obj.fit_transform(z)

# UMAP embedding from latent cell space using original batch labels
z_batch = adata.obsm[f'{key}_z_batch']
umap_obj = umap.UMAP(n_neighbors=30, n_components=2, min_dist=0.25, random_state=2022)
z_umap2 = umap_obj.fit_transform(z_batch)

scv.pl.scatter(adata, basis='umap', color=['sct.coarse', 'batch', f'{key}_time'], legend_loc='right', color_map='gnuplot', ncols=1, size=30)
adata.obsm['X_z_umap'] = z_umap
scv.pl.scatter(adata, basis='z_umap', color=['sct.coarse', 'batch', f'{key}_time'], legend_loc='right', color_map='gnuplot', ncols=1, size=30, save=f'{figure_path}/{dataset}_z_batch_time_{key}.png')
adata.obsm['X_z_umap2'] = z_umap2
scv.pl.scatter(adata, basis='z_umap2', color=['sct.coarse', 'batch', f'{key}_time'], legend_loc='right', color_map='gnuplot', ncols=1, size=30, save=f'{figure_path}/{dataset}_z_batch_time2_{key}.png')

adata.obsm[f'{key}_latent'] = np.concatenate((adata.obsm[f'{key}_z'], adata.obsm[f'{key}_t']), axis=1)
sc.pp.neighbors(adata, use_rep=f'{key}_latent', n_neighbors=50)

### compute velocity graph


# Compute velocity and visualize, together with batch labels and inferred latent time
adata.obsm['X_z_umap'] = z_umap
vv.model.velocity_graph(adata, key=key, batch_corrected=True)

CELLTYPE_COLORS = {
    'Type_1s': '#f96797ff',
    'Type_1': '#d54070ff',
    'Type_2a': '#ff67dfff',
    'Type_2x': '#dc9ff9ff',
    'Type_2': '#dc9ff9ff',
    'Endothelial': '#417839',
    'Type_2_ANKRD1': '#0076bb',
    'Type_2_GALNTL6': '#5D74A5FF',
    'FAP': '#9bb655',
    'NMJ': '#6DCFCFFF',
    'Smooth_muscle': '#008080FF',
    'Pericytes': '#F8B150FF',
    'Satellite': '#FF2A00FF',
    'Neuronal': '#FFE4B5FF',
    'Immune': '#C17D17FF',
    'Adipocyte': '#808080FF',
    'Mixed': '#C0C0C0FF',
}

sct_coarse_categories = adata.obs['sct.coarse'].astype('category').cat.categories
sct_coarse_palette = [CELLTYPE_COLORS[c] for c in sct_coarse_categories]

vv.velocity_embedding_stream(adata, key=key, basis='umap', color='sct.coarse', title="", figsize=(4,3),
                              palette=sct_coarse_palette, legend_loc='on data', fontsize=10,
                              legend_fontsize=6, legend_fontoutline=2, show=False)
plt.savefig(os.path.join(figure_path, f"{key}_stream_celltype.png"), dpi=600, bbox_inches='tight')
plt.savefig(os.path.join(figure_path, f"{key}_stream_celltype.pdf"), dpi=600, bbox_inches='tight')
plt.close()

#vv.velocity_embedding_stream(adata, key=key, basis='umap', color='batch', title="", figsize=(8,6), legend_loc='right margin')
vv.velocity_embedding_stream(adata, key=key, basis='umap', color=f'{key}_time', color_map='gnuplot', title="", figsize=(8,6), legend_loc='right margin', show=False)
plt.savefig(os.path.join(figure_path, f"{key}_stream_time.png"), dpi=dpi, bbox_inches='tight')
plt.savefig(os.path.join(figure_path, f"{key}_stream_time.pdf"), dpi=dpi, bbox_inches='tight')
plt.close()


#adata.write_h5ad(f'{data_path}multiome_c_velocity_graph.h5ad')

#adata = sc.read_h5ad(f'{data_path}multiome_c_velocity_graph.h5ad')

top_genes = adata[:, adata.var[f'{key}_velocity_genes']].var[f'{key}_likelihood'].sort_values(ascending=False).index

scv.pl.scatter(adata, basis=top_genes[:20], color='sct.coarse', ncols=5, frameon=False, fontsize=20, size=30, save=f'{figure_path}/{dataset}_top_genes_coarse_{key}.png')
scv.pl.scatter(adata, basis=top_genes[:20], x=f'{key}_shat', y=f'{key}_uhat', color='sct.coarse', ncols=5, frameon=False, fontsize=20, size=30, save=f'{figure_path}/{dataset}_top_genes_shat_uhat_coarse_{key}.png')

scv.pl.scatter(adata, basis=gene_plot, color='batch', ncols=5, frameon=False, fontsize=20, size=30)
scv.pl.scatter(adata, basis=gene_plot, x=f'{key}_shat', y=f'{key}_uhat', color='batch', ncols=5, frameon=False, fontsize=20, size=30)
scv.pl.scatter(adata, basis=gene_plot, x=f'{key}_shat', y=f'{key}_uhat', color='sct.coarse', ncols=5, frameon=False, fontsize=20, size=30)



sns.violinplot(y="sct.coarse", x=f'{key}_time', data=adata.obs, orient='h');


adata_sub = adata[np.isin(adata.obs['group'], ['HFPEF', 'No-HFPEF'])].copy()

adata_sub.obs['sct.coarse.merged'] = adata_sub.obs['sct.coarse'].astype(str).replace({'Type_1': 'Type_1_1s', 'Type_1s': 'Type_1_1s'})
fig, ax = plt.subplots(1, 1, figsize=(15, 7))
sns.violinplot(data=adata_sub.obs, x="sct.coarse.merged", y=f"{key}_time", hue="group", hue_order=["No-HFPEF", "HFPEF"], split=True, inner="quart", linewidth=1.5, ax=ax)
sns.move_legend(ax, "upper left")
ax.set_xlabel('')
ax.set_ylabel('Latent time')
ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right')

fig.savefig(os.path.join(figure_path, f"{key}HFPEF_vs_noHFPEF_latenttime_violin.png"),dpi=150,bbox_inches='tight')
plt.close(fig)

adata_sub = adata[np.isin(adata.obs['group'], ['HFPEF', 'HFPEF-followup'])].copy()
fig, ax = plt.subplots(1, 1, figsize=(15, 7))
sns.violinplot(data=adata_sub.obs, x="sct.coarse", y=f"{key}_time", hue="group", split=True, inner="quart", linewidth=1.5, ax=ax)
sns.move_legend(ax, "upper left")
ax.set_xlabel('')
ax.set_ylabel('Latent time')
ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right')

fig.savefig(os.path.join(figure_path, f"{key}HPEFF_vs_followup_latenttime_violin.png"),dpi=150,bbox_inches='tight')
plt.close(fig)

scv.pl.scatter(adata, basis=gene_plot, color='sct.coarse', ncols=5, frameon=False, fontsize=20, size=30)
scv.pl.scatter(adata, basis=gene_plot, x=f'{key}_shat', y=f'{key}_uhat', color='sct.coarse', ncols=5, frameon=False, fontsize=20, size=30)


adata_sub = adata[np.isin(adata.obs['sct.coarse'], ['Type_1', 'Type_1s', 'Mixed'])].copy()
adata_atac_sub = adata_atac[np.isin(adata.obs['sct.coarse'], ['Type_1', 'Type_1s', 'Mixed'])].copy()

vv.dynamic_plot(adata_sub, adata_atac_sub, gene_plot, color_by='sct.coarse', batch_correction=True)
fig = plt.gcf()
fig.savefig(os.path.join(figure_path, f"{key}_dynamic_plot.png"), dpi=150, bbox_inches='tight')
plt.close(fig)

### Distributions of inferred rate parameters
fig, axs = plt.subplots(1, 4, figsize=(30, 5))
axs[0].hist(adata.var[f'{key}_alpha_c_0'], bins=100, alpha=0.6);
axs[0].hist(adata.var[f'{key}_alpha_c_1'], bins=100, alpha=0.6);
axs[0].set_title('alpha_c');
a1 = adata.var[f'{key}_alpha_0'].values
a1 = a1[a1 < np.percentile(a1, 99.5)]
a2 = adata.var[f'{key}_alpha_1'].values
a2 = a2[a2 < np.percentile(a2, 99.5)]
axs[1].hist(a1, bins=100, alpha=0.6);
axs[1].hist(a2, bins=100, alpha=0.6);
axs[1].set_title('alpha');
axs[2].hist(adata.var[f'{key}_beta_0'], bins=100, alpha=0.6);
axs[2].hist(adata.var[f'{key}_beta_1'], bins=100, alpha=0.6);
axs[2].set_title('beta');
axs[3].hist(adata.var[f'{key}_gamma_0'], bins=100, alpha=0.6);
axs[3].hist(adata.var[f'{key}_gamma_1'], bins=100, alpha=0.6);
axs[3].set_title('gamma');
fig.savefig(os.path.join(figure_path, f"{key}_parameter_distribution.png"), dpi=150, bbox_inches='tight')


fig, ax = plt.subplots(1, 1, figsize=(25, 6))
sns.histplot(
    data=adata.obs,
    x="sct.coarse",
    hue="group",
    multiple="dodge",
    discrete=True,
    shrink=.7
)
sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1))
ax.tick_params(axis='x', rotation=35)
ax.set_xlabel('')
fig.savefig(os.path.join(figure_path, f"{key}_nuclei_counts.png"), dpi=150, bbox_inches='tight')

# Differential dynamics

## Monkey Patch ##
import inspect, multivelovae.model.differential_chrom as _dc

src = inspect.getsource(_dc.differential_dynamics)
src = src.replace(
    'np.sort(batch_array[idx1].unique())',
    'np.unique(batch_array[idx1])'
).replace(
    'np.sort(batch_array[idx2].unique())',
    'np.unique(batch_array[idx2])'
)
exec(compile(src, '<patch>', 'exec'), _dc.__dict__)
vv.model.differential_dynamics = _dc.differential_dynamics  # update the reference vv uses
####################

## volcano function
def plot_volcano(df, fdr_col, log2_col, bayes_col, contrast, figure_path):
    gene_types = df[fdr_col].unique()
    palette = sns.color_palette("tab10", n_colors=len(gene_types))
    color_map = dict(zip(gene_types, palette))
    df_false = df[df[fdr_col] == False]
    df_true  = df[df[fdr_col] == True]
    fig, ax = plt.subplots(figsize=(8, 6))
    for gene_type, group in df_false.groupby(fdr_col):
        ax.scatter(group[log2_col], group[bayes_col],
                   color=color_map[gene_type], alpha=0.3, s=20, label=gene_type)
    for gene_type, group in df_true.groupby(fdr_col):
        ax.scatter(group[log2_col], group[bayes_col],
                   color=color_map[gene_type], alpha=1.0, s=20, label=gene_type)
    ax.set_xlabel('Mean log difference')
    ax.set_ylabel('Significance score')
    ax.set_title(contrast)
    ax.set_ylim(bottom=-5)
    handles, labels = ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    ax.legend(by_label.values(), by_label.keys(), bbox_to_anchor=(1.05, 1), loc='upper left')
    sns.despine()
    plt.tight_layout()
    fig.savefig(f"{figure_path}/{contrast}/volcano_plot_{bayes_col}.png", dpi=150, bbox_inches='tight')

def write_signed_bayes(df, contrast, stat):
    df = df[df[f'bayes_factor_{stat}'] > 0]
    signed_bf = np.sign(df[f'log2_diff_{stat}']) * df[f'bayes_factor_{stat}']
    pd.DataFrame({'gene': df.index, 'signed_bf': signed_bf.values}).to_csv(
        os.path.join(figure_path + "/string/input/", f"{contrast}_{stat}.tsv"), sep='\t', index=False, header=False
    )

os.makedirs(f'{figure_path}/string/input', exist_ok=True)
os.makedirs(f'{figure_path}/string/output', exist_ok=True)

##################################
### HFPEF vs No-HFPEF in type 1,1s
contrast = "HFPEF_v_noHFPEF_types1and1s"
os.makedirs(f'{figure_path}/{contrast}', exist_ok=True)

control = (adata.obs['group'] == 'No-HFPEF') & (np.isin(adata.obs['sct.coarse'], ['Type_1', 'Type_1s']))
case = (adata.obs['group'] == 'HFPEF') & (np.isin(adata.obs['sct.coarse'], ['Type_1', 'Type_1s']))

df_dd_ = vv.model.differential_dynamics(adata, adata_atac, model=model, batch_key='batch_labels', idx1=case, idx2=control, mode='change')

df_dd_.to_csv(f'{figure_path}/{contrast}/differential_stats.csv')

fdr_cols = [col for col in df_dd_.columns if col.startswith("fdr_")]
fdr_counts = df_dd_[fdr_cols].sum()
labels = [col.replace("fdr_", "").replace("<0.05", "").strip() for col in fdr_cols]

fig, ax = plt.subplots(figsize=(10, 6))
bars = ax.bar(labels, fdr_counts, color="steelblue", edgecolor="black", width=0.6)
ax.set_xlabel("Analysis", fontsize=13)
ax.set_ylabel("Number of Genes (FDR < 0.05)", fontsize=13)
ax.set_title(f"Significant genes, {contrast}", fontsize=14)
plt.tight_layout()
plt.savefig(f'{figure_path}/{contrast}/fdr_bargraph.png', dpi=150)

# Volcano plot of differential velocities
plot_volcano(df_dd_, 'fdr_v<0.05', 'log2_diff_v', 'bayes_factor_v', contrast, figure_path)
plot_volcano(df_dd_, 'fdr_vu<0.05', 'log2_diff_vu', 'bayes_factor_vu', contrast, figure_path)
write_signed_bayes(df_dd_, contrast, 'vu')
write_signed_bayes(df_dd_, contrast, 'v')

##################################
### HFPEF-followup vs HFPEF in type 1,1s
contrast = "HFPEFfollowup_v_HFPEF_types1and1s"
os.makedirs(f'{figure_path}/{contrast}', exist_ok=True)

control = (adata.obs['group'] == 'HFPEF') & (np.isin(adata.obs['sct.coarse'], ['Type_1', 'Type_1s']))
case = (adata.obs['group'] == 'HFPEF-followup') & (np.isin(adata.obs['sct.coarse'], ['Type_1', 'Type_1s']))

df_dd_ = vv.model.differential_dynamics(adata, adata_atac, model=model, batch_key='batch_labels', idx1=case, idx2=control, mode='change')

df_dd_.to_csv(f'{figure_path}/{contrast}/differential_stats.csv')

df_dd_.groupby(['fdr_v<0.05']).size()

fdr_cols = [col for col in df_dd_.columns if col.startswith("fdr_")]
fdr_counts = df_dd_[fdr_cols].sum()
labels = [col.replace("fdr_", "").replace("<0.05", "").strip() for col in fdr_cols]

fig, ax = plt.subplots(figsize=(10, 6))
bars = ax.bar(labels, fdr_counts, color="steelblue", edgecolor="black", width=0.6)
ax.set_xlabel("Analysis", fontsize=13)
ax.set_ylabel("Number of Genes (FDR < 0.05)", fontsize=13)
ax.set_title(f"Significant genes, {contrast}", fontsize=14)
plt.tight_layout()
plt.savefig(f'{figure_path}/{contrast}/fdr_bargraph.png', dpi=150)

# Volcano plot of differential velocities
plot_volcano(df_dd_, 'fdr_v<0.05', 'log2_diff_v', 'bayes_factor_v', contrast, figure_path)
plot_volcano(df_dd_, 'fdr_vu<0.05', 'log2_diff_vu', 'bayes_factor_vu', contrast, figure_path)
write_signed_bayes(df_dd_, contrast, 'vu')
write_signed_bayes(df_dd_, contrast, 'v')

##################################
### HFPEF vs No-HFPEF in type 1 and 2 and mixed
contrast = "HFPEF_v_noHFPEF_all_muscle_types"
os.makedirs(f'{figure_path}/{contrast}', exist_ok=True)

control = (adata.obs['group'] == 'No-HFPEF') & (np.isin(adata.obs['sct.coarse'], ['Type_1', 'Type_1s', 'Type_2a', 'Type_2x', 'Type_2_GALNTL6', 'Type_2_ANKRD1', 'Mixed']))
case = (adata.obs['group'] == 'HFPEF') & (np.isin(adata.obs['sct.coarse'], ['Type_1', 'Type_1s', 'Type_2a', 'Type_2x', 'Type_2_GALNTL6', 'Type_2_ANKRD1', 'Mixed']))

df_dd_ = vv.model.differential_dynamics(adata, adata_atac, model=model, batch_key='batch_labels', idx1=case, idx2=control, mode='change')

df_dd_.to_csv(f'{figure_path}/{contrast}/differential_stats.csv')

df_dd_.groupby(['fdr_v<0.05']).size()

fdr_cols = [col for col in df_dd_.columns if col.startswith("fdr_")]
fdr_counts = df_dd_[fdr_cols].sum()
labels = [col.replace("fdr_", "").replace("<0.05", "").strip() for col in fdr_cols]

fig, ax = plt.subplots(figsize=(10, 6))
bars = ax.bar(labels, fdr_counts, color="steelblue", edgecolor="black", width=0.6)
ax.set_xlabel("Analysis", fontsize=13)
ax.set_ylabel("Number of Genes (FDR < 0.05)", fontsize=13)
ax.set_title(f"Significant genes, {contrast}", fontsize=14)
plt.tight_layout()
plt.savefig(f'{figure_path}/{contrast}/fdr_bargraph.png', dpi=150)

# Volcano plot of differential velocities
plot_volcano(df_dd_, 'fdr_v<0.05', 'log2_diff_v', 'bayes_factor_v', contrast, figure_path)
plot_volcano(df_dd_, 'fdr_vu<0.05', 'log2_diff_vu', 'bayes_factor_vu', contrast, figure_path)
write_signed_bayes(df_dd_, contrast, 'vu')
write_signed_bayes(df_dd_, contrast, 'v')

##################################
### HFPEF-followup vs HFPEF in type 1, type2 and mixed
contrast = "HFPEFfollowup_v_HFPEF_all_muscle_types"
os.makedirs(f'{figure_path}/{contrast}', exist_ok=True)

control = (adata.obs['group'] == 'HFPEF') & (np.isin(adata.obs['sct.coarse'], ['Type_1', 'Type_1s', 'Type_2a', 'Type_2x', 'Type_2_GALNTL6', 'Type_2_ANKRD1', 'Mixed']))
case = (adata.obs['group'] == 'HFPEF-followup') & (np.isin(adata.obs['sct.coarse'], ['Type_1', 'Type_1s', 'Type_2a', 'Type_2x', 'Type_2_GALNTL6', 'Type_2_ANKRD1', 'Mixed']))

df_dd_ = vv.model.differential_dynamics(adata, adata_atac, model=model, batch_key='batch_labels', idx1=case, idx2=control, mode='change')

df_dd_.to_csv(f'{figure_path}/{contrast}/differential_stats.csv')

df_dd_.groupby(['fdr_v<0.05']).size()

fdr_cols = [col for col in df_dd_.columns if col.startswith("fdr_")]
fdr_counts = df_dd_[fdr_cols].sum()
labels = [col.replace("fdr_", "").replace("<0.05", "").strip() for col in fdr_cols]

fig, ax = plt.subplots(figsize=(10, 6))
bars = ax.bar(labels, fdr_counts, color="steelblue", edgecolor="black", width=0.6)
ax.set_xlabel("Analysis", fontsize=13)
ax.set_ylabel("Number of Genes (FDR < 0.05)", fontsize=13)
ax.set_title(f"Significant genes, {contrast}", fontsize=14)
plt.tight_layout()
plt.savefig(f'{figure_path}/{contrast}/fdr_bargraph.png', dpi=150)

# Volcano plot of differential velocities
plot_volcano(df_dd_, 'fdr_v<0.05', 'log2_diff_v', 'bayes_factor_v', contrast, figure_path)
plot_volcano(df_dd_, 'fdr_vu<0.05', 'log2_diff_vu', 'bayes_factor_vu', contrast, figure_path)
write_signed_bayes(df_dd_, contrast, 'vu')
write_signed_bayes(df_dd_, contrast, 'v')

for cell_type in ['Type_1', 'Type_1s', 'Type_2a', 'Type_2x', 'Type_2_ANKRD1', 'Type_2_GALNTL6', 'Mixed']:
    ##################################
    ### HFPEF vs No-HFPEF
    contrast = f"HFPEF_v_noHFPEF_{cell_type}"
    os.makedirs(f'{figure_path}/{contrast}', exist_ok=True)
    control = (adata.obs['group'] == 'No-HFPEF') & (adata.obs['sct.coarse'] == cell_type)
    case    = (adata.obs['group'] == 'HFPEF')    & (adata.obs['sct.coarse'] == cell_type)
    df_dd_ = vv.model.differential_dynamics(adata, adata_atac, model=model, batch_key='batch_labels', idx1=case, idx2=control, mode='change')
    df_dd_.to_csv(f'{figure_path}/{contrast}/differential_stats.csv')
    fdr_cols   = [col for col in df_dd_.columns if col.startswith("fdr_")]
    fdr_counts = df_dd_[fdr_cols].sum()
    labels     = [col.replace("fdr_", "").replace("<0.05", "").strip() for col in fdr_cols]
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.bar(labels, fdr_counts, color="steelblue", edgecolor="black", width=0.6)
    ax.set_xlabel("Analysis", fontsize=13)
    ax.set_ylabel("Number of Genes (FDR < 0.05)", fontsize=13)
    ax.set_title(f"Significant genes, {contrast}", fontsize=14)
    plt.tight_layout()
    plt.savefig(f'{figure_path}/{contrast}/fdr_bargraph.png', dpi=150)
    plot_volcano(df_dd_, 'fdr_v<0.05',  'log2_diff_v',  'bayes_factor_v',  contrast, figure_path)
    plot_volcano(df_dd_, 'fdr_vu<0.05', 'log2_diff_vu', 'bayes_factor_vu', contrast, figure_path)
    write_signed_bayes(df_dd_, contrast, 'vu')
    write_signed_bayes(df_dd_, contrast, 'v')
    ##################################
    ### HFPEF-followup vs HFPEF
    contrast = f"HFPEFfollowup_v_HFPEF_{cell_type}"
    os.makedirs(f'{figure_path}/{contrast}', exist_ok=True)
    control = (adata.obs['group'] == 'HFPEF')         & (adata.obs['sct.coarse'] == cell_type)
    case    = (adata.obs['group'] == 'HFPEF-followup') & (adata.obs['sct.coarse'] == cell_type)
    df_dd_ = vv.model.differential_dynamics(adata, adata_atac, model=model, batch_key='batch_labels', idx1=case, idx2=control, mode='change')
    df_dd_.to_csv(f'{figure_path}/{contrast}/differential_stats.csv')
    fdr_cols   = [col for col in df_dd_.columns if col.startswith("fdr_")]
    fdr_counts = df_dd_[fdr_cols].sum()
    labels     = [col.replace("fdr_", "").replace("<0.05", "").strip() for col in fdr_cols]
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.bar(labels, fdr_counts, color="steelblue", edgecolor="black", width=0.6)
    ax.set_xlabel("Analysis", fontsize=13)
    ax.set_ylabel("Number of Genes (FDR < 0.05)", fontsize=13)
    ax.set_title(f"Significant genes, {contrast}", fontsize=14)
    plt.tight_layout()
    plt.savefig(f'{figure_path}/{contrast}/fdr_bargraph.png', dpi=150)
    plot_volcano(df_dd_, 'fdr_v<0.05',  'log2_diff_v',  'bayes_factor_v',  contrast, figure_path)
    plot_volcano(df_dd_, 'fdr_vu<0.05', 'log2_diff_vu', 'bayes_factor_vu', contrast, figure_path)
    write_signed_bayes(df_dd_, contrast, 'vu')
    write_signed_bayes(df_dd_, contrast, 'v')

#############################
## Generate tables for coupling and decoupling values
#############################

coupling_threshold = 0.5
coupling_layer = adata.layers[f'{key}_coupling']
decoupling_layer = adata.layers[f'{key}_decoupling']
if sp.issparse(coupling_layer):
    coupling_layer = coupling_layer.toarray()

if sp.issparse(decoupling_layer):
    decoupling_layer = decoupling_layer.toarray()

def coupling_decoupling_fractions(mask):
    coupling_vals = coupling_layer[mask.to_numpy()]
    decoupling_vals = decoupling_layer[mask.to_numpy()]
    return pd.DataFrame({
        'frac_coupled_induction': (coupling_vals > coupling_threshold).mean(axis=0),
        'frac_coupled_repression': (coupling_vals < -coupling_threshold).mean(axis=0),
        'frac_decoupled_low_transcription': (decoupling_vals > coupling_threshold).mean(axis=0),
        'frac_decoupled_high_transcription': (decoupling_vals < -coupling_threshold).mean(axis=0),
    }, index=adata.var_names)


def coupling_decoupling_ks(control_mask, case_mask):
    control_idx = control_mask.to_numpy()
    case_idx = case_mask.to_numpy()
    n_genes = coupling_layer.shape[1]
    ks_coupling_stat = np.empty(n_genes)
    ks_coupling_pval = np.empty(n_genes)
    ks_coupling_sign = np.empty(n_genes)
    ks_decoupling_stat = np.empty(n_genes)
    ks_decoupling_pval = np.empty(n_genes)
    ks_decoupling_sign = np.empty(n_genes)
    for i in range(n_genes):
        coupling_case_vals = coupling_layer[case_idx, i]
        coupling_control_vals = coupling_layer[control_idx, i]
        ks_coupling_stat[i], ks_coupling_pval[i] = ks_2samp(coupling_case_vals, coupling_control_vals)
        ks_coupling_sign[i] = np.sign(np.median(coupling_case_vals) - np.median(coupling_control_vals))
        decoupling_case_vals = decoupling_layer[case_idx, i]
        decoupling_control_vals = decoupling_layer[control_idx, i]
        ks_decoupling_stat[i], ks_decoupling_pval[i] = ks_2samp(decoupling_case_vals, decoupling_control_vals)
        ks_decoupling_sign[i] = np.sign(np.median(decoupling_case_vals) - np.median(decoupling_control_vals))
    return pd.DataFrame({
        'ks_stat_coupling': ks_coupling_stat,
        'pval_coupling': ks_coupling_pval,
        'sign_coupling': ks_coupling_sign,
        'ks_stat_decoupling': ks_decoupling_stat,
        'pval_decoupling': ks_decoupling_pval,
        'sign_decoupling': ks_decoupling_sign,
    }, index=adata.var_names)


for cell_types in [['Type_1'], ['Type_1s'], ['Type_2a'], ['Type_2x'], ['Type_2_ANKRD1'], ['Type_2_GALNTL6'], ['Mixed'],
                   ['Type_1', 'Type_1s'],['Type_1', 'Type_1s', 'Type_2a', 'Type_2x', 'Type_2_ANKRD1', 'Type_2_GALNTL6', 'Mixed']]:
    cell_type_label = '_'.join(cell_types)
    for contrast_name, control_group, case_group in [('HFPEF_v_noHFPEF', 'No-HFPEF', 'HFPEF'),
                                                       ('HFPEFfollowup_v_HFPEF', 'HFPEF', 'HFPEF-followup')]:
        contrast = f"{contrast_name}_{cell_type_label}"
        os.makedirs(f'{figure_path}/{contrast}', exist_ok=True)
        control_mask = adata.obs['sct.coarse'].isin(cell_types) & (adata.obs['group'] == control_group)
        case_mask = adata.obs['sct.coarse'].isin(cell_types) & (adata.obs['group'] == case_group)
        df_control = coupling_decoupling_fractions(control_mask)
        df_case = coupling_decoupling_fractions(case_mask)
        df_diff = df_case - df_control
        df_coupling_decoupling = df_case.add_suffix('_case').join(
            df_control.add_suffix('_control')).join(
            df_diff.add_suffix('_diff'))
        df_coupling_decoupling.insert(0, 'gene', adata.var_names)
        df_coupling_decoupling.to_csv(os.path.join(figure_path, contrast, f'{dataset}_coupling_decoupling_fractions_{key}.csv'), index=False)
        df_ks = coupling_decoupling_ks(control_mask, case_mask)
        df_ks.insert(0, 'gene', adata.var_names)
        df_ks.to_csv(os.path.join(figure_path, contrast, f'{dataset}_coupling_decoupling_ks_{key}.csv'), index=False)


for group_name, groups in [('HFPEF', ['HFPEF']), ('noHFPEF', ['No-HFPEF']),
                            ('HFPEF_and_noHFPEF', ['HFPEF', 'No-HFPEF'])]:
    contrast = f"Type1s_v_Type1_{group_name}"
    os.makedirs(f'{figure_path}/{contrast}', exist_ok=True)
    control_mask = (adata.obs['sct.coarse'] == 'Type_1') & adata.obs['group'].isin(groups)
    case_mask = (adata.obs['sct.coarse'] == 'Type_1s') & adata.obs['group'].isin(groups)
    df_control = coupling_decoupling_fractions(control_mask)
    df_case = coupling_decoupling_fractions(case_mask)
    df_diff = df_case - df_control
    df_coupling_decoupling = df_case.add_suffix('_case').join(
        df_control.add_suffix('_control')).join(
        df_diff.add_suffix('_diff'))
    df_coupling_decoupling.insert(0, 'gene', adata.var_names)
    df_coupling_decoupling.to_csv(os.path.join(figure_path, contrast, f'{dataset}_coupling_decoupling_fractions_{key}.csv'), index=False)
    df_ks = coupling_decoupling_ks(control_mask, case_mask)
    df_ks.insert(0, 'gene', adata.var_names)
    df_ks.to_csv(os.path.join(figure_path, contrast, f'{dataset}_coupling_decoupling_ks_{key}.csv'), index=False)


## plot some target genes
os.makedirs(f'{figure_path}/target_genes', exist_ok=True)

target_genes = ['MAPRE2', 'FKBP5', 'ENAH', 'ASB5', 'NRAP']
#_target_gene_clusters = ['Type_1', 'Type_1s', 'Type_2a', 'Type_2x', 'Type_2_GALNTL6', 'Type_2_ANKRD1', 'Mixed']
_target_gene_clusters = ['Type_1', 'Type_1s']
_groups = ['HFPEF', 'No-HFPEF', 'HFPEF-followup']

_adata_target_path = os.path.join(data_path, f'{dataset}_adata_target.h5ad')
if os.path.exists(_adata_target_path):
    _adata_target = sc.read_h5ad(_adata_target_path)
else:
    _adata_target = adata[adata.obs['sct.coarse'].isin(_target_gene_clusters) & adata.obs['group'].isin(_groups)].copy()
    _adata_target.write_h5ad(_adata_target_path)

plot_chat_uhat_shat_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_from_scatter_plots')
plot_kc_rho_velocity_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_from_scatter_plots')
plot_decoupling_coupling_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_from_scatter_plots')
plot_rho_vs_time_by_celltype(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_from_scatter_plots')
plot_velocity_vs_time_by_celltype(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_from_scatter_plots')
test_coupling_decoupling_ks(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_from_scatter_plots')

## Type1s genes:  AKAP633, CAMK2D34–38, CASQ239–41, CCR342, ITPR243,44, MCU45, and MYH7B NFATc3 and PPP3CA
os.makedirs(f'{figure_path}/target_genes_type1s', exist_ok=True)
target_genes = ['AKAP633', 'CAMK2D34', 'CASQ239', 'CCR342', 'ITPR243', 'MCU45', 'MYH7B', 'NFATC3', 'PPP3CA', 'PPP3CB']
plot_chat_uhat_shat_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_type1s')
plot_decoupling_coupling_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_type1s')
plot_target_gene_umap_coupling(adata, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_type1s')
test_coupling_decoupling_ks(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_type1s')

## Reversal genes:  NRAP and PDLIM3 MYOT, CSRP3, and ANKRD2 TMOD1 and OBSCN, ABLIM170, SORBS171,72, PDLIM3/5 PXN and LPP SORBS1 CS79–81, NNT82,83, MH1 BCKDHB, MCCC1, MCEE PANK1 
os.makedirs(f'{figure_path}/target_genes_reversal', exist_ok=True)
target_genes = ['NRAP', 'PDLIM3', 'MYOT', 'CSRP3', 'ANKRD2', 'TMOD1', 'OBSCN', 'ABLIM1', 'SORBS1', 'PDLIM3', 'PDLIM5', 'PXN', 'LPP', 'SORBS1', 'CS79', 'NNT', 'MH1', 'BCKDHB', 'MCCC1', 'MCEE', 'PANK1']
plot_chat_uhat_shat_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_reversal')
plot_decoupling_coupling_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_reversal')
plot_target_gene_umap_coupling(adata, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_reversal')
test_coupling_decoupling_ks(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_reversal')

## Zdisc GO:0030018, MYOT,RTN2,HSPB1,CAB39,CASQ2,PPP2R5A,KCNN2,ANK3,PDLIM3,MYOZ3,MYOZ2,DST,TCAP,BIN1,FLNC,NEXN,HOMER1,PDE4B,JPH1,MYH7,PDLIM7,ANK2,SYNE2,MYPN,MYOZ1,RYR1,CASQ1,NRAP,JPH2,FHL3,DES,PPP1R12B,PPP3CB,PPP3CA,FHL2,PPP1R12A,LDB3,CAVIN4,PALLD,FBXO32,ASB2,OBSCN,MYL12A,FHOD3,PDLIM5,NEB,RYR3
os.makedirs(f'{figure_path}/target_genes_Z_disc', exist_ok=True)
target_genes = ['MYOT', 'RTN2', 'HSPB1', 'CAB39', 'CASQ2', 'PPP2R5A', 'KCNN2', 'ANK3', 'PDLIM3', 'MYOZ3', 'MYOZ2', 'DST', 'TCAP', 'BIN1', 'FLNC', 'NEXN', 'HOMER1', 'PDE4B', 'JPH1', 'MYH7', 'PDLIM7', 'ANK2', 'SYNE2', 'MYPN', 'MYOZ1', 'RYR1', 'CASQ1', 'NRAP', 'JPH2', 'FHL3', 'DES', 'PPP1R12B', 'PPP3CB', 'PPP3CA', 'FHL2', 'PPP1R12A', 'LDB3', 'CAVIN4', 'PALLD', 'FBXO32', 'ASB2', 'OBSCN', 'MYL12A', 'FHOD3', 'PDLIM5', 'NEB', 'RYR3']
plot_chat_uhat_shat_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_Z_disc')
plot_decoupling_coupling_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_Z_disc')
plot_target_gene_umap_coupling(adata, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_Z_disc')
test_coupling_decoupling_ks(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'target_genes_Z_disc')

## SR target genes:  "JPH2", "CASQ", "FSD2"
os.makedirs(f'{figure_path}/followup_genes', exist_ok=True)
target_genes = ["JPH2", "CASQ1", "FSD2"]
plot_chat_uhat_shat_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'followup_genes')
plot_decoupling_coupling_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'followup_genes')
plot_target_gene_umap_coupling(adata, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'followup_genes')
test_coupling_decoupling_ks(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'followup_genes')
plot_rho_vs_time_by_coupling(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'followup_genes')
plot_kc_vs_time_by_coupling(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'followup_genes')

## Targets from the analysis of decoupling between Type1s and Type1
# Sarcomere "JPH2", "MYOZ3", "BIN1", 
# Chromatin regulator "MTF2", "USP16", "MBTD1", 
# Von Willibrant factor "HMCN2", "ITIH5", "COL6A3"
os.makedirs(f'{figure_path}/followup_genes_decoupling', exist_ok=True)
target_genes = ["JPH2", "MYOZ3", "BIN1", "MTF2", "USP16", "MBTD1", "HMCN2", "ITIH5", "COL6A3"]
plot_decoupling_coupling_vs_time_by_celltype(_adata_target, target_genes, key, figure_path, dataset, output_subdir = 'followup_genes_decoupling')
plot_decoupling_coupling_vs_time(_adata_target, target_genes, key, figure_path, dataset, group_key='group', output_subdir = 'followup_genes')

##################################
## remake _adata_target to have all cell types
del _adata_target
gc.collect()

adata = sc.read_h5ad(f'{data_path}/out_multiome.h5ad')

z = adata.obsm[f'{key}_z']
t = adata.obs[f'{key}_time'].to_numpy()
rho = adata.layers[f'{key}_rho']
kc = adata.layers[f'{key}_kc']
adata.layers[f'{key}_decoupling'] = adata.layers[f'{key}_kc'] - adata.layers[f'{key}_rho']
adata.layers[f'{key}_coupling'] = adata.layers[f'{key}_kc'] + adata.layers[f'{key}_rho'] - 1

_target_gene_clusters = ['Type_1', 'Type_1s', 'Type_2a', 'Type_2x', 'Type_2_GALNTL6', 'Type_2_ANKRD1', 'Mixed']
_groups = ['HFPEF', 'No-HFPEF', 'HFPEF-followup']

_adata_target = adata[adata.obs['sct.coarse'].isin(_target_gene_clusters) & adata.obs['group'].isin(_groups)].copy()

##########################################
##########################################
## testing for patterns in priming:

## Test each gene's decoupling constant for spatial autocorrelation in UMAP space
## (i.e. does decoupling vary smoothly across the UMAP rather than being randomly
## scattered across cells?) using Moran's I.

# os.makedirs(f'{figure_path}/moran_decoupling', exist_ok=True)

# sc.pp.neighbors(_adata_target, use_rep='X_umap', n_neighbors=30, key_added='umap_neighbors')
# umap_graph = _adata_target.obsp['umap_neighbors_connectivities']

# moran_genes = _adata_target.var_names[_adata_target.var[f'{key}_velocity_genes']]

# decoupling = _adata_target[:, moran_genes].layers[f'{key}_decoupling']
# decoupling = np.asarray(decoupling.toarray() if sp.issparse(decoupling) else decoupling).T  # genes x cells

# df_moran_decoupling = pd.DataFrame({
#     'gene': moran_genes,
#     'morans_i': sc.metrics.morans_i(umap_graph, decoupling),
# }).sort_values('morans_i', ascending=False)
# df_moran_decoupling.to_csv(os.path.join(figure_path, 'moran_decoupling', f'{dataset}_moran_decoupling_umap_{key}.csv'), index=False)

# top_moran_genes = df_moran_decoupling['gene'].head(7).tolist()
# plot_target_gene_umap_coupling(adata, top_moran_genes, key, figure_path, dataset, group_key='group', output_subdir='moran_decoupling')

###
df_decoupling_type1s_v_type1= pd.read_csv(
    os.path.join(figure_path, 'Type1s_v_Type1_HFPEF_and_noHFPEF', f'{dataset}_coupling_decoupling_fractions_{key}.csv'))
top_decoupled_genes = df_decoupling_type1s_v_type1.loc[
    (df_decoupling_type1s_v_type1['frac_decoupled_low_transcription_diff'].abs() > 0.3) |
    (df_decoupling_type1s_v_type1['frac_decoupled_high_transcription_diff'].abs() > 0.3),
    'gene'
].tolist()

os.makedirs(f'{figure_path}/decoupled_genes_type1s_v_type1', exist_ok=True)
plot_target_gene_umap_coupling(adata, top_decoupled_genes, key, figure_path, dataset, group_key='group', output_subdir='decoupled_genes_type1s_v_type1')

