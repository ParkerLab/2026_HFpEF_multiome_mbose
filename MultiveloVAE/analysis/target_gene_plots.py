"""Plotting and testing helpers for target-gene chromatin/RNA velocity analysis."""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import scipy.sparse as sp
from scipy.stats import ks_2samp

# Embed real font outlines (TrueType) instead of matplotlib's default Type 3
# bitmaps, so PDF text stays selectable/searchable in viewers like Acrobat.
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42

# Maps raw `group` values to display labels for plot titles/legends; filtering still
# uses the raw adata.obs['group'] values (e.g. 'No-HFPEF').
CONDITION_LABELS = {'No-HFPEF': 'Healthy Control'}


def plot_chat_uhat_shat_vs_time(adata, target_genes, key, figure_path, dataset,
                                group_key='group',
                                cluster_key='sct.coarse',
                                cell_type_groups=(('Type_1', 'Type_1s'), ('Type_1',), ('Type_1s',)),
                                conditions=('No-HFPEF', 'HFPEF'),
                                s=5, alpha=0.5, fontsize=14, dpi=150,
                                cmap='coolwarm',
                                output_subdir='target_genes'):
    layers = {'chromatin': f'{key}_chat', 'unspliced': f'{key}_uhat', 'spliced': f'{key}_shat'}
    color_layers = {'coupling': f'{key}_coupling', 'decoupling': f'{key}_decoupling'}
    time = adata.obs[f'{key}_time'].to_numpy()
    clusters = adata.obs[cluster_key].to_numpy()
    for cell_types in cell_type_groups:
        cell_type_label = '_'.join(cell_types)
        cell_type_mask = np.isin(clusters, cell_types)
        for gene in target_genes:
            if gene not in adata.var_names:
                print(f"Warning: {gene} not found in adata")
                continue
            gene_idx = adata.var_names.get_loc(gene)
            for color_label, color_layer_name in color_layers.items():
                color_vals = adata.layers[color_layer_name][:, gene_idx]
                if sp.issparse(color_vals):
                    color_vals = color_vals.toarray().flatten()
                else:
                    color_vals = np.asarray(color_vals).flatten()
                vmax = np.nanmax(np.abs(color_vals[cell_type_mask]))
                vmin = -vmax
                nrows = len(layers)
                ncols = len(conditions)
                fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3 * nrows),
                                          sharex=True, sharey='row')
                scatter_plot = None
                for row, (layer_label, layer_name) in enumerate(layers.items()):
                    vals = adata.layers[layer_name][:, gene_idx]
                    if sp.issparse(vals):
                        vals = vals.toarray().flatten()
                    else:
                        vals = np.asarray(vals).flatten()
                    for col, cond in enumerate(conditions):
                        ax = axes[row, col]
                        mask = cell_type_mask & (adata.obs[group_key] == cond).values
                        scatter_plot = ax.scatter(time[mask], vals[mask], c=color_vals[mask], s=s, alpha=alpha,
                                                   cmap=cmap, vmin=vmin, vmax=vmax, rasterized=True)
                        ax.set_xticks([])
                        ax.set_yticks([])
                        if row == 0:
                            ax.set_title(CONDITION_LABELS.get(cond, cond), fontsize=fontsize)
                        if col == 0:
                            ax.set_ylabel(layer_label, fontsize=fontsize - 2)
                        if row == nrows - 1:
                            ax.set_xlabel(f'{key}_time', fontsize=fontsize - 2)
                fig.suptitle(f'{gene} ({cell_type_label})', fontsize=fontsize + 4)
                plt.tight_layout()
                cbar = fig.colorbar(scatter_plot, ax=axes.ravel().tolist(), label=color_label, fraction=0.02, pad=0.02)
                cbar.set_ticks([])
                fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{cell_type_label}_{color_label}_chat_uhat_shat_vs_time_{key}.png'), dpi=dpi, bbox_inches='tight')
                fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{cell_type_label}_{color_label}_chat_uhat_shat_vs_time_{key}.pdf'), dpi=dpi, bbox_inches='tight')
                plt.close(fig)


def plot_kc_rho_velocity_vs_time(adata, target_genes, key, figure_path, dataset,
                                 group_key='group',
                                 cluster_key='sct.coarse',
                                 conditions=('No-HFPEF', 'HFPEF', 'HFPEF-followup'),
                                 s=5, alpha=0.5, fontsize=14, dpi=150,
                                 output_subdir='target_genes'):
    layers = {'chromatin state': f'{key}_kc', 'transcription rate': f'{key}_rho', 'velocity': f'{key}_velocity'}
    time = adata.obs[f'{key}_time'].to_numpy()
    clusters = adata.obs[cluster_key]
    cluster_order = list(clusters.cat.categories) if hasattr(clusters, 'cat') else sorted(clusters.unique())
    okabe_ito = ['#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7', '#000000']
    palette = [okabe_ito[i % len(okabe_ito)] for i in range(len(cluster_order))]
    color_map = dict(zip(cluster_order, palette))
    clusters = clusters.to_numpy()
    for gene in target_genes:
        if gene not in adata.var_names:
            print(f"Warning: {gene} not found in adata")
            continue
        gene_idx = adata.var_names.get_loc(gene)
        nrows = len(layers)
        ncols = len(conditions)
        fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3 * nrows),
                                  sharex=True, sharey='row')
        for col, cond in enumerate(conditions):
            axes[0, col].set_title(CONDITION_LABELS.get(cond, cond), fontsize=fontsize)
        for row, (layer_label, layer_name) in enumerate(layers.items()):
            vals = adata.layers[layer_name][:, gene_idx]
            if sp.issparse(vals):
                vals = vals.toarray().flatten()
            else:
                vals = np.asarray(vals).flatten()
            for col, cond in enumerate(conditions):
                ax = axes[row, col]
                mask = (adata.obs[group_key] == cond).values
                for cluster in cluster_order:
                    cmask = mask & (clusters == cluster)
                    ax.scatter(time[cmask], vals[cmask], s=s, alpha=alpha,
                               color=color_map[cluster], label=cluster, rasterized=True)
                if col == 0:
                    ax.set_ylabel(layer_label, fontsize=fontsize - 2)
                if row == nrows - 1:
                    ax.set_xlabel(f'{key}_time', fontsize=fontsize - 2)
        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(handles, labels, title=cluster_key, bbox_to_anchor=(1.01, 0.5),
                  loc='center left', fontsize=fontsize - 4, markerscale=2)
        fig.suptitle(gene, fontsize=fontsize + 4)
        plt.tight_layout()
        fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_kc_rho_velocity_vs_time_{key}.png'), dpi=dpi, bbox_inches='tight')
        fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_kc_rho_velocity_vs_time_{key}.pdf'), dpi=dpi, bbox_inches='tight')
        plt.close(fig)


def plot_decoupling_coupling_vs_time(adata, target_genes, key, figure_path, dataset,
                                     group_key='group',
                                     cluster_key='sct.coarse',
                                     cell_type_groups=(('Type_1', 'Type_1s'), ('Type_1',), ('Type_1s',)),
                                     conditions=('No-HFPEF', 'HFPEF'),
                                     s=5, alpha=0.5, fontsize=14, dpi=150,
                                     output_subdir='target_genes'):
    layers = {'decoupling': f'{key}_decoupling', 'coupling': f'{key}_coupling'}
    color_vec = [ '#0072b2', '#d55a26']
    condition_colors = dict(zip(conditions, color_vec))
    os.makedirs(os.path.join(figure_path, output_subdir), exist_ok=True)
    time = adata.obs[f'{key}_time'].to_numpy()
    clusters = adata.obs[cluster_key].to_numpy()
    for cell_types in cell_type_groups:
        cell_type_label = '_'.join(cell_types)
        cell_type_mask = np.isin(clusters, cell_types)
        for gene in target_genes:
            if gene not in adata.var_names:
                print(f"Warning: {gene} not found in adata")
                continue
            gene_idx = adata.var_names.get_loc(gene)
            for layer_label, layer_name in layers.items():
                vals = adata.layers[layer_name][:, gene_idx]
                if sp.issparse(vals):
                    vals = vals.toarray().flatten()
                else:
                    vals = np.asarray(vals).flatten()
                ncols = len(conditions) + 1
                width_ratios = [2] * len(conditions) + [1.5]
                fig, axes = plt.subplots(1, ncols, figsize=(7.5, 3), sharey=True,
                                          gridspec_kw={'width_ratios': width_ratios})
                for col, cond in enumerate(conditions):
                    ax = axes[col]
                    mask = cell_type_mask & (adata.obs[group_key] == cond).values
                    ax.scatter(time[mask], vals[mask], s=s, alpha=alpha,
                               color=condition_colors[cond], rasterized=True)
                    ax.set_title(CONDITION_LABELS.get(cond, cond), fontsize=fontsize)
                    ax.set_xlabel(f'{key}_time', fontsize=fontsize - 2)
                    if col == 0:
                        ax.set_ylabel(layer_label, fontsize=fontsize - 2)
                dax = axes[-1]
                for cond in conditions:
                    mask = cell_type_mask & (adata.obs[group_key] == cond).values
                    if mask.sum() > 1:
                        sns.kdeplot(y=vals[mask], ax=dax, color=condition_colors[cond],
                                     fill=False, alpha=1, label=CONDITION_LABELS.get(cond, cond), warn_singular=False)
                dax.set_title('density', fontsize=fontsize)
                dax.set_xlabel('')
                dax.set_yticks([])
                dax.legend(fontsize=fontsize - 6, bbox_to_anchor=(1.02, 1), loc='upper left', frameon=False)
                fig.suptitle(f'{gene} ({cell_type_label}) - {layer_label}', fontsize=fontsize + 4)
                plt.tight_layout()
                fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{cell_type_label}_{layer_label}_vs_time_{key}.png'), dpi=dpi, bbox_inches='tight')
                fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{cell_type_label}_{layer_label}_vs_time_{key}.pdf'), dpi=dpi, bbox_inches='tight')
                plt.close(fig)
                # Standalone density-only plot
                fig_density, ax_density = plt.subplots(1, 1, figsize=(1.8, 1.8))
                condition_vals = {}
                for cond in conditions:
                    mask = cell_type_mask & (adata.obs[group_key] == cond).values
                    condition_vals[cond] = vals[mask]
                    if mask.sum() > 1:
                        sns.kdeplot(x=vals[mask], ax=ax_density, color=condition_colors[cond],
                                     fill=False, alpha=1, label=CONDITION_LABELS.get(cond, cond), warn_singular=False)
                density_title = f'{gene}'
                if len(conditions) == 2:
                    group_a, group_b = condition_vals[conditions[0]], condition_vals[conditions[1]]
                    if len(group_a) > 1 and len(group_b) > 1:
                        _, ks_pvalue = ks_2samp(group_a, group_b)
                        density_title += f'\np = {ks_pvalue:.2e}'
                ax_density.set_title(density_title, fontsize=5)
                ax_density.set_xticks([-1, 0, 1])
                ax_density.tick_params(axis='x', labelsize=5)
                ax_density.set_yticks([])
                ax_density.set_ylabel('')
                ax_density.legend(fontsize=5, loc='upper left', frameon=False)
                plt.tight_layout()
                fig_density.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{cell_type_label}_{layer_label}_density_{key}.png'), dpi=dpi, bbox_inches='tight')
                fig_density.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{cell_type_label}_{layer_label}_density_{key}.pdf'), dpi=dpi, bbox_inches='tight')
                plt.close(fig_density)


def plot_decoupling_coupling_vs_time_by_celltype(adata, target_genes, key, figure_path, dataset,
                                                  cluster_key='sct.coarse',
                                                  cell_types=('Type_1', 'Type_1s'),
                                                  s=5, alpha=0.5, fontsize=14, dpi=150,
                                                  output_subdir='target_genes'):
    """Like plot_decoupling_coupling_vs_time, but compares cell types (Type_1 vs
    Type_1s) instead of conditions, pooling HFPEF and No-HFPEF cells together."""
    layers = {'decoupling': f'{key}_decoupling', 'coupling': f'{key}_coupling'}
    color_vec = ['#d54070ff', '#f96797ff']
    cell_type_colors = dict(zip(cell_types, color_vec))
    time = adata.obs[f'{key}_time'].to_numpy()
    clusters = adata.obs[cluster_key].to_numpy()
    ks_results = []
    for gene in target_genes:
        if gene not in adata.var_names:
            print(f"Warning: {gene} not found in adata")
            continue
        gene_idx = adata.var_names.get_loc(gene)
        for layer_label, layer_name in layers.items():
            vals = adata.layers[layer_name][:, gene_idx]
            if sp.issparse(vals):
                vals = vals.toarray().flatten()
            else:
                vals = np.asarray(vals).flatten()
            ncols = len(cell_types) + 1
            width_ratios = [2] * len(cell_types) + [1.5]
            fig, axes = plt.subplots(1, ncols, figsize=(7.5, 3), sharey=True,
                                      gridspec_kw={'width_ratios': width_ratios})
            for col, cell_type in enumerate(cell_types):
                ax = axes[col]
                mask = clusters == cell_type
                ax.scatter(time[mask], vals[mask], s=s, alpha=alpha,
                           color=cell_type_colors[cell_type], rasterized=True)
                ax.set_title(cell_type, fontsize=fontsize)
                ax.set_xlabel(f'{key}_time', fontsize=fontsize - 2)
                if col == 0:
                    ax.set_ylabel(layer_label, fontsize=fontsize - 2)
            dax = axes[-1]
            for cell_type in cell_types:
                mask = clusters == cell_type
                if mask.sum() > 1:
                    sns.kdeplot(y=vals[mask], ax=dax, color=cell_type_colors[cell_type],
                                 fill=False, alpha=1, label=cell_type, warn_singular=False)
            dax.set_title('density', fontsize=fontsize)
            dax.set_xlabel('')
            dax.set_yticks([])
            dax.legend(fontsize=fontsize - 6, bbox_to_anchor=(1.02, 1), loc='upper left', frameon=False)
            fig.suptitle(f'{gene} (all conditions) - {layer_label}', fontsize=fontsize + 4)
            plt.tight_layout()
            fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{layer_label}_vs_time_{key}_by_celltype.png'), dpi=dpi, bbox_inches='tight')
            fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{layer_label}_vs_time_{key}_by_celltype.pdf'), dpi=dpi, bbox_inches='tight')
            plt.close(fig)
            # Standalone density-only plot
            fig_density, ax_density = plt.subplots(1, 1, figsize=(1.8, 1.8))
            cell_type_vals = {}
            for cell_type in cell_types:
                mask = clusters == cell_type
                cell_type_vals[cell_type] = vals[mask]
                if mask.sum() > 1:
                    sns.kdeplot(x=vals[mask], ax=ax_density, color=cell_type_colors[cell_type],
                                 fill=False, alpha=1, label=cell_type, warn_singular=False)
            density_title = f'{gene}'
            if len(cell_types) == 2:
                group_a, group_b = cell_type_vals[cell_types[0]], cell_type_vals[cell_types[1]]
                if len(group_a) > 1 and len(group_b) > 1:
                    ks_stat, ks_pvalue = ks_2samp(group_a, group_b)
                    if ks_pvalue == 0:
                        pvalue_str = 'p < 2.23e-308'
                    else:
                        pvalue_str = f'p = {ks_pvalue:.2e}'
                    ks_results.append({
                        'gene': gene,
                        'layer': layer_label,
                        'cell_type_a': cell_types[0],
                        'cell_type_b': cell_types[1],
                        'n_a': len(group_a),
                        'n_b': len(group_b),
                        'ks_statistic': ks_stat,
                        'p_value': ks_pvalue,
                    })
                    density_title += f'\n{pvalue_str}'
            ax_density.set_title(density_title, fontsize=5)
            ax_density.set_xlabel(layer_label, fontsize=5)
            ax_density.set_xlim(-1.2, 1.2)
            ax_density.tick_params(axis='x', labelsize=5)
            ax_density.set_yticks([])
            ax_density.set_ylabel('')
            ax_density.legend(fontsize=5, loc='upper left', frameon=False)
            plt.tight_layout()
            fig_density.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{layer_label}_density_{key}_by_celltype.png'), dpi=dpi, bbox_inches='tight')
            fig_density.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{layer_label}_density_{key}_by_celltype.pdf'), dpi=dpi, bbox_inches='tight')
            plt.close(fig_density)
    df_ks_results = pd.DataFrame(ks_results)
    out_dir = os.path.join(figure_path, output_subdir)
    os.makedirs(out_dir, exist_ok=True)
    df_ks_results.to_csv(os.path.join(out_dir, f'{dataset}_decoupling_coupling_ks_test_{key}_by_celltype.csv'), index=False)
    return df_ks_results


def plot_rho_vs_time_by_celltype(adata, target_genes, key, figure_path, dataset,
                                 group_key='group',
                                 cluster_key='sct.coarse',
                                 cell_type_groups=(('Type_1', 'Type_1s'),),
                                 conditions=('No-HFPEF', 'HFPEF', 'HFPEF-followup'),
                                 s=5, alpha=0.5, fontsize=14, dpi=150,
                                 output_subdir='target_genes'):
    from mpl_toolkits.axes_grid1 import make_axes_locatable
    layer_name = f'{key}_rho'
    time = adata.obs[f'{key}_time'].to_numpy()
    clusters = adata.obs[cluster_key].to_numpy()
    okabe_ito = ['#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7', '#000000']
    for gene in target_genes:
        if gene not in adata.var_names:
            print(f"Warning: {gene} not found in adata")
            continue
        gene_idx = adata.var_names.get_loc(gene)
        vals = adata.layers[layer_name][:, gene_idx]
        if sp.issparse(vals):
            vals = vals.toarray().flatten()
        else:
            vals = np.asarray(vals).flatten()
        nrows = len(cell_type_groups)
        ncols = len(conditions)
        fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3 * nrows),
                                  sharex=True, sharey='row')
        if nrows == 1:
            axes = axes.reshape(1, ncols)
        for col, cond in enumerate(conditions):
            axes[0, col].set_title(CONDITION_LABELS.get(cond, cond), fontsize=fontsize)
        for row, cell_types in enumerate(cell_type_groups):
            for col, cond in enumerate(conditions):
                ax = axes[row, col]
                cond_mask = (adata.obs[group_key] == cond).values
                dax = make_axes_locatable(ax).append_axes("right", size="25%", pad=0.1, sharey=ax)
                for i, cell_type in enumerate(cell_types):
                    cmask = cond_mask & (clusters == cell_type)
                    ax.scatter(time[cmask], vals[cmask], s=s, alpha=alpha,
                               color=okabe_ito[i % len(okabe_ito)], label=cell_type, rasterized=True)
                    if cmask.sum() > 1:
                        sns.kdeplot(y=vals[cmask], ax=dax, color=okabe_ito[i % len(okabe_ito)],
                                     fill=True, alpha=alpha, warn_singular=False)
                dax.set_xlabel('')
                dax.set_ylabel('')
                dax.set_xticks([])
                dax.tick_params(labelleft=False)
                for spine in ('top', 'right'):
                    dax.spines[spine].set_visible(False)
                if col == 0:
                    ax.set_ylabel('/'.join(cell_types), fontsize=fontsize - 2)
                if row == nrows - 1:
                    ax.set_xlabel(f'{key}_time', fontsize=fontsize - 2)
            if len(cell_types) > 1:
                handles, labels = axes[row, -1].get_legend_handles_labels()
                fig.legend(handles, labels, fontsize=fontsize - 6, markerscale=2,
                           bbox_to_anchor=(1.0, 1 - (row + 0.5) / nrows), loc='center left')
        fig.suptitle(gene, fontsize=fontsize + 4)
        plt.tight_layout()
        fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_rho_vs_time_by_celltype_{key}.png'), dpi=dpi, bbox_inches='tight')
        fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_rho_vs_time_by_celltype_{key}.pdf'), dpi=dpi, bbox_inches='tight')
        plt.close(fig)


def plot_rho_vs_time_by_coupling(adata, target_genes, key, figure_path, dataset,
                                 group_key='group',
                                 cluster_key='sct.coarse',
                                 cell_type_groups=(('Type_1', 'Type_1s'),),
                                 conditions=('No-HFPEF', 'HFPEF'),
                                 s=5, alpha=0.5, fontsize=14, dpi=150,
                                 cmap='coolwarm',
                                 output_subdir='target_genes'):
    rho_layer_name = f'{key}_rho'
    coupling_layer_name = f'{key}_coupling'
    time = adata.obs[f'{key}_time'].to_numpy()
    clusters = adata.obs[cluster_key].to_numpy()
    for cell_types in cell_type_groups:
        cell_type_label = '_'.join(cell_types)
        cell_type_mask = np.isin(clusters, cell_types)
        for gene in target_genes:
            if gene not in adata.var_names:
                print(f"Warning: {gene} not found in adata")
                continue
            gene_idx = adata.var_names.get_loc(gene)
            rho_vals = adata.layers[rho_layer_name][:, gene_idx]
            if sp.issparse(rho_vals):
                rho_vals = rho_vals.toarray().flatten()
            else:
                rho_vals = np.asarray(rho_vals).flatten()
            coupling_vals = adata.layers[coupling_layer_name][:, gene_idx]
            if sp.issparse(coupling_vals):
                coupling_vals = coupling_vals.toarray().flatten()
            else:
                coupling_vals = np.asarray(coupling_vals).flatten()
            vmax = np.nanmax(np.abs(coupling_vals[cell_type_mask]))
            vmin = -vmax
            ncols = len(conditions)
            fig, axes = plt.subplots(1, ncols, figsize=(2.5 * ncols, 2.7), sharex=True, sharey=True)
            scatter_plot = None
            for col, cond in enumerate(conditions):
                ax = axes[col]
                mask = cell_type_mask & (adata.obs[group_key] == cond).values
                order = np.argsort(np.abs(coupling_vals[mask]))
                scatter_plot = ax.scatter(time[mask][order], rho_vals[mask][order], c=coupling_vals[mask][order],
                                           s=s, alpha=alpha, cmap=cmap, vmin=vmin, vmax=vmax, rasterized=True)
                ax.set_title(CONDITION_LABELS.get(cond, cond), fontsize=fontsize)
                ax.set_xlabel(f'Time', fontsize=fontsize - 2)
                ax.set_xticks([])
                if col == 0:
                    ax.set_ylabel('Transcription Rate', fontsize=fontsize - 2)
            plt.tight_layout()
            fig.colorbar(scatter_plot, ax=axes.tolist(), label='Coupling', fraction=0.02, pad=0.02)
            fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{cell_type_label}_rho_vs_time_coupling_{key}.png'), dpi=dpi, bbox_inches='tight')
            fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{cell_type_label}_rho_vs_time_coupling_{key}.pdf'), dpi=dpi, bbox_inches='tight')
            plt.close(fig)


def plot_kc_vs_time_by_coupling(adata, target_genes, key, figure_path, dataset,
                                group_key='group',
                                cluster_key='sct.coarse',
                                cell_type_groups=(('Type_1', 'Type_1s'),),
                                conditions=('No-HFPEF', 'HFPEF'),
                                s=5, alpha=0.5, fontsize=14, dpi=150,
                                cmap='coolwarm',
                                output_subdir='target_genes'):
    kc_layer_name = f'{key}_kc'
    coupling_layer_name = f'{key}_coupling'
    time = adata.obs[f'{key}_time'].to_numpy()
    clusters = adata.obs[cluster_key].to_numpy()
    for cell_types in cell_type_groups:
        cell_type_label = '_'.join(cell_types)
        cell_type_mask = np.isin(clusters, cell_types)
        for gene in target_genes:
            if gene not in adata.var_names:
                print(f"Warning: {gene} not found in adata")
                continue
            gene_idx = adata.var_names.get_loc(gene)
            kc_vals = adata.layers[kc_layer_name][:, gene_idx]
            if sp.issparse(kc_vals):
                kc_vals = kc_vals.toarray().flatten()
            else:
                kc_vals = np.asarray(kc_vals).flatten()
            coupling_vals = adata.layers[coupling_layer_name][:, gene_idx]
            if sp.issparse(coupling_vals):
                coupling_vals = coupling_vals.toarray().flatten()
            else:
                coupling_vals = np.asarray(coupling_vals).flatten()
            vmax = np.nanmax(np.abs(coupling_vals[cell_type_mask]))
            vmin = -vmax
            ncols = len(conditions)
            fig, axes = plt.subplots(1, ncols, figsize=(2 * ncols, 2.7), sharex=True, sharey=True)
            scatter_plot = None
            for col, cond in enumerate(conditions):
                ax = axes[col]
                mask = cell_type_mask & (adata.obs[group_key] == cond).values
                order = np.argsort(np.abs(coupling_vals[mask]))
                scatter_plot = ax.scatter(time[mask][order], kc_vals[mask][order], c=coupling_vals[mask][order],
                                           s=s, alpha=alpha, cmap=cmap, vmin=vmin, vmax=vmax, rasterized=True)
                ax.set_title(CONDITION_LABELS.get(cond, cond), fontsize=fontsize)
                ax.set_xlabel(f'{key}_time', fontsize=fontsize - 2)
                ax.set_xticks([])
                if col == 0:
                    ax.set_ylabel('chromatin state (kc)', fontsize=fontsize - 2)
            plt.tight_layout()
            fig.colorbar(scatter_plot, ax=axes.tolist(), label='coupling', fraction=0.02, pad=0.02)
            fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{cell_type_label}_kc_vs_time_coupling_{key}.png'), dpi=dpi, bbox_inches='tight')
            fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{cell_type_label}_kc_vs_time_coupling_{key}.pdf'), dpi=dpi, bbox_inches='tight')
            plt.close(fig)


def plot_velocity_vs_time_by_celltype(adata, target_genes, key, figure_path, dataset,
                                      group_key='group',
                                      cluster_key='sct.coarse',
                                      cell_type_groups=(('Type_1', 'Type_1s'), ('Type_2a',)),
                                      conditions=('No-HFPEF', 'HFPEF', 'HFPEF-followup'),
                                      s=5, alpha=0.5, fontsize=14, dpi=150,
                                      output_subdir='target_genes'):
    layer_name = f'{key}_velocity'
    time = adata.obs[f'{key}_time'].to_numpy()
    clusters = adata.obs[cluster_key].to_numpy()
    okabe_ito = ['#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7', '#000000']
    for gene in target_genes:
        if gene not in adata.var_names:
            print(f"Warning: {gene} not found in adata")
            continue
        gene_idx = adata.var_names.get_loc(gene)
        vals = adata.layers[layer_name][:, gene_idx]
        if sp.issparse(vals):
            vals = vals.toarray().flatten()
        else:
            vals = np.asarray(vals).flatten()
        nrows = len(cell_type_groups)
        ncols = len(conditions)
        fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3 * nrows),
                                  sharex=True, sharey='row')
        for col, cond in enumerate(conditions):
            axes[0, col].set_title(CONDITION_LABELS.get(cond, cond), fontsize=fontsize)
        for row, cell_types in enumerate(cell_type_groups):
            for col, cond in enumerate(conditions):
                ax = axes[row, col]
                cond_mask = (adata.obs[group_key] == cond).values
                for i, cell_type in enumerate(cell_types):
                    cmask = cond_mask & (clusters == cell_type)
                    ax.scatter(time[cmask], vals[cmask], s=s, alpha=alpha,
                               color=okabe_ito[i % len(okabe_ito)], label=cell_type, rasterized=True)
                if col == 0:
                    ax.set_ylabel('/'.join(cell_types), fontsize=fontsize - 2)
                if row == nrows - 1:
                    ax.set_xlabel(f'{key}_time', fontsize=fontsize - 2)
            if len(cell_types) > 1:
                handles, labels = axes[row, -1].get_legend_handles_labels()
                fig.legend(handles, labels, fontsize=fontsize - 6, markerscale=2,
                           bbox_to_anchor=(1.0, 1 - (row + 0.5) / nrows), loc='center left')
        fig.suptitle(gene, fontsize=fontsize + 4)
        plt.tight_layout()
        fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_velocity_vs_time_by_celltype_{key}.png'), dpi=dpi, bbox_inches='tight')
        fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_velocity_vs_time_by_celltype_{key}.pdf'), dpi=dpi, bbox_inches='tight')
        plt.close(fig)


def plot_target_gene_umap_coupling(adata, target_genes, key, figure_path, dataset,
                                   group_key='group',
                                   conditions=('No-HFPEF', 'HFPEF'),
                                   s=5, alpha=0.7, fontsize=14, dpi=150,
                                   cmap='coolwarm',
                                   output_subdir='target_genes'):
    color_layers = {'coupling': f'{key}_coupling', 'decoupling': f'{key}_decoupling'}
    umap_coords = adata.obsm['X_umap']
    for gene in target_genes:
        if gene not in adata.var_names:
            print(f"Warning: {gene} not found in adata")
            continue
        gene_idx = adata.var_names.get_loc(gene)
        for color_label, color_layer_name in color_layers.items():
            color_vals = adata.layers[color_layer_name][:, gene_idx]
            if sp.issparse(color_vals):
                color_vals = color_vals.toarray().flatten()
            else:
                color_vals = np.asarray(color_vals).flatten()
            vmax = np.nanmax(np.abs(color_vals))
            vmin = -vmax
            ncols = len(conditions)
            fig, axes = plt.subplots(1, ncols, figsize=(4 * ncols, 4), sharex=True, sharey=True)
            scatter_plot = None
            for col, cond in enumerate(conditions):
                ax = axes[col]
                mask = (adata.obs[group_key] == cond).values
                scatter_plot = ax.scatter(umap_coords[mask, 0], umap_coords[mask, 1], c=color_vals[mask],
                                           s=s, alpha=alpha, cmap=cmap, vmin=vmin, vmax=vmax, rasterized=True)
                ax.set_title(CONDITION_LABELS.get(cond, cond), fontsize=fontsize)
                ax.set_xticks([])
                ax.set_yticks([])
                if col == 0:
                    ax.set_ylabel('UMAP2', fontsize=fontsize - 2)
                ax.set_xlabel('UMAP1', fontsize=fontsize - 2)
            fig.suptitle(gene, fontsize=fontsize + 4)
            plt.tight_layout()
            fig.colorbar(scatter_plot, ax=axes.tolist(), label=color_label, fraction=0.02, pad=0.02)
            fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{color_label}_umap_{key}.png'), dpi=dpi, bbox_inches='tight')
            fig.savefig(os.path.join(figure_path, output_subdir, f'{dataset}_{gene}_{color_label}_umap_{key}.pdf'), dpi=dpi, bbox_inches='tight')
            plt.close(fig)


def test_coupling_decoupling_ks(adata, target_genes, key, figure_path, dataset,
                                group_key='group',
                                cluster_key='sct.coarse',
                                cell_type_groups=(('Type_1',), ('Type_1s',), ('Type_1', 'Type_1s')),
                                contrasts=(('No-HFPEF', 'HFPEF'), ('HFPEF', 'HFPEF-followup')),
                                output_subdir='target_genes'):
    layers = {'coupling': f'{key}_coupling', 'decoupling': f'{key}_decoupling'}
    clusters = adata.obs[cluster_key].to_numpy()
    results = []
    for gene in target_genes:
        if gene not in adata.var_names:
            print(f"Warning: {gene} not found in adata")
            continue
        gene_idx = adata.var_names.get_loc(gene)
        for layer_label, layer_name in layers.items():
            vals = adata.layers[layer_name][:, gene_idx]
            if sp.issparse(vals):
                vals = vals.toarray().flatten()
            else:
                vals = np.asarray(vals).flatten()
            for cell_types in cell_type_groups:
                cell_type_label = '_'.join(cell_types)
                cell_type_mask = np.isin(clusters, cell_types)
                for control_group, case_group in contrasts:
                    control_mask = cell_type_mask & (adata.obs[group_key] == control_group).values
                    case_mask = cell_type_mask & (adata.obs[group_key] == case_group).values
                    control_vals = vals[control_mask]
                    case_vals = vals[case_mask]
                    if len(control_vals) == 0 or len(case_vals) == 0:
                        continue
                    statistic, pvalue = ks_2samp(case_vals, control_vals)
                    results.append({
                        'gene': gene,
                        'layer': layer_label,
                        'cell_types': cell_type_label,
                        'contrast': f'{case_group}_v_{control_group}',
                        'n_control': len(control_vals),
                        'n_case': len(case_vals),
                        'ks_statistic': statistic,
                        'p_value': pvalue,
                    })
    df_results = pd.DataFrame(results)
    out_dir = os.path.join(figure_path, output_subdir)
    os.makedirs(out_dir, exist_ok=True)
    df_results.to_csv(os.path.join(out_dir, f'{dataset}_coupling_decoupling_ks_test_{key}.csv'), index=False)
    return df_results
