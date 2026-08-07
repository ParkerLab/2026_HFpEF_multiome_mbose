#!/usr/bin/env python
"""
Stage 4, pass 2: finish building the multiome AnnData objects using the WNN
neighbor graph from 06_seurat_wnn.R (chromatin accessibility gets smoothed
over each cell's nearest neighbors before it's usable as a MultiVelo input).

Requires 03_build_multiome_anndata_pass1.py's checkpoints and the wnn/
outputs from stages 5-6 to already exist.

Run inside the multivelovae container:
  singularity shell -B /nfs:/nfs docker://ncarrut/multivelovae:20260404
  python rna_prep/07_build_multiome_anndata_pass2.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import multivelovae as vv

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

adata_rna = sc.read_h5ad(config.ADATA_RNA_PASS1_H5AD)
adata_atac = sc.read_h5ad(config.ADATA_ATAC_PASS1_H5AD)

nn_idx = np.loadtxt(config.NN_IDX_TXT, delimiter=",")
nn_dist = np.loadtxt(config.NN_DIST_TXT, delimiter=",")
nn_cell_names = list(pd.read_csv(config.NN_CELL_NAMES_TXT, header=None)[0])

# nn_cell_names is in Seurat's original-rds-rowname ("old_barcode") space, in
# the same cell order as adata_atac.obs_names (both trace back to
# filtered_cells.txt) -- confirm that before trusting the neighbor indices.
nuclei = pd.read_csv(config.METADATA_CSV, index_col=0)
nuclei["barcodename"] = nuclei["library"] + ".:" + nuclei["atac"]
nuclei["old_barcode"] = nuclei.index
ordered_nuclei = nuclei.set_index("barcodename").loc[adata_atac.obs_names]
assert list(nn_cell_names) == list(ordered_nuclei["old_barcode"]), (
    "WNN cell order (data/prep_output/wnn/nn_cell_names.txt) doesn't match "
    "adata_atac.obs_names -- re-run 03_build_multiome_anndata_pass1.py and "
    "06_seurat_wnn.R together so filtered_cells.txt matches the current run."
)

adata_atac.obs["sct.coarse"] = ordered_nuclei["sct.coarse"]

# multivelovae's knn_smooth_chrom expects np.matrix to support .toarray()
if not hasattr(np.matrix, "toarray"):
    np.matrix.toarray = lambda self: np.asarray(self)

vv.model.knn_smooth_chrom(adata_atac, nn_idx, nn_dist)

adata_rna.write_h5ad(config.ADATA_RNA_H5AD)
adata_atac.write_h5ad(config.ADATA_ATAC_H5AD)
