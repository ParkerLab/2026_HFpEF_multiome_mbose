#!/usr/bin/env python
"""
Stage 5: export arushiv's snapatac2 peak-by-cell matrix as a 10x-style
barcodes/features/matrix triplet, so Seurat's Read10X() can load it for the
WNN step (06_seurat_wnn.R).

In the original repo this step only existed as a stale, commented-out
snippet inside the R script (it also had a copy/paste bug that clobbered
barcodes.tsv with the features data) -- whatever was actually run to produce
the current atac_matrix/ directory diverged from that snippet. This is a
reconstruction based on what's actually in data/prep_output/atac_matrix/
today (gzipped 10x triplet, int32 counts, peaks x cells).

Run inside the multivelovae container:
  singularity exec -B /gpfs:/gpfs docker://ncarrut/multivelovae:20260404 \
    python rna_prep/04_prepare_atac_matrix_for_wnn.py
"""

import gzip
import sys
from pathlib import Path

import anndata as ad
import pandas as pd
from scipy.io import mmwrite

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

adata = ad.read_h5ad(config.ARUSHI_SNAPATAC2_PEAK_MATRIX_H5AD)
matrix = adata.X.astype("int32").T  # peaks x cells, as Read10X expects

config.ATAC_MATRIX_DIR.mkdir(parents=True, exist_ok=True)

pd.DataFrame(adata.obs_names).to_csv(
    config.ATAC_MATRIX_DIR / "barcodes.tsv.gz", index=False, header=False, compression="gzip"
)
pd.DataFrame({"peak": adata.var_names}).to_csv(
    config.ATAC_MATRIX_DIR / "features.tsv.gz", index=False, header=False, compression="gzip"
)
with gzip.open(config.ATAC_MATRIX_DIR / "matrix.mtx.gz", "wb") as f:
    mmwrite(f, matrix)
