"""
Central path configuration for the RNA+ATAC data-prep pipeline.

Every script in rna_prep/ and analysis/ imports its paths from here instead of
hardcoding them. If you move this repo, only this file needs to change.

`data/` contains symlinks to the already-computed outputs of the original
messy pipeline (see ../README.md), so the analysis script works immediately
without re-running the multi-day prep steps. If you re-run rna_prep stages,
they read and write through those same symlinks -- which means a real re-run
overwrites the original repo's files. See the "Re-running a stage" note in
README.md before doing that.
"""

from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent
DATA_DIR = REPO_ROOT / "data"

# ---------------------------------------------------------------------------
# Stage 1: RNA alignment (external Nextflow pipeline, not part of this repo).
# Symlinked at data/starsolo -> original rna/alignment/results/starsolo
# ---------------------------------------------------------------------------
STARSOLO_DIR = DATA_DIR / "starsolo"

# ---------------------------------------------------------------------------
# Stage 2: Seurat metadata/embeddings extraction (01_extract_seurat_metadata.R)
# Symlinked at data/rna_output -> original rna/output
# ---------------------------------------------------------------------------
RNA_OUTPUT_DIR = DATA_DIR / "rna_output"
METADATA_CSV = RNA_OUTPUT_DIR / "metadata.csv"
UMAP_EMBEDDINGS_CSV = RNA_OUTPUT_DIR / "UMAP_embeddings.csv"
HARMONY_EMBEDDINGS_CSV = RNA_OUTPUT_DIR / "harmony_embeddings.csv"
VARIABLE_GENES_TXT = RNA_OUTPUT_DIR / "variable_genes.txt"
RNA_COUNTS_MTX_DIR = RNA_OUTPUT_DIR / "mtx"  # written by stage 2, pass 2 only

# ---------------------------------------------------------------------------
# Stages 3-6: ATAC links, multiome AnnData build, WNN neighbors.
# Symlinked at data/prep_output -> original rna/prep_rna/output
# ---------------------------------------------------------------------------
PREP_OUTPUT_DIR = DATA_DIR / "prep_output"
ANNOTATIONS_TSV = PREP_OUTPUT_DIR / "annotations.tsv"
LINKS_BEDPE_RAW = PREP_OUTPUT_DIR / "links.bedpe"  # intermediate, before peak-name reformatting
LINKS_BEDPE = PREP_OUTPUT_DIR / "links_modified.bedpe"  # final, what stage 4 reads
FILTERED_CELLS_TXT = PREP_OUTPUT_DIR / "filtered_cells.txt"
SCT_COARSE_TXT = PREP_OUTPUT_DIR / "sct.coarse.txt"
SHARED_NUCLEI_CSV = PREP_OUTPUT_DIR / "shared_nuclei.csv"
ATAC_MATRIX_DIR = PREP_OUTPUT_DIR / "atac_matrix"
WNN_DIR = PREP_OUTPUT_DIR / "wnn"
NN_IDX_TXT = WNN_DIR / "nn_idx.txt"
NN_DIST_TXT = WNN_DIR / "nn_dist.txt"
NN_CELL_NAMES_TXT = WNN_DIR / "nn_cell_names.txt"

MULTIOME_DIR = PREP_OUTPUT_DIR / "multiome"
ADATA_RNA_H5AD = MULTIOME_DIR / "adata_rna.h5ad"
ADATA_ATAC_H5AD = MULTIOME_DIR / "adata_atac.h5ad"

# Checkpoints written by 03_build_multiome_anndata_pass1.py and consumed by
# 07_build_multiome_anndata_pass2.py, so the expensive per-library STARsolo
# load and peak aggregation only happen once (the original script re-did them
# on every manual re-run).
ADATA_RNA_PASS1_H5AD = MULTIOME_DIR / "adata_rna.pass1.h5ad"
ADATA_ATAC_PASS1_H5AD = MULTIOME_DIR / "adata_atac.pass1.h5ad"

# ---------------------------------------------------------------------------
# External inputs that live outside this repo and are not owned by it.
# See external_inputs.md for what each one is and who owns it.
# ---------------------------------------------------------------------------
MAYA_SEURAT_RDS = Path(
    "/nfs/turbo/umms-scjp-pfizer/maya-work/human/archive/"
    "integrated.multiome-lenient-and-rna-morefilters-all-SCTransform_mito_exon."
    "HarmonyIntegration.fine.with.meta.rds"
)

# Per-cluster peak-gene link files (annotations.tsv + bedpe sources), one pair
# per cluster, produced by arushiv's own copy of the link-prep pipeline.
ARUSHI_ATAC_LINKS_DIR = Path(
    "/scratch/scjp_root/scjp99/arushiv/pfizer_hfpef/multivelo/"
    "multivelo_by_cluster_on_starsolo/results/prep"
)

# ATAC peak-by-cell count matrix used for peak aggregation in stage 4.
ARUSHI_ATAC_PEAK_MATRIX_H5AD = Path(
    "/gpfs/accounts/scjp_root/scjp99/arushiv/pfizer_hfpef/multivelo/"
    "multivelo_by_cluster_on_starsolo/data/pf.coarse.clust.batch.repq0.05.peak_mat.h5ad"
)

# ATAC peak-by-cell count matrix used to build the raw mtx/ for WNN (stage 5).
# NOTE: same filename as ARUSHI_ATAC_PEAK_MATRIX_H5AD above but a *different*
# path/pipeline run (snapatac2 vs cellbender-based peak calling). This was
# never reconciled in the original repo -- confirm with arushiv which is
# authoritative before treating them as interchangeable.
ARUSHI_SNAPATAC2_PEAK_MATRIX_H5AD = Path(
    "/gpfs/accounts/scjp_root/scjp99/arushiv/pfizer_hfpef/arushi-work/atac/"
    "snapatac2_peaks/results/snap/pf.coarse.clust.batch.repq0.05.peak_mat.h5ad"
)

# ---------------------------------------------------------------------------
# Analysis-stage outputs (mvv_HFPEF_multiome.py), unchanged from the original.
# ---------------------------------------------------------------------------
ANALYSIS_OUTPUT_DIR = REPO_ROOT / "output"
