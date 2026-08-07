# Central path configuration for the R scripts in rna_prep/.
# Mirrors config.py -- keep the two in sync if paths change.
#
# `data/` contains symlinks to the already-computed outputs of the original
# pipeline (see ../README.md). Re-running a stage writes through those same
# symlinks, which overwrites the original repo's files -- see the
# "Re-running a stage" note in README.md before doing that.

REPO_ROOT <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))), ".."))
if (length(REPO_ROOT) == 0 || REPO_ROOT == "") {
  REPO_ROOT <- getwd()
}
DATA_DIR <- file.path(REPO_ROOT, "data")

# Stage 2 outputs (data/rna_output -> original rna/output)
RNA_OUTPUT_DIR <- file.path(DATA_DIR, "rna_output")
METADATA_CSV <- file.path(RNA_OUTPUT_DIR, "metadata.csv")
UMAP_EMBEDDINGS_CSV <- file.path(RNA_OUTPUT_DIR, "UMAP_embeddings.csv")
HARMONY_EMBEDDINGS_CSV <- file.path(RNA_OUTPUT_DIR, "harmony_embeddings.csv")
VARIABLE_GENES_TXT <- file.path(RNA_OUTPUT_DIR, "variable_genes.txt")
RNA_COUNTS_MTX_DIR <- file.path(RNA_OUTPUT_DIR, "mtx")

# Stages 3-6 outputs (data/prep_output -> original rna/prep_rna/output)
PREP_OUTPUT_DIR <- file.path(DATA_DIR, "prep_output")
FILTERED_CELLS_TXT <- file.path(PREP_OUTPUT_DIR, "filtered_cells.txt")
SCT_COARSE_TXT <- file.path(PREP_OUTPUT_DIR, "sct.coarse.txt")
SHARED_NUCLEI_CSV <- file.path(PREP_OUTPUT_DIR, "shared_nuclei.csv")
ATAC_MATRIX_DIR <- file.path(PREP_OUTPUT_DIR, "atac_matrix")
WNN_DIR <- file.path(PREP_OUTPUT_DIR, "wnn")

# External inputs -- see external_inputs.md for ownership/provenance.
MAYA_SEURAT_RDS <- "/nfs/turbo/umms-scjp-pfizer/maya-work/human/archive/integrated.multiome-lenient-and-rna-morefilters-all-SCTransform_mito_exon.HarmonyIntegration.fine.with.meta.rds"
