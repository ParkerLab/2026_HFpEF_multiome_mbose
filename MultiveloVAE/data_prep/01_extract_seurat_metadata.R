#!/usr/bin/env Rscript
# Stage 1 of the RNA/ATAC prep pipeline.
#
# Pulls per-cell metadata, dimensionality-reduction embeddings, and the
# variable-gene list out of Maya's integrated Seurat object. These four
# outputs are the only things later stages need from that object; everything
# else in it (raw counts, graphs, etc.) is ignored.
#
# Run with:
#   singularity exec --bind /gpfs:/gpfs /nfs/mm-isilon/bioinfcore/ActiveProjects/ncarruth/singularity/images/shortcake_light.sif \
#     Rscript rna_prep/01_extract_seurat_metadata.R

library(Seurat)

source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))), "..", "config.R"))

dir.create(RNA_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

so <- readRDS(MAYA_SEURAT_RDS)

write.csv(so@meta.data, file = METADATA_CSV)

var_genes <- VariableFeatures(so)
write.table(var_genes, file = VARIABLE_GENES_TXT, row.names = FALSE, col.names = FALSE)

harmony_embeddings <- Embeddings(so, reduction = "HarmonyIntegration_reduction")
write.csv(harmony_embeddings, HARMONY_EMBEDDINGS_CSV)

umap_embeddings <- Embeddings(so, reduction = "HarmonyIntegration_umap_dim25")
write.csv(umap_embeddings, UMAP_EMBEDDINGS_CSV)
