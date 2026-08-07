#!/usr/bin/env Rscript
# Stage 6a: export raw RNA counts for the cells shared between RNA and ATAC
# (data/prep_output/shared_nuclei.csv, written by
# 03_build_multiome_anndata_pass1.py) as a 10x-style matrix, for
# 06_seurat_wnn.R to load alongside the ATAC matrix.
#
# Re-reads Maya's Seurat object because it's the only place the raw RNA
# counts live -- 01_extract_seurat_metadata.R only pulled out metadata and
# embeddings, not the count matrix.
#
# Run with:
#   singularity exec --bind /gpfs:/gpfs /nfs/mm-isilon/bioinfcore/ActiveProjects/ncarruth/singularity/images/shortcake_light.sif \
#     Rscript rna_prep/05_export_rna_counts_for_wnn.R

library(Seurat)
library(Matrix)

source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))), "..", "config.R"))

dir.create(RNA_COUNTS_MTX_DIR, recursive = TRUE, showWarnings = FALSE)

so <- readRDS(MAYA_SEURAT_RDS)

shared_nuclei <- read.csv(SHARED_NUCLEI_CSV, header = FALSE)
so@meta.data$barcode_name <- paste0(so@meta.data$library, ".:", so@meta.data$atac)
so <- subset(so, subset = barcode_name %in% shared_nuclei$V1)

DefaultAssay(so) <- "RNA"
mtx_path <- file.path(RNA_COUNTS_MTX_DIR, "matrix.mtx")
writeMM(GetAssayData(so, assay = "RNA", layer = "counts"), file = mtx_path)
system2("gzip", c("-f", mtx_path))
write.table(colnames(so), file = gzfile(file.path(RNA_COUNTS_MTX_DIR, "barcodes.tsv.gz")), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(rownames(so), file = gzfile(file.path(RNA_COUNTS_MTX_DIR, "features.tsv.gz")), quote = FALSE, row.names = FALSE, col.names = FALSE)
