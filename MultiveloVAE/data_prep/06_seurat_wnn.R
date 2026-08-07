#!/usr/bin/env Rscript
# Stage 6b: compute weighted nearest neighbors (WNN) across the RNA (Maya's
# harmony embedding) and ATAC (LSI) modalities, for the shared cell set. The
# neighbor graph is what 07_build_multiome_anndata_pass2.py uses to smooth
# chromatin accessibility per cell.
#
# We reuse Maya's existing harmony integration for the RNA side rather than
# re-running SCTransform/PCA/Harmony here, since that integration was already
# done and validated upstream.
#
# Run with:
#   singularity exec --bind /nfs:/nfs /nfs/mm-isilon/bioinfcore/ActiveProjects/ncarruth/singularity/images/shortcake_light.sif \
#     Rscript rna_prep/06_seurat_wnn.R

library(Seurat)
library(Signac)
library(tidyverse)
options(future.globals.maxSize = 20 * 1024^3)

source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))), "..", "config.R"))

dir.create(WNN_DIR, recursive = TRUE, showWarnings = FALSE)

barcodes <- read.delim(FILTERED_CELLS_TXT, header = FALSE, stringsAsFactors = FALSE)$V1

meta <- read.csv(METADATA_CSV)
meta$barcode_name <- paste0(meta$library, ".:", meta$atac)
meta <- meta %>% filter(barcode_name %in% barcodes)
ordered_orig_bc <- data.frame(barcode_name = barcodes) %>%
    left_join(meta, by = "barcode_name") %>%
    pull(X)

input.data <- Read10X(data.dir = RNA_COUNTS_MTX_DIR, gene.column = 1)
hspc <- CreateSeuratObject(counts = input.data[, ordered_orig_bc])
rownames(meta) <- meta$X
meta <- meta[colnames(hspc), , drop = FALSE]
stopifnot(all(rownames(meta) == colnames(hspc)))
hspc <- AddMetaData(hspc, metadata = meta)

he <- read.csv(HARMONY_EMBEDDINGS_CSV) %>% column_to_rownames("X")
he <- he[hspc@meta.data$X, ]
hspc[["Maya_harmony"]] <- CreateDimReducObject(
    embeddings = as.matrix(he),
    key        = "harmony_",
    assay      = DefaultAssay(hspc)
)

input.atac <- Read10X(data.dir = ATAC_MATRIX_DIR, gene.column = 1)
input.atac <- input.atac[, hspc@meta.data$barcode_name]
colnames(input.atac) <- colnames(hspc)
hspc[["ATAC"]] <- CreateAssayObject(counts = input.atac, min.cells = 1)
rm(input.data, input.atac); gc()

DefaultAssay(hspc) <- "ATAC"
hspc <- FindTopFeatures(hspc, min.cutoff = 5)
hspc <- RunTFIDF(hspc)
hspc <- RunSVD(hspc)
hspc <- RunUMAP(hspc, reduction = "lsi", dims = 2:30, reduction.name = "umap.atac", reduction.key = "atacUMAP_")

hspc <- FindMultiModalNeighbors(hspc, reduction.list = list("Maya_harmony", "lsi"), dims.list = list(1:30, 2:30), k.nn = 50)
hspc <- RunUMAP(hspc, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")

p1 <- DimPlot(hspc, reduction = "Maya_harmony", label = TRUE, label.size = 2.5, repel = TRUE, group.by = "sct.coarse") + NoLegend()
p2 <- DimPlot(hspc, reduction = "umap.atac", label = TRUE, label.size = 2.5, repel = TRUE, group.by = "sct.coarse") + NoLegend()
p3 <- DimPlot(hspc, reduction = "wnn.umap", label = TRUE, label.size = 2.5, repel = TRUE, group.by = "sct.coarse") + NoLegend()
ggsave(p1, file = file.path(WNN_DIR, "harmony_umap.png"))
ggsave(p2, file = file.path(WNN_DIR, "atac_umap.png"))
ggsave(p3, file = file.path(WNN_DIR, "wnn_umap.png"))

write.table(hspc@neighbors$weighted.nn@nn.idx, file.path(WNN_DIR, "nn_idx.txt"), sep = ",", row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(hspc@neighbors$weighted.nn@nn.dist, file.path(WNN_DIR, "nn_dist.txt"), sep = ",", row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(hspc@neighbors$weighted.nn@cell.names, file.path(WNN_DIR, "nn_cell_names.txt"), sep = ",", row.names = FALSE, col.names = FALSE, quote = FALSE)
