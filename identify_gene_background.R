# Identify genes to test for differential expression in each cell type.
# For each cell type, we tested two contrasts: healthy control vs HFpEF and 
# HFpEF vs HFpEF-followup. Identify genes expressed in at least 10% of cells in 
# the groups for each contrast.

# Load libraries
library(tidyverse)
library(Seurat)
library(SingleCellExperiment)
library(argparse)
library(glue)
library(edgeR)
library(scuttle)
library(MAST)
set.seed(2024)

celltype <- gsub("_", "-", args$celltype) # celltype read in from command line
output <- glue("./gene_lists/{celltype}_gene_list.tsv")

# Define filtering threshold for gene expression
minCount <- 0.1

# Read in the Seurat object
seurat <- readRDS("./data/processed/multiome_seurat_object.rds")
rownames(seurat@assays$RNA@layers$counts) <-  rownames(seurat@assays$RNA@features)
colnames(seurat@assays$RNA@layers$counts) <- rownames(seurat@graphs[["SCT_snn"]])
rownames(seurat@meta.data) <- rownames(seurat@assays$RNA@cells)
seurat <- subset(seurat, modality == 'multiome')
counts <- seurat@assays$RNA@layers$counts
rownames(counts) <- rownames(seurat@assays$RNA@features)

metadata <- seurat@meta.data
metadata[["celltype"]] <- gsub("_", "-", metadata[["celltype"]])
metadata$cluster_id <- as.character(gsub("_", "-", metadata[["celltype"]]))
metadata$Sample <- as.character(gsub("_", "-", metadata[["Sample"]]))
metadata$Subject <- as.character(gsub("_", "-", metadata[["Subject"]]))
metadata$Batch <- as.character(metadata$batch_labels)
metadata$Batch <- gsub(" ", "", metadata$Batch)
metadata$Sex <- metadata$sex_label
metadata$BMI <- metadata$bmi
metadata$Age <- metadata$age

# Get genes expressed in at least 10% of cells in the Healthy control
# and HFpEF samples
# Subset to celltype and groups of interest
sce <- SingleCellExperiment(assays = list(counts = counts), colData = metadata)
sce <- sce[, !(sce$Sample %in% c("6721-NM-56"))]
sce <- sce[, sce$exp_label %in% c("A", "E", "F", "H")]
print(dim(sce))
sce <- sce[, sce[["celltype"]] == celltype]
# Assign group variable
sce$Group <- ifelse(sce$exp_label %in% c("A"), "Control", "HFpEF")

 
# Remove sample with only one cell
singles <- as_tibble(colData(sce)) %>%
    select(c("Subject", "Group", "Sample")) %>%
    group_by(Sample) %>%
    summarise(Count = n()) %>%
    filter(Count <= 2)
sce <- sce[, !(sce$Sample %in% singles$Sample)]

sce$Sample <- factor(sce$Sample, levels = unique(sce$Sample))
sce$Subject <- factor(sce$Subject, levels = unique(sce$Subject))
sce$Group <- factor(sce$Group, levels = unique(sce$Group))
sce$Batch <- factor(sce$Batch, levels = unique(sce$Batch))

if (ncol(sce) == 0){
    h.v.d.genes_to_keep <- c()
} else {
    counts(sce) <- calculateTPM(sce)
    logcounts(sce) <- log2(counts(sce) + 1)
    sca <- SceToSingleCellAssay(sce)
    gp <- freq(sca)
    h.v.d.genes_to_keep <- rownames(sca[gp >= minCount,])
}

# Get genes expressed in at least 10% of cells in the HFpEF
# and HFpEF-followup samples
sce <- SingleCellExperiment(assays = list(counts = counts), colData = metadata)
sce <- sce[, sce$exp_label %in% c("G", "I", "F", "H")]
sce <- sce[, sce[["celltype"]] == celltype]
sce$Group <- ifelse(sce$exp_label %in% c("F", "H"), "Baseline", "Followup")
 
# Remove sample with only one cell
singles <- as_tibble(colData(sce)) %>%
    select(c("Subject", "Group", "Sample")) %>%
    group_by(Sample) %>%
    summarise(Count = n()) %>%
    filter(Count <= 2)
sce <- sce[, !(sce$Sample %in% singles$Sample)]

# If paired anlaysis, to_remove unpaired samples

unpaired <- as_tibble(colData(sce)) %>%
    select(c("Subject", "Group")) %>%
    unique() %>%
    group_by(Subject) %>%
    summarise(Count = n_distinct(Group)) %>%  # Count distinct groups for each sample
    filter(Count == 1)
sce <- sce[, ! (sce$Subject %in% unpaired$Subject)]

sce$Sample <- factor(sce$Sample, levels = unique(sce$Sample))
sce$Subject <- factor(sce$Subject, levels = unique(sce$Subject))
sce$Group <- factor(sce$Group, levels = unique(sce$Group))
sce$Batch <- factor(sce$Batch, levels = unique(sce$Batch))
if (ncol(sce) == 0){
    b.v.f.genes_to_keep <- c()
} else {
    counts(sce) <- calculateTPM(sce)
    logcounts(sce) <- log2(counts(sce) + 1)
    sca <- SceToSingleCellAssay(sce)
    gp <- freq(sca)
    b.v.f.genes_to_keep <- rownames(sca[gp >= minCount,])
}

# Get and write the intersection
genes_to_keep <- unique(c(h.v.d.genes_to_keep, b.v.f.genes_to_keep))

write_tsv(as.data.frame(genes_to_keep), output, col_names = FALSE)

