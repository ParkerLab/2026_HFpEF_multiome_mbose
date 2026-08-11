#!/usr/bin/env Rscript

# Convert a snapATAC2 peak x nucleus h5ad into a SingleCellExperiment .rda, with
# `age` and `study` joined on from the nucleus metadata table. Everything else
# the models need (group, batch, sex_label, samp, cluster assignments) is already
# in the h5ad obs table.
#
# Usage: peak_mat_r_obj.R <in.h5ad> <out.rda> <nuclei_metadata.tsv>

suppressPackageStartupMessages({
    library(reticulate)
    library(zellkonverter)
    library(SingleCellExperiment)
})

args <- commandArgs(TRUE)
input <- args[1]
output <- args[2]

# Nuclei are keyed as "<library>.:<barcode>" to match the h5ad column names.
meta <- read.csv(args[3], sep = "\t", header = TRUE, as.is = TRUE)
meta$index <- paste(meta$library, ".:", meta$atac, sep = "")
rownames(meta) <- meta$index
print(head(meta))

# Read through python anndata so the on-disk sparse matrix is loaded lazily,
# then hand the object to zellkonverter for the SCE conversion.
ad <- reticulate::import("anndata", convert = FALSE)
pad <- ad$read_h5ad(input)
pads <- AnnData2SCE(pad, raw = TRUE, X_name = "ATAC")

stopifnot(all(colnames(pads) %in% rownames(meta)))
colData(pads) <- cbind(colData(pads), meta[colnames(pads), c("age", "study")])

save(pads, file = output)
