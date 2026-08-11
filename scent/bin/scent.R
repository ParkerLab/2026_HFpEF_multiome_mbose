#!/usr/bin/env Rscript

# Test gene-peak links in one cell-type cluster with SCENT.
#
# For each candidate gene-peak pair, SCENT regresses the gene's RNA counts on
# the peak's binarised accessibility across single nuclei (Poisson, with an
# empirical p-value from bootstrap resampling), adjusting for the covariates
# assembled below. Pairs are processed in chunks so a cluster can be spread over
# many jobs; see `cluster_splits` in config.yaml.
#
# REQUIRES A MODIFIED SCENT. This calls SCENT_algorithm_fast(), which is not in
# the upstream release -- see the README for the fork and commit to install.

suppressPackageStartupMessages({
    library(SCENT)
    library(SummarizedExperiment)
    library(Seurat)
    library(fastglm)
    library(Matrix)
    library(optparse)
    library(glue)
})
options(show.error.calls = TRUE)

option_list <- list(
    make_option(c("--cluster"), type = "character", help = "[Required] cluster to test"),
    make_option(c("--atac"), type = "character", help = "[Required] ATAC SingleCellExperiment .rda"),
    make_option(c("--rna"), type = "character", help = "[Required] RNA Seurat object .Rds"),
    make_option(c("--meta"), type = "character", help = "[Required] per-nucleus metadata TSV"),
    make_option(c("--gene_peak"), type = "character", help = "[Required] candidate gene-peak pairs for this cluster"),
    make_option(c("--n_chunks"), type = "numeric", default = 1, help = "Number of chunks to split the pairs into"),
    make_option(c("--chunk_number"), type = "numeric", default = 1, help = "Which chunk (1-based) to run"),
    make_option(c("--n_threads"), type = "numeric", default = 1, help = "Number of cores to use"),
    make_option(c("--samplingseq"), type = "character", default = "default",
                help = "Bootstrap sampling schedule passed to SCENT_algorithm_fast"),
    make_option(c("--prefix"), type = "character", help = "[Required] output prefix")
)
opts <- parse_args(OptionParser(usage = "usage: Rscript %prog [options]", option_list = option_list))

n_chunks <- opts$n_chunks
chunk_number <- opts$chunk_number

load(opts$atac)  # provides `pads`
atac <- assay(pads, "ATAC")
rm(pads)

# RNA barcodes are "<library>#<barcode>"; rewrite to the "<library>.:<barcode>"
# form used by the ATAC matrix and the metadata so the three line up.
rna <- readRDS(opts$rna)
colnames(rna) <- gsub("#", ".:", colnames(rna))
rna <- GetAssayData(rna)

meta <- read.csv(opts$meta, sep = "\t", header = TRUE, as.is = TRUE, check.names = FALSE)
rownames(meta) <- meta$cell

# Read with header = FALSE so the columns are positional (V1 = gene, V2 = peak),
# which is what SCENT expects. The file's own header row survives as a first
# row of literal "Gene"/"Peaks", and is then dropped by the membership filter
# below along with any pair whose gene or peak is absent from the matrices.
peak.info <- read.csv(opts$gene_peak, sep = "\t", header = FALSE, as.is = TRUE)
peak.info <- peak.info[peak.info$V1 %in% rownames(rna) & peak.info$V2 %in% rownames(atac), ]

# Contiguous, non-overlapping slice of this cluster's pairs. The last chunk
# absorbs the remainder left by the integer chunk length.
npairs <- nrow(peak.info)
len_chunk <- round(npairs / n_chunks)
if (len_chunk < 1) {
    # More chunks than pairs: give every pair to chunk 1 and leave the rest empty,
    # rather than letting a zero-length chunk re-test the first pair repeatedly.
    len_chunk <- npairs
}
start <- (chunk_number - 1) * len_chunk + 1
if (start > npairs) {
    quit(save = "no")  # nothing left to slice for this chunk
}
end <- if (chunk_number == n_chunks) npairs else min(chunk_number * len_chunk, npairs)

print(glue("slicing {npairs} pairs into {n_chunks} chunks of {len_chunk}; chunk {chunk_number} covers {start}-{end}"))
peak.info <- peak.info[start:end, ]

# fastglm needs numeric predictors, so batch, condition group and sample are
# one-hot encoded as columns in the metadata rather than passed as factors. One
# level of each is dropped to serve as the reference and keep the design matrix
# full rank -- note this takes whichever level sorts last out of unique(), so it
# depends on the row order of the metadata file.
batches <- unique(meta$batch)
batches <- batches[-length(batches)]

groups <- unique(meta$group)
groups <- groups[-length(groups)]

# Sample is deliberately not adjusted for: it is collinear with age and sex, and
# modelling donor as a random effect instead would be the principled option but
# is prohibitively expensive at this scale.
covariates <- c(c("age", "sex", "rna_fraction_mitochondrial", "atac_tss_enrichment", "logrnaumis"),
                batches, groups)
stopifnot(all(covariates %in% colnames(meta)))

meta <- meta[, c(covariates, c("cell", "coarse.clust"))]

SCENT_obj <- new("SCENT", rna = rna, atac = atac, meta.data = meta, peak.info = peak.info,
                 covariates = covariates, celltypes = "coarse.clust")

SCENT_algorithm_fast(SCENT_obj, opts$cluster, opts$n_threads,
                     output_file = glue("{opts$prefix}.tsv"),
                     samplingseq = opts$samplingseq)
