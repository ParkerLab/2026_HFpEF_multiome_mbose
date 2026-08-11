#!/usr/bin/env Rscript

# Differential chromatin accessibility for an UNPAIRED contrast.
#
# For every peak called in the requested cluster, fits a negative-binomial GLMM
# of the per-nucleus count on case/control group, adjusting for age, batch and
# sex, with donor as a random effect and log total counts as an offset:
#
#   counts ~ group + age + batch + sex_label + offset(log(total_counts)) + (1|samp)
#
# and compares it by likelihood-ratio test to the same model without `group`.
# The paired baseline/follow-up contrast is handled by glmnb_samp.R instead.
#
# Peaks are processed in chunks so a cluster can be spread over many jobs; see
# `cluster_splits` in config.yaml.

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(Matrix)
    library(dplyr)
    library(magrittr)
    library(glue)
    library(pbmcapply)
    library(glmmTMB)
    library(lmtest)
    library(optparse)
})

option_list <- list(
    make_option(c("--annot"), type = "character", default = "coarse.clust",
                help = "[Required] cluster annotation, i.e. the colData column holding cluster labels"),
    make_option(c("--cluster"), type = "character", help = "[Required] cluster to test"),
    make_option(c("--peaks"), type = "character", help = "[Required] merged peak table with per-cluster peak calls"),
    make_option(c("--contrast"), type = "character", help = "[Required] colon-separated contrast, e.g. No-HFPEF:HFPEF"),
    make_option(c("--sce"), type = "character", help = "[Required] SingleCellExperiment .rda from peak_mat_r_obj.R"),
    make_option(c("--exclude_samples"), type = "character", default = "",
                help = "Comma-separated sample IDs to drop before fitting"),
    make_option(c("--n_threads"), type = "numeric", default = 1, help = "Number of cores to use"),
    make_option(c("--n_chunks"), type = "numeric", default = 1, help = "Number of chunks to split this cluster's peaks into"),
    make_option(c("--chunk_number"), type = "numeric", default = 1, help = "Which chunk (1-based) to run"),
    make_option(c("--prefix"), type = "character", help = "[Required] output prefix")
)
opts <- parse_args(OptionParser(usage = "usage: Rscript %prog [options]", option_list = option_list))

annot <- opts$annot
cluster <- opts$cluster
contrast <- unlist(strsplit(opts$contrast, ":"))
stopifnot(length(contrast) == 2)

# Only peaks called in this cluster are tested.
merged_peaks <- read.table(opts$peaks, sep = "\t", as.is = TRUE, header = TRUE)
selected.peaks <- merged_peaks[merged_peaks[[cluster]] == "true", ]$Peaks

load(opts$sce)  # provides `pads`
small <- pads[selected.peaks, colData(pads)$group %in% contrast & colData(pads)[[annot]] == cluster]

# Drop samples that would violate the independence assumption of this model
# (e.g. a second sample from an individual already in the contrast).
if (nchar(opts$exclude_samples) > 0) {
    excluded <- unlist(strsplit(opts$exclude_samples, ","))
    for (samp_id in excluded) {
        small <- small[, !grepl(samp_id, colData(small)$samp)]
        print(glue("Excluded sample {samp_id}"))
    }
}

expr <- assay(small)
meta <- droplevels(colData(small))
print(head(meta))

# Peak-independent model terms, built once rather than per peak.
#  - total_counts: nucleus coverage across this cluster's peaks, the GLMM offset.
#    The +1 keeps log() finite for nuclei with no counts in the selected peaks.
#  - individual: donor identity, i.e. the sample ID with its batch suffix removed,
#    so repeat biopsies of one donor share a level.
model_dat <- data.frame(
    group = meta$group,
    samp = meta$samp,
    batch = as.factor(meta$batch),
    sex_label = as.factor(meta$sex_label),
    age = meta$age
)
model_dat %<>% mutate(total_counts = as.numeric(colSums(expr) + 1))
model_dat %<>% mutate(individual = mapply(gsub, glue("-{batch}"), "", samp))

fmla <- as.formula("GENE ~ group + age + batch + sex_label + offset(log(total_counts)) + (1|samp)")
null_fmla <- as.formula("GENE ~ age + batch + sex_label + offset(log(total_counts)) + (1|samp)")

glmnb <- function(index, fmla, null_fmla) {
    test_dat <- model_dat
    test_dat$GENE <- expr[index, ]

    # Initialised to NA so a peak that fails to converge still returns a row of
    # the right shape instead of dropping out of the chunk.
    group_i <- estimate <- se <- z <- p_mod <- p_lrt <- NA

    tryCatch({
        mod <- glmmTMB(fmla, test_dat, family = nbinom2, REML = FALSE)
        mod_null <- glmmTMB(null_fmla, test_dat, family = nbinom2, REML = FALSE)

        coefs <- summary(mod)$coefficients$cond
        group_i <- rownames(coefs)[grep("^group", rownames(coefs))]
        estimate <- coefs[group_i, "Estimate"]
        se <- coefs[group_i, "Std. Error"]
        z <- coefs[group_i, "z value"]
        p_mod <- coefs[group_i, "Pr(>|z|)"]

        p_lrt <- lrtest(mod, mod_null)$`Pr(>Chisq)`[2]
    }, error = function(e) { print(e) })

    return(list(index, group_i, estimate, se, z, p_mod, p_lrt))
}

# Contiguous, non-overlapping slice of this cluster's peaks. `end` is inclusive,
# and the last chunk absorbs the remainder left by the integer chunk length.
npeaks <- length(rownames(expr))
len_chunk <- round(npeaks / opts$n_chunks)
start <- (opts$chunk_number - 1) * len_chunk + 1
end <- if (opts$chunk_number == opts$n_chunks) npeaks else min(start + len_chunk - 1, npeaks)

set.seed(1234)
if (start > npeaks) {
    # More chunks than peaks; nothing to do for this one.
    peaks_to_run <- character(0)
} else {
    peaks_to_run <- rownames(expr)[start:end]
}
print(glue("chunk {opts$chunk_number}/{opts$n_chunks}: peaks {start}-{end} of {npeaks}"))

out <- pbmclapply(peaks_to_run, mc.cores = opts$n_threads,
                  function(i) { glmnb(i, fmla, null_fmla) })
res <- do.call(rbind, lapply(out, function(i) {
    as.data.frame(i, col.names = c("index", "group_i", "estimate", "se", "z", "p_GLMMNB", "p_LRT"))
}))

write.table(res, sep = "\t", quote = FALSE, row.names = FALSE, file = glue("{opts$prefix}.tsv"))
