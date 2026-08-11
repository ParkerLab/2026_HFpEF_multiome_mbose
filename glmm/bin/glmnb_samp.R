#!/usr/bin/env Rscript

# Differential chromatin accessibility for the PAIRED contrast, i.e. baseline vs
# follow-up biopsy of the same donors.
#
# Two models are fit per peak and both are reported, one row each:
#
#   "random_individual"       all donors in the contrast, donor as a random effect
#       counts ~ group + batch + (1|individual) + offset(log(total_counts)) + (1|samp)
#
#   "fixed_individual_paired" donors from --paired_study only (those with both
#       timepoints), donor as a fixed effect so the comparison is within-donor
#       counts ~ group + batch + individual + offset(log(total_counts)) + (1|samp)
#
# In both cases `samp` is the sample-level random effect nesting nuclei, and the
# reported coefficient is the group term, tested by likelihood-ratio against the
# same model without it. Unpaired contrasts are handled by glmnb.R instead.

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
    make_option(c("--contrast"), type = "character", help = "[Required] colon-separated contrast, e.g. HFPEF:HFPEF-followup"),
    make_option(c("--sce"), type = "character", help = "[Required] SingleCellExperiment .rda from peak_mat_r_obj.R"),
    make_option(c("--paired_study"), type = "character",
                help = "[Required] value of the `study` column marking donors with both timepoints"),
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
ref_group <- contrast[1]
alt_group <- contrast[2]

merged_peaks <- read.table(opts$peaks, sep = "\t", as.is = TRUE, header = TRUE)
selected.peaks <- merged_peaks[merged_peaks[[cluster]] == "true", ]$Peaks

load(opts$sce)  # provides `pads`
small <- pads[selected.peaks, colData(pads)$group %in% contrast & colData(pads)[[annot]] == cluster]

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

# Peak-independent model terms, built once rather than per peak. See glmnb.R for
# the definition of total_counts and individual.
model_dat <- data.frame(
    group = meta$group,
    samp = meta$samp,
    batch = as.factor(meta$batch),
    sex_label = as.factor(meta$sex_label),
    study = as.factor(meta$study),
    age = meta$age
)
model_dat %<>% mutate(total_counts = as.numeric(colSums(expr) + 1))
model_dat %<>% mutate(individual = mapply(gsub, glue("-{batch}"), "", samp))

fmla <- as.formula("GENE ~ group + batch + individual + offset(log(total_counts)) + (1|samp)")
null_fmla <- as.formula("GENE ~ batch + individual + offset(log(total_counts)) + (1|samp)")

fmla_random <- as.formula("GENE ~ group + batch + (1|individual) + offset(log(total_counts)) + (1|samp)")
null_fmla_random <- as.formula("GENE ~ batch + (1|individual) + offset(log(total_counts)) + (1|samp)")

RESULT_COLS <- c("index", "group_i", "estimate", "se", "z", "p_GLMMNB", "p_LRT",
                 "model", "n_individuals_ref", "n_individuals_alt")

fitglm <- function(fmla, null_fmla, test_dat) {
    # Initialised to NA so a peak that fails to converge still returns a row.
    group_i <- estimate <- se <- z <- p_mod <- p_lrt <- NA

    mod <- glmmTMB(fmla, test_dat, family = nbinom2, REML = FALSE)
    mod_null <- glmmTMB(null_fmla, test_dat, family = nbinom2, REML = FALSE)

    coefs <- summary(mod)$coefficients$cond
    group_i <- rownames(coefs)[grep("^group", rownames(coefs))]
    estimate <- coefs[group_i, "Estimate"]
    se <- coefs[group_i, "Std. Error"]
    z <- coefs[group_i, "z value"]
    p_mod <- coefs[group_i, "Pr(>|z|)"]

    p_lrt <- lrtest(mod, mod_null)$`Pr(>Chisq)`[2]

    return(list(group_i = group_i, estimate = estimate, se = se, z = z,
                p_mod = p_mod, p_lrt = p_lrt))
}

# Number of distinct donors contributing to each side of the contrast. Reported
# per model because the fixed-effect model uses only the paired subset.
n_individuals <- function(test_dat, group_label) {
    length(unique(test_dat[test_dat$group == group_label, ]$individual))
}

glmnb <- function(index, fmla, null_fmla, fmla_random, null_fmla_random) {
    test_dat <- model_dat
    test_dat$GENE <- expr[index, ]

    # Both rows default to NA so a failure in either fit still produces output of
    # the expected shape, and a failure in the second does not discard the first.
    na_row <- function(model) {
        list(index, NA, NA, NA, NA, NA, NA, model, NA, NA)
    }
    result_random <- na_row("random_individual")
    result_fixed <- na_row("fixed_individual_paired")

    tryCatch({
        res <- fitglm(fmla_random, null_fmla_random, test_dat)
        result_random <- list(index, res$group_i, res$estimate, res$se, res$z,
                              res$p_mod, res$p_lrt, "random_individual",
                              n_individuals(test_dat, ref_group),
                              n_individuals(test_dat, alt_group))
    }, error = function(e) { print(e) })

    tryCatch({
        # Restrict to donors sampled at both timepoints and refit with individual
        # as a fixed effect, making the group term a within-donor comparison.
        paired_dat <- test_dat[test_dat$study == opts$paired_study, ]
        res <- fitglm(fmla, null_fmla, paired_dat)
        result_fixed <- list(index, res$group_i, res$estimate, res$se, res$z,
                             res$p_mod, res$p_lrt, "fixed_individual_paired",
                             n_individuals(paired_dat, ref_group),
                             n_individuals(paired_dat, alt_group))
    }, error = function(e) { print(e) })

    output <- do.call(rbind, lapply(list(result_random, result_fixed), function(i) {
        as.data.frame(i, col.names = RESULT_COLS)
    }))
    return(output)
}

# Contiguous, non-overlapping slice of this cluster's peaks. `end` is inclusive,
# and the last chunk absorbs the remainder left by the integer chunk length.
npeaks <- length(rownames(expr))
len_chunk <- round(npeaks / opts$n_chunks)
start <- (opts$chunk_number - 1) * len_chunk + 1
end <- if (opts$chunk_number == opts$n_chunks) npeaks else min(start + len_chunk - 1, npeaks)

set.seed(1234)
if (start > npeaks) {
    peaks_to_run <- character(0)
} else {
    peaks_to_run <- rownames(expr)[start:end]
}
print(glue("chunk {opts$chunk_number}/{opts$n_chunks}: peaks {start}-{end} of {npeaks}"))

dflist <- pbmclapply(peaks_to_run, mc.cores = opts$n_threads,
                     function(i) { glmnb(i, fmla, null_fmla, fmla_random, null_fmla_random) })
res <- do.call(rbind, dflist)

write.table(res, sep = "\t", quote = FALSE, row.names = FALSE, file = glue("{opts$prefix}.tsv"))
