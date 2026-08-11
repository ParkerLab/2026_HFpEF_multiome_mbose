#!/usr/bin/env Rscript

# Plot fGWAS single-annotation enrichments for one trait as a forest plot:
# log2 enrichment with its confidence interval, one row per annotation, with
# points filled by whether the interval excludes zero.
#
# Usage: plot_single.R <results.tsv> <output_prefix> [trait_metadata.tsv]
#
# <results.tsv> is the output of compile_single.py. The trait metadata table
# maps the trait ID to a display name and defaults to the copy shipped in
# ../data; override it with a third argument.

suppressPackageStartupMessages({
    library(ggplot2)
    library(glue)
    library(cowplot)
})
ggplot2::theme_set(theme_cowplot())

args <- commandArgs(TRUE)
results_file <- args[1]
output_prefix <- args[2]

# Resolve the default metadata path relative to this script, so it works from
# any working directory.
default_metadata <- {
    this_file <- sub("^--file=", "",
                     grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
    file.path(dirname(normalizePath(this_file[1])), "..", "data", "trait_metadata.tsv")
}
metadata_file <- if (length(args) >= 3) args[3] else default_metadata

savep <- function(p, prefix, h = 8, w = 4) {
    png(glue("{prefix}.png"), height = h, width = w, units = "in", res = 150)
    print(p)
    dev.off()

    pdf(glue("{prefix}.pdf"), height = h, width = w)
    print(p)
    dev.off()
}

makeplot <- function(d, minx, maxx) {
    p <- ggplot(d, aes(y = log2_fold, x = annotation)) +
        geom_point(aes(fill = sig), size = 2, shape = 21) +
        geom_errorbar(aes(ymax = log2_ci_hi, ymin = log2_ci_lo), width = 0.5, size = 0.2) +
        facet_wrap(~traitname, scales = "free_x") +
        labs(y = "log2(Enrichment)", x = "Annotation") +
        theme_bw() +
        theme(strip.text.y = element_text(size = 7),
              axis.text.x = element_text(size = 9),
              panel.background = element_rect(fill = "white", colour = "black"),
              legend.position = "bottom") +
        geom_hline(yintercept = 0, size = 0.5) +
        coord_flip(ylim = c(minx, maxx))

    return(p)
}

t <- read.csv(metadata_file, sep = "\t", header = TRUE, as.is = TRUE)
d <- read.csv(results_file, sep = "\t", header = TRUE, as.is = TRUE)
d$sig <- as.character(d$sig)

# fGWAS reports parameters on the natural log scale; convert to log2 enrichment.
d$log2_fold <- log2(exp(d$estimate))
d$log2_ci_lo <- log2(exp(d$CI_lo))
d$log2_ci_hi <- log2(exp(d$CI_hi))

d$fold <- exp(d$estimate)
d$ci_lo <- exp(d$CI_lo)
d$ci_hi <- exp(d$CI_hi)

d <- merge(d, t, by = "trait")
stopifnot(nrow(d) > 0)
traitname <- gsub("[/\ ()]", ".", unique(d$traitname))

d <- d[order(d$annotation), ]

# Clamp the upper limit: unbounded intervals from annotations with few
# overlapping SNPs would otherwise squash every other annotation flat.
minx <- -3
maxx <- ifelse((max(d$log2_ci_hi) - max(d$log2_fold)) > 10, max(d$log2_fold) + 10, max(d$log2_ci_hi))

p <- makeplot(d, minx, maxx)

height <- length(unique(d$annotation)) * 0.5
savep(p, glue("{output_prefix}.{traitname}"), height, 5)
