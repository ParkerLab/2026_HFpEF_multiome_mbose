# Run MAST on a Seurat object for a given cell type and contrast, with optional 
# paired analysis and sample removal.

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(MAST))
suppressPackageStartupMessages(library(scater))
suppressPackageStartupMessages(library(lme4))
suppressPackageStartupMessages(library(SingleCellExperiment))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(argparse))
suppressPackageStartupMessages(library(glue))

set.seed(2024)
print("Parsing command-line argument")
# Take command-line arguments
parser <- ArgumentParser(description='Run MAST')
parser$add_argument("--input", type = "character", nargs = 1, help = "Seurat file")
parser$add_argument("--output_results", type = "character", nargs = 1, help = "Output results file")
parser$add_argument("--output_log", type = "character", nargs = 1, help = "Output log file")
parser$add_argument("--output_summary", type = "character", nargs = 1, help = "Output summary file")
parser$add_argument("--celltype", type = "character", nargs = 1, help = "Cell type")
parser$add_argument("--contrast_abbrev", type = "character", nargs = 1, help = "Group contrast_abbrev")
parser$add_argument("--contrast_name", type = "character", nargs = 1, help = "Group contrast label")
parser$add_argument("--paired", action="store_true", default = FALSE, help = "Flag for paired analysis")
parser$add_argument("--to_remove", type="character", nargs = 1, help = "Samples to remove, as a semicolon-separated list")
parser$add_argument("--cores", type="integer", default = 1, help = "Number of cores to use")
parser$add_argument("--gene_list_file", type="character", nargs = 1, help = "File containing genes to analyze")

args <- parser$parse_args()

input <- args$input
output_results <- args$output_results
output_log <- args$output_log
output_summary <- args$output_summary
celltype <- gsub("_", "-", args$celltype)
contrast_abbrev <- args$contrast_abbrev
contrast_name <- args$contrast_name
to_remove <- unlist(str_split(args$to_remove, ";"))
cores <- as.numeric(args$cores)
gene_list_file <- args$gene_list_file
paired <- args$paired

genes_to_analyze <- read_tsv(gene_list_file, col_names = FALSE)$X1
options(mc.cores=cores)

seurat <- readRDS(args$input)
seurat <- subset(seurat, modality == 'multiome')

counts <- seurat@assays$RNA@layers$counts
rownames(counts) <- rownames(seurat@assays$RNA@features)
metadata <- seurat@meta.data
metadata[["celltype"]] <- gsub("_", "-", metadata[["celltype"]])
contrast_abbrevs <- strsplit(contrast_abbrev, "\\.")
contrast_names <- strsplit(contrast_name, ".v.")


print(glue("Analysing {contrast_name} in {celltype}"))

metadata$cluster_id <- as.character(gsub("_", "-", metadata[["celltype"]]))
metadata$Sample <- as.character(gsub("_", "-", metadata[["Sample"]]))
metadata$Subject <- as.character(gsub("_", "-", metadata[["Subject"]]))
metadata$Batch <- as.character(metadata$batch_labels)
metadata$Batch <- gsub(" ", "", metadata$Batch)
metadata$Sex <- metadata$sex_label
metadata$BMI <- metadata$bmi
metadata$Age <- metadata$age


metadata$exp_label <- ifelse(metadata$study == "UPBEAT", "A",
    ifelse(metadata$study == "SECRET" & metadata$rand_label == "Diet", "B",
        ifelse(metadata$study == "SECRET" & metadata$rand_label == "Exercise", "C",
            ifelse(metadata$study == "SECRET" & metadata$rand_label == "Diet+Exercise", "D",
                ifelse(metadata$study == "SECRET" & metadata$rand_label == "Control", "E",
                    ifelse(metadata$study == "SECRETII" & metadata$rand_label == "Diet+Exercise" & metadata$visit_label == "Baseline", "F",
                        ifelse(metadata$study == "SECRETII" & metadata$rand_label == "Diet+Exercise" & metadata$visit_label == "FollowUp", "G",
                            ifelse(metadata$study == "SECRETII" & metadata$rand_label == "Diet+Exercise+ResistanceTraining" & metadata$visit_label == "Baseline", "H",
                                ifelse(metadata$study == "SECRETII" & metadata$rand_label == "Diet+Exercise+ResistanceTraining" & metadata$visit_label == "FollowUp", "I", NA)))))))))

metadata$Condition <- ifelse(metadata$exp_label == "A", "Control+NoHFpEF",
    ifelse(metadata$exp_label == "B", "Diet+HFpEF",
        ifelse(metadata$exp_label=="C", "Exercise+HFpEF",
            ifelse(metadata$exp_label == "D", "Diet+Exercise+HFpEF",
                ifelse(metadata$exp_label == "E", "Control+HFpEF",
                    ifelse(metadata$exp_label == "F", "Diet+Exercise+HFpEF+Baseline",
                        ifelse(metadata$exp_label == "G", "Diet+Exercise+HFpEF+FollowUp",
                            ifelse(metadata$exp_label == "H", "Diet+Exercise+ResistanceTraining+HFpEF+Baseline",
                                ifelse(metadata$exp_label == "I", "Diet+Exercise+ResistanceTraining+HFpEF+FollowUp",NA)))))))))

metadata$Group <- ifelse(metadata$exp_label %in% strsplit(contrast_abbrevs[[1]][1], "")[[1]], contrast_names[[1]][1], 
                        ifelse(metadata$exp_label %in% strsplit(contrast_abbrevs[[1]][2], "")[[1]], contrast_names[[1]][2], "Other"))

contrast_abbrevs <- strsplit(unlist(contrast_abbrevs), "")
contrast_abbrevs <- unlist(contrast_abbrevs)

# Subset to celltype and groups of interest
sce <- SingleCellExperiment(assays = list(counts = counts), colData = metadata)
sce <- sce[, !(sce$Sample %in% to_remove)]
sce <- sce[, sce[["celltype"]] == celltype]
sce <- sce[, sce$exp_label %in% contrast_abbrevs]



# Remove sample with only one cell
singles <- as_tibble(colData(sce)) %>%
    select(c("Subject", "Group", "Sample")) %>%
    group_by(Sample) %>%
    summarise(Count = n()) %>%
    filter(Count <= 2)
sce <- sce[, !(sce$Sample %in% singles$Sample)]

# If paired anlaysis, to_remove unpaired samples
if (paired){
    unpaired <- as_tibble(colData(sce)) %>%
        select(c("Subject", "Group")) %>%
        unique() %>%
        group_by(Subject) %>%
        summarise(Count = n_distinct(Group)) %>%  # Count distinct groups for each sample
        filter(Count == 1)
    sce <- sce[, ! (sce$Subject %in% unpaired$Subject)]
}

if (paired){
    model <- "~ Group + Subject + Batch + scaled_gene_num + (1|Sample)"
} else{
    model <- "~ Group + Age + Sex + Batch + scaled_gene_num + (1|Sample)"
}
if (length(unique(sce$Batch)) == 1){
    model <- gsub(" + Batch", "", model)
}

sce$Sample <- factor(sce$Sample, levels = unique(sce$Sample))
sce$Subject <- factor(sce$Subject, levels = unique(sce$Subject))
sce$Group <- factor(sce$Group, levels = unique(sce$Group))
sce$Batch <- factor(sce$Batch, levels = unique(sce$Batch))

if (nrow(sce) <= 1 | nrow(colData(sce)) <= 1 | length(unique(colData(sce)$Group)) < 2 | length(unique(colData(sce)$Batch)) < 2){
    res <- data.frame(matrix(ncol = 8, nrow = 0))
    colnames(res) <- c("Gene", "pvalue", "log2FC", "ci.hi", "ci.lo", "fdr", "lfcSE", "z")
    print(args$contrast_name)

    log <- data.frame(celltype = args$celltype, contrast_name = args$contrast_name,
            contrast_abbrev = args$contrast_abbrev, error = "None", model = model, contrast_run = "NA",
            ngenes = 0, nconverged = 0, nsig = 0, nsamples = length(unique(colData(sce)$Sample)), nnuclei=nrow(colData(sce)))
    summary <- data.frame(matrix(ncol = 10, nrow = 0))
    colnames(summary) <- c("primerid", "component", "contrast", "Pr(>Chisq)", "ci.hi", "ci.lo", "coef", "z")
    write_tsv(as.data.frame(summary), output_summary, col_names = TRUE)
    write_tsv(res, output_results)
    write_tsv(log, output_log)
} else{ # There's enough data to run MAST
    tryCatch({
        # Set the reference level
        counts(sce) <- calculateTPM(sce)
        logcounts(sce) <- log2(counts(sce) + 1)
        sce <- sce[rownames(sce) %in% genes_to_analyze,]
        # ngenes <- nrow(sce)

        sca <- SceToSingleCellAssay(sce)
        # sca <- filterLowExpressedGenes(sca)
        ngenes <- nrow(sca)

        sca$Sample <- factor(sca$Sample, levels = unique(sca$Sample))
        sca$Subject <- factor(sca$Subject, levels = unique(sca$Subject))
        sca$Group <- factor(sca$Group, levels = unique(sca$Group))
        sca$Batch <- factor(sca$Batch, levels = unique(sca$Batch))
        sca$Age <- as.numeric(sca$Age)
        sca$Sex <- factor(sca$Sex, levels = unique(sca$Sex))

        # calculate cellular detection rate (num genes detected in a sample), 
        # authors use this as the library size normalization factor
        cdr <- colSums(assay(sca)>0) 
        colData(sca)$scaled_gene_num <- as.numeric(scale(cdr))

        cond <- factor(colData(sca)$Group)
        cond <- relevel(cond, ref = contrast_names[[1]][1])
        colData(sca)$Group <- cond

        zlmCond.glmer <- zlm(as.formula(model), sca, method = 'glmer', parallel = TRUE, 
                            ebayes=FALSE, exprs_value = 'logcounts', strictConvergence = FALSE, fitArgsD = list(nAGQ = 0))

        contrasts <- unique(summary(zlmCond.glmer)$datatable$contrast)
        test.contrast_abbrev <- as.character(contrasts[grepl("Group", contrasts)])
        print(test.contrast_abbrev)
        summaryCond.glmer <- summary(zlmCond.glmer, doLRT= test.contrast_abbrev)
        
        summaryDt.glmer <- summaryCond.glmer$datatable
        summaryDt <- summaryDt.glmer
        print('here1')
        print(head(summaryDt))
        print(head(as.data.frame(summaryDt)))
        print(output_summary)
        write_tsv(as.data.frame(summaryDt), output_summary, col_names = TRUE)

        fcHurdle <- merge(summaryDt[contrast==test.contrast_abbrev & component=='H',.(primerid, `Pr(>Chisq)`)], #hurdle P values
                        summaryDt[contrast==test.contrast_abbrev & component=='logFC', .(primerid, coef, ci.hi, ci.lo, z)], #logFC coefficients
                        by = 'primerid')
        print('here2')
        all.fcHurdle <- fcHurdle[,fdr:=p.adjust(`Pr(>Chisq)`, 'fdr')]
        all.fcHurdle$lfcSE <- abs(all.fcHurdle$ci.hi)
        all.fcHurdle <- rename(all.fcHurdle, "primerid" = "Gene", `Pr(>Chisq)` = "pvalue", "coef" = "log2FC")
        log <- data.frame(celltype = args$celltype, contrast_name= args$contrast_name,
                contrast_abbrev = args$contrast_abbrev,  error = "None", model = model,
                contrast_run = test.contrast_abbrev,  
                ngenes = ngenes, nconverged = nrow(na.omit(as.data.frame(all.fcHurdle))), nsig = nrow(subset(na.omit(as.data.frame(all.fcHurdle)), fdr < 0.05)), 
                nsamples = length(unique(colData(sca)$Sample)), nnuclei=nrow(colData(sca)))
        write_tsv(as.data.frame(all.fcHurdle), output_results)
        write_tsv(log, output_log)
    }, error = function(e){
        res <- data.frame(matrix(ncol = 8, nrow = 0))
        colnames(res) <- c("Gene", "pvalue", "log2FC", "ci.hi", "ci.lo", "fdr", "lfcSE", "z")

        summary <- data.frame(matrix(ncol = 10, nrow = 0))
        colnames(summary) <- c("primerid", "component", "contrast", "Pr(>Chisq)", "ci.hi", "ci.lo", "coef", "z")
        write_tsv(as.data.frame(summary), output_summary, col_names = TRUE)
        
        print(args$contrast_name)
        print(e$message)
        print("entered error condition")
        log <- data.frame(celltype = args$celltype, contrast_name = args$contrast_name,
                contrast_abbrev = args$contrast_abbrev, error = gsub("\n", " ", e$message), model = model, contrast_run = "NA",
                ngenes = 0, nconverged = 0, nsig = 0, nsamples = length(unique(colData(sce)$Sample)), nnuclei=nrow(colData(sce)))

        
        write_tsv(res, output_results)
        write_tsv(log, output_log)
        })
}
