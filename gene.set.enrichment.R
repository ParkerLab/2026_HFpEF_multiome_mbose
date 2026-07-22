# Run gene set enrichment analysis on MAST results using enrichGO and enrichKEGG
# from clusterProfiler.

library("tools")
library("gprofiler2")
library(tidyverse)
library(argparse)
organism <- "org.Hs.eg.db"
library(organism, character.only = TRUE)
library(clusterProfiler)
set.seed(2025)
options(enrichment_force_universe = TRUE)
parser <- ArgumentParser(description='Run enrichGO on MAST results')
parser$add_argument("--input_genes", type="character", nargs = 1, help="MAST results")
parser$add_argument("--input_background", type="character", nargs = 1, help="MAST results")
parser$add_argument("--output", type="character", nargs = 1, help="Output results file")


args <- parser$parse_args()

# Helper function for KEGG enrichment to map multiple entrez IDs to gene symbols
map_multiple_ids <- function(id_string, db) {
  if (is.na(id_string) || id_string == "") {
    return(NA_character_)
  }
  
  # Split the string into individual entrez IDs
  entrez_ids <- unlist(strsplit(id_string, "/"))
  
  # Map each ID to gene symbol
  symbols <- mapIds(
    db,
    keys = entrez_ids,
    column = "SYMBOL",
    keytype = "ENTREZID",
    multiVals = "first"  # or "list" if you want all matches
  )
  
  # Combine results back into a "/" separated string
  paste(unique(na.omit(symbols)), collapse = "/")
}

selected_genes <- read_tsv(args$input_genes, col_names = FALSE)$X1
genes_background <- read_tsv(args$input_background, col_names = FALSE)$X1

enrichGO.res <- enrichGO(gene = selected_genes, universe = genes_background, 
  OrgDb = organism, keyType = "SYMBOL", ont = "ALL", 
  pvalueCutoff = 1, pAdjustMethod = "fdr", qvalueCutoff = 1)
enrichGO.df <- as.data.frame(enrichGO.res)
if (nrow(enrichGO.df) > 0) {
    enrichGO.df$ONTOLOGY <- paste0("GO:", enrichGO.df$ONTOLOGY)
} 

if (length(selected_genes) == 0){
    enrichKEGG.df <- data.frame()
    colnames(enrichKEGG.df) <- colnames(enrichGO.df)
} else {
  # Map gene symbols to entrez IDs
  entrez_ids <- mapIds(org.Hs.eg.db,
                      keys = selected_genes,
                      column = "ENTREZID",
                      keytype = "SYMBOL",
                      multiVals = "first")

  entrez_ids_background <- mapIds(org.Hs.eg.db,
                      keys = genes_background,
                      column = "ENTREZID",
                      keytype = "SYMBOL",
                      multiVals = "first")

  enrichKEGG.res <- enrichKEGG(gene = entrez_ids, universe = entrez_ids_background, 
                      organism = "hsa", keyType = "ncbi-geneid", pvalueCutoff = 1, 
                      pAdjustMethod = "fdr", qvalueCutoff = 1)
  enrichKEGG.df <- as.data.frame(enrichKEGG.res)
  if (nrow(enrichKEGG.df) == 0) {
      enrichKEGG.df$ONTOLOGY <- character(0)
  } else {
      enrichKEGG.df$ONTOLOGY <- "KEGG"
      enrichKEGG.df$geneID <- sapply(enrichKEGG.df$geneID, map_multiple_ids, db = org.Hs.eg.db)
  }
  enrichKEGG.df$category <-   NULL
  enrichKEGG.df$subcategory <-  NULL
}


results <- rbind(enrichGO.df, enrichKEGG.df)
results$intersection <- results$geneID
results$geneID <- NULL


write_tsv(results, args$output)
