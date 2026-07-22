# Code used to run milo, identify differentially abundant cell types, and 
# visualize the results.

# Load libraries
library(Seurat)
library(tidyverse)
library(tidyr)
library(ggplot2)
library(gridExtra)
library(glue)
library(miloR)
library(SingleCellExperiment)
library(patchwork)
library(glue)
library(Matrix)
library(scater)
library(clusterProfiler)
library(GO.db)
library(glue)
library(ontologyIndex)
library(enrichplot)
library("org.Hs.eg.db", character.only = TRUE)
library(ggrepel)
set.seed(2024)


### Create milo object and perform differential abundance analysis
# Read in the Seurat object
seurat <- readRDS("./data/processed/multiome_seurat_object.rds")
rownames(seurat@assays$RNA@layers$counts) <-  rownames(seurat@assays$RNA@features)
colnames(seurat@assays$RNA@layers$counts) <- rownames(seurat@graphs[["SCT_snn"]])
rownames(seurat@meta.data) <- rownames(seurat@assays$RNA@cells)
seurat@meta.data$samp <- gsub("-", "_", seurat@meta.data$samp)

# Subset the Seurat object to include only multiome modality and HFpEF and 
# No-HFPEF groups
seurat <- subset(seurat, modality == 'multiome')
seurat <- subset(seurat, group %in% c("No-HFPEF", "HFPEF"))

# Create milo object and build graph
milo <- Milo(as.SingleCellExperiment(seurat))
milo <- buildGraph(milo, k = 70, d = 25, reduced.dim = "HARMONYINTEGRATION_REDUCTION")
milo <- makeNhoods(milo, prop=0.05, k = 70, d=25, refined = TRUE)
milo <- countCells(milo, meta.data = as.data.frame(colData(milo)), sample="samp")
milo <- calcNhoodDistance(milo, d=25, reduced.dim = "HARMONYINTEGRATION_REDUCTION")

# Format cell type labels for plotting
milo$Group <- ifelse(milo$group == "No-HFPEF", "NoHFPEF", milo$group)
milo$sct.celltype <- ifelse(milo$sct.fine %in% c("Smooth_muscle", "Pericytes"), milo$sct.fine, milo$sct.coarse)
milo$sct.celltype <- factor(milo$sct.celltype, levels = unique(milo$sct.celltype))
milo$sct.celltype.formatted <- gsub("_", " ", milo$sct.celltype)
milo$sct.celltype.formatted <- gsub("Mixed", "Mixed muscle fiber", milo$sct.celltype.formatted)
unique(milo$sct.celltype.formatted)
milo$sct.celltype.formatted <- factor(milo$sct.celltype.formatted, levels = unique(milo$sct.celltype.formatted))

# Define study design with covariates and contrast direction
design <- data.frame(colData(milo))[,c( "Group", "batch", "sex_label", "samp", "age")]
design <- unique(design)
design$Group <- factor(design$Group, levels = c("NoHFPEF", "HFPEF"))
rownames(design) <- design$samp
contrast.1 <- c("GroupNoHFPEF - GroupHFPEF")
cond <- factor(colData(milo)$Group)
cond <- relevel(cond, ref = "NoHFPEF")
colData(milo)$Group <- cond

# Perform differential abundance analysis
da_results <- testNhoods(milo, design = ~ batch + sex_label + age + Group , 
    design.df = design, reduced.dim="HARMONYINTEGRATION_REDUCTION")

# Get order of cell types based on cluster size
ordered_celltypes <- data.frame(table(select(as.data.frame(colData(milo)), c(sct.celltype.formatted))))
colnames(ordered_celltypes) <- c("celltype", "n")
ordered_celltypes$celltype <- factor(ordered_celltypes$celltype, levels = ordered_celltypes$celltype[rev(order(ordered_celltypes$n))])



milo <- buildNhoodGraph(milo)

# Plot fig. 2E 
nh_graph_pl <- plotNhoodGraphDA(milo, da_results, layout="HARMONYINTEGRATION_UMAP_DIM25", alpha=0.25) 
nh_graph_pl <- nh_graph_pl +
    scale_fill_gradient2(high = "#d95f02", mid = "white", low = "#1f77b4", name = "log2FC") +
    theme(                   panel.background = element_blank(),
        panel.border = element_blank(),
                plot.background = element_blank(),
        legend.background = element_blank())

ggsave(plot = nh_graph_pl, filename = "./paper_figures/fig2/hvd_neighborhoods_coarse_multiome.png", dpi = 300, width = 5.434, height = 6.664)


# Annotate neighborhoods by cell type cluster label 
da_results <- annotateNhoods(milo, da_results, coldata_col = "sct.celltype.formatted")
da_results <- groupNhoods(milo, da_results)
# Remove neighborhorhoods with mixed cell type identity
da_results$sct.celltype.formatted <- ifelse(da_results$sct.celltype.formatted < 0.8, "Mixed-milo", da_results$sct.celltype.formatted)
# Format labels for plotting
keep_ordered_celltypes <- intersect(ordered_celltypes$celltype, unique(da_results$sct.celltype.formatted))
da_results$sct.celltype.formatted <- factor(da_results$sct.celltype.formatted, levels = c(as.character(keep_ordered_celltypes)))
da_results$sct.celltype.formatted <- factor(da_results$sct.celltype.formatted, 
    levels = rev(c("Type 1", "Type 1s", "Type 2a", "Type 2x", "Mixed muscle fiber", 
    "Type 2 GALNTL6", "Type 2 ANKRD1","FAP", "Endothelial", "Smooth muscle", 
    "Pericytes", "NMJ", "Neuronal", "Satellite", "Immune", "Adipocyte")))

# Plot fig. 2f
p <- plotDAbeeswarm(subset(da_results, sct.celltype.formatted != "Mixed-milo"), group.by = "sct.celltype.formatted") 
p <- p + theme(axis.title.y =element_blank(),
                   panel.background = element_blank(),
    panel.border = element_blank(),
               plot.background = element_blank(),
          axis.title.x =element_text(color = "black", size = 14),
         axis.text.x = element_text(size = 12, color = "black"),
         axis.text.y = element_text(size =12, color = "black"),
              rect = element_rect(fill = "transparent")) +
        guides(x = guide_axis(position = "bottom"), y = guide_axis(position = "right")) +
        scale_color_gradient2(high = "#d95f02", mid = "white", low = "#1f77b4") +
        labs(x = "Log2 Fold Change")

ggsave(plot = p, filename = "./../../paper_figures/fig2/hvd_beeswarm_coarse_multiome.png", dpi = 300, width = 1.641 * 2, height = 2.790 * 2)

### Identify marker genes for Type 1s neighborhoods enriched in HFpEF relative to
### Type 1 neighborhoods enriched in Healthy Controls

# Define Type 1s neighborhoods enriched in HFpEF and Type 1 neighborhoods
# enriched in Healthy Controls
da_results$NhoodGroup <- ifelse(da_results$sct.celltype.formatted %in% c("Type 1") & da_results$SpatialFDR < 0.05 & da_results$logFC < 0, "HFpEF_depleted", 
                               ifelse(da_results$sct.celltype.formatted %in% c("Type 1s") & da_results$SpatialFDR < 0.05 & da_results$logFC > 0, "HFpEF_enriched", "other"))

# Read in background (genes expressed in type 1 + type 1s clusters)
background_genes <- read_tsv("./gene_lists/Type_1.1s.gene_list.tsv", col_names = FALSE)$X1

# Run neighborhood-level marker gene analysis
nhood_markers <- findNhoodGroupMarkers(milo, da_results, subset.row = background_genes, 
                                       subset.nhoods = da_results$NhoodGroup %in% c("HFpEF_depleted","HFpEF_enriched"),
                                       aggregate.samples = TRUE, sample_col = "Sample")
# Helper function
neglog10pval <- function(logfc, pval){
    result <- ifelse(logfc > 0, -1 * log10(pval), log10(pval))
    return(result)
}

nhood_markers$`Signed -log10(padj)` <- neglog10pval(nhood_markers$logFC_HFpEF_enriched, nhood_markers$adj.P.Val_HFpEF_enriched)

set.seed(2025)

# Define significant marker genes
background <- nhood_markers$GeneID
sig.genes.hfpef.enriched <- subset(nhood_markers, adj.P.Val_HFpEF_enriched < 0.01 & logFC_HFpEF_enriched > 0)$GeneID
sig.genes.hfpef.depleted <- subset(nhood_markers, adj.P.Val_HFpEF_depleted < 0.01 & logFC_HFpEF_depleted > 0)$GeneID

background <- nhood_markers$GeneID
sig.genes.hfpef.enriched <- subset(nhood_markers, adj.P.Val_HFpEF_enriched < 0.01 & logFC_HFpEF_enriched > 0)$GeneID
sig.genes.hfpef.depleted <- subset(nhood_markers, adj.P.Val_HFpEF_depleted < 0.01 & logFC_HFpEF_depleted > 0)$GeneID

res <- nhood_markers
res$fdr <- res$adj.P.Val_HFpEF_enriched
res$coef <- res$logFC_HFpEF_enriched
res$pvalue <- res$fdr

sigGenes <- res[res$fdr < 0.01, ]
sigGenes$abscoef <- abs(sigGenes$coef)  

topEffectSizeGenes <- sigGenes[order(sigGenes$abscoef, decreasing = TRUE), ][1:10, ]
topSigGenes <- sigGenes[order(sigGenes$fdr), ][1:10, ]

topGenes <- unique(rbind(topEffectSizeGenes, topSigGenes))

res$color <- ifelse(res$fdr < 0.05 & res$coef > 0, "#d95f02",
                    ifelse(res$fdr < 0.05 & res$coef < 0, "#1f77b4", "black"))
# Plot fig. 2g
volcanoPlot <- ggplot(res, aes(x=coef, y=-log10(pvalue), color=color)) +
    geom_point(size = 1) +
    scale_color_identity() +
    xlab("Log2 Fold Change") + ylab("-Log10 p-Value") +
    theme_minimal(base_size = 18) +
    theme(legend.position = "none",
        axis.text.x = element_text(color = "black"),
        axis.text.y = element_text(color = "black")) +
    geom_label_repel(data=topGenes, aes(label=GeneID), box.padding = 0.35, point.padding = 0.5,
                    size=4, color = "black") +
    labs(x = "Log2 Fold Change", y = "-Log10(adjusted pvalue)")
ggsave(filename = "./paper_figures/fig2/marker_enrichment_milo_multiome_volcano.png", plot = volcanoPlot, dpi = 300, width = 1.142 * 3, height = 2.791 * 3)

### Run gene set enrichment of neighborhood markers

# First, define helper functions to run enrichment analysis using clusterProfiler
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
run_enrich <- function(selected_genes, genes_background){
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
          enrichKEGG.df$geneID <- suppressMessages(sapply(enrichKEGG.df$geneID, map_multiple_ids, db = org.Hs.eg.db))
      }

      enrichKEGG.df$category <-   NULL
      enrichKEGG.df$subcategory <-  NULL
    }

    results <- rbind(enrichGO.df, enrichKEGG.df)
    results$intersection <- results$geneID
    results$geneID <- NULL


    return(results)
}

combined_results <- run_enrich(c(sig.genes.hfpef.enriched, sig.genes.hfpef.depleted), background) %>% mutate(regulation = "HFpEF, Type 1s Markers") %>% subset(p.adjust < 0.05) %>% arrange(p.adjust)
combined_results$Description_full <- paste0(combined_results$ONTOLOGY, " ", combined_results$Description)
combined_results$Description_full <- factor(combined_results$Description_full, levels = rev(arrange(combined_results, RichFactor))$Description_full)

# Plot fig. 2h
p <- ggplot(combined_results, aes(x = RichFactor, y = Description_full, color = p.adjust, size = Count)) +
    geom_point() +
    scale_color_gradient(high = "blue", low = "red") +
    theme_minimal(base_size = 20) +
    guides(color= guide_colorbar(reverse = TRUE)) +
    theme(
        legend.position = c(0.78, 0.28),
        axis.text.y = element_text(color = "black", size = 10),
        axis.text.x = element_text(color = "black", size = 10),
        plot.margin = margin(0,0,0,0, "cm")
    ) +
    labs(y = "", x = "GeneRatio", size = "Gene\nCount")
ggsave(plot = p, filename = "./../../paper_figures/fig2/marker_enrichment_milo_multiome.png", dpi = 600, width = 2.067 * 3, height= 3.165 * 3)