# Single-nucleus multi-omics reveals reversible molecular signatures in skeletal muscle of patients with heart failure with preserved ejection fraction

Analysis code accompanying the manuscript.

Each analysis lives in its own directory with a README describing what it does
and how to run it.

| Directory | Analysis |
| --- | --- |
| [`glmm/`](glmm/) | Differential chromatin accessibility between conditions per cell-type cluster, negative-binomial GLMM on single-nucleus ATAC counts |
| [`scent/`](scent/) | Linking ATAC peaks to candidate target genes per cluster with SCENT, on paired snRNA + snATAC from the same nuclei |
| [`fgwas/`](fgwas/) | Enrichment of GWAS trait associations in chromatin annotations derived from the snATAC data |
| [`MultiveloVAE/`](MultiveloVAE/) | Multiome RNA + ATAC integration and MultiVelo/VAE modelling |

`glmm/`, `scent/` and `fgwas/` are Nextflow pipelines; each README covers its
inputs, how to run it, and the output columns.

Differential cell type abundance, differential gene expression and gene set
enrichment are in the R scripts at the top level.

## Data

Participant-level data are not included in this repository. See the data
availability statement in the paper for the accession.
