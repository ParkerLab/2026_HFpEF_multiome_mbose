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
| [`docker/`](docker/) | Dockerfile for the analysis environment shared by `glmm/`, `scent/` and `fgwas/` |

`glmm/`, `scent/` and `fgwas/` are Nextflow pipelines; each README covers its
inputs, how to run it, and the output columns.

## Software environment

The R / python stack for the three Nextflow pipelines is published as a single
container, [`arushi98/hfpef-multiome:1.0`](https://hub.docker.com/r/arushi98/hfpef-multiome)
(linux/amd64). Convert it once for the cluster and pass it to any of the
pipelines as `--container_r`:

```bash
singularity build hfpef-multiome.sif docker://arushi98/hfpef-multiome:1.0
```

See [`docker/README.md`](docker/) for what is pinned, and for rebuilding from
the Dockerfile.

Differential cell type abundance, differential gene expression and gene set
enrichment are in the R scripts at the top level.

## Data

Participant-level data are not included in this repository. See the data
availability statement in the paper for the accession.
