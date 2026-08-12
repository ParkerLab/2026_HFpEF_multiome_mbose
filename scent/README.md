# Gene-peak links (SCENT)

Nextflow pipeline for linking ATAC peaks to candidate target genes per cell-type
cluster, using [SCENT](https://github.com/immunogenomics/SCENT) on paired snRNA
and snATAC measured in the same multiome nuclei.

For each candidate gene-peak pair, SCENT regresses the gene's RNA counts on the
peak's binarised accessibility across single nuclei (Poisson, with an empirical
p-value obtained by bootstrap resampling), adjusting for age, sex, RNA
mitochondrial fraction, ATAC TSS enrichment, log RNA UMIs, batch and condition
group.

## Requires a modified SCENT

This pipeline calls `SCENT_algorithm_fast()`, which **is not in the upstream
SCENT release**. It comes from a fork that swaps `glm` for `fastglm`, bootstraps
based on the initial p-value rather than sequentially, and replaces the inner
loop with `lapply`, all to make a scan of this size tractable.

Install that fork, not upstream:

```r
remotes::install_github("arushiv/SCENT", ref = "dcf4ffc")
```

`dcf4ffc` is the commit the published analysis used. Installing upstream SCENT,
or the fork's `main` at some later point, is not guaranteed to reproduce these
results.

## Inputs

| Parameter | What it is |
| --- | --- |
| `input_atac` | ATAC peak × nucleus counts, SingleCellExperiment `.rda` |
| `input_rna` | RNA counts for the same nuclei, Seurat `.Rds` |
| `input_meta` | per-nucleus metadata TSV |
| `input_gene_peak` | candidate gene-peak pairs per cluster, two columns |

`input_atac` is the object produced by the `convert` step of the differential
accessibility pipeline ([`../glmm`](../glmm)) — it is reused here rather than
rebuilt.

RNA barcodes are expected as `<library>#<barcode>` and are rewritten internally
to the `<library>.:<barcode>` form used by the ATAC matrix and the metadata.

The metadata table needs a `cell` column matching the matrix column names, a
`coarse.clust` column, the five continuous covariates above, and **one-hot
encoded columns for each batch, condition group and sample** — `fastglm` accepts
only numeric predictors, so these cannot be passed as factors. One level of each
set is dropped as the reference category.

Participant-level data are not distributed with this repository; see the data
availability statement in the paper for the accession.

## Running

```bash
nextflow -C nextflow.config run main.nf \
    -params-file config.yaml \
    -profile slurm \
    --slurm_account <allocation> \
    --container_r /path/to/hfpef-multiome.sif \
    -resume
```

`run.sh` wraps this as a SLURM submission script. Use `-profile local` to run
without a scheduler.

Candidate pairs are split into `cluster_splits` chunks per cluster so that large
clusters parallelise; the chunks are independent and are concatenated afterwards.
The counts range from tens of pairs (Adipocyte, Smooth_muscle) to ~100k (Type_1),
hence the wide range of chunk counts in `config.yaml`.

Note that the `scent` process uses `errorStrategy 'ignore'`, so individual chunks
that fail do not stop the run. Check the trace for the failure count before
treating the concatenated output as complete.

### Software

R is executed inside a Singularity container, passed as `--container_r`. The
environment is published as
[`arushi98/hfpef-multiome:1.0`](https://hub.docker.com/r/arushi98/hfpef-multiome),
which already includes the SCENT fork above; build the `.sif` once with

```bash
singularity build hfpef-multiome.sif docker://arushi98/hfpef-multiome:1.0
```

See [`../docker`](../docker) for what it contains and how to rebuild it.
`requirements.txt` lists the versions the published analysis ran with.
Nextflow >= 21.04.1.

## Outputs

`results/scent/` holds one TSV per (cluster, chunk), named
`<cluster>.<n_chunks>.<chunk>.tsv`, written by SCENT itself. Columns are those of
`SCENT.result`: the gene and peak, the regression coefficient and its standard
error, the asymptotic p-value, and the bootstrap empirical p-value.

Multiple-testing correction is not done here — chunks are concatenated and
corrected downstream, since FDR is only meaningful across the full set of pairs
tested in a cluster.
