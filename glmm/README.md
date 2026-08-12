# Differential chromatin accessibility (NB-GLMM)

Nextflow pipeline for testing differential chromatin accessibility between
conditions in single-nucleus ATAC data, per cell-type cluster.

Counts are modelled at the level of the individual nucleus with a negative
binomial GLMM, so within-donor correlation is handled by a random effect rather
than by pseudobulking. Each peak is tested by likelihood-ratio against the same
model without the condition term.

## Models

For an unpaired contrast (`bin/glmnb.R`):

```
counts ~ group + age + batch + sex_label + offset(log(total_counts)) + (1|samp)
```

tested against the same model without `group`.

For the paired contrast — baseline vs follow-up biopsy of the same donors —
(`bin/glmnb_samp.R`) two models are fit per peak and both are reported:

| `model` column | donors | donor term |
| --- | --- | --- |
| `random_individual` | all donors in the contrast | `(1\|individual)` |
| `fixed_individual_paired` | `paired_study` donors only, i.e. those sampled at both timepoints | `individual` as fixed effect |

Both are written to the output so the choice of donor set is visible, but the
results reported in the paper are the **`fixed_individual_paired`** rows. Filter
on the `model` column to reproduce them.

In all models `samp` is the sample-level random effect that nests nuclei,
`total_counts` is the nucleus's coverage across the peaks tested in that cluster
(used as an offset), and `individual` is the donor, derived by stripping the
batch suffix from the sample ID so repeat biopsies of one donor share a level.

## Inputs

| Parameter | What it is |
| --- | --- |
| `atac_counts` | snapATAC2 peak × nucleus count matrix, `.h5ad`, one per cluster annotation |
| `merged_peaks` | merged peak table with one boolean column per cluster marking peaks called in it |
| `metadata` | per-nucleus metadata TSV |

The metadata TSV must have `library` and `atac` (the barcode), which are joined
as `<library>.:<barcode>` to match the h5ad column names, plus `age` and `study`.
The h5ad `obs` table must already carry `group`, `batch`, `sex_label`, `samp` and
the cluster assignment column named by `cluster_kind`.

Participant-level metadata is not distributed with this repository; see the data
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

Peaks are split into `cluster_splits` chunks per cluster so that large clusters
parallelise across the scheduler. The chunks are independent and are meant to be
concatenated afterwards. Set every cluster to `1` to disable chunking.

### Software

All R is executed inside a Singularity container, passed to the pipeline as
`--container_r`. The environment is published as
[`arushi98/hfpef-multiome:1.0`](https://hub.docker.com/r/arushi98/hfpef-multiome);
build the `.sif` once with

```bash
singularity build hfpef-multiome.sif docker://arushi98/hfpef-multiome:1.0
```

See [`../docker`](../docker) for what it contains and how to rebuild it.
`requirements.txt` lists the versions the published analysis
ran with: R 4.3.1 / Bioconductor 3.18 / python 3.8, `glmmTMB` 1.1.10 on `TMB`
1.9.15 and `Matrix` 1.6-4, `lmtest` 0.9-40, `SingleCellExperiment` 1.24.0,
`zellkonverter` 1.12.1 and `anndata` 0.9.2. Nextflow >= 21.04.1.

## Outputs

`results/lmm/` and `results/lmm_samp/` hold one TSV per (annotation, cluster,
contrast, chunk), named `<annot>.<cluster>.<contrast>.<n_chunks>.<chunk>.tsv`.

| Column | Meaning |
| --- | --- |
| `index` | peak, `chr:start-end` |
| `group_i` | the group coefficient that was tested |
| `estimate`, `se`, `z` | log fold change of the alternate vs reference level, its standard error, and Wald z |
| `p_GLMMNB` | Wald p-value for the group coefficient |
| `p_LRT` | likelihood-ratio p-value, full vs null model — this is the p-value used downstream |
| `model` | `random_individual` or `fixed_individual_paired` (paired contrast only) |
| `n_individuals_ref`, `n_individuals_alt` | distinct donors on each side of the contrast, for the model in that row |

A peak whose fit fails to converge is returned with `NA` statistics rather than
dropped, so chunk output is the same length as its slice of the peak list.

Multiple-testing correction is not done here — the chunks are concatenated and
q-values computed per cluster downstream, since FDR is only meaningful across the
full set of peaks tested in a cluster.
