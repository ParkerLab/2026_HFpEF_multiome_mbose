# GWAS enrichment of chromatin annotations (fGWAS)

Nextflow pipeline for testing whether trait-associated variants are enriched in
chromatin annotations derived from the snATAC data, using
[fGWAS](https://github.com/joepickrell/fgwas).

Each annotation is fitted **on its own** — this is a set of single-annotation
models per trait, not one joint model — so the reported enrichments are marginal
and correlated annotations are not competed against each other.

## Pipeline

| Process | |
| --- | --- |
| `intersect_annots` | one 0/1 SNP overlap column per (trait, annotation) |
| `collapse_intersects` | paste those columns onto the trait's summary statistics |
| `fgwas_single_annot` | fit fGWAS with one annotation |
| `plot` | compile a trait's annotations into a table and draw a forest plot |

## Inputs

| Parameter | What it is |
| --- | --- |
| `gwas` | fGWAS-format summary statistics, one file per trait |
| `gwas_beds` | the same SNPs as BED, for annotation overlap |
| `annotations` | annotation BED files, one per annotation |
| `trait_metadata` | trait ID → display name, shipped in `data/` |

For all three globs the remaining filename prefix becomes the trait or
annotation name. The trait prefix must match the `trait` column of
`data/trait_metadata.tsv`.

**`gwas_beds` must be in the same row order as `gwas`.** The overlap columns are
pasted onto the summary statistics positionally, with no key to join on, so a
reordering between the two would silently misalign every annotation.

Summary statistics are not distributed here; they are public GWAS datasets, and
the traits used are listed in the paper.

### Annotations

The annotations tested were built from the outputs of the other pipelines in
this repository:

- `<cluster>.peaks.bed` — peaks called in that cell-type cluster
- `<cluster>.DA.bed` — differentially accessible peaks (see [`../glmm`](../glmm))
- `<cluster>.up_in_HFpEF.bed`, `<cluster>.down_in_HFpEF.bed` — DA peaks by direction
- `<cluster>.reversed_in_followup.bed` — DA peaks whose direction reverses between the baseline and follow-up contrasts
- `<cluster>.linked.bed` — peaks linked to a differentially expressed gene (see [`../scent`](../scent))

## Running

```bash
nextflow -C nextflow.config run main.nf \
    -params-file config.yaml \
    -profile slurm \
    --slurm_account <allocation> \
    -resume
```

`run.sh` wraps this as a SLURM submission script and clears the bulky
`results/intersect_temp` staging directory on success. Use `-profile local` to
run without a scheduler.

### Software

Unlike the other pipelines here, these processes run **on the host, not in a
container** — `fgwas` and `bedtools` must be on `PATH`. See `requirements.txt`
for the versions used.

Both binaries are also present in the shared image,
[`arushi98/hfpef-multiome:1.0`](https://hub.docker.com/r/arushi98/hfpef-multiome),
if you would rather not install them; see [`../docker`](../docker) for how to
run the pipeline inside it.

## Outputs

| Path | |
| --- | --- |
| `results/formatted_input/<trait>.input.gz` | summary statistics with annotation indicator columns, the fGWAS input |
| `results/single_annot_fgwas/<trait>__annot__<annotation>.{params,llk,log}` | raw fGWAS output per fit |
| `results/figures/<trait>.results.tsv` | compiled table, one row per annotation |
| `results/figures/<trait>.results.<traitname>.{png,pdf}` | forest plot |

In the compiled table, `estimate`, `CI_lo` and `CI_hi` are the fGWAS enrichment
parameter and its confidence interval on the natural log scale; the plots convert
these to log2. `sig` is 1 when the confidence interval excludes zero on the side
of the estimate. fGWAS writes an open bound as `>x` or `<x` when the interval
runs off the parameter grid; those are read as `NA`, so such annotations are
never called significant.
