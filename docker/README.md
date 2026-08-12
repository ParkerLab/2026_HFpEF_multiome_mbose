# Container

One image covering all three pipelines in this repository: [`glmm`](../glmm),
[`scent`](../scent) and [`fgwas`](../fgwas).

R 4.3.1 / Bioconductor 3.18, matching the published analysis. Based on
`rocker/rstudio`, so the image also works as an interactive RStudio Server.

## Get the image

Built and published on Docker Hub as
[`arushi98/hfpef-multiome:1.0`](https://hub.docker.com/r/arushi98/hfpef-multiome)
(linux/amd64, ~1.3 GB compressed). There is no need to build it.

```bash
docker pull arushi98/hfpef-multiome:1.0
```

On a cluster, convert it once to a Singularity image:

```bash
singularity build hfpef-multiome.sif docker://arushi98/hfpef-multiome:1.0
```

## Use with the pipelines

Point `--container_r` at the `.sif`:

```bash
nextflow run main.nf -params-file config.yaml -profile slurm \
    --container_r /path/to/hfpef-multiome.sif
```

Nextflow can also pull it for you — `singularity.enabled` is already set in
each `nextflow.config`, so the Docker Hub URI works directly:

```bash
export NXF_SINGULARITY_CACHEDIR=/path/to/a/shared/cache   # visible to the compute nodes
nextflow run main.nf -params-file config.yaml -profile slurm \
    --container_r docker://arushi98/hfpef-multiome:1.0
```

Building the `.sif` yourself is the safer option on clusters whose compute
nodes have no outbound network.

`fgwas` runs on the host by default, since that is how the published analysis
was run. To run it in this container instead, add `--container_r` and enable
singularity in its profile — `fgwas` and `bedtools` are both in the image.

To pin by content rather than by tag:

```bash
singularity build hfpef-multiome.sif \
    docker://arushi98/hfpef-multiome@sha256:f68e13949e58292a5242fb1509abeb08468f75a3626065cd717f1842a415e976
```

## Rebuilding from the Dockerfile

The `--platform` flag is **required on Apple Silicon**: fgwas is only
distributed as an x86_64 build, so the image must be amd64 and will run under
emulation on an M-series Mac.

```bash
docker build --platform linux/amd64 -t hfpef-multiome:1.0 .
```

To move a locally built image to a cluster without going through a registry:

```bash
docker save hfpef-multiome:1.0 | gzip > hfpef-multiome.tar.gz
singularity build hfpef-multiome.sif docker-archive:hfpef-multiome.tar.gz
```

## What is pinned, and what is not

Every package the models depend on is pinned to the version used for the paper.
Three things deliberately differ, none of which affects a statistic:

| | Analysis | Image | Why |
| --- | --- | --- | --- |
| numpy / scipy / pandas | 1.21.2 / 1.7.1 / 1.3.2 | 1.24.4 / 1.10.1 / 1.5.3 | the originals predate python 3.10 and have no wheels for it. pandas is held below 2.2 because `compile_single.py` uses `read_csv(delim_whitespace=)`, removed in pandas 3 |
| ggplot2 / cowplot | 3.2.1 / 1.0.0 | current snapshot | the fgwas plots ran in a separate conda R; those 2019 versions will not install on R 4.3.1. Affects figure appearance only |
| bedtools | 2.28.0 | 2.30.0 (apt) | only `intersectBed -c` is used, unchanged between these versions |

`Matrix`, `RcppEigen` and `TMB` are installed before `glmmTMB` on purpose —
`glmmTMB` links against the binaries present at install time and fails to load
if they are replaced afterwards.

SCENT is installed from [`arushiv/SCENT`](https://github.com/arushiv/SCENT) at
commit `dcf4ffc`, **not** the upstream release: the pipeline calls
`SCENT_algorithm_fast()`, which exists only in that fork.

Each layer verifies its own installs, and the final layer loads every package
and runs both binaries, so a broken build fails at build time.
