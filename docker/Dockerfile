# Analysis environment for all three pipelines in this repository:
# glmm (differential accessibility), scent (gene-peak links), fgwas (GWAS enrichment).
#
# Based on rocker/rstudio, so the image also serves as an interactive RStudio
# Server the same way as the lab's existing rstudio container.
#
# The built image is on Docker Hub -- there is no need to build it:
#
#   singularity build hfpef-multiome.sif docker://arushi98/hfpef-multiome:1.0
#
# To rebuild, the --platform flag is REQUIRED on Apple Silicon. fgwas is only
# distributed as an x86_64 build, so the image must be amd64 and will run under
# emulation on an M-series Mac:
#
#   docker build --platform linux/amd64 -t hfpef-multiome:1.0 .
#   docker save hfpef-multiome:1.0 | gzip > hfpef-multiome.tar.gz
#   singularity build hfpef-multiome.sif docker-archive:hfpef-multiome.tar.gz
#
# Then point the pipelines at it:
#
#   nextflow run main.nf ... --container_r /path/to/hfpef-multiome.sif
#
# R 4.3.1 / Bioconductor 3.18 to match the published analysis. The rocker base
# serves CRAN from a dated snapshot, so unpinned installs stay reproducible.

FROM --platform=linux/amd64 rocker/rstudio:4.3.1

LABEL description="Analysis environment for the HFpEF skeletal muscle multiome paper"
LABEL r.version="4.3.1"
LABEL bioconductor.version="3.18"

RUN apt-get update && apt-get install -y --no-install-recommends \
    locales \
    gnupg \
    software-properties-common \
    wget \
    bzip2 \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libcairo2-dev \
    libxt-dev \
    libpng-dev \
    libfreetype6-dev \
    libtiff5-dev \
    libjpeg-dev \
    libgsl-dev \
    librsvg2-dev \
    libnode-dev \
    libv8-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libproj-dev \
    libbz2-dev \
    liblzma-dev \
    zlib1g-dev \
    libopenblas-dev \
    liblapack-dev \
    libgeos-dev \
    libgdal-dev \
    libudunits2-dev \
    libmagick++-dev \
    libhdf5-dev \
    libfftw3-dev \
    libgmp-dev \
    libglpk-dev \
    pkg-config \
    cmake \
    g++ \
    git \
    python3-pip \
    bedtools \
    && locale-gen en_US.UTF-8 \
    && update-locale LANG=en_US.UTF-8 \
    && rm -rf /var/lib/apt/lists/*

ENV LANG=en_US.UTF-8 \
    LC_ALL=en_US.UTF-8
# scent/bin/scent.R and glmm/bin/peak_mat_r_obj.R read the h5ad through
# reticulate rather than through zellkonverter's basilisk environment, so pin
# the interpreter explicitly.
ENV RETICULATE_PYTHON=/usr/bin/python3

RUN echo "options(repos = c(CRAN = 'https://cran.rstudio.com/'), download.file.method = 'libcurl')" \
    >> /usr/local/lib/R/etc/Rprofile.site

# ------------------------------------------------------------------- fgwas
# From bioconda rather than source: fgwas 0.3.6 dates from 2015 and its
# autotools build does not survive a modern GCC without patching. micromamba is
# used only to place this one binary -- R comes from the base image, bedtools
# from apt, python from pip.
ENV MAMBA_ROOT_PREFIX=/opt/conda
RUN wget -qO- https://micro.mamba.pm/api/micromamba/linux-64/latest \
      | tar -xvj -C /usr/local bin/micromamba \
    && micromamba create -y -p /opt/conda/envs/fgwas -c conda-forge -c bioconda fgwas=0.3.6 \
    && micromamba clean --all --yes \
    && /opt/conda/envs/fgwas/bin/fgwas 2>&1 | head -2
ENV PATH=/opt/conda/envs/fgwas/bin:$PATH

# ------------------------------------------------------------------ python
# anndata is pinned to the version used for the analysis. numpy/scipy/pandas are
# slightly newer than the originals (1.21.2 / 1.7.1 / 1.3.2), which predate
# python 3.10 and have no wheels for it. pandas is held below 2.2 because
# fgwas/bin/compile_single.py uses read_csv(delim_whitespace=...), which pandas 3
# removes.
RUN pip3 install --no-cache-dir \
        anndata==0.9.2 \
        numpy==1.24.4 \
        scipy==1.10.1 \
        pandas==1.5.3 \
        h5py==3.10.0 \
    && python3 -c "import anndata, numpy, scipy, pandas, h5py; print('python ok', anndata.__version__)"

# --------------------------------------------------------- R: model packages
# Order matters: Matrix, RcppEigen and TMB must be in place before glmmTMB,
# which links against the binaries present at install time and fails to load if
# they are later replaced by different versions.
RUN R -e "install.packages('remotes'); stopifnot(requireNamespace('remotes', quietly=TRUE))"
RUN R -e "remotes::install_version('Matrix', version='1.6-4', upgrade='never'); \
          stopifnot(packageVersion('Matrix') == '1.6.4')"
RUN R -e "remotes::install_version('RcppEigen', version='0.3.3.9.4', upgrade='never'); \
          remotes::install_version('TMB', version='1.9.15', upgrade='never'); \
          stopifnot(all(sapply(c('RcppEigen','TMB'), requireNamespace, quietly=TRUE)))"
RUN R -e "remotes::install_version('lme4', version='1.1-35.5', upgrade='never'); \
          remotes::install_version('glmmTMB', version='1.1.10', upgrade='never'); \
          library(glmmTMB); stopifnot(packageVersion('glmmTMB') == '1.1.10')"
RUN R -e "remotes::install_version('zoo', version='1.8-12', upgrade='never'); \
          remotes::install_version('lmtest', version='0.9-40', upgrade='never'); \
          stopifnot(requireNamespace('lmtest', quietly=TRUE))"

# ---------------------------------------------------------- R: general utils
RUN R -e "pkgs <- list(dplyr='1.1.4', magrittr='2.0.1', glue='1.8.0', pbmcapply='1.5.1', \
                       optparse='1.6.6', reticulate='1.20', fastglm='0.0.3'); \
          for (p in names(pkgs)) remotes::install_version(p, version=pkgs[[p]], upgrade='never'); \
          stopifnot(all(sapply(names(pkgs), requireNamespace, quietly=TRUE)))"
RUN R -e "pkgs <- list(Hmisc='5.2-1', R.utils='2.12.3', data.table='1.14.10', stringr='1.5.1'); \
          for (p in names(pkgs)) remotes::install_version(p, version=pkgs[[p]], upgrade='never'); \
          stopifnot(all(sapply(names(pkgs), requireNamespace, quietly=TRUE)))"

# Plotting for the fgwas forest plots. Left unpinned: the analysis ran these
# from a separate conda R (ggplot2 3.2.1, cowplot 1.0.0, both from 2019) that
# will not install on R 4.3.1. Only the figure's appearance depends on them.
RUN R -e "install.packages(c('ggplot2','cowplot','tidyr')); \
          stopifnot(all(sapply(c('ggplot2','cowplot','tidyr'), requireNamespace, quietly=TRUE)))"

# ------------------------------------------------------ R: Bioconductor 3.18
RUN R -e "install.packages('BiocManager'); \
          BiocManager::install(version='3.18', ask=FALSE, update=FALSE); \
          stopifnot(requireNamespace('BiocManager', quietly=TRUE))"
RUN R -e "BiocManager::install(c('SingleCellExperiment','SummarizedExperiment','zellkonverter'), ask=FALSE, update=FALSE); \
          stopifnot(all(sapply(c('SingleCellExperiment','SummarizedExperiment','zellkonverter'), requireNamespace, quietly=TRUE)))"
RUN R -e "remotes::install_version('Seurat', version='5.0.1', upgrade='never'); \
          stopifnot(packageVersion('Seurat') == '5.0.1')"

# ---------------------------------------------------------------- R: SCENT
# NOT the upstream release. SCENT_algorithm_fast() exists only in this fork;
# see scent/README.md. Pinned to the commit the published analysis used.
RUN R -e "remotes::install_github('arushiv/SCENT', ref='dcf4ffc', upgrade='never'); \
          library(SCENT); stopifnot(exists('SCENT_algorithm_fast'))"

# ------------------------------------------------------------- smoke test
# Fail the build here rather than 48 hours into a job.
RUN R -e "for (p in c('SingleCellExperiment','SummarizedExperiment','Matrix','dplyr','magrittr', \
                      'glue','pbmcapply','glmmTMB','lmtest','optparse','reticulate','zellkonverter', \
                      'Seurat','fastglm','SCENT','ggplot2','cowplot','tidyr')) \
              library(p, character.only=TRUE); \
          cat('all R packages load\n')" \
    && fgwas 2>&1 | head -2 \
    && bedtools --version
