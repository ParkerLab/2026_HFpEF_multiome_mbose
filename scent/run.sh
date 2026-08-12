#!/bin/bash
#SBATCH -J scent
#SBATCH -t 168:00:00
#SBATCH --mem 4000M
#SBATCH --output=%u-%x-%j.log
#SBATCH --error=%u-%x-%j.err
# Edit for your cluster: allocation to charge.
#SBATCH --account=CHANGEME

# Submits the nextflow head job, which in turn submits one job per chunk.
# Run from an analysis directory containing data/ and config.yaml; results land
# in ./results. The pipeline itself is resolved relative to this script, so the
# repo can live anywhere.
#
#   sbatch /path/to/scent/run.sh
#
# Requires nextflow and singularity on PATH, and a container with the R stack
# including the modified SCENT (see ../docker), pointed at by --container_r:
#
#   singularity build hfpef-multiome.sif docker://arushi98/hfpef-multiome:1.0

set -euo pipefail

module load singularity

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="${CONFIG:-config.yaml}"

nextflow -C "${PIPELINE_DIR}/nextflow.config" run "${PIPELINE_DIR}/main.nf" \
	-params-file "${CONFIG}" \
	-profile slurm \
	--slurm_account CHANGEME \
	--container_r /path/to/hfpef-multiome.sif \
	-resume \
	-with-trace trace.txt
