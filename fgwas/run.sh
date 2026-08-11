#!/bin/bash
#SBATCH -J fgwas
#SBATCH -t 168:00:00
#SBATCH --mem 4000M
#SBATCH --output=%u-%x-%j.log
#SBATCH --error=%u-%x-%j.err
# Edit for your cluster: allocation to charge.
#SBATCH --account=CHANGEME

# Submits the nextflow head job, which in turn submits one job per
# (trait, annotation). Run from an analysis directory containing data/ and
# config.yaml; results land in ./results. The pipeline itself is resolved
# relative to this script, so the repo can live anywhere.
#
#   sbatch /path/to/fgwas/run.sh
#
# Requires nextflow, fgwas and bedtools on PATH -- these processes run on the
# host rather than in a container. See requirements.txt for versions.

set -uo pipefail

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="${CONFIG:-config.yaml}"

nextflow -C "${PIPELINE_DIR}/nextflow.config" run "${PIPELINE_DIR}/main.nf" \
	-params-file "${CONFIG}" \
	-profile slurm \
	--slurm_account CHANGEME \
	-resume \
	-with-trace trace.txt
status=$?

# The per-SNP overlap columns are bulky and only needed to build the fGWAS
# input, so drop them once the run has succeeded.
if [ $status -eq 0 ]; then
	rm -rf results/intersect_temp
else
	echo "Nextflow failed (exit code $status); not deleting temp folder"
fi
