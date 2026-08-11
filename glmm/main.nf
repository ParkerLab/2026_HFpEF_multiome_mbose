#!/usr/bin/env nextflow

/*
 * Differential chromatin accessibility with a negative-binomial GLMM.
 *
 * Input is a per-cluster-annotation peak x nucleus count matrix (h5ad, from
 * snapATAC2) plus a nucleus metadata table. For each cell-type cluster and each
 * case/control contrast, every peak called in that cluster is fit with a
 * negative-binomial mixed model that treats the nucleus-to-donor mapping as a
 * random effect, and tested against a null model without the group term.
 *
 * Two model variants are run, chosen by contrast:
 *
 *   lmm       unpaired contrasts (e.g. No-HFPEF vs HFPEF). Adjusts for age,
 *             batch and sex; donor is a random effect. -> bin/glmnb.R
 *
 *   lmm_samp  the paired contrast (baseline vs follow-up biopsy of the same
 *             donors). Donor is modelled both as a random effect on all donors
 *             and as a fixed effect on the paired-only subset. -> bin/glmnb_samp.R
 *
 * Peaks are split into `cluster_splits` chunks per cluster so that the large
 * clusters parallelise across the scheduler; chunks are concatenated downstream.
 *
 * Usage:
 *   nextflow -C nextflow.config run main.nf -params-file config.yaml -profile slurm -resume
 */

nextflow.enable.dsl = 2

// Build [prefix, file] pairs from a [glob, suffix-to-strip] parameter pair.
def channel_glob(p) {
	return Channel.fromPath(p[0], type: 'any').map{ it -> [it.name.replaceAll(p[1], ""), it] }
}

def getfile(p) {
	return Channel.fromPath(p)
}


workflow {

	// Counts and peak calls are keyed by cluster annotation; the "pf." project
	// prefix on the filenames is dropped so the two channels join on the
	// annotation alone.
	atac = channel_glob(params.atac_counts).map{ it -> [it[0].replaceAll("pf.", ""), it[1]] }
	peaks = channel_glob(params.merged_peaks).map{ it -> [it[0].replaceAll("pf.", ""), it[1]] }

	// h5ad -> SingleCellExperiment, once per annotation (cached via storeDir).
	convert(atac.combine(getfile(params.metadata)))

	// One task per (annotation, cluster, chunk). n_chunks is per-cluster because
	// peak counts differ by orders of magnitude between fibre types and rare cells.
	clusters = []
	for (annot in params.cluster_kind) {
		for (clust in params.clusters[annot]) {
			n_chunks = params.cluster_splits[clust]
			clusters << [annot, clust, n_chunks, (1..n_chunks).toList()]
		}
	}
	clustch = Channel.fromList(clusters).transpose()

	// annot, sce, peaks, cluster, n_chunks, chunk_number, contrast
	input = convert.out
		.combine(peaks, by: 0)
		.combine(clustch, by: 0)
		.combine(Channel.fromList(params.contrasts))

	lmm(input.filter{ it[6] != params.paired_contrast })
	lmm_samp(input.filter{ it[6] == params.paired_contrast })
}


process convert {
	/* h5ad -> SingleCellExperiment .rda, with age and study joined on from the
	   nucleus metadata. storeDir (not publishDir) because this is expensive and
	   shared by every downstream task for that annotation. */
	storeDir "${params.results}/prep"
	time '8h'
	memory '80G'
	cpus 1
	errorStrategy 'finish'
	container params.container_r
	tag "${annot}"

	input:
	tuple val(annot), path(h5ad), path(meta)

	output:
	tuple val(annot), path("${annot}.counts.rda")

	"""
	peak_mat_r_obj.R $h5ad ${annot}.counts.rda $meta
	"""
}


process lmm {
	/* NB-GLMM for unpaired contrasts. */
	publishDir "${params.results}/lmm", mode: "rellink"
	time '48h'
	memory '80G'
	cpus 16
	errorStrategy 'finish'
	container params.container_r
	tag "${annot}.${cluster}.${contrast}.${n_chunks}.${chunk_number}"

	input:
	tuple val(annot), path(sce), path(peaks), val(cluster), val(n_chunks), val(chunk_number), val(contrast)

	output:
	tuple val(cluster), val(contrast), val(n_chunks), path("${annot}.${cluster}.${contrast}.${n_chunks}.${chunk_number}.tsv")

	script:
	// Donors to drop for this contrast, e.g. a repeat biopsy of an individual
	// already represented. Declared in config.yaml rather than in the R script.
	def excluded = (params.exclude_samples instanceof Map ? (params.exclude_samples[contrast] ?: []) : []).join(',')
	def exclude_arg = excluded ? "--exclude_samples ${excluded}" : ''
	"""
	glmnb.R --cluster $cluster --peaks $peaks --contrast $contrast --sce $sce \
		--n_chunks $n_chunks --chunk_number $chunk_number --annot $annot $exclude_arg \
		--prefix ${annot}.${cluster}.${contrast}.${n_chunks}.${chunk_number} --n_threads ${task.cpus}
	"""
}


process lmm_samp {
	/* NB-GLMM for the paired contrast: donor as a random effect across all
	   donors, and as a fixed effect within the paired-only study subset. */
	publishDir "${params.results}/lmm_samp", mode: "rellink"
	time '48h'
	memory '80G'
	cpus 16
	errorStrategy 'finish'
	container params.container_r
	tag "${annot}.${cluster}.${contrast}.${n_chunks}.${chunk_number}"

	input:
	tuple val(annot), path(sce), path(peaks), val(cluster), val(n_chunks), val(chunk_number), val(contrast)

	output:
	tuple val(cluster), val(contrast), val(n_chunks), path("${annot}.${cluster}.${contrast}.${n_chunks}.${chunk_number}.tsv")

	script:
	def excluded = (params.exclude_samples instanceof Map ? (params.exclude_samples[contrast] ?: []) : []).join(',')
	def exclude_arg = excluded ? "--exclude_samples ${excluded}" : ''
	"""
	glmnb_samp.R --cluster $cluster --peaks $peaks --contrast $contrast --sce $sce \
		--n_chunks $n_chunks --chunk_number $chunk_number --annot $annot $exclude_arg \
		--paired_study ${params.paired_study} \
		--prefix ${annot}.${cluster}.${contrast}.${n_chunks}.${chunk_number} --n_threads ${task.cpus}
	"""
}


workflow.onComplete {
	if (!params.email) {
		return
	}
	subject = workflow.success ? "ATAC glmm complete" : "ATAC glmm error"
	['mail', '-s', subject, params.email].execute() << """

	Pipeline execution summary
	---------------------------
	Completed at: ${workflow.complete}
	Duration	: ${workflow.duration}
	Success		: ${workflow.success}
	workDir		: ${workflow.workDir}
	exit status : ${workflow.exitStatus}
	Error report: ${workflow.errorReport ?: '-'}
	"""
}
