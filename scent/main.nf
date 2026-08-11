#!/usr/bin/env nextflow

/*
 * Gene-peak link testing with SCENT.
 *
 * For each cell-type cluster, candidate gene-peak pairs are tested for
 * association between chromatin accessibility and gene expression across single
 * nuclei, using paired snRNA and snATAC from the same multiome nuclei.
 *
 * Pairs are split into `cluster_splits` chunks per cluster so the large clusters
 * parallelise across the scheduler; chunks are concatenated downstream.
 *
 * NOTE: bin/scent.R calls SCENT_algorithm_fast(), which is only in the modified
 * SCENT described in the README -- the upstream release will not work.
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

	input_atac = getfile(params.input_atac)
	input_rna = getfile(params.input_rna)
	input_meta = getfile(params.input_meta)

	// Candidate pairs are per cluster; the filename prefix is the cluster name.
	input_gene_peak = channel_glob(params.input_gene_peak)

	// One task per (cluster, chunk). n_chunks is per-cluster because the number
	// of candidate pairs differs by orders of magnitude between clusters.
	chunks = []
	for (clust in params.clusters) {
		n_chunks = params.cluster_splits[clust]
		chunks << [clust, n_chunks, (1..n_chunks).toList()]
	}
	in_chan = Channel.fromList(chunks).transpose()

	// cluster, gene_peak, n_chunks, chunk_number, atac, rna, meta
	input = input_gene_peak
		.combine(in_chan, by: 0)
		.combine(input_atac)
		.combine(input_rna)
		.combine(input_meta)

	scent(input)
}


process scent {
	/* SCENT on one chunk of one cluster's candidate gene-peak pairs.

	   errorStrategy 'ignore': individual chunks can fail on degenerate pairs,
	   and the downstream summary globs whatever completed rather than requiring
	   every chunk. Check the trace for the failure count before interpreting. */
	publishDir "${params.results}/scent", mode: "rellink"
	time '48h'
	memory '80G'
	cpus 16
	errorStrategy 'ignore'
	container params.container_r
	tag "${cluster}.${n_chunks}.${chunk_number}"

	input:
	tuple val(cluster), path(gene_peak), val(n_chunks), val(chunk_number), path(atac), path(rna), path(meta)

	output:
	tuple val(cluster), val(n_chunks), val(chunk_number), path("${cluster}.${n_chunks}.${chunk_number}.tsv")

	"""
	scent.R --cluster $cluster --atac $atac --rna $rna --meta $meta \
		--n_chunks $n_chunks --chunk_number $chunk_number \
		--gene_peak $gene_peak --prefix ${cluster}.${n_chunks}.${chunk_number} \
		--n_threads ${task.cpus} --samplingseq ${params.samplingseq}
	"""
}


workflow.onComplete {
	if (!params.email) {
		return
	}
	subject = workflow.success ? "SCENT complete" : "SCENT error"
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
