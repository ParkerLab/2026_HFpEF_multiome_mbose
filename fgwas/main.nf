#!/usr/bin/env nextflow

/*
 * GWAS enrichment of chromatin annotations with fGWAS.
 *
 * For each (trait, annotation) pair, SNPs in the GWAS summary statistics are
 * marked 0/1 for overlap with the annotation, and fGWAS fits the enrichment of
 * that annotation for trait association. Each annotation is fitted on its own
 * -- this is a set of single-annotation models, not one joint model -- and the
 * per-trait results are compiled and plotted as a forest plot.
 *
 *   intersect_annots     one 0/1 overlap column per (trait, annotation)
 *   collapse_intersects  paste the columns onto the trait's summary stats
 *   fgwas_single_annot   fit one annotation
 *   plot                 compile a trait's annotations and plot
 *
 * Usage:
 *   nextflow -C nextflow.config run main.nf -params-file config.yaml -profile slurm -resume
 */

nextflow.enable.dsl = 2

// Build [prefix, file] pairs from a [glob, suffix-to-strip] parameter pair.
def channel_glob(p) {
	return Channel.fromPath(p[0], type: 'any').map{ it -> [it.name.replaceAll(p[1], ""), it] }
}


workflow {

	// Both keyed by trait: the .bed drives annotation overlap, the .txt is the
	// fGWAS-format summary statistics the overlap columns get pasted onto.
	gwas = channel_glob(params.gwas)
	gwas_beds = channel_glob(params.gwas_beds)

	annots = channel_glob(params.annotations)

	// trait, trait_bed, annot, annot_bed
	intersect_annots(gwas_beds.combine(annots))

	// Gather every annotation column for a trait, then attach its summary stats.
	collapse_in = intersect_annots.out.groupTuple(by: 0).combine(gwas, by: 0)
	collapse_intersects(collapse_in)

	annotlist = annots.map{ it -> [it[0]] }
	fgwas_single_annot(collapse_intersects.out.combine(annotlist))

	// Stage the trait name lookup alongside each trait's results.
	trait_metadata = Channel.fromPath(params.trait_metadata, checkIfExists: true)
	plot(fgwas_single_annot.out.main.groupTuple(by: 0).combine(trait_metadata))
}


process intersect_annots {
	/* One column of 0/1 per SNP for overlap with this annotation, named with the
	   annotation in its header row so the columns are identifiable after paste.

	   storeDir rather than publishDir: these are bulky intermediates, reused
	   across runs and deleted by run.sh once the pipeline succeeds. */
	storeDir "${params.results}/intersect_temp"
	memory '4GB'
	errorStrategy "finish"
	time '2h'
	tag "${trait}__annot__${annot}"

	input:
	tuple val(trait), path(summarybed), val(annot), path(annotbed)

	output:
	tuple val(trait), path("${prefix}.bed")

	script:
	prefix = "${trait}__annot__${annot}"
	// intersectBed -c counts overlaps; collapse any count >1 to 1 so the column
	// is a plain indicator.
	"""
	intersectBed -a $summarybed -b $annotbed -c | awk '{ if ((\$NF>1)) {\$NF=1}; print \$NF }' > temp;
	echo -e "$annot" | cat - temp > ${prefix}.bed ;
	rm temp
	"""
}


process collapse_intersects {
	/* Paste every annotation's indicator column onto the trait's summary stats
	   to make the single input table fGWAS reads.

	   Relies on intersectBed preserving input SNP order, so each column lines up
	   row-for-row with the summary statistics. */
	publishDir "${params.results}/formatted_input", mode: "rellink"
	memory '4GB'
	errorStrategy "finish"
	time '2h'
	tag "${trait}"

	input:
	tuple val(trait), path(annotbed), path(summary)

	output:
	tuple val(trait), path("${trait}.input.gz")

	"""
	paste -d' ' $summary ${annotbed.join(' ')} | gzip -c > ${trait}.input.gz ;
	"""
}


process fgwas_single_annot {
	/* Fit fGWAS with a single annotation. */
	publishDir "${params.results}/single_annot_fgwas", mode: 'rellink'
	memory '10GB'
	errorStrategy "finish"
	time '10h'
	tag "${trait}__annot__${annot}"

	input:
	tuple val(trait), path(input), val(annot)

	output:
	tuple val(trait), path("${prefix}.params"), path("${prefix}.llk"), emit: main
	path("${prefix}.log")

	script:
	prefix = "${trait}__annot__${annot}"
	// -fine treats the input as fine-mapping regions rather than a genome-wide
	// scan; used for eQTL input, not for GWAS.
	runtype = (params.type == "eqtl") ? " -fine " : ""

	"""
	fgwas  -i $input  -w $annot	 -o ${prefix} ${runtype} &> ${prefix}.log
	"""
}


process plot {
	/* Compile a trait's per-annotation fits into one table and plot them. */
	publishDir "${params.results}/figures", mode: 'rellink'
	memory '4GB'
	errorStrategy "finish"
	time '2h'
	tag "${trait}"

	input:
	tuple val(trait), path(pars), path(llk), path(trait_metadata)

	output:
	tuple val(trait), path("${trait}.results*")

	"""
	compile_single.py --pars ${pars.join(' ')} --llk ${llk.join(' ')} --trait $trait --output ${trait}.results.tsv ;
	plot_single.R ${trait}.results.tsv ${trait}.results $trait_metadata
	"""
}


workflow.onComplete {
	if (!params.email) {
		return
	}
	subject = workflow.success ? "fGWAS organize execution complete" : "fGWAS execution error"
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
