#!/usr/bin/env nextflow

/*
    Cell Type Annotation Benchmarking, stage 2: scoring
    Reads the stage 1 probabilities (../predict) and, for every cutoff, classifies cells (unknown below the cutoff),
    scores them, plots confusion matrices and QC, and writes the author-unlabeled unknown rates.
    Usage: nextflow run score/main.nf --predict_dir <predict outdir>/ref_500 [--cutoffs 0,0.25] [--use_gap true]
*/

nextflow.enable.dsl = 2

include { SCORE_CUTOFFS } from "$projectDir/modules/local/score_cutoffs/main"
//include { QC_REPORTING  } from "$projectDir/subworkflows/local/qc_reporting/main"
include { SAVE_PARAMS   } from "$projectDir/modules/local/save_params/main"

workflow {
    if (!params.predict_dir) error "set --predict_dir to the stage 1 output dir (the one that holds predictions/ and queries/)"

    // --ref_dir is the stage 1 reference storeDir refs/ folder; there is one per ref subsample (sub_50, sub_100, sub_500), so it must match --predict_dir
    if (!params.ref_dir) error "set --ref_dir to the stage 1 reference storeDir refs/ folder (e.g. data/refs_scvi/homo_sapiens/2024-07-01/brain/dataset_id/sub_500/refs)"
    def ref_dir = params.ref_dir

    // predictions/<method>/<study>/<ref>/<query>/{<query>.obs.relabel.tsv, probs.tsv.gz}, plus <ref_dir>/{<ref>.ref_counts.tsv, ref_region.yaml}
    predictions = Channel.fromPath("${params.predict_dir}/predictions/*/*/*/*/probs.tsv.gz")
        .map { probs ->
            def d = probs.parent
            def query_name = d.name
            def ref_name = d.parent.name
            [d.parent.parent.parent.name, d.parent.parent.name, ref_name, query_name,
             d.resolve("${query_name}.obs.relabel.tsv"), probs,
             file("${ref_dir}/${ref_name}.ref_counts.tsv", checkIfExists: true),
             file("${ref_dir}/ref_region.yaml", checkIfExists: true)]
        }

    SCORE_CUTOFFS(params.ref_keys.join(' '), predictions)

    // QC plots and MultiQC report switched off for now
    //QC_REPORTING(
    //    SCORE_CUTOFFS.out.predicted_meta_channel,
    //    Channel.fromPath("${params.predict_dir}/queries/*_raw.h5ad")
    //)

    SAVE_PARAMS()
}

workflow.onComplete {
    println(workflow.success ? "Scoring finished: ${params.outdir}" : "Failed: ${workflow.errorReport}")
}
