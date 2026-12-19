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
include { ASSIGN_REGIONS } from "$projectDir/modules/local/assign_regions/main"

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

    // Region-split references ("<name>_region_cortex|hippocampus", predict --ref_region_split) are scored only for
    // samples assigned to the same region; unassignable samples keep the unsplit references only.
    def ref_region = { String r -> def m = (r =~ /_region_(cortex|hippocampus)$/); m.find() ? m.group(1) : null }
    if (params.sample_meta_dirs) {
        ASSIGN_REGIONS(params.sample_meta_dirs, params.predict_dir, file(params.region_overrides, checkIfExists: true))
        sample_region = ASSIGN_REGIONS.out.assignment
            .splitCsv(header: true, sep: '\t')
            .map { row -> [row.study, row.query, row.query_region] }
        predictions = predictions
            .map { p -> [p[1], p[3], p] }
            .combine(sample_region, by: [0, 1])
            .filter { study, query, p, region -> ref_region(p[2]) == null || ref_region(p[2]) == region }
            .map { study, query, p, region -> p }
    } else {
        predictions = predictions.map { p ->
            if (ref_region(p[2])) error "region-split reference ${p[2]} found: set --sample_meta_dirs so samples are scored against their own region only"
            p
        }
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
