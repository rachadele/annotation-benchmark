process SCORE_CUTOFFS {
    // One task per method/reference/query: loads the stage 1 probabilities once, then classifies, scores and plots confusion
    // matrices at every cutoff. Output layout matches one run per cutoff: <outdir>/cutoff_<c>/<method>/<study>/<ref>/<query>/...
    label 'process_low'
    conda '/home/rschwartz/anaconda3/envs/scanpyenv'
    publishDir "${params.outdir}", pattern: "cutoff_*/**tsv.gz", mode: 'copy',
        saveAs: { fn -> def p = fn.tokenize('/'); "${p[0]}/${method}/${study_name}/${ref_name}/${query_name}/" + p[1..-1].join('/') }
    publishDir "${params.outdir}", pattern: "cutoff_*/confusion", mode: 'move',
        saveAs: { fn -> def p = fn.tokenize('/'); "${p[0]}/${method}/${study_name}/${ref_name}/${query_name}/" + p[1..-1].join('/') }

    input:
    val ref_keys
    tuple val(method), val(study_name), val(ref_name), val(query_name), path(query_path), path(probs_path), path(ref_counts_path), path(ref_region_mapping)

    output:
    path "cutoff_*/label_transfer_metrics/*summary.scores.tsv.gz", emit: f1_score_channel
    path "cutoff_*/confusion"
    tuple val(method), val(study_name), val(ref_name), val(query_name), path("cutoff_*/predicted_meta/*tsv.gz"), emit: predicted_meta_channel
    path "cutoff_*/unlabeled_qc/*tsv.gz", optional: true, emit: unlabeled_qc

    script:
    cutoffs = (params.cutoffs instanceof List ? params.cutoffs : params.cutoffs.toString().tokenize(',')).join(' ')
    """
    python $projectDir/bin/classify_all.py \\
        --query_path ${query_path} \\
        --ref_name ${ref_name} \\
        --ref_keys ${ref_keys} \\
        --cutoffs ${cutoffs} \\
        --probs ${probs_path} \\
        --ref_counts ${ref_counts_path} \\
        --mapping_file ${params.relabel_r} \\
        --ref_region_mapping ${ref_region_mapping} \\
        --study_name ${study_name} \\
        --method ${method} \\
        ${params.use_gap ? '--use_gap' : ''}
    """
}
