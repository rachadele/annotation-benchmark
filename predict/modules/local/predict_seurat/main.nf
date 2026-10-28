process PREDICT_SEURAT {
    label 'process_high'
    conda '/home/rschwartz/anaconda3/envs/r4.3'
    // Stage 1 output: predictions/seurat/<study>/<ref>/<query>/{<query>.obs.relabel.tsv, probs.tsv.gz}
    publishDir "${params.outdir}/predictions", mode: 'copy', saveAs: { fn ->
        def q = fn.contains('.obs.relabel.tsv') ? fn.split('\\.obs.relabel.tsv')[0] : QueryName.fromProcessed(query_path.getName().toString())
        def d = "seurat/${q.split('_')[0]}/${ref_path.getName().split('\\.')[0]}/${q}"
        fn.endsWith('.obs.relabel.tsv') ? "${d}/${fn}" : fn.contains('prediction_scores_seurat') ? "${d}/probs.tsv.gz" : null
    }

    input:
    tuple val(query_path), val(ref_path)
    val ref_keys

    output:
    tuple path("*obs.relabel.tsv"), val(ref_path), path("*prediction_scores_seurat.tsv.gz"), emit: pred_scores_channel

    script:
    """
    Rscript $projectDir/bin/predict_seurat.R \\
        --query_path ${query_path} \\
        --ref_path ${ref_path} \\
        --ref_keys ${ref_keys} \\
        --integration_method ${params.integration_method} \\
        --dims ${params.dims} \\
        --max.features ${params.max_features} \\
        --k.score ${params.k_score} \\
        --k.anchor ${params.k_anchor} \\
        --k.weight ${params.k_weight} \\
        --normalization_method ${params.normalization_method}
    """
}
