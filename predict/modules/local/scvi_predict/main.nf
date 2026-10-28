process SCVI_PREDICT {
    label 'process_medium'
    conda '/home/rschwartz/anaconda3/envs/scanpyenv'
    // Stage 1 output: predictions/<method>/<study>/<ref>/<query>/{<query>.obs.relabel.tsv, probs.tsv.gz}
    publishDir "${params.outdir}/predictions", mode: 'copy', saveAs: { fn ->
        def q = fn.contains('.obs.relabel.tsv') ? fn.split('\\.obs.relabel.tsv')[0] : QueryName.fromProcessed(query_path.getName().toString())
        def d = "scvi_rf/${q.split('_')[0]}/${ref_path.getName().split('\\.')[0]}/${q}"
        fn.endsWith('.obs.relabel.tsv') ? "${d}/${fn}" : fn.contains('.rf.prob.') ? "${d}/probs.tsv.gz" : null
    }
    publishDir "${params.outdir}/predictions", mode: 'copy', saveAs: { fn ->
        def q = fn.contains('.obs.relabel.tsv') ? fn.split('\\.obs.relabel.tsv')[0] : QueryName.fromProcessed(query_path.getName().toString())
        def d = "scvi_knn/${q.split('_')[0]}/${ref_path.getName().split('\\.')[0]}/${q}"
        fn.endsWith('.obs.relabel.tsv') ? "${d}/${fn}" : fn.contains('.knn.prob.') ? "${d}/probs.tsv.gz" : null
    }

    input:
    tuple val(query_path), val(ref_path)
    val ref_keys

    output:
    tuple path("*obs.relabel.tsv"), val(ref_path), path("probs/*.rf.prob.df.tsv.gz"), path("probs/*.knn.prob.df.tsv.gz"), emit: probs_channel

    script:
    ref_name = ref_path.getName().split('\\.h5ad')[0]
    query_name = QueryName.fromProcessed(query_path.getName().toString())
    study_name = query_name.split('_')[0]
    """
    python $projectDir/bin/predict_scvi.py \\
        --query_path ${query_path} \\
        --ref_path ${ref_path} \\
        --ref_keys ${ref_keys} \\
        --n_neighbors ${params.knn_n_neighbors}
    """
}
