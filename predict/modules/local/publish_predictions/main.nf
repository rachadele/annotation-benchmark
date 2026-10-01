process PUBLISH_PREDICTIONS {
    // Stage 1 output: one self-contained folder per method/study/reference/query, read by the scoring pipeline
    //   predictions/<method>/<study>/<ref>/<query>/{<query>.obs.relabel.tsv, probs.tsv.gz, ref_counts.tsv, ref_region.yaml}
    label 'process_low'
    publishDir "${params.outdir}/predictions", mode: 'copy'

    input:
    tuple val(method), path(query_path), path(ref_path), path(probs_path), path(ref_counts_path)
    path ref_region_mapping

    output:
    path "${method}/${study_name}/${ref_name}/${query_name}/*"

    script:
    ref_name = ref_path.getName().split('\\.')[0]
    query_name = query_path.getName().split('\\.obs.relabel.tsv')[0]
    study_name = query_name.split('_')[0]
    """
    d=${method}/${study_name}/${ref_name}/${query_name}
    mkdir -p \$d
    cp -L ${query_path} \$d/${query_path.getName()}
    cp -L ${probs_path} \$d/probs.tsv.gz
    cp -L ${ref_counts_path} \$d/ref_counts.tsv
    cp -L ${ref_region_mapping} \$d/ref_region.yaml
    """
}
