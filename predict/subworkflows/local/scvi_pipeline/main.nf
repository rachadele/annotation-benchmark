/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SCVI_PIPELINE subworkflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SCVI-based prediction (Random Forest and kNN classifiers): per-cell label probabilities only
----------------------------------------------------------------------------------------
*/

include { SCVI_PREDICT } from "$projectDir/modules/local/scvi_predict/main"

workflow SCVI_PIPELINE {
    take:
    processed_queries_adata
    ref_paths_adata
    ref_keys
    ref_region_mapping
    ref_counts

    main:
    // Combine queries with references
    combos_adata = processed_queries_adata.combine(ref_paths_adata)

    // Run both RF and kNN prediction in a single process per query-ref pair
    SCVI_PREDICT(combos_adata, ref_keys)

    // Key ref_counts by ref name for joining
    ref_counts_keyed = ref_counts.map { tsv ->
        [tsv.getName().replace('.ref_counts.tsv', ''), tsv]
    }

    // Split the two prob files into separate channel entries, one per classifier
    adata_probs_channel = SCVI_PREDICT.out.probs_channel
        .map { query_path, ref_path, rf_probs, knn_probs ->
            def ref_name = ref_path.toString().split('/').last().replace('.h5ad', '')
            [ref_name, query_path, ref_path, rf_probs, knn_probs]
        }
        .combine(ref_counts_keyed, by: 0)
        .flatMap { ref_name, query_path, ref_path, rf_probs, knn_probs, ref_counts_path ->
            [
                ["scvi_rf",  query_path, ref_path, rf_probs,  ref_counts_path],
                ["scvi_knn", query_path, ref_path, knn_probs, ref_counts_path]
            ]
        }

    emit:
    // [method, query obs.relabel.tsv, ref h5ad, probabilities, ref_counts]
    predictions = adata_probs_channel
}
