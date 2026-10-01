/*
    QC_REPORTING subworkflow
    QC plots and a MultiQC report per study/method/reference and cutoff
*/

include { PLOT_QC_COMBINED } from "$projectDir/modules/local/plot_qc_combined/main"
include { MULTIQC          } from "$projectDir/modules/local/multiqc/main"

workflow QC_REPORTING {
    take:
    predicted_meta_channel   // [method, study, ref, query, cutoff_*/predicted_meta/*.tsv.gz]
    raw_queries_adata        // <query>_raw.h5ad from stage 1

    main:
    raw_queries = raw_queries_adata.map { query_path ->
        def query_name = query_path.getName().split('_raw.h5ad')[0]
        [query_name, query_path]
    }

    // Cutoffs to make QC plots for (default: every scored cutoff)
    def want = params.qc_cutoffs == null ? null :
        (params.qc_cutoffs instanceof List ? params.qc_cutoffs : params.qc_cutoffs.toString().tokenize(',')).collect { it.toString().toBigDecimal() }

    // one entry per file, i.e. per cutoff (cutoff_<c>/predicted_meta/<file>)
    per_cutoff = predicted_meta_channel
        .flatMap { method, study_name, ref_name, query_name, predicted_meta ->
            [predicted_meta].flatten().collect { f ->
                [query_name, study_name, method, ref_name, f.parent.parent.name.replace('cutoff_', ''), f]
            }
        }
        .filter { query_name, study_name, method, ref_name, cutoff, f -> want == null || want.any { it == cutoff.toBigDecimal() } }

    qc_grouped = per_cutoff
        .combine(raw_queries, by: 0)
        .map { query_name, study_name, method, ref_name, cutoff, predicted_meta_path, raw_h5ad_path ->
            tuple([study_name, method, ref_name, cutoff], [query_name, predicted_meta_path, raw_h5ad_path])
        }
        .groupTuple(by: 0)
        .map { key, samples -> [key[0], key[1], key[2], key[3], samples] }

    PLOT_QC_COMBINED(qc_grouped)
    MULTIQC(PLOT_QC_COMBINED.out.qc_result)

    emit:
    multiqc_html = MULTIQC.out.multiqc_html
}
