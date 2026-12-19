process SAVE_PARAMS {
    // Provenance of a scoring run: parameters, code version and the stage 1 run it read
    label 'process_low'
    publishDir "${params.outdir}", mode: 'copy'

    output:
    path "score_params.yaml"

    script:
    """
    cat <<EOF2 > score_params.yaml
    predict_dir: ${params.predict_dir}
    predict_params_sha256: \$(sha256sum ${params.predict_dir}/params.yaml 2>/dev/null | cut -d' ' -f1)
    cutoffs: ${params.cutoffs}
    qc_cutoffs: ${params.qc_cutoffs}
    use_gap: ${params.use_gap}
    ref_keys: ${params.ref_keys}
    relabel_r: ${params.relabel_r}
    relabel_r_sha256: \$(sha256sum ${params.relabel_r} | cut -d' ' -f1)
    nmads: ${params.nmads}
    sample_meta_dirs: ${params.sample_meta_dirs}
    region_overrides: ${params.region_overrides}
    region_overrides_sha256: \$(sha256sum ${params.region_overrides} | cut -d' ' -f1)
    outdir: ${params.outdir}
    git_commit: \$(git -C ${projectDir} rev-parse HEAD)
    started: \$(date -Iseconds)
    EOF2
    """
}
