process ASSIGN_REGIONS {
    // Per-sample query region (cortex or hippocampus) from sample metadata, with meta/sample_region_overrides.tsv winning.
    // Samples without a region are listed in unassignable_samples.tsv and get no region-split reference.
    label 'process_low'
    conda "${params.conda_envs}/scanpyenv"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    val sample_meta_dirs
    val predict_dir
    path overrides

    output:
    path "sample_region_assignment.tsv", emit: assignment
    path "unassignable_samples.tsv"
    path "sample_region_by_study.tsv"

    script:
    """
    python $projectDir/bin/assign_regions.py ${sample_meta_dirs} ${predict_dir} ${overrides} .
    """
}
