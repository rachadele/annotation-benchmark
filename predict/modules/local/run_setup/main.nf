process RUN_SETUP {
    label 'process_low'
    conda "${params.conda_envs}/scanpyenv"
    storeDir "${params.nf_root}/results/cache/scvi_model/${params.organism}/${census_version}"

    input:
    val organism
    val census_version

    output:
    path "scvi-${params.organism}-${census_version}/"

    script:
    """
    python $projectDir/bin/setup.py --organism ${organism} --census_version ${census_version}
    """
}
