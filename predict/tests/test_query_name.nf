// Checks QueryName.fromProcessed, which names the publish dirs of SCVI_PREDICT and PREDICT_SEURAT.
// Run from any dir without a nextflow.config: nextflow run <repo>/predict/tests/test_query_name.nf
// lib/ is loaded only for the main script's dir, so the class is parsed from ../lib here.
def QueryName = new GroovyClassLoader().parseClass(new File("${projectDir}/../lib/QueryName.groovy"))
def cases = [
    'GSE124952_483960_GSM3559992_processed.h5ad': 'GSE124952_483960_GSM3559992',
    'GSE124952_483960_GSM3559992_processed.rds' : 'GSE124952_483960_GSM3559992',
    'GSE124952_483960_GSM3559992_processed.rds.bak': 'GSE124952_483960_GSM3559992_processed.rds.bak',
    'lim_C5382Cd_processed.rds'                 : 'lim_C5382Cd',
    'GSE247339.1_1_processed.h5ad'              : 'GSE247339.1_1',
]
cases.each { input, expected ->
    def got = QueryName.fromProcessed(input)
    assert got == expected : "${input} -> ${got}, expected ${expected}"
}
println "test_query_name: ${cases.size()} cases passed"
