process SPARKPROT_MERGE {
    tag "cohort"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    path matrices, stageAs: "m/*"
    path genes   , stageAs: "g/*"
    path ppm     , stageAs: "p/*"
    path copies  , stageAs: "c/*"
    path peptides, stageAs: "pep/*"      // optional ([]): gene-unique peptide matrices
    path samplesheet
    path common_exclude

    output:
    tuple val(meta), path("cohort.matrix.parquet")       , emit: matrix
    tuple val(meta), path("cohort.matrix.tsv.gz")        , emit: matrix_tsv
    tuple val(meta), path("cohort.genes.tsv")            , emit: genes
    tuple val(meta), path("cohort.ppm.parquet")          , emit: ppm
    tuple val(meta), path("cohort.copies.parquet")       , emit: copies
    tuple val(meta), path("cohort.ppm_common.parquet")   , emit: ppm_common
    tuple val(meta), path("cohort.copies_common.parquet"), emit: copies_common
    tuple val(meta), path("cohort.peptides.parquet")     , emit: peptides, optional: true
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    meta = [ id: 'cohort' ]
    def pep = peptides ? "--peptides ${peptides}" : ''
    """
    sparkprot merge --matrices ${matrices} --genes ${genes} --ppm ${ppm} --copies ${copies} ${pep} --common-exclude ${common_exclude} --samplesheet ${samplesheet} --prefix cohort
    """

    stub:
    meta = [ id: 'cohort' ]
    """
    touch cohort.matrix.parquet cohort.matrix.tsv.gz cohort.genes.tsv cohort.ppm.parquet cohort.copies.parquet cohort.ppm_common.parquet cohort.copies_common.parquet ${peptides ? 'cohort.peptides.parquet' : ''}
    """
}
