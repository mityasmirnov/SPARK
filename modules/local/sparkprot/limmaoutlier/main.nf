process SPARKPROT_LIMMAOUTLIER {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(matrix)
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.limma_outlier_summary.csv"), emit: summary
    tuple val(meta), path("${prefix}.limma_outlier_qc.json")    , emit: qc
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sparkprot limma-outlier --matrix ${matrix} --samplesheet ${samplesheet} --out ${prefix}.limma_outlier_summary.csv --qc ${prefix}.limma_outlier_qc.json ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.limma_outlier_summary.csv ${prefix}.limma_outlier_qc.json
    """
}
