process SPARKPROT_COVERAGE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(matrix)
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.coverage_levels.tsv")   , emit: levels
    tuple val(meta), path("${prefix}.missing_mechanism.tsv") , emit: mechanism
    tuple val(meta), path("${prefix}.detection_curve.tsv")   , emit: curve
    path "${prefix}.coverage_*_mqc.{tsv,yaml}"              , emit: mqc
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sparkprot coverage --matrix ${matrix} --samplesheet ${samplesheet} --levels ${prefix}.coverage_levels.tsv --mechanism ${prefix}.missing_mechanism.tsv \\
        --curve ${prefix}.detection_curve.tsv --mqc-prefix ${prefix}.coverage ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.coverage_levels.tsv ${prefix}.missing_mechanism.tsv ${prefix}.detection_curve.tsv ${prefix}.coverage_curve_mqc.yaml ${prefix}.coverage_levels_mqc.tsv
    """
}
