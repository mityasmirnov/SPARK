process SPARKPROT_ABSQ {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(search)
    path histones                        // core-histone gene list for copies per cell

    output:
    tuple val(meta), path("${prefix}.ppm.parquet")   , emit: ppm
    tuple val(meta), path("${prefix}.copies.parquet"), emit: copies
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sparkprot absq --search ${search} --ppm ${prefix}.ppm.parquet --histones ${histones} --copies ${prefix}.copies.parquet ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.ppm.parquet ${prefix}.copies.parquet
    """
}
