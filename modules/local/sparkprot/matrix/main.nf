process SPARKPROT_MATRIX {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.2.0dev"

    input:
    tuple val(meta), path(search)

    output:
    tuple val(meta), path("${prefix}.matrix.parquet"), emit: matrix
    tuple val(meta), path("${prefix}.genes.tsv")     , emit: genes
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sparkprot matrix --search ${search} --out ${prefix}.matrix.parquet --meta ${prefix}.genes.tsv ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.matrix.parquet ${prefix}.genes.tsv
    """
}
