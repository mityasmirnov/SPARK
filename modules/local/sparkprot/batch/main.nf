process SPARKPROT_BATCH {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(matrix)
    path samplesheet
    val mode                             // bridge_rowshift | pooled_reference change the values; mix_median_z | none do not
    val batch_column

    output:
    tuple val(meta), path("${prefix}.protrider_input.parquet"), emit: matrix
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sparkprot batch --matrix ${matrix} --samplesheet ${samplesheet} --mode ${mode} --batch-column ${batch_column} --out ${prefix}.protrider_input.parquet ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.protrider_input.parquet
    """
}
