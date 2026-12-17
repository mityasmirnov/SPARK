process SPARKPROT_BATCH {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(matrix)
    path samplesheet
    val mode                             // bridge_rowshift | pooled_reference
    val batch_column

    output:
    tuple val(meta), path("${prefix}.batch_corrected.parquet"), emit: matrix
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sparkprot batch --matrix ${matrix} --samplesheet ${samplesheet} --mode ${mode} --batch-column ${batch_column} --out ${prefix}.batch_corrected.parquet
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.batch_corrected.parquet
    """
}
