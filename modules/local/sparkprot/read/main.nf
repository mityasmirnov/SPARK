process SPARKPROT_READ {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(search)
    path samplesheet

    output:
    tuple val(meta), path("${prefix}"), emit: search
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.search"
    """
    sparkprot read --protein-groups ${search} --samplesheet ${samplesheet} --search-id ${meta.id} --out ${prefix} ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.search"
    """
    mkdir ${prefix}
    touch ${prefix}/groups.parquet ${prefix}/X.parquet ${prefix}/meta.json
    """
}
