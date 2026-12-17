process SPARKPROT_PEPTIDES {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(peptides)      // MaxQuant peptides.txt(.gz) of one search
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.peptides.parquet"), emit: matrix
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sparkprot peptides --peptides ${peptides} --samplesheet ${samplesheet} --search-id ${meta.id} --out ${prefix}.peptides.parquet ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.peptides.parquet
    """
}
