process SPARKPROT_ORA {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(summary)       // protrider_summary.csv
    path gmt                             // gene sets, same gene key as the results

    output:
    tuple val(meta), path("${prefix}.ora.tsv"), emit: ora
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sparkprot ora --gmt ${gmt} --protrider ${summary} --out ${prefix}.ora.tsv ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.ora.tsv
    """
}
