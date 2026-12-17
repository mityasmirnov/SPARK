process SPARKPROT_RUNSUMMARY {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(summaries, stageAs: "in??/*")   // caller summaries of one search (recognised by file name)

    output:
    path "${prefix}.calls_mqc.tsv"    , emit: mqc
    path "${prefix}.calls_bar_mqc.tsv", emit: mqc_bar
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sparkprot run-summary --files ${summaries} --out ${prefix}.calls_mqc.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.calls_mqc.tsv ${prefix}.calls_bar_mqc.tsv
    """
}
