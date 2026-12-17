process SPARKPROT_CALLFLAGS {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(scores)        // caller summary (PROTRIDER summary columns)
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.flagged.csv")  , emit: flagged
    tuple val(meta), path("${prefix}.flags_qc.json"), emit: qc
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.protrider"
    """
    sparkprot call-flags --scores ${scores} --samplesheet ${samplesheet} --out ${prefix}.flagged.csv --qc ${prefix}.flags_qc.json ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.protrider"
    """
    touch ${prefix}.flagged.csv ${prefix}.flags_qc.json
    """
}
