process SPARKPROT_QC {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(matrix), path(scores)   // scores: caller summary for the outlier burden ([] = none)
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.proteome_qc.tsv")     , emit: qc
    tuple val(meta), path("${prefix}.proteome_qc_failed.txt"), emit: failed
    tuple val(meta), path("${prefix}.proteome_qc.json")    , emit: agg
    path "${prefix}.proteome_qc_mqc.tsv"                  , emit: mqc
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def sc = scores ? "--scores ${scores}" : ''
    """
    sparkprot qc --matrix ${matrix} --samplesheet ${samplesheet} ${sc} --out ${prefix}.proteome_qc.tsv --failed ${prefix}.proteome_qc_failed.txt --agg ${prefix}.proteome_qc.json --mqc ${prefix}.proteome_qc_mqc.tsv ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.proteome_qc.tsv ${prefix}.proteome_qc_failed.txt ${prefix}.proteome_qc.json ${prefix}.proteome_qc_mqc.tsv
    """
}
