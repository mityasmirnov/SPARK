process SPARKPROT_CALLFLAGS {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(scores), path(fit_parameters), path(measured)   // PROTRIDER summary, fit parameters; with imputation the gene matrix before it, else []
    path samplesheet
    val centre                           // true: centre z on the batch median and recompute the calls
    val batch_column
    path config                          // PROTRIDER config: outlier_threshold, pval_adj, pval_sided

    output:
    tuple val(meta), path("${prefix}.protrider_calls.csv")  , emit: calls
    tuple val(meta), path("${prefix}.protrider_calls_qc.json"), emit: qc
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def ms = measured ? "--measured ${measured}" : ''
    def ct = centre ? "--batch-column ${batch_column}" : "--no-centring --batch-column ${batch_column}"
    """
    sparkprot call-flags --scores ${scores} --fit-parameters ${fit_parameters} --config ${config} --samplesheet ${samplesheet} ${ct} ${ms} \\
        --out ${prefix}.protrider_calls.csv --qc ${prefix}.protrider_calls_qc.json ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.protrider_calls.csv ${prefix}.protrider_calls_qc.json
    """
}
