process SPARKPROT_PEPTIDECALLS {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(scores), path(fit_parameters)   // PROTRIDER summary + fit parameters of the peptide fit
    path samplesheet
    val batch_column
    path config                          // PROTRIDER config: outlier_threshold, pval_adj, pval_sided

    output:
    tuple val(meta), path("${prefix}.peptide_gene_summary.csv"), emit: summary
    tuple val(meta), path("${prefix}.peptide_detail.parquet") , emit: detail
    tuple val(meta), path("${prefix}.peptide_calls_qc.json")   , emit: qc
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sparkprot peptide-calls --scores ${scores} --fit-parameters ${fit_parameters} --config ${config} --samplesheet ${samplesheet} --batch-column ${batch_column} --out ${prefix}.peptide_gene_summary.csv --detail ${prefix}.peptide_detail.parquet --qc ${prefix}.peptide_calls_qc.json ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.peptide_gene_summary.csv ${prefix}.peptide_detail.parquet ${prefix}.peptide_calls_qc.json
    """
}
