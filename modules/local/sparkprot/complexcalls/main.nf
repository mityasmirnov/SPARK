process SPARKPROT_COMPLEXCALLS {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(scores), path(failed)   // mixfit_summary.csv or protrider_summary.csv; QC-failed sample ids ([] = none)
    path membership                      // geneID, COMPLEX
    path gene_to_pathway                 // optional ([]): Gene, Pathway for mitotypes
    path samplesheet                     // plex column for the plex adjustment

    output:
    tuple val(meta), path("${prefix}.complex_calls.tsv"), emit: calls
    tuple val(meta), path("${prefix}.complex_calls_qc.json"), emit: qc
    tuple val(meta), path("${prefix}.mitotype_scores.tsv"), emit: mitotypes, optional: true
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def fl = failed ? "--failed ${failed}" : ''
    def gp = gene_to_pathway ? "--gene-to-pathway ${gene_to_pathway} --mitotypes ${prefix}.mitotype_scores.tsv" : ''
    """
    sparkprot complex-calls --scores ${scores} --membership ${membership} --samplesheet ${samplesheet} ${fl} ${gp} --out ${prefix}.complex_calls.tsv --qc ${prefix}.complex_calls_qc.json ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.complex_calls.tsv ${prefix}.complex_calls_qc.json ${prefix}.mitotype_scores.tsv
    """
}
