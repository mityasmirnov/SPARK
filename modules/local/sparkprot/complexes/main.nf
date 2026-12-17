process SPARKPROT_COMPLEXES {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(scores)        // protrider_summary.csv or a gene-score table
    path membership                      // complex membership (geneID, COMPLEX, N_subunits), same gene key as the scores
    path mito_groups                     // optional ([]): mito groups in the same format
    path gene_to_pathway                 // optional ([]): Gene, Pathway for mitotyping roll-ups

    output:
    tuple val(meta), path("${prefix}.complexes.parquet")        , emit: evidence
    tuple val(meta), path("${prefix}.complexes_members.parquet"), emit: members
    tuple val(meta), path("${prefix}.mitotypes.tsv")            , emit: mitotypes
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def mg = mito_groups ? "--mito-groups ${mito_groups}" : ''
    def gp = gene_to_pathway ? "--gene-to-pathway ${gene_to_pathway}" : ''
    """
    sparkprot complexes --scores ${scores} --membership ${membership} ${mg} ${gp} --out ${prefix}.complexes.parquet --mitotypes ${prefix}.mitotypes.tsv ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.complexes.parquet ${prefix}.complexes_members.parquet ${prefix}.mitotypes.tsv
    """
}
