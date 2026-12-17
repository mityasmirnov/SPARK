process FGSEA_PRERANKED {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/bioconductor-fgsea:1.36.2--r45ha27e39d_0"

    input:
    tuple val(meta), path(summary)       // protrider_summary.csv: one preranked GSEA per sample on PROTRIDER z
    path gmt                             // gene sets, same gene key as the results

    output:
    tuple val(meta), path("${prefix}.gsea.tsv"), emit: gsea
    path "versions.yml", topic: versions, emit: versions_fgsea       // eval outputs need a Bash script; the R template writes versions.yml

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    min_size = task.ext.min_size ?: 15
    max_size = task.ext.max_size ?: 500
    template 'fgsea_preranked.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.gsea.tsv
    printf '"${task.process}":\n    fgsea: stub\n' > versions.yml
    """
}
