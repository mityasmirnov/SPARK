process LIMMA_DE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "quay.io/biocontainers/bioconductor-limma:3.68.5--r45h262fe30_0"

    input:
    tuple val(meta), path(matrix)        // genes x samples, linear intensity (TSV / TSV.gz; empty = missing)
    path samplesheet                     // sample_id + the columns named in the contrasts sheet
    path contrasts                       // contrast_id, variable, reference, target[, covariates (';'-separated)]

    output:
    tuple val(meta), path("${prefix}.de.tsv"), emit: de
    path "versions.yml", topic: versions, emit: versions_limma          // eval outputs need a Bash script; the R template writes versions.yml

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    min_per_group = task.ext.min_per_group ?: 3
    template 'limma_de.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.de.tsv
    printf '"${task.process}":\\n    limma: stub\\n' > versions.yml
    """
}
