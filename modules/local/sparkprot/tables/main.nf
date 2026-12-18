process SPARKPROT_TABLES {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/sparkprot:0.3.0dev"

    input:
    tuple val(meta), path(detection), path(mnar), path(scores), path(flagged), path(ppm), path(copies), path(ppm_common), path(copies_common), path(genes), path(qc)
    path samplesheet
    path detectability                   // optional ([]): cohort-calibrated detectability coefficients (directory)

    output:
    tuple val(meta), path("${prefix}.full_table.parquet")    , emit: full
    tuple val(meta), path("${prefix}.clinical_table.tsv")    , emit: clinical
    tuple val("${task.process}"), val("sparkprot"), eval("sparkprot --version"), topic: versions, emit: versions_sparkprot

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def dt = detectability ? "--detectability ${detectability}" : ''
    """
    sparkprot tables --detection ${detection} --mnar ${mnar} --scores ${scores} --flagged ${flagged} --ppm ${ppm} --copies ${copies} \\
        --ppm-common ${ppm_common} --copies-common ${copies_common} --genes ${genes} --qc ${qc} --samplesheet ${samplesheet} ${dt} \\
        --full ${prefix}.full_table.parquet --clinical ${prefix}.clinical_table.tsv ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.full_table.parquet ${prefix}.clinical_table.tsv
    """
}
