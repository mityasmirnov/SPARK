// QUALITY: detection x of n, aberrant missing values, absolute units (ppm, copies, common scale), proteome QC (fail / warn, sex)
include { SPARKPROT_DETECTION } from '../../../modules/local/sparkprot/detection/main'
include { SPARKPROT_MNAR      } from '../../../modules/local/sparkprot/mnar/main'
include { SPARKPROT_ABSQ      } from '../../../modules/local/sparkprot/absq/main'
include { SPARKPROT_QC        } from '../../../modules/local/sparkprot/qc/main'

workflow QUALITY {
    take:
    ch_search    // [ meta, search ]
    ch_matrix    // [ meta, gene matrix ]
    ch_burden    // [ meta, caller summary ] for the outlier burden (MixFit if run, else PROTRIDER)
    ch_sheet

    main:
    SPARKPROT_DETECTION(ch_matrix, ch_sheet)
    SPARKPROT_MNAR(ch_matrix, ch_sheet)
    SPARKPROT_ABSQ(ch_search, channel.value(file("${projectDir}/assets/core_histone_genes.tsv", checkIfExists: true)),
                   channel.value(file("${projectDir}/assets/common_scale_exclude.tsv", checkIfExists: true)))
    SPARKPROT_QC(ch_matrix.join(ch_burden), ch_sheet)

    emit:
    failed = SPARKPROT_QC.out.failed   // [ meta, QC-failed sample ids ]
    qc     = SPARKPROT_QC.out.qc
    // per-search inputs of the result tables, joined by meta: detection, mnar, ppm, copies, ppm_common, copies_common
    table_inputs = SPARKPROT_DETECTION.out.detection.join(SPARKPROT_MNAR.out.mnar).join(SPARKPROT_ABSQ.out.ppm).join(SPARKPROT_ABSQ.out.copies)
                       .join(SPARKPROT_ABSQ.out.ppm_common).join(SPARKPROT_ABSQ.out.copies_common)
    mqc    = SPARKPROT_QC.out.mqc
}
