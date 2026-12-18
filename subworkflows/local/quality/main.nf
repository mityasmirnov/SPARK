// QUALITY: detection x of n, aberrant missing values, proteome QC (fail / warn, sex)
include { SPARKPROT_DETECTION } from '../../../modules/local/sparkprot/detection/main'
include { SPARKPROT_MNAR      } from '../../../modules/local/sparkprot/mnar/main'
include { SPARKPROT_QC        } from '../../../modules/local/sparkprot/qc/main'
include { SPARKPROT_COVERAGE  } from '../../../modules/local/sparkprot/coverage/main'

workflow QUALITY {
    take:
    ch_matrix    // [ meta, gene matrix ]
    ch_burden    // [ meta, caller summary ] for the outlier burden (MixFit if run, else PROTRIDER)
    ch_sheet

    main:
    SPARKPROT_DETECTION(ch_matrix, ch_sheet)
    SPARKPROT_MNAR(ch_matrix, ch_sheet)
    SPARKPROT_QC(ch_matrix.join(ch_burden), ch_sheet)
    SPARKPROT_COVERAGE(ch_matrix, ch_sheet)

    emit:
    failed = SPARKPROT_QC.out.failed   // [ meta, QC-failed sample ids ]
    qc     = SPARKPROT_QC.out.qc
    // inputs of the result tables, joined by meta: detection, mnar
    table_inputs = SPARKPROT_DETECTION.out.detection.join(SPARKPROT_MNAR.out.mnar)
    mqc    = SPARKPROT_QC.out.mqc.mix(SPARKPROT_COVERAGE.out.mqc.flatten())
}
