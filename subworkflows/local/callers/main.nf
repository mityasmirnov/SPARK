// CALLERS: optional input batch correction and imputation -> PROTRIDER; MixFit, limma one-vs-rest, peptide outliers (each optional); call flags
include { SPARKPROT_BATCH        } from '../../../modules/local/sparkprot/batch/main'
include { SPARKPROT_IMPUTE       } from '../../../modules/local/sparkprot/impute/main'
include { PROTRIDER_FIT          } from '../../../modules/local/protrider/fit/main'
include { PROTRIDER_FIT as PROTRIDER_FIT_PEPTIDES } from '../../../modules/local/protrider/fit/main'
include { SPARKPROT_MIXFIT       } from '../../../modules/local/sparkprot/mixfit/main'
include { SPARKPROT_LIMMAOUTLIER } from '../../../modules/local/sparkprot/limmaoutlier/main'
include { SPARKPROT_PEPTIDECALLS } from '../../../modules/local/sparkprot/peptidecalls/main'
include { SPARKPROT_CALLFLAGS    } from '../../../modules/local/sparkprot/callflags/main'

workflow CALLERS {
    take:
    ch_matrix          // [ meta, gene matrix ]
    ch_peptide_matrix  // [ meta, peptide matrix ] (optional)
    ch_sheet

    main:
    def ch_config = channel.value(file(params.protrider_config, checkIfExists: true))
    // input batch correction (--batch_correction bridge_rowshift / pooled_reference; default mix_median_z changes no input) and imputation (--impute; off by default)
    def ch_protrider_in = ch_matrix
    if (params.batch_correction in ['bridge_rowshift', 'pooled_reference']) {
        SPARKPROT_BATCH(ch_matrix, ch_sheet, params.batch_correction, params.batch_column)
        ch_protrider_in = SPARKPROT_BATCH.out.matrix
    }
    if (params.impute != 'none') {
        SPARKPROT_IMPUTE(ch_protrider_in, params.impute)
        ch_protrider_in = SPARKPROT_IMPUTE.out.matrix
    }
    PROTRIDER_FIT(ch_protrider_in, ch_config)

    // MixFit with --mixfit, and whenever complexes are scored from MixFit z (the cowrd default, 2026-11-11)
    def ch_mixfit = channel.empty()
    if (params.mixfit || (params.complex_membership && params.complex_caller == 'mixfit')) {
        SPARKPROT_MIXFIT(ch_matrix, ch_sheet)
        ch_mixfit = SPARKPROT_MIXFIT.out.summary
    }
    // limma, each sample against the rest (the proteomics paper's method; --limma_outliers)
    def ch_limma = channel.empty()
    if (params.limma_outliers) {
        SPARKPROT_LIMMAOUTLIER(ch_matrix, ch_sheet)
        ch_limma = SPARKPROT_LIMMAOUTLIER.out.summary
    }
    // peptide-level outliers: PROTRIDER on gene-unique peptides, mix-centred z, Simes per gene
    PROTRIDER_FIT_PEPTIDES(ch_peptide_matrix, ch_config)
    SPARKPROT_PEPTIDECALLS(PROTRIDER_FIT_PEPTIDES.out.summary, ch_sheet)
    // mix-median-centred z, mix-mate flags, call stability (when z intervals exist) on the PROTRIDER calls
    SPARKPROT_CALLFLAGS(PROTRIDER_FIT.out.summary, ch_sheet)

    emit:
    protrider = PROTRIDER_FIT.out.summary
    mixfit    = ch_mixfit
    limma     = ch_limma
    peptides  = SPARKPROT_PEPTIDECALLS.out.summary
    flagged   = SPARKPROT_CALLFLAGS.out.flagged
    // every caller summary of a search, for the run report
    all_calls = PROTRIDER_FIT.out.summary.mix(SPARKPROT_CALLFLAGS.out.flagged, SPARKPROT_PEPTIDECALLS.out.summary, ch_mixfit, ch_limma)
}
