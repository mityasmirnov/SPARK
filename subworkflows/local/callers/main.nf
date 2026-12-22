// CALLERS: PROTRIDER input (optional batch correction, one reference channel, optional imputation) -> PROTRIDER; MixFit, limma one-vs-rest, peptide outliers (each optional); call flags
include { SPARKPROT_BATCH        } from '../../../modules/local/sparkprot/batch/main'
include { SPARKPROT_BATCH as SPARKPROT_BATCH_PEPTIDES } from '../../../modules/local/sparkprot/batch/main'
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
    // the PROTRIDER input: bridge_rowshift / pooled_reference change the values here (mix_median_z, the default, centres the fitted z in CALLFLAGS below);
    // one reference channel is kept per fit
    SPARKPROT_BATCH(ch_matrix, ch_sheet, params.batch_correction, params.batch_column)
    def ch_protrider_in = SPARKPROT_BATCH.out.matrix
    if (params.impute != 'none') {
        SPARKPROT_IMPUTE(ch_protrider_in, params.impute)
        ch_protrider_in = SPARKPROT_IMPUTE.out.matrix
    }
    PROTRIDER_FIT(ch_protrider_in, ch_config)

    // MixFit with --mixfit, and whenever complexes are scored from MixFit z (the default)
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
    SPARKPROT_BATCH_PEPTIDES(ch_peptide_matrix, ch_sheet, 'none', params.batch_column)
    PROTRIDER_FIT_PEPTIDES(SPARKPROT_BATCH_PEPTIDES.out.matrix, ch_config)
    SPARKPROT_PEPTIDECALLS(PROTRIDER_FIT_PEPTIDES.out.summary.join(PROTRIDER_FIT_PEPTIDES.out.fit_parameters), ch_sheet, params.batch_column, ch_config)
    // the PROTRIDER calls every later step reads: z centred on the batch median (mix_median_z), p / padj / calls recomputed, mix-mate and stability flags
    def ch_fit = PROTRIDER_FIT.out.summary.join(PROTRIDER_FIT.out.fit_parameters)
    // imputed cells help the fit but are never called
    def ch_calls_in = params.impute != 'none' ? ch_fit.join(ch_matrix) : ch_fit.map { meta, summary, fit -> [ meta, summary, fit, [] ] }
    SPARKPROT_CALLFLAGS(ch_calls_in, ch_sheet, params.batch_correction == 'mix_median_z', params.batch_column, ch_config)

    emit:
    protrider = SPARKPROT_CALLFLAGS.out.calls
    mixfit    = ch_mixfit
    limma     = ch_limma
    peptides  = SPARKPROT_PEPTIDECALLS.out.summary
    // every caller summary of a search, for the run report
    all_calls = SPARKPROT_CALLFLAGS.out.calls.mix(SPARKPROT_PEPTIDECALLS.out.summary, ch_mixfit, ch_limma)
}
