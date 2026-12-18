// DOWNSTREAM: complex calls + mitotypes, member-level complex scores, group limma, enrichment (each optional), run report
include { SPARKPROT_COMPLEXCALLS } from '../../../modules/local/sparkprot/complexcalls/main'
include { SPARKPROT_COMPLEXES    } from '../../../modules/local/sparkprot/complexes/main'
include { LIMMA_DE               } from '../../../modules/local/limma/de/main'
include { SPARKPROT_ORA          } from '../../../modules/local/sparkprot/ora/main'
include { FGSEA_PRERANKED        } from '../../../modules/local/fgsea/preranked/main'
include { SPARKPROT_RUNSUMMARY   } from '../../../modules/local/sparkprot/runsummary/main'

workflow DOWNSTREAM {
    take:
    ch_protrider    // [ meta, protrider_summary.csv ]
    ch_mixfit       // [ meta, mixfit_summary.csv ] (empty when MixFit did not run)
    ch_all_calls    // every caller summary
    ch_failed       // [ meta, QC-failed ids ]
    ch_matrix_tsv
    ch_sheet

    main:
    if (params.complex_membership) {
        def ch_scores = params.complex_caller == 'mixfit' ? ch_mixfit : ch_protrider
        def ch_membership = channel.value(file(params.complex_membership, checkIfExists: true))
        def ch_pathways   = params.gene_to_pathway ? channel.value(file(params.gene_to_pathway, checkIfExists: true)) : channel.value([])
        SPARKPROT_COMPLEXCALLS(ch_scores.join(ch_failed), ch_membership, ch_pathways, ch_sheet)
        SPARKPROT_COMPLEXES(ch_scores, ch_membership,
                            params.mito_groups ? channel.value(file(params.mito_groups, checkIfExists: true)) : channel.value([]), ch_pathways)
    }
    if (params.contrasts) {
        LIMMA_DE(ch_matrix_tsv, ch_sheet, channel.value(file(params.contrasts, checkIfExists: true)))
    }
    if (params.gene_sets) {
        def ch_gmt = channel.value(file(params.gene_sets, checkIfExists: true))
        SPARKPROT_ORA(ch_protrider, ch_gmt)
        FGSEA_PRERANKED(ch_protrider, ch_gmt)
    }
    SPARKPROT_RUNSUMMARY(ch_all_calls.groupTuple())

    emit:
    mqc = SPARKPROT_RUNSUMMARY.out.mqc.mix(SPARKPROT_RUNSUMMARY.out.mqc_bar)
}
