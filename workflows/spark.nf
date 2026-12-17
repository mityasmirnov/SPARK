/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { SPARKPROT_READ         } from '../modules/local/sparkprot/read/main'
include { SPARKPROT_MATRIX       } from '../modules/local/sparkprot/matrix/main'
include { SPARKPROT_DETECTION    } from '../modules/local/sparkprot/detection/main'
include { SPARKPROT_MNAR         } from '../modules/local/sparkprot/mnar/main'
include { SPARKPROT_ABSQ         } from '../modules/local/sparkprot/absq/main'
include { PROTRIDER_FIT          } from '../modules/local/protrider/fit/main'
include { PROTRIDER_FIT as PROTRIDER_FIT_PEPTIDES } from '../modules/local/protrider/fit/main'
include { SPARKPROT_COMPLEXES    } from '../modules/local/sparkprot/complexes/main'
include { SPARKPROT_MIXFIT       } from '../modules/local/sparkprot/mixfit/main'
include { SPARKPROT_COMPLEXCALLS } from '../modules/local/sparkprot/complexcalls/main'
include { SPARKPROT_QC           } from '../modules/local/sparkprot/qc/main'
include { SPARKPROT_LIMMAOUTLIER } from '../modules/local/sparkprot/limmaoutlier/main'
include { SPARKPROT_RUNSUMMARY   } from '../modules/local/sparkprot/runsummary/main'
include { SPARKPROT_CALLFLAGS    } from '../modules/local/sparkprot/callflags/main'
include { SPARKPROT_BATCH        } from '../modules/local/sparkprot/batch/main'
include { SPARKPROT_IMPUTE       } from '../modules/local/sparkprot/impute/main'
include { SPARKPROT_PEPTIDES     } from '../modules/local/sparkprot/peptides/main'
include { SPARKPROT_PEPTIDECALLS } from '../modules/local/sparkprot/peptidecalls/main'
include { SPARKPROT_ORA          } from '../modules/local/sparkprot/ora/main'
include { FGSEA_PRERANKED        } from '../modules/local/fgsea/preranked/main'
include { LIMMA_DE               } from '../modules/local/limma/de/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_spark_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow SPARK {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    ch_peptides    // channel: [ meta, peptides.txt ] (optional)
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()
    def ch_sheet = channel.value(file(params.input, checkIfExists: true))

    SPARKPROT_READ(ch_samplesheet, ch_sheet)
    SPARKPROT_MATRIX(SPARKPROT_READ.out.search)
    SPARKPROT_DETECTION(SPARKPROT_MATRIX.out.matrix, ch_sheet)
    SPARKPROT_MNAR(SPARKPROT_MATRIX.out.matrix, ch_sheet)
    SPARKPROT_ABSQ(SPARKPROT_READ.out.search, channel.value(file("${projectDir}/assets/core_histone_genes.tsv", checkIfExists: true)), channel.value(file("${projectDir}/assets/common_scale_exclude.tsv", checkIfExists: true)))
    // Optional imputation of the PROTRIDER input only (--impute; off by default: negative / neutral for causal proteins in our cohort)
    def ch_protrider_in = SPARKPROT_MATRIX.out.matrix
    // Input batch correction (--batch_correction bridge_rowshift / pooled_reference; default mix_median_z changes no input, z is centred after the fit)
    if (params.batch_correction in ['bridge_rowshift', 'pooled_reference']) {
        SPARKPROT_BATCH(SPARKPROT_MATRIX.out.matrix, ch_sheet, params.batch_correction, params.batch_column)
        ch_protrider_in = SPARKPROT_BATCH.out.matrix
    }
    if (params.impute != 'none') {
        SPARKPROT_IMPUTE(ch_protrider_in, params.impute)
        ch_protrider_in = SPARKPROT_IMPUTE.out.matrix
    }
    PROTRIDER_FIT(ch_protrider_in, channel.value(file(params.protrider_config, checkIfExists: true)))

    // MixFit: mix-aware outlier caller (mix effect from the mix's other samples + bridge replicates). Runs with --mixfit,
    // and whenever complexes are scored from MixFit z (the cowrd default: MixFit complex scores kept over the PROTRIDER family, 2026-11-11)
    def run_mixfit = params.mixfit || (params.complex_membership && params.complex_caller == 'mixfit')
    if (run_mixfit) {
        SPARKPROT_MIXFIT(SPARKPROT_MATRIX.out.matrix, ch_sheet)
    }

    // limma one-sample-against-the-rest outliers as in the proteomics paper (optional: --limma_outliers; TMT mix as covariate)
    if (params.limma_outliers) {
        SPARKPROT_LIMMAOUTLIER(SPARKPROT_MATRIX.out.matrix, ch_sheet)
    }

    // Peptide-level outliers (searches with a peptides column): gene-unique peptides, PROTRIDER on peptides, mix-centred z, Simes per gene
    SPARKPROT_PEPTIDES(ch_peptides, ch_sheet)
    PROTRIDER_FIT_PEPTIDES(SPARKPROT_PEPTIDES.out.matrix, channel.value(file(params.protrider_config, checkIfExists: true)))
    SPARKPROT_PEPTIDECALLS(PROTRIDER_FIT_PEPTIDES.out.summary, ch_sheet)

    // Mix-median-centred z and mix-mate flags on the PROTRIDER calls (served conventions; flags shown, nothing removed)
    SPARKPROT_CALLFLAGS(PROTRIDER_FIT.out.summary, ch_sheet)

    // Proteome QC: fail / warn labels per sample (never removes samples), sex from chrY proteins; outlier burden from MixFit if run, else PROTRIDER
    SPARKPROT_QC(SPARKPROT_MATRIX.out.matrix.join(run_mixfit ? SPARKPROT_MIXFIT.out.summary : PROTRIDER_FIT.out.summary), ch_sheet)
    ch_multiqc_files = ch_multiqc_files.mix(SPARKPROT_QC.out.mqc)

    // Complex scores + mitotyping on MixFit (default) or PROTRIDER z (optional: runs when a membership table is given)
    if (params.complex_membership) {
        def ch_scores = params.complex_caller == 'mixfit' ? SPARKPROT_MIXFIT.out.summary : PROTRIDER_FIT.out.summary
        // calibrated complex calls + pathway mitotypes (the served cowrd chain)
        SPARKPROT_COMPLEXCALLS(
            ch_scores.join(SPARKPROT_QC.out.failed),     // calls withheld for QC-failed samples
            channel.value(file(params.complex_membership, checkIfExists: true)),
            params.gene_to_pathway ? channel.value(file(params.gene_to_pathway, checkIfExists: true)) : channel.value([]),
            ch_sheet
        )
        // member-level complex scores (abundance, co-complex ratios, Complexome-style) and mitotyping roll-ups
        SPARKPROT_COMPLEXES(
            ch_scores,
            channel.value(file(params.complex_membership, checkIfExists: true)),
            params.mito_groups     ? channel.value(file(params.mito_groups, checkIfExists: true))     : channel.value([]),
            params.gene_to_pathway ? channel.value(file(params.gene_to_pathway, checkIfExists: true)) : channel.value([])
        )
    }

    // Differential expression, group vs group (optional: runs when a contrasts sheet is given; groups / covariates are sample-sheet columns)
    if (params.contrasts) {
        LIMMA_DE(SPARKPROT_MATRIX.out.matrix_tsv, ch_sheet, channel.value(file(params.contrasts, checkIfExists: true)))
    }

    // Gene-set enrichment of the PROTRIDER results (optional: runs when a GMT is given): ORA of each sample's outliers, preranked GSEA on z
    if (params.gene_sets) {
        def ch_gmt = channel.value(file(params.gene_sets, checkIfExists: true))
        SPARKPROT_ORA(PROTRIDER_FIT.out.summary, ch_gmt)
        FGSEA_PRERANKED(PROTRIDER_FIT.out.summary, ch_gmt)
    }

    // Run report: calls per sample and caller into MultiQC (every caller that ran for a search)
    def ch_calls = PROTRIDER_FIT.out.summary.mix(SPARKPROT_CALLFLAGS.out.flagged, SPARKPROT_PEPTIDECALLS.out.summary)
    if (run_mixfit)            { ch_calls = ch_calls.mix(SPARKPROT_MIXFIT.out.summary) }
    if (params.limma_outliers) { ch_calls = ch_calls.mix(SPARKPROT_LIMMAOUTLIER.out.summary) }
    SPARKPROT_RUNSUMMARY(ch_calls.groupTuple())
    ch_multiqc_files = ch_multiqc_files.mix(SPARKPROT_RUNSUMMARY.out.mqc, SPARKPROT_RUNSUMMARY.out.mqc_bar)

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'spark_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'spark'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
