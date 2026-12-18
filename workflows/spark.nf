/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { INGEST                 } from '../subworkflows/local/ingest/main'
include { CALLERS                } from '../subworkflows/local/callers/main'
include { QUALITY                } from '../subworkflows/local/quality/main'
include { DOWNSTREAM             } from '../subworkflows/local/downstream/main'
include { SPARKPROT_TABLES       } from '../modules/local/sparkprot/tables/main'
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

    INGEST(ch_samplesheet, ch_peptides, ch_sheet)
    CALLERS(INGEST.out.matrix, INGEST.out.peptide_matrix, ch_sheet)
    def run_mixfit = params.mixfit || (params.complex_membership && params.complex_caller == 'mixfit')
    QUALITY(INGEST.out.matrix, run_mixfit ? CALLERS.out.mixfit : CALLERS.out.protrider, ch_sheet)
    DOWNSTREAM(CALLERS.out.protrider, CALLERS.out.mixfit, CALLERS.out.all_calls, QUALITY.out.failed, INGEST.out.matrix_tsv, ch_sheet)
    ch_multiqc_files = ch_multiqc_files.mix(QUALITY.out.mqc, DOWNSTREAM.out.mqc)
    // full and clinical result tables (PROTRIDER calls joined with detection, missing values, units, flags, gene meta and QC)
    def ch_tables_in = QUALITY.out.table_inputs.join(INGEST.out.units).join(CALLERS.out.protrider).join(CALLERS.out.flagged).join(INGEST.out.genes).join(QUALITY.out.qc)
        .map { meta, det, mn, ppm, cop, ppmc, copc, scores, flagged, genes, qc -> [ meta, det, mn, scores, flagged, ppm, cop, ppmc, copc, genes, qc ] }
    SPARKPROT_TABLES(ch_tables_in, ch_sheet, params.detectability ? channel.value(file(params.detectability, checkIfExists: true)) : channel.value([]))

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
