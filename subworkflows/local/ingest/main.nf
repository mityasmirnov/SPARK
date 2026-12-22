// INGEST: search files -> search objects, gene matrix (+ TSV copy for R steps), absolute units (ppm, copies, common scale), gene-unique peptide
// matrices (searches with a peptides column). With --merge_searches all searches become one cohort (a sample takes its values from the first
// search in sheet order that carries it) and every later step runs once on it.
include { SPARKPROT_READ     } from '../../../modules/local/sparkprot/read/main'
include { SPARKPROT_MATRIX   } from '../../../modules/local/sparkprot/matrix/main'
include { SPARKPROT_ABSQ     } from '../../../modules/local/sparkprot/absq/main'
include { SPARKPROT_MERGE    } from '../../../modules/local/sparkprot/merge/main'
include { SPARKPROT_PEPTIDES } from '../../../modules/local/sparkprot/peptides/main'

workflow INGEST {
    take:
    ch_samplesheet   // [ meta, search file ]
    ch_peptides      // [ meta, peptides.txt ] (optional)
    ch_sheet         // value: the sample sheet

    main:
    def ch_exclude = channel.value(file("${projectDir}/assets/common_scale_exclude.tsv", checkIfExists: true))
    SPARKPROT_READ(ch_samplesheet, ch_sheet)
    SPARKPROT_MATRIX(SPARKPROT_READ.out.search)
    SPARKPROT_ABSQ(SPARKPROT_READ.out.search, channel.value(file("${projectDir}/assets/core_histone_genes.tsv", checkIfExists: true)), ch_exclude)
    SPARKPROT_PEPTIDES(ch_peptides, ch_sheet)

    def out = [ matrix: SPARKPROT_MATRIX.out.matrix, matrix_tsv: SPARKPROT_MATRIX.out.matrix_tsv, genes: SPARKPROT_MATRIX.out.genes,
                ppm: SPARKPROT_ABSQ.out.ppm, copies: SPARKPROT_ABSQ.out.copies, ppm_common: SPARKPROT_ABSQ.out.ppm_common, copies_common: SPARKPROT_ABSQ.out.copies_common ]
    def ch_peptide_matrix = SPARKPROT_PEPTIDES.out.matrix
    if (params.merge_searches) {
        def files = { ch -> ch.map { meta, f -> f }.collect() }
        SPARKPROT_MERGE(files(SPARKPROT_MATRIX.out.matrix), files(SPARKPROT_MATRIX.out.genes), files(SPARKPROT_ABSQ.out.ppm), files(SPARKPROT_ABSQ.out.copies),
                        files(SPARKPROT_PEPTIDES.out.matrix).ifEmpty([]), ch_sheet, ch_exclude)
        out = [ matrix: SPARKPROT_MERGE.out.matrix, matrix_tsv: SPARKPROT_MERGE.out.matrix_tsv, genes: SPARKPROT_MERGE.out.genes,
                ppm: SPARKPROT_MERGE.out.ppm, copies: SPARKPROT_MERGE.out.copies, ppm_common: SPARKPROT_MERGE.out.ppm_common, copies_common: SPARKPROT_MERGE.out.copies_common ]
        ch_peptide_matrix = SPARKPROT_MERGE.out.peptides
    }

    emit:
    matrix          = out.matrix
    matrix_tsv      = out.matrix_tsv
    genes           = out.genes
    units           = out.ppm.join(out.copies).join(out.ppm_common).join(out.copies_common)   // [ meta, ppm, copies, ppm_common, copies_common ]
    peptide_matrix  = ch_peptide_matrix
}
