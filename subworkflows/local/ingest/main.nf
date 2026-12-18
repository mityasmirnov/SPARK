// INGEST: search files -> search objects, gene matrix (+ TSV copy for R steps), gene-unique peptide matrices (searches with a peptides column)
include { SPARKPROT_READ     } from '../../../modules/local/sparkprot/read/main'
include { SPARKPROT_MATRIX   } from '../../../modules/local/sparkprot/matrix/main'
include { SPARKPROT_PEPTIDES } from '../../../modules/local/sparkprot/peptides/main'

workflow INGEST {
    take:
    ch_samplesheet   // [ meta, search file ]
    ch_peptides      // [ meta, peptides.txt ] (optional)
    ch_sheet         // value: the sample sheet

    main:
    SPARKPROT_READ(ch_samplesheet, ch_sheet)
    SPARKPROT_MATRIX(SPARKPROT_READ.out.search)
    SPARKPROT_PEPTIDES(ch_peptides, ch_sheet)

    emit:
    search          = SPARKPROT_READ.out.search
    matrix          = SPARKPROT_MATRIX.out.matrix
    matrix_tsv      = SPARKPROT_MATRIX.out.matrix_tsv
    genes           = SPARKPROT_MATRIX.out.genes
    peptide_matrix  = SPARKPROT_PEPTIDES.out.matrix
}
