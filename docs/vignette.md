# Vignette: from a MaxQuant TMT search to outlier calls on public data

This walk-through runs SPARK on its public test data and reads the main outputs. The numbers below come from runs of the `dev` branch on these data.
The test data are the MaxQuant `proteinGroups.txt` of the 147 fibroblast proteomes of our proteomics paper. They are TMT 10-plex, in 22 mixes, with pseudonymised sample ids. Every count here is an aggregate.

## 1. Input

The sample sheet has one row per TMT channel: `sample_id`, `search_id`, `search` (the proteinGroups file), `run_label` (the MaxQuant experiment), `channel` and `mix`.

The test sheet is [tests/data/paper_tmt10/samplesheet_pipeline.csv](../tests/data/paper_tmt10/samplesheet_pipeline.csv). Optional columns:

- `plex`, `is_bridge` / `is_pool` (reference channels);
- `sex` (recorded sex for the QC check);
- `condition` (groups for limma);
- `peptides` (path to `peptides.txt` for peptide outliers);
- `search_format` (label-free / DIA reports).

## 2. Run

The modules after v0.2.0 are on `dev`, and their container is not published yet. Clone the branch and build it once:

```bash
git clone -b dev https://github.com/mityasmirnov/SPARK && cd SPARK
docker build -f docker/Dockerfile -t ghcr.io/mityasmirnov/sparkprot:0.3.0dev .
docker build -f docker/protrider.Dockerfile -t ghcr.io/mityasmirnov/protrider:1f5ded2 docker

nextflow run . -profile docker \
    --input tests/data/paper_tmt10/samplesheet_pipeline.csv \
    --mixfit --limma_outliers \
    --outdir results
```

`-profile test` runs the same input with a 3-epoch PROTRIDER smoke setting. It is fast, but PROTRIDER makes no calls with it. Use the default `--protrider_config` for real calls; PROTRIDER needs about 24 GB of memory on this cohort.

Optional steps run only when their input is given:

- `--complex_membership` (+ `--gene_to_pathway`): complex calls and mitotypes;
- `--gene_sets`: ORA and GSEA;
- `--contrasts`: limma group comparisons;
- `--impute`: imputation of the PROTRIDER input;
- `--batch_correction`: another batch correction than the default centring.

## 3. Read the outputs

**Gene matrix.** Protein groups are assigned to their lead gene when they have at least 2 razor + unique peptides. On these data that gives 9,855 genes x 147 samples (`results/sparkprot/paper.matrix.parquet`).

**Proteome QC** (`paper.proteome_qc.tsv`; a table in the MultiQC report). It gives one row per sample, with a flag per check and `qc_status` pass / warn / fail. Samples are labelled, never removed.

- **Result.** 0 samples fail and 24 warn.
- **Why they warn.** The 24 samples are in 3 mixes whose median intensity sits 4.4 log2 below the other mixes (the same shift in all three, so probably one measurement run). Relative values (z-scores) absorb such a shift, while rules on absolute intensity do not.
- **Sex.** Predicted from chrY proteins: 87 male, 55 female, 5 ambiguous. The test sheet has no recorded sex, so there is nothing to compare; add a `sex` column to check it.

**Absolute units.**

- `paper.ppm.parquet`: molar ppm (iBAQ).
- `paper.copies.parquet`: copies per cell by the histone proteomic ruler. The median protein has about 90,000 copies per cell.
- `*_common.parquet`: the same values on one scale for all runs.

**Outlier calls.** Every caller writes the PROTRIDER summary columns: `sampleID`, `proteinID`, `PROTEIN_LOG2FC`, `PROTEIN_ZSCORE`, `PROTEIN_PVALUE`, `PROTEIN_PADJ`, `PROTEIN_outlier`. Complexes, ORA and GSEA can read any of them.

| caller | genes tested | calls per sample, median (quartiles; samples without a call) | note |
|---|---|---|---|
| PROTRIDER (default settings) | *added after the full-settings run* | | the reference caller |
| limma, each sample against the rest (`--limma_outliers`) | 7,097 | 4 (2-11; 19 of 146) | the method of our proteomics paper, TMT mix as covariate |
| MixFit (`--mixfit`) | 7,097 | 0 (0-1; 75 of 146) | made for the complex calls below; its gene-level calls are conservative. One sample is alone in its mix and is not testable. Without bridge channels it can only use the other samples of the mix: z of two samples of one mix correlate at -0.10 (full zero-sum: -0.18) |

Read medians, not means: a few samples carry many calls. The MultiQC report shows calls per sample for each caller (section "Outlier calls per sample").

**PROTRIDER calls** (`paper.protrider_calls.csv`):

- z is centred on the gene's median in the mix, and p, adjusted p and the calls are recomputed from it. The values of the fit stay in `*_UNCENTRED` columns. Three mixes of the test data have fewer than 5 samples; they are not centred.
- `mixmate_shared`: at least 2 other samples of the same mix are also outliers in that gene and direction. Such calls are flagged, not removed; often they are technical.
- `call_stable` appears once the PROTRIDER fit has z intervals.

## 4. Complexes and mitotypes

With `--complex_membership corum.tsv` (columns `geneID`, `COMPLEX`, with the same gene key as the matrix), SPARK runs MixFit and calls complexes on its z:

- the mean member z, standardised per complex;
- a leave-one-sample-out cohort null;
- BH within each sample;
- a call at padj < 0.1 and |z| >= 2.

`--gene_to_pathway` (`Gene`, `Pathway`, e.g. MitoCarta pathways) adds the pathway mitotype scores (`paper.mitotype_scores.tsv`). Membership tables are not shipped: download them from their sources under their licences.

## 5. Label-free / DIA data

Set `search_format` to `spectronaut`, `diann` or `maxquant_lfq`. Put the run name in `run_label`, and `0` in `channel`.

- Genes are keyed by symbol, so give membership tables and gene sets with symbols.
- ppm and copies need TMT reporter and iBAQ columns, so they stay empty for these searches.
- `sparkprot qc-external` checks a report on its own: detection, missing share, imputed export, replicate CV and replicate matching.
