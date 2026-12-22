# mityasmirnov/spark: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.3.0dev - [unreleased]

Development image: `ghcr.io/mityasmirnov/sparkprot:0.3.0dev` (public, 2026-12-22, digest `sha256:17d6fd3242fc1f3ec9ea00e35d2257d9f5b1abb7598db4575a726254eb92d475`).

### `Changed`

- Complex calls are about 12 times faster (same results).
- The default PROTRIDER null is Gaussian (`assets/protrider_config.yml`; it was Student-t in v0.2.0).
- `--batch_correction mix_median_z` (default) now centres z and log2 fold change on the batch median and recomputes p, adjusted p and the calls; every later step reads these calls (`<search_id>.protrider_calls.csv`). A gene measured in fewer than 5 samples of the batch is not centred; a Student-t fit keeps its per-protein degrees of freedom.

### `Fixed`

- Sample sheet: blanks are stripped and empty entries are missing values in every step; the `mix` column is optional, as documented; numeric and zero-padded sample ids keep their results; TSV sheets and an empty `run_label` are accepted; a sample that is not in its search file stops the run with its name.
- MixFit: a strong loss keeps its size in `PROTEIN_ZSCORE` (complex calls use `PROTEIN_ZSCORE_CAPPED`); a sample alone in its mix is corrected with the bridge or gets no z, instead of thousands of calls; a few bridges no longer switch the mix correction off.
- limma, each sample against the rest: samples without a mix label no longer join the last mix; a blank channel no longer empties the table.
- `outlier_threshold`, `pval_adj` and `pval_sided` of the PROTRIDER config apply to the recomputed calls.
- Group comparison (`--contrasts`): sample loading is removed first; a contrast without testable proteins is skipped instead of stopping the run.
- `bridge_rowshift`: mixes without a bridge go to the level of the bridged ones.
- Proteome QC: females are no longer predicted male in cohorts with few or no males; label-free samples without chrY proteins are predicted female or marked ambiguous.
- Complex calls: `N_subunits` is used; the single-member flag also works for gains; a warning when the cohort is too small for the default rule.
- Result tables: the low-quality flag of a gene survives `--merge_searches`; detectability only where the protein was tested.
- Input: TMT searches without iBAQ columns run (ppm empty); clear messages for UniProt FASTAs and reports without gene symbols; contaminants tagged `cRAP-` / `Cont_` are removed; MaxQuant LFQ symbols are read from the FASTA headers.
- `--impute svd` in small cohorts no longer returns the gene means; `missforest` stops below 30 samples.
- `--impute`: imputed cells are never called; a protein without a measured value in a sample has no z there.
- `--merge_searches` stops when two mixes carry the same label, or when the searches use different gene keys. A search whose samples are all excluded is left out.
- `report_all: False` in the PROTRIDER config no longer hides the tested proteins from the later steps.
- Copies per cell: each protein group counts with its own molecular weight (it was the weight of the gene's largest group).
- QC: MaxQuant's identification rate is matched by `run_label`; Spectronaut reports with several quantities are read.
- MultiQC: the curve of analysable proteins has the number of samples as its x axis, and several searches no longer overwrite each other.
- `exclude` in the sample sheet now leaves the sample out of every step, as documented; before, only MixFit and limma honoured it and PROTRIDER fitted the sample.
- PROTRIDER gets one reference channel (`is_bridge` / `is_pool`), the best covered one, instead of one per mix: many copies of one sample were learned as normal. The input of the fit is written to `<search_id>.protrider_input.parquet`.
- MixFit drops rarely detected proteins (below 70 % of the samples, was 30 %) before it centres the samples.
- `--merge_searches` also merges the peptide matrices (one peptide fit for the cohort instead of one per search).
- The conda environments of the sparkprot modules install the current library (they pinned a commit without the new subcommands); `ci/run_local_ci.sh` now checks this and builds the image the modules use.
- `<search_id>.genes.tsv` (gene meta of the matrix step) now carries the gene key; in v0.2.0 it was dropped, so the file could not be joined.

### `Added`

- A stub test of the pipeline with every optional step, for one merged cohort and for separate searches.
- QC of external label-free / DIA reports (`sparkprot qc-external`): summary, imputed-export check, technical-replicate CV, replicate matching.
- Coverage per plex / run block and proteins analysable versus the number of samples (module `SPARKPROT_COVERAGE`, d70 / d50 / d30; MultiQC line plot and table); missing-value mechanism (mix-wide / channel-specific).
- `--merge_searches`: all searches of a sheet become one cohort (first search in sheet order wins per sample; ppm / copies merged the same way, common scale over the cohort); every later step runs once (outputs `cohort.*`). ppm and copies are now computed in INGEST.
- Full and clinical result tables per search (module `SPARKPROT_TABLES`; layer-B join of the output spec; optional `--detectability` coefficients).
- The workflow is split into local subworkflows INGEST, CALLERS, QUALITY and DOWNSTREAM; MultiQC puts the proteome QC first, then the calls per sample.
- Input batch correction by config (`--batch_correction` mix_median_z (default) / bridge_rowshift / pooled_reference / none; `--batch_column`; new optional sample-sheet column `is_pool`).
- Label-free / DIA input in the pipeline (`search_format`: spectronaut, diann, maxquant_lfq): runs mapped by `run_label`, groups filtered and summed by lead gene symbol; QC sex check by symbol; ppm / copies empty for these searches.
- Pipeline run report: outlier calls per sample and caller, and mix-mate shared calls, as MultiQC tables (module `SPARKPROT_RUNSUMMARY`).
- Call stability from PROTRIDER z intervals when present (`call_stable`).
- Mix-mate flags on the PROTRIDER calls (module `SPARKPROT_CALLFLAGS`).
- Common scale for ppm and copies (per-run median of ratios over a fixed reference set without OXPHOS / ribosome; checked against our reference implementation).
- Copies per cell in the pipeline (histone proteomic ruler, fixed core-histone gene list as an asset; no id-map download).
- Peptide-level outliers for searches with a `peptides` column in the sample sheet (modules `SPARKPROT_PEPTIDES`, PROTRIDER on gene-unique peptides, `SPARKPROT_PEPTIDECALLS`): peptide z centred on the TMT-mix median, Simes per gene, BY per sample.
- Optional imputation of the PROTRIDER input (`--impute` mindet / qrilc / knn / svd / missforest; off by default).
- limma outliers, each sample against the rest as in the proteomics paper (module `SPARKPROT_LIMMAOUTLIER`, optional `--limma_outliers`): closed form of the paper's limma model with the TMT mix as a factor; equal to R limma on complete rows (p to 1e-11).
- Proteome QC per sample (module `SPARKPROT_QC`): fail / warn checks (proteins, mix correlation, missing share, shifts, bridge correlation, outlier burden, sex from chrY proteins against the new optional `sex` column, optional identity and MaxQuant identification rate); table in MultiQC.
- Complex calls: `call` is now a rule on the members (standardised mean z <= -3, >= 3 members, >= 30 % of members at z <= -2, not single-member driven); the padj call stays in `complex_call`.
- Calibrated complex calls and pathway mitotypes (module `SPARKPROT_COMPLEXCALLS`): per-complex standardised mean z, plex / sample adjustment, leave-one-sample-out scaled-t null by member stratum, BH within sample, call at padj < 0.1 and |z| >= 2, single-member flag.
- Complex scores from MixFit z by default (`--complex_caller`); mitotypes written as their own table.
- Differential expression, group vs group, with limma as published (module `LIMMA_DE`, optional `--contrasts`; groups and covariates are sample-sheet columns); the matrix step also writes a TSV copy for R steps.
- MixFit, a second outlier caller without an autoencoder (module `SPARKPROT_MIXFIT`, optional `--mixfit`): mix effect from the other samples of the mix and the bridge replicates (BLUP), optional cross-fitted PCA, p-values from a Student t fitted to all z; output in the PROTRIDER summary columns. New: without bridges in the cohort the shared mix variance comes from the mix medians (the original needs bridges).

## v0.2.0 - 2026-12-17

Initial release of mityasmirnov/spark, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Gene-set enrichment (optional `--gene_sets`): ORA of each sample's outliers against the tested genes (`sparkprot ora`, module `SPARKPROT_ORA`) and preranked GSEA on PROTRIDER z (module `FGSEA_PRERANKED`, fgsea as published).

- Complex scores and mitotyping (`sparkprot complexes`, module `SPARKPROT_COMPLEXES`, optional `--complex_membership` / `--mito_groups` / `--gene_to_pathway`), a Python port of the published R code.
- External readers (`sparkprot.io_external`): Spectronaut wide, DIA-NN pg_matrix, MaxQuant LFQ.

- `sparkprot` Python library and CLI (`read`, `matrix`, `detection`, `mnar`, `absq`, `idmap`).
- Local modules `SPARKPROT_READ`, `SPARKPROT_MATRIX`, `SPARKPROT_DETECTION`, `SPARKPROT_MNAR`, `SPARKPROT_ABSQ` with nf-test (real + stub).
- Sample sheet schema (one row per quantified sample), test profile on public pseudonymised TMT 10-plex data, Dockerfile, metro map, local CI script (`ci/run_local_ci.sh`).

### `Fixed`

### `Dependencies`

| image | tag | digest |
| ----- | --- | ------ |
| ghcr.io/mityasmirnov/sparkprot | 0.2.0 | sha256:e6e862a49f8fbbaddc02a58dd85c26cf2285abbb1b43553e4fa3f545746ce99a |
| ghcr.io/mityasmirnov/sparkprot | 0.1.0dev | sha256:fd1803eaefaf44f9fc66a221308beff092b696a23cbb05167bb721d7624e7e10 | (superseded)
| ghcr.io/mityasmirnov/protrider | 1f5ded2 (fork commit 1f5ded2, CPU torch) | sha256:10c3924eeb8855cef1435ade9853f18eef7ff0dd108e6b3e8a7b163a1d3bd76d |

Both are built from `docker/` on `python:3.12-slim@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016`.

### `Deprecated`
