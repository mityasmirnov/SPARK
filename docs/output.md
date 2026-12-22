# mityasmirnov/spark: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data with these steps. The sparkprot steps write to `<outdir>/sparkprot/` and PROTRIDER to `<outdir>/protrider/`, one set of files per search (`<search_id>.*`).

- [Read](#read): MaxQuant protein groups into the SPARK schema
- [Gene matrix](#gene-matrix): protein groups assigned to genes (lead gene with at least 2 razor + unique peptides)
- [Detection](#detection): detection x of n per gene and sample
- [Missing values](#missing-values): aberrant missing values and near-absent proteins
- [Proteome QC](#proteome-qc): fail / warn labels per sample, sex from chrY proteins
- [Absolute units](#absolute-units): molar ppm (iBAQ)
- [PROTRIDER](#protrider): protein outlier calls
- [limma outliers](#limma-outliers): each sample against the rest (optional)
- [MixFit](#mixfit): mix-aware z, the input of the complex calls (optional)
- [Complexes and mitotyping](#complexes-and-mitotyping): complex scores and mitotypes (optional)
- [Gene-set enrichment](#gene-set-enrichment): ORA and GSEA per sample (optional)
- [Differential expression](#differential-expression): limma per contrast (optional)
- [MultiQC](#multiqc): run report with software versions
- [Pipeline information](#pipeline-information): run metrics

### Read

- `<search_id>.search/`: `groups.parquet` (one row per protein group, flags kept, nothing filtered), `X.parquet` (reporter intensity, groups x samples; missing = not detected), `ms1.parquet` (MS1 iBAQ per run, when present), `meta.json`.

### Gene matrix

- `<search_id>.matrix.parquet`: intensity, genes x samples (index `gene` = unversioned Ensembl gene id).
- `<search_id>.genes.tsv`: per gene (row order as the matrix), the protein groups summed into it, their number, an isoform-ambiguity flag and the assignment rule.

### Detection

- `<search_id>.detection.parquet`: one row per (gene, sample): `detected`, detected / total samples in the mix and plex, cohort detection share and detection tier.

### Missing values

- `<search_id>.mnar.parquet`: one row per (gene, sample) with `mnar_class`, `mnar_flag` (missing although every mix-mate and at least 90 % of the cohort quantify the protein), `near_absent_flag` (at least 4 times below the mix-mates) and a readable `mnar_reason`.

### Proteome QC

- `<outdir>/sparkprot/<search_id>.proteome_qc.tsv`: one row per sample: proteins quantified, missing share among the genes quantified in at least half of the samples, median log2 intensity and its shift from the mix median, whole-mix shift against the cohort, Spearman correlation with the other samples of the mix, with the cohort and with the mix's bridge channel, outlier calls and strong outliers (|z| > 4) of the caller, chrY score and the sex it predicts (relative to the male level, which is taken from the mixes with a recorded male when the sheet has sexes; without any recorded male it is not predicted; in label-free data a sample without chrY proteins counts as female when the males of its batch have them); one `flag_*` column per check, `qc_status` (pass / warn / fail) and `qc_reasons`.
  Fail: proteins or mix correlation below median - 5 MAD, predicted sex differs from the recorded `sex`, identity mismatch (optional identity table). Warn: missing share above median + 5 MAD, shift from the mix median > 1 log2, whole-mix shift > 3 log2, low bridge correlation, low MaxQuant identification rate of the mix (optional summary.txt), outlier burden > max(30, median + 5 MAD), ambiguous sex or identity. Samples are labelled, never removed; complex calls are withheld for failed samples.
- `<search_id>.proteome_qc_failed.txt`, `<search_id>.proteome_qc.json` (counts per check, recorded vs predicted sex), and a MultiQC table.

### PROTRIDER input

`<outdir>/sparkprot/<search_id>.protrider_input.parquet` (and `<search_id>.peptides.protrider_input.parquet`): the gene matrix with one reference channel (`is_bridge`, `is_pool`) kept, the one with the most proteins. The other reference channels get no PROTRIDER z. With `--batch_correction bridge_rowshift` or `pooled_reference` the gene values are row-shifted first, using all reference channels.

### Imputation (optional)

With `--impute <method>`: `<outdir>/sparkprot/<search_id>.imputed.parquet`, the PROTRIDER input after imputation (genes detected in at least 30 % of samples). Imputed cells only help the fit: a protein without a measured value in a sample gets no z and no call there. Off by default.

### Coverage

- `<search_id>.coverage_levels.tsv`: per group (each plex, else each run block or mix) and overall: samples, proteins, missing share, proteins analysable at d70 / d50 / d30 (quantified in at least 70 / 50 / 30 % of the samples; d70 is the default) and the missing share among them.
- `<search_id>.missing_mechanism.tsv` (TMT): share of the missing cells that are mix-wide (no channel of the mix has the protein) or channel-specific (other channels of the mix have it).
- `<search_id>.detection_curve.tsv`: proteins analysable at each level when only N samples are measured (random subsets, 20 draws per N; median and 5-95 % range), per group and overall; a line plot in the MultiQC report.

### Absolute units

- `<search_id>.ppm.parquet`: molar ppm, genes x samples: 1e6 x (intensity / iBAQ peptides) / sum over genes.
- `<search_id>.copies.parquet`: copies per cell, genes x samples, by the histone proteomic ruler (histone mass = DNA mass of a diploid cell); each protein group counts with its own molecular weight; the histone signal sums the protein groups led by the 87 core histone genes in `assets/core_histone_genes.tsv`.
- `<search_id>.ppm_common.parquet`, `<search_id>.copies_common.parquet`: the same on one common scale for all runs: each run divided by 2^(its median log2 ratio to each protein's cohort median) over a fixed reference set (proteins detected in at least 90 % of runs, OXPHOS and ribosome genes in `assets/common_scale_exclude.tsv` left out so a broad defect does not move its own run). Removes per-run denominators (histone sum, iBAQ total) and keeps the cohort level.

### PROTRIDER

- `<outdir>/protrider/<search_id>.protrider/`: the PROTRIDER output directory. Key file: `protrider_summary.csv`, one row per (sample, protein) with the observed and expected log intensity (natural log), z score, p value, Benjamini-Yekutieli adjusted p value, fold change and the outlier call; plus the run's `config.yaml`, fit parameters and training losses. The settings come from `--protrider_config`.

### Result tables

- `<outdir>/sparkprot/<search_id>.full_table.parquet`: one row per (sample, gene) of the matrix, including cells without a value (they carry detection and missing-value columns with empty statistics). The PROTRIDER summary columns are kept as they are. Added: lower_snake copies (`z`, `log2fc`, `p`, `padj`), `fc_pct` (100 x (2^log2fc - 1)), `call_level` (genome-wide: padj < 0.1 and |z| >= 2; nominal: |z| >= 1.96; none), `rank_in_sample` / `rank_in_gene` (by p, with their n), detection x of n per mix and overall, missing-value flags and reasons, ppm and copies (raw and common scale), `abundance_class`, call flags (mix-centred z, mix-mate, stability), gene meta (`protein_qc_low`), sample QC and the sample-sheet context (mix, plex, batch_run, channel).
- `<outdir>/sparkprot/<search_id>.clinical_table.tsv`: the short table a clinician reads: z, fold change in %, p, padj, call level, ranks and detection as "k of n", missing-value flag and reason, abundance class, copies per cell, call stability, mix-mate flag, sample QC, protein QC; `detect_p50` / `detect_p75` with `--detectability`.

### PROTRIDER calls

- `<outdir>/sparkprot/<search_id>.protrider_calls.csv`: the calls every later step reads (result tables, ORA, GSEA, QC, complexes on PROTRIDER, run report). With `--batch_correction mix_median_z` (default), z and log2 fold change are centred on the gene's median in the sample's batch, and p, the Benjamini-Yekutieli adjusted p and `PROTEIN_outlier` are recomputed from the centred z. The values of the fit stay in `*_UNCENTRED` columns. A gene measured in fewer than 5 samples of the batch, or a sample without a batch, is not centred: with 2-4 channels the median is too noisy and centring gives worse calls than none. PROTRIDER's own rank and `*_CENTRED` fold-change columns still refer to the fit.
  - `n_mixmates_also_outlier`: for |z| > 2, the other samples of the batch with |z| > 2 in the same gene and direction; `mixmate_shared`: at least 2 of them. Shared calls are flagged, never removed.
  - `call_stable`: false when the z interval of a call reaches |z| < 2. It needs z intervals in the fit (`PROTEIN_ZSCORE_q025` / `_q975`), which the pinned PROTRIDER image does not write yet; until then the column is absent. PROTRIDER's own `STABLE_CALL` is kept unchanged.
- `<outdir>/sparkprot/<search_id>.protrider_calls_qc.json`: calls before and after centring, samples not centred, share of calls shared with mix-mates.

### Complexes and mitotyping

Written when `--complex_membership` is given. Scores are built from MixFit z by default (`--complex_caller mixfit`; MixFit then runs automatically) or from PROTRIDER z (`--complex_caller protrider`).

- `<outdir>/sparkprot/<search_id>.complex_calls.tsv`: calibrated complex calls, one row per (sample, complex) scored (at least 2 quantified members and at least half of the annotated): mean member z, `complex_z` (standardised per complex across samples; negative = loss), `complex_z_adj` (plex median, sample median and MAD removed), `complex_z_null` (leave-one-sample-out score the null is applied to), `complex_p` (scaled-t tails by member-count stratum), `complex_padj` (BH within the sample), `complex_call` (padj < 0.1 and |complex_z| >= 2), `complex_call_withheld`, `complex_single_member_driven` (without its most extreme member the mean z falls below half of the complex mean), `complex_n_down`, and `call` = `complex_call_rule`, the default: standardised mean z <= -3, at least 3 members, at least one and at least 30 % of members at z <= -2, not single-member driven, not withheld. `complex_z` is standardised with the sample itself, so it cannot exceed (n - 1) / sqrt(n): with 10 or fewer samples, or when about one sample in ten shares a defect, the default rule cannot call it. The QC file then carries a warning; use `complex_call`.
- `<outdir>/sparkprot/<search_id>.complex_calls_qc.json`: samples, complexes, share of cells at p < 0.05, calls, the fitted tails.
- `<outdir>/sparkprot/<search_id>.mitotype_scores.tsv` (with `--gene_to_pathway`): per sample and pathway (at least 3 quantified genes, coverage at least 0.3): mean z, `score_abs` and `score_rel` (centred within the sample; robust z against the cohort, high = loss) and their ranks within the sample.
- `<outdir>/sparkprot/<search_id>.complexes.parquet`: one row per (sample, complex or mito group, score type): member-based complex scores (abundance, co-complex log-ratio, Complexome-style), their null-based p values and the mitotype roll-ups (pathway, L1 / L2 levels). `pqr_outlier` and `complexome_outlier` are true as soon as one pair or member passes its threshold, so by chance alone they are far more often true for large complexes (a ribosome in most samples); use `complex_calls.tsv` for calls.
- `<outdir>/sparkprot/<search_id>.complexes_members.parquet`: the member proteins behind each complex score.
- `<outdir>/sparkprot/<search_id>.mitotypes.tsv`: per-sample pathway mitotypes as their own table (also contained in the complexes parquet).

### Gene-set enrichment

Written when `--gene_sets` is given.

- `<outdir>/sparkprot/<search_id>.ora.tsv`: ORA per sample and direction (down / up): gene set, set size within the tested genes, number of outliers, overlap, expected overlap, fold enrichment, hypergeometric p, Benjamini-Hochberg adjusted p (per sample and direction), overlapping genes.
- `<outdir>/fgsea/<search_id>.gsea.tsv`: preranked GSEA per sample on PROTRIDER z (fgsea): gene set, p, adjusted p, ES, NES, size, leading-edge genes.

### Peptide-level outliers

Written for searches whose sample-sheet rows give a `peptides` file (MaxQuant peptides.txt).

- `<outdir>/sparkprot/<search_id>.peptides.parquet`: gene-unique peptides (key `GENE:SEQUENCE`) x samples; reverse hits and contaminants removed.
- `<outdir>/protrider/<search_id>.peptides.protrider/`: PROTRIDER on that matrix (same settings as the gene fit).
- `<outdir>/sparkprot/<search_id>.peptide_gene_summary.csv`: per (sample, gene) in PROTRIDER summary columns: Simes p over the gene's tested peptides after centring each peptide's z on its TMT-mix median, BY within the sample, z of the best peptide, number of peptides tested, call at padj < 0.1.
- `<search_id>.peptide_detail.parquet` (per peptide: centred z, p, BY padj) and `<search_id>.peptide_calls_qc.json`.

### limma outliers

Written when `--limma_outliers` is given.

- `<outdir>/sparkprot/<search_id>.limma_outlier_summary.csv`: one row per (sample, gene) tested, PROTRIDER summary columns: `PROTEIN_LOG2FC` (the sample's value minus the mean of the other samples of its mix, log2), `PROTEIN_ZSCORE` (that difference over the gene's sd), moderated-t `PROTEIN_PVALUE`, `PROTEIN_PADJ` (Benjamini-Yekutieli within the sample), `PROTEIN_outlier` (padj < 0.1). Bridge replicates are not fitted.
- `<search_id>.limma_outlier_qc.json`: samples, genes tested, covariate, calls.

### MixFit

Written when `--mixfit` is given.

- `<outdir>/sparkprot/<search_id>.mixfit_summary.csv`: one row per (sample, gene) with a z: `sampleID`, `proteinID`, `PROTEIN_LOG2FC` (residual log2 after the gene mean and the mix effect), `PROTEIN_ZSCORE`, `PROTEIN_ZSCORE_CAPPED` (the same with values beyond 6 cut before the components are removed; the complex calls use it, so that one extreme member cannot carry a complex), `PROTEIN_PVALUE`, `PROTEIN_PADJ` (BH within the sample), `PROTEIN_outlier`. Same columns as PROTRIDER's summary, so complexes, ORA and GSEA can read it.
- `<outdir>/sparkprot/<search_id>.mixfit_qc.json`: genes, samples, bridges, mixes, the within-mix correlation of z (MixFit and the plain members mean, with the zero-sum expectation -1/(n-1)), the fitted t null (df, scale), the number of outliers and their median per sample, and `samples_not_testable` (alone in a mix without a bridge).

### Differential expression

Written when `--contrasts` is given.

- `<outdir>/limma/<search_id>.de.tsv`: one row per contrast and protein: log2 fold change, fold change in % (`fc_pct`, change against the reference group), mean log2 intensity, moderated t, p, Benjamini-Hochberg adjusted p (within the contrast), and the number of samples with a value in each group.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
