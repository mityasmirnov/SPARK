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
- [Absolute units](#absolute-units): molar ppm (iBAQ)
- [PROTRIDER](#protrider): protein outlier calls
- [MixFit](#mixfit): second outlier caller (optional)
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

### Absolute units

- `<search_id>.ppm.parquet`: molar ppm, genes x samples: 1e6 x (intensity / iBAQ peptides) / sum over genes. Copies per cell (histone proteomic ruler) need the id map and follow.

### PROTRIDER

- `<outdir>/protrider/<search_id>.protrider/`: the PROTRIDER output directory. Key file: `protrider_summary.csv`, one row per (sample, protein) with the observed and expected log intensity (natural log), z score, p value, Benjamini-Yekutieli adjusted p value, fold change and the outlier call; plus the run's `config.yaml`, fit parameters and training losses. The settings come from `--protrider_config`.

### Complexes and mitotyping

Written when `--complex_membership` is given.

- `<outdir>/sparkprot/<search_id>.complexes.parquet`: one row per (sample, complex or mito group, score type): member-based complex scores (abundance, co-complex log-ratio, Complexome-style), their null-based p values and the mitotype roll-ups (pathway, L1 / L2 levels).
- `<outdir>/sparkprot/<search_id>.complexes_members.parquet`: the member proteins behind each complex score.

### Gene-set enrichment

Written when `--gene_sets` is given.

- `<outdir>/sparkprot/<search_id>.ora.tsv`: ORA per sample and direction (down / up): gene set, set size within the tested genes, number of outliers, overlap, expected overlap, fold enrichment, hypergeometric p, Benjamini-Hochberg adjusted p (per sample and direction), overlapping genes.
- `<outdir>/fgsea/<search_id>.gsea.tsv`: preranked GSEA per sample on PROTRIDER z (fgsea): gene set, p, adjusted p, ES, NES, size, leading-edge genes.

### MixFit

Written when `--mixfit` is given.

- `<outdir>/sparkprot/<search_id>.mixfit_summary.csv`: one row per (sample, gene) with a z: `sampleID`, `proteinID`, `PROTEIN_LOG2FC` (residual log2 after the gene mean and the mix effect), `PROTEIN_ZSCORE`, `PROTEIN_PVALUE`, `PROTEIN_PADJ` (BH within the sample), `PROTEIN_outlier`. Same columns as PROTRIDER's summary, so complexes, ORA and GSEA can read it.
- `<outdir>/sparkprot/<search_id>.mixfit_qc.json`: genes, samples, bridges, mixes, the within-mix correlation of z (MixFit and the plain members mean, with the zero-sum expectation -1/(n-1)), the fitted t null (df, scale) and the number of outliers.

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
