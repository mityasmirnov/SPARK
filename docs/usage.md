# mityasmirnov/spark: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

SPARK reads proteomics search-engine output (MaxQuant `proteinGroups.txt` for now), builds a gene-level protein matrix and computes detection, aberrant missing values and molar ppm per sample. PROTRIDER outlier calling, QC and the result tables follow.

## Samplesheet input

Give a sample sheet (CSV or TSV) with one row per quantified sample: a TMT reporter channel or a label-free run.

```bash
--input '[path to samplesheet file]'
```

| column      | required | meaning |
| ----------- | -------- | ------- |
| `sample_id` | yes | unique sample name, no spaces |
| `search_id` | yes | name of the search the sample was quantified in; rows of one search share it |
| `search`    | yes | path or URL of that search's `proteinGroups.txt` (`.txt.gz` allowed) |
| `run_label` | no | MaxQuant experiment name as it appears in the reporter column (`Reporter intensity corrected <channel> <run_label>`); empty for a search with one unnamed experiment |
| `channel`   | yes | reporter channel number |
| `mix`       | no  | TMT mix (used for detection x of n and for the mix-mate rule of missing values) |
| `plex`      | no  | TMT plex (10, 11, 16, 18) |
| `batch_run` | no  | fractionation batch |
| `family`    | no  | family id; the sample's own family is left out of its mix-mates and cohort |
| `is_bridge` | no  | `true` for bridge / reference channels (the same sample in every mix) |
| `exclude`   | no  | `true` to leave a sample out of the whole analysis |

Outlier calling uses PROTRIDER with the settings in `--protrider_config` (YAML; default `assets/protrider_config.yml`, PROTRIDER's defaults on CPU). Input, output and the gene id column are set by the pipeline. PROTRIDER needs memory: about 24 GB for 147 samples x 10,000 proteins.

TMT searches must be run against a FASTA with GENCODE headers (`ENSP...|ENST...|ENSG...`): the gene is read from them. Searches against a UniProt FASTA stop with a message. Every sample of the sheet must be found in its search file; the run stops and names the samples that are not. Molar ppm needs MaxQuant's `iBAQ peptides` column (iBAQ switched on in the search); without it ppm stays empty and copies per cell are still computed.

Label-free and DIA searches run through the same pipeline: set `search_format` to `spectronaut`, `diann` or `maxquant_lfq`, point `search` at the report, give each run's name in the report as `run_label` and `0` as `channel`, and use `mix` for the measurement batch. Groups are filtered (contaminants, reverse, only-by-site, protein q-value above 0.01; counts recorded) and summed by lead gene symbol, so gene keys are HGNC symbols: give membership tables and gene sets with symbols. Molar ppm and copies per cell need TMT reporter and iBAQ columns and are left empty for these searches.

External label-free or DIA reports (Spectronaut, DIA-NN, MaxQuant LFQ) are checked with the library CLI until they have a pipeline path: `sparkprot qc-external --report REPORT --format spectronaut|diann|maxquant_lfq [--runs runs.csv] --out qc.json --runs-out runs.tsv`. It reports runs, samples, protein groups, detection per run, missing share, whether the export was imputed (no missing values: do not use missing-value flags on it), the technical-replicate CV, and, with a run sheet (`run`, `sample`), whether replicate runs find each other by profile correlation (AUC, best-match share). One report is one batch; reports are never combined.

Batch correction is set with `--batch_correction`; the batch is the sample-sheet column `--batch_column` (default `mix`). `mix_median_z` (default) leaves the PROTRIDER input unchanged and centres the fitted z on the gene's batch median, then recomputes p, adjusted p and the calls. `bridge_rowshift` corrects the input instead: per batch and protein it subtracts the batch's bridge-channel mean minus the grand bridge mean on log2 values (needs `is_bridge`). `pooled_reference` does the same with `is_pool` channels. `none` keeps the calls of the fit. Input correction runs before the optional imputation. Reference channels (`is_bridge`, `is_pool`) are one sample measured many times: a fit that holds all of them learns that sample as normal, so PROTRIDER gets only the best covered one (`ext.args = '--references-per-fit N'` of `SPARKPROT_BATCH` changes the number). Without batch labels nothing is centred.

`outlier_threshold`, `pval_adj` and `pval_sided` of the config also apply to the recomputed calls; `call_level` in the result tables stays at adjusted p < 0.1. The default `--protrider_config` uses a Gaussian null (`pval_dist: 'gaussian'`). With a Student-t null the centred p-values use each protein's own degrees of freedom.

A cohort measured in several searches (e.g. one MaxQuant search per TMT batch series) is analysed as one with `--merge_searches`: list every sample once, with the search its values come from, and give every mix its own label (the run stops when two mixes share one). All searches must have the same gene key, so TMT and label-free searches cannot be merged; every step after the gene matrix runs once on the cohort (outputs named `cohort.*`), including one peptide fit when the searches give `peptides`. Without it each search is analysed on its own (right for different tissues or external reports).

Proteome QC always runs. Add a `sex` column (male / female) to the sample sheet to check the recorded sex against the sex predicted from chrY proteins.

MixFit runs with `--mixfit`, and always when complexes are scored: its z is the input of the complex calls. Its gene-level calls are conservative (one heavy-tailed null for all samples); use PROTRIDER or limma to look for single proteins. It needs the sample-sheet `mix` column; bridge replicates (`is_bridge`) anchor the mix effect when present. Each sample's z is its residual after the gene mean and an estimated mix effect (the BLUP of the median of the other samples of the mix and the mix's bridge replicates), divided by the gene's robust sd; 100 cross-fitted principal components are then removed (whole mixes form the folds). p-values come from a Student t fitted to all z of the run; outliers have BH-adjusted p < 0.1 within the sample. Proteins detected in fewer than 70 % of the samples are left out (`--min-detected`). Change these with `ext.args` (`--mode`, `--pca-k`, `--padj`, `--min-detected`). A sample that is alone in its mix is corrected with the mix's bridge; without a bridge it cannot be corrected and gets no z (`samples_not_testable` in the QC file). Bridges are used only when at least 5 mixes have one. Without bridges, part of the within-mix zero-sum stays (the QC file reports the within-mix correlation).

Complex scores and mitotyping run after PROTRIDER when `--complex_membership` is given (a table with `geneID`, `COMPLEX` and optionally `N_subunits`, the annotated size when not every subunit could be listed; e.g. built from CORUM), optionally with `--mito_groups` (same format, e.g. MitoCarta) and `--gene_to_pathway` (`Gene`, `Pathway`). The gene key must match the protein matrix (unversioned Ensembl gene id). SPARK does not ship these reference tables; check their licences.

Differential expression runs when `--contrasts` is given: a CSV with `contrast_id`, `variable` (a sample-sheet column, e.g. `condition`), `reference`, `target` and optional `covariates` (sample-sheet columns separated by `;`, e.g. `batch_run`). Sample loading is removed first (each sample's median over the proteins measured in every sample). Each contrast is fitted with limma (log2 intensity ~ group + covariates, empirical Bayes, Benjamini-Hochberg); a protein is tested when it is quantified in at least 3 samples of each group; a contrast without such a protein is skipped. Add the grouping and covariate columns to the sample sheet.

Gene-set enrichment runs when `--gene_sets` is given (a GMT file with the same gene key as the protein matrix): ORA of each sample's outliers (down and up separately; the universe is the genes tested in that sample, never the genome) and preranked GSEA (fgsea) on each sample's PROTRIDER z. SPARK does not ship gene sets; check their licences (e.g. MSigDB).

An [example sample sheet](../assets/samplesheet.csv) is provided with the pipeline. The test profile uses a public, pseudonymised 147-sample TMT 10-plex search ([tests/data/paper_tmt10](../tests/data/paper_tmt10)).

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run mityasmirnov/spark --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run mityasmirnov/spark -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull mityasmirnov/spark
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [mityasmirnov/spark releases page](https://github.com/mityasmirnov/spark/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
