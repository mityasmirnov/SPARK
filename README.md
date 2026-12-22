# SPARK

**SPARK (Stable Protein Aberration Recognition Kit)** turns proteomics search-engine output into a quality-controlled gene-level protein matrix and finds aberrant proteins in individual samples.

It is a Nextflow pipeline (nf-core template) with a Python library (`sparkprot`). It turns proteomics search-engine output (MaxQuant first; TMT and label-free) into a harmonised, quality-controlled protein matrix. It finds aberrant proteins with [PROTRIDER](https://github.com/mityasmirnov/PROTRIDER) and writes a clinical and a full result table: intensity, molar ppm and copies per cell beside z, p and fold change. It is to proteomics what DROP is to RNA-seq.

![SPARK metro map](docs/images/metro_map.svg)

_Metro map: available steps in colour, planned modules in grey. The overview schema below shows the full design._

> **Status: in development.** v0.2.0 is the current release; the modules after it are on the `dev` branch. Every module has an nf-test.

![SPARK overview](docs/figures/spark_overview.png)

## What it does

Available now (modules with tests):
- reads MaxQuant TMT searches (`proteinGroups.txt`: reporter intensities, MS1 iBAQ) and label-free / DIA reports (Spectronaut, DIA-NN, MaxQuant LFQ) into one common schema, and can merge several searches into one cohort;
- assigns protein groups to genes (lead gene with at least 2 razor + unique peptides);
- records detection x of n per mix and flags aberrant missing values (MNAR);
- checks every proteome (fail / warn labels: proteins, mix correlation, missingness, shifts, outlier burden, sex from chrY proteins);
- reports coverage per plex and how many proteins stay analysable with fewer samples;
- computes molar ppm (iBAQ) and copies per cell (histone proteomic ruler), also on one common scale for all runs (TMT searches);
- calls protein outliers with [PROTRIDER](https://github.com/mityasmirnov/PROTRIDER) (pinned fork; z centred on the TMT mix before calling), and optionally with limma (each sample against the rest, as in our proteomics paper) or MixFit (mix-aware z, made for the complex calls);
- calls peptide-level outliers (optional, with MaxQuant `peptides.txt`: gene-unique peptides, mix-centred, Simes per gene);
- calls protein complexes on MixFit z with a calibrated cohort null, and scores pathway mitotypes (optional, with your membership tables);
- runs gene-set enrichment: ORA of each sample's outliers and preranked GSEA with fgsea (optional, with your GMT);
- runs differential expression between sample groups with limma (optional, with a contrasts sheet);
- can impute the PROTRIDER input (optional, off by default);
- writes a full result table (one row per sample and gene, unmeasured cells included) and a short clinical one;
- writes a [MultiQC](https://multiqc.info) run report with the QC table and software versions.

The modules after v0.2.0 are on the `dev` branch until the next release ([draft notes](docs/release_notes/v0.3.0.md)); [docs/vignette.md](docs/vignette.md) shows how to run them. Still open: call stability needs a PROTRIDER image with z intervals, and default complex and gene-set tables are not shipped (licences).

## Installation

- **Pipeline:** Nextflow ≥ 25.10 and Java ≥ 17, plus Docker, Apptainer or conda. Nextflow fetches the pipeline itself.
- **Containers (pinned):** `ghcr.io/mityasmirnov/sparkprot:0.2.0` (public) and `ghcr.io/mityasmirnov/protrider:1f5ded2`. Their digests are listed in [CHANGELOG.md](CHANGELOG.md).
  The PROTRIDER image is not public yet (it will be once the PROTRIDER fork is released). Until then, use either of these:
  - build it locally once (about 2 GB, CPU torch), then run with `-profile docker` as usual:

    ```bash
    git clone -b v0.2.0 https://github.com/mityasmirnov/SPARK && cd SPARK
    docker build -f docker/protrider.Dockerfile -t ghcr.io/mityasmirnov/protrider:1f5ded2 docker
    ```

  - or run with `-profile conda`: every module, PROTRIDER included, then installs from its `environment.yml` (the public PROTRIDER fork at the pinned commit).
- **Python library only:**

```bash
pip install "spark-proteomics @ git+https://github.com/mityasmirnov/SPARK@v0.2.0"   # Python >= 3.10
sparkprot --help
```

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, see the [nf-core setup page](https://nf-co.re/docs/get_started/environment_setup/overview).

Quick start on the public test data (147 TMT 10-plex samples; about 10 minutes, about 24 GB memory for PROTRIDER):

```bash
nextflow run mityasmirnov/spark -r v0.2.0 -profile test,docker --outdir results
```

Expected output: `results/sparkprot/paper.matrix.parquet` (9,855 genes x 147 samples), `paper.detection.parquet`, `paper.mnar.parquet`, `paper.ppm.parquet`, `results/protrider/paper.protrider/protrider_summary.csv`, and `results/multiqc/multiqc_report.html`.

Your own data:

```bash
nextflow run mityasmirnov/spark -r v0.2.0 -profile docker --input samplesheet.csv --outdir results
```

Python API, one stage at a time:

```python
import pandas as pd
from sparkprot.io_maxquant import read_protein_groups
from sparkprot.schema import validate_samples
from sparkprot.rules import gene_matrix

sheet = validate_samples(pd.read_csv("samplesheet.csv", dtype=str))
search = read_protein_groups("proteinGroups.txt.gz", sheet, "paper")
matrix = gene_matrix(search)          # genes x samples
```

The same stages are available as CLI subcommands: `sparkprot read | matrix | detection | mnar | absq | idmap`.

> [!WARNING]
> Give pipeline parameters on the command line or with `-params-file`. Custom config files (`-c`) can set anything **except parameters**.

## Inputs and outputs

- **Input:** a sample sheet with one row per quantified sample (a TMT channel or a label-free run). Columns: `sample_id`, `search_id`, `search` (path to `proteinGroups.txt[.gz]`, or a Spectronaut / DIA-NN / MaxQuant LFQ report), `run_label`, `channel`; optional `mix`, `plex`, `batch_run`, `family`, `is_bridge`, `exclude`, `is_pool`, `condition`, `sex`, `peptides` (path to the search's `peptides.txt`), `search_format`. Details: [docs/usage.md](docs/usage.md).
- **Outputs:** one set of files per search under `<outdir>/sparkprot/` and `<outdir>/protrider/`, plus the MultiQC report. Column dictionaries: [docs/output.md](docs/output.md). A walk-through on the public test data: [docs/vignette.md](docs/vignette.md).

## Data sources

| source | version / date | licence | what SPARK redistributes | link | citation |
|---|---|---|---|---|---|
| Proteomics-paper MaxQuant search, 147 fibroblast proteomes (test data) | 2026-12-09 export | redistributed with the data owner's permission | derived: pseudonymised `proteinGroups.txt` (sample names are study pseudonyms; no clinical data) in `tests/data/`, plus the full file and `peptides.txt` as a release asset | [tests/data/paper_tmt10](tests/data/paper_tmt10) | this repository |
| Earlier proteomics-paper protein intensities | Zenodo record 4501904 | CC BY 4.0 | none (cited, downloaded on demand) | [doi:10.5281/zenodo.4501904](https://doi.org/10.5281/zenodo.4501904) | Zenodo record |
| Ensembl gene / transcript / protein ↔ UniProt map and GTF | release 115 (default, configurable) | Ensembl: no restrictions on use | none (downloaded by `sparkprot idmap`) | [ensembl.org](https://www.ensembl.org/info/about/legal/disclaimer.html) | Ensembl |
| UniProt accessions (through the Ensembl map) | with the Ensembl release | CC BY 4.0 | none | [uniprot.org](https://www.uniprot.org/help/license) | UniProt Consortium |
| HGNC symbols | download date in the id-map manifest | HGNC data are freely available ([HGNC terms](https://www.genenames.org/about/)) | none | [genenames.org](https://www.genenames.org) | HGNC |

## Benchmarks

Aggregation level (10-plex TMT fibroblast cohort of the proteomics paper, summarised results only): keying the matrix by gene, transcript, protein or protein group finds the causal protein of solved cases equally often; UniProt accessions lose 4 of 60 quantified causal genes. Gene is therefore the default. Figure, setup and numbers: [docs/benchmarks](docs/benchmarks/README.md). [docs/vignette.md](docs/vignette.md) shows what each step gives on the public test data.

## Citation

If you use SPARK, please cite the software and the tools it runs. SPARK is not yet published in a journal; a Zenodo DOI will be added with the first complete release.

> Smirnov D. SPARK: Stable Protein Aberration Recognition Kit (version 0.2.0) [software]. 2026. https://github.com/mityasmirnov/SPARK

```bibtex
@software{smirnov_spark_2026,
  author  = {Smirnov, Dmitrii},
  title   = {{SPARK}: Stable Protein Aberration Recognition Kit},
  version = {0.2.0},
  year    = {2026},
  url     = {https://github.com/mityasmirnov/SPARK},
  note    = {Software}
}
```

GitHub's "Cite this repository" button gives the same entry from [CITATION.cff](CITATION.cff).

**References.** Every tool, method and dataset used is listed with its DOI in [CITATIONS.md](CITATIONS.md): MaxQuant, iBAQ, the proteomic ruler, PROTRIDER, MultiQC, Nextflow, nf-core and the container / packaging tools.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE):

> Ewels P, Peltzer A, Fillinger S, Patel H, Alneberg J, Wilm A, Garcia MU, Di Tommaso P, Nahnsen S. The nf-core framework for community-curated bioinformatics pipelines. _Nat Biotechnol._ 2020. doi: [10.1038/s41587-020-0439-x](https://doi.org/10.1038/s41587-020-0439-x).

## Licence

MIT, see [LICENSE](LICENSE).

## Contributing and contact

Issues and pull requests are welcome on GitHub; see [docs/CONTRIBUTING.md](docs/CONTRIBUTING.md). Run `ci/run_local_ci.sh` before opening a pull request.

## Why the name

A SPARK is what you look for in a dim proteome: the one protein that is suddenly missing or lit up.

---

Dmitrii Smirnov
