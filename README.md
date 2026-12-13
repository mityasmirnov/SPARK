# mityasmirnov/spark

**SPARK, the Stable Protein Aberration Recognition Kit**, is a Nextflow pipeline (nf-core template) with a Python library (`sparkprot`). It turns proteomics search-engine output (MaxQuant first; TMT and label-free) into a harmonised, quality-controlled protein matrix. It finds aberrant proteins with [PROTRIDER](https://github.com/mityasmirnov/PROTRIDER) and writes a clinical and a full result table: intensity, molar ppm and copies per cell beside z, p and fold change. It is to proteomics what DROP is to RNA-seq.

![SPARK metro map](docs/images/metro_map.svg)

> **Status: in development.** Read, gene matrix, detection, missing values and molar ppm run as Nextflow modules (tested with nf-test). PROTRIDER, QC and the result tables are being added; see [docs/NFCORE_AUDIT.md](docs/NFCORE_AUDIT.md) and [docs/DESIGN.md](docs/DESIGN.md).

![SPARK overview](docs/figures/spark_overview.png)

## Pipeline steps

1. Read the search output: MaxQuant `proteinGroups.txt` / `peptides.txt` into one common schema.
2. Harmonise ids: an id-type detector, and a versioned map of Ensembl gene / transcript / protein, UniProt and HGNC.
3. Assign protein groups to genes (lead gene with at least 2 razor + unique peptides; other rules optional).
4. QC the search, the samples (incl. sex from the proteome), the proteins and the missingness; record detection x of n and missing-value flags.
5. Compute absolute units: molar ppm (iBAQ) and copies per cell (histone proteomic ruler), raw and normalised.
6. Call outliers with PROTRIDER (pinned fork). Optional callers: MixFit, limma, OmicsGMF, peptide outliers.
7. Write the tables (clinical and full) and a [MultiQC](http://multiqc.info/) report.

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, see the [nf-core setup page](https://nf-co.re/docs/get_started/environment_setup/overview). Test your setup with `-profile test` before running on real data.

Prepare a sample sheet with one row per quantified sample (a TMT channel or a label-free run). The full column list is in [docs/usage.md](docs/usage.md).

```bash
nextflow run mityasmirnov/spark \
   -profile <docker/apptainer/conda> \
   --input samplesheet.csv \
   --outdir <OUTDIR>
```

> [!WARNING]
> Give pipeline parameters on the command line or with `-params-file`. Custom config files (`-c`) can set anything **except parameters**; see the [nf-core docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## Python library

```bash
pip install -e .        # Python >= 3.10
python -m pytest -q     # synthetic data only
```

The test data are the pseudonymised proteomics-paper MaxQuant output in `tests/data/` plus a release asset; `python tests/fetch_testdata.py` downloads it.

## Credits

mityasmirnov/spark was written by Dmitrii Smirnov.

## Citations

An extensive list of references for the tools used by the pipeline is in [`CITATIONS.md`](CITATIONS.md).

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).

## License

MIT.
