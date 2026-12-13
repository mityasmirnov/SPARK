# mityasmirnov/spark: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.1.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Initial release of mityasmirnov/spark, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- `sparkprot` Python library and CLI (`read`, `matrix`, `detection`, `mnar`, `absq`, `idmap`).
- Local modules `SPARKPROT_READ`, `SPARKPROT_MATRIX`, `SPARKPROT_DETECTION`, `SPARKPROT_MNAR`, `SPARKPROT_ABSQ` with nf-test (real + stub).
- Sample sheet schema (one row per quantified sample), test profile on public pseudonymised TMT 10-plex data, Dockerfile, metro map, local CI script (`ci/run_local_ci.sh`).

### `Fixed`

### `Dependencies`

### `Deprecated`
