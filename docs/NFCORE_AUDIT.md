# SPARK against the nf-core guidelines: audit and gap list (2026-12-13)

Owner request: SPARK must be built the proper nf-core way. Sources, read 2026-12-13:
- the nf-core pipeline specification overview and requirements (Docker), the module and subworkflow general specifications;
- the `nf-core pipelines create` and `nf-core pipelines lint` CLI pages, the testing overview, the workflow-schematics (metro map) page;
- the nf-schema plugin documentation.

Not read in full: the template file-structure page, the Seqera-containers page, and the MultiQC custom-content page. Points that rest on them are marked *(to verify)*.

**Scope.** SPARK is an nf-core-*style* pipeline outside the nf-core organisation, so the official-only items do not apply: nf-core GitHub org, community ownership, nf-core branding, Zenodo DOI, AWS full-size CI, CI badges. Everything else is treated as required.

## 1. Where SPARK stands today

SPARK is currently a **Python library** with tests, design docs and house-style schemas. The Nextflow pipeline has not been started yet.

| area | nf-core expectation | SPARK today | gap |
|---|---|---|---|
| template | created with `nf-core pipelines create`; initial template commit kept untouched; `TEMPLATE` branch for `nf-core pipelines sync`; `master` / `dev` branches; semantic version tags | no template; single `main` branch; no tags | **missing** |
| language | Nextflow DSL2 (strict syntax), `main.nf`, `workflows/spark.nf`, `subworkflows/local`, `modules/local`, `modules.json` | none | **missing** |
| parameters | `nextflow_schema.json`, nf-schema plugin (`nf-schema@2.7.2`, Nextflow ≥ 25.10, Java ≥ 17), `validateParameters()`, `paramsSummaryLog`, help | none (design lists `spark.yaml` options) | **missing** |
| sample sheet | `assets/schema_input.json`, `samplesheetToList(params.input, …)`; CSV / TSV / JSON / YAML | `sparkprot.schema.validate_samples` (Python) | **partial**: rule exists in Python, no JSON schema |
| profiles | `test`, `test_full`, `conda`, `docker`, `singularity` / `apptainer`; `conf/base.config` labels (`process_low` / `medium` / `high`), `conf/modules.config` with `ext.args` / `ext.prefix` | none (design lists memory labels) | **missing** |
| software | every process runs in a pinned container (no `latest`); conda env per module (`environment.yml`); Bioconda / conda-forge preferred, custom images only if conda cannot package it | `pyproject.toml` only; PROTRIDER as a pinned git dependency | **missing**: no image, no per-module env |
| modules | one tool / subcommand per module; `tuple val(meta), path(...)`, only `meta.id` (+ standard keys); `task.ext.args`; versions via the `versions` topic (`tuple val(task.process), val('tool'), eval(...)`); `stub:` block; no `when:`; scripts > ~20 lines in `templates/` | none | **missing** |
| nf-core modules reused | reuse where one exists: MultiQC (`nf-core/multiqc`) at least. No nf-core module covers MaxQuant post-processing, PROTRIDER, the proteomic ruler or our QC, so those are **local modules** | n/a | to do |
| subworkflows | ≥ 2 modules each, emit `versions`; e.g. ingest, QC, callers, tables | none | **missing** |
| tests | nf-test: `main.nf.test` + `.nf.test.snap` per module / subworkflow, a pipeline-level test on the `test` profile; minimal test data | pytest on synthetic data (12 tests) + pseudonymised test data (repo + release asset) | **partial**: library tests exist, no nf-test |
| lint | `nf-core pipelines lint` passes with no failures; skips only in `.nf-core.yml` with a reason | not run | **missing** |
| CI | nf-core requires CI; GitHub Actions are disabled for our repos (owner rule), so the equivalent is a local script: lint, nf-test, `-profile test,docker` and `-profile test,conda`, run before every release tag | pytest run by hand | **missing** (local equivalent) |
| MultiQC | template MultiQC step with software versions and methods text (`assets/methods_description_template.yml`); our QC as MultiQC custom content (`*_mqc.tsv` / `*_mqc.json` / `*_mqc.png`) *(to verify)* | none (design: one-page HTML report) | **missing**: switch the planned HTML report to MultiQC custom content |
| docs | `docs/usage.md`, `docs/output.md`, `docs/README.md`, `CITATIONS.md`, `CHANGELOG.md` (keepachangelog), `CONTRIBUTING.md`, `ro-crate-metadata.json` | `README.md`, `docs/DESIGN.md`, benchmarks | **missing** |
| licence | MIT | MIT | **met** |
| naming | lowercase, hyphens (pipeline `spark`) | repo `SPARK`, package `sparkprot` | **partial**: the pipeline name is `spark` in `manifest`; the repo name may stay |
| metro map | `manifest.diagram = 'docs/images/metro_map.svg'` (relative); source `assets/metro_map.mmd` rendered with `nf-metro` (≥ 2.0.0); SVG preferred; lint warns if unset | house-style overview schema (not a metro map) | **missing**: add the metro map; keep our schemas in docs |
| public-repo hygiene | no ids, patient data, internal paths, secrets | grep gate before every push | **met** |

**Already met or reusable:**
- MIT licence;
- a tested Python library: reader, gene rules, id map / harmonisation, detection, MNAR, absolute quantification, detectability;
- a written design with the process graph and memory labels;
- pseudonymised real test data plus synthetic fixtures;
- house-style schemas;
- the public-repo grep gate.

## 2. Target layout (nf-core template + our library)

```
main.nf  nextflow.config  nextflow_schema.json  modules.json  .nf-core.yml  ro-crate-metadata.json
workflows/spark.nf
subworkflows/local/{ingest, harmonise, qc, absolute, callers, tables}/main.nf
subworkflows/nf-core/utils_*            (template utilities)
modules/local/<tool>/<subcommand>/{main.nf, environment.yml, meta.yml, tests/main.nf.test(.snap)}
modules/nf-core/multiqc/
conf/{base, modules, test, test_full}.config
assets/{schema_input.json, metro_map.mmd, multiqc_config.yml, methods_description_template.yml}
docs/{usage.md, output.md, README.md, images/metro_map.svg, DESIGN.md, NFCORE_AUDIT.md, figures/, benchmarks/}
python/ (or src/) sparkprot + pyproject.toml   (the library; installed into the SPARK container / conda env)
tests/  (pytest for the library; nf-test lives next to each component and in tests/ for the pipeline)
```

Notes on the layout:
- **Local modules** call the `sparkprot` CLI, one subcommand per module (e.g. `SPARKPROT_READ`, `SPARKPROT_RULES`, `SPARKPROT_IDMAP`, `SPARKPROT_QC_SAMPLE`, `SPARKPROT_ABSQ`, `SPARKPROT_JOIN`).
- **PROTRIDER** is a local module (`PROTRIDER_FIT`) with its own pinned container.
- **MultiQC** is the nf-core module, fed by `*_mqc.*` custom content from the QC modules.
- **Software:**
  - one Docker / Apptainer image per tool family, pinned by version tag and digest. `sparkprot` gets its own image; PROTRIDER gets its own, from the fork commit.
  - each module also gets an `environment.yml` for `-profile conda`.
  - Seqera Containers (wave) are an option for building these images from the conda env files *(to verify)*.

## 3. Gap list with effort

| # | work | effort |
|---|---|---|
| 1 | Toolchain on the build host: Nextflow ≥ 25.10, nf-core tools, nf-test, nf-metro in a conda env (the build host already has conda, Docker and Apptainer) | 0.5 day |
| 2 | `nf-core pipelines create` (name `spark`, MIT, skip: nf-core branding, igenomes, fastqc, GitHub CI / AWS, email); keep the template commit; move the library into the tree; `master` / `dev` / `TEMPLATE` branches | 0.5 day |
| 3 | `nextflow_schema.json` (all options of DESIGN §2.1: acquisition, reference design, batch correction, id level, fits) + `assets/schema_input.json` (the `samples` table), mirroring `sparkprot.schema` | 1 day |
| 4 | `sparkprot` CLI (one subcommand per stage) + container image + conda env | 1 day |
| 5 | Local modules for the existing library stages (read, idmap, harmonise, rules, detection, absence, absq, qc, join, tables) with stub blocks, versions topic, `ext.args`; subworkflows; PROTRIDER module | 3–4 days |
| 6 | nf-test per module / subworkflow + pipeline test on the `test` profile (synthetic fixtures; `test_full` on the pseudonymised release asset) | 2 days |
| 7 | MultiQC with custom content for the QC block (sample QC, sex, detection curve, mix-mate share, absolute-unit checks) + methods description | 1–2 days |
| 8 | `docs/usage.md`, `docs/output.md`, `CITATIONS.md` (PROTRIDER, MaxQuant, iBAQ, proteomic ruler, MultiQC, Nextflow, nf-core), `CHANGELOG.md` | 1 day |
| 9 | Metro map (`assets/metro_map.mmd` → `docs/images/metro_map.svg` via nf-metro, house colours: protein red-orange main line, model indigo for callers, grey side lines) + `manifest.diagram` | 0.5 day |
| 10 | `nf-core pipelines lint` clean (skips documented in `.nf-core.yml`), local CI script (`ci/run_local_ci.sh`: lint, pytest, nf-test, `-profile test,docker` and `test,apptainer`), first release tag `v0.1.0` | 1 day |

Total: about 2–2.5 weeks of agent work. Items 1–4 come first, because every later module is written in the template's layout.

## 4. Recommendation

**Restructure now, before QC block 2.** No Nextflow code exists yet, so moving onto the template costs nothing to undo. Every module written later (the QC block, callers, complexes) is then written once, in nf-core form, with its nf-test. The Python library carries over unchanged.

## 5. Shared conventions (SPARK and SPIRIT)

The conventions that SPIRIT (the identity pipeline) should share are collected in the cowrd repo's pipeline docs (`docs/pipelines/NFCORE_CONVENTIONS.md` in cowrd), so both pipelines follow one standard:
- template version;
- skips;
- container policy;
- house metro-map colours;
- MultiQC custom-content naming;
- the local-CI script;
- the public-repo gate.
