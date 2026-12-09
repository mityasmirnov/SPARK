# SPARK design (draft 1, 2026-12-09)

**SPARK = Stable / Statistical Protein Aberration Recognition Kit.** It turns search-engine output (MaxQuant first) into a clean, harmonised, QC'd protein matrix, hands that matrix to PROTRIDER, and joins PROTRIDER's per-cell output with everything PROTRIDER does not know about. The result is two tables: a short **clinical** table and a **full** table.

It has three parts. A Python library does the work. A Nextflow pipeline wraps it. A vignette shows the steps end to end.

![SPARK overview](figures/spark_overview.png)

*Fig. 1. One main path, in red-orange: search output → common schema → gene rule → QC, detection and absolute scales → PROTRIDER (our fork, run as a step) → layer-B join → clinical and full tables. Generator: `docs/figures/make_schemas.py`.*

## 1. Scope

**In SPARK.** SPARK takes the processing side away from PROTRIDER and from the ad-hoc cowrd scripts:
- readers and adapters for search engines;
- id harmonisation;
- the gene-assignment rules;
- plex, mix and bridge handling;
- detection counts and MNAR;
- absolute quantification;
- sample and protein QC;
- peptide concordance;
- the rare-variant hook;
- the input hash;
- gene-set-restricted padj;
- the PROTRIDER input export;
- the layer-B join.

**Not in SPARK:**
- The outlier model itself. That is PROTRIDER (fork `mityasmirnov/PROTRIDER`, which owns layer A: fit, statistics, CIs, ranks, detection inside the fit).
- RNA, DNA and HPO integration. That belongs to omicsDiagnostics, which sources DROP, SPARK, fastHPO and Exomiser.
- Paper figures.
- Any cohort configuration: paths, search list, annotation. That stays in the private cowrd repo (`configs/spark/`).

**Public-repo rules.** The repo holds no sample, person or proteome ids, no patient-level data, no server paths or hostnames, and no credentials. Tests use synthetic data, plus one small public PRIDE TMT MaxQuant dataset (to be chosen). Every push is grepped for id patterns, paths and secrets first.

## 2. Common data schema (define first; every engine adapter writes it)

The schema has four tidy tables. Parquet is used on disk and pandas in memory. Column names are lower_snake. The source engine's names are kept in a `*.columns.json` dictionary next to each file, so no column is ever renamed silently.

### 2.1 `samples` (sample sheet; the user writes it, SPARK validates it)
| column | type | meaning |
|---|---|---|
| sample_id | str | the user's id for one quantified sample (a TMT channel, or a DIA / LFQ run) |
| search_id | str | optional: pins the sample to one search; otherwise the first search (in the configured order) that carries its column wins, as in the cowrd builder |
| run_label | str | the engine's own column suffix (MaxQuant "experiment", DIA-NN run name) |
| mix | str | TMT mix (= one MaxQuant experiment = one multiplexed set); for label-free = run |
| channel | str | reporter channel index (1..n) as in the engine column |
| tmt_label | str | e.g. 127N; `label_type` N / C is derived from it |
| plex | int | 10 / 11 / 16 / 18 …; empty for label-free |
| batch_run | str | HPLC fractionation batch (optional) |
| is_bridge | bool | reference / bridge channel of the mix |
| exclude | bool + reason | failed or removed samples (kept in the sheet, never silently dropped) |

### 2.2 `groups` (one row per protein group and search)
| column | meaning |
|---|---|
| search_id, group_id | key (group_id = engine id, e.g. MaxQuant `id`) |
| protein_ids, majority_protein_ids, lead_protein | as the engine gives them; lead = first non-contaminant member |
| n_peptides, n_unique_peptides, n_razor_unique_peptides | |
| sequence_coverage_pct, ms2_count, mol_weight_kda, q_value, score | |
| ibaq_peptides | theoretical peptide count (for iBAQ and ppm) |
| is_contaminant, is_reverse, only_by_site | flags (kept, filtered later by rule) |
| member_genes | parsed member list: (protein, transcript, gene, n_razor_unique, n_unique), from the FASTA header or the id map |

### 2.3 `quant` (long, group × sample)
| column | meaning |
|---|---|
| search_id, group_id, sample_id | key |
| reporter_intensity | corrected reporter intensity (TMT); 0 → missing |
| ms1_intensity, ms1_ibaq | per mix (TMT) or per run (label-free); repeated on every channel of the mix |

### 2.4 `peptides` (optional, long)
| column | meaning |
|---|---|
| search_id, sequence, sample_id | key |
| proteins, razor_protein, genes, razor_gene, unique_to_gene | mapping |
| reporter_intensity | value per sample |
| missed_cleavages | count |

**Gene level** is what the rules produce from these tables:
- `matrix`: gene × sample intensity, the PROTRIDER input; missing = not detected; gene keys = unversioned Ensembl gene id;
- `gene_meta`: per gene and search, the group(s) it came from, `isoform_ambiguous`, `gene_assignment_rule`.

**Engine adapters.** Each one is a single function `read_<engine>(path, samples) -> Tables`:

| engine | TMT reporter | MS1 / iBAQ | peptides | status |
|---|---|---|---|---|
| MaxQuant (proteinGroups.txt, peptides.txt, summary.txt) | yes | iBAQ per experiment | yes | phase 1 (ported) |
| FragPipe / Philosopher (TMT-Integrator tables, combined_protein.tsv) | yes | MaxLFQ / spectral counts | yes | phase 2 |
| DIA-NN (report.parquet / pg_matrix) | no (label-free runs) | yes (MaxLFQ) | precursors | phase 2 |
| Spectronaut, Proteome Discoverer | export tables | yes | yes | phase 3, on request |

Fields an engine does not give stay empty and are listed in the run's QC summary. Fields are never invented.

## 3. Library modules (package `sparkprot`; name open, §8)

Few files, one job each. Every module docstring cites the cowrd source it was ported from.

| module | what it does | ported from (cowrd) |
|---|---|---|
| `schema.py` | the four tables, dtypes, `validate()`; column dictionaries | new (contract from OUTPUT_SPEC §2 and SPARK_HANDOFF) |
| `io_maxquant.py` | proteinGroups / peptides / summary → schema; channel ↔ sample via the sheet; FASTA-header parsing (ENSP\|ENST\|ENSG\|…) | `Scripts/proteomics/build_protein_matrices.py` (parse_tokens, filters), `build_peptide_matrices.py`, `maxquant_qc.py` |
| `io_fragpipe.py`, `io_diann.py` | adapters, phase 2 | new |
| `ids.py` | UniProt / Ensembl → gene: HGNC id, symbol, Ensembl gene; protein group → gene rule; isoform-ambiguity flag; GRCh37 / GRCh38 key maps from public HGNC and Ensembl tables | `build_protein_matrices.py` (Ensembl from FASTA headers, PAR_Y), cowrd gene-key convention |
| `rules.py` | gene-assignment rules: legacy all genes, majority ids, lead gene, split by unique peptides, **lead gene with ≥ 2 razor + unique peptides and not "only by site" (default)**, single-gene groups; group-level keys; first search wins per sample | `build_protein_matrices.py` `build_one`; rule choice from `docs/pipelines/protein/PROTEOMICS_CALLER_ROBUSTNESS_2026-10-21.md` (better under all nine callers) |
| `detection.py` | detected x of n per sample's mix, plex and cohort; detection tiers 30 / 50 / 70 % (all tiers passed, not one flag) | `clin_prot_rule_fit.py` detection share, OUTPUT_SPEC §2.6 |
| `normalise.py` | bridge ratio (value vs the mix's bridge channel); mix-median centring; row-wise reference shift (per mix: mean of the mix's reference samples minus the grand reference mean); one-bridge-per-fit selection helper | `bridge_audit.py` (rowshift re-implementation), `clin_prot_rule_fit.py` (bridge rotation `CLIN_BRIDGE_ONE`), the anchored-input fit (ANCHOR_NOISE_COMPLEX_2026-10-22) |
| `mnar.py` | MNAR class + readable reason. Rule: not detected while ≥ half of ≥ 3 mix-mates detect it, or detected ≥ 8-fold below the cohort median; otherwise detection-limit / batch-floor / few-mates / never-seen. Example reason: "absent only here; detected in 9 of 10 mix-mates and 96 % of the cohort" | `mnar_rules_v2.py` (R1, R4), `mnar_v13.py` (classes), adopted rule of 2026-10-28 (ledger) |
| `absq.py` | `molar_ppm` (iBAQ share); `copies_per_cell` (proteomic ruler, histone sum at group level); `ms1_split` (mix iBAQ split to channels by reporter share); `to_normalised(value_raw, norm_log2, log2)` | `protein_ibaq_ppm.py`, `build_protein_matrices.py` `__absolute` (relabelled: molar share, not ng), OUTPUT_SPEC §3.3 / 3.3b |
| `qc.py` | sample QC: groups and peptides quantified, contaminant and reverse share, missed cleavages, mix intensity shift, missing share in well-detected genes, burden; protein QC: few peptides, isoform-ambiguous, contaminant, q above cut; TMT ratio-compression index (bridge or spike vs MS1 ratio slope, where available) | `maxquant_qc.py`, `proteome_sample_qc.py` (the MAD thresholds; fail = label, not exclusion), `ms_mix_and_label_aggregates.py` |
| `peptides.py` | peptide concordance: share of a gene's peptides that move the same way as the gene in that sample (peptide residual vs mix, batch-centred) | `peptide_batch_z.py`, `rule_peptide_level.py` |
| `detectability.py` | detect_p50 / detect_p75 for the clinical table: the probability that a 50 % / 75 % loss (log2FC −1 / −2) of this protein would be called genome-wide in this sample's fit. Served-fit mode: P = Φ((\|log2FC\| · s_gene · scale_fit − z_line_fit) / c_fit). The coefficients (per-gene sensitivity s, per-fit scale, z line, c) are an input file; cowrd supplies its own from its config, the repo ships only a synthetic example | cowrd `Scripts/proteomics/detectability.py` `power_served` (version amendment3+power_2026-12-09+fitscale; docs/projects/outlier_injection) |
| `extras.py` | input provenance hash (matrix, sample sheet, engine version, FASTA, rule); gene-set-restricted padj (BY within a supplied gene set, next to the genome-wide padj, never replacing it); rare-variant flag hook (joins a user-supplied sample × gene table; SPARK ships no variants) | OUTPUT_SPEC §4; FDR-on-filter rule; `detectability.py` gene_set threshold |
| `protrider.py` | `export_input()` (matrix + sample covariates as PROTRIDER reads them); `run()` (calls the fork: Python API or CLI, config pinned); `join()` = **layer B**: fork full output (layer A) + groups / ids / technical / detection / MNAR / absq / QC / extras → full table; `clinical()` selects the clinical columns | SPARK_HANDOFF §2 (no joiner existed in cowrd) |
| `cli.py` | `spark <step>`, one subcommand per Nextflow process | new |

Rules that hold across modules:
- `0` means missing.
- The intensity scale is never imputed into the PROTRIDER input. Dense imputation inflated calls and lost causal recovery (ledger 2026-10-28).
- QC flags are labels, not exclusions.
- Fits are named in plain words in docs and output, for example "paper fit: 10-plex proteomes only", "joint fit: all 10/11-plex, proteins detected in ≥ 70 %", "joint fit with the mix-mate correction". The fit catalogue lives in the config.

## 4. Absolute quantification (as approved in OUTPUT_SPEC §3.3)

The **main unit is intensity**, raw and PROTRIDER-normalised. The two absolute scales are extra columns, used for QC and for other analyses.

1. **`molar_ppm_raw`.** Formula: ppm_ij = 1e6 · (R_ij / P_i) / Σ_k (R_kj / P_k), with R = corrected reporter intensity and P = iBAQ peptides (Schwanhäusser 2011).
   - This is a molar share. The old "ng" label is wrong and is not used.
2. **`copies_per_cell_raw`.** Proteomic ruler (Wiśniewski 2014): copies_ij = (S_ij / H_j) · m_DNA · N_A / MW_i, with:
   - S = mass-proportional group signal;
   - H = core-histone signal of the channel, summed at protein-group level (histone peptides are shared across paralogs);
   - m_DNA = 6.5 pg per diploid cell.

   No protein amount per channel is needed.
3. **MS1 route.** ibaq_ij = iBAQ_i,mix · R_ij / Σ_{c ∈ mix} R_ic.
   - Both routes stay in the full table. Their per-protein disagreement is a QC metric.
   - Caveat: ratio compression pulls channel values towards the mix mean.
4. **Normalised.** value_norm = value_raw · 2^(PROTEIN_NORM_LOG2INT − PROTEIN_LOG2INT), taken from layer A.
   - CIs map through the same factor.
   - The raw scales also get a technical interval from the bridge replicates (replicate CV).

## 5. Outputs

- **Full table.** One row per (sample, protein) cell of the fit, measured or not; Parquet plus a column dictionary. Contents:
  - layer A as given by the fork (PROTEIN_* names kept);
  - the layer-B columns of SPARK_HANDOFF §2: identity, MaxQuant metadata, detection context, MNAR, technical context, absolute scales raw and normalised, detectability (detect_p50 / detect_p75, owner-accepted for the clinical table), extras.
- Proteins removed by the fit's missingness filter are added with the detection columns only.
- **Clinical table.** The OUTPUT_SPEC §0.1 column list, exactly. No RNA, no robust-fit columns, no fit internals. `fc_pct` sits beside z and never replaces it.
- **QC report.** `qc_samples.tsv`, `qc_proteins.tsv`, and a one-page HTML (white, signed) with:
  - the sample-QC panel;
  - the detection curve by abundance;
  - ppm-versus-ruler agreement;
  - a ratio-compression panel.
- **Provenance.** `provenance.json`: SPARK version and commit, engine and version per search, FASTA name, rule, input hash, PROTRIDER fork commit and config.

## 6. Nextflow pipeline (DSL2)

```
samplesheet.tsv + searches.yaml
        │
READ_SEARCH (per search)          spark read      → groups / quant / peptides (schema)
        │
HARMONISE_IDS                     spark ids       → member_genes, hgnc, symbols, isoform flag
        │
ASSIGN_GENES (per rule)           spark rules     → matrix (gene × sample), gene_meta; first search wins per sample
        │
   ┌────┴─────────────┬───────────────────┬───────────────┐
QC_SAMPLE         QC_PROTEIN          DETECTION_MNAR     ABSQ (ppm, ruler, MS1 split)
   └────┬─────────────┴───────────────────┴───────────────┘
        │
EXPORT_PROTRIDER_INPUT (per fit in the catalogue: sample set, bridge choice, detection tier)
        │
RUN_PROTRIDER (fork container / env; optional: skip and pass an existing layer-A table)
        │
JOIN_LAYER_B                       spark join      → full table
        │
CLINICAL_TABLE + QC_REPORT + PROVENANCE
```

Notes on the pipeline:
- **Profiles.** `test` uses synthetic data from `tests/data` and runs in about a minute. `conda` and `docker` / `apptainer` choose the environment. Cohort profiles live in cowrd, not here.
- **Resources.** Heavy steps (RUN_PROTRIDER) get `cpus ≤ 8` by default and a memory label. Site gating (≥ 60 GB free) is a cowrd config matter.
- **Layout.** nf-core-like: `main.nf`, `workflows/spark.nf`, `modules/local/<process>/main.nf`, `nextflow_schema.json`, `conf/{base,test}.config`. No nf-core tooling dependency at first.
- **CI.** None by default (no GitHub Actions unless Dima asks). Tests run locally with `pytest` and `nextflow run . -profile test`.

## 7. Delivery plan

1. **Scaffold.**
   - `pyproject.toml` (Python ≥ 3.10; pandas, numpy, scipy, pyarrow; PROTRIDER optional extra);
   - `schema.py` + `io_maxquant.py` + `rules.py`;
   - a synthetic proteinGroups generator in `tests/`;
   - tests: rule outputs equal those of the cowrd builder on a synthetic file.
2. **Processing.**
   - modules: `ids`, `detection`, `normalise`, `mnar`, `absq`, `qc`;
   - each with one runnable test.
   - Parity check on the private cohort, run from cowrd (never committed): the SPARK matrix must equal `gene_lead_gene_min2_peptides` (same genes, same 1,101 columns, max |Δ| = 0) and match the 2026-11-16 ppm table.
3. **PROTRIDER.** `export_input` / `run` / `join` against fork main dd207bd (layer A, PR #16 merged; CI columns follow in a later PROTRIDER PR); clinical table; parity of call columns with the fork output.
4. **Nextflow.** Wrap the CLI; add the test profile; write the README with schemas (overview, data model, units: intensity / ppm / copies per cell, QC).
5. **Vignette.** MaxQuant proteinGroups → PROTRIDER input on the public dataset, plus a FragPipe / DIA-NN example once those adapters exist. This closes BACKLOG PROTRIDER-INPUT-VIGNETTE.
6. **cowrd side.**
   - SPARK becomes a git submodule (like abprot);
   - `configs/spark/` holds the cohort sheet builder from annotation v7, the search list, and the fit catalogue;
   - the Recon4IMD export is reproduced and compared (owner yes).

## 8. Open questions (defaults in bold; I proceed with them unless told otherwise)

1. **Import name.** "spark" collides with Apache Spark / pyspark. Default: **distribution `spark-proteomics`, import `sparkprot`**.
2. **Bridge handling in the PROTRIDER input.** Default: **raw intensities in, with one bridge channel per fit (owner rule 2026-12-01). The anchored / centred variants are SPARK options that produce extra fit-catalogue members**, not a silent default.
3. **PROTRIDER coupling.** Default: **an optional Python dependency, pinned to a fork commit. Nextflow runs it inside the same env.** Built against `Result.to_full_df` / `save_full` at fork commit dd207bd.
4. **Gene keys.** Default: **unversioned Ensembl gene id (the current matrix key), with HGNC id and symbol added. GRCh38 / GENCODE keys arrive via `ids.py` maps once the GRCh38 re-search exists.**
5. **Public test data.** Default: **a small PRIDE TMT MaxQuant set with iBAQ on**. Its accession is chosen after a licence check.
