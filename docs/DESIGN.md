# SPARK design (draft 3, 2026-12-09)

**SPARK = Stable Protein Aberration Recognition Kit.** It is what DROP is for RNA-seq, at the protein level (owner scope 2026-12-09). SPARK takes a cohort's search-engine output (MaxQuant first) and does the following:
- harmonises the ids;
- builds and QCs the protein matrix;
- runs the protein-level detection modules: aberrant protein expression (PROTRIDER through our fork; MixFit; limma optional), aberrant peptides, protein complexes, mitotyping, absence / MNAR, sex check;
- writes one clinical table and one full table per fit, with QC reports.

It has three parts: a Python library does the work, a Nextflow pipeline wraps it, and a vignette shows the steps end to end.

![SPARK overview](figures/spark_overview.png)

*Fig. 1. The main path, in red-orange: search output → common schema → harmonised ids and gene rule → QC, detection and absolute scales → callers (PROTRIDER as layer A; MixFit and limma beside it) → layer-B join → clinical and full tables. Generator: `docs/figures/make_schemas.py`.*

**What changed in draft 3** (owner review of draft 2, 2026-12-09; cowrd DOMAIN_FACTS "SPARK decisions", register A-2026-12-09-27..29):
- the name is Stable Protein Aberration Recognition Kit;
- every input scenario is covered: TMT or label-free / DIA, and a reference design of none, one or several bridges, or a pooled reference. The batch structure is a config option (section 2.1);
- any id type is cross-matched, with an automatic id-type detector (`ids`, done). The aggregation level (gene / transcript / protein / UniProt group) is benchmarked on solved cases (A-27), not assumed;
- speed and memory: conda environments as in DROP, a fixed run layout, Parquet + DuckDB, streaming, Nextflow memory labels (section 5.1);
- OmicsGMF is added as an optional denoiser (A-29);
- MNAR is an aberrant missing value (primary); near-absent (≥ 4 times below the mix's median) is secondary and is compared within the mix, not to the cohort (A-28);
- aggregate-only benchmarks may be shown in the repo; the public test data are described in section 5.2.

**What changed from draft 1** (owner review, relayed 2026-12-09):
- added modules: MixFit, limma, peptide outliers, protein complexes, mitotyping, sex prediction, a dedicated id-harmonisation stage with a versioned map, all clinical-validation QC metrics, and the method inventory (section 9);
- detectability stays in SPARK, agreed with the PROTRIDER agent;
- protein / RNA ratio is out of scope (it goes to omicsDiagnostics).

## 1. Scope

| in SPARK (protein level, one modality) | elsewhere |
|---|---|
| readers / adapters for search engines; common schema | outlier model internals, CIs, ranks: **PROTRIDER fork** (layer A), a pinned dependency |
| id harmonisation (Ensembl gene / transcript / protein, UniProt, HGNC, groups) | protein / RNA ratio, RNA cross-reference, multi-modal integration: **omicsDiagnostics** |
| gene-assignment rules; plex, mix and bridge handling | cross-modality identity (DNA–protein, RNA–protein): **SPIRIT**; it reuses SPARK's sex and within-proteome functions |
| callers: PROTRIDER run + seed ensemble, MixFit, limma (optional), mix-mate correction (strict), peptide outliers | variant → outlier models, OddsPath, ACMG points: **AbProt** / cowrd |
| complexes, mitotyping | ranker, CDS release, UI: **cowrd** |
| absence / MNAR; detection counts; absolute quantification | cohort configuration (paths, search list, annotation, fit catalogue): **cowrd `configs/spark/`** |
| sample, protein and call QC; sex prediction | |
| detectability (detect_p50 / p75), gene-set padj, input hash, rare-variant hook | |
| layer-B join; clinical + full tables; QC report | |

**Public-repo rules.** The repo holds no sample, person or proteome ids, no patient-level data, no server paths or hostnames, and no credentials. Tests use synthetic data, plus one small public PRIDE TMT MaxQuant dataset (to be chosen). Model coefficients derived from our cohort, such as the detectability per-gene sensitivity, are input files supplied by the user; the repo ships synthetic examples only. Every push is grepped for id patterns, paths and secrets first.

## 2. Common data schema

Unchanged from draft 1 and implemented (`sparkprot/schema.py`). There are four tidy tables: **samples** (sheet), **groups** (one row per protein group per search), **quant** (long group × sample), and **peptides** (optional). Gene-level outputs are `matrix` (gene × sample, missing = not detected) and `gene_meta`. Engine names are kept in `*.columns.json`, so no column is renamed silently.

`samples` columns:
- required: sample_id, run_label, channel;
- optional: search_id (pins a search; otherwise the first search in the configured order wins), mix, tmt_label (label type N / C is derived from it), plex, batch_run, is_bridge, is_pool, exclude + reason, family (used to leave relatives out of mix-mates), sex_recorded.

### 2.1 Input scenarios (config, never assumed)

`spark.yaml`:
```yaml
acquisition: tmt            # tmt | label_free (DIA / DDA LFQ: one run = one sample; mix = run block or none)
reference: bridge           # none | bridge (one or several channels per mix: is_bridge) | pooled_reference (a pool of all samples per mix: is_pool)
batch: mix                  # sheet column that defines the batch (mix, plex, batch_run, or none)
batch_correction: mix_median_z   # mix_median_z | bridge_rowshift | pooled_reference | none
bridges_per_fit: 1          # bridge channels kept inside each PROTRIDER fit (owner rule: exactly one, rotating)
id_level: gene              # gene (default, A-27) | gene_versioned | transcript | protein | uniprot | protein_group
```

Batch corrections:
- `mix_median_z` (**default; the served convention**): after the fit, z minus the protein's median z within its batch. Without a bridge this is the whole correction; with one bridge per fit, the bridge sits inside the batch median. Source: cowrd `protrider_project.centre_by_mix`. The served fits put no other normalisation on the input than PROTRIDER's own size factors.
- `bridge_rowshift`: on log2 input, per batch subtract (mean of the batch's bridge channels − grand mean of all bridge channels), per protein. Several bridges per batch are averaged. A protein missing in a batch's bridges takes the batch mean instead. Source: the legacy limma `rowshift` (mengchen18 RFunctionCollection), re-implemented in cowrd `bridge_audit.py`; research use in cowrd, here an option.
- `pooled_reference`: the same arithmetic, with the pool channel(s) as the reference (`is_pool`). No physical-pool implementation existed in cowrd; this one is new and simple.
- `none`: for label-free runs without blocks, or when the user corrects upstream.
- Bridge-anchored input (the MixFit BLUP mix effect) and the strict mix-mate correction are fit-catalogue members, not batch-correction modes.

The label-free path reads intensity columns per run. There is no reporter or mix, and iBAQ / LFQ are taken from the engine.

Engine adapters, each `read_<engine>(path, samples) -> Search`:
- **MaxQuant:** done; parity-checked against the cohort builder.
- **FragPipe / TMT-Integrator, DIA-NN:** phase 2.
- **Spectronaut, Proteome Discoverer:** on request.

Fields an engine lacks stay empty and are listed in the QC summary.

## 3. Modules (package `sparkprot`)

Each module docstring names the cowrd source it was ported from. "Port" means the same arithmetic, checked by a parity test on the cohort. The parity check runs from cowrd and is never committed.

### 3.1 Input and harmonisation
| module | does | ported from (cowrd) | status |
|---|---|---|---|
| `schema` | tables, validation, Parquet + column dictionary | new | **done** |
| `io_maxquant` | proteinGroups / peptides / summary → schema; channel ↔ sample; per-run MS1 iBAQ | `Scripts/proteomics/build_protein_matrices.py`, `build_peptide_matrices.py`, `pipelines/peptides/ingest_maxquant.py`, `maxquant_qc.py` | **done** (proteinGroups); peptides next |
| `idmap` | **versioned mapping table**: Ensembl gene (versioned + unversioned), transcript, protein; UniProt accession + isoform (e.g. P12345-2); HGNC id, approved symbol, aliases and previous symbols; chromosome (needed by the sex check); build (GRCh37 / GRCh38). Built by `sparkprot idmap build` from public files (Ensembl GTF / BioMart, UniProt idmapping, HGNC complete set). Written as `idmap_<ensembl release>_<uniprot release>_<hgnc date>.parquet` with a manifest of source URLs and checksums. | FASTA-header keying of `build_protein_matrices.py`; HGNC / gene_key harmonisation (GENE-ID-HARMONIZATION, 2026-11-07); `pipelines/peptides/map_to_genome.py` | **done** (GRCh38, Ensembl 115: 20,097 protein-coding genes, 19,372 SwissProt accessions, 35,187 isoform links; covers 99.8 % of the cohort matrix genes, the rest are ids retired since GENCODE v29; build at Ensembl 95 for exact v29 keys) |
| `harmonise` | protein group → members (protein, transcript, gene, UniProt, HGNC); `isoform_ambiguous` (the group names > 1 gene, or its peptides are shared with a paralog); lead-protein UniProt; works for GENCODE- and UniProt-FASTA searches | new, on `idmap` | **done** (cohort GENCODE-header search: lead gene 100 %, HGNC 99.8 %; public UniProt-header search: 100 % / 99.0 %) |
| `ids` | **id-type detector** (UniProt accession / isoform, UniProt FASTA header, Ensembl gene / transcript / protein with or without version, GENCODE header, HGNC id, symbol; majority vote per column) and **cross-match** of any of them to Ensembl gene + HGNC + symbol. Protein-group strings resolve member by member; symbols resolve approved > previous > alias, and an ambiguous alias is flagged, not guessed | new | **done** (tests) |
| `rules` | six gene-assignment rules; default **lead gene, ≥ 2 razor + unique peptides, not only-by-site**; group-level keys; first-search-wins merge | `build_protein_matrices.py` `build_one` | **done; parity passed** |

### 3.2 Processing
| module | does | ported from | status |
|---|---|---|---|
| `detection` | detected x of n per sample's mix, plex and cohort; detection tiers: detected in ≥ 30 %, ≥ 50 % and ≥ 70 % of the fit's samples (every tier passed is listed) | OUTPUT_SPEC 2.6; `clin_prot_rule_fit.py` | **done** (tests) |
| `absence` | MNAR class + readable reason (details below); batch-mate absence score (≥ 80 % of ≥ 8 non-family mates detect it; detection surprise) | `mnar_rules_v2.py` (R1, R4), `mnar_v13.py`, `rule_absence.py` `person_gene`, `Scripts/ml_harness/detect_mnar.py` (cohort MNAR diagnostics) | **MNAR class done** (tests) |
| `normalise` | batch correction by config (section 2.1: `mix_median_z` default, `bridge_rowshift`, `pooled_reference`, `none`); bridge ratio; bridge-anchored input (shrunken anchor); one-bridge-per-fit selection; projection of new samples onto a frozen fit | `protrider_project.py` (`centre_by_mix`, projection), `rule_callers.py` `anchor` = `pipelines/outliers/bridge_anchor_protrider.py`, `clin_prot_rule_fit.py` | planned |
| `absq` | molar ppm; copies per cell (proteomic ruler); MS1 iBAQ split to channels; normalised back-transform (section 4) | `protein_ibaq_ppm.py`, the builder's `__absolute` (relabelled), OUTPUT_SPEC 3.3 / 3.3b | planned |

MNAR = an aberrant **missing value** (owner redefinition 2026-12-09; analysis A-2026-12-09-28, running):
- **primary flag, missing value:** the protein has no value in this sample although most of the other samples of the same TMT mix (at least 3) and most of the cohort quantify it. The reason is given in words, e.g. "missing only in this sample; quantified in 9/9 mix-mates and 97 % of the cohort". The motivating case is a known patient whose mutation removes the protein, which has no value in one channel of its mix. The exact shares are chosen by nested person-grouped CV on solved cases.
- **secondary flag, near-absent:** the intensity is at least 4 times below the median of the same protein in the other samples of the same mix (at least 3 detecting). It is kept only if it adds causal cases beyond the missing-value flag at an acceptable false-flag rate.
- **Fit dependence:** every flag records the matrix / fit it refers to (served matrix; fits restricted to proteins detected in ≥ 30 / 50 / 70 % of samples; per-batch analyses), and whether the raw search still identifies the protein in that sample's mix.

Earlier comparison of the near-absent reference (297 solved causal pairs; person-grouped CIs):

| near-absent version | causal pairs flagged | background (same genes, other persons) | flags per control proteome |
|---|---|---|---|
| ≥ 8 times below the median of the other samples of the same mix | 9.1 % | 0.03 % | 5 |
| ≥ 8 times below the protein's cohort median (the old code) | 14.5 % | 1.64 % | 180 |

The cohort reference mostly flags proteins that are low in a whole mix, i.e. the mix-mate artefact, so SPARK compares within the mix. Cut-offs are confirmed by person-grouped CV and on new / GRCh38 cases, not on the cases used to choose them.

### 3.3 Callers (aberrant protein expression)
| module | does | ported from | status |
|---|---|---|---|
| `callers.protrider` | export input; run the fork (pinned commit); **seed ensemble** (e.g. 20 seeds; median z; seed intervals; no fixed seed); fit catalogue members (paper fit: 10-plex only; joint fit, proteins in ≥ 70 %; detection tiers); one bridge per fit | `rule_protrider.py` recipe, `seed_ensemble_fit.py`, `stage_e1_ensemble.py`, `seed_intervals.py` | next after harmonise |
| `callers.strict` | **mix-mate correction (strict)**, a post-hoc transform of each seed's z: damped bridge anchor + signal-quality-weighted removal of the shared mix signal; exemption for cells with a rare damaging variant or RNA support (exemption list = optional input). It is the owner-adopted default for the joint fit from release v15.88 | `strict_modes_adapter.py` (the served transform; earlier technical-signal rounds are history) | planned |
| `callers.mixfit` | MixFit: per-protein mixed model, intensity = protein mean + mix effect + residual. The mix effect is the BLUP of the mix's other members and the bridge. Robust z; optional cross-fitted PCA. Owner rule: used for complexes and mitotypes, not as a per-gene caller | `pipelines/outliers/mixfit.py`, `rule_callers.py` `mixfit` / `calibrate` | planned |
| `callers.omicsgmf` | **OmicsGMF** (statOmics, R; generalised matrix factorisation) as an optional denoiser in place of PROTRIDER's autoencoder. Residuals are scored with the same Gaussian null and BY as PROTRIDER. Run as published, through an R conda env; the rank comes from PROTRIDER's OHT q or a grid search on injected outliers. Earlier record (cowrd OMICSGMF_REPORT_2026-10-28, 217 solved persons): causal genes in the top 10, 91 vs 86 on raw z, but 91 vs 96 after mix-median centring; 35× slower; a fit with a batch covariate was never run. Owner 2026-12-09: add it; it is benchmarked with the batch covariate in the seed benchmark | `Scripts/proteomics/rule_gmf.py`, `Scripts/ml_harness/gmf_denoise.R`, `gmf_vs_oht_gaus.py` | planned |
| `callers.limma` | limma one-vs-rest with a batch covariate, closed form in Python (empirical-Bayes variance moderation, BY); optional module, not default (owner 2026-12-07). Optional parity check against R limma | `rule_callers.py` `limma_one_vs_rest` (served); R original `LIMMA_detect_outliers.R` | planned |
| `peptides` | peptide outliers: PROTRIDER on gene-unique peptides, batch-median-centred z, combined to the gene by Simes and min-p (Bonferroni), BY over genes; peptide concordance per call (share of a gene's peptides moving with it) | `rule_peptide_level.py` `combine`, `peptide_batch_z.py`, `build_peptide_matrices.py --peptide-level`, `peptide_gene_table.py` | planned |

### 3.4 Modules above single proteins
| module | does | ported from | status |
|---|---|---|---|
| `complexes` | complex scores on MixFit z (served) or any caller's z. Details below this table. | `pipelines/complexes/{scores,evidence,parity}.py` (a Python port with R parity), `rule_complex_mitotype.py` (served scorer), `attach_complex_calibration.py`, `complex_rule_optimise.py` / `attach_complex_call.py`, `Scripts/anomaly/complex_stability.py`, `complex_conditional_z.py` | planned |
| `mitotype` | mitotyping, three layers, plus interpretation labels. Details below this table. | `pipelines/complexes/mitotyping.py` + `scaled_t_null.py` (the port of `src/mitotyping` R), served `rule_complex_mitotype.py` | planned |
| `de` | **differential expression, group vs group** (owner 2026-12-13: many users want DE): limma with empirical-Bayes moderation on the log2 gene matrix; design from sample-sheet columns (`condition`, optional covariates such as `batch_run` / `mix`); contrasts given in a contrasts sheet; BH; outputs log2FC (+ FC % beside it), moderated t, p, padj per contrast; volcano + MA plot into MultiQC. Run as published through an R conda env (Bioconductor `limma`); a Python port only after parity and the owner's decision. Distinct from `callers.limma` (one-vs-rest outlier calling) | new; R `limma` as published | planned |
| `enrichment` | **ORA and GSEA** on any ranked or selected gene list (DE contrasts, a sample's outliers, complex members): ORA = hypergeometric test against the quantified-gene universe (never the genome), BH; GSEA = preranked (fgsea, as published, R conda env) on the moderated t or z. Gene sets: MSigDB Hallmark / GO, CORUM, MitoCarta pathways from the same frozen registry as `complexes` | new | planned |

The `complexes` module covers:
- **Sources:** CORUM, Complex Portal and MitoCarta memberships from a frozen, versioned registry. An empty complex map fails closed.
- **Score:** signed mean member z (≥ 2 quantified members and ≥ half of the annotated ones), standardised per complex across samples.
- **Nulls:** scaled-t null by member-count stratum; BH within the sample; call = BY padj < 0.1 (genome-wide call rule, no |z| cut; owner 2026-12-09).
- **Extra scores:** AlteredPQR (co-complex log-ratio, modified z) and Complexome scores.
- **Per-gene evidence:** leave-partner-out / conditional z, which separates a protein's own loss from the drop it shares with its complex; complex z stability over refits.
- **Families:** Complex I with its assembly factors, CIII, CIV, CV, mitoribosome small / large, and others. These are the "assembly classes": no separate assembly-class method exists in cowrd.

The `mitotype` module covers:
- **Three layers:**
  - absolute pathway abundance;
  - relative allocation, i.e. within-sample-centred gene-z burden (protein "ordering C");
  - a global mito-abundance index.
- **Statistics:** robust z against a two-pass reference; LOO scaled-t null, left tail, BH per sample.
- **Roll-up:** pathways roll up to L1 / L2; a pathway hit and its subunit / assembly children merge into one event.
- **Labels:** pathway-specific deficit; relative deprioritisation only; global low abundance; induction / compensation; relative over-prioritisation; unremarkable. A single-gene-driven suffix comes from a leave-top-gene-out recompute.
- **Published panels:** the protein biomarker panels (Correia 2024, Xu 2026) as an optional overlay.

### 3.5 QC (all metrics of the clinical validation of proteomics; flags are labels, never exclusions)
| module | metric | definition / rule as adopted | ported from |
|---|---|---|---|
| `qc.search` | MaxQuant metrics | protein groups, peptides, contaminant and reverse share of reporter intensity (candidate warn > 0.054), missing-reporter share (candidate warn > 0.067), missed-cleavage share, MS/MS identified %, mass deviation (ppm) | `maxquant_qc.py`, `ms_mix_and_label_aggregates.py`, `pipelines/qc/plex_initial.py` |
| `qc.sample` | proteins quantified | FAIL < median − 5 MAD | `proteome_sample_qc.py` |
| | correlation with own mix / cohort / reference channel | FAIL mix r < median − 5 MAD; WARN reference r < median − 5 MAD | same; `pipelines/outliers/qc.py` (`batch_loo_correlation`) |
| | missing share in well-detected genes | WARN > median + 5 MAD | same |
| | median shift vs own mix | WARN \|shift\| > 1 log2 | same |
| | whole-mix intensity shift | WARN \|mix median − all-mix median\| > 3 log2 (a whole-batch drop seen once in a 10-plex batch) | same |
| | outlier burden | WARN > max(30, median + 5 MAD) calls; burden explained by QC metrics (CV R²) as a report | same; `burden_*.py` |
| | MS/MS identification rate of the mix | WARN < median − 5 MAD | same |
| `qc.sex` | **sex prediction** | (a) chrY reporter score of the sample vs its mix: male ≥ −1.5, female ≤ −2.5, ambiguous between; (b) L2 logistic model on chrX / chrY proteins after batch centring, leave-batch-out CV. FAIL when it disagrees with the recorded sex, WARN when ambiguous. Public API `predict_sex(matrix, samples, idmap)`, reused by SPIRIT | `proteome_sample_qc.py`, `Scripts/annotation/protein_sex_model.py` (the principled one; the chrY rule exists in about four copies) |
| `qc.replicates` | bridge reproducibility | gene-centred correlation of bridge pairs across mixes (genes quantified in ≥ 90 %), against same-person replicates and unrelated pairs; raw r reported but not used as a gate (it does not discriminate); replicate-calibrated thresholds; bridge call reproduction (same mix / other plex) | `clin_prot_reproducibility*.py`, `bridge_pellet_validation.py`, `pipelines/outliers/qc.py`, `proteome_replicate_mismatch*.py` (within-proteome same-line check; cross-modality goes to SPIRIT) |
| `qc.protein` | protein QC | few peptides, isoform-ambiguous, contaminant, identification q above cut; detection tier; abundance class (< 1 / 1–10 / 10–100 / ≥ 100 ppm) | `pipelines/outliers/protein_metrics.py`, `protein_ibaq_ppm.py` |
| `qc.missingness` | detection / MNAR diagnostics | missing rate vs intensity within mix and across plexes (Spearman); detection-by-abundance curve; gene-set coverage at ≥ 1 / 30 / 50 / 70 % / all | `Scripts/ml_harness/detect_mnar.py`, `clin_prot_mnar.py`, `pipelines/coverage/detect.py` |
| `qc.mixmates` | mix-mate share | share of down calls (z < −2, padj < 0.1) with ≥ 2 other mix-mates at z < −2 in the protein, against chance from mix labels permuted within plex; ratio to chance; per-call flag `n_mixmates_also_outlier`, `mixmate_shared` (≥ 2); mix-level outliers (robust z of the mix median) | `mix_mates_flag.py`, `scoreboard.py`, `tech_signal_mixlevel.py` |
| `qc.stability` | call stability | seed-ensemble split-half and seed-to-seed call Jaccard; per-call call rate over subsamples, `stable_call` (call rate ≥ 0.8; unstable = harder to confirm, never evidence against); robust-call share across the fit family | `seed_intervals.py`, `protrider_z_ci.py`, `Scripts/anomaly/z_stability.py` + `stream_summary.py`, `clin_prot_family_stability.py` |
| `qc.borderline` | borderline-QC fit | a fail with only technical flags (≤ 2 of: mix r, reference r, median shift, burden, mix shift; floors mix r ≥ 0.88, reference r ≥ 0.86, \|shift\| ≤ 1.5) gets a separate fit; serving rule: default fit unless its calls ≥ 1.25× the separate fit's and above the plex's P90 | `proteome_qc_borderline_adopted.py`, `attach_protein_qc_groups.py` |
| `qc.acceptance` | clinical acceptance stages 1–9 (as a report, thresholds in config) | metadata completeness; bridge correlation; call Jaccard seed to seed; specificity / calls per control; proteins quantified (≥ 6,000); reference ranges present; mix-mate share ≤ 10 %; burden | `docs/projects/clinical_implementation/ACCEPTANCE_PROPOSED_2026-12-04.md`; stages needing labelled cases (sensitivity, OddsPath, yield) stay in cowrd |

### 3.6 Outputs and join
| module | does | status |
|---|---|---|
| `detectability` | detect_p50 / detect_p75 for the clinical table (agreed with the PROTRIDER agent 2026-12-09: SPARK owns it). Details below this table. | planned |
| `extras` | input provenance hash; gene-set-restricted padj (within a supplied gene set, beside the genome-wide padj, never replacing it); rare-variant flag hook (a user-supplied sample × gene table) | planned |
| `join` | **layer B**: the fork's full output (dd207bd: `Result.to_full_df` / `save_full`, the columns of SPARK_HANDOFF §1, confirmed by the PROTRIDER agent; CI columns from fork PR #17, merged as 63c7cf6 (2026-12-10; present when confidence_intervals is on): `<METRIC>_median / _q025 / _q975`, `PROTEIN_outlier_call_rate`, `BS_N_OBSERVED`, `BS_N_RUNS_COMPLETED`, `STABLE_CALL`; incl. PROTEIN_NORM_LOG2INT intervals for the absolute back-transform; CALL_GENOME_WIDE = padj < 0.1 with no |z| cut) + identity, MaxQuant metadata, detection context, absence, technical context (mix, plex, channel, TMT label, bridge ratio, mix-mate flag), sample and protein QC, absolute scales raw and normalised, peptide concordance, detectability, extras. Then the clinical table (exactly the OUTPUT_SPEC §0.1 columns) and the full table. Proteins removed by the fit's missingness filter are appended with detection columns only | next after callers |
| `report` | one-page HTML per run (white, signed) with every QC panel above, the units comparison (intensity / ppm / copies per cell), and the fit catalogue in plain words | planned |

The `detectability` module:
- **Formula (served-fit mode):** P = Φ((|log2FC| · s_gene · scale_fit − z_line_fit) / c_fit), at log2FC −1 (a 50 % loss) and −2 (a 75 % loss).
- **Coefficients:** an input file.
- **Sanity column:** the naive per-fit expected z = |log2FC| / NULL_SIGMA from layer A. It ignores absorption, so it overestimates.
- **Ported from:** `Scripts/proteomics/detectability.py` `power_served`.

## 4. Absolute quantification (as approved, OUTPUT_SPEC §3.3)

The main unit is intensity, raw and PROTRIDER-normalised. The absolute scales are extra columns:
- **`molar_ppm_raw`:**
  - formula: 1e6 · (R_ij / P_i) / Σ_k (R_kj / P_k), with R = reporter intensity and P = iBAQ peptides;
  - this is a molar share; the old "ng" label is wrong and is dropped.
- **`copies_per_cell_raw`** (proteomic ruler):
  - formula: (S_ij / H_j) · m_DNA · N_A / MW_i, with H = core-histone signal summed at protein-group level and m_DNA = 6.5 pg;
  - no protein amount per channel is needed.
- **MS1 route:** the mix's iBAQ is split to channels by their reporter share. It is kept in the full table, and its disagreement with the reporter route is a QC metric.
- **Normalised:** value_raw · 2^(PROTEIN_NORM_LOG2INT − PROTEIN_LOG2INT). CIs go through the same factor. The normalised value is empty for NB fits, where the fork leaves PROTEIN_NORM_* empty.

## 5. Outputs per run
- Full table and clinical table per fit (Parquet + column dictionary).
- Complex table, mitotype table and peptide table.
- `qc_samples.tsv`, `qc_proteins.tsv`, `qc_search.tsv`, `sex.tsv`.
- The HTML report and `provenance.json`. Provenance records SPARK version / commit, engine + version per search, FASTA, idmap version, rule, input hash, fork commit + config, and seeds.

### 5.1 Run layout, storage and memory (owner 2026-12-09: speed / memory matter)

Fixed layout per run:
```
results/<run>/
  00_input/      samples.parquet, searches.yaml copy, provenance.json
  01_search/     <search>.groups.parquet, <search>.quant.parquet (long, detected cells), <search>.peptides.parquet
  02_ids/        idmap manifest (map cached once per version under ~/.cache/sparkprot/idmap/), group_annotation.parquet
  03_matrix/     <level>.matrix.parquet (gene x sample), <level>.meta.parquet, detection.parquet, absence.parquet, absq.parquet
  04_qc/         qc_search / qc_samples / qc_proteins / sex / replicates / missingness .parquet
  05_fits/<fit>/ input.parquet, seed_<n>/protrider_full.parquet, ensemble.parquet, strict.parquet
  06_modules/    complexes / mitotype / peptides / limma / mixfit .parquet
  07_tables/<fit>/ clinical.parquet (+ .tsv), full.parquet (partitioned by sample batch), *.columns.json
  report/        index.html, figures
```

Rules:
- **Columnar files only:** Parquet (zstd). Long tables (quant, full output) are written in row groups and never as wide TSVs. TSV exports are optional, for the clinical table.
- **DuckDB for joins and long tables:** the layer-B join is DuckDB SQL over the Parquet files (streamed, out of core), not a pandas merge of the full table.
- **Streaming reads:** MaxQuant files are read with `usecols` (only the needed columns of a 2,774-column file). The peptide tables are read in chunks.
- **Memory labels:**
  - `process_low` (≤ 4 GB): reading, QC;
  - `process_medium` (≤ 16 GB): matrix, absence, modules;
  - `process_high` (≤ 32 GB, ≤ 8 cpus): one PROTRIDER seed, OmicsGMF.
  - Seeds run as separate tasks, so no step holds all seeds in memory; the ensemble reduces seed files one at a time (online median via sorted Parquet, or seed-batch reduction).
- **Conda environments, as DROP has them:**
  - `envs/spark.yaml`: Python core: pandas, pyarrow, duckdb, scipy;
  - `envs/spark-protrider.yaml`: torch + the PROTRIDER fork pinned;
  - `envs/spark-r.yaml`: R: limma (optional parity), omicsGMF / sgdGMF.
  - Containers are built from the same files.

### 5.2 Public test data and benchmarks

- **Unit tests:** synthetic only (`tests/synth.py`).
- **Integration test and vignette:** the proteomics-paper samples' MaxQuant proteinGroups (owner permission 2026-12-09), pseudonymised:
  - with the OM ids of the annotation;
  - mixes renamed mix01..mix22;
  - other samples' channels and experiments removed;
  - no clinical data.

  The file is built by cowrd `Scripts/proteomics/spark_testdata_pp.py`. Committed: `tests/data/paper_tmt10/` (13.4 MB, without MaxQuant's row-id link columns). The full proteinGroups + peptides.txt follow after review (git LFS or a release asset if > 100 MB).
- **Older public data:** the Zenodo record of the earlier paper (doi 10.5281/zenodo.4501904, CC-BY-4.0, UniProt-processed protein intensities). It is cited and downloaded by the vignette, not copied.
- **Benchmarks** (normalisation, denoising, outlier detection, aggregation level) on the full cohort may appear in `docs/benchmarks/` as anonymised aggregate plots only.

## 6. Nextflow pipeline (DSL2)

```
samplesheet.tsv + searches.yaml + fit_catalogue.yaml (+ optional: variants, RNA support, detectability coefficients)
  │
READ_SEARCH (per search) ─► QC_SEARCH
  │
IDMAP_BUILD (once per version, cached) ─► HARMONISE
  │
ASSIGN_GENES (rule; first search wins) ─► matrix + gene_meta     [+ PEPTIDE_MATRIX]
  │
  ├─ QC_SAMPLE · QC_SEX · QC_REPLICATES · QC_PROTEIN · QC_MISSINGNESS
  ├─ DETECTION · ABSENCE · ABSQ
  │
per fit in the catalogue:
  EXPORT_INPUT ─► PROTRIDER_SEED (× n seeds, ≤ 8 cpus each) ─► ENSEMBLE ─► STRICT (if the fit uses it)
  MIXFIT ─► COMPLEXES · MITOTYPE
  LIMMA (optional) · PEPTIDE_OUTLIERS
  │
QC_MIXMATES · QC_STABILITY · QC_BORDERLINE
  │
JOIN_LAYER_B ─► CLINICAL_TABLE · FULL_TABLE
  │
REPORT + ACCEPTANCE + PROVENANCE
```

- **Profiles:**
  - `test`: synthetic, about a minute;
  - `conda`, `docker`, `apptainer`;
  - cohort profiles live in cowrd.
- **Resources:** PROTRIDER seeds are the heavy step (≤ 8 cpus; memory label).
- **Layout:** nf-core-like, no nf-core tooling dependency at first.
- **CI:** none by default (no GitHub Actions unless Dima asks).

### 6.1 nf-core module plan (owner 2026-12-13: "the main thing is correct nf-core")
Each method above becomes one local module (`modules/local/<tool>/<subcommand>`) with a `stub:` block, the `versions` topic, `ext.args`, an `environment.yml`, a pinned container and nf-test (real + stub). Scope lives in this document first; then module, test and docs, one at a time, in this order:
1. done: `SPARKPROT_READ`, `SPARKPROT_MATRIX`, `SPARKPROT_DETECTION`, `SPARKPROT_MNAR`, `SPARKPROT_ABSQ`, `PROTRIDER_FIT` (2026-12-13);
2. `LIMMA_DE` (+ contrasts sheet schema), `ENRICHMENT_ORA`, `ENRICHMENT_GSEA`;
3. `MIXFIT`, `COMPLEXES_SCORE`, `MITOTYPE`;
4. `PEPTIDES_OUTLIER` (needs the peptides reader);
5. QC block as MultiQC custom content; subworkflows `INGEST`, `QC`, `CALLERS`, `DOWNSTREAM`.
Colours: every proteomics line of the metro map is in the red-orange family (protein `#d4572a`, callers `#9a3412`), QC grey; blue only where RNA enters.

## 7. Delivery order
1. **Done:** schema, MaxQuant reader, gene rules (parity passed: 10,115 genes × 1,101 channels, differences only at the reference's 6-digit rounding), detection, MNAR class.
2. **Harmonisation:** `idmap` + `harmonise` done; next: rules on harmonised members (UniProt-FASTA searches), peptides reader.
3. **QC block:** search, sample (incl. sex), protein, missingness, replicates. Parity against cowrd's sample-QC flags.
4. **Callers:** PROTRIDER export / run / seed ensemble; strict mix-mate correction; MixFit; limma; peptide outliers. Each gets parity against the served cowrd outputs on the same input.
5. **Complexes + mitotype:** port `pipelines/complexes`, with parity against the served scorer.
6. **Absolute quantification, detectability, extras, layer-B join**, clinical + full tables; stability, mix-mate and borderline QC.
7. **Nextflow** + test profile; README with schemas (overview, data model, units, QC); vignette (MaxQuant → PROTRIDER input → tables on the public dataset). This closes PROTRIDER-INPUT-VIGNETTE.
8. **cowrd side:** submodule; `configs/spark/` (sheet from annotation v7, search list, fit catalogue in plain words, detectability coefficients); reproduce the Recon4IMD export and compare.

## 8. Decisions (approved 2026-12-09 unless marked open)
1. Distribution `spark-proteomics`, import `sparkprot`.
2. PROTRIDER input: raw intensities with one bridge per fit. Anchored / centred inputs and the strict correction are fit-catalogue members with plain names.
3. PROTRIDER is a pinned optional dependency (fork 1f5ded2: full output + CIs, INTENSITY_LOG_BASE, centred fold change, training fix for the per-protein expectation bias). PROTRIDER's *_LOG2INT / residual / NULL_* columns are in INTENSITY_LOG_BASE (natural log by default); normalised values and fold changes are centred on the protein's null mean (the autoencoder's per-protein bias) so they keep the protein's level and share z's sign.
4. Gene key: unversioned Ensembl gene id, plus HGNC id and symbol. GRCh38 keys come through `idmap`.
5. Public test data: a small PRIDE TMT MaxQuant set, chosen after a licence check.
6. Detectability coefficients are an input file; synthetic in the repo.
7. ~~"AM"~~: dropped by the owner (2026-12-09). Earlier guesses, kept for the record:
   - (a) **aberrant MNAR**: absence while batch-mates detect, with a detection-surprise score (`Scripts/ml_harness/aberrant_mnar.py`). It is in SPARK as `absence`.
   - (b) the PROTRIDER **presence / absence model** (`pred_presence_probability`). It is a fork option, which SPARK passes through.
   - (c) **AlteredPQR**, the co-complex ratio score. It is in `complexes`.
   - AlphaMissense is also abbreviated AM in cowrd, but it is a variant score, not a proteomics method.
8. MNAR: the primary flag is an aberrant missing value; near-absent is secondary, ≥ 4 times below the median of the same protein in the other samples of the same mix (owner prefers 4×; confirmed by nested person-grouped CV, A-28).
9. Aggregation level (A-27, benchmarked 2026-12-09, `docs/benchmarks/`): no level detects causal genes better than the gene level (same calls on 57 shared causal pairs, 10 seeds); UniProt keying loses 4 of 60 quantified causal genes. Default `id_level: gene` (unversioned Ensembl gene); transcript / protein / UniProt / protein group stay options (`rules.level_matrix`).
10. Batch correction default `mix_median_z` (the served convention); OmicsGMF optional (agreed 2026-12-09).

## 9. Inventory of proteomics-level methods (cowrd, swept 2026-12-09)

Sources: ANALYSIS_REGISTER, BACKLOG, DOMAIN_FACTS, docs/projects (proteomics_technical, protein_complexes, proteomics_paper, outlier_injection, protrider2, cn_proteomics, clinical_implementation), Scripts/proteomics, Scripts/MultiOmics/Proteomics, pipelines/, Scripts/{ml_harness,identity,id_match,anomaly}.

Status codes:
- **served** = in the release / CDS;
- **paper** = used for the proteomics paper;
- **adopted** = adopted, not served;
- **candidate**;
- **negative** = tested, not adopted;
- **superseded**;
- **planned**.

| area | method | status | in SPARK | why / where |
|---|---|---|---|---|
| input | gene rule: lead gene, ≥ 2 peptides | served | yes (`rules`, done) | default; beat legacy under 9 callers |
| input | other rules (legacy all genes, majority ids, lead gene, split by unique peptides, single-gene groups, group level) | negative / descriptive | yes, as options | benchmarking and parity |
| input | peptide roll-up to gene (gene-unique / razor) | negative as gene input | no | worse than protein groups; the peptide *track* is kept (below) |
| input | contaminant / reverse / only-by-site removal, 0 = missing | adopted | yes | core |
| input | 18-plex, external label-free sets, other labs' data | QC-only / excluded | no | owner: out of scope (2026-12-07 / 12-09); the readers can still load them |
| ids | FASTA-header Ensembl keying; gene_key / HGNC harmonisation | served | yes (`idmap`, `harmonise`) | owner: full harmonisation |
| ids | peptide → genome coordinates | lib | later (with position-resolved peptides) | needs the transcript model |
| filter | detection tiers (proteins detected in ≥ 30 / 50 / 70 % of samples) | served | yes (`detection`) | fit catalogue |
| filter | imputation (QRILC, Perseus, MinProb, kNN, SVD, missForest) | negative | no | inflates calls, costs recall; never impute the caller input |
| norm | mix-median centring of z | served | yes (`normalise`) | served convention |
| norm | bridge-anchored input (shrunken anchor) | adopted, then superseded by fit design | yes, as an option | fit-catalogue member |
| norm | one rotating bridge per fit; leave-own-line-out scoring of the bridge line | served | yes | owner rule 2026-12-01 |
| norm | bridge-pellet arm D (mask the pellet-defect set) | superseded | no | replaced by one bridge per fit |
| norm | ComBat, reference-channel ratio, LOO input centring, mix random effect / mix covariates in the autoencoder, alternative centring references | negative | no | ledger |
| norm | projection of new samples onto a frozen fit | lib | yes (`normalise`) | needed for incremental runs and treated samples |
| caller | PROTRIDER Gaussian, OHT q, BY per sample, float32 | served / paper | yes (fork, `callers.protrider`) | core |
| caller | seed ensemble (20 seeds, median z) + seed intervals | served / paper | yes | owner: never fix a seed |
| caller | fit family (detection × plex; paper fit; joint fit) | served | yes (fit catalogue) | |
| caller | mix-mate correction (strict: damped bridge anchor + removal of the shared mix signal) | served (joint fit default from v15.88) | yes (`callers.strict`) | owner 2026-12-09 |
| caller | stricter mix-mate correction variants (also removing the TMT label-type effect; depth-weighted) | candidate | yes, as options | labelled alternatives |
| caller | all other mix-mate corrections tested in cowrd: a gene-wise normalised strict variant, run-pooled or shrunken mix references, pooling or dropping flagged cells, same-label-type mates, leave-one-out centring, empirical and pellet-based nulls, a mix random effect, reference-channel ratios, within-mix PCA, label-type removal, input centring, learned technical probabilities (cowrd ledger codes in the inventory source) | negative / superseded | no | ledger |
| caller | MixFit | served (complexes / mitotypes) | yes (`callers.mixfit`) | owner: complexes only |
| caller | limma one-vs-rest + batch | served part, optional | yes, optional (`callers.limma`) | owner: optional module, not default |
| caller | PROTRIDER + MixFit mean z | served (UI) | no | display combination, in cowrd |
| caller | omicsGMF denoiser | not adopted 2026-10-28; owner adds it 2026-12-09 | yes, optional (`callers.omicsgmf`) | A-29; benchmark with batch covariate |
| caller | NB likelihood on protein; Student-t / robust-Gaussian nulls; robust fit; pellet / Efron / carrier-excluded nulls; clean fit without high-burden samples; cross-fitted AE; AUTOENCODIX / MOFA+; Isolation Forest / one-class SVM; BulkFormer | negative | no | ledger; the fork keeps its options (robust padj as an extra column) |
| caller | replicate-noise-aware z | candidate | later | calibration step, not served |
| caller | residual outliers (regress out phenotype axes) | done, not adopted | no | research |
| caller | unsupervised PROTRIDER arms; heterogeneity-preserving subsampling | planned (fork) | no | PROTRIDER agent |
| caller | protein / RNA ratio; protein predicted from RNA; PPI-pair outliers | served (ratio) / negative | no | multi-modal → omicsDiagnostics (owner) |
| peptide | peptide track: gene-unique peptides, batch-centred z, Simes / min-p | served (second track) | yes (`peptides`) | owner list |
| peptide | peptide concordance | planned | yes | OUTPUT_SPEC §4 |
| peptide | position-resolved peptide outliers near the variant (v2) | open | later | needs variants + coordinates |
| peptide | variant-peptide re-search of raw MS; repeat-expansion peptides | approved / idea | no | raw-MS search, upstream of SPARK |
| complex | complex score on MixFit z, calibration, call rule, z stability, digenic | served | yes (`complexes`; digenic stays in cowrd) | owner list |
| complex | AlteredPQR, Complexome scores | lib (R + Python port) | yes | in the port |
| complex | leave-partner-out / conditional z | evidence, not a ranker feature | yes | per-gene evidence |
| complex | DNA-lead score; normalised-intensity complex score; cohort-internal nulls | candidate | yes, as options | |
| complex | complex-effect correction; secondary-member injection | open / planned | later | |
| complex | co-abundance complexes, blocks | done | no | research |
| mito | mitotyping (three layers, labels, roll-up) | served | yes (`mitotype`) | owner list |
| mito | signatures of recurrent defects; mito-mass / mtDNA-depletion phenotypes | served / done | no | classifiers on labelled cases (cowrd) |
| mito | biomarker panels (Correia 2024, Xu 2026) | lib | yes, optional overlay | |
| absence | MNAR: aberrant missing value (primary) + near-absent within the mix (secondary) | redefined by the owner 2026-12-09 (A-28) | yes (`absence`) | |
| absence | batch-mate absence score (≥ 80 % of ≥ 8 mates) | served (ranker) | yes | |
| absence | cohort MNAR diagnostics (missing rate vs intensity) | lib | yes (`qc.missingness`) | |
| absence | absence injection | done | no | evaluation |
| absq | iBAQ-ppm abundance class | used in validation | yes (`absq`) | |
| absq | molar ppm, proteomic ruler, MS1 split, normalised back-transform | spec approved | yes | |
| absq | iBAQ matrix as caller input | negative | no | ledger 2026-10-20 |
| QC | all sample-QC checks; MaxQuant metrics; mix shift; burden; borderline fit | served | yes (`qc.*`) | owner: all metrics |
| QC | protein sex (chrY reporter score; logistic chrX / Y model) | served | yes (`qc.sex`) | reusable by SPIRIT |
| QC | bridge reproducibility; replicate mismatch | validation stage 2 | yes (`qc.replicates`) | |
| QC | mix-mate share vs chance, per-call flag, mix-level outliers | served | yes (`qc.mixmates`) | |
| QC | call stability (subsampling CIs, seed Jaccard, robust-call share) | served | yes (`qc.stability`) | CIs from the fork |
| QC | acceptance stages 1–9 | validation | yes, report only (stages needing labels stay in cowrd) | |
| QC | burden predictor model (QC → calls) | descriptive | report only | |
| QC | TMT channel leakage / unmixing | descriptive | no | the proper fix is impurity correction in the search |
| QC | ancestry from proteome | done | no | SPIRIT |
| identity | RNA–protein, DNA–protein identity | adopted | no | SPIRIT (cross-modality) |
| power | detectability (detect_p50 / p75, served-fit mode) | adopted (clinical table) | yes (`detectability`) | agreed with PROTRIDER |
| power | injection / titration, power model fitting, minimum N | done | no | produces SPARK's coefficient file (cowrd) |
| power | AbProt detectability mixture | negative | no | |
| FDR | gene-set-restricted padj | candidate | yes (`extras`) | owner FDR-on-filter |
| output | full output layer A / layer B; two ranks; clinical table | spec approved | yes (`join`) | |
| other | treated samples (galactose, heat) scored on a frozen fit | first pass | yes, via projection | owner: dedicated chapters |
| other | AbProt, OddsPath, Watershed, ranker | downstream | no | cowrd / AbProt |
| other | cn_proteomics (external label-free validation) | out of scope | no | owner 2026-12-07 / 12-09 |
