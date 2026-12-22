# Benchmarks (aggregate only)

Results on the 10-plex TMT fibroblast cohort of the proteomics paper, as summarised numbers only (no sample-level data).

## Aggregation level (2026-12-09)

![aggregation level](aggregation_level.png)

Question: does keying the protein matrix by gene, transcript / protein, UniProt accession or protein group change how well PROTRIDER finds the causal protein of solved cases?

- Gene ids with and without version give identical matrices; so do transcript and protein ids.
- On the causal pairs quantified at every level, detection is the same (difference 0.000 in calls; top 10 within 0.004). The 95 % intervals come from bootstrapping seeds and persons.
- Keying by UniProt accession loses 4 of 60 quantified causal genes: their lead protein has no UniProt accession.
- So SPARK's default `id_level` is `gene` (unversioned Ensembl gene id).

Setup:
- the same peptide rule at every level (lead member, ≥ 2 razor + unique peptides);
- PROTRIDER paper-fit recipe (proteins detected in ≥ 70 %, OHT, Gaussian, BY), 10 seeds;
- a call is BY-adjusted p < 0.1 per sample with no |z| cut. With about 7,000 proteins per sample that already needs |z| above about 4.5, so adding |z| ≥ 2 changes nothing (checked: identical numbers);
- mix-median-centred z.

Numbers: `aggregation_level.json`.
