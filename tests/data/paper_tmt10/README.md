# Proteomics-paper TMT 10-plex test data (pseudonymised)

MaxQuant `proteinGroups.txt` of the 147 proteomes of the proteomics paper (146 TMT 10-plex, 1 TMT 11-plex, 22 TMT mixes) from one MaxQuant search, published with the data owner's permission for testing SPARK.

- Samples are named by the pseudonymous OM ids of the study; mixes are renamed mix01..mix22; `samplesheet.tsv` maps each sample to its mix and reporter channel.
- Only the paper samples' reporter channels and their mixes' columns are kept. Other samples, reference channels, search-wide sums and clinical data are removed.
- The group-level identification columns (peptide counts, MS/MS count, fractions) are search-wide identification counts.
- MaxQuant's row-id link columns (Peptide IDs, Evidence IDs, MS/MS IDs, ...) are removed in the committed file. The full file with them (67 MB, over the repo size budget) is a release asset: `python tests/fetch_testdata.py` downloads it and checks `SHA256SUMS`. The matching `peptides.txt` (160 MB) is a release asset too, fetched by the same helper.
- Check: SPARK's reader and default gene rule on this file reproduce the study's protein matrix for these samples (relative difference ≤ 5e-6, the reference's rounding).
