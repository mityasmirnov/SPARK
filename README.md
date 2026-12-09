# SPARK

**Stable / Statistical Protein Aberration Recognition Kit**: read, harmonise and QC proteomics search-engine output, build the [PROTRIDER](https://github.com/mityasmirnov/PROTRIDER) input, and join PROTRIDER's per-cell output into a clinical and a full table.

![SPARK overview](docs/figures/spark_overview.png)

Status: early development. Design: [docs/DESIGN.md](docs/DESIGN.md). Done so far: the MaxQuant reader and the gene-assignment rules (default: lead gene with ≥ 2 razor + unique peptides). On a 1,101-channel TMT cohort they reproduce the reference matrix builder exactly (same genes and channels; differences only at the reference file's 6-digit rounding).

```bash
pip install -e .            # Python >= 3.10
python -m pytest -q         # synthetic data only
```

```python
import pandas as pd
from sparkprot.schema import validate_samples
from sparkprot.io_maxquant import read_protein_groups
from sparkprot.rules import gene_matrix

sheet = validate_samples(pd.read_csv("samples.tsv", sep="\t"))   # sample_id, run_label, channel, ...
search = read_protein_groups("proteinGroups.txt", sheet)
matrix = gene_matrix(search)                                       # genes x samples, NaN = not detected
```

MIT licence. Author: Dmitrii Smirnov.
