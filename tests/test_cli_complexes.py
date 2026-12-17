import json
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

from sparkprot.cli import main

T = Path(__file__).parent / "data" / "complexes_synth"


def test_complexes_from_gene_scores_and_protrider_summary(tmp_path, capsys):
    common = ["--membership", str(T / "corum_membership.tsv"), "--mito-groups", str(T / "mito_groups.tsv"), "--gene-to-pathway", str(T / "gene_to_pathway.tsv")]
    main(["complexes", "--scores", str(T / "complex_gene_scores.tsv"), *common, "--out", str(tmp_path / "a.parquet")])
    a = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert a["complex_rows"] > 0 and a["mitotype_rows"] > 0
    # same scores in PROTRIDER summary layout (sampleID / proteinID) give the same result
    g = pd.read_csv(T / "complex_gene_scores.tsv", sep="\t", dtype=str).rename(columns={"SAMPLE_ID": "sampleID", "geneID": "proteinID"})
    g.to_csv(tmp_path / "protrider_summary.csv", index=False)
    main(["complexes", "--scores", str(tmp_path / "protrider_summary.csv"), *common, "--out", str(tmp_path / "b.parquet")])
    b = json.loads(capsys.readouterr().out.strip().splitlines()[-1])
    assert a == b
    assert pq.read_table(tmp_path / "a.parquet").num_rows == a["evidence_rows"]
    # mitotypes as their own table
    main(["complexes", "--scores", str(T / "complex_gene_scores.tsv"), *common, "--out", str(tmp_path / "c.parquet"), "--mitotypes", str(tmp_path / "m.tsv")])
    m = pd.read_csv(tmp_path / "m.tsv", sep="\t")
    assert len(m) > 0 and m.shape[1] > 3
