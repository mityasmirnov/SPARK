import pandas as pd

from sparkprot.cli import main
from synth import sample_sheet, write_protein_groups


def test_cli_chain(tmp_path):
    pg = write_protein_groups(tmp_path / "proteinGroups.txt")
    sheet = tmp_path / "samples.tsv"
    sample_sheet().to_csv(sheet, sep="\t", index=False)
    main(["read", "--protein-groups", str(pg), "--samplesheet", str(sheet), "--search-id", "a", "--out", str(tmp_path / "s")])
    main(["matrix", "--search", str(tmp_path / "s"), "--out", str(tmp_path / "m.parquet"), "--meta", str(tmp_path / "meta.tsv")])
    M = pd.read_parquet(tmp_path / "m.parquet")
    assert M.iloc[0].tolist() == [101, 202, 3]  # same as test_lead_gene_min2, through disk
    main(["detection", "--matrix", str(tmp_path / "m.parquet"), "--samplesheet", str(sheet), "--out", str(tmp_path / "d.tsv")])
    main(["absq", "--search", str(tmp_path / "s"), "--ppm", str(tmp_path / "ppm.parquet")])
    assert abs(pd.read_parquet(tmp_path / "ppm.parquet").sum().iloc[0] - 1e6) < 1e-3


def test_excluded_samples_never_reach_the_matrix(tmp_path):
    """docs/usage.md: exclude = true keeps a sample out of the matrix."""
    import pandas as pd
    from pathlib import Path
    from sparkprot.cli import main
    d = Path(__file__).parent / "data" / "labelfree_synth"
    sheet = pd.read_csv(d / "samplesheet.csv", dtype=str)
    gone = sheet.sample_id.iloc[2]
    sheet.assign(exclude=["true" if s == gone else "" for s in sheet.sample_id]).to_csv(tmp_path / "s.csv", index=False)
    main(["read", "--protein-groups", str(d / "report.csv"), "--samplesheet", str(tmp_path / "s.csv"), "--search-id", "ext", "--out", str(tmp_path / "ext.search")])
    main(["matrix", "--search", str(tmp_path / "ext.search"), "--out", str(tmp_path / "m.parquet"), "--meta", str(tmp_path / "g.tsv")])
    M = pd.read_parquet(tmp_path / "m.parquet")
    assert gone not in M.columns and M.shape[1] == len(sheet) - 1
