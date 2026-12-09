"""Tiny synthetic MaxQuant proteinGroups.txt (fake Ensembl ids, no real data) for the tests and the test profile."""
from pathlib import Path

import pandas as pd


def hdr(i, gene, par_y=False):
    g = f"ENSG{gene:011d}.1" + ("_PAR_Y" if par_y else "")
    return f"ENSP{i:011d}.1|ENST{i:011d}.1|{g}|OTTHUMG1|OTTHUMT1|T-{i}|G{gene}|300|"


GROUPS = [  # protein ids, majority ids, razor+unique per member, unique per member, razor+unique group, flags, reporter ch1..ch3 run A, iBAQ peptides, MW
    (f"{hdr(1, 1)};{hdr(2, 2)}", f"{hdr(1, 1)}", "5;1", "4;0", 5, "", "", "", [100, 200, 0], 10, 50.0),   # lead gene 1, paralog gene 2
    (f"{hdr(3, 3)}", f"{hdr(3, 3)}", "1", "1", 1, "", "", "", [50, 0, 70], 5, 20.0),                    # 1 peptide: dropped by min2
    (f"{hdr(4, 4)}", f"{hdr(4, 4)}", "3", "3", 3, "", "", "+", [10, 10, 10], 4, 30.0),                  # only by site: dropped by min2
    (f"CON__P00761;{hdr(5, 5)}", "CON__P00761", "9;9", "9;9", 9, "+", "", "", [999, 999, 999], 3, 25.0),  # contaminant
    (f"REV__{hdr(6, 6)}", f"REV__{hdr(6, 6)}", "2", "2", 2, "", "+", "", [5, 5, 5], 2, 10.0),           # reverse
    (f"{hdr(7, 1)}", f"{hdr(7, 1)}", "2", "2", 2, "", "", "", [1, 2, 3], 2, 40.0),                      # second group of gene 1
]


def write_protein_groups(path, run="A"):
    rows = []
    for i, (ids, maj, cru, cu, nru, con, rev, site, rep, ibp, mw) in enumerate(GROUPS):
        r = {"Protein IDs": ids, "Majority protein IDs": maj, "Peptide counts (razor+unique)": cru, "Peptide counts (unique)": cu,
             "Peptides": nru, "Razor + unique peptides": nru, "Unique peptides": nru, "Sequence coverage [%]": 10.0, "Mol. weight [kDa]": mw,
             "Q-value": 0.0, "Score": 100.0, "MS/MS count": 3, "iBAQ peptides": ibp, f"iBAQ {run}": sum(rep) / ibp,
             "Only identified by site": site, "Reverse": rev, "Potential contaminant": con, "id": i}
        for c, v in enumerate(rep, start=1):
            r[f"Reporter intensity corrected {c} {run}"] = v
        rows.append(r)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def sample_sheet(run="A"):
    return pd.DataFrame({"sample_id": [f"s{c}" for c in (1, 2, 3)], "run_label": run, "channel": ["1", "2", "3"],
                         "mix": run, "is_bridge": ["TRUE", "FALSE", "FALSE"]})
