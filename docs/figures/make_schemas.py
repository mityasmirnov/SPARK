"""SPARK schemas (house style: schema_kit.py, white card, protein = red-orange, model = indigo).

    python docs/figures/make_schemas.py      # writes docs/figures/spark_overview.svg + .png
"""
from pathlib import Path

from schema_kit import C, FAINT, MUTED, Svg, bitrow, render_png, tint

OUT = Path(__file__).resolve().parent
P = C.PROTEIN


def arrow(s, x1, y, x2, c=P):
    s.line(x1, y, x2 - 7, y, c=c, sw=1.6)
    s.path(f"M {x2 - 8} {y - 5} L {x2} {y} L {x2 - 8} {y + 5} z", c=c, fill=c)


def grid(s, x, y, rows, cols, cell, fill, holes=(), stroke="#c9d1d9"):
    for i in range(rows):
        for j in range(cols):
            f = "#ffffff" if (i, j) in holes else fill
            s.r(x + j * (cell + 2), y + i * (cell + 2), cell, cell, f, stroke, 0.6, rx=1.5)


def overview():
    s = Svg(1280, 600)
    s.title("SPARK: from search-engine output to clinical protein-outlier tables",
            "One schema for every engine, one gene rule, QC and absolute scales beside intensity; PROTRIDER fits, SPARK joins.")
    y0 = 110  # top of the stage row
    stages = [(30, "1  Search output"), (230, "2  Common schema"), (450, "3  Gene rule"),
              (650, "4  QC + detection"), (880, "5  Callers"), (1080, "6  Two tables")]
    for x, lab in stages:
        s.t(x, y0, lab, size=11.5, weight=600, fill=C.MODEL if "Callers" in lab else P)

    # 1 engines: MaxQuant on the main path, others muted
    s.pill(100, 160, "MaxQuant", tint(P, 0.25), ring=P, w=140)
    for i, e in enumerate(["FragPipe", "DIA-NN", "Spectronaut / PD"]):
        s.pill(100, 205 + 40 * i, e, "#ffffff", w=140, txt=MUTED)
    s.t(100, 345, "adapters, phase 2-3", size=9.5, fill=FAINT, anchor="middle")
    arrow(s, 172, 160, 228)
    for i in range(3):
        s.path(f"M 172 {205 + 40 * i} C 200 {205 + 40 * i} 205 175 226 168", c=FAINT, sw=1, dash="3 3")

    # 2 common schema: four tidy tables as small grids
    tabs = [("samples", 3, 4, 140), ("groups", 4, 5, 200), ("quant (long)", 5, 3, 275), ("peptides", 3, 5, 365)]
    for lab, r, c, y in tabs:
        grid(s, 240, y, r, c, 9, tint(P, 0.35) if lab != "peptides" else "#eef1f4")
        s.t(240 + c * 11 + 10, y + 10, lab, size=10, fill=MUTED if lab == "peptides" else "#1f2933")
    s.t(240, 425, "Parquet + column dictionary", size=9.5, fill=FAINT)

    # 3 gene rule: one protein group, lead gene kept if >= 2 peptides
    arrow(s, 380, 230, 448)
    s.r(462, 140, 160, 150, "#fafbfd", P, 1.2, rx=8)
    s.t(474, 160, "protein group", size=9.5, fill=MUTED)
    s.pill(542, 185, "lead gene", tint(P, 0.35), ring=P, w=110)
    s.pill(542, 217, "paralog", "#ffffff", w=110, txt=MUTED)
    s.pill(542, 249, "isoform", "#ffffff", w=110, txt=MUTED)
    s.t(474, 280, "keep: >= 2 peptides", size=9.5, fill=P)
    s.t(462, 315, "default rule; better than", size=9.5, fill=MUTED)
    s.t(462, 329, "legacy under all 9 callers", size=9.5, fill=MUTED)

    # 4 QC / detection / MNAR / absolute scales
    arrow(s, 625, 230, 648)
    s.t(660, 150, "detected x of n", size=10)
    bitrow(s, 660, 158, [1, 1, 1, 0, 1, 1, 1, 1, 1, 1], P, cell=11, gap=3)
    s.t(660, 192, "MNAR: absent only here", size=10)
    bitrow(s, 660, 200, [1, 1, 1, 1, 0, 1, 1, 1, 1, 1], P, cell=11, gap=3)
    s.r(660 + 4 * 14 - 1, 199, 13, 13, "none", C.WARN, 1.6, rx=2)
    s.t(660, 236, "units", size=10)
    for i, (u, f) in enumerate([("intensity (main)", 0.55), ("molar ppm", 0.3), ("copies / cell", 0.3)]):
        s.r(660, 244 + 18 * i, 12, 12, tint(P, f), P if i == 0 else "#c9d1d9", 1, rx=2)
        s.t(678, 254 + 18 * i, u, size=10, weight=600 if i == 0 else 400)
    s.t(660, 322, "sample + protein QC", size=10)
    s.t(660, 336, "flags are labels, not exclusions", size=9.5, fill=MUTED)

    # 5 PROTRIDER (layer A, our fork)
    arrow(s, 850, 230, 878)
    s.panel(890, 140, 160, 180, "layer A", colour=C.MODEL, fill=tint(C.MODEL, 0.06))
    for i, t in enumerate(["PROTRIDER fork", "seed ensemble, CIs", "mix-mate correction"]):
        s.t(908, 186 + 22 * i, t, size=10)
    for i, t in enumerate(["MixFit -> complexes,", "  mitotypes", "limma (optional)", "peptide outliers"]):
        s.t(908, 258 + 16 * i, t, size=9.5, fill=MUTED)

    # 6 layer-B join -> clinical (short) and full (wide)
    arrow(s, 1052, 230, 1078)
    s.t(1090, 140, "layer B join", size=10, weight=600, fill=P)
    s.t(1090, 168, "clinical", size=10)
    grid(s, 1090, 176, 4, 6, 9, tint(P, 0.45))
    s.t(1090, 248, "full", size=10)
    grid(s, 1090, 256, 4, 13, 7, tint(P, 0.25))

    # bottom strip: what layer B adds (side inputs, muted)
    s.line(30, 470, 1250, 470, c="#e5e9ee")
    s.t(30, 500, "Layer B adds", size=11, weight=600)
    adds = ["identity (HGNC, UniProt)", "MaxQuant metadata", "mix / plex / bridge ratio", "MNAR + reason", "detect p50 / p75",
            "ppm + copies / cell", "peptide concordance", "gene-set padj", "input hash"]
    x = 130
    for a in adds:
        w = 5.4 * len(a) + 18
        s.pill(x + w / 2, 496, a, "#ffffff", txt=MUTED, w=w)
        x += w + 6
    s.t(30, 560, "Nextflow wraps every stage as one process; the Python library holds the logic. "
                 "No patient data in the repo: tests are synthetic or public.", size=9.5, fill=FAINT)
    svg = OUT / "spark_overview.svg"
    s.write(svg)
    render_png(svg, OUT / "spark_overview.png")


if __name__ == "__main__":
    overview()
