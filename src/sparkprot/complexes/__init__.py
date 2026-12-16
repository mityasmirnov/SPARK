"""Protein-complex scores and mitotyping (sparkprot.complexes).

Ported from the cowrd Python port of the published R code (complex scores: AlteredPQR-style co-complex log-ratios, Complexome scores and member
abundance; mitotyping: pathway roll-ups to L1 / L2 with a scaled-t null), whose parity against the R reference was checked in cowrd.
Inputs are user-supplied tables: per (sample, gene) scores (e.g. PROTRIDER z), a complex membership table (e.g. CORUM, Complex Portal),
mito groups and a gene-to-pathway map (e.g. MitoCarta). No reference database is redistributed here.
"""

from __future__ import annotations

__version__ = "0.1.0"

METHOD = "complexes_mitotyping"
RELEASE = "sparkprot-0.1.0"
