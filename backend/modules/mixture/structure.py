"""Structure-based accessibility of peptide bonds to proteases.

Native globular proteins are cleaved mainly in exposed, flexible loops; denatured or intrinsically disordered ones are cleaved
almost everywhere. The accessibility of the bond after residue k is taken from an AlphaFold model: the mean exposure of the
residues the protease must bind (P4..P3', i.e. k-3..k+3). A residue counts as exposed if it is in a loop (helix and strand,
inferred from the C-alpha geometry, count one fifth as much) with relative solvent accessibility of 25 % or more, or if its pLDDT is low
(disordered). This is a heuristic, not a docking calculation, and
it is checked only against qualitative facts (see tests): native beta-lactoglobulin resists proteases that cleave
beta-casein readily.

Models are read from data/structures/alphafold_proteins/AF-<accession>.pdb (AlphaFold DB, CC BY 4.0). Without a model the
protein is treated as fully accessible (denatured), and the caller is told.
"""
from __future__ import annotations

import warnings
from functools import lru_cache
from pathlib import Path
from typing import Optional, Tuple

import numpy as np

STRUCT_DIR = Path(__file__).resolve().parents[2] / "data" / "structures" / "alphafold_proteins"
# theoretical maximum accessible surface area per residue type, A^2 (Tien et al. 2013)
MAX_ASA = {"ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLN": 225, "GLU": 223, "GLY": 104, "HIS": 224, "ILE": 197,
           "LEU": 201, "LYS": 236, "MET": 224, "PHE": 240, "PRO": 159, "SER": 155, "THR": 172, "TRP": 285, "TYR": 263, "VAL": 174}
THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
         "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


@lru_cache(maxsize=64)
def residue_exposure(accession: str) -> Optional[Tuple[str, np.ndarray]]:
    """(sequence, exposure per residue in 0..1) from the cached AlphaFold model, or None if there is no model."""
    path = STRUCT_DIR / f"AF-{accession}.pdb"
    if not path.exists():
        return None
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        st = PDBParser(QUIET=True).get_structure(accession, str(path))
        ShrakeRupley(probe_radius=1.4, n_points=100).compute(st[0], level="R")
    seq, rsa_l, pl, ca = [], [], [], []
    for res in st[0].get_residues():
        name = res.get_resname()
        if name not in THREE or "CA" not in res:
            continue
        seq.append(THREE[name]); rsa_l.append(res.sasa / MAX_ASA[name])
        pl.append(res["CA"].get_bfactor()); ca.append(res["CA"].coord)
    ca = np.array(ca); n = len(ca)
    d = lambda k: np.r_[np.linalg.norm(ca[k:] - ca[:n - k], axis=1), np.full(k, 99.0)]       # |CA(i) - CA(i+k)|
    helix = (d(3) < 5.8) & (d(4) < 6.8)
    strand = (d(2) > 6.1) & (d(3) > 9.0)
    ordered = helix | strand
    ordered = np.convolve(ordered.astype(float), np.ones(3) / 3, mode="same") > 0.5       # a residue is regular if most of its neighbours are
    rsa = np.array(rsa_l); plddt = np.array(pl)
    disordered = np.where(plddt < 50, 1.0, np.where(plddt < 70, 0.5, 0.0))
    expo = np.maximum(np.minimum(1.0, rsa / 0.25) * np.where(ordered, 0.2, 1.0), disordered)
    return "".join(seq), expo


def bond_accessibility(sequence: str, accession: Optional[str], denatured: float = 0.0) -> Tuple[np.ndarray, bool]:
    """Accessibility (0..1) of each of the n-1 bonds. `denatured` in 0..1 mixes toward full accessibility (heat, pH, reduction).
    Returns (array, has_structure)."""
    n = len(sequence)
    ex = residue_exposure(accession) if accession else None
    if ex is None or ex[0] != sequence:
        return np.ones(max(n - 1, 0)), False
    e = ex[1]
    pad = np.pad(e, (3, 3), mode="edge")
    win = np.array([pad[k:k + 7].mean() for k in range(n - 1)])            # residues k-3..k+3 around bond k|k+1
    native = 0.03 + 0.97 * win ** 2
    d = float(np.clip(denatured, 0.0, 1.0))
    return d + (1.0 - d) * native, True
