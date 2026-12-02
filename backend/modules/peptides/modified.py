"""Peptides with a modified N-terminal residue, written in a one-letter notation that cannot be confused with a plain sequence.

    g<rest>   gamma-glutamyl: the N-terminal Glu is joined to <rest> through its SIDE-CHAIN carboxyl (isopeptide). gVG = gamma-Glu-Val-Gly, gCG = glutathione.
    p<rest>   pyroglutamyl: the N-terminal residue is cyclised pyroglutamic acid. pEAK = pGlu-Glu-Ala-Lys is written p + "EAK"; the p replaces the cyclised Glu/Gln itself,
              so pAK = pGlu-Ala-Lys.

A plain sequence such as EVG is an alpha-peptide. CaSR kokumi activity of gamma-glutamyl peptides depends on the isopeptide bond (Ohsu 2010, Amino 2016), and a
protein hydrolysate only ever contains alpha-linked peptides, so EVG released from a protein is NOT gamma-Glu-Val-Gly. Standard sequence models cannot encode these
molecules; a SMILES can. Lower-case letters are therefore reserved for these modifications everywhere in the code base.
"""
from __future__ import annotations

from typing import Optional

AA = set("ACDEFGHIKLMNPQRSTVWY")
MODS = {"g": "gamma-Glu", "p": "pyroGlu"}


def is_modified(seq: str) -> bool:
    return bool(seq) and seq[0] in MODS


def valid(seq: str) -> bool:
    """Modified peptide: one modification letter followed by 1-38 standard residues."""
    return is_modified(seq) and 1 <= len(seq) - 1 <= 38 and set(seq[1:]) <= AA


def alpha_isomer(seq: str) -> Optional[str]:
    """The plain alpha-peptide with the same one-letter content: gVG -> EVG. None for pyroGlu or plain sequences."""
    return "E" + seq[1:] if seq and seq[0] == "g" else None


def to_smiles(seq: str) -> str:
    """Canonical SMILES of a plain or modified peptide."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    if not is_modified(seq):
        return Chem.MolToSmiles(Chem.MolFromSequence(seq))
    if not valid(seq):
        raise ValueError(f"not a valid modified peptide: {seq!r}")
    rest = Chem.MolFromSequence(seq[1:])
    if seq[0] == "p":
        # pyroglutamyl: free amine of the first residue acylated by a cyclised Glu -> acyl = 5-oxo-pyrrolidine-2-carbonyl
        pyro = Chem.MolFromSmiles("O=C1CC[C@@H](N1)C(=O)O")
        return _couple(pyro, "[CX3](=O)[OX2H]", 0, rest)
    glu = Chem.MolFromSequence("E")
    # side-chain carboxylic acid of Glu: C(=O)(OH)-CH2-CH2-CH(N)
    return _couple(glu, "[OX2H][CX3](=O)[CH2][CH2][CH](N)C(=O)O", 0, rest, acid_c=1)


def _couple(acid_mol, patt, oh_idx, amine_mol, acid_c=None):
    from rdkit import Chem
    q = Chem.MolFromSmarts(patt)
    am = acid_mol.GetSubstructMatch(q)
    if not am:
        raise ValueError("acid group not found")
    if acid_c is None:                       # pyroGlu: pattern is C(=O)OH; the OH is the last atom
        oh, c = am[2], am[0]
    else:
        oh, c = am[oh_idx], am[acid_c]
    nterm = Chem.MolFromSmarts("[NX3;H1,H2;!$(N-C=O)][CX4]C(=O)")
    nm = amine_mol.GetSubstructMatches(nterm)
    if not nm:
        raise ValueError("free amino terminus not found")
    n_idx = nm[0][0]
    combo = Chem.RWMol(Chem.CombineMols(acid_mol, amine_mol))
    n_new = n_idx + acid_mol.GetNumAtoms()
    combo.AddBond(c, n_new, Chem.BondType.SINGLE)
    combo.RemoveAtom(oh)
    m = combo.GetMol()
    Chem.SanitizeMol(m)
    return Chem.MolToSmiles(m)
