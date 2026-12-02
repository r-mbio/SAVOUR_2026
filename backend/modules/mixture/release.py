"""Absolute peptide and free-amino-acid release from a protein digest (independent-site partial digestion).

Each peptide bond i|i+1 has a cut probability c_i = 1 - exp(-kappa * w_i * a_i), where w_i is the protease specificity (1 at
the enzyme's recognised sites, a small background elsewhere), a_i the structural accessibility, and kappa the single
"time x enzyme" constant, solved so that the mean cut probability over all bonds equals the degree of hydrolysis (DH).
A fragment [i..j] then exists with probability  c_{i-1} * c_j * prod_{k=i}^{j-1} (1 - c_k)  per protein molecule
(an end of the protein counts as a cut). Free amino acids are the one-residue fragments plus an exopeptidase term.

This turns the hydrolysis engine's relative 0-1 "abundance" into grams per 100 g protein, so a peptide can be compared with its taste
threshold. Independence of the sites is the main approximation (real proteases have subsite effects and product inhibition).
Mass is reported with the water added by hydrolysis, so the total slightly exceeds 100 g per 100 g protein (about DH x 16 g).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np

from modules.hydrolysis.hydrolysis_engine import _cleavage_positions
from modules.hydrolysis.protease_rules import ProteaseRule, get_protease
from modules.mixture.structure import bond_accessibility

WATER = 18.015
RESIDUE_MASS = {"A": 71.037, "R": 156.101, "N": 114.043, "D": 115.027, "C": 103.009, "E": 129.043, "Q": 128.059, "G": 57.021, "H": 137.059,
                "I": 113.084, "L": 113.084, "K": 128.095, "M": 131.040, "F": 147.068, "P": 97.053, "S": 87.032, "T": 101.048, "W": 186.079,
                "Y": 163.063, "V": 99.068}
_RM = np.zeros(128)
for _a, _m in RESIDUE_MASS.items():
    _RM[ord(_a)] = _m


def peptide_mass(seq: str) -> float:
    return float(sum(RESIDUE_MASS[a] for a in seq) + WATER)


@dataclass
class Digest:
    peptides: Dict[str, float] = field(default_factory=dict)       # sequence -> g per 100 g protein (length >= 2, <= lmax)
    faa: Dict[str, float] = field(default_factory=dict)            # amino acid -> g free amino acid per 100 g protein
    dh: float = 0.0
    kappa: float = 0.0
    mean_cut: float = 0.0
    has_structure: bool = False
    large_g: float = 0.0                                           # mass in fragments longer than lmax or not tracked

    @property
    def peptide_g(self) -> float:
        return float(sum(self.peptides.values()))

    @property
    def faa_g(self) -> float:
        return float(sum(self.faa.values()))


def site_weights(sequence: str, rules: Iterable[ProteaseRule], background: float = 0.02) -> np.ndarray:
    """Specificity of each bond for a mixture of endoproteases: 1 at a recognised site of any of them, `background` elsewhere."""
    n = len(sequence)
    w = np.full(max(n - 1, 0), float(background))
    for rule in rules:
        for pos in _cleavage_positions(sequence, rule):
            if pos < n - 1:
                w[pos] = 1.0
    return w


def solve_kappa(wa: np.ndarray, dh: float) -> float:
    """kappa such that mean(1 - exp(-kappa * wa)) = dh."""
    if len(wa) == 0 or dh <= 0:
        return 0.0
    dh = min(dh, float(1 - 1e-6))
    mx = float(np.mean(wa > 0))
    if dh >= mx - 1e-9:                      # cannot exceed the share of bonds that can be cut at all
        dh = mx * 0.999
    lo, hi = 0.0, 1.0
    while np.mean(-np.expm1(-hi * wa)) < dh:
        hi *= 2.0
        if hi > 1e9:
            break
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if np.mean(-np.expm1(-mid * wa)) < dh:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def digest_protein(sequence: str, rules: List[ProteaseRule], dh: float, accession: Optional[str] = None, denatured: float = 1.0,
                   background: float = 0.02, lmax: int = 20, min_g: float = 1e-5) -> Digest:
    """Partial digest of one protein. `dh` is the fraction of peptide bonds cleaved (0-1). Peptides below `min_g` g per 100 g protein are dropped."""
    seq = "".join(a for a in sequence.upper() if a in RESIDUE_MASS)
    n = len(seq)
    if n < 2:
        return Digest(dh=dh)
    acc, has = bond_accessibility(seq, accession, denatured)
    w = site_weights(seq, rules, background)
    wa = w * acc
    kappa = solve_kappa(wa, dh)
    c = np.clip(-np.expm1(-kappa * wa), 0.0, 1.0 - 1e-12)
    cut = np.r_[1.0, c, 1.0]                                  # cut[i] = probability of a cut just before residue i (index shifted by one); ends count as cuts
    logs = np.r_[0.0, np.cumsum(np.log1p(-c))]                # logs[j] = sum_{k<j} log(1 - c_k)
    rm = _RM[np.frombuffer(seq.encode(), dtype=np.uint8)]
    cs = np.r_[0.0, np.cumsum(rm)]
    protein_mass = cs[-1] + WATER
    dig = Digest(dh=dh, kappa=kappa, mean_cut=float(c.mean()), has_structure=has)
    total_g = 0.0
    for L in range(1, lmax + 1):
        if L > n:
            break
        i = np.arange(0, n - L + 1)
        j = i + L - 1
        p = cut[i] * cut[j + 1] * np.exp(logs[j] - logs[i])
        g = p * (cs[j + 1] - cs[i] + WATER) / protein_mass * 100.0
        total_g += float(g.sum())
        keep = np.nonzero(g >= min_g)[0]
        if L == 1:
            for k in np.nonzero(p > 0)[0]:
                dig.faa[seq[k]] = dig.faa.get(seq[k], 0.0) + float(g[k])
        else:
            for k in keep:
                s = seq[k:k + L]
                dig.peptides[s] = dig.peptides.get(s, 0.0) + float(g[k])
    dig.large_g = max(0.0, 100.0 * (1 + 0.0) - total_g)        # unattributed mass (fragments longer than lmax), approximate
    return dig


def add_exopeptidase(d: Digest, fraction: float, preferred: str = "ALFVIMWYKR") -> Digest:
    """Move `fraction` of the peptide mass to free amino acids, weighted to the residues an aminopeptidase/carboxypeptidase mix prefers
    (neutral and hydrophobic residues; Lys/Arg for carboxypeptidase B). Mass-conserving; this is a parameterised step, not kinetics."""
    if fraction <= 0 or not d.peptides:
        return d
    pref = set(preferred)
    comp: Dict[str, float] = {}
    for s, g in d.peptides.items():
        tot = sum(RESIDUE_MASS[a] for a in s) + WATER
        for a in s:
            comp[a] = comp.get(a, 0.0) + g * RESIDUE_MASS[a] / tot
    wt = {a: v * (1.0 if a in pref else 0.15) for a, v in comp.items()}
    z = sum(wt.values()) or 1.0
    moved = fraction * d.peptide_g                       # peptide mass moved as it is (the few g of added water are ignored)
    for a, v in wt.items():
        d.faa[a] = d.faa.get(a, 0.0) + moved * v / z
    scale = 1.0 - fraction
    d.peptides = {s: g * scale for s, g in d.peptides.items() if g * scale >= 1e-5}
    return d


def digest_proteins(proteins: Dict[str, Tuple[str, Optional[str]]], mass_share: Dict[str, float], enzyme_ids: List[str], dh: float,
                    denatured: float = 1.0, background: float = 0.02, exo_fraction: float = 0.0, lmax: int = 20,
                    min_g: float = 1e-5) -> Digest:
    """Digest several proteins and merge by sequence. proteins: name -> (sequence, UniProt accession or None);
    mass_share: name -> share of the protein mass (normalised here). Result is per 100 g of the protein mixture."""
    rules = [get_protease(e) for e in enzyme_ids if not (get_protease(e).is_exopeptidase or get_protease(e).is_modifier)]
    z = sum(mass_share.get(k, 0.0) for k in proteins) or 1.0
    out = Digest(dh=dh)
    structs = []
    for name, (seq, acc) in proteins.items():
        share = mass_share.get(name, 0.0) / z
        if share <= 0:
            continue
        d = digest_protein(seq, rules, dh, acc, denatured, background, lmax, min_g / max(share, 1e-9))
        structs.append(d.has_structure)
        for s, g in d.peptides.items():
            out.peptides[s] = out.peptides.get(s, 0.0) + g * share
        for a, g in d.faa.items():
            out.faa[a] = out.faa.get(a, 0.0) + g * share
        out.large_g += d.large_g * share
    out.has_structure = all(structs) if structs else False
    return add_exopeptidase(out, exo_fraction)
