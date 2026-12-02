"""
SAVOUR — T1R1/T1R3 Umami Receptor Features
Heuristic feature extraction for umami receptor compatibility.
Source: Zhang et al. (2008) Nature; Toda et al. (2013)
"""
from __future__ import annotations
from typing import Tuple
from core.constants import ACIDIC_AA


def score_t1r1_t1r3(sequence: str, nucleotide_level: float = 0.0) -> Tuple[float, str]:
    """
    Returns (score 0-1, explanation).
    Rules:
      +0.35  High acidic fraction (Glu/Asp-rich)
      +0.25  Short length (2-8 aa)
      +0.20  Terminal Glu/Asp
      +0.20  Nucleotide synergy (IMP/GMP present)
    """
    seq = sequence.upper()
    score = 0.0
    reasons = []

    acidic_frac = sum(1 for aa in seq if aa in ACIDIC_AA) / len(seq)
    if acidic_frac >= 0.5:
        score += 0.35
        reasons.append(f"High acidic fraction ({acidic_frac:.0%} Glu/Asp)")
    elif acidic_frac >= 0.25:
        score += 0.15
        reasons.append(f"Moderate acidic fraction ({acidic_frac:.0%})")

    if 2 <= len(seq) <= 8:
        score += 0.25
        reasons.append(f"Short length {len(seq)} (T1R1/T1R3 optimal)")

    if seq[0] in ACIDIC_AA or seq[-1] in ACIDIC_AA:
        score += 0.20
        reasons.append("Terminal Glu/Asp (direct umami receptor contact)")

    if nucleotide_level > 0.5:
        synergy = min(0.20, nucleotide_level * 0.04)
        score += synergy
        reasons.append(f"IMP/GMP synergy (nucleotide level {nucleotide_level:.1f} g/100g)")

    score = max(0.0, min(1.0, score))
    return round(score, 3), "; ".join(reasons)
