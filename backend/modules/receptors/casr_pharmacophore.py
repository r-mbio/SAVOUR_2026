"""
SAVOUR — CaSR Pharmacophore Scorer
Rule-based scoring of peptide compatibility with the calcium-sensing receptor.
Source: Ohsu et al. (2010) J Biol Chem; Amino et al. (2016) Sci Rep
"""
from __future__ import annotations
from typing import Tuple
from core.constants import CASR_POS2_COMPATIBLE, CASR_POS2_INCOMPATIBLE, ACIDIC_AA


def score_casr_pharmacophore(sequence: str) -> Tuple[float, str]:
    """
    Returns (score 0-1, explanation string).
    Rules:
      +0.40  N-terminal acidic head (E/D at pos 0)
      +0.30  Position-2 small/hydrophobic (VLMAGSTNQ)
      +0.20  C-terminal carboxylate-compatible (G/A/S/small)
      +0.10  Optimal length 2-6
      -0.30  Bulky/charged position-2 (WFYRKHP)
      -0.10  Length > 10
    """
    seq = sequence.upper()
    score = 0.0
    reasons = []

    # N-terminal acidic head
    if seq[0] in ACIDIC_AA:
        score += 0.40
        reasons.append(f"N-terminal {seq[0]} (acidic head, CaSR-compatible)")
    else:
        reasons.append(f"N-terminal {seq[0]} (not acidic; reduces CaSR affinity)")

    # Position 2 (index 1)
    if len(seq) >= 2:
        pos2 = seq[1]
        if pos2 in CASR_POS2_COMPATIBLE:
            score += 0.30
            reasons.append(f"Position-2 {pos2} (small/hydrophobic, CaSR-compatible)")
        elif pos2 in CASR_POS2_INCOMPATIBLE:
            score -= 0.30
            reasons.append(f"Position-2 {pos2} (bulky/charged, CaSR-incompatible)")

    # C-terminal
    c_term = seq[-1]
    if c_term in "GASTNQ":
        score += 0.20
        reasons.append(f"C-terminal {c_term} (carboxylate-compatible)")

    # Length
    if 2 <= len(seq) <= 6:
        score += 0.10
        reasons.append(f"Length {len(seq)} (optimal for CaSR binding)")
    elif len(seq) > 10:
        score -= 0.10
        reasons.append(f"Length {len(seq)} (too long; reduced CaSR affinity)")

    score = max(0.0, min(1.0, score))
    explanation = "; ".join(reasons)
    return round(score, 3), explanation
