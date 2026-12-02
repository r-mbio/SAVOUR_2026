"""
SAVOUR — Synergy Scorer
Scores kokumi-umami synergy, nucleotide synergy, and bitterness masking.

NOTE: these are heuristic relative scores (0-1) with invented coefficients, kept for the peptide-ranking pipeline. For quantitative work use modules/sensory
(perceived intensity on the threshold-unit scale, literature vector-model angles, uncertain interaction priors, sodium accounting, time-course); see docs/TASTE_SCOPE.md.
"""
from __future__ import annotations
from typing import Dict


def score_synergy(
    kokumi: float, umami: float, bitter: float,
    nucleotide_level: float = 0.0,
    salt_pct: float = 0.0,
    source_type: str = "custom",
) -> Dict:
    """
    Compute synergy scores between taste components.
    All scores are relative (0-1).
    """
    # Kokumi-umami synergy: both present → multiplicative enhancement
    ku_synergy = min(1.0, (kokumi * umami) ** 0.5 * 1.5)

    # Glutamate + nucleotide synergy (IMP/GMP)
    nuc_synergy = 0.0
    if nucleotide_level > 0.1:
        nuc_synergy = min(1.0, umami * (1.0 + nucleotide_level * 0.3))

    # Kokumi + salt enhancement
    salt_enhancement = min(1.0, kokumi * min(1.0, salt_pct / 2.0) * 0.5)

    # Bitterness masking by umami/kokumi
    bitter_masking = min(bitter, (umami * 0.3 + kokumi * 0.2))
    effective_bitter = max(0.0, bitter - bitter_masking)

    # Overall synergy score
    overall = (ku_synergy * 0.5 + nuc_synergy * 0.3 + salt_enhancement * 0.2)

    return {
        "synergy_score": round(overall, 3),
        "kokumi_umami_synergy": round(ku_synergy, 3),
        "nucleotide_synergy": round(nuc_synergy, 3),
        "salt_enhancement": round(salt_enhancement, 3),
        "bitter_masking": round(bitter_masking, 3),
        "effective_bitter": round(effective_bitter, 3),
    }


def equivalent_umami_concentration(glu_g100: float, imp_g100: float = 0.0, gmp_g100: float = 0.0,
                                   amp_g100: float = 0.0, asp_g100: float = 0.0) -> float:
    """Yamaguchi equivalent umami concentration (g MSG-equivalent per 100 g). Use this, with the nucleotide amounts from
    modules.nucleotides, in place of the heuristic nucleotide_level term when GMP/IMP are known."""
    from modules.nucleotides.model import euc
    return euc(glu_g100, imp_g100, gmp_g100, amp_g100, asp_g100)
