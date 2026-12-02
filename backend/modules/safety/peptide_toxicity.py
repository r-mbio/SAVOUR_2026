"""
SAVOUR — Peptide Toxicity Screening
Heuristic ensemble screening. NOT a validated toxicity prediction.
"""
from __future__ import annotations
from typing import Dict
from core.safety_limits import (
    TOXICITY_CATIONIC_CHARGE_THRESHOLD, TOXICITY_HYDROPHOBIC_FRACTION_THRESHOLD,
    TOXICITY_CYS_RICH_FRACTION, TOXICITY_MIN_LENGTH_FOR_SCREENING,
)
from modules.peptides.peptide_features import compute_features
from modules.safety import learned_safety
from core.constants import HYDROPHOBIC_AA

FLAG_THRESHOLD = 0.25  # lower than 0.4 so single strong signal triggers flag


def screen_toxicity(sequence: str, use_learned: bool = True) -> Dict:
    seq = sequence.upper()
    if len(seq) < TOXICITY_MIN_LENGTH_FOR_SCREENING:
        return {"flag": False, "risk_score": 0.0, "heuristic_risk": 0.0, "learned_probability": None,
                "method": "not_screened", "learned_percentile_vs_food": None, "reason": "Too short for screening",
                "note": "Screening estimate only. Not a validated toxicity prediction."}

    feats = compute_features(seq)
    reasons = []
    risk = 0.0

    if feats.net_charge_ph7 > TOXICITY_CATIONIC_CHARGE_THRESHOLD:
        risk += 0.35
        reasons.append(f"High cationic charge (+{feats.net_charge_ph7:.1f} at pH 7)")

    hydro_frac = sum(1 for aa in seq if aa in HYDROPHOBIC_AA) / len(seq)
    if hydro_frac > TOXICITY_HYDROPHOBIC_FRACTION_THRESHOLD:
        risk += 0.35
        reasons.append(f"High hydrophobic fraction ({hydro_frac:.0%})")

    cys_frac = seq.count("C") / len(seq)
    if cys_frac > TOXICITY_CYS_RICH_FRACTION:
        risk += 0.20
        reasons.append(f"Cys-rich ({cys_frac:.0%} Cys)")

    if len(seq) >= 8:
        alternating = sum(
            1 for i in range(len(seq)-1)
            if (seq[i] in HYDROPHOBIC_AA) != (seq[i+1] in HYDROPHOBIC_AA)
        ) / (len(seq) - 1)
        if alternating > 0.7 and hydro_frac > 0.4:
            risk += 0.20
            reasons.append("Amphipathic pattern (potential membrane activity)")

    risk = min(1.0, risk)
    heuristic_risk = risk

    # Learned model (ToxinPred3 + TasToxPred): applies to 4-35 aa peptides; shorter peptides are
    # outside its domain and keep the heuristic-only result.
    p_learned = learned_safety.toxicity_probability(seq) if use_learned else None
    pct = learned_safety.toxicity_percentile(seq, p_learned) if p_learned is not None else None
    if p_learned is not None:
        if pct is None:
            # no null table: fall back to the raw probability, but cap its influence (it is
            # not calibrated on food peptides and cannot block on its own)
            risk = max(risk, min(0.5, p_learned))
        elif pct >= learned_safety.TOXICITY_FLAG_PERCENTILE:
            risk = max(risk, 0.6)
            reasons.append(f"Learned toxicity model: more toxin-like than {pct:.1%} of benign food fragments "
                           f"(P={p_learned:.2f})")
    flag = risk >= FLAG_THRESHOLD

    return {
        "flag": flag,
        "risk_score": round(risk, 3),
        "heuristic_risk": round(heuristic_risk, 3),
        "learned_probability": None if p_learned is None else round(p_learned, 3),
        "learned_percentile_vs_food": None if pct is None else round(pct, 4),
        "method": "learned+heuristic" if p_learned is not None else "heuristic",
        "reason": "; ".join(reasons) if reasons else "No significant toxicity flags",
        "note": "Screening estimate only. Requires validated experimental safety assessment.",
    }
