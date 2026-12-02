"""
SAVOUR — Sweet Scorer
Heuristic sweet-taste scoring for peptide screening.

This is a lightweight first-pass sweet model:
- favors short, balanced, low-bitterness peptides
- rewards residues that commonly appear in sweet peptides
- can optionally be paired with an ML head later
"""
from __future__ import annotations

from typing import Dict

from modules.peptides.peptide_features import compute_features, _feature_vector
from modules.taste.bitter_scorer import score_bitter


_SWEET_FAVORABLE = set("GASTPNQDE")
_SWEET_PENALTY = set("FYWKRH")


def score_sweet(sequence: str, ml_model=None) -> Dict:
    """
    Returns dict with sweet sub-scores and explanation.

    ml_model: optional binary classifier with .predict_proba([[15-dim vector]]).
    """
    seq = sequence.upper()
    feats = compute_features(seq)

    rule_score = 0.0

    if 2 <= len(seq) <= 6:
        rule_score += 0.25
    elif 7 <= len(seq) <= 10:
        rule_score += 0.10

    favorable = sum(1 for aa in seq if aa in _SWEET_FAVORABLE) / max(len(seq), 1)
    penalty = sum(1 for aa in seq if aa in _SWEET_PENALTY) / max(len(seq), 1)

    # Sweet peptides often have a balanced, non-extreme composition.
    balance = 1.0 - min(1.0, abs(feats.gravy) / 3.0)
    low_bitterness = 1.0 - min(1.0, feats.ney_q_score / 2.0)

    rule_score += 0.35 * favorable
    rule_score += 0.20 * balance
    rule_score += 0.20 * low_bitterness
    rule_score -= 0.20 * penalty
    # same hard-bitter definition as the bitter scorer (no mean-hydrophobicity flag on di-peptides)
    hard_bitter = score_bitter(seq)["hard_bitter_flag"]
    if hard_bitter:
        rule_score -= 0.20

    if seq and seq[0] in "GSN" and seq[-1] in "DE":
        rule_score += 0.10
    if seq.count("P") >= 1:
        rule_score += 0.05

    rule_score = max(0.0, min(1.0, rule_score))

    ml_score = None
    ml_confidence = 0.0
    if ml_model is not None:
        try:
            if hasattr(ml_model, "predict_sequence_proba"):
                proba = ml_model.predict_sequence_proba(seq)
            else:
                feat_vec = _feature_vector(feats)
                proba = ml_model.predict_proba([feat_vec])[0]
            ml_score = float(proba[1]) if len(proba) > 1 else float(proba[0])
            ml_confidence = 0.6
        except Exception:
            ml_score = None

    final_score = rule_score if ml_score is None else (0.5 * rule_score + 0.5 * ml_score)

    reasons = []
    if 2 <= len(seq) <= 6:
        reasons.append(f"Short length {len(seq)} (sweet-peptide compatible)")
    if favorable >= 0.5:
        reasons.append(f"High sweet-favorable residue fraction ({favorable:.0%})")
    if penalty > 0.25:
        reasons.append(f"Aromatic/basic residue penalty ({penalty:.0%})")
    if hard_bitter:
        reasons.append("Bitter motif detected; sweet likelihood reduced")

    return {
        "sweet_score": round(final_score, 3),
        "sweet_receptor_score": round(rule_score, 3),
        "ml_confidence": round(ml_confidence, 3),
        "explanation": "; ".join(reasons) if reasons else "Heuristic sweet-peptide compatibility score.",
    }
