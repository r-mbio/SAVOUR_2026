"""
SAVOUR — Umami Scorer

B5 fix: replaced inline 6-dim feature vector with canonical 15-dim _feature_vector
from peptide_features.py. nucleotide_level is kept in the rule-based layer only
(it is a condition parameter, not a peptide physicochemical feature).
"""
from __future__ import annotations
from typing import Dict
from core.constants import ACIDIC_AA
from modules.peptides.peptide_features import compute_features, _feature_vector
from modules.receptors.t1r1_t1r3_features import score_t1r1_t1r3


def score_umami(sequence: str, nucleotide_level: float = 0.0, ml_model=None) -> Dict:
    """
    Returns dict with umami sub-scores and explanation.

    ml_model: optional sklearn model with .predict_proba([[15-dim vector]]) interface.
    Feature vector is the canonical 15-dim vector from peptide_features._feature_vector().
    nucleotide_level is used in the rule-based layer only (synergistic enhancement).
    """
    seq = sequence.upper()
    feats = compute_features(seq)
    t1r_score, t1r_expl = score_t1r1_t1r3(seq, nucleotide_level)

    acidic_frac = feats.acidic_fraction
    rule_score = 0.0
    rule_score += t1r_score * 0.5
    rule_score += min(0.3, acidic_frac * 0.6)
    if seq[0] in ACIDIC_AA:
        rule_score += 0.10
    if seq[-1] in ACIDIC_AA:
        rule_score += 0.10
    if len(seq) <= 4 and acidic_frac >= 0.5:
        rule_score += 0.10
    rule_score = max(0.0, min(1.0, rule_score))

    # ML layer — uses canonical 15-dim feature vector (B5 fix)
    # nucleotide_level is NOT included in the ML feature vector: it is a process
    # condition, not a peptide property. It remains in the rule-based layer only.
    ml_score = None
    ml_confidence = 0.0
    if ml_model is not None:
        try:
            feat_vec = _feature_vector(feats)  # 15-dim canonical vector
            proba = ml_model.predict_proba([feat_vec])[0]
            ml_score = float(proba[1]) if len(proba) > 1 else float(proba[0])
            ml_confidence = 0.6
        except Exception:
            ml_score = None

    final_score = rule_score if ml_score is None else (0.5 * rule_score + 0.5 * ml_score)
    enhancement = min(1.0, final_score * 0.7 + (nucleotide_level / 5.0) * 0.3)

    return {
        "umami_score": round(final_score, 3),
        "umami_enhancement_score": round(enhancement, 3),
        "ml_confidence": round(ml_confidence, 3),
        "explanation": t1r_expl,
    }
