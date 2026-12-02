"""
SAVOUR — Kokumi Scorer
Hybrid rule + ML scoring for kokumi activity prediction.

B5 fix: removed local _feature_vector() (was 14-dim, missing polar_fraction).
Now imports canonical 15-dim _feature_vector from peptide_features.py.
"""
from __future__ import annotations
from typing import Dict
from core.constants import GAMMA_GLU_MOTIFS, GLUTATHIONE_LIKE_MOTIFS
from modules.peptides.peptide_features import compute_features, _feature_vector
from modules.receptors.casr_pharmacophore import score_casr_pharmacophore


def score_kokumi(sequence: str, ml_model=None) -> Dict:
    """
    Returns dict with kokumi sub-scores and explanation.

    ml_model: optional sklearn model with .predict_proba([[15-dim vector]]) interface.
    Feature vector is the canonical 15-dim vector from peptide_features._feature_vector().
    """
    seq = sequence.upper()
    feats = compute_features(seq)
    casr_score, casr_expl = score_casr_pharmacophore(seq)

    # Gamma-glutamyl score
    gamma_score = 0.0
    if feats.gamma_glu_like:
        gamma_score = 0.8
        for m in GAMMA_GLU_MOTIFS:
            if seq.startswith(m):
                gamma_score = min(1.0, gamma_score + 0.1)
    if feats.glutathione_like:
        gamma_score = max(gamma_score, 0.9)

    # Rule-based kokumi score
    rule_score = 0.0
    rule_score += casr_score * 0.4
    rule_score += gamma_score * 0.35
    # Acidic N-terminus bonus
    if seq[0] in "DE":
        rule_score += 0.10
    # Short peptide bonus
    if 2 <= len(seq) <= 6:
        rule_score += 0.10
    # Penalise very hydrophobic (bitter-like)
    if feats.gravy > 1.5:
        rule_score -= 0.15
    rule_score = max(0.0, min(1.0, rule_score))

    # ML layer — uses canonical 15-dim feature vector (B5 fix)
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
    mouthfulness = min(1.0, final_score * 0.9 + gamma_score * 0.1)
    continuity = min(1.0, final_score * 0.8)

    return {
        "kokumi_score": round(final_score, 3),
        "casr_pharmacophore_score": casr_score,
        "gamma_glutamyl_score": round(gamma_score, 3),
        "mouthfulness_score": round(mouthfulness, 3),
        "continuity_score": round(continuity, 3),
        "ml_confidence": round(ml_confidence, 3),
        "explanation": casr_expl,
    }
