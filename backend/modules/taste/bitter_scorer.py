"""
SAVOUR — Bitter Scorer
Ney Q-rule + motif matching + ML for bitterness prediction.

B5 fix: replaced inline 7-dim feature vector with canonical 15-dim _feature_vector
from peptide_features.py.
"""
from __future__ import annotations
from typing import Dict
from core.constants import (
    STRONGLY_HYDROPHOBIC_AA, AROMATIC_AA, BITTER_TERMINAL_AA,
    KNOWN_BITTER_MOTIFS, NEY_Q_BITTER_THRESHOLD, NEY_Q_SAFE_THRESHOLD,
)
from modules.peptides.peptide_features import compute_features, _feature_vector


def score_bitter(sequence: str, ml_model=None) -> Dict:
    """
    Returns dict with bitterness sub-scores and explanation.

    ml_model: optional sklearn model with .predict_proba([[15-dim vector]]) interface.
    Feature vector is the canonical 15-dim vector from peptide_features._feature_vector().
    """
    seq = sequence.upper()
    feats = compute_features(seq)

    # Hard flag: known bitter motif
    hard_bitter = any(m in seq for m in KNOWN_BITTER_MOTIFS)

    # Ney Q-rule surrogate. NOTE: the original Q-rule uses Tanford/Bigelow side-chain
    # transfer free energies (cal/mol, threshold ~1400); this implementation uses the
    # mean Kyte-Doolittle hydrophobicity as a surrogate, so it is only applied as a
    # *hard* flag to peptides long enough for an average to be meaningful (>=3 residues)
    # AND dominated by strongly hydrophobic residues. This avoids flagging Ala/Gly/Met
    # containing di-peptides (e.g. Ala-Ala) as hard-bitter purely on a mean value.
    ney_q = feats.ney_q_score
    strong_frac = sum(1 for aa in seq if aa in STRONGLY_HYDROPHOBIC_AA) / len(seq)
    if ney_q >= NEY_Q_BITTER_THRESHOLD:
        ney_score = 1.0
        if len(seq) >= 3 and strong_frac >= 0.5:
            hard_bitter = True
    elif ney_q >= NEY_Q_SAFE_THRESHOLD:
        ney_score = (ney_q - NEY_Q_SAFE_THRESHOLD) / (NEY_Q_BITTER_THRESHOLD - NEY_Q_SAFE_THRESHOLD)
    else:
        ney_score = 0.0
    # A mean over <3 residues is not a meaningful hydrophobicity average
    if len(seq) < 3:
        ney_score *= 0.4

    # Rule-based score
    rule_score = 0.0
    rule_score += ney_score * 0.35
    rule_score += feats.aromatic_fraction * 0.20
    rule_score += min(0.15, feats.pro_fraction * 0.3)
    if feats.hydrophobic_terminal:
        rule_score += 0.15
    if feats.gravy > 1.0:
        rule_score += 0.10
    if hard_bitter:
        rule_score = max(rule_score, 0.75)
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
    if hard_bitter:
        final_score = max(final_score, 0.75)

    return {
        "bitter_score": round(final_score, 3),
        "hard_bitter_flag": hard_bitter,
        "ney_q_score": round(ney_q, 3),
        "ml_confidence": round(ml_confidence, 3),
    }
