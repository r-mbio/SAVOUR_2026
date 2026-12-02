"""
Two-tier peptide scoring.

fast tier  — rule-based kokumi/umami/bitter/sweet + toxicity + allergen screens (~0.05 ms
             per peptide), used on the whole candidate universe.
deep tier  — the full hybrid model stack (ESM2/ensemble/RF + rules) via score_peptide(),
             used on the shortlist that survives the fast tier.

Heuristic axes (documented, not measured):
  brothy — umami/kokumi plus Met/Cys content (methional-type notes)
  meaty  — umami/kokumi, Cys/Met Maillard-thiol precursor potential, and similarity to the
           reported beefy-meaty peptide KGDEESLA
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import Dict, List, Optional

from core.discovery_schemas import TASTE_AXES
from modules.discovery import knowledge
from modules.peptides.peptide_features import compute_features, compute_mw
from modules.safety.allergenicity_screen import screen_allergenicity
from modules.safety.peptide_toxicity import screen_toxicity
from modules.taste.bitter_scorer import score_bitter
from modules.taste.kokumi_scorer import score_kokumi
from modules.taste.multitaste_model import score_peptide
from modules.taste.sweet_scorer import score_sweet
from modules.taste.umami_scorer import score_umami

RULES_CONFIDENCE = 0.30


@dataclass
class PeptideScore:
    sequence: str
    axes: Dict[str, float]
    bitter: float
    hard_bitter: bool
    sulfur: float
    toxicity: float
    allergen_motifs: List[str]
    net_charge: float
    mw: float
    confidence: float
    tier: str
    warnings: List[str] = field(default_factory=list)

    @property
    def allergen(self) -> bool:
        return bool(self.allergen_motifs)


def _sulfur_fraction(seq: str) -> float:
    return (seq.count("C") + seq.count("M")) / len(seq)


def derived_axes(seq: str, umami: float, kokumi: float, sweet: float, mouthfulness: float) -> Dict[str, float]:
    sulfur_precursor = min(1.0, 3.0 * _sulfur_fraction(seq))
    met_cys = min(1.0, 3.0 * seq.count("M") / len(seq) + 1.5 * seq.count("C") / len(seq))
    meaty = min(1.0, 0.30 * umami + 0.25 * kokumi + 0.30 * sulfur_precursor
                + 0.15 * knowledge.meaty_reference_similarity(seq))
    brothy = min(1.0, 0.45 * umami + 0.25 * kokumi + 0.30 * met_cys)
    return {"umami": umami, "kokumi": kokumi, "sweet": sweet, "mouthfulness": mouthfulness,
            "meaty": meaty, "brothy": brothy}


def fast_score(seq: str, nucleotide_level: float = 0.0) -> PeptideScore:
    k = score_kokumi(seq)
    u = score_umami(seq, nucleotide_level=nucleotide_level)
    b = score_bitter(seq)
    sw = score_sweet(seq)
    # the learned toxicity model costs ~1-3 ms per call; the fast tier covers the whole universe,
    # so it uses the heuristic only and the deep tier (shortlist) adds the learned model
    tox = screen_toxicity(seq, use_learned=False)
    alg = screen_allergenicity(seq)
    feats = compute_features(seq)
    axes = derived_axes(seq, u["umami_score"], k["kokumi_score"], sw["sweet_score"], k["mouthfulness_score"])
    return PeptideScore(
        sequence=seq, axes=axes, bitter=b["bitter_score"], hard_bitter=b["hard_bitter_flag"],
        sulfur=min(1.0, 2.5 * _sulfur_fraction(seq)), toxicity=tox["risk_score"],
        allergen_motifs=list(alg["matched_motifs"]), net_charge=feats.net_charge_ph7,
        mw=compute_mw(seq), confidence=RULES_CONFIDENCE, tier="fast",
    )


def deep_score(seq: str, nucleotide_level: float, salt_pct: float, source_type: str) -> PeptideScore:
    ts = score_peptide(seq, nucleotide_level, salt_pct, source_type)
    tox = screen_toxicity(seq)
    alg = screen_allergenicity(seq)
    feats = compute_features(seq)
    axes = derived_axes(seq, ts.umami_score, ts.kokumi_score, ts.sweet_score, ts.mouthfulness_score)
    return PeptideScore(
        sequence=seq, axes=axes, bitter=ts.bitter_score, hard_bitter=ts.hard_bitter_flag,
        sulfur=min(1.0, 2.5 * _sulfur_fraction(seq)), toxicity=tox["risk_score"],
        allergen_motifs=list(alg["matched_motifs"]), net_charge=feats.net_charge_ph7,
        mw=compute_mw(seq), confidence=ts.ml_confidence if ts.ml_confidence > 0 else RULES_CONFIDENCE,
        tier="deep",
    )


def target_score(axes: Dict[str, float], weights: Dict[str, float]) -> float:
    return sum(weights.get(a, 0.0) * axes.get(a, 0.0) for a in TASTE_AXES)


def off_flavour_risk(score: PeptideScore, sulfur_ok: bool) -> float:
    """Peptide-intrinsic off-flavour: bitterness, plus sulfurous notes (Met/Cys) when the
    target does not want them. Process-level off-notes (LOX/burnt) are handled in the
    process stage."""
    sulfur_pen = 0.0 if sulfur_ok else 0.6 * score.sulfur
    return round(max(score.bitter, sulfur_pen), 4)


def rank_score(target: float, off: float, tox: float, allergen: bool) -> float:
    """Desirability after penalties; lets near-equal taste candidates separate by risk."""
    return round(max(0.0, target - 0.8 * off - 0.8 * tox - (0.05 if allergen else 0.0)), 4)
