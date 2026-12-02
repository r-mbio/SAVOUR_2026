"""
SAVOUR — Ingredient Scorecard
Aggregates simulation results into a single ingredient quality grade.

IngredientScorecard is defined in core.schemas (Pydantic model).
This module provides compute_scorecard() only.

All scores are predicted/heuristic and require experimental validation.
"""
from __future__ import annotations
from typing import List

# Import schema types — no circular import because schemas.py does NOT import this module
from core.schemas import IngredientScorecard, SimulationResult, PeptideRecord


def _grade(
    kokumi: float,
    umami: float,
    bitter: float,
    safety_penalty: float,
    blocked: bool,
) -> str:
    """
    Assign ingredient grade A–F based on taste and safety scores.

    Grade logic:
    - F: safety_penalty > 0.8 OR blocked (unsafe — do not use)
    - A: positive load > 0.6, bitter < 0.2, safety < 0.3
    - B: positive load > 0.4, bitter < 0.4, safety < 0.5
    - C: positive load > 0.2, bitter < 0.6, safety < 0.7
    - D: anything not F that doesn't meet C criteria
    """
    if blocked or safety_penalty > 0.8:
        return "F"

    positive_load = (kokumi + umami) / 2.0

    if positive_load > 0.6 and bitter < 0.2 and safety_penalty < 0.3:
        return "A"
    elif positive_load > 0.4 and bitter < 0.4 and safety_penalty < 0.5:
        return "B"
    elif positive_load > 0.2 and bitter < 0.6 and safety_penalty < 0.7:
        return "C"
    else:
        return "D"


def compute_scorecard(sim_result: SimulationResult) -> IngredientScorecard:
    """
    Compute an IngredientScorecard from a SimulationResult.

    Parameters
    ----------
    sim_result : SimulationResult
        Output from run_simulation(). Must have taste_profile, safety_profile,
        and peptides populated.

    Returns
    -------
    IngredientScorecard (Pydantic model) with all fields populated.
    """
    tp = sim_result.taste_profile
    sp = sim_result.safety_profile
    peptides: List[PeptideRecord] = sim_result.peptides or []

    # Abundance-weighted taste loads from peptide pool
    total_w = sum(p.abundance for p in peptides if p.taste is not None)

    def weighted_mean(field: str) -> float:
        if not peptides or total_w == 0:
            # Fall back to aggregate taste profile if no peptide-level data
            return getattr(tp, field.replace("_score", ""), 0.0)
        return sum(
            getattr(p.taste, field, 0.0) * p.abundance
            for p in peptides if p.taste is not None
        ) / total_w

    kokumi_load = round(weighted_mean("kokumi_score"), 3)
    umami_load = round(weighted_mean("umami_score"), 3)
    bitter_load = round(weighted_mean("bitter_score"), 3)

    # Off-flavour composite: beany + grassy + rancid + burnt (from taste profile)
    off_flavour = round(
        (tp.beany + tp.grassy + tp.rancid + tp.burnt) / 4.0, 3
    )

    safety_penalty = round(sp.overall_safety_risk, 3)
    blocked = sp.blocked

    grade = _grade(kokumi_load, umami_load, bitter_load, safety_penalty, blocked)

    # Dominant positive drivers: top 3 peptides by kokumi + umami score
    scored_pos = [
        (p.sequence, (p.taste.kokumi_score + p.taste.umami_score) * p.abundance)
        for p in peptides if p.taste is not None
    ]
    scored_pos.sort(key=lambda x: x[1], reverse=True)
    dominant_positive = [seq for seq, _ in scored_pos[:3]]

    # Dominant negative drivers: top 3 peptides by bitter score
    scored_neg = [
        (p.sequence, p.taste.bitter_score * p.abundance)
        for p in peptides if p.taste is not None
    ]
    scored_neg.sort(key=lambda x: x[1], reverse=True)
    dominant_negative = [seq for seq, _ in scored_neg[:3]]

    backend = getattr(sim_result, "scoring_backend", None) or "unknown"
    mean_ml = (
        sum(p.taste.ml_confidence for p in peptides if p.taste is not None)
        / max(1, sum(1 for p in peptides if p.taste is not None))
    ) if peptides else 0.0

    # Confidence: lower if few peptides, no FASTA, or safety blocked
    confidence = 0.4
    if len(peptides) >= 20:
        confidence = 0.5
    if len(peptides) >= 100:
        confidence = 0.6
    if backend in ("rules_only", "random_forest+rules"):
        confidence = min(confidence, 0.35)
    elif peptides:
        confidence = round(min(0.9, confidence * (0.7 + 0.6 * mean_ml)), 3)
    if blocked:
        confidence = min(confidence, 0.3)

    if backend.startswith("esm2_separate"):
        model_note = ("Taste model: ESM2-separate classifiers (leakage-free held-out macro-F1 ≈ 0.68; "
                      "kokumi is the weakest task at ≈ 0.5).")
    elif backend == "rules_only":
        model_note = "Taste model: rule-based scoring only (no trained model loaded)."
    else:
        model_note = f"Taste model: {backend}."
    uncertainty_reason = (
        f"{model_note} Peptide abundance estimates are relative, not absolute. "
        "Off-flavour scores derived from LOX/Maillard models only."
    )
    if not peptides:
        uncertainty_reason = (
            "No peptide-level data available (no FASTA provided). "
            "Scores derived from aggregate taste profile only. "
            "Confidence is very low."
        )
        confidence = 0.1

    return IngredientScorecard(
        source_name=sim_result.source_name,
        total_kokumi_load=kokumi_load,
        total_umami_load=umami_load,
        total_bitterness_load=bitter_load,
        off_flavour_load=off_flavour,
        safety_penalty=safety_penalty,
        ingredient_grade=grade,
        dominant_positive_drivers=dominant_positive,
        dominant_negative_drivers=dominant_negative,
        confidence=confidence,
        uncertainty_reason=uncertainty_reason,
    )
