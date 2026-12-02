"""
SAVOUR — Objective Functions
Weighted multi-objective scoring for process optimisation.
"""
from __future__ import annotations
from enum import Enum
from typing import Dict, Optional
from core.schemas import TargetProfile


# Default weight sets per target profile
PROFILE_WEIGHTS: Dict[str, Dict[str, float]] = {
    "kokumi_umami_rich": {
        # Maximize kokumi + umami, HARD constraint on bitter (penalty=0.9)
        "w_kokumi": 0.40, "w_umami": 0.35, "w_synergy": 0.20,
        "w_brothy": 0.05, "w_roasted": 0.00, "w_yield": 0.05,
        "w_bitter": 0.90, "w_beany": 0.20, "w_burnt": 0.15,
        "w_safety": 0.50, "w_cost": 0.05, "w_uncertainty": 0.05,
    },
    "clean_umami": {
        "w_kokumi": 0.10, "w_umami": 0.40, "w_synergy": 0.20,
        "w_brothy": 0.05, "w_roasted": 0.00, "w_yield": 0.10,
        "w_bitter": 0.30, "w_beany": 0.20, "w_burnt": 0.15,
        "w_safety": 0.40, "w_cost": 0.05, "w_uncertainty": 0.05,
    },
    "kokumi_mouthfulness": {
        "w_kokumi": 0.45, "w_umami": 0.15, "w_synergy": 0.20,
        "w_brothy": 0.05, "w_roasted": 0.00, "w_yield": 0.05,
        "w_bitter": 0.25, "w_beany": 0.10, "w_burnt": 0.10,
        "w_safety": 0.35, "w_cost": 0.05, "w_uncertainty": 0.05,
    },
    "balanced_savoury": {
        "w_kokumi": 0.30, "w_umami": 0.30, "w_synergy": 0.20,
        "w_brothy": 0.10, "w_roasted": 0.05, "w_yield": 0.10,
        "w_bitter": 0.25, "w_beany": 0.15, "w_burnt": 0.10,
        "w_safety": 0.35, "w_cost": 0.05, "w_uncertainty": 0.05,
    },
    "roasted_meaty": {
        "w_kokumi": 0.20, "w_umami": 0.20, "w_synergy": 0.15,
        "w_brothy": 0.15, "w_roasted": 0.20, "w_yield": 0.05,
        "w_bitter": 0.15, "w_beany": 0.05, "w_burnt": 0.20,
        "w_safety": 0.30, "w_cost": 0.05, "w_uncertainty": 0.05,
    },
    "low_beany_plant": {
        "w_kokumi": 0.20, "w_umami": 0.25, "w_synergy": 0.15,
        "w_brothy": 0.05, "w_roasted": 0.00, "w_yield": 0.10,
        "w_bitter": 0.20, "w_beany": 0.45, "w_burnt": 0.10,
        "w_safety": 0.35, "w_cost": 0.05, "w_uncertainty": 0.05,
    },
    "low_bitter_hydrolysate": {
        "w_kokumi": 0.15, "w_umami": 0.20, "w_synergy": 0.10,
        "w_brothy": 0.05, "w_roasted": 0.00, "w_yield": 0.15,
        "w_bitter": 0.55, "w_beany": 0.10, "w_burnt": 0.05,
        "w_safety": 0.30, "w_cost": 0.05, "w_uncertainty": 0.05,
    },
}


def compute_objective(
    taste_profile,
    safety_profile,
    volatile_profile,
    target_profile: str = "balanced_savoury",
    commercial_mode: Optional[str] = None,
    custom_weights: Optional[Dict[str, float]] = None,
    peptide_yield: float = 0.5,
    process_cost: float = 0.3,
    uncertainty: float = 0.2,
) -> float:
    """
    Compute scalar objective score for a given condition.
    Returns value in [0, 1] where higher is better.

    quality = (sum of weighted positive terms - sum of weighted penalty terms)
              / (sum of the positive weights)
    so 1.0 is reachable only when every positive term is maximal and every penalty
    term is zero. Scores are therefore NOT saturated and keep discriminating between
    good candidates (an earlier fixed x3 rescale clamped most good candidates at 1.0,
    which turned the ranking into ties).

    HARD CONSTRAINTS:
    - Safety: blocked or grade F -> score = 0.0
    - Bitter: > 0.40 -> x0.3 ; > 0.30 -> x0.6 (applied after normalisation)
    - Toxicity: worst-peptide toxicity risk > 0.7 -> x0.3

    Weight priority: custom_weights > commercial_mode > target_profile default.
    """
    if custom_weights:
        w = custom_weights
    elif commercial_mode:
        from modules.commercial.use_case_modes import get_mode_weights
        mode_weights = get_mode_weights(commercial_mode)
        w = mode_weights if mode_weights is not None else PROFILE_WEIGHTS.get(
            target_profile, PROFILE_WEIGHTS["balanced_savoury"]
        )
    else:
        w = PROFILE_WEIGHTS.get(target_profile, PROFILE_WEIGHTS["balanced_savoury"])

    # ── HARD CONSTRAINTS ──
    if getattr(safety_profile, "blocked", False):
        return 0.0
    grade = getattr(safety_profile, "safety_grade", None)
    if isinstance(grade, Enum):
        grade = grade.value
    if grade == "F":
        return 0.0

    bitter_penalty = 1.0
    if taste_profile.bitter > 0.40:
        bitter_penalty = 0.3
    elif taste_profile.bitter > 0.30:
        bitter_penalty = 0.6

    toxicity_penalty = 1.0
    if getattr(safety_profile, "peptide_toxicity_risk", 0.0) > 0.7:
        toxicity_penalty = 0.3

    positive_terms = (
        w.get("w_kokumi", 0.3) * taste_profile.kokumi
        + w.get("w_umami", 0.3) * taste_profile.umami
        + w.get("w_synergy", 0.2) * taste_profile.mouthfulness
        + w.get("w_brothy", 0.1) * taste_profile.brothy
        + w.get("w_roasted", 0.05) * taste_profile.roasted
        + w.get("w_yield", 0.1) * peptide_yield
    )
    positive_capacity = (
        w.get("w_kokumi", 0.3) + w.get("w_umami", 0.3) + w.get("w_synergy", 0.2)
        + w.get("w_brothy", 0.1) + w.get("w_roasted", 0.05) + w.get("w_yield", 0.1)
    )
    penalty_terms = (
        w.get("w_bitter", 0.25) * taste_profile.bitter
        + w.get("w_beany", 0.15) * taste_profile.beany
        + w.get("w_burnt", 0.1) * taste_profile.burnt
        + w.get("w_safety", 0.35) * safety_profile.overall_safety_risk
        + w.get("w_cost", 0.05) * process_cost
        + w.get("w_uncertainty", 0.05) * uncertainty
    )
    if positive_capacity <= 0:
        return 0.0
    quality = max(0.0, min(1.0, (positive_terms - penalty_terms) / positive_capacity))
    quality *= bitter_penalty * toxicity_penalty
    return round(max(0.0, min(1.0, quality)), 4)
