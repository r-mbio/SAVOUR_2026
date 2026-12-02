"""
SAVOUR — Recipe Builder
Converts a RankedCondition + SimulationResult into a ProcessRecipe.
All predicted outcomes are relative scores requiring experimental validation.
"""
from __future__ import annotations

import uuid
from datetime import datetime, timezone
from typing import List, Optional

from core.schemas import (
    ProcessRecipe, RecipeStep, RankedCondition, SimulationResult,
)

# Enzyme display names
_ENZYME_DISPLAY = {
    "alcalase":       "Alcalase (Bacillus licheniformis endoprotease)",
    "aminopeptidase_n":"Aminopeptidase N (Bacillus exopeptidase)",
    "neutrase":       "Neutrase (Bacillus amyloliquefaciens endoprotease)",
    "papain":         "Papain (Carica papaya cysteine protease)",
    "bromelain":      "Bromelain (Ananas comosus cysteine protease)",
    "pepsin":         "Pepsin (porcine gastric aspartyl protease)",
    "trypsin":        "Trypsin (bovine pancreatic serine protease)",
    "chymotrypsin":   "Chymotrypsin (bovine pancreatic serine protease)",
    "glutaminase":    "Glutaminase (Bacillus subtilis, Gln→Glu conversion)",
    "protein_glutaminase": "Protein-Glutaminase (Chryseobacterium proteolyticum, protein-bound Gln deamidation)",
    "carboxypeptidase_a": "Carboxypeptidase A (C-terminal hydrophobic/aromatic exopeptidase)",
    "carboxypeptidase_b": "Carboxypeptidase B (C-terminal Lys/Arg exopeptidase)",
    "dipeptidase":    "Dipeptidase (dipeptide → free amino acids)",
    "ficin":          "Ficin (Ficus cysteine protease)",
    "prolyl_endopeptidase": "Prolyl endopeptidase (post-proline endoprotease)",
    "aspergillus_oryzae_protease": "Aspergillus oryzae protease (food-grade endoprotease)",
    "ggt":            "γ-Glutamyl Transferase (GGT, kokumi peptide enrichment)",
}

# Generic fallback texts when no commercial mode is set
_GENERIC_RATIONALE = (
    "Enzymatic hydrolysis conditions selected by grid optimisation to maximise the "
    "target taste profile objective score. All predicted outcomes are relative heuristics "
    "requiring experimental validation (sensory panel, LC-MS, safety analytics)."
)
_GENERIC_DOSAGE = "Application-specific; typically 0.1–1.0% in final product (indicative)"
_GENERIC_RISKS = [
    "Predicted scores are heuristic — sensory validation required before scale-up",
    "Allergenicity depends on source protein — declare on label",
    "Maillard risk increases with heat treatment temperature and reducing sugar content",
]
_GENERIC_VALIDATION = [
    "Sensory panel: triangle test vs. reference ingredient",
    "LC-MS: confirm top predicted peptide sequences",
    "Safety analytics: acrylamide, HMF if heat treatment used",
]


def _grade_from_score(objective_score: float, blocked: bool = False) -> str:
    """Convert objective score to A–F ingredient grade."""
    if blocked:
        return "F"
    # Thresholds are calibrated to the normalised (unsaturated) objective in
    # objective_functions.compute_objective, where 1.0 means every term is perfect.
    if objective_score >= 0.55:
        return "A"
    if objective_score >= 0.40:
        return "B"
    if objective_score >= 0.28:
        return "C"
    if objective_score >= 0.18:
        return "D"
    return "F"


def _derive_positive_drivers(
    ranked_condition: RankedCondition,
    sim: SimulationResult,
) -> List[str]:
    """Derive top positive drivers from ranked condition or simulation result."""
    # Use pre-populated drivers if available
    if ranked_condition.dominant_positive_drivers:
        return ranked_condition.dominant_positive_drivers[:3]

    drivers = []
    tp = sim.taste_profile

    # Kokumi peptides
    if sim.top_kokumi_peptides:
        drivers.append(f"{sim.top_kokumi_peptides[0]} (predicted kokumi, CaSR agonist)")
    elif tp.kokumi > 0.4:
        drivers.append("γ-Glu peptides (predicted kokumi activity)")

    # Umami peptides
    if sim.top_umami_peptides:
        drivers.append(f"{sim.top_umami_peptides[0]} (predicted umami, T1R1/T1R3)")
    elif tp.umami > 0.4:
        drivers.append("Glu-rich peptides (predicted umami activity)")

    # Maillard desirability
    if sim.maillard_profile.maillard_desirability > 0.5:
        drivers.append("Maillard reaction products (predicted roasted/brothy character)")

    # Brothy
    if tp.brothy > 0.4:
        drivers.append("Brothy volatile compounds (predicted)")

    return drivers[:3] if drivers else ["Savoury peptide fraction (predicted)"]


def _derive_negative_drivers(
    ranked_condition: RankedCondition,
    sim: SimulationResult,
) -> List[str]:
    """Derive top negative drivers from ranked condition or simulation result."""
    # Use pre-populated drivers if available
    if ranked_condition.dominant_negative_drivers:
        return ranked_condition.dominant_negative_drivers[:3]

    drivers = []
    tp = sim.taste_profile
    sp = sim.safety_profile

    # Bitter peptides
    if sim.top_bitter_peptides:
        drivers.append(f"{sim.top_bitter_peptides[0]} (predicted bitter, Ney-Q rule)")
    elif tp.bitter > 0.3:
        drivers.append("Hydrophobic peptides (predicted bitterness risk)")

    # Beany/grassy
    if tp.beany > 0.3:
        drivers.append("LOX-derived volatiles (predicted beany/grassy off-flavour)")

    # Safety flags
    if sp.safety_flags:
        drivers.append(f"Safety flag: {sp.safety_flags[0]}")
    elif sp.overall_safety_risk > 0.4:
        drivers.append("Elevated safety risk (Maillard/contaminant)")

    # Burnt
    if tp.burnt > 0.3:
        drivers.append("Burnt/furan volatiles (predicted, heat treatment)")

    return drivers[:3] if drivers else ["Residual bitterness risk (predicted)"]


def build_recipe(
    ranked_condition: RankedCondition,
    simulation_result: SimulationResult,
    commercial_mode: Optional[str] = None,
    source_name: str = "",
    source_type: str = "soy",
    target_profile: Optional[str] = None,
) -> ProcessRecipe:
    """
    Build a ProcessRecipe from a RankedCondition and its SimulationResult.

    Parameters
    ----------
    ranked_condition : RankedCondition
        The ranked condition to convert into a recipe.
    simulation_result : SimulationResult
        The simulation result for this condition (provides real taste/safety profiles).
    commercial_mode : str, optional
        CommercialMode value string. If provided, pulls use-case context from presets.
    source_name : str
        Human-readable source name (e.g. "Soy Protein Isolate").
    source_type : str
        FoodSourceType value string (e.g. "soy").

    Returns
    -------
    ProcessRecipe
        A fully populated recipe with real simulation outputs (not placeholders).
        All predicted outcomes are labelled as requiring experimental validation.

    Notes
    -----
    - When multiple enzymes are present, hydrolysis time is split equally between
      steps as a heuristic. Real sequential hydrolysis uses separate time allocations
      per step — this is a simplification documented in the uncertainty_reason field.
    - predicted_taste, predicted_safety, predicted_maillard, predicted_volatile are
      taken directly from simulation_result (real outputs, not placeholders).
    """
    # B8: Guard against empty peptide/protein input
    has_peptides = bool(simulation_result.peptides)
    has_top_peptides = bool(
        simulation_result.top_kokumi_peptides
        or simulation_result.top_umami_peptides
        or simulation_result.top_bitter_peptides
    )
    if not has_peptides and not has_top_peptides:
        raise ValueError(
            "Cannot build recipe: no peptides in simulation result. "
            "Provide a FASTA sequence or peptide list in the source before calling build_recipe(). "
            "Taste scores derived from LOX/Maillard models alone are insufficient for a recipe."
        )

    cond = ranked_condition.condition
    enzyme_ids = [e.value for e in cond.enzyme_sequence]
    if not enzyme_ids:
        raise ValueError("Cannot build recipe: the process condition has no enzymes.")
    n_enzymes = len(enzyme_ids)

    def _per_step(values, idx, default):
        return values[idx] if values is not None and idx < len(values) else default

    from modules.hydrolysis.protease_rules import get_protease

    # ── Build process steps ──────────────────────────────────────────────────
    # Use the SAME per-step pH / temperature / E:S / time the simulation used; time is
    # split evenly only for steps without an explicit step_time_h.
    cocktail = getattr(cond, "mode", "sequential") == "cocktail"
    # a cocktail is ONE incubation of all enzymes together: every enzyme gets the full time and the total dose is shared
    even_time = cond.hydrolysis_time_h if cocktail else round(cond.hydrolysis_time_h / n_enzymes, 2)
    steps = []
    for i, eid in enumerate(enzyme_ids):
        try:
            rule = get_protease(eid)
            role = (
                "Modifier step (does not cleave peptide bonds)" if rule.is_modifier
                else "Exopeptidase trimming step" if rule.is_exopeptidase
                else "Endoprotease step"
            )
        except ValueError:
            role = ""
        steps.append(RecipeStep(
            step_number=i + 1,
            enzyme_id=eid,
            enzyme_display_name=_ENZYME_DISPLAY.get(eid, eid.replace("_", " ").title()),
            pH=_per_step(cond.step_pH, i, cond.pH),
            temperature_c=_per_step(cond.step_temperature_c, i, cond.temperature_c),
            duration_h=_per_step(cond.step_time_h, i, even_time),
            enzyme_substrate_ratio_pct=(round(cond.enzyme_substrate_ratio / n_enzymes, 3) if cocktail else _per_step(
                cond.step_enzyme_substrate_ratio, i, cond.enzyme_substrate_ratio)),
            notes=(role + ("; added together with the other enzymes (one-pot cocktail, shared pH and temperature)" if cocktail else "")),
        ))

    # ── Post-hydrolysis treatments ───────────────────────────────────────────
    heat_treatment = None
    if cond.heat_temperature_c is not None and cond.heat_temperature_c > 0:
        heat_treatment = {
            "temperature_c": cond.heat_temperature_c,
            "time_min": cond.heat_time_min or 30.0,
            "water_activity": cond.water_activity_heat,
        }

    sugar_addition = None
    if cond.sugar_type.value != "none" and cond.sugar_pct > 0:
        sugar_addition = {
            "sugar_type": cond.sugar_type.value,
            "sugar_pct": cond.sugar_pct,
        }

    # ── Ingredient grade ─────────────────────────────────────────────────────
    blocked = simulation_result.safety_profile.blocked
    grade = _grade_from_score(ranked_condition.objective_score, blocked)

    # ── Drivers ──────────────────────────────────────────────────────────────
    positive_drivers = _derive_positive_drivers(ranked_condition, simulation_result)
    negative_drivers = _derive_negative_drivers(ranked_condition, simulation_result)

    # ── Commercial context ───────────────────────────────────────────────────
    use_case_rationale = _GENERIC_RATIONALE
    suggested_dosage_pct = _GENERIC_DOSAGE
    key_risks = list(_GENERIC_RISKS)
    next_validation_steps = list(_GENERIC_VALIDATION)

    if commercial_mode:
        from modules.commercial.use_case_modes import get_mode
        mode = get_mode(commercial_mode)
        if mode is not None:
            use_case_rationale = mode.use_case_rationale
            suggested_dosage_pct = mode.suggested_dosage_pct
            key_risks = list(mode.key_risks)
            next_validation_steps = list(mode.next_validation_steps)

    # ── Recipe name ──────────────────────────────────────────────────────────
    enzyme_str = "→".join(e.replace("_", " ").title() for e in enzyme_ids)
    recipe_name = (
        f"{enzyme_str} | pH {cond.pH} | {cond.temperature_c}°C | {cond.hydrolysis_time_h}h"
    )
    if cond.heat_temperature_c:
        recipe_name += f" + {cond.heat_temperature_c}°C heat"
    if cond.sugar_type.value != "none":
        recipe_name += f" + {cond.sugar_type.value}"

    # ── Confidence ───────────────────────────────────────────────────────────
    confidence = ranked_condition.confidence if ranked_condition.confidence > 0 else 0.4
    uncertainty_reason = ranked_condition.uncertainty_reason or (
        "Predicted scores; see scoring_backend and the scorecard for model provenance. "
        "Time split between sequential enzyme steps is a heuristic approximation."
    )
    if n_enzymes > 1 and not cond.step_time_h:
        uncertainty_reason += (
            " Note: hydrolysis time is split equally between steps as a heuristic; "
            "real sequential hydrolysis requires separate time optimisation per step."
        )

    # ── Estimate DH from simulation ──────────────────────────────────────────
    predicted_dh_pct = simulation_result.degree_of_hydrolysis

    return ProcessRecipe(
        recipe_id=str(uuid.uuid4()),
        recipe_name=recipe_name,
        commercial_mode=commercial_mode,
        target_profile=target_profile or commercial_mode or "custom",
        source_type=source_type,
        source_name=source_name or simulation_result.source_name,
        steps=steps,
        heat_treatment=heat_treatment,
        sugar_addition=sugar_addition,
        debittering_strategy=cond.debittering_strategy.value,
        fractionation_cutoff_da=cond.fractionation_cutoff_da,
        # Real simulation outputs — NOT placeholders
        predicted_dh_pct=predicted_dh_pct,
        predicted_taste=simulation_result.taste_profile,
        predicted_safety=simulation_result.safety_profile,
        predicted_maillard=simulation_result.maillard_profile,
        predicted_volatile=simulation_result.volatile_profile,
        objective_score=ranked_condition.objective_score,
        ingredient_grade=grade,
        dominant_positive_drivers=positive_drivers,
        dominant_negative_drivers=negative_drivers,
        top_kokumi_peptides=simulation_result.top_kokumi_peptides[:5],
        top_umami_peptides=simulation_result.top_umami_peptides[:5],
        top_bitter_peptides=simulation_result.top_bitter_peptides[:5],
        confidence=confidence,
        uncertainty_reason=uncertainty_reason,
        use_case_rationale=use_case_rationale,
        suggested_dosage_pct=suggested_dosage_pct,
        key_risks=key_risks,
        next_validation_steps=next_validation_steps,
        created_at=datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        label="predicted recipe — all outcomes require experimental validation",
    )
