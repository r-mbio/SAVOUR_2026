"""
SAVOUR — Agent Planner
Deterministic process planning from source + target profile.
"""
from __future__ import annotations
from typing import Dict, List, Optional
from core.schemas import FoodSource, ProcessCondition, TargetProfile, EnzymeID, SugarType


PROFILE_ENZYME_RECOMMENDATIONS: Dict[str, List[List[str]]] = {
    "clean_umami": [["trypsin"], ["alcalase", "aminopeptidase_n"]],
    "kokumi_mouthfulness": [["alcalase", "aminopeptidase_n"], ["trypsin", "carboxypeptidase_a"]],
    "balanced_savoury": [["alcalase", "aminopeptidase_n"], ["trypsin", "carboxypeptidase_a"]],
    "roasted_meaty": [["alcalase"], ["papain", "aminopeptidase_n"]],
    "low_beany_plant": [["alcalase", "aminopeptidase_n"], ["trypsin", "carboxypeptidase_a"]],
    "low_bitter_hydrolysate": [["alcalase", "aminopeptidase_n", "carboxypeptidase_a"], ["trypsin"]],
    "kokumi_umami_rich": [["trypsin", "aminopeptidase_n", "dipeptidase"], ["alcalase", "carboxypeptidase_a", "dipeptidase"]],
    "custom": [["alcalase", "aminopeptidase_n"]],
}


def plan_process(
    source: FoodSource,
    target_profile: str,
) -> Dict:
    """
    Generate a deterministic process plan with candidate conditions.
    Returns dict with recommended conditions, rationale, and warnings.
    """
    enzyme_seqs = PROFILE_ENZYME_RECOMMENDATIONS.get(target_profile, [["alcalase", "aminopeptidase_n"]])
    source_type = source.source_type.value
    comp = source.composition

    # pH recommendation
    if target_profile == "clean_umami":
        ph = 7.0
    elif source_type in ("soy", "pea", "legume"):
        ph = 8.0  # Alcalase optimal
    else:
        ph = 7.0

    # Temperature
    temp = 55.0

    # Heat treatment
    heat_temp = None
    heat_time = None
    sugar_type = SugarType.NONE
    sugar_pct = 0.0

    if target_profile in ("roasted_meaty", "balanced_savoury"):
        heat_temp = 130.0
        heat_time = 20.0
        sugar_type = SugarType.GLUCOSE
        sugar_pct = 1.5

    # Protein-Glutaminase for wheat/high-Gln sources: deamidates the intact gluten
    # matrix BEFORE proteolysis (the standard industrial pretreatment — see
    # protein_glutaminase's registry notes), so it must be prepended to enzyme_seqs,
    # not just recorded via the (unread downstream) glutaminase_enabled flag.
    glutaminase = source_type == "wheat_gluten" and target_profile in ("clean_umami", "balanced_savoury")

    conditions = []
    for enzymes in enzyme_seqs:
        enzyme_sequence = [EnzymeID(e) for e in enzymes]
        if glutaminase:
            enzyme_sequence = [EnzymeID.PROTEIN_GLUTAMINASE] + enzyme_sequence
        conditions.append(ProcessCondition(
            enzyme_sequence=enzyme_sequence,
            pH=ph, temperature_c=temp, hydrolysis_time_h=4.0,
            heat_temperature_c=heat_temp, heat_time_min=heat_time,
            sugar_type=sugar_type, sugar_pct=sugar_pct,
            glutaminase_enabled=glutaminase,
        ))

    warnings = []
    if source_type in ("soy", "pea", "legume"):
        warnings.append("High LOX risk source: consider heat pretreatment to inactivate LOX before hydrolysis.")
    if comp.fat_pct > 8.0:
        warnings.append("High fat content: lipid oxidation may contribute to off-flavours.")
    if comp.asparagine_mg_g > 10.0 and heat_temp and heat_temp > 130.0:
        warnings.append("High asparagine + heat treatment: acrylamide risk elevated.")

    return {
        "recommended_conditions": conditions,
        "rationale": f"Process plan for {source.name} targeting {target_profile}. "
                     f"Enzyme sequence selected based on source type and target profile.",
        "warnings": warnings,
        "glutaminase_recommended": glutaminase,
    }
