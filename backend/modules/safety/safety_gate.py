"""
SAVOUR — Safety Gate
Aggregates all safety signals into a grade (A-F) and blocks unsafe recommendations.

Overall risk is the maximum of the weighted components (see
core.safety_limits.SAFETY_COMPONENT_WEIGHTS). Separately, regulated contaminant
components (acrylamide, 3-MCPD, HCA/PAH, HMF) block on their own once they reach
their HIGH score, so a single dominant hazard cannot be hidden by a low weight.
"""
from __future__ import annotations
from typing import Dict, List, Optional
from core.schemas import SafetyProfile, SafetyGrade
from core.safety_limits import (
    SAFETY_BLOCK_THRESHOLD, SAFETY_COMPONENT_WEIGHTS, SAFETY_HARD_BLOCK_AT_HIGH,
    ACRYLAMIDE_HIGH_RISK_SCORE, HMF_HIGH_RISK_SCORE,
    MCPD_HIGH_RISK_SCORE, CML_HIGH_RISK_SCORE,
    HCA_PAH_HIGH_RISK_SCORE, TOXICITY_HIGH_RISK_SCORE,
    LYSINE_RETENTION_CONCERN_THRESHOLD,
)


def _grade(risk: float) -> SafetyGrade:
    if risk < 0.2: return SafetyGrade.A
    if risk < 0.4: return SafetyGrade.B
    if risk < 0.6: return SafetyGrade.C
    if risk < SAFETY_BLOCK_THRESHOLD: return SafetyGrade.D
    return SafetyGrade.F


def evaluate_safety(
    maillard_profile,
    contaminant_risk: Dict,
    lox_risk: Dict,
    volatile_profile,
    peptide_toxicity_risk: float = 0.0,
    allergenicity_risk: float = 0.0,
    acid_hydrolysis_enabled: bool = False,
    source_type: str = "custom",
) -> SafetyProfile:
    """
    Aggregate all safety signals into a SafetyProfile with grade and block status.

    peptide_toxicity_risk must be the worst case over the peptide pool (a mean would dilute one
    hazardous peptide to ~0). allergenicity_risk is the abundance share of flagged peptides among
    the screenable ones (allergen exposure depends on how much epitope-bearing material exists).
    """
    flags: List[str] = []
    block_reasons: List[str] = []

    acrylamide = contaminant_risk.get("acrylamide_risk", 0.0)
    hmf = contaminant_risk.get("hmf_risk", 0.0)
    furfural = contaminant_risk.get("furfural_risk", 0.0)
    cml = contaminant_risk.get("cml_age_risk", 0.0)
    mcpd = contaminant_risk.get("mcpd_risk", 0.0)
    hca_pah = contaminant_risk.get("hca_pah_risk", 0.0)
    lysine_ret = maillard_profile.lysine_retention

    # Collect flags
    if acrylamide >= ACRYLAMIDE_HIGH_RISK_SCORE:
        flags.append(f"HIGH acrylamide risk ({acrylamide:.2f}): reduce heat temperature, sugar, or asparagine")
    if hmf >= HMF_HIGH_RISK_SCORE:
        flags.append(f"HIGH HMF risk ({hmf:.2f}): reduce heat time/temperature or sugar")
    if mcpd >= MCPD_HIGH_RISK_SCORE:
        flags.append(f"HIGH 3-MCPD risk ({mcpd:.2f}): acid hydrolysis not recommended")
    if cml >= CML_HIGH_RISK_SCORE:
        flags.append(f"HIGH CML/AGE risk ({cml:.2f}): significant lysine loss and AGE formation")
    if lysine_ret < LYSINE_RETENTION_CONCERN_THRESHOLD:
        flags.append(f"Lysine retention concern ({lysine_ret:.0%}): nutritional quality impact")
    if lox_risk.get("beany_risk", 0) > 0.6:
        flags.append(f"HIGH beany/LOX risk ({lox_risk['beany_risk']:.2f}): soy/pea LOX + lipid oxidation")
    if volatile_profile.burnt > 0.7:
        flags.append(f"HIGH burnt volatile risk ({volatile_profile.burnt:.2f}): reduce heat time/temperature")
    if peptide_toxicity_risk >= TOXICITY_HIGH_RISK_SCORE:
        flags.append(f"HIGH peptide toxicity screening flag ({peptide_toxicity_risk:.2f}): requires experimental validation")
    elif peptide_toxicity_risk > 0.25:
        flags.append(f"Peptide toxicity screening flag ({peptide_toxicity_risk:.2f}): requires experimental validation")
    if allergenicity_risk > 0.0:
        flags.append(f"Allergenicity screening flag: {allergenicity_risk:.0%} of screenable peptide mass shares a "
                     "contiguous allergen 6-mer; declare the allergen source and run a validated assessment")
    if acid_hydrolysis_enabled:
        flags.append("ACID HYDROLYSIS ENABLED: 3-MCPD risk present. Enzymatic hydrolysis strongly recommended.")
    flags.extend(contaminant_risk.get("flags", []))
    # Preserve order, drop duplicates (contaminant_risk emits some of the same flags)
    flags = list(dict.fromkeys(flags))

    components = {
        "acrylamide": acrylamide,
        "mcpd": mcpd,
        "hca_pah": hca_pah,
        "cml_age": cml,
        "hmf": hmf,
        "furfural": furfural,
        "peptide_toxicity": peptide_toxicity_risk,
        "allergenicity": allergenicity_risk,
        "lysine_loss": 1.0 - lysine_ret,
    }
    weighted = {k: v * SAFETY_COMPONENT_WEIGHTS[k] for k, v in components.items()}
    dominant = max(weighted, key=weighted.get)
    overall = min(1.0, max(0.0, weighted[dominant]))

    hard_high = {
        "acrylamide": ACRYLAMIDE_HIGH_RISK_SCORE,
        "mcpd": MCPD_HIGH_RISK_SCORE,
        "hca_pah": HCA_PAH_HIGH_RISK_SCORE,
        "hmf": HMF_HIGH_RISK_SCORE,
    }
    for name in SAFETY_HARD_BLOCK_AT_HIGH:
        if components[name] >= hard_high[name]:
            block_reasons.append(f"{name} risk {components[name]:.2f} >= block threshold {hard_high[name]:.2f}")
    if overall >= SAFETY_BLOCK_THRESHOLD:
        block_reasons.append(f"overall risk {overall:.2f} (dominated by {dominant}) >= {SAFETY_BLOCK_THRESHOLD:.2f}")
    block_reasons = list(dict.fromkeys(block_reasons))

    blocked = bool(block_reasons)
    if blocked:
        overall = max(overall, SAFETY_BLOCK_THRESHOLD)
    grade = _grade(overall)

    return SafetyProfile(
        acrylamide_risk=round(acrylamide, 3),
        hmf_risk=round(hmf, 3),
        furfural_risk=round(furfural, 3),
        cml_age_risk=round(cml, 3),
        lysine_retention=round(lysine_ret, 3),
        mcpd_risk=round(mcpd, 3),
        hca_pah_risk=round(hca_pah, 3),
        peptide_toxicity_risk=round(peptide_toxicity_risk, 3),
        allergenicity_risk=round(allergenicity_risk, 3),
        overall_safety_risk=round(overall, 3),
        safety_grade=grade,
        safety_flags=flags,
        blocked=blocked,
        block_reasons=block_reasons,
    )
