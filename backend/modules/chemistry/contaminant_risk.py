"""
SAVOUR — Contaminant Risk
Aggregates process contaminant risk scores.
"""
from __future__ import annotations
from typing import Dict
from core.safety_limits import (
    ACRYLAMIDE_HIGH_RISK_SCORE, HMF_HIGH_RISK_SCORE,
    MCPD_HIGH_RISK_SCORE, CML_HIGH_RISK_SCORE, PAH_HCA_TRIGGER_TEMP_C,
)


def compute_contaminant_risk(
    maillard_profile,
    acid_hydrolysis_enabled: bool,
    fat_pct: float,
    salt_pct: float,
    heat_temperature_c: float = None,
    heat_time_min: float = None,
    source_type: str = "custom",
    hydrolysis_pH: float = None,
    hydrolysis_temperature_c: float = None,
) -> Dict:
    acrylamide_risk = maillard_profile.acrylamide_risk
    hmf_risk = maillard_profile.hmf_risk
    furfural_risk = maillard_profile.furfural_risk
    cml_age_risk = maillard_profile.cml_age_risk

    # 3-MCPD: acid hydrolysis + chloride + lipids/glycerol
    mcpd_risk = 0.0
    if acid_hydrolysis_enabled:
        chloride_factor = min(1.0, salt_pct / 5.0)
        fat_factor = min(1.0, fat_pct / 10.0)
        mcpd_risk = min(1.0, 0.5 + chloride_factor * 0.3 + fat_factor * 0.2)
        if hydrolysis_pH is not None and hydrolysis_temperature_c is not None:
            # Use the pH/temperature-aware model as well and keep the more conservative value.
            from modules.chemistry.acid_hydrolysis_risk import assess_acid_hydrolysis_risk
            detailed = assess_acid_hydrolysis_risk(
                True, hydrolysis_pH, hydrolysis_temperature_c, fat_pct, salt_pct
            )["mcpd_risk"]
            mcpd_risk = max(mcpd_risk, detailed)

    # PAH/HCA: high dry heat + meat
    hca_pah_risk = 0.0
    if heat_temperature_c and heat_temperature_c >= PAH_HCA_TRIGGER_TEMP_C:
        if source_type in ("meat", "fish"):
            hca_pah_risk = min(1.0, (heat_temperature_c - PAH_HCA_TRIGGER_TEMP_C) / 50.0)

    flags = []
    if acrylamide_risk >= ACRYLAMIDE_HIGH_RISK_SCORE:
        flags.append(f"HIGH acrylamide risk (score {acrylamide_risk:.2f}): high heat + reducing sugar + asparagine")
    if mcpd_risk >= MCPD_HIGH_RISK_SCORE:
        flags.append(f"HIGH 3-MCPD risk (score {mcpd_risk:.2f}): acid hydrolysis + chloride + lipids")
    if hca_pah_risk > 0.3:
        flags.append(f"PAH/HCA risk (score {hca_pah_risk:.2f}): high dry heat + meat/fish source")

    return {
        "acrylamide_risk": round(acrylamide_risk, 3),
        "hmf_risk": round(hmf_risk, 3),
        "furfural_risk": round(furfural_risk, 3),
        "cml_age_risk": round(cml_age_risk, 3),
        "mcpd_risk": round(mcpd_risk, 3),
        "hca_pah_risk": round(hca_pah_risk, 3),
        "flags": flags,
    }
