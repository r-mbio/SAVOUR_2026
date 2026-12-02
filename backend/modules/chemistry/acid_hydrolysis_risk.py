"""
SAVOUR — Acid Hydrolysis Risk
Flags 3-MCPD/chloropropanol risk for acid hydrolysis mode.
Acid hydrolysis is DISABLED by default and strongly discouraged.
"""
from __future__ import annotations
from typing import Dict


def assess_acid_hydrolysis_risk(
    enabled: bool,
    pH: float,
    temperature_c: float,
    fat_pct: float,
    salt_pct: float,
    chloride_pct: float = None,
) -> Dict:
    if not enabled:
        return {
            "enabled": False,
            "mcpd_risk": 0.0,
            "recommendation": "Enzymatic hydrolysis recommended as safer default.",
            "flags": [],
        }

    # Risk increases with: low pH, high T, high fat, high chloride
    ph_factor = max(0.0, (3.0 - pH) / 1.5) if pH < 3.0 else 0.0
    temp_factor = min(1.0, (temperature_c - 80.0) / 40.0) if temperature_c > 80.0 else 0.0
    fat_factor = min(1.0, fat_pct / 10.0)
    cl_factor = min(1.0, (salt_pct if chloride_pct is None else chloride_pct) / 5.0)

    mcpd_risk = min(1.0, 0.4 + ph_factor * 0.2 + temp_factor * 0.2 + fat_factor * 0.1 + cl_factor * 0.1)

    flags = [
        "ACID HYDROLYSIS ENABLED: 3-MCPD/chloropropanol risk is present.",
        f"3-MCPD risk score: {mcpd_risk:.2f} (EU limit: 20 µg/kg in acid-HVP).",
        "Enzymatic hydrolysis is strongly recommended as a safer alternative.",
    ]
    if fat_pct > 5.0:
        flags.append("High fat content increases glycerol/lipid precursor availability for 3-MCPD formation.")
    if salt_pct > 2.0:
        flags.append("High salt/chloride content increases 3-MCPD formation risk.")

    return {
        "enabled": True,
        "mcpd_risk": round(mcpd_risk, 3),
        "recommendation": "Switch to enzymatic hydrolysis to eliminate 3-MCPD risk.",
        "flags": flags,
    }
