"""
SAVOUR — LOX Off-Flavour Module
"""
from __future__ import annotations
from typing import Dict
from core.constants import LOX_SOURCE_RISK


def compute_lox_risk(
    source_type: str,
    fat_pct: float,
    lox_risk_override: float = None,
    heat_pretreatment: bool = False,
    moisture_pct: float = 10.0,
) -> Dict:
    base_lox = lox_risk_override if lox_risk_override is not None else LOX_SOURCE_RISK.get(source_type, 0.3)
    fat_factor = min(1.0, fat_pct / 5.0)   # saturates at 5% fat
    heat_factor = 0.2 if heat_pretreatment else 1.0
    moisture_factor = min(1.0, moisture_pct / 15.0)
    lox_activity = base_lox * fat_factor * heat_factor * moisture_factor

    hexanal_risk = min(1.0, lox_activity * 1.2)
    pentanal_risk = min(1.0, lox_activity * 0.8)
    octenol_risk = min(1.0, lox_activity * 0.9)
    pentylfuran_risk = min(1.0, lox_activity * 0.7)
    methoxypyrazine_risk = min(1.0, base_lox * 0.5)

    beany = min(1.0, (hexanal_risk + octenol_risk + pentylfuran_risk) / 3.0)
    grassy = min(1.0, (hexanal_risk + pentanal_risk) / 2.0 * 0.8)
    rancid = min(1.0, lox_activity * 0.6)

    return {
        "lox_activity": round(lox_activity, 3),
        "beany_risk": round(beany, 3),
        "grassy_risk": round(grassy, 3),
        "rancid_risk": round(rancid, 3),
        "hexanal_risk": round(hexanal_risk, 3),
        "pentanal_risk": round(pentanal_risk, 3),
        "octenol_risk": round(octenol_risk, 3),
        "pentylfuran_risk": round(pentylfuran_risk, 3),
        "methoxypyrazine_risk": round(methoxypyrazine_risk, 3),
        "notes": "Relative risk scores. Requires GC-MS validation.",
    }
