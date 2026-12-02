"""
SAVOUR — Maillard Kinetics
Arrhenius-like and sigmoid heuristic models for Maillard reaction risk/desirability.
All outputs are RELATIVE RISK SCORES (0-1), NOT absolute concentrations.
"""
from __future__ import annotations
import math
from typing import Dict
from core.constants import MAILLARD_EA_BROWNING, MAILLARD_EA_ACRYLAMIDE, MAILLARD_EA_HMF
from core.constants import MAILLARD_R_GAS, MAILLARD_T_REF, SUGAR_REACTIVITY, STRECKER_PRECURSORS
from core.schemas import MaillardProfile


def _arrhenius(T_c: float, Ea: float) -> float:
    T = T_c + 273.15
    return math.exp(-Ea / MAILLARD_R_GAS * (1.0 / T - 1.0 / MAILLARD_T_REF))


def _sigmoid(x: float, k: float = 5.0, x0: float = 0.5) -> float:
    return 1.0 / (1.0 + math.exp(-k * (x - x0)))


def compute_maillard(
    temperature_c: float,
    time_min: float,
    water_activity: float,
    sugar_type: str,
    sugar_pct: float,
    asparagine_mg_g: float,
    lysine_mg_g: float,
    cysteine_mg_g: float,
    methionine_mg_g: float,
    pH: float = 6.5,
    protein_pct: float = 70.0,
    native_reducing_sugar_pct: float = 0.0,
) -> MaillardProfile:
    """
    Compute Maillard reaction profile for given process conditions.
    Returns MaillardProfile with relative risk/desirability scores.
    """
    if temperature_c is None or time_min is None:
        return MaillardProfile(
            maillard_desirability=0.0, browning_score=0.0, amadori_fraction=0.0,
            pyrazine_potential=0.0, furan_potential=0.0, strecker_potential=0.0,
            acrylamide_risk=0.0, hmf_risk=0.0, furfural_risk=0.0,
            cml_age_risk=0.0, lysine_retention=1.0,
        )

    T = temperature_c
    t_h = time_min / 60.0
    sugar_react = SUGAR_REACTIVITY.get(sugar_type.lower(), 0.0)
    # Added sugar plus the matrix's own reducing sugars (treated with glucose reactivity):
    # acrylamide/CML/browning do not require *added* sugar when the matrix already has some.
    sugar_factor = (sugar_pct / 100.0 * sugar_react
                    + native_reducing_sugar_pct / 100.0 * SUGAR_REACTIVITY.get("glucose", 0.5))

    # Arrhenius rate factors
    arr_brown = _arrhenius(T, MAILLARD_EA_BROWNING)
    arr_acryl = _arrhenius(T, MAILLARD_EA_ACRYLAMIDE)
    arr_hmf = _arrhenius(T, MAILLARD_EA_HMF)

    # Water activity: optimal Maillard at aw 0.4-0.7
    aw_factor = 1.0 - abs(water_activity - 0.55) / 0.55
    aw_factor = max(0.0, min(1.0, aw_factor))

    # pH factor: Maillard faster at higher pH
    ph_factor = _sigmoid(pH, k=1.5, x0=6.0)

    # Browning
    browning = min(1.0, arr_brown * t_h * sugar_factor * aw_factor * ph_factor * 2.0)

    # Amadori products (early Maillard)
    amadori = min(1.0, browning * 0.8 + sugar_factor * 0.2)

    # Pyrazines (roasted/nutty): require amino acids + sugar + heat
    aa_factor = min(1.0, (lysine_mg_g + cysteine_mg_g) / 100.0)
    pyrazine = min(1.0, arr_brown * t_h * sugar_factor * aa_factor * 1.5)

    # Furans (caramel/burnt): sugar degradation
    furan = min(1.0, arr_hmf * t_h * sugar_factor * 1.2)

    # Strecker aldehydes: from amino acid degradation
    strecker = min(1.0, arr_brown * t_h * (methionine_mg_g + cysteine_mg_g) / 50.0)

    # Acrylamide: high T + reducing sugar + asparagine
    acryl_precursor = min(1.0, asparagine_mg_g / 20.0) * sugar_factor
    acrylamide_risk = 0.0
    if T >= 120.0:
        acrylamide_risk = min(1.0, arr_acryl * t_h * acryl_precursor * 3.0)
    if T < 100.0:
        acrylamide_risk = 0.0

    # HMF: sugar + heat + acid conditions
    hmf_risk = min(1.0, arr_hmf * t_h * sugar_factor * (1.5 - ph_factor))

    # Furfural: pentose sugars + heat
    furfural_factor = sugar_factor * (1.0 if sugar_type.lower() in ("xylose", "ribose") else 0.3)
    furfural_risk = min(1.0, arr_hmf * t_h * furfural_factor * 1.2)

    # CML/AGE: lysine + sugar + heat
    cml_precursor = min(1.0, lysine_mg_g / 80.0) * sugar_factor
    cml_age_risk = min(1.0, arr_brown * t_h * cml_precursor * 2.0)

    # Lysine retention
    lysine_loss = min(0.8, cml_age_risk * 0.6 + browning * 0.2)
    lysine_retention = max(0.2, 1.0 - lysine_loss)

    # Maillard desirability: useful browning/pyrazines/strecker minus harmful
    desirability = min(1.0, (browning * 0.3 + pyrazine * 0.3 + strecker * 0.2 + furan * 0.1)
                       - acrylamide_risk * 0.5 - cml_age_risk * 0.3)
    desirability = max(0.0, desirability)

    return MaillardProfile(
        maillard_desirability=round(desirability, 3),
        browning_score=round(browning, 3),
        amadori_fraction=round(amadori, 3),
        pyrazine_potential=round(pyrazine, 3),
        furan_potential=round(furan, 3),
        strecker_potential=round(strecker, 3),
        acrylamide_risk=round(acrylamide_risk, 3),
        hmf_risk=round(hmf_risk, 3),
        furfural_risk=round(furfural_risk, 3),
        cml_age_risk=round(cml_age_risk, 3),
        lysine_retention=round(lysine_retention, 3),
    )
