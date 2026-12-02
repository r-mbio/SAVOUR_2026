"""
SAVOUR — Volatile Predictor
Predicts relative volatile fingerprint from amino acid composition and Maillard conditions.
"""
from __future__ import annotations
from typing import Dict, List
from core.constants import STRECKER_PRECURSORS
from core.schemas import VolatileProfile


def predict_volatiles(
    peptides_aa_composition: Dict[str, float],
    maillard_profile,
    source_type: str = "custom",
    lox_risk: float = 0.3,
    target_profile: str = "balanced_savoury",
) -> VolatileProfile:
    """
    Predict volatile fingerprint from amino acid composition and Maillard profile.
    peptides_aa_composition: dict of {aa: fraction} from hydrolysate
    """
    # Strecker aldehydes from amino acids
    val_leu_ile = sum(peptides_aa_composition.get(aa, 0) for aa in "VLI")
    met_cys = sum(peptides_aa_composition.get(aa, 0) for aa in "MC")
    phe = peptides_aa_composition.get("F", 0)
    ala = peptides_aa_composition.get("A", 0)

    malty = min(1.0, val_leu_ile * 2.0 * maillard_profile.strecker_potential)
    brothy = min(1.0, met_cys * 3.0 * maillard_profile.strecker_potential + 0.1)
    sulfur = min(1.0, met_cys * 2.5 * maillard_profile.browning_score)
    floral = min(1.0, phe * 3.0 * maillard_profile.strecker_potential)
    caramel = min(1.0, maillard_profile.furan_potential * 0.8 + ala * 1.0)
    roasted = min(1.0, maillard_profile.pyrazine_potential * 0.9)
    meaty = min(1.0, brothy * 0.6 + roasted * 0.3 + sulfur * 0.1)
    nutty = min(1.0, maillard_profile.pyrazine_potential * 0.6)
    burnt = min(1.0, max(0, maillard_profile.browning_score - 0.7) * 3.0)

    # LOX/plant off-flavours
    beany = min(1.0, lox_risk * 0.8) if source_type in ("soy","pea","legume") else min(0.3, lox_risk * 0.4)
    grassy = min(1.0, lox_risk * 0.6) if source_type in ("soy","pea","legume") else 0.0
    rancid = min(1.0, lox_risk * 0.4)

    # Profile-specific adjustments
    if target_profile == "clean_umami":
        nutty = min(nutty, 0.2)
        burnt = min(burnt, 0.1)
    elif target_profile == "roasted_meaty":
        nutty = min(1.0, nutty * 1.3)
        roasted = min(1.0, roasted * 1.2)

    return VolatileProfile(
        brothy=round(brothy, 3), meaty=round(meaty, 3),
        roasted=round(roasted, 3), caramel=round(caramel, 3),
        malty=round(malty, 3), nutty=round(nutty, 3),
        sulfur=round(sulfur, 3), burnt=round(burnt, 3),
        green=round(grassy * 0.5, 3), beany=round(beany, 3),
        rancid=round(rancid, 3), floral=round(floral, 3),
    )
