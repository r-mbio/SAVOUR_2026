"""
SAVOUR — Agent Critic
Challenges recommendations and identifies weak assumptions.
"""
from __future__ import annotations
from typing import Dict, List
from core.schemas import SimulationResult


def critique(result: SimulationResult, source_composition_complete: bool = True) -> Dict:
    concerns: List[str] = []
    suggestions: List[str] = []

    sp = result.safety_profile
    tp = result.taste_profile

    if sp.blocked:
        concerns.append("BLOCKED by the safety screen: " + "; ".join(sp.block_reasons or ["see safety flags"]))
    for w in (result.scoring_warnings or [])[:3]:
        concerns.append(w)
    if sp.overall_safety_risk > 0.5 and not sp.blocked:
        concerns.append(f"Safety risk is elevated ({sp.overall_safety_risk:.2f}). Review safety flags before proceeding.")
    if tp.bitter > 0.6:
        concerns.append(f"High predicted bitterness ({tp.bitter:.2f}). Consider exopeptidase debittering or MW cutoff.")
    if tp.beany > 0.5:
        concerns.append(f"High beany/LOX risk ({tp.beany:.2f}). Heat pretreatment to inactivate LOX is recommended.")
    if tp.kokumi < 0.3 and tp.umami < 0.3:
        concerns.append("Both kokumi and umami scores are low. Review enzyme selection and source composition.")
    if not source_composition_complete:
        concerns.append("Incomplete source composition: LOX risk, nucleotide level, and asparagine not provided. Predictions may be inaccurate.")
        suggestions.append("Provide fat%, asparagine, nucleotide level, and LOX risk for more accurate predictions.")

    if tp.kokumi > 0.6:
        suggestions.append("High kokumi predicted: validate with CaSR reporter assay or trained sensory panel.")
    if sp.acrylamide_risk > 0.4:
        suggestions.append("Measure acrylamide by LC-MS/MS to validate risk prediction.")
    if len(result.top_bitter_peptides) > 5:
        suggestions.append("Multiple bitter peptides predicted: run exopeptidase debittering and compare sensory bitterness.")

    next_experiment = "Run Alcalase→Aminopeptidase N sequential hydrolysis at optimised pH/T and measure DH% by OPA method."
    if sp.acrylamide_risk > 0.4:
        next_experiment = "Reduce heat temperature to <120°C or eliminate reducing sugar, then re-simulate."

    return {
        "concerns": concerns,
        "suggestions": suggestions,
        "next_experiment": next_experiment,
        "confidence": "moderate" if len(concerns) < 3 else "low",
    }
