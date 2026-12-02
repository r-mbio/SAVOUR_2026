"""
SAVOUR — Protease Rules
JSON-driven protease registry with cleavage logic.
"""
from __future__ import annotations
import json
from pathlib import Path
from typing import Dict, List, Optional, Set
from dataclasses import dataclass, field


@dataclass
class ProteaseRule:
    id: str
    name: str
    type: str                          # endoprotease | exopeptidase_endopeptidase_complex | modifier
    cleavage_sites: List[str]          # residues recognised at the cleave_position side of the bond
    preferred_cleavage: List[str]
    forbidden_before: List[str]        # proline block etc.
    ph_optimum: float
    ph_range: List[float]
    temp_optimum_c: float
    temp_range_c: List[float]
    specificity: str
    bitterness_risk: str               # none|low|moderate|moderate_high|high
    dh_speed: str                      # slow|moderate|fast|na
    food_grade: bool
    notes: str
    references: List[str] = field(default_factory=list)
    cost_tier: int = 2                 # relative price class: 1 commodity food enzyme, 2 specialty/moderate, 3 research-grade or very expensive (NOT a price)
    cost_note: str = ""
    cleave_position: str = "P1"        # "P1" = cut after listed residue; "P1_prime" = cut before it (e.g. thermolysin-family)

    @property
    def is_modifier(self) -> bool:
        return self.type == "modifier"

    @property
    def is_exopeptidase(self) -> bool:
        return "exo" in self.type

    def ph_activity_factor(self, pH: float) -> float:
        """Gaussian-like pH activity factor (0-1)."""
        import math
        sigma = (self.ph_range[1] - self.ph_range[0]) / 4.0
        return math.exp(-0.5 * ((pH - self.ph_optimum) / sigma) ** 2)

    def temp_activity_factor(self, temp_c: float) -> float:
        """Trapezoidal temperature activity factor (0-1)."""
        lo, hi = self.temp_range_c
        opt = self.temp_optimum_c
        if temp_c < lo or temp_c > hi + 10:
            return 0.0
        if temp_c > hi:
            # inactivation zone
            return max(0.0, 1.0 - (temp_c - hi) / 10.0)
        if temp_c <= opt:
            return (temp_c - lo) / max(opt - lo, 1e-6)
        return 1.0

    def bitterness_risk_score(self) -> float:
        mapping = {"none": 0.0, "low": 0.2, "moderate": 0.5,
                   "moderate_high": 0.7, "high": 0.9}
        return mapping.get(self.bitterness_risk, 0.5)


_REGISTRY: Optional[Dict[str, ProteaseRule]] = None


def load_protease_registry(data_dir: Optional[Path] = None) -> Dict[str, ProteaseRule]:
    global _REGISTRY
    if _REGISTRY is not None:
        return _REGISTRY
    if data_dir is None:
        data_dir = Path(__file__).parent.parent.parent / "data" / "seed"
    # Prefer v2 (pure enzymes) over v1 (cocktails)
    path_v2 = data_dir / "proteases_v2.json"
    path_v1 = data_dir / "proteases.json"
    path = path_v2 if path_v2.exists() else path_v1
    with open(path) as f:
        raw = json.load(f)
    _REGISTRY = {}
    for p in raw["proteases"]:
        rule = ProteaseRule(
            id=p["id"], name=p["name"], type=p["type"],
            cleavage_sites=p["cleavage_sites"],
            preferred_cleavage=p["preferred_cleavage"],
            forbidden_before=p["forbidden_before"],
            ph_optimum=p["ph_optimum"], ph_range=p["ph_range"],
            temp_optimum_c=p["temp_optimum_c"], temp_range_c=p["temp_range_c"],
            specificity=p["specificity"], bitterness_risk=p["bitterness_risk"],
            dh_speed=p["dh_speed"], food_grade=p["food_grade"],
            notes=p["notes"], references=p.get("references", []),
            cost_tier=int(p.get("cost_tier", 2)), cost_note=p.get("cost_note", ""),
            cleave_position=p.get("cleave_position", "P1"),
        )
        _REGISTRY[rule.id] = rule
    return _REGISTRY


def get_protease(enzyme_id: str) -> ProteaseRule:
    registry = load_protease_registry()
    if enzyme_id not in registry:
        raise ValueError(f"Unknown enzyme: {enzyme_id}. Available: {list(registry.keys())}")
    return registry[enzyme_id]
