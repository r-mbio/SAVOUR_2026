"""Flavour target presets and weight resolution."""
from __future__ import annotations
from typing import Dict, List, Optional, Tuple

from core.discovery_schemas import TASTE_AXES

PRESETS: Dict[str, Dict] = {
    "umami": {
        "weights": {"umami": 1.0},
        "description": "Clean umami (T1R1/T1R3): acidic / Glu-Asp rich short peptides, low bitterness.",
    },
    "kokumi": {
        "weights": {"kokumi": 1.0},
        "description": "Kokumi (CaSR): gamma-Glu-like and glutathione-like peptides, mouthfulness, continuity.",
    },
    "umami_kokumi": {
        "weights": {"umami": 0.5, "kokumi": 0.5},
        "description": "Combined umami + kokumi savoury depth with minimal bitterness.",
    },
    "meaty": {
        "weights": {"meaty": 0.5, "umami": 0.25, "kokumi": 0.25},
        "description": ("Meaty / beefy: umami + kokumi backbone, Cys/Met (Maillard thiol precursor) content "
                        "and similarity to the reported beefy-meaty peptide KGDEESLA. 'meaty' is a heuristic "
                        "precursor-potential score, not a measured aroma."),
        "wants_heat": True,
        "sulfur_ok": True,
    },
    "brothy": {
        "weights": {"brothy": 0.5, "umami": 0.3, "kokumi": 0.2},
        "description": "Brothy / soup-like: Met/Cys-containing umami peptides (methional-type notes).",
        "wants_heat": True,
        "sulfur_ok": True,
    },
    "mouthfulness": {
        "weights": {"mouthfulness": 0.5, "kokumi": 0.5},
        "description": "Body, thickness and continuity (low-salt savoury enhancers).",
    },
    "sweet": {
        "weights": {"sweet": 1.0},
        "description": "Sweet-tasting peptides (T1R2/T1R3).",
    },
}


def list_targets() -> List[Dict]:
    return [{"name": k, "weights": v["weights"], "description": v["description"],
             "axes": list(TASTE_AXES)} for k, v in PRESETS.items()]


def resolve_target(name: str, custom_weights: Optional[Dict[str, float]]) -> Tuple[Dict[str, float], Dict]:
    """Return (normalised weights over TASTE_AXES, flags).

    flags: sulfur_ok (Cys/Met content is wanted, not an off-note) and wants_heat
    (a Maillard heat step may help build the flavour).
    """
    if custom_weights:
        raw = {k: float(v) for k, v in custom_weights.items() if v > 0}
        flags = {"sulfur_ok": any(k in raw for k in ("meaty", "brothy")),
                 "wants_heat": any(k in raw for k in ("meaty", "brothy"))}
    else:
        if name not in PRESETS:
            raise ValueError(f"Unknown target '{name}'. Presets: {sorted(PRESETS)}; or pass taste_weights.")
        preset = PRESETS[name]
        raw = dict(preset["weights"])
        flags = {"sulfur_ok": bool(preset.get("sulfur_ok")), "wants_heat": bool(preset.get("wants_heat"))}
    total = sum(raw.values())
    if total <= 0:
        raise ValueError("Target weights must contain a positive value.")
    return {k: v / total for k, v in raw.items()}, flags
