"""Taste thresholds and potency priors for the mixture scorer.

(low, mode, high, evidence, note); concentrations in g per 100 g of food or solution (about g/100 mL) unless the name says mM.
Evidence tags: L literature number, Q literature direction or order of magnitude only, A assumption (my recollection or a placeholder).
Thresholds vary several-fold between people and methods, so they are sampled, not fixed. Values marked A must be replaced
with a panel measurement for the product before any number is quoted.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np

from modules.nucleotides.priors import _inv_tri

THRESHOLDS: Dict[str, Tuple[float, float, float, str, str]] = {
    "msg":        (0.005, 0.030, 0.060, "L", "recognition threshold of MSG, 0.03 % by weight in water (Maga 1983, cited in a umami reference); individuals range about 0.2-3 mM (0.003-0.05 %) in a 254-person study"),
    "imp":        (0.004, 0.012, 0.030, "L", "recognition threshold of IMP, 0.012 % (same source); range is assumed"),
    "gmp":        (0.001, 0.0035, 0.010, "L", "recognition threshold of GMP, 0.0035 % (same source); range is assumed"),
    "nacl":       (0.10, 0.20, 0.35, "A", "recognition threshold of NaCl in water; recalled order of magnitude, not looked up"),
    "bitter_aa_mM": (3.0, 10.0, 30.0, "A", "recognition threshold of a bitter free amino acid (Phe, Leu, Ile, Trp, Met, Tyr, Val, His, Arg, Lys), mM; order of magnitude only"),
    "sweet_aa_mM":  (10.0, 30.0, 100.0, "A", "recognition threshold of a sweet free amino acid (Gly, Ala, Ser, Thr, Pro), mM"),
    "pep_umami_mM": (0.3, 3.0, 30.0, "A", "umami threshold of an umami-active peptide, mM; reported values span roughly 0.1-10 mM"),
    "pep_bitter_mM": (0.05, 1.0, 10.0, "A", "bitter threshold of a bitter peptide, mM"),
    "kokumi_pep": (0.0001, 0.0005, 0.002, "Q", "effective level of a gamma-glutamyl peptide: 5 ppm of gamma-Glu-Val-Gly raised umami and mouthfulness in chicken consomme (Flavour 2015); glutathione is about 12.8 times weaker"),
}

# bitterness potency of free amino acids relative to the group threshold (1 = at the threshold concentration of the group)
BITTER_AA = {"W": 1.5, "F": 1.0, "L": 1.0, "I": 1.0, "M": 1.0, "Y": 0.7, "V": 0.6, "R": 0.8, "H": 0.5, "K": 0.5}
SWEET_AA = {"G": 1.0, "A": 1.0, "S": 1.0, "T": 1.0, "P": 1.0}
RUC_ASP = 0.077                      # relative umami concentration of aspartate (Yamaguchi)
GLU_TO_MSG = 169.11 / 147.13         # free glutamate to monosodium glutamate, by mass
AA_MW = {"A": 89.09, "R": 174.20, "N": 132.12, "D": 133.10, "C": 121.16, "E": 147.13, "Q": 146.15, "G": 75.07, "H": 155.16, "I": 131.17,
         "L": 131.17, "K": 146.19, "M": 149.21, "F": 165.19, "P": 115.13, "S": 105.09, "T": 119.12, "W": 204.23, "Y": 181.19, "V": 117.15}


CALIBRATED_PATH = Path(__file__).resolve().parents[2] / "data" / "seed" / "thresholds_calibrated.json"


def load_calibrated(path: Optional[Path] = None) -> Dict[str, np.ndarray]:
    """Panel-measured threshold posteriors (written by scripts/fit_panel.py): key -> samples. Empty when no panel has been fitted."""
    p = Path(path) if path else CALIBRATED_PATH
    if not p.exists():
        return {}
    d = json.loads(p.read_text())
    return {k: np.asarray(v["samples"], dtype=float) for k, v in d.get("thresholds", {}).items() if k in THRESHOLDS}


def sample_thresholds(n: int, seed: int = 0, calibration_path: Optional[Path] = None) -> Dict[str, np.ndarray]:
    """Threshold draws: the panel posterior where one has been fitted, the evidence-tagged prior otherwise."""
    rng = np.random.default_rng(seed)
    out = {}
    for k, (a, c, b, _, _) in THRESHOLDS.items():
        u = (rng.permutation(n) + rng.random(n)) / n
        out[k] = _inv_tri(u, a, c, b)
    for k, samples in load_calibrated(calibration_path).items():
        out[k] = rng.choice(samples, size=n, replace=True)
    return out


def modal_thresholds() -> Dict[str, np.ndarray]:
    return {k: np.array([v[1]]) for k, v in THRESHOLDS.items()}
