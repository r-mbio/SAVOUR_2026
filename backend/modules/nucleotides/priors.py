"""Parameter priors for the nucleotide pathway.

Every entry is (low, mode, high, evidence, note). Evidence tags:
  L  a number reported in the literature (source in the note)
  Q  the literature gives the direction or an order of magnitude only; the range is an assumption
  A  assumption, to be replaced by measurement
Ranges are sampled as triangular distributions by Latin hypercube, with common random numbers shared by all plans.
Rate constants are effective values (per gram of enzyme preparation per 100 g dry matter, per hour) and are NOT
catalytic constants: they absorb mass transfer, substrate form and inhibition, and must be calibrated on a real batch.
"""
from __future__ import annotations

from typing import Dict, List, Tuple

import numpy as np

PRIORS: Dict[str, Tuple[float, float, float, str, str]] = {
    # substrate
    "degradable":    (0.70, 0.83, 0.92, "L", "share of RNA that nuclease P1 can degrade to 5'-nucleotides: 83 % in a yeast patent example"),
    "f_A":           (0.23, 0.26, 0.29, "A", "adenine share of the RNA residues (yeast, mostly rRNA)"),
    "f_G":           (0.22, 0.27, 0.31, "A", "guanine share of the RNA residues"),
    "f_C":           (0.19, 0.22, 0.25, "A", "cytosine share; uracil is the remainder"),
    # access to the RNA (cell wall)
    "acc_none":      (0.05, 0.12, 0.25, "A", "share of RNA reachable with intact cells"),
    "acc_heat":      (0.35, 0.55, 0.75, "A", "share reachable after heat plasmolysis"),
    "acc_autolysis": (0.50, 0.70, 0.85, "A", "share reachable after autolysis (also lets endogenous phosphatase act)"),
    "acc_glucanase": (0.65, 0.80, 0.92, "A", "share reachable after beta-glucanase cell-wall lysis"),
    "acc_homog":     (0.80, 0.90, 0.96, "A", "share reachable after high-pressure homogenisation or bead milling"),
    # nuclease P1 (RNA -> 5'-NMP). Optimum 65 C, pH 5.3 for the recombinant enzyme; pH 4.0-8.0 tolerated
    "k_p1":          (2.0, 5.0, 12.0, "A", "effective rate constant of RNA degradation at 65 C and optimum pH, per g preparation per 100 g DM, per h (reference temperature 65 C; reported optima are 65-75 C)"),
    "pH_p1":         (5.0, 5.4, 5.9, "L", "pH optimum of nuclease P1: 5.3 recombinant, 5.5 native, 5.8 immobilised in the sources found (these disagree; the range covers all three)"),
    "w_p1":          (0.8, 1.2, 1.8, "Q", "half-width of the pH response of nuclease P1 (active pH 4.0-8.0 per supplier)"),
    "Ea_p1":         (40.0, 50.0, 65.0, "A", "activation energy of nuclease P1, kJ/mol"),
    "th_p1":         (6.0, 16.0, 40.0, "Q", "half-life of nuclease P1 at 65 C, h; suppliers advise below 60 C for long incubations"),
    "Ed_p1":         (200.0, 300.0, 400.0, "A", "activation energy of its thermal inactivation, kJ/mol (steep, sets how fast stability falls with T)"),
    # AMP deaminase (5'-AMP -> 5'-IMP)
    "k_ad":          (6.0, 12.0, 25.0, "A", "effective rate constant of AMP -> IMP at 50 C and optimum pH, per g preparation per 100 g DM, per h"),
    "pH_ad":         (5.0, 5.4, 5.8, "Q", "pH optimum of fungal AMP deaminase"),
    "w_ad":          (0.5, 0.8, 1.2, "A", "half-width of its pH response"),
    "Ea_ad":         (40.0, 60.0, 80.0, "A", "activation energy, kJ/mol"),
    "th_ad":         (6.0, 20.0, 60.0, "Q", "half-life of AMP deaminase at 50 C, h"),
    "Ed_ad":         (200.0, 300.0, 400.0, "A", "activation energy of its thermal inactivation, kJ/mol"),
    # 5'-phosphatase (NMP -> nucleoside): the loss mechanism
    "k_ph":          (0.5, 1.2, 2.5, "A", "effective rate constant of dephosphorylation at 50 C and optimum pH, per g-equivalent of phosphatase, per h"),
    "ph_endog":      (0.05, 0.20, 0.50, "A", "endogenous phosphatase present in the biomass, in g-equivalents per 100 g DM"),
    "contam_p1":     (0.02, 0.08, 0.25, "Q", "phosphatase activity carried by the nuclease P1 preparation, g-equivalents per g preparation"),
    "contam_ad":     (0.02, 0.10, 0.30, "Q", "phosphatase activity carried by the AMP deaminase preparation, g-equivalents per g preparation"),
    "pH_ph":         (4.6, 5.0, 5.6, "Q", "pH optimum of acid phosphatase"),
    "w_ph":          (0.8, 1.2, 1.8, "A", "half-width of its pH response"),
    "Ea_ph":         (40.0, 50.0, 65.0, "A", "activation energy, kJ/mol"),
    "th_ph":         (0.3, 1.0, 3.0, "Q", "half-life of the phosphatase at 65 C, h; heating is what removes it"),
    "Ed_ph":         (200.0, 300.0, 400.0, "A", "activation energy of its thermal inactivation, kJ/mol"),
}

NAMES: List[str] = list(PRIORS)


def _inv_tri(u: np.ndarray, a: float, c: float, b: float) -> np.ndarray:
    if b <= a:
        return np.full_like(u, a)
    fc = (c - a) / (b - a)
    return np.where(u < fc, a + np.sqrt(u * (b - a) * (c - a)), b - np.sqrt((1 - u) * (b - a) * (b - c)))


def sample(n: int, seed: int = 0, overrides: Dict[str, Tuple[float, float, float]] | None = None) -> Dict[str, np.ndarray]:
    """Latin-hypercube draw of n worlds; every plan is evaluated on the same draw."""
    rng = np.random.default_rng(seed)
    pri = dict(PRIORS)
    for k, (a, c, b) in (overrides or {}).items():
        pri[k] = (a, c, b, "A", "override")
    out = {}
    for k, (a, c, b, _, _) in pri.items():
        u = (rng.permutation(n) + rng.random(n)) / n
        out[k] = _inv_tri(u, a, c, b)
    out["f_U"] = np.clip(1.0 - out["f_A"] - out["f_G"] - out["f_C"], 0.10, 0.40)
    return out
