"""
SAVOUR — Peptide Abundance
Heuristic abundance estimation based on enzyme kinetics and sequence properties.

enzyme_substrate_ratio default is 2.0 (% w/w) per project spec.
"""
from __future__ import annotations
from typing import List, Optional
from modules.hydrolysis.hydrolysis_engine import RawPeptide
from modules.hydrolysis.kinetic_hydrolysis import estimate_dh


def estimate_abundance(
    peptides: List[RawPeptide],
    enzyme_ids: List[str],
    pH: float,
    temperature_c: float,
    time_h: float,
    enzyme_substrate_ratio: float = 2.0,
    step_pH: Optional[List[float]] = None,
    step_temperature_c: Optional[List[float]] = None,
) -> List[RawPeptide]:
    """
    Refine abundance estimates using kinetic DH and peptide properties.

    Parameters
    ----------
    peptides : list of RawPeptide
    enzyme_ids : list of enzyme ID strings
    pH : float
    temperature_c : float
    time_h : float
    enzyme_substrate_ratio : float
        E/S ratio as % (w/w). Default 2.0. Higher E/S → higher DH → higher abundance.
    step_pH, step_temperature_c : optional per-enzyme pH/temperature overrides for
        multi-enzyme cascades — see kinetic_hydrolysis.simulate_kinetics().

    Returns
    -------
    Peptides with updated abundance values (0–1, relative), sorted descending.
    """
    # B2: pass E/S ratio to estimate_dh so abundance reflects E/S effect
    dh = estimate_dh(
        enzyme_ids, pH, temperature_c, time_h,
        enzyme_substrate_ratio=enzyme_substrate_ratio,
        step_pH=step_pH, step_temperature_c=step_temperature_c,
    )
    dh_factor = min(1.0, dh / 50.0)

    for p in peptides:
        # Short peptides accumulate faster at high DH
        length_factor = 1.0 / (1.0 + max(0, len(p.sequence) - 6) * 0.08)
        p.abundance = round(min(1.0, p.abundance * dh_factor * length_factor), 4)

    return sorted(peptides, key=lambda x: x.abundance, reverse=True)
