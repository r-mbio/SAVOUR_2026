"""
SAVOUR — Kinetic Hydrolysis Model
ODE-like simulation of peptide abundance over time.
All outputs are relative scores, NOT absolute concentrations.
"""
from __future__ import annotations
import math
from typing import Dict, List, Optional, Tuple
from dataclasses import dataclass

from modules.hydrolysis.protease_rules import get_protease


@dataclass
class KineticPoint:
    time_h: float
    dh_pct: float          # degree of hydrolysis %
    bitterness_index: float  # relative bitterness risk (0-1)
    yield_index: float       # relative peptide yield (0-1)
    activity: float          # enzyme activity factor (0-1)


# intrinsic relative hydrolysis rate from the registry's dh_speed (heuristic)
_SPEED = {"fast": 1.0, "moderate": 0.7, "slow": 0.5, "na": 0.0}


def _arrhenius_factor(temp_c: float, ea_kj: float = 50.0, t_ref_c: float = 55.0) -> float:
    """Relative rate factor vs reference temperature using Arrhenius equation."""
    R = 8.314e-3  # kJ/(mol·K)
    T = temp_c + 273.15
    T_ref = t_ref_c + 273.15
    return math.exp(-ea_kj / R * (1.0 / T - 1.0 / T_ref))


def _inactivation_factor(temp_c: float, time_h: float, temp_max: float) -> float:
    """Enzyme inactivation: sigmoid decay above temp_max."""
    if temp_c <= temp_max:
        return 1.0
    excess = temp_c - temp_max
    k_inact = 0.5 * excess / 10.0  # per hour
    return math.exp(-k_inact * time_h)


def _es_ratio_factor(enzyme_substrate_ratio: float) -> float:
    """
    Scale reaction rate by enzyme-to-substrate ratio.
    Reference E/S = 2.0% (w/w) → factor 1.0 (neutral).
    Linear scaling capped at 2× to avoid unrealistic DH at very high E/S.
    Minimum factor 0.1 to avoid zero at very low E/S.

    Expected behaviour:
        E/S 0.5 → factor 0.25  (slower hydrolysis)
        E/S 2.0 → factor 1.0   (reference / neutral)
        E/S 4.0 → factor 2.0   (faster hydrolysis, capped)
    """
    if enzyme_substrate_ratio <= 0:
        return 0.1
    return max(0.1, min(2.0, enzyme_substrate_ratio / 2.0))


def simulate_kinetics(
    enzyme_ids: List[str],
    pH: float,
    temperature_c: float,
    max_time_h: float = 8.0,
    n_points: int = 20,
    substrate_concentration: float = 1.0,
    enzyme_substrate_ratio: float = 2.0,
    step_pH: Optional[List[float]] = None,
    step_temperature_c: Optional[List[float]] = None,
) -> List[KineticPoint]:
    """
    Simulate DH% and bitterness index over time for given enzyme/condition.

    Parameters
    ----------
    enzyme_ids : list of enzyme identifiers
    pH : reaction pH (used for every enzyme unless step_pH overrides it)
    temperature_c : reaction temperature (°C); same fallback rule as step_pH
    max_time_h : total simulation time (hours)
    n_points : number of time points to return
    substrate_concentration : relative substrate concentration (unused, reserved)
    enzyme_substrate_ratio : E/S ratio (% w/w). Default 2.0% (industry reference).
        Higher E/S → faster hydrolysis (linear, capped at 2× vs reference 2.0%).
        E/S 0.5 < E/S 2.0 < E/S 4.0 for DH at non-saturating times.
    step_pH, step_temperature_c : optional per-enzyme pH/temp, same length and order
        as enzyme_ids. Without this, a multi-enzyme cascade with far-apart optima
        (e.g. Pepsin pH 2 + Trypsin pH 8) would have every enzyme's activity factor
        evaluated at one shared pH that may suit neither — e.g. pH 5, where both are
        nearly inactive — even though in practice such a cascade implies a
        neutralisation/adjustment step in between. When provided, each enzyme's own
        ph_activity_factor/temp_activity_factor is evaluated at its own condition.

    Returns list of KineticPoint at evenly spaced time intervals.
    """
    points: List[KineticPoint] = []
    dt = max_time_h / n_points

    # Per-enzyme kinetics. Each enzyme's rate is evaluated at ITS OWN pH/temperature (per-step values
    # when given), relative to ITS OWN optimum: a 37 °C enzyme at 37 °C runs at full speed rather than
    # being penalised against a 55 °C reference, and registry dh_speed sets the intrinsic rate.
    # (Activity is the mean over enzymes of the per-enzyme product; averaging the pH and temperature
    # factors separately would let one enzyme's good pH offset another's bad temperature.)
    enzymes = []
    bitter_risks = []
    for idx, eid in enumerate(enzyme_ids):
        rule = get_protease(eid)
        if rule.is_modifier:
            continue
        eid_ph = step_pH[idx] if step_pH is not None and idx < len(step_pH) else pH
        eid_temp = (
            step_temperature_c[idx] if step_temperature_c is not None and idx < len(step_temperature_c)
            else temperature_c
        )
        rel_arr = _arrhenius_factor(eid_temp, t_ref_c=rule.temp_optimum_c)
        rel_arr = max(0.25, min(2.0, rel_arr))
        enzymes.append({
            "static": rule.ph_activity_factor(eid_ph) * rule.temp_activity_factor(eid_temp)
                      * rel_arr * _SPEED.get(rule.dh_speed, 0.7),
            "temp": eid_temp,
            "t_max": rule.temp_range_c[1],
        })
        bitter_risks.append(rule.bitterness_risk_score())

    if not enzymes:
        return []

    base_bitter = sum(bitter_risks) / len(bitter_risks)

    # E/S ratio scaling factor — reference 2.0% w/w
    es_factor = _es_ratio_factor(enzyme_substrate_ratio)

    dh = 0.0
    for i in range(1, n_points + 1):
        t = i * dt
        activity = sum(
            e["static"] * _inactivation_factor(e["temp"], t, e["t_max"]) for e in enzymes
        ) / len(enzymes)

        # DH follows first-order saturation kinetics, scaled by E/S ratio
        k_dh = activity * 0.15 * es_factor  # per hour, heuristic; E/S scales rate
        dh = 100.0 * (1.0 - math.exp(-k_dh * t))
        dh = min(dh, 85.0)  # practical ceiling

        # Bitterness: bell-shaped vs DH
        # Rises as bitter peptides accumulate, falls if exopeptidase trims them
        has_exo = any(
            eid in {"aminopeptidase_n", "carboxypeptidase_a", "carboxypeptidase_b", "dipeptidase"}
            or "exo" in eid
            for eid in enzyme_ids
        )
        if has_exo:
            bitter_idx = base_bitter * math.exp(-((dh - 20) ** 2) / (2 * 25 ** 2))
        else:
            bitter_idx = base_bitter * (1.0 - math.exp(-dh / 30.0))
        bitter_idx = max(0.0, min(1.0, bitter_idx))

        yield_idx = min(1.0, dh / 60.0)
        points.append(KineticPoint(
            time_h=t, dh_pct=round(dh, 2),
            bitterness_index=round(bitter_idx, 3),
            yield_index=round(yield_idx, 3),
            activity=round(activity, 3),
        ))
    return points


def estimate_dh(
    enzyme_ids: List[str],
    pH: float,
    temperature_c: float,
    time_h: float,
    enzyme_substrate_ratio: float = 2.0,
    step_pH: Optional[List[float]] = None,
    step_temperature_c: Optional[List[float]] = None,
) -> float:
    """
    Return estimated DH% at a specific time point.

    Parameters
    ----------
    enzyme_substrate_ratio : E/S ratio (% w/w). Default 2.0% (industry reference).
        Passed through to simulate_kinetics(); higher E/S → higher DH.
    step_pH, step_temperature_c : optional per-enzyme overrides — see simulate_kinetics().
    """
    pts = simulate_kinetics(
        enzyme_ids, pH, temperature_c,
        max_time_h=time_h, n_points=10,
        enzyme_substrate_ratio=enzyme_substrate_ratio,
        step_pH=step_pH, step_temperature_c=step_temperature_c,
    )
    return pts[-1].dh_pct if pts else 0.0
