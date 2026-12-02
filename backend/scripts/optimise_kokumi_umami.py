"""Bayesian optimisation demo to maximise kokumi+umami while enforcing safety constraints.

Search space:
- enzyme (categorical: alcalase, flavourzyme, papain, trypsin)
- pH [4.0,9.0]
- hydrolysis temp (C) [30,70]
- hydrolysis time (h) [0.5, 24]
- E/S ratio (%) [0.5, 10]
- heat temp (C) [80,160]
- heat time (min) [1,60]
- sugar_pct [0,10]

Objective: 0.6*kokumi + 0.4*umami; safety: penalise acrylamide_risk>0.3 or bitter>0.35

This script performs an initial random sampling, then Gaussian Process-based acquisition (Expected Improvement).
"""
from __future__ import annotations
import random
import math
from pathlib import Path
from typing import List, Tuple
import json
import csv

import numpy as np
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, WhiteKernel, ConstantKernel as C

from core.schemas import FoodSource, SimulationRequest, ProcessCondition
from pipeline.savoury_twin_pipeline import run_simulation

# Enzyme choices: include all EnzymeID values from core.schemas
from core.schemas import EnzymeID
ENZYMES = [e.value for e in EnzymeID]

# Bounds for continuous vars (min, max)
BOUNDS = {
    "pH": (4.0, 9.0),
    "temp": (30.0, 70.0),
    "time_h": (0.5, 24.0),
    "es_pct": (0.5, 10.0),
    "heat_temp": (80.0, 160.0),
    "heat_min": (1.0, 60.0),
    "sugar_pct": (0.0, 10.0),
}

# Empirical enzyme activity windows (conservative defaults). Values are approximate.
# Activity outside these windows is allowed but can be penalised by the optimiser.
# The table may be overridden by a JSON file at backend/config/enzyme_activity.json
ENZYME_WINDOWS = {
    "alcalase": {
        "temp_min": 30.0, "temp_opt": 55.0, "temp_max": 70.0,
        "pH_min": 6.0, "pH_opt": 8.0, "pH_max": 10.0,
    },
    "flavourzyme": {
        "temp_min": 30.0, "temp_opt": 50.0, "temp_max": 60.0,
        "pH_min": 4.0, "pH_opt": 6.0, "pH_max": 8.0,
    },
    "papain": {
        "temp_min": 30.0, "temp_opt": 55.0, "temp_max": 65.0,
        "pH_min": 4.0, "pH_opt": 6.0, "pH_max": 8.0,
    },
    "trypsin": {
        "temp_min": 20.0, "temp_opt": 37.0, "temp_max": 45.0,
        "pH_min": 7.0, "pH_opt": 8.0, "pH_max": 9.0,
    },
}

# Default, conservative window for enzymes not explicitly specified
DEFAULT_ENZYME_WINDOW = {"temp_min": 25.0, "temp_opt": 50.0, "temp_max": 70.0,
                         "pH_min": 4.0, "pH_opt": 7.0, "pH_max": 9.0}


def _triangular_fraction(x, a, b, c):
    """Triangular membership: 0 at a and c, 1 at b (a<=b<=c)."""
    if x <= a or x >= c:
        return 0.0
    if x == b:
        return 1.0
    if x < b:
        return (x - a) / (b - a) if (b - a) > 0 else 0.0
    return (c - x) / (c - b) if (c - b) > 0 else 0.0


def enzyme_activity_fraction(enzyme: str, pH: float, temp: float) -> float:
    """Estimate a 0-1 activity fraction for an enzyme given pH and temperature.
    Uses triangular response on both axes; multiplies them to give combined activity.
    Returns 0 if enzyme not recognised.
    """
    w = ENZYME_WINDOWS.get(enzyme)
    if not w:
        # fall back to default conservative window
        w = DEFAULT_ENZYME_WINDOW
    p_frac = _triangular_fraction(pH, w["pH_min"], w["pH_opt"], w["pH_max"])
    t_frac = _triangular_fraction(temp, w["temp_min"], w["temp_opt"], w["temp_max"])
    return float(p_frac * t_frac)


def _load_enzyme_windows_from_file() -> None:
    """If a config file exists, load and override ENZYME_WINDOWS in-place."""
    try:
        import json
        from pathlib import Path
        cfg = Path(__file__).parent.parent / 'config' / 'enzyme_activity.json'
        if cfg.exists():
            data = json.loads(cfg.read_text())
            for k, v in data.items():
                ENZYME_WINDOWS[k] = v
    except Exception:
        # silently ignore config load issues; defaults remain
        pass


# attempt to load overrides
_load_enzyme_windows_from_file()

RNG = np.random.default_rng(42)


def sample_random() -> np.ndarray:
    # enzyme as integer in [0, len-1]
    e = RNG.integers(0, len(ENZYMES))
    vals = [e]
    for k, (a, b) in BOUNDS.items():
        vals.append(RNG.random() * (b - a) + a)
    return np.array(vals, dtype=float)


def decode_x(x: np.ndarray) -> dict:
    e_idx = int(round(x[0]))
    e_idx = max(0, min(len(ENZYMES) - 1, e_idx))
    return {
        "enzyme": ENZYMES[e_idx],
        "pH": float(x[1]),
        "temperature_c": float(x[2]),
        "hydrolysis_time_h": float(x[3]),
        "enzyme_substrate_ratio": float(x[4]),
        "heat_temperature_c": float(x[5]),
        "heat_time_min": float(x[6]),
        "sugar_pct": float(x[7]),
    }


def make_condition_from_decoded(d: dict) -> ProcessCondition:
    pc = ProcessCondition()
    from core.schemas import EnzymeID, SugarType
    # map enzyme string to EnzymeID if exists, else default
    try:
        enum_choice = next((e for e in EnzymeID if e.value == d["enzyme"]), None)
        if enum_choice is not None:
            pc.enzyme_sequence = [enum_choice]
    except Exception:
        pass
    pc.pH = d["pH"]
    pc.temperature_c = d["temperature_c"]
    pc.hydrolysis_time_h = d["hydrolysis_time_h"]
    pc.enzyme_substrate_ratio = d["enzyme_substrate_ratio"]
    pc.heat_temperature_c = d["heat_temperature_c"]
    pc.heat_time_min = d["heat_time_min"]
    pc.sugar_pct = d["sugar_pct"]
    return pc


def objective_from_result(
    res,
    acrylamide_thresh: float = 0.3,
    bitter_thresh: float = 0.35,
    kokumi_w: float = 0.6,
    umami_w: float = 0.4,
    condition: dict | None = None,
    penalty_mode: str = 'soft',
    min_activity_threshold: float = 0.05,
    soft_penalty_floor: float = 0.2,
 ) -> float:
    # Composite objective with configurable weights
    kok = getattr(res.taste_profile, "kokumi", 0.0)
    um = getattr(res.taste_profile, "umami", 0.0)
    bitter = getattr(res.taste_profile, "bitter", 0.0)
    acr = getattr(res.maillard_profile, "acrylamide_risk", 0.0) if res.maillard_profile else 0.0
    obj = kokumi_w * kok + umami_w * um
    # safety filter: if bad, penalize heavily
    if acr > acrylamide_thresh or bitter > bitter_thresh:
        return -1.0
    # apply enzyme activity penalty or scaling if condition provided
    if condition is not None and penalty_mode in ('soft', 'hard'):
        enz = condition.get("enzyme")
        pH = condition.get("pH", 7.0)
        temp = condition.get("temperature_c", 55.0)
        activity = enzyme_activity_fraction(enz, pH, temp)
        if penalty_mode == 'hard':
            if activity < min_activity_threshold:
                return -1.0
            return float(obj * activity)
        # soft mode: map activity [0, min_threshold] -> [soft_penalty_floor, 1]
        if activity >= min_activity_threshold:
            scale = activity
        else:
            # linear interpolate: activity=0 -> soft_penalty_floor, activity=min_activity_threshold -> 1
            if min_activity_threshold <= 0:
                scale = soft_penalty_floor
            else:
                frac = activity / float(min_activity_threshold)
                scale = soft_penalty_floor + frac * (1.0 - soft_penalty_floor)
        scale = max(0.0, min(1.0, scale))
        return float(obj * scale)

    # no penalty mode or no condition: return base objective
    return float(obj)


def expected_improvement(mu, sigma, f_best, xi=0.01):
    with np.errstate(divide="warn"):
        imp = mu - f_best - xi
        Z = imp / sigma
        ei = imp * norm_cdf(Z) + sigma * norm_pdf(Z)
        ei[sigma == 0.0] = 0.0
    return ei


def norm_pdf(x):
    return np.exp(-0.5 * x ** 2) / np.sqrt(2 * np.pi)


def norm_cdf(x):
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))


def propose_location_with_y(gp: GaussianProcessRegressor, y: np.ndarray, n_restarts: int = 200) -> np.ndarray:
    # generate random candidates
    cand = np.vstack([sample_random() for _ in range(n_restarts)])
    mu, sigma = gp.predict(cand, return_std=True)
    sigma = sigma.reshape(-1,)
    f_best = float(np.max(y)) if y.size > 0 else 0.0
    ei = np.zeros(len(mu))
    for i in range(len(mu)):
        imp = mu[i] - f_best - 0.01
        if sigma[i] > 0:
            Z = imp / sigma[i]
            ei[i] = imp * norm_cdf(Z) + sigma[i] * norm_pdf(Z)
        else:
            ei[i] = 0.0
    best = cand[np.argmax(ei)]
    return best


def run_bayes_for_source(
    fasta_path: Path,
    n_init: int = 8,
    n_iter: int = 12,
    acrylamide_thresh: float = 0.3,
    bitter_thresh: float = 0.35,
    kokumi_w: float = 0.6,
    umami_w: float = 0.4,
    penalty_mode: str = 'soft',
    min_activity_threshold: float = 0.05,
    soft_penalty_floor: float = 0.2,
):
    fasta_text = fasta_path.read_text()
    source = FoodSource(id=fasta_path.stem, name=fasta_path.stem, fasta_sequences=[fasta_text])

    # Storage
    X = []
    y = []

    # initial random samples
    for _ in range(n_init):
        x = sample_random()
        d = decode_x(x)
        cond = make_condition_from_decoded(d)
        req = SimulationRequest(source=source, condition=cond)
        res = run_simulation(req)
        val = objective_from_result(
            res,
            acrylamide_thresh=acrylamide_thresh,
            bitter_thresh=bitter_thresh,
            kokumi_w=kokumi_w,
            umami_w=umami_w,
            condition=d,
            penalty_mode=penalty_mode,
            min_activity_threshold=min_activity_threshold,
            soft_penalty_floor=soft_penalty_floor,
        )
        X.append(x)
        y.append(val)
        print(f"Init eval: enzyme={d['enzyme']}, pH={d['pH']:.2f}, temp={d['temperature_c']:.1f}, time_h={d['hydrolysis_time_h']:.2f} -> obj={val:.3f}")

    X = np.asarray(X)
    y = np.asarray(y)

    # GP model
    kernel = C(1.0, (1e-3, 1e3)) * Matern(length_scale=np.ones(X.shape[1]), nu=2.5) + WhiteKernel(noise_level=1e-6)
    gp = GaussianProcessRegressor(kernel=kernel, alpha=1e-6, normalize_y=True)

    gp.fit(X, y)

    # store full trial records to save later
    trials = []
    for i in range(len(X)):
        trials.append({
            "params": decode_x(X[i]),
            "objective": float(y[i]),
        })

    for it in range(n_iter):
        cand = propose_location_with_y(gp, y, n_restarts=200)
        d = decode_x(cand)
        cond = make_condition_from_decoded(d)
        req = SimulationRequest(source=source, condition=cond)
        res = run_simulation(req)
        val = objective_from_result(
            res,
            acrylamide_thresh=acrylamide_thresh,
            bitter_thresh=bitter_thresh,
            kokumi_w=kokumi_w,
            umami_w=umami_w,
            condition=d,
            penalty_mode=penalty_mode,
            min_activity_threshold=min_activity_threshold,
            soft_penalty_floor=soft_penalty_floor,
        )
        X = np.vstack([X, cand])
        y = np.append(y, val)
        trials.append({
            "params": d,
            "objective": float(val),
            "summary": {
                "degree_of_hydrolysis": getattr(res, "degree_of_hydrolysis", None),
                "top_kokumi": getattr(res, "top_kokumi_peptides", [])[:10],
                "maillard_acrylamide_risk": getattr(res.maillard_profile, "acrylamide_risk", None) if getattr(res, "maillard_profile", None) else None,
                "taste_kokumi": getattr(res.taste_profile, "kokumi", None),
                "taste_umami": getattr(res.taste_profile, "umami", None),
                "taste_bitter": getattr(res.taste_profile, "bitter", None),
            },
            "full_result": res.model_dump(),
        })
        gp.fit(X, y)
        print(f"Iter {it+1}/{n_iter}: enzyme={d['enzyme']}, pH={d['pH']:.2f}, temp={d['temperature_c']:.1f}, time_h={d['hydrolysis_time_h']:.2f} -> obj={val:.3f}")

    best_idx = np.argmax(y)
    best_x = X[best_idx]
    best_val = y[best_idx]
    best_decoded = decode_x(best_x)
    print("\nBest found:")
    print(best_decoded)
    print("Objective:", best_val)
    return best_decoded, best_val, trials


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixture", default="BSA_P02769.fasta")
    parser.add_argument("--n-init", type=int, default=12)
    parser.add_argument("--n-iter", type=int, default=40)
    parser.add_argument("--acrylamide-thresh", type=float, default=0.1)
    parser.add_argument("--bitter-thresh", type=float, default=0.2)
    parser.add_argument("--out-dir", type=str, default="results")
    args = parser.parse_args()

    fix = Path(__file__).parent.parent / "tests" / "fixtures" / args.fixture
    print("Running Bayesian optimisation demo on", fix)
    out_dir = Path(__file__).parent.parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    best_decoded, best_val, trials = run_bayes_for_source(fix, n_init=args.n_init, n_iter=args.n_iter)
    out_json = out_dir / f"optim_{fix.stem}.json"
    with open(out_json, "w") as f:
        json.dump({"best": best_decoded, "best_val": best_val, "trials": trials}, f, indent=2)
    # also write CSV summary
    out_csv = out_dir / f"optim_{fix.stem}.csv"
    with open(out_csv, "w", newline="") as cf:
        writer = csv.writer(cf)
        writer.writerow(["enzyme","pH","temp","time_h","es_pct","heat_temp","heat_min","sugar_pct","objective"])
        for t in trials:
            p = t.get("params", {})
            writer.writerow([
                p.get("enzyme"), round(p.get("pH",0),3), round(p.get("temperature_c",0),3), round(p.get("hydrolysis_time_h",0),3),
                round(p.get("enzyme_substrate_ratio",0),3), round(p.get("heat_temperature_c",0),3), round(p.get("heat_time_min",0),3), round(p.get("sugar_pct",0),3), t.get("objective")
            ])
    print("Results saved:", out_json, out_csv)
