"""Flowsheet enumeration, specification scoring, ranking and Sobol sensitivity for the upstream model."""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

import modules.upstream.priors as pr
from modules.upstream.model import Flowsheet, naive_flowsheet, simulate
from modules.upstream.profiles import PROFILES, Profile


@dataclass
class Spec:
    """Product specification. Defaults are proposals to be set from your sensory panel, not published limits."""
    L_min: float = 78.0
    dE_max: float = 15.0
    odour_abs_max: float = 0.017     # volatile index per g protein (absolute, shared by all feedstocks; about a quarter of an untreated pea isolate)
    phenolic_abs_max: float = 0.02   # g phenolics + oxidised phenolics per g protein (2 g / 100 g protein)
    marker_ppm_max: Optional[float] = None   # defaults to the profile's marker_spec_ppm
    purity_min: float = 0.0

    @classmethod
    def savoury(cls) -> "Spec":
        """Proposal for a savoury-ingredient (hydrolysate) use of a side stream, where a brown, malty or beany colour and aroma is acceptable, unlike a pale neutral isolate.
        Relaxes colour, volatile and phenolic limits (about 10x on volatiles, 5x on phenolics); the marker limit is unchanged. To be set from a sensory panel, not a standard."""
        return cls(L_min=50.0, dE_max=40.0, odour_abs_max=0.17, phenolic_abs_max=0.10)


@dataclass
class Constraints:
    allow_sulfite: bool = False
    allow_ethanol: bool = True
    allow_resin: bool = True
    allow_blanch: bool = True
    max_steps: int = 99


def draw(profile: Profile, n: int, seed: int = 1) -> Dict[str, np.ndarray]:
    old = pr.PRIORS
    pr.PRIORS = profile.priors()
    try:
        return pr.sample(n, seed)
    finally:
        pr.PRIORS = old


def enumerate_flowsheets(profile: Profile, c: Constraints = Constraints()) -> List[Flowsheet]:
    juice = profile.route == "juice"
    pre = ["none"] + (["blanch"] if c.allow_blanch else []) + ([] if juice or not c.allow_ethanol else ["ethanol_prewash"])
    adds = [(), ("ascorbate",), ("edta",), ("ascorbate", "edta"), ("cysteine",)] + ([("sulfite",)] if c.allow_sulfite else [])
    pHs = (0.0,) if juice else profile.pH_options
    press = ("single", "double") if juice else ("single",)
    clar = (0.0, 50.0, 55.0, 60.0) if (juice and profile.has_pigment) else (0.0,)
    resin = (False, True) if (not juice and c.allow_resin) else (False,)
    caps = profile.capture_options + (("none",) if juice and "none" not in profile.capture_options else ())
    washes = ["none", "water", "water2"] + (["ethanol"] if c.allow_ethanol else [])
    out = []
    for p_, atm, temp, ad, pH, pr_, cl, rs, cp, w, de, po in itertools.product(
            pre, ("air", "n2", "vacuum"), (20.0, 4.0), adds, pHs, press, clar, resin, caps, washes, ("none", "steam", "carbon"), (False, True)):
        if juice and cp == "none" and w != "none":
            continue                      # nothing to wash: without a capture step the liquid itself is carried on
        out.append(Flowsheet(pre=p_, atmosphere=atm, temp=temp, additives=ad, pH=pH, press=pr_, clarify=cl, resin=rs,
                             capture=cp, wash=w, deodorise=de, polish=po))
    return out


def evaluate(profile: Profile, fs: Flowsheet, th, naive: Dict[str, np.ndarray], spec: Spec = Spec(), target_share: float = 0.0076,
             weights: Optional[np.ndarray] = None) -> Dict:
    r = simulate(profile, fs, th, target_share)
    odour = r["vol_per_prot"] / np.maximum(naive["vol_per_prot"], 1e-9)
    phen = r["phen_per_prot"] / np.maximum(naive["phen_per_prot"], 1e-9)
    mk = spec.marker_ppm_max if spec.marker_ppm_max is not None else (profile.marker_spec_ppm or None)
    ok_L = r["L"] >= spec.L_min
    ok_dE = r["dE"] <= spec.dE_max
    ok_od = r["vol_per_prot"] <= spec.odour_abs_max
    ok_ph = r["phen_per_prot"] <= spec.phenolic_abs_max
    ok_mk = (r["marker_ppm"] <= mk) if mk else np.ones_like(ok_L)
    ok_pu = r["purity"] >= spec.purity_min
    ok = ok_L & ok_dE & ok_od & ok_ph & ok_mk & ok_pu
    # margin check: the same limits tightened by 20 %, so a probability near 1 cannot hide a thin margin
    mk_t = mk * 0.8 if mk else None
    ok_t = ((r["L"] >= spec.L_min + 3.0) & (r["dE"] <= spec.dE_max * 0.8) & (r["vol_per_prot"] <= spec.odour_abs_max * 0.8) & (r["phen_per_prot"] <= spec.phenolic_abs_max * 0.8)
            & ((r["marker_ppm"] <= mk_t) if mk_t else True) & ok_pu)
    w = weights if weights is not None else np.full(len(ok), 1.0 / len(ok))
    P = lambda x: float(np.sum(w * x))
    def pct(x, q):
        return wpercentile(x, w, q)
    return {
        "flowsheet": fs, "label": fs.label() or "naive", "p_spec": P(ok), "p_tight": P(ok_t), "p_colour": P(ok_L & ok_dE), "p_odour": P(ok_od),
        "p_phenolic": P(ok_ph), "p_marker": P(ok_mk), "vol_abs": pct(r["vol_per_prot"], 50), "phen_abs": pct(r["phen_per_prot"], 50), "protein_g": pct(r["protein_g"], 50), "protein_p5": pct(r["protein_g"], 5),
        "protein_p95": pct(r["protein_g"], 95), "hydrolysable_g": pct(r["hydrolysable_g"], 50), "purity": pct(r["purity"], 50),
        "L": pct(r["L"], 50), "dE": pct(r["dE"], 50), "odour_rel": pct(odour, 50), "phen_rel": pct(phen, 50),
        "marker_ppm": pct(r["marker_ppm"], 50), "chl_ppm": pct(r["chl_ppm"], 50), "target_peptide_g": pct(r["target_peptide_g"], 50),
        "cost": float(r["cost"][0]), "n_steps": int(r["_n_steps"]), "flags": r["_flags"],
        "cost_per_100g_ok": float(r["cost"][0]) / max(pct(r["hydrolysable_g"], 50) * P(ok), 1e-6) * 100.0,
    }


def wpercentile(x: np.ndarray, w: np.ndarray, q: float) -> float:
    i = np.argsort(x)
    cw = np.cumsum(w[i])
    cw = cw / cw[-1]
    return float(x[i][np.searchsorted(cw, q / 100.0, side="left").clip(0, len(x) - 1)])


def screen(profile: Profile, c: Constraints = Constraints(), spec: Spec = Spec(), n: int = 300, seed: int = 1,
           target_share: float = 0.0076) -> Tuple[List[Dict], Dict]:
    th = draw(profile, n, seed)
    naive = simulate(profile, naive_flowsheet(profile), th, target_share)
    rows = []
    for fs in enumerate_flowsheets(profile, c):
        row = evaluate(profile, fs, th, naive, spec, target_share)
        if row["n_steps"] <= c.max_steps:
            rows.append(row)
    return rows, evaluate(profile, naive_flowsheet(profile), th, naive, spec, target_share)


def select(rows: Sequence[Dict], p_min: float = 0.8) -> Dict[str, Dict]:
    best_q = sorted(rows, key=lambda r: (-round(r["p_spec"], 2), -round(r["p_tight"], 2), r["cost"], r["n_steps"]))[0]
    p_eff = min(p_min, 0.9 * best_q["p_spec"])        # if nothing reaches p_min, compare among those near the best achievable
    ok = [r for r in rows if r["p_spec"] >= p_eff]
    pool = ok or [best_q]
    econ = min(pool, key=lambda r: r["cost_per_100g_ok"])
    simple = min(pool, key=lambda r: (r["n_steps"], r["cost"]))
    return {"best_quality": best_q, "best_economics": econ, "simplest": simple, "n_meeting_p": len(ok), "p_threshold": p_eff}


def refine(profile: Profile, rows: Sequence[Dict], k: int = 12, spec: Spec = Spec(), n: int = 4000, seed: int = 7,
           target_share: float = 0.0076, p_min: float = 0.8) -> Tuple[List[Dict], Dict]:
    """Re-evaluate the strongest candidates on a larger draw and reselect (screening noise otherwise inflates winners)."""
    cand: Dict[str, Dict] = {}
    for key in (lambda r: (-r["p_spec"], r["cost"]), lambda r: r["cost_per_100g_ok"], lambda r: (r["n_steps"], r["cost"])):
        for r in sorted(rows, key=key)[:k]:
            cand[r["label"]] = r
    th = draw(profile, n, seed)
    naive = simulate(profile, naive_flowsheet(profile), th, target_share)
    ref = [evaluate(profile, r["flowsheet"], th, naive, spec, target_share) for r in cand.values()]
    return ref, evaluate(profile, naive_flowsheet(profile), th, naive, spec, target_share)


def pareto(rows: Sequence[Dict]) -> List[Dict]:
    """Non-dominated set over (p_spec up, cost down, target peptide up)."""
    out = []
    for r in rows:
        dom = any((o["p_spec"] >= r["p_spec"] and o["cost"] <= r["cost"] and o["target_peptide_g"] >= r["target_peptide_g"]
                   and (o["p_spec"] > r["p_spec"] or o["cost"] < r["cost"] or o["target_peptide_g"] > r["target_peptide_g"])) for o in rows)
        if not dom:
            out.append(r)
    return sorted(out, key=lambda r: -r["p_spec"])


# ---- global sensitivity (Saltelli with Jansen estimators) -----------------------------------------------------

def sobol(profile: Profile, fs: Flowsheet, metric: str = "vol_per_prot", n: int = 1024, seed: int = 3,
          target_share: float = 0.0076, top: int = 10) -> List[Tuple[str, float, float]]:
    """First-order and total Sobol indices of a metric to the priors (variance decomposition under the prior ranges)."""
    old = pr.PRIORS
    pr.PRIORS = profile.priors()
    try:
        A = pr.sample(n, seed)
        B = pr.sample(n, seed + 1000)
        # decorrelate B from A: LHS permutations differ because seeds differ
    finally:
        pr.PRIORS = old
    fA = simulate(profile, fs, A, target_share)[metric]
    fB = simulate(profile, fs, B, target_share)[metric]
    var = np.var(np.concatenate([fA, fB]))
    res = []
    if var <= 0:
        return res
    for name, (lo, md, hi, _, _) in profile.priors().items():
        if hi <= lo:
            continue
        AB = dict(A)
        AB[name] = B[name]
        fAB = simulate(profile, fs, AB, target_share)[metric]
        s1 = float(np.mean(fB * (fAB - fA)) / var)
        st = float(0.5 * np.mean((fA - fAB) ** 2) / var)
        res.append((name, s1, st))
    res.sort(key=lambda t: -t[2])
    return res[:top]
