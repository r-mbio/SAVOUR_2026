"""RNA -> 5'-nucleotide process model (vectorised over plans and uncertain worlds).

Reactions, per 100 g dry matter of biomass:
    accessible RNA --nuclease P1--> 5'-AMP, 5'-GMP, 5'-CMP, 5'-UMP
    5'-AMP --AMP deaminase--> 5'-IMP
    5'-NMP / 5'-IMP --5'-phosphatase--> nucleoside (tasteless; the loss)
Each enzyme has a temperature response (Arrhenius), a pH response (Gaussian) and first-order thermal inactivation,
so optimum temperatures emerge from the trade between speed and stability. A heat pre-step inactivates the
endogenous phosphatase. Masses are in g of nucleotide as free acid; one RNA residue gains water on hydrolysis.

All rate constants are effective and uncertain (see priors.py). The model is a hypothesis generator and ranking tool,
not a predictor of absolute yield, until calibrated on a real batch.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Tuple

import numpy as np

from . import priors as P
from .profiles import Biomass

R_GAS = 8.314e-3            # kJ/mol/K
MASS_GAIN = 1.055           # g free-acid NMP per g RNA residue (hydrolysis adds water; mean over A, G, C, U)
NUCLEOSIDE_FACTOR = 0.77    # g nucleoside per g NMP (AMP 347 -> adenosine 267)
NSTEP = 24                  # integration steps per stage

DISRUPTION = ("none", "heat", "autolysis", "glucanase", "homogenise")
COST = {"homogenise": 6.0, "glucanase": 4.0, "autolysis": 1.0, "heat": 1.5, "none": 0.0,
        "p1_g": 20.0, "ad_g": 30.0, "kwh_h_per_K": 0.02}      # relative units, not prices


@dataclass(frozen=True)
class Stage:
    T: float = 60.0         # C
    pH: float = 5.3
    hours: float = 0.0
    p1: float = 0.0         # g nuclease P1 preparation per 100 g DM, added at the start of the stage
    ad: float = 0.0         # g AMP deaminase preparation per 100 g DM


@dataclass(frozen=True)
class Plan:
    disruption: str = "homogenise"
    pre_T: float = 0.0      # heat pre-step (C); 0 = none
    pre_h: float = 0.0
    stages: Tuple[Stage, ...] = field(default_factory=tuple)
    name: str = ""

    def label(self) -> str:
        parts = [self.disruption]
        if self.pre_T and self.pre_h:
            parts.append(f"preheat {self.pre_T:g}C/{self.pre_h * 60:g}min")
        for i, s in enumerate(self.stages, 1):
            if s.hours > 0:
                enz = "+".join(x for x, d in (("P1", s.p1), ("AMPD", s.ad)) if d > 0) or "hold"
                parts.append(f"S{i} {enz} {s.T:g}C pH{s.pH:g} {s.hours:g}h")
        return " | ".join(parts)


def _k(Tc, Tref_c, Ea):
    T, Tr = Tc + 273.15, Tref_c + 273.15
    return np.exp(Ea / R_GAS * (1.0 / Tr - 1.0 / T))


def _kd(Tc, Tref_c, th, Ed):
    return np.log(2.0) / th * _k(Tc, Tref_c, Ed)


def _pool_integral(pool, kd, dt):
    """Integral of an exponentially decaying activity over dt, with the pool value at the step start."""
    return pool * np.where(kd * dt > 1e-9, -np.expm1(-kd * dt) / np.maximum(kd, 1e-12), dt)


def simulate(biomass: Biomass, plans: List[Plan], th: Dict[str, np.ndarray] | None = None, n: int = 200, seed: int = 0,
             cost: Dict[str, float] | None = None, ext: Dict[str, np.ndarray] | None = None) -> Dict[str, np.ndarray]:
    """Evaluate every plan on the same n sampled worlds. Returns arrays of shape (n_plans, n).
    `cost` overrides entries of COST (e.g. {'p1_g': 8.0, 'ad_g': 12.0}) so relative costs can be replaced by quotes.
    `ext` (optional, from priors_ext.sample_ext) adds the cell's own nuclease; leave it None for the original model, whose results are then unchanged."""
    C = {**COST, **(cost or {})}
    if th is None:
        th = P.sample(n, seed, biomass.overrides)
    n = len(th["f_A"])
    if "rna_dm" in th:                                             # RNA content supplied as a world parameter (so a twin can learn it)
        rna = np.asarray(th["rna_dm"])[None, :]
    else:
        rng = np.random.default_rng(seed + 7)
        lo, mo, hi = biomass.rna_dm
        u = (rng.permutation(n) + rng.random(n)) / n
        rna = P._inv_tri(u, lo, mo, hi)[None, :]                   # g RNA / 100 g DM
    np_ = len(plans)

    acc = np.empty((np_, n))
    for method in DISRUPTION:
        idx = [i for i, p in enumerate(plans) if p.disruption == method]
        if idx:
            acc[idx] = th["acc_" + ("homog" if method == "homogenise" else method)][None, :]
    nst = max(2, max(len(p.stages) for p in plans))                  # any number of stages; shorter plans are padded with a zero-hour stage
    stages = [np.array([[getattr(p.stages[s], a) if s < len(p.stages) else {"T": 50.0, "pH": 5.3}.get(a, 0.0)
                         for p in plans]]).T for s in range(nst) for a in ("T", "pH", "hours", "p1", "ad")]
    pre_T = np.array([[p.pre_T] for p in plans]); pre_h = np.array([[p.pre_h] for p in plans])
    S = [dict(T=stages[i * 5], pH=stages[i * 5 + 1], h=stages[i * 5 + 2], p1=stages[i * 5 + 3], ad=stages[i * 5 + 4]) for i in range(nst)]

    R = rna * th["degradable"][None, :] * acc
    rna_left = rna - R
    f = {"A": th["f_A"], "G": th["f_G"], "C": th["f_C"], "U": th["f_U"]}
    fs = sum(f.values())
    N = {b: np.zeros((np_, n)) for b in "AGCU"}
    IMP = np.zeros((np_, n)); NUC = np.zeros((np_, n))
    pool_p1 = np.zeros((np_, n)); pool_ad = np.zeros((np_, n))
    pool_ph = np.broadcast_to(th["ph_endog"][None, :], (np_, n)).copy()
    pool_rn = np.broadcast_to(ext["rn_endog"][None, :], (np_, n)).copy() if ext is not None else None

    def step(Tc, pH, dt):
        nonlocal R, IMP, NUC, pool_p1, pool_ad, pool_ph, pool_rn
        fT_p1 = _k(Tc, 65.0, th["Ea_p1"][None, :]); fH_p1 = np.exp(-0.5 * ((pH - th["pH_p1"][None, :]) / th["w_p1"][None, :]) ** 2)
        fT_ad = _k(Tc, 50.0, th["Ea_ad"][None, :]); fH_ad = np.exp(-0.5 * ((pH - th["pH_ad"][None, :]) / th["w_ad"][None, :]) ** 2)
        fT_ph = _k(Tc, 50.0, th["Ea_ph"][None, :]); fH_ph = np.exp(-0.5 * ((pH - th["pH_ph"][None, :]) / th["w_ph"][None, :]) ** 2)
        kd_p1 = _kd(Tc, 65.0, th["th_p1"][None, :], th["Ed_p1"][None, :])
        kd_ad = _kd(Tc, 50.0, th["th_ad"][None, :], th["Ed_ad"][None, :])
        kd_ph = _kd(Tc, 65.0, th["th_ph"][None, :], th["Ed_ph"][None, :])
        x_p1 = th["k_p1"][None, :] * fT_p1 * fH_p1 * _pool_integral(pool_p1, kd_p1, dt)
        x_ad = th["k_ad"][None, :] * fT_ad * fH_ad * _pool_integral(pool_ad, kd_ad, dt)
        x_ph = th["k_ph"][None, :] * fT_ph * fH_ph * _pool_integral(pool_ph, kd_ph, dt)
        if ext is not None:                                          # optional endogenous nuclease acts on the same accessible RNA as added P1
            fT_rn = _k(Tc, 65.0, ext["Ea_rn"][None, :]); fH_rn = np.exp(-0.5 * ((pH - ext["pH_rn"][None, :]) / ext["w_rn"][None, :]) ** 2)
            kd_rn = _kd(Tc, 65.0, ext["th_rn"][None, :], ext["Ed_rn"][None, :])
            x_p1 = x_p1 + ext["k_rn"][None, :] * fT_rn * fH_rn * _pool_integral(pool_rn, kd_rn, dt)
            pool_rn = pool_rn * np.exp(-kd_rn * dt)
        pool_p1 = pool_p1 * np.exp(-kd_p1 * dt); pool_ad = pool_ad * np.exp(-kd_ad * dt); pool_ph = pool_ph * np.exp(-kd_ph * dt)
        dR = R * (-np.expm1(-x_p1)); R = R - dR
        for b in "AGCU":
            N[b] = N[b] + dR * MASS_GAIN * (f[b] / fs)[None, :]
        dA = N["A"] * (-np.expm1(-x_ad)); N["A"] = N["A"] - dA; IMP = IMP + dA
        loss = -np.expm1(-x_ph)
        for b in "AGCU":
            l = N[b] * loss; N[b] = N[b] - l; NUC = NUC + NUCLEOSIDE_FACTOR * l
        l = IMP * loss; IMP = IMP - l; NUC = NUC + NUCLEOSIDE_FACTOR * l

    for _ in range(NSTEP):                                           # heat pre-step: only the phosphatase pool is alive
        step(np.where(pre_T > 0, pre_T, 20.0), 5.3, np.where(pre_T > 0, pre_h, 0.0) / NSTEP)
    for st in S:
        pool_p1 = pool_p1 + st["p1"]
        pool_ad = pool_ad + st["ad"]
        pool_ph = pool_ph + st["p1"] * th["contam_p1"][None, :] + st["ad"] * th["contam_ad"][None, :]
        for _ in range(NSTEP):
            step(st["T"], st["pH"], st["h"] / NSTEP)

    gmp, imp, amp, cmp_, ump = N["G"], IMP, N["A"], N["C"], N["U"]
    released = gmp + imp + amp + cmp_ + ump + NUC / NUCLEOSIDE_FACTOR
    cost_arr = np.array([[C[p.disruption] + C["p1_g"] * sum(s.p1 for s in p.stages) + C["ad_g"] * sum(s.ad for s in p.stages)
                          + C["kwh_h_per_K"] * (max(p.pre_T - 20, 0) * p.pre_h + sum(max(s.T - 20, 0) * s.hours for s in p.stages))]
                         for p in plans])
    return {"gmp": gmp, "imp": imp, "amp": amp, "cmp": cmp_, "ump": ump, "nucleoside": NUC, "rna_left": rna_left + R,
            "flavour": gmp + imp, "nmp_total": gmp + imp + amp + cmp_ + ump,
            "loss_frac": np.where(released > 1e-9, (NUC / NUCLEOSIDE_FACTOR) / np.maximum(released, 1e-9), 0.0),
            "rna_in": np.broadcast_to(rna, (np_, n)).copy(), "cost": np.broadcast_to(cost_arr, (np_, n)).copy(),
            "closure": (R * MASS_GAIN + gmp + imp + amp + cmp_ + ump + NUC / NUCLEOSIDE_FACTOR) - (rna * th["degradable"][None, :] * acc) * MASS_GAIN}


# ---- taste: equivalent umami concentration (Yamaguchi) ---------------------------------------------------------------
SYNERGY_CONSTANT = 1218.0                                    # (g/100 g)^-1, Yamaguchi et al.; valid for sub-saturating concentrations
RUC = {"glu": 1.0, "asp": 0.077}                             # relative umami concentration of amino acids
NUCLEOTIDE_RELATIVE = {"IMP": 1.0, "GMP": 2.3, "AMP": 0.18}


def euc(glu_g100: float, imp_g100: float = 0.0, gmp_g100: float = 0.0, amp_g100: float = 0.0, asp_g100: float = 0.0) -> float:
    """Equivalent umami concentration, g MSG-equivalent per 100 g: a + 1218 a b, where a is the amino-acid umami
    (glutamate + 0.077 aspartate) and b the nucleotide umami (IMP + 2.3 GMP + 0.18 AMP), both in g/100 g of the food."""
    a = RUC["glu"] * glu_g100 + RUC["asp"] * asp_g100
    b = NUCLEOTIDE_RELATIVE["IMP"] * imp_g100 + NUCLEOTIDE_RELATIVE["GMP"] * gmp_g100 + NUCLEOTIDE_RELATIVE["AMP"] * amp_g100
    return a + SYNERGY_CONSTANT * a * b


def dose_euc(res: Dict[str, np.ndarray], free_glu_g_per_100g_dm: float = 3.0, inclusion_pct: float = 1.0) -> Dict[str, np.ndarray]:
    """EUC of a food that contains `inclusion_pct` g of the product dry matter per 100 g, against the same glutamate alone.
    Nucleotide arrays are g per 100 g DM of the biomass (product DM taken as equal to it); glutamate is g free Glu per
    100 g product DM and should come from the protein hydrolysis. The Yamaguchi equation is empirical and fitted over a
    limited concentration range: large folds are an extrapolation and should be read as a ranking, not a prediction."""
    glu = free_glu_g_per_100g_dm / 100.0 * inclusion_pct
    e = euc(glu, res["imp"] / 100.0 * inclusion_pct, res["gmp"] / 100.0 * inclusion_pct, res["amp"] / 100.0 * inclusion_pct)
    return {"euc": e, "fold_vs_glutamate_alone": e / max(glu, 1e-12)}


# ---- links to the rest of the platform and to intake limits -------------------------------------------------------------
RNA_INTAKE_LIMIT_G_PER_DAY = 2.0     # UN Protein Advisory Group guidance: at most about 2 g nucleic acid per day from microbial protein (uric acid; humans lack uricase).
                                     # Seen only second-hand in 1970s-80s patents, which also say WHO/FAO; the original document was not found. Not a current EFSA/FSANZ limit.


def free_glutamate_g_per_100g_dm(protein_pct: float, glutamate_mg_g_protein: float, dh_pct: float) -> float:
    """Free glutamate (g per 100 g dry matter of the product) from the protein hydrolysis. Takes the source composition
    (protein %, glutamate mg per g protein, as in food_sources.json) and the degree of hydrolysis, and assumes the share of
    glutamate residues released is the share of peptide bonds cleaved. That is an upper-bound-style simplification: it
    ignores which enzymes are used. Glutamine and the glutamate already free in the biomass are not counted."""
    return protein_pct / 100.0 * glutamate_mg_g_protein / 1000.0 * 100.0 * max(0.0, min(dh_pct, 100.0)) / 100.0


def rna_intake_g_per_day(rna_in: np.ndarray, product_dm_g_per_day: float) -> np.ndarray:
    """RNA-equivalents eaten per day. Hydrolysis changes the form (RNA, nucleotide, nucleoside), not the purine load, so the
    biomass RNA content times the dry matter eaten is the exposure unless a step removes it."""
    return np.asarray(rna_in) / 100.0 * product_dm_g_per_day


def max_product_dm_g_per_day(rna_dm_pct: float, limit_g: float = RNA_INTAKE_LIMIT_G_PER_DAY) -> float:
    return limit_g / (rna_dm_pct / 100.0)
