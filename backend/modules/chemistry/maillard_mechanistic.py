"""
SAVOUR — mechanistic Maillard model (mass-action ODE, real units)

State variables (mmol per kg sample) integrated isothermally with Arrhenius rate constants:

    S    reducing sugar                dS   = -r1a - r1b - r4 - r5
    Lys  protein-bound lysine ε-NH2    dLys = -r1a
    Nt   peptide α-amines (N-termini)  dNt  = -r1b      (a hydrolysate has many more of these than intact protein)
    APl  Amadori product on Lys        dAPl = +r1a - r2·APl - r6
    APn  Amadori product on N-termini  dAPn = +r1b - r2·APn
    D    reactive dicarbonyls          dD   = +r2·(APl + APn) - r3 - r7
    MEL  melanoidins (browning)        dMEL = +r3
    HMF, ACR (acrylamide), CML (N-ε-carboxymethyl-lysine, from lysine Amadori only), STR (Strecker aldehydes)

    r1a = k1·S·Lys   r1b = k1·S·Nt   r2 = k2   r3 = k3·D   r4 = k4·S·h(pH)   r5 = k5·S·Asn
    r6 = k6·APl   r7 = k7·D·AAfree

Activation energies are the literature values used elsewhere in the platform (Ea 88-138 kJ/mol). The pre-exponential
factors are scaled once so that the model reproduces order-of-magnitude anchors from the food literature
(lysine loss ≈ 20 % at 150 °C/30 min/2 % glucose; acrylamide ≈ 0.5 mg/kg at 175 °C/20 min/10 mmol/kg Asn and
< 10 µg/kg at 120 °C; HMF ≈ 50 mg/kg at 150 °C/30 min/5 % glucose, pH 5.5; CML ≈ 20 mg/kg at 150 °C/30 min).
It is NOT fitted to the user's own material: outputs are order-of-magnitude predictions with the right dependencies
(temperature, time, sugar identity and amount, lysine / Asn availability, pH, water activity, hydrolysis degree),
suitable for ranking and for catching clearly unsafe conditions, not for quantification.

Compounds: Strecker aldehydes, sulfur/thiol and furan odorants and pyrazines are derived from the dicarbonyl flux and
the amino-acid composition of the peptide pool; each carries a literature odour threshold, and aroma classes (meaty,
brothy, roasted, malty, caramel, burnt) come from odour-activity-weighted sums.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np
from scipy.integrate import solve_ivp

R_GAS = 8.314462618
T_REF_C = 120.0

# (Ea kJ/mol, relative pre-exponential scale after anchoring -- see _ANCHOR notes)
_EA = {"amadori": 111.0, "amadori_deg": 105.0, "melanoidin": 138.0, "hmf": 116.0, "acrylamide": 121.0,
       "cml": 112.0, "strecker": 95.0}
# pre-exponential scalars (k at T_REF_C, units chosen so S, A, ... are in mmol/kg and t in seconds)
# amadori / hmf / acrylamide / cml were anchored once by bisection on the four literature scenarios listed above
# (tests/test_maillard_mechanistic.py::test_anchors re-checks them); the others are unanchored kinetic scalars
_K_REF = {"amadori": 1.099e-07, "amadori_deg": 1.2e-04, "melanoidin": 3.0e-04, "hmf": 1.121e-07,
          "acrylamide": 1.321e-10, "cml": 1.014e-06, "strecker": 6.0e-07}

MW = {"sugar": {"glucose": 180.16, "fructose": 180.16, "xylose": 150.13, "ribose": 150.13, "lactose": 342.3,
                "sucrose": 342.3, "none": 180.16}, "lys": 146.19, "asn": 132.12, "hmf": 126.11, "acr": 71.08,
      "cml": 204.22}
# relative sugar reactivity toward amines (pentoses >> hexoses >> disaccharides); sucrose is non-reducing
SUGAR_REACT = {"ribose": 6.0, "xylose": 4.0, "fructose": 1.6, "glucose": 1.0, "lactose": 0.35, "sucrose": 0.05,
               "none": 1.0}


def _k(name: str, T_c: float, mult: float = 1.0) -> float:
    T = T_c + 273.15
    Tref = T_REF_C + 273.15
    return _K_REF[name] * mult * math.exp(-_EA[name] * 1000.0 / R_GAS * (1.0 / T - 1.0 / Tref))


def _aw_factor(aw: float) -> float:
    """Maillard rate is maximal at aw 0.5-0.7 and falls toward dry and dilute systems."""
    if aw < 0.3:
        return max(0.05, aw / 0.5)
    if aw <= 0.75:
        return 1.0
    return max(0.25, 1.0 - (aw - 0.75) * 3.0)


# Odour thresholds (µg/kg ~ ppb in water) from the flavour literature; class = aroma family
COMPOUNDS = {
    "methional":              dict(aa="M", cls="brothy",  thr=0.2,    note="cooked-potato / brothy (Strecker of Met)"),
    "3-methylbutanal":        dict(aa="L", cls="malty",   thr=0.2,    note="malty (Strecker of Leu)"),
    "2-methylbutanal":        dict(aa="I", cls="malty",   thr=0.3,    note="malty (Strecker of Ile)"),
    "2-methylpropanal":       dict(aa="V", cls="malty",   thr=0.9,    note="malty (Strecker of Val)"),
    "phenylacetaldehyde":     dict(aa="F", cls="floral",  thr=4.0,    note="honey / floral (Strecker of Phe)"),
    "acetaldehyde":           dict(aa="A", cls="caramel", thr=15.0,   note="fruity (Strecker of Ala)"),
    "hydrogen sulfide":       dict(aa="C", cls="meaty",   thr=0.05,   note="sulfurous / meaty (Cys degradation)"),
    "2-furfurylthiol":        dict(aa="C", cls="meaty",   thr=0.01,   note="roasted-meaty thiol (Cys + pentose)"),
    "2-methyl-3-furanthiol":  dict(aa="C", cls="meaty",   thr=0.007,  note="boiled-meat key odorant (Cys + ribose/xylose)"),
    "3-mercapto-2-pentanone": dict(aa="C", cls="meaty",   thr=0.05,   note="meaty (Cys + dicarbonyl)"),
    "dimethyl trisulfide":    dict(aa="M", cls="sulfury", thr=0.01,   note="cabbage-like sulfurous (off-note in excess)"),
    "2,5-dimethylpyrazine":   dict(aa="A", cls="roasted", thr=1.8,    note="roasted / nutty (Ala/Ser/Thr + dicarbonyl)"),
    "2-ethyl-3,5-dimethylpyrazine": dict(aa="A", cls="roasted", thr=0.04, note="roasted / earthy"),
    "furfural":               dict(aa=None, cls="caramel", thr=3000.0, note="sweet / almond (sugar degradation)"),
    "2-acetylfuran":          dict(aa=None, cls="caramel", thr=10.0,  note="sweet / balsamic"),
    "furaneol":               dict(aa=None, cls="caramel", thr=0.04,  note="caramel / strawberry (sugar degradation)"),
}


@dataclass
class MechanisticMaillard:
    temperature_c: float
    time_min: float
    sugar_mmol_kg: float
    amine_mmol_kg: float
    final: Dict[str, float]
    lysine_retention: float
    browning_index: float
    acrylamide_ug_kg: float
    hmf_mg_kg: float
    cml_mg_kg: float
    risks: Dict[str, float]
    compounds: List[Dict] = field(default_factory=list)
    aroma: Dict[str, float] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)
    model: str = "mass-action ODE, anchored to literature orders of magnitude; not fitted to this material"

    def to_dict(self) -> dict:
        return {
            "model": self.model, "temperature_c": self.temperature_c, "time_min": self.time_min,
            "sugar_mmol_kg": round(self.sugar_mmol_kg, 2), "amine_mmol_kg": round(self.amine_mmol_kg, 2),
            "lysine_retention": round(self.lysine_retention, 4), "browning_index": round(self.browning_index, 4),
            "acrylamide_ug_kg": round(self.acrylamide_ug_kg, 2), "hmf_mg_kg": round(self.hmf_mg_kg, 3),
            "cml_mg_kg": round(self.cml_mg_kg, 3), "risks": {k: round(v, 4) for k, v in self.risks.items()},
            "aroma": {k: round(v, 4) for k, v in self.aroma.items()}, "compounds": self.compounds,
            "warnings": self.warnings,
        }


def _risk(value: float, benchmark: float) -> float:
    """0.5 at the benchmark, ->1 well above, ->0 well below (1 - 2^(-x/benchmark))."""
    if benchmark <= 0:
        return 0.0
    return float(1.0 - 2.0 ** (-max(0.0, value) / benchmark))


def simulate(
    temperature_c: Optional[float],
    time_min: Optional[float],
    *,
    water_activity: float = 0.6,
    pH: float = 6.5,
    protein_pct: float = 70.0,
    lysine_mg_g_protein: float = 60.0,
    asparagine_mg_g: float = 5.0,
    native_reducing_sugar_pct: float = 0.0,
    added_sugar_type: str = "none",
    added_sugar_pct: float = 0.0,
    mean_peptide_length: float = 300.0,
    aa_composition: Optional[Dict[str, float]] = None,
    free_amino_fraction: float = 0.15,
    cysteine_mg_g_protein: float = 10.0,
    methionine_mg_g_protein: float = 12.0,
) -> Optional[MechanisticMaillard]:
    """Integrate the ODE system. Returns None if there is no heat step (below 80 °C Maillard chemistry is
    negligible on process time scales and the Arrhenius extrapolation is not meaningful)."""
    if temperature_c is None or time_min is None or temperature_c < 80.0 or time_min <= 0:
        return None
    warnings: List[str] = []
    T = float(temperature_c)
    if T > 250.0:
        warnings.append("temperature above 250 °C is outside the model's range; clamped to 250 °C")
        T = 250.0
    time_min = float(min(time_min, 600.0))

    sugar_key = added_sugar_type.lower() if added_sugar_type else "none"
    s_native = max(0.0, native_reducing_sugar_pct) * 10000.0 / MW["sugar"]["glucose"]
    s_added = max(0.0, added_sugar_pct) * 10000.0 / MW["sugar"].get(sugar_key, 180.16) if sugar_key != "none" else 0.0
    s_total = s_native + s_added
    react = ((s_native * SUGAR_REACT["glucose"] + s_added * SUGAR_REACT.get(sugar_key, 1.0)) / s_total) if s_total > 0 else 1.0

    prot_g_kg = max(0.0, protein_pct) * 10.0
    lys = prot_g_kg * lysine_mg_g_protein / MW["lys"]                     # mg/g protein * g/kg -> mg/kg -> mmol/kg
    nterm = prot_g_kg / (110.0 * max(1.0, mean_peptide_length)) * 1000.0  # one α-amine per peptide chain
    amine0 = lys + nterm
    asn = max(0.0, asparagine_mg_g) * 1000.0 / MW["asn"]
    aa_free = free_amino_fraction * prot_g_kg / 110.0 * 1000.0 / 10.0     # free + N-terminal residues available for Strecker

    ph_amine = 10.0 ** (0.35 * (pH - 6.5))        # deprotonated amine fraction rises with pH
    ph_hmf = 10.0 ** (-0.45 * (pH - 5.0))         # HMF forms by acid-catalysed dehydration
    awf = _aw_factor(water_activity)

    k1 = _k("amadori", T, react * ph_amine * awf)
    k2 = _k("amadori_deg", T, awf)
    k3 = _k("melanoidin", T, awf)
    k4 = _k("hmf", T, ph_hmf * awf * react ** 0.5)
    k5 = _k("acrylamide", T, react ** 0.5 * awf * (1.0 if pH > 5.5 else 0.5))
    k6 = _k("cml", T, awf)
    k7 = _k("strecker", T, awf)

    def rhs(_t, y):
        S, Lys, Nt, APl, APn, D, MEL, HMF, ACR, CML, STR = y
        r1a = k1 * S * Lys
        r1b = k1 * S * Nt
        r2l, r2n = k2 * APl, k2 * APn
        r3 = k3 * D
        r4 = k4 * S
        r5 = k5 * S * asn
        r6 = k6 * APl
        r7 = k7 * D * aa_free
        return [-r1a - r1b - r4 - r5, -r1a, -r1b, r1a - r2l - r6, r1b - r2n, r2l + r2n - r3 - r7,
                r3, r4, r5, r6, r7]

    y0 = [s_total, lys, nterm, 0, 0, 0, 0, 0, 0, 0, 0]
    t_end = time_min * 60.0
    sol = solve_ivp(rhs, (0.0, t_end), y0, method="LSODA", rtol=1e-6, atol=1e-12)
    if not sol.success:
        warnings.append(f"ODE solver reported: {sol.message}")
    S, LysF, NtF, APl, APn, D, MEL, HMF, ACR, CML, STR = [float(max(0.0, v)) for v in sol.y[:, -1]]
    AP = APl + APn
    A = LysF + NtF

    lys_ret = float(min(1.0, LysF / lys)) if lys > 0 else 1.0       # available (protein-bound) lysine only
    browning = float(MEL / s_total) if s_total > 0 else 0.0
    acr_ug = ACR * MW["acr"]                    # mmol/kg * g/mol = mg/kg -> x1000 = µg/kg
    acr_ug = acr_ug * 1000.0
    hmf_mg = HMF * MW["hmf"]
    cml_mg = CML * MW["cml"]

    risks = {
        "acrylamide": _risk(acr_ug, 200.0),                # EU benchmark order: 200 µg/kg
        "hmf": _risk(hmf_mg, 100.0),                       # platform screening threshold 100 mg/kg
        "cml": _risk(cml_mg, 50.0),                        # no limit; 50 mg/kg as a high-exposure marker
        "lysine_loss": float(1.0 - lys_ret),
        "browning": float(min(1.0, browning * 5.0)),
    }

    comps, aroma = _compounds(
        T, D, STR, S0=s_total, sugar_key=sugar_key, aa=aa_composition,
        cys=cysteine_mg_g_protein, met=methionine_mg_g_protein, prot_g_kg=prot_g_kg, acr_risk=risks["acrylamide"])

    return MechanisticMaillard(
        temperature_c=T, time_min=time_min, sugar_mmol_kg=s_total, amine_mmol_kg=amine0,
        final=dict(S=S, Lys=LysF, Nt=NtF, A=A, AP=AP, D=D, MEL=MEL, HMF=HMF, ACR=ACR, CML=CML, STR=STR),
        lysine_retention=lys_ret, browning_index=browning, acrylamide_ug_kg=acr_ug, hmf_mg_kg=hmf_mg,
        cml_mg_kg=cml_mg, risks=risks, compounds=comps, aroma=aroma, warnings=warnings)


def _compounds(T: float, D: float, STR: float, *, S0: float, sugar_key: str, aa: Optional[Dict[str, float]],
               cys: float, met: float, prot_g_kg: float, acr_risk: float):
    """Compound-level volatile estimate. relative_formation is proportional to the dicarbonyl-driven flux
    and the precursor amino-acid share; odour_activity = relative_formation / odour threshold (dimensionless
    proxy, ranked on a log scale)."""
    aa = aa or {}
    total_flux = STR + 0.5 * D                           # mmol/kg of Strecker-active dicarbonyl turnover
    if total_flux <= 0:
        return [], {c: 0.0 for c in ("meaty", "brothy", "roasted", "malty", "caramel", "burnt", "sulfury", "floral")}
    pentose = sugar_key in ("ribose", "xylose")
    # precursor shares (peptide-pool fractions; Cys/Met fall back to composition-based values)
    share = {k: float(aa.get(k, 0.0)) for k in "ACFGILMSTV"}
    if not aa:
        share["C"] = cys / 1000.0 * 0.5
        share["M"] = met / 1000.0 * 0.5
    thermal_gate = {"strecker": 1.0 if T >= 100 else 0.0, "pyrazine": min(1.0, max(0.0, (T - 110.0) / 50.0)),
                    "thiol": 1.0 if T >= 100 else 0.0, "furan": min(1.0, max(0.0, (T - 100.0) / 60.0))}
    comps: List[Dict] = []
    for name, c in COMPOUNDS.items():
        if c["aa"] is None:
            f = total_flux * thermal_gate["furan"] * (1.0 + (1.0 if pentose and name == "furfural" else 0.0))
            f *= (S0 / (S0 + 50.0)) if S0 > 0 else 0.0
        elif c["cls"] == "roasted":
            prec = share["A"] + share["S"] + share["T"] + share["G"]
            f = total_flux * thermal_gate["pyrazine"] * prec * (2.0 if name.startswith("2-ethyl") else 1.0) * 0.3
        elif c["cls"] == "meaty":
            f = total_flux * thermal_gate["thiol"] * share["C"] * (4.0 if pentose and "furanthiol" in name else 1.0
                                                                 if pentose else 0.25)
        elif name == "dimethyl trisulfide":
            f = total_flux * thermal_gate["thiol"] * share["M"] * 0.15
        else:
            f = total_flux * thermal_gate["strecker"] * share[c["aa"]]
        f = max(0.0, f)
        if f < 1e-9:
            continue
        comps.append({"name": name, "class": c["cls"], "precursor": c["aa"], "threshold_ug_kg": c["thr"],
                      "relative_formation": round(f, 6), "odour_activity": round(f / c["thr"], 4),
                      "note": c["note"]})
    comps.sort(key=lambda x: -x["odour_activity"])

    def sat(x: float) -> float:                         # log-scale squashing of an odour-activity sum
        return float(min(1.0, math.log10(1.0 + x) / 3.0))

    aroma: Dict[str, float] = {}
    for cls in ("meaty", "brothy", "roasted", "malty", "caramel", "sulfury", "floral"):
        aroma[cls] = sat(sum(c["odour_activity"] for c in comps if c["class"] == cls))
    # burnt/bitter-burnt character: extensive browning and acrylamide-risk conditions
    aroma["burnt"] = float(min(1.0, max(0.0, (T - 150.0) / 60.0) * (0.5 + 0.5 * acr_risk)))
    return comps, aroma


def reconcile_profile(heuristic, mech: Optional["MechanisticMaillard"]):
    """Combine the rule-based MaillardProfile with the mechanistic estimate conservatively: every RISK takes the
    larger value, lysine retention the smaller, so a hazard flagged by either model is never hidden by the other.
    Desirability / browning / pyrazine fields stay with the rule-based profile."""
    if mech is None:
        return heuristic
    upd = {
        "acrylamide_risk": round(max(heuristic.acrylamide_risk, mech.risks["acrylamide"]), 3),
        "hmf_risk": round(max(heuristic.hmf_risk, mech.risks["hmf"]), 3),
        "cml_age_risk": round(max(heuristic.cml_age_risk, mech.risks["cml"]), 3),
        "lysine_retention": round(min(heuristic.lysine_retention, mech.lysine_retention), 3),
    }
    return heuristic.model_copy(update=upd)


def reconcile_volatiles(heuristic, mech: Optional["MechanisticMaillard"]):
    """Fold the compound-level aroma classes into the VolatileProfile (max of the two estimates per class)."""
    if mech is None:
        return heuristic
    a = mech.aroma
    upd = {
        "meaty": max(heuristic.meaty, a.get("meaty", 0.0)), "brothy": max(heuristic.brothy, a.get("brothy", 0.0)),
        "roasted": max(heuristic.roasted, a.get("roasted", 0.0)), "malty": max(heuristic.malty, a.get("malty", 0.0)),
        "caramel": max(heuristic.caramel, a.get("caramel", 0.0)), "sulfur": max(heuristic.sulfur, a.get("sulfury", 0.0)),
        "burnt": max(heuristic.burnt, a.get("burnt", 0.0)), "floral": max(heuristic.floral, a.get("floral", 0.0)),
    }
    return heuristic.model_copy(update={k: round(min(1.0, v), 3) for k, v in upd.items()})
