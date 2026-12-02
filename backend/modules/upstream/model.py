"""Vectorised upstream process simulation for one flowsheet over many sampled parameter sets.

Per kg of raw material the state tracks target protein, pigment, phenolics (free / oxidised), lipid, volatile off-notes,
soluble solids and a bitter/toxic marker. Unit operations are removal/transformation fractions drawn from the priors, so a
result is a distribution, not a point. Relative quantities (odour, phenolic load) are reported against a naive reference
flowsheet evaluated on the same parameter draw. Everything is exploratory: see priors.py for evidence tags.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np

from modules.upstream.profiles import Profile

ADDITIVES = ("ascorbate", "edta", "sulfite", "cysteine")
# relative cost units per kg raw material (assumed, pressing = 1.0); not prices
COST = {"blanch": 0.8, "ethanol_prewash": 3.0, "n2": 0.6, "vacuum": 0.9, "chill": 0.8, "ascorbate": 0.5, "edta": 0.3,
        "sulfite": 0.2, "cysteine": 0.6, "press": 1.0, "double": 0.6, "alk_extract": 1.2, "resin": 2.0, "heat": 0.5,
        "isoelectric": 0.5, "heat80": 0.8, "water": 0.5, "ethanol": 3.0, "steam": 1.5, "carbon": 1.2, "polish": 1.5,
        "spray": 2.0}
ENERGY_CU_PER_KWH = 20.0


@dataclass(frozen=True)
class Flowsheet:
    pre: str = "none"                 # none | blanch | ethanol_prewash
    atmosphere: str = "air"           # air | n2 | vacuum
    temp: float = 20.0                # disintegration / extraction temperature, C
    additives: Tuple[str, ...] = ()
    pH: float = 8.5                   # extract route only
    press: str = "single"             # juice route: single | double
    clarify: float = 0.0              # juice route heat clarification temperature (0 = none)
    resin: bool = False               # adsorbent resin on the extract (extract route)
    capture: str = "isoelectric"      # isoelectric | heat80 | none
    wash: str = "none"                # none | water | water2 | ethanol
    deodorise: str = "none"           # none | steam | carbon
    polish: bool = False              # carbon on the hydrolysate
    name: str = ""

    def label(self) -> str:
        bits = [self.pre if self.pre != "none" else "", self.atmosphere if self.atmosphere != "air" else "",
                "cold" if self.temp < 10 else "", "+".join(self.additives), f"pH{self.pH:g}" if self.pH else "",
                "double-press" if self.press == "double" else "", f"heat{self.clarify:g}" if self.clarify else "",
                "resin" if self.resin else "", self.capture, self.wash if self.wash != "none" else "",
                self.deodorise if self.deodorise != "none" else "", "carbon-polish" if self.polish else ""]
        return " | ".join(b for b in bits if b)


def sigm(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -40, 40)))


def _inhib(*effects):
    keep = 1.0
    for e in effects:
        keep = keep * (1.0 - e)
    return 1.0 - keep


def simulate(profile: Profile, fs: Flowsheet, th: Dict[str, np.ndarray], target_share: float = 0.0076, trace=None) -> Dict[str, np.ndarray]:
    g = th
    n = len(g["dm_frac"])
    one = np.ones(n)
    add = set(fs.additives)
    flags = set()
    cost = 0.0
    juice = profile.route == "juice"

    def snap(name):
        if trace is not None:
            pt = (p_main + p_oth + gp) if "p_main" in locals_ok else prot
            trace.append((name, {"protein_g": float(np.median(pt)), "pigment_mg": float(np.median(chl)), "phenolics_g": float(np.median(phen + brown)),
                                 "lipid_g": float(np.median(lipid)), "volatile_idx": float(np.median(vol)), "solubles_g": float(np.median(sol)),
                                 "marker_mg": float(np.median(marker))}))
    locals_ok = set()

    dm_g = 1000.0 * g["dm_frac"]
    prot = dm_g * g["cp_dm"] * g["true_prot_frac"]
    lipid = dm_g * g["lipid_dm"]
    phen = dm_g * g["phenol_dm"]
    chl = 1000.0 * g["chl_fw_mg_g"]
    marker = g["marker_mg_kg"] * one
    sol = dm_g * g["sol_dm"]
    vol_pre = g["vol_pre"] * one
    lox_active = one.copy()
    ppo_active = one.copy()
    sol_f = one.copy()
    ext_f = one.copy()
    vol = np.zeros(n)
    brown = np.zeros(n)
    pheo = np.zeros(n)

    # --- pretreatment -------------------------------------------------------------------------------------------
    if fs.pre == "blanch":
        lox_active = 1 - g["blanch_inact"]
        ppo_active = 1 - g["blanch_inact"]
        sol_f = g["blanch_sol"]
        vol_pre = vol_pre + g["blanch_thermal"]
        cost += COST["blanch"]
    elif fs.pre == "ethanol_prewash":
        lipid = lipid * (1 - g["eth_lipid"])
        phen = phen * (1 - g["eth_phen"])
        chl = chl * (1 - g["eth_chl"])
        marker = marker * (1 - g["marker_eth"])
        vol_pre = vol_pre * (1 - g["eth_vol"])
        prot = prot * (1 - g["eth_prot_loss"])
        lox_active = lox_active * 0.2
        ext_f = g["eth_denat"]
        cost += COST["ethanol_prewash"]
        flags.add("ethanol")

    # --- disintegration / extraction ----------------------------------------------------------------------------
    if fs.atmosphere == "n2":
        o2_vol, o2_brown = 1 - g["n2_vol_red"], 1 - g["n2_brown_red"]
        cost += COST["n2"]
    elif fs.atmosphere == "vacuum":
        o2_vol, o2_brown = 1 - g["vac_vol_red"], 1 - g["n2_brown_red"]
        cost += COST["vacuum"]
    else:
        o2_vol, o2_brown = one, one
    if fs.temp < 10:
        cost += COST["chill"]
    tf_vol = g["lox_q10"] ** ((fs.temp - 20.0) / 10.0)
    tf_brown = 2.0 ** ((fs.temp - 20.0) / 10.0)

    if juice:
        jmass = np.clip((g["pulp_dm"] - g["dm_frac"]) / (g["pulp_dm"] - g["juice_dm"]), 0.2, 0.75)
        rec = g["press1_rec"].copy()
        if fs.press == "double":
            rec = rec + (np.maximum(g["press_cap"], rec) - rec) * g["reextract_eff"]
            cost += COST["double"]
        rec = rec * sol_f
        cost += COST["press"]
        prot_j = prot * rec
        gp = prot_j * g["green_prot_frac"]
        p_main = (prot_j - gp) * g["rub_share"]
        p_oth = (prot_j - gp) * (1 - g["rub_share"])
        chl = chl * g["chl_to_juice"]
        phen = phen * g["phen_to_juice"]
        lipid = lipid * g["lipid_ext"]
        marker = marker * g["marker_ext"]
        sol = sol * g["sol_ext"] if profile.key != "grass_clover" else sol * 0.85
        boost = one
        oxid = one
    else:
        pHf = sigm((fs.pH - g["pH_half"]) / 0.7)
        rec = np.clip(g["rec_max"] * pHf * ext_f * sol_f, 0, 0.98)
        prot_j = prot * rec
        gp = np.zeros(n)
        p_main = prot_j * g["rub_share"]
        p_oth = prot_j * (1 - g["rub_share"])
        chl = chl * g["chl_ext"]
        phen = phen * g["phen_ext"]
        lipid = lipid * g["lipid_ext"]
        marker = marker * g["marker_ext"]
        sol = sol * g["sol_ext"]
        boost = g["extract_vol_boost"]
        oxid = 1 + g["oxid_gamma"] * max(0.0, fs.pH - 8.0)
        cost += COST["alk_extract"]
        if fs.pH >= 10.0:
            flags.add("pH>=10: alkali damage (lysinoalanine, deamidation, darkening) not modelled")
    locals_ok.add("p_main")
    # lipid-derived volatile formation during disintegration (LOX x lipid x O2 x temperature x inhibitors)
    inh_v = (1 - g["edta_vol_red"] * ("edta" in add)) * (1 - g["asc_vol_red"] * ("ascorbate" in add))
    vol = g["k_volatile"] * g["lox_rel"] * lipid * lox_active * tf_vol * o2_vol * inh_v * boost
    vol = vol + vol_pre * 0.5
    if "sulfite" in add:
        vol = vol * (1 - g["sulfite_ald_bind"])
    # phenolic oxidation (PPO enzymatic, or alkaline autoxidation via oxid)
    inh_b = _inhib(g["asc_brown_red"] * ("ascorbate" in add), g["edta_brown_red"] * ("edta" in add),
                   g["sulfite_brown_red"] * ("sulfite" in add), g["cys_brown_red"] * ("cysteine" in add))
    rate = 0.8 * g["brown_k"] * g["ppo_rel"] * ppo_active * tf_brown * o2_brown * oxid
    brown_frac = 1 - np.exp(-rate * (1 - inh_b))
    brown = phen * brown_frac
    phen = phen - brown
    for a in add:
        cost += COST[a]
        if a == "sulfite":
            flags.add("sulfite (allergen label)")
        if a == "cysteine":
            flags.add("cysteine (sulfur note)")

    snap("after disintegration + extraction")
    # --- green-fraction heat clarification (juice route) -------------------------------------------------------
    if juice and fs.clarify:
        T = fs.clarify
        gf = sigm((T - g["T_green"]) / g["w_green"]) * (1 - np.exp(-20.0 / g["tau_heat"]))
        chl = chl * (1 - gf * g["chl_coag_eff"])
        gp = gp * (1 - gf)
        lr = np.clip(sigm((T - g["T_rub"]) / g["w_rub"]) + g["coprecip_loss"] * gf, 0, 0.95)
        p_main = p_main * (1 - lr)
        p_oth = p_oth * (1 - lr)
        phen = phen * (1 - g["heat_phen_coremoval"] * gf)
        marker = marker * (1 - 0.3 * gf)
        jm = np.clip((g["pulp_dm"] - g["dm_frac"]) / (g["pulp_dm"] - g["juice_dm"]), 0.2, 0.75)
        kwh = jm * 4.18 * (T - 15.0) / 3600.0
        cost += COST["heat"] + ENERGY_CU_PER_KWH * float(np.mean(kwh))
    if juice and fs.clarify:
        snap(f"after heat clarification {fs.clarify:g} C")
    # --- adsorbent resin on the extract -------------------------------------------------------------------------
    if fs.resin:
        phen = phen * (1 - g["resin_phen"])
        brown = brown * (1 - 0.5 * g["resin_phen"])
        marker = marker * (1 - g["marker_resin"])
        chl = chl * 0.7
        f = 1 - g["resin_prot_loss"]
        p_main, p_oth, gp = p_main * f, p_oth * f, gp * f
        cost += COST["resin"]
        flags.add("adsorbent resin (regulatory check)")

    # --- protein capture ----------------------------------------------------------------------------------------
    if fs.capture == "isoelectric":
        pHc = 4.5
        cap = g["capture_max"] * np.exp(-0.5 * ((pHc - g["pI"]) / g["pI_width"]) ** 2)
        r_oth = cap * g["other_prot_ratio"]
        p_main, p_oth, gp = p_main * cap, p_oth * r_oth, gp * r_oth
        pheo = np.clip(pheo + (1 - pheo) * sigm((5.5 - pHc) / 0.3) * (1.0 if profile.has_pigment else 0.0), 0, 1)
        chl = chl * g["chl_coppt"]
        phen = phen * g["phen_coppt"]
        brown = brown * g["phen_coppt"]
        marker = marker * g["marker_coppt"]
        lipid = lipid * g["lipid_coppt"]
        sol = sol * g["entrain"]
        vol = vol * g["vol_coppt"] if "vol_coppt" in g else vol * 0.5
        cost += COST["isoelectric"]
    elif fs.capture == "heat80":
        r = g["heat80_rec"]
        p_main, p_oth, gp = p_main * r, p_oth * r, gp * r
        pheo = np.clip(pheo + (1 - pheo) * g["heat80_pheo"] * (1.0 if profile.has_pigment else 0.0), 0, 1)
        chl = chl * g["chl_coppt"]
        phen = phen * g["phen_coppt"]
        brown = brown * g["phen_coppt"]
        marker = marker * g["marker_coppt"]
        lipid = lipid * g["lipid_coppt"]
        sol = sol * g["entrain"]
        vol = vol * 0.7
        cost += COST["heat80"]
    # capture == "none": the clarified liquid / washed gluten goes on as it is

    snap("after protein capture" if fs.capture != "none" else "no capture (liquid carried on)")
    # --- washes -------------------------------------------------------------------------------------------------
    nwash = {"water": 1, "water2": 2}.get(fs.wash, 0)
    for _ in range(nwash):
        f = 1 - g["wash_prot_loss"]
        p_main, p_oth, gp = p_main * f, p_oth * f, gp * f
        sol = sol * (1 - g["wash_sol"])
        phen = phen * (1 - g["wash_phen"])
        vol = vol * (1 - g["wash_vol"])
        marker = marker * (1 - g["marker_water"])
        cost += COST["water"]
    if fs.wash == "ethanol":
        f = 1 - g["eth_prot_loss"]
        p_main, p_oth, gp = p_main * f, p_oth * f, gp * f
        chl = chl * (1 - g["eth_chl"])
        phen = phen * (1 - g["eth_phen"])
        brown = brown * (1 - 0.3 * g["eth_phen"])
        lipid = lipid * (1 - g["eth_lipid"])
        vol = vol * (1 - g["eth_vol"])
        marker = marker * (1 - g["marker_eth"])
        sol = sol * 0.3
        cost += COST["ethanol"]
        flags.add("ethanol (solvent handling, residual limit)")

    if fs.wash != "none":
        snap(f"after {fs.wash} wash")
    # --- deodorisation ------------------------------------------------------------------------------------------
    if fs.deodorise == "steam":
        vol = vol * (1 - g["steam_vol"])
        f = 1 - g["steam_prot_loss"]
        p_main, p_oth, gp = p_main * f, p_oth * f, gp * f
        cost += COST["steam"]
    elif fs.deodorise == "carbon":
        chl = chl * (1 - g["carbon_chl"])
        vol = vol * (1 - g["carbon_vol"])
        phen = phen * (1 - g["carbon_phen"])
        marker = marker * (1 - g["marker_carbon"])
        f = 1 - g["carbon_prot_loss"]
        p_main, p_oth, gp = p_main * f, p_oth * f, gp * f
        cost += COST["carbon"]

    if fs.deodorise != "none":
        snap(f"after {fs.deodorise} deodorisation")
    # --- hydrolysis (papain, from the discovery step) and polish ------------------------------------------------
    vol = vol * (1 + g["bound_vol_release"])
    prot_tot = (p_main + p_oth + gp)
    pep_keep = one.copy()
    if fs.polish:
        chl = chl * (1 - g["polish_chl"])
        vol = vol * (1 - g["polish_vol"])
        phen = phen * (1 - g["polish_phen"])
        marker = marker * (1 - g["marker_carbon"])
        pep_keep = 1 - g["polish_pep_loss"]
        cost += COST["polish"]
    vol = vol * (1 - g["spray_vol"])
    cost += COST["spray"]
    snap("final (after hydrolysis, polish, drying)")

    # --- product quality ----------------------------------------------------------------------------------------
    prot_h = prot_tot * g["hydrolysis_sol"] * pep_keep
    solids = prot_tot + chl / 1000.0 + phen + brown + lipid + sol + marker / 1000.0
    solids = np.maximum(solids, 1e-6)
    purity = prot_tot / solids
    chl_ppm = chl / (solids / 1000.0)                       # mg per kg of product solids
    bi = 20.0 * (brown / solids) + g["spray_brown"] * (1 + sol / np.maximum(prot_tot, 1e-6))   # 5 % oxidised phenolic in the solids ~ 1 unit
    chl_green = chl_ppm * (1 - pheo)
    L = (g["L0"] - g["kL_chl"] * np.log10(1 + chl_ppm / 10.0) - g["kL_brown"] * bi * (1 - g["green_from_brown"] * 0.3))
    a = -g["ka_chl"] * np.log10(1 + chl_green / 10.0) - g["green_from_brown"] * 2.0 * bi
    b = g["b0"] + g["kb_chl"] * np.log10(1 + chl_ppm / 10.0) * (1 + 0.6 * pheo) + g["kb_brown"] * bi
    dE = np.sqrt((87.0 - L) ** 2 + (a - 0.0) ** 2 + (b - 7.0) ** 2)
    out = {
        "protein_g": prot_tot, "hydrolysable_g": prot_h, "purity": purity, "solids_g": solids,
        "chl_ppm": chl_ppm, "L": L, "a": a, "b": b, "dE": dE, "bi": bi, "pheo": pheo,
        "vol_per_prot": vol / np.maximum(prot_tot, 1e-6), "phen_per_prot": (phen + brown) / np.maximum(prot_tot, 1e-6),
        "marker_ppm": marker / (solids / 1000.0),
        "target_peptide_g": prot_h * target_share, "cost": np.full(n, cost), "recovery_extract": rec,
    }
    out["_flags"] = sorted(flags)
    out["_n_steps"] = sum([fs.pre != "none", fs.atmosphere != "air", fs.temp < 10, bool(add), juice and fs.press == "double",
                           bool(fs.clarify), fs.resin, fs.capture != "none", fs.wash != "none", fs.deodorise != "none", fs.polish]) + 3
    return out


def naive_flowsheet(profile: Profile) -> Flowsheet:
    return Flowsheet(pH=profile.pH_options[len(profile.pH_options) // 2] if profile.route == "extract" else 0.0,
                     capture=profile.capture_options[0], name="naive")
