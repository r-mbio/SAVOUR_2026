"""Feedstock profiles for the upstream model.

A profile sets the raw-material composition and the chemistry of its off-flavour / off-colour drivers. Values are
typical-literature or assumption ranges (tag A/Q/L as in priors.py), NOT measurements of a particular batch. Replace them
with your own composition data (and calibrate, see calibrate.py) before relying on a number.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Dict, Tuple

from modules.upstream.priors import PRIORS

T = Tuple[float, float, float, str, str]


@dataclass(frozen=True)
class Profile:
    key: str
    label: str
    route: str                       # "juice" (press the wet material) or "extract" (suspend meal/flour in water)
    marker_name: str
    marker_spec_ppm: float           # proposed ceiling in the isolate (0 = no marker spec)
    pH_options: Tuple[float, ...] = (8.5,)
    capture_options: Tuple[str, ...] = ("isoelectric", "heat80")
    has_pigment: bool = False
    overrides: Dict[str, T] = field(default_factory=dict)
    notes: str = ""

    def priors(self) -> Dict[str, T]:
        out = dict(PRIORS)
        for k, (a, m, b, ev, note) in self.overrides.items():
            out[k] = (a, m, b, ev, note or f"{self.key} typical range (replace with batch data)")
        return out


def _t(a, m, b, ev="A", note=""):
    return (a, m, b, ev, note)


PROFILES: Dict[str, Profile] = {p.key: p for p in [
    Profile("grass_clover", "Pasture grass (ryegrass / white clover)", "juice", "none", 0.0, (6.5,), has_pigment=True,
            notes="Fresh leaf, pressed to green juice. RuBisCO-rich; chlorophyll and LOX volatiles dominate."),
    Profile("pea", "Pea (dehulled flour)", "extract", "saponin", 3000.0, (7.5, 8.5, 9.5), overrides={
        "dm_frac": _t(0.88, 0.90, 0.92), "cp_dm": _t(0.22, 0.25, 0.28), "true_prot_frac": _t(0.90, 0.95, 0.98),
        "lipid_dm": _t(0.010, 0.020, 0.030), "phenol_dm": _t(0.002, 0.004, 0.008), "chl_fw_mg_g": _t(0, 0.0, 0.0),
        "ppo_rel": _t(0.05, 0.1, 0.3), "lox_rel": _t(0.6, 0.9, 1.1), "vol_pre": _t(2, 5, 12),
        "sol_dm": _t(0.06, 0.10, 0.14), "marker_mg_kg": _t(1000, 2500, 5000, "A", "saponins; bitter / astringent"),
        "rec_max": _t(0.65, 0.78, 0.88), "pH_half": _t(6.5, 7.0, 7.5), "rub_share": _t(0.6, 0.75, 0.88),
        "capture_max": _t(0.80, 0.90, 0.97), "oxid_gamma": _t(0.2, 0.4, 0.8), "blanch_sol": _t(0.6, 0.8, 0.95),
        "marker_ext": _t(0.5, 0.7, 0.9), "marker_eth": _t(0.6, 0.8, 0.92), "L0": _t(82, 85, 88)},
        notes="Beany C6 aldehydes dominate; wet extraction raises hexanal 2-4 fold."),
    Profile("soy", "Soy (defatted white flakes)", "extract", "saponin/isoflavone", 8000.0, (7.5, 8.5, 9.5), overrides={
        "dm_frac": _t(0.90, 0.92, 0.94), "cp_dm": _t(0.48, 0.52, 0.56), "true_prot_frac": _t(0.92, 0.96, 0.99),
        "lipid_dm": _t(0.005, 0.012, 0.025), "phenol_dm": _t(0.004, 0.010, 0.018), "chl_fw_mg_g": _t(0, 0.0, 0.0),
        "ppo_rel": _t(0.05, 0.1, 0.3), "lox_rel": _t(0.3, 0.8, 1.1, "Q", "toasting inactivates LOX; white flakes keep it"),
        "vol_pre": _t(2, 6, 15), "sol_dm": _t(0.14, 0.20, 0.26), "marker_mg_kg": _t(5000, 12000, 22000, "A", "soyasaponins + isoflavones"),
        "rec_max": _t(0.68, 0.80, 0.90), "pH_half": _t(6.5, 7.0, 7.5), "rub_share": _t(0.7, 0.8, 0.9),
        "capture_max": _t(0.85, 0.92, 0.97), "blanch_sol": _t(0.6, 0.8, 0.95), "marker_eth": _t(0.55, 0.75, 0.9),
        "L0": _t(82, 85, 88)}, notes="Alcohol washing is the classic deflavouring route."),
    Profile("wheat_gluten", "Wheat gluten (wet-washed)", "extract", "none", 0.0, (6.0,), capture_options=("none",), overrides={
        "dm_frac": _t(0.86, 0.88, 0.90), "cp_dm": _t(0.11, 0.13, 0.15), "true_prot_frac": _t(0.92, 0.96, 0.99),
        "lipid_dm": _t(0.012, 0.022, 0.035), "phenol_dm": _t(0.001, 0.003, 0.006), "chl_fw_mg_g": _t(0, 0.0, 0.0),
        "ppo_rel": _t(0.02, 0.08, 0.2), "lox_rel": _t(0.05, 0.15, 0.3), "vol_pre": _t(0.5, 1.5, 4),
        "sol_dm": _t(0.70, 0.78, 0.84), "rec_max": _t(0.75, 0.85, 0.92), "pH_half": _t(5.0, 5.5, 6.0),
        "sol_ext": _t(0.01, 0.03, 0.06), "extract_vol_boost": _t(1.0, 1.3, 1.8), "rub_share": _t(0.8, 0.9, 0.95),
        "blanch_sol": _t(0.5, 0.75, 0.95), "L0": _t(80, 84, 88), "b0": _t(8, 12, 16)},
        notes="Mild flavour; starch washed out, no precipitation step."),
    Profile("rice", "Rice (broken / brown rice, alkaline extraction)", "extract", "none", 0.0, (9.0, 10.0), overrides={
        "dm_frac": _t(0.86, 0.88, 0.90), "cp_dm": _t(0.07, 0.09, 0.11), "true_prot_frac": _t(0.92, 0.96, 0.99),
        "lipid_dm": _t(0.015, 0.025, 0.035), "phenol_dm": _t(0.002, 0.005, 0.010), "chl_fw_mg_g": _t(0, 0.0, 0.0),
        "ppo_rel": _t(0.05, 0.15, 0.4), "lox_rel": _t(0.05, 0.1, 0.3, "Q", "bran lipase / rancidity rather than LOX"), "vol_pre": _t(1, 3, 8),
        "sol_dm": _t(0.80, 0.86, 0.90), "sol_ext": _t(0.02, 0.05, 0.10), "rec_max": _t(0.50, 0.68, 0.82), "pH_half": _t(8.0, 8.8, 9.5),
        "capture_max": _t(0.70, 0.85, 0.95), "rub_share": _t(0.7, 0.8, 0.9), "blanch_sol": _t(0.6, 0.8, 0.95),
        "L0": _t(82, 85, 88)}, notes="Glutelin is poorly soluble; safety item is arsenic/cadmium, not modelled."),
    Profile("rapeseed", "Rapeseed / canola (cold-press cake)", "extract", "sinapine + kaempferol glycoside", 3000.0, (8.5, 9.5), overrides={
        "dm_frac": _t(0.90, 0.92, 0.94), "cp_dm": _t(0.32, 0.36, 0.40), "true_prot_frac": _t(0.88, 0.93, 0.97),
        "lipid_dm": _t(0.05, 0.09, 0.14), "phenol_dm": _t(0.030, 0.050, 0.080, "L", "about ten times soy"), "chl_fw_mg_g": _t(0.0, 0.05, 0.2),
        "ppo_rel": _t(0.1, 0.3, 0.6), "lox_rel": _t(0.1, 0.3, 0.6), "vol_pre": _t(2, 6, 14),
        "sol_dm": _t(0.12, 0.18, 0.24), "marker_mg_kg": _t(8000, 13000, 20000, "Q", "sinapine; a sinapoyl kaempferol glycoside is the identified bitter compound"),
        "rec_max": _t(0.50, 0.65, 0.80), "pH_half": _t(7.5, 8.2, 8.8), "rub_share": _t(0.4, 0.55, 0.7),
        "capture_max": _t(0.35, 0.55, 0.75, "Q", "napin is basic and escapes isoelectric capture; historical yields near 20 %"),
        "oxid_gamma": _t(1.0, 1.8, 3.0), "marker_ext": _t(0.7, 0.85, 0.95), "marker_coppt": _t(0.4, 0.6, 0.8),
        "marker_eth": _t(0.7, 0.85, 0.95, "L", "ethanol washing significantly reduced sinapine"), "L0": _t(78, 83, 87)},
        notes="Phenolic oxidation darkens the isolate; glucosinolates and myrosinase not modelled."),
    Profile("sunflower", "Sunflower (cold-press cake)", "extract", "chlorogenic acid", 2000.0, (6.0, 8.5, 10.0), overrides={
        "dm_frac": _t(0.90, 0.92, 0.94), "cp_dm": _t(0.30, 0.35, 0.40), "true_prot_frac": _t(0.88, 0.93, 0.97),
        "lipid_dm": _t(0.05, 0.09, 0.14), "phenol_dm": _t(0.015, 0.030, 0.050), "chl_fw_mg_g": _t(0, 0.0, 0.0),
        "ppo_rel": _t(0.1, 0.3, 0.6), "lox_rel": _t(0.1, 0.25, 0.5), "vol_pre": _t(2, 6, 14),
        "sol_dm": _t(0.12, 0.18, 0.24), "marker_mg_kg": _t(15000, 25000, 40000, "A", "chlorogenic acid"),
        "rec_max": _t(0.55, 0.70, 0.82), "pH_half": _t(7.0, 7.8, 8.5), "rub_share": _t(0.6, 0.75, 0.88),
        "capture_max": _t(0.80, 0.90, 0.96, "L", "isoelectric isolates reach >94 % protein, CGA <0.2 %"),
        "oxid_gamma": _t(1.5, 2.5, 4.0, "L", "alkaline oxidation of chlorogenic acid gives green pigments"),
        "green_from_brown": _t(0.5, 1.0, 1.5), "marker_ext": _t(0.7, 0.85, 0.95), "marker_coppt": _t(0.1, 0.25, 0.4),
        "marker_eth": _t(0.8, 0.9, 0.97), "marker_resin": _t(0.8, 0.9, 0.97, "L", "SDVB resin removes co-extracted phenolics"),
        "L0": _t(78, 83, 87)}, notes="Greening at alkaline pH from chlorogenic acid + protein amino groups."),
    Profile("potato", "Potato (tuber juice, patatin / protease-inhibitor)", "juice", "glycoalkaloid", 150.0, (6.0,),
            capture_options=("heat80", "isoelectric"), overrides={
        "dm_frac": _t(0.18, 0.21, 0.25), "cp_dm": _t(0.08, 0.10, 0.13), "true_prot_frac": _t(0.55, 0.68, 0.80),
        "lipid_dm": _t(0.002, 0.004, 0.008), "phenol_dm": _t(0.003, 0.006, 0.012), "chl_fw_mg_g": _t(0, 0.0, 0.0),
        "ppo_rel": _t(0.7, 0.9, 1.0, "Q", "tuber PPO is high"), "lox_rel": _t(0.1, 0.2, 0.4), "k_dm": _t(0.015, 0.02, 0.028),
        "sol_dm": _t(0.05, 0.08, 0.12), "sol_ext": _t(0.7, 0.85, 0.95), "pulp_dm": _t(0.26, 0.30, 0.35), "juice_dm": _t(0.03, 0.045, 0.06),
        "press1_rec": _t(0.5, 0.65, 0.8), "press_cap": _t(0.7, 0.8, 0.9), "rub_share": _t(0.3, 0.4, 0.5),
        "green_prot_frac": _t(0.0, 0.0, 0.0), "chl_to_juice": _t(0, 0, 0), "pI": _t(4.7, 5.0, 5.3),
        "marker_mg_kg": _t(20, 60, 200, "A", "total glycoalkaloids in peeled flesh; skin and sprouts are far higher"), "marker_ext": _t(0.5, 0.7, 0.9),
        "marker_coppt": _t(0.6, 0.8, 0.95, "L", "heat coagulation co-precipitates glycoalkaloids with the protein"),
        "marker_eth": _t(0.8, 0.92, 0.98, "L", "water-ethanol at pH 3-6 brings glycoalkaloid below 150 ppm"),
        "marker_water": _t(0.05, 0.12, 0.25), "L0": _t(78, 84, 88)},
        notes="Heat coagulation traps glycoalkaloids; PPO browning is the colour problem."),
    Profile("bsg", "Brewer's spent grain (wet, from the mash tun)", "extract", "hop residues / phenolics", 0.0, (9.0, 10.0, 11.0), overrides={
        "dm_frac": _t(0.20, 0.24, 0.28, "Q", "fresh spent grain is about 75-80 % water"), "cp_dm": _t(0.15, 0.24, 0.30, "L", "12-31 % of dry matter across studies; up to about 30 % (reviews, Lynch 2016 and others)"),
        "true_prot_frac": _t(0.85, 0.92, 0.97), "lipid_dm": _t(0.04, 0.08, 0.12, "L", "3-13 % in the literature compilations"),
        "phenol_dm": _t(0.01, 0.025, 0.05, "A", "ferulic/p-coumaric acids bound to arabinoxylan, lignin-derived phenolics"), "chl_fw_mg_g": _t(0, 0.0, 0.0),
        "ppo_rel": _t(0.0, 0.05, 0.2, "Q", "enzymes largely denatured in malting, kilning and mashing"), "lox_rel": _t(0.0, 0.1, 0.3, "Q", "denatured by kilning and mashing"),
        "vol_pre": _t(5, 15, 30, "A", "malty and cooked-grain volatiles already present"), "sol_dm": _t(0.03, 0.06, 0.10),
        "rec_max": _t(0.30, 0.50, 0.75, "Q", "one alkaline extraction took about 45 % of the protein in the literature; sequential strong-alkali extraction reached 82-85 % of total protein"),
        "pH_half": _t(8.5, 9.5, 10.5, "A", "protein is bound in a fibre matrix; extraction needs high pH"), "rub_share": _t(0.6, 0.75, 0.9),
        "marker_mg_kg": _t(0, 0, 0, "A", "no marker limit set; hop bitter acids and phenolics are not modelled as a marker"), "L0": _t(60, 68, 76, "A", "isolates are brown from phenolics and Maillard products of kilning")},
        notes="Fibre-bound protein (arabinoxylan, lignin): yield is the problem, not flavour. Protein in the raw material is mostly hordein and glutelin."),
    Profile("okara", "Okara (soy pulp from soymilk or tofu making)", "extract", "saponin/isoflavone", 8000.0, (7.5, 8.5, 9.5), overrides={
        "dm_frac": _t(0.15, 0.20, 0.25, "L", "fresh okara is 76-80 % water"), "cp_dm": _t(0.24, 0.28, 0.35, "L", "25-28 % in one review, 20-30 % and up to about 35 % in others"),
        "true_prot_frac": _t(0.90, 0.95, 0.98), "lipid_dm": _t(0.08, 0.10, 0.13, "L", "9-11 % in one review, 8-15 % elsewhere"),
        "phenol_dm": _t(0.004, 0.010, 0.020, "A", "most isoflavones leave with the soymilk"), "chl_fw_mg_g": _t(0, 0.0, 0.0),
        "ppo_rel": _t(0.05, 0.1, 0.3), "lox_rel": _t(0.2, 0.5, 0.9, "Q", "depends on how hot the soymilk was ground; raw soy lipoxygenase is only partly inactivated"),
        "vol_pre": _t(5, 15, 40, "A", "beany volatiles"), "sol_dm": _t(0.04, 0.07, 0.11),
        "rec_max": _t(0.40, 0.60, 0.80, "A", "the residual protein is fibre-bound, so less extractable than in soy flour"),
        "marker_mg_kg": _t(1500, 4000, 9000, "A", "saponins and isoflavones left in the pulp after soymilk extraction"), "marker_ext": _t(0.5, 0.7, 0.9),
        "marker_coppt": _t(0.3, 0.5, 0.7), "marker_eth": _t(0.55, 0.75, 0.9), "L0": _t(72, 80, 86, "A")},
        notes="A food-grade, already-heated side stream; the protein is soy glycinin and beta-conglycinin that the soymilk step did not extract."),
]}


# the same side streams judged for a savoury-ingredient (hydrolysate) use, where colour and aroma limits are relaxed (Spec.savoury in search.py)
for _k in ("bsg", "okara"):
    PROFILES[_k + "_savoury"] = replace(PROFILES[_k], key=_k + "_savoury", label=PROFILES[_k].label + ", savoury-ingredient grade")
