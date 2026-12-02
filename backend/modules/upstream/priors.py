"""Parameter priors for the upstream model.

Every entry is (low, mode, high, evidence, note). Evidence tags:
  L  a number reported in the literature (source in the note)
  Q  literature gives the direction or an order of magnitude only; the range is my assumption
  A  assumption (agronomic / engineering judgement), to be replaced by measurement
Ranges are sampled as triangular distributions by Latin-hypercube, with common random numbers shared by all flowsheets
so that flowsheets are compared on the same draw of the world.
"""
from __future__ import annotations

from typing import Dict, List, Tuple

import numpy as np

PRIORS: Dict[str, Tuple[float, float, float, str, str]] = {
    # feedstock (per kg fresh pasture)
    "dm_frac":          (0.14, 0.18, 0.24, "A", "dry-matter fraction of fresh pasture"),
    "cp_dm":            (0.17, 0.23, 0.29, "A", "crude protein, fraction of DM (ryegrass/clover pasture)"),
    "true_prot_frac":   (0.60, 0.75, 0.88, "A", "true protein as fraction of crude protein (rest is nitrate, free amino acids, amides)"),
    "chl_fw_mg_g":      (1.0, 1.8, 3.0, "A", "chlorophyll a+b, mg per g fresh weight"),
    "phenol_dm":        (0.005, 0.015, 0.035, "A", "soluble phenolics, fraction of DM"),
    "lipid_dm":         (0.025, 0.040, 0.060, "Q", "leaf lipid, fraction of DM; rich in linolenic acid, the C6-aldehyde precursor"),
    "ppo_rel":          (0.2, 0.5, 1.0, "Q", "polyphenol oxidase activity, relative; higher with clover (browning of ryegrass/clover leaf protein is documented)"),
    "k_dm":             (0.015, 0.025, 0.035, "A", "potassium, fraction of DM"),
    "nitrate_dm":       (0.0005, 0.002, 0.008, "A", "nitrate, fraction of DM; varies strongly with fertiliser and season"),
    # pressing
    "pulp_dm":          (0.30, 0.325, 0.35, "L", "pressed pulp DM 32-33 % (white clover / ryegrass pulp, Future Foods 2022 / Frontiers 2019 style data)"),
    "juice_dm":         (0.04, 0.06, 0.08, "A", "juice dry matter fraction"),
    "press1_rec":       (0.35, 0.45, 0.55, "L", "single press captures about 40-50 % of protein in the juice"),
    "press_cap":        (0.65, 0.75, 0.85, "L", "thorough disintegration and re-extraction reaches about 75 %"),
    "reextract_eff":    (0.5, 0.7, 0.9, "A", "share of the gap to the cap closed by a double press / water re-extraction"),
    "rub_share":        (0.35, 0.45, 0.60, "Q", "RuBisCO share of stromal soluble protein"),
    "green_prot_frac":  (0.15, 0.25, 0.35, "A", "chloroplast-membrane-bound protein in the juice that leaves with the green fraction"),
    "chl_to_juice":     (0.25, 0.45, 0.65, "A", "share of chlorophyll reaching the juice (rest stays in the pulp)"),
    "phen_to_juice":    (0.50, 0.65, 0.80, "A", "share of soluble phenolics reaching the juice"),
    # off-flavour formation
    "k_volatile":       (0.8, 1.0, 1.2, "A", "volatile formation scale (index units; only ratios matter)"),
    "lox_q10":          (1.6, 2.0, 2.4, "A", "temperature coefficient of lipoxygenase activity"),
    "n2_vol_red":       (0.50, 0.75, 0.90, "Q", "volatile formation avoided by an inert atmosphere during disintegration (LOX needs O2)"),
    "edta_vol_red":     (0.10, 0.30, 0.50, "Q", "EDTA / chelator reduction of LOX volatile formation (patent literature)"),
    "asc_vol_red":      (0.10, 0.25, 0.40, "Q", "ascorbate reduction of secondary oxidation products"),
    "sulfite_ald_bind": (0.30, 0.50, 0.80, "Q", "share of C6 aldehydes bound by bisulfite"),
    # browning (PPO)
    "n2_brown_red":     (0.50, 0.75, 0.90, "Q", "browning avoided by an inert atmosphere"),
    "asc_brown_red":    (0.30, 0.60, 0.85, "Q", "ascorbate: reduces quinones, but is consumed"),
    "edta_brown_red":   (0.10, 0.30, 0.50, "Q", "EDTA: PPO copper chelation, modest"),
    "sulfite_brown_red": (0.80, 0.93, 0.99, "L", "sulfite inhibits PPO strongly in clover juice (Amer et al. 2021)"),
    "brown_k":          (0.6, 1.0, 1.5, "A", "browning index scale"),
    # heat clarification (green fraction coagulation)
    "T_green":          (42.0, 46.0, 50.0, "Q", "temperature of half-maximal green-fraction coagulation; ryegrass juice is clarified at about 50 C for 30 min, so most of the green fraction must be gone by then"),
    "w_green":          (2.0, 3.0, 4.5, "A", "width of the coagulation transition, C"),
    "tau_heat":         (5.0, 10.0, 18.0, "A", "coagulation time constant, min"),
    "chl_coag_eff":     (0.85, 0.95, 0.99, "Q", "share of bound chlorophyll removed with the coagulum"),
    "coprecip_loss":    (0.04, 0.10, 0.20, "Q", "RuBisCO lost by entrapment per unit of green fraction removed (mild heat loses some protein)"),
    "T_rub":            (60.0, 65.0, 70.0, "A", "RuBisCO denaturation midpoint"),
    "w_rub":            (1.5, 2.5, 4.0, "A", "RuBisCO denaturation width, C"),
    "T_ppo":            (55.0, 60.0, 66.0, "A", "PPO/LOX inactivation midpoint"),
    "heat_phen_coremoval": (0.05, 0.15, 0.30, "Q", "phenolics removed with the coagulum"),
    # isoelectric capture
    "pI":               (4.3, 4.5, 4.7, "Q", "RuBisCO isoelectric point"),
    "pI_width":         (0.35, 0.5, 0.7, "A", "pH width of the precipitation peak"),
    "capture_max":      (0.80, 0.90, 0.97, "Q", "maximum RuBisCO recovery at the pI"),
    "other_prot_ratio": (0.4, 0.6, 0.8, "A", "recovery of non-RuBisCO soluble protein relative to RuBisCO"),
    "chl_coppt":        (0.70, 0.85, 0.95, "A", "chlorophyll that remains in the juice is carried into the precipitate"),
    "phen_coppt":       (0.10, 0.20, 0.35, "A", "phenolics carried into the precipitate"),
    "heat80_rec":       (0.70, 0.85, 0.95, "Q", "recovery by heat precipitation (about 80 C), non-selective"),
    "heat80_pheo":      (0.20, 0.40, 0.60, "A", "chlorophyll converted to olive pheophytin by 80 C"),
    "lipid_coppt":      (0.50, 0.65, 0.80, "A", "lipid carried into the protein precipitate"),
    "entrain":          (0.10, 0.20, 0.35, "A", "juice solids (sugars, K, nitrate) retained in the wet cake"),
    # washes and deodorisation
    "wash_sol":         (0.50, 0.65, 0.80, "A", "soluble solids removed per water wash"),
    "wash_phen":        (0.30, 0.45, 0.60, "A", "phenolics removed per water wash"),
    "wash_vol":         (0.20, 0.35, 0.50, "A", "volatiles removed per water wash"),
    "wash_prot_loss":   (0.01, 0.03, 0.06, "A", "protein lost per water wash"),
    "eth_chl":          (0.60, 0.80, 0.95, "Q", "chlorophyll removed by a 70 % ethanol wash"),
    "eth_phen":         (0.50, 0.70, 0.90, "Q", "polyphenols removed by an ethanol wash (sweet-potato-leaf patent)"),
    "eth_lipid":        (0.50, 0.70, 0.90, "Q", "lipid removed by ethanol"),
    "eth_vol":          (0.80, 0.90, 0.96, "L", "alcohol-washed soy isolates held under one tenth of the major volatiles of conventional isolate (HS-SPME GC-MS study)"),
    "eth_prot_loss":    (0.02, 0.06, 0.15, "A", "protein lost to ethanol"),
    "steam_vol":        (0.50, 0.70, 0.85, "A", "volatiles removed by vacuum steam stripping"),
    "steam_prot_loss":  (0.00, 0.01, 0.03, "A", "protein lost to stripping"),
    "carbon_chl":       (0.30, 0.50, 0.70, "Q", "chlorophyll removed by activated carbon on a protein slurry (carbon failed to remove the green colour in a ryegrass study)"),
    "carbon_vol":       (0.40, 0.60, 0.80, "Q", "volatiles removed by activated carbon"),
    "carbon_phen":      (0.30, 0.45, 0.60, "A", "phenolics removed by activated carbon"),
    "carbon_prot_loss": (0.05, 0.12, 0.20, "A", "protein lost to activated carbon on a slurry"),
    "polish_chl":       (0.50, 0.75, 0.90, "A", "chlorophyll removed by carbon on the clear hydrolysate"),
    "polish_vol":       (0.50, 0.65, 0.80, "A", "volatiles removed by carbon on the hydrolysate"),
    "polish_phen":      (0.40, 0.55, 0.70, "A", "phenolics removed by carbon on the hydrolysate"),
    "polish_pep_loss":  (0.05, 0.12, 0.25, "A", "peptides (incl. hydrophobic ones) lost to carbon"),
    # hydrolysis and drying
    "bound_vol_release": (0.10, 0.25, 0.50, "Q", "protein-bound volatiles liberated by proteolysis"),
    "hydrolysis_sol":   (0.80, 0.90, 0.95, "A", "share of isolate protein solubilised by hydrolysis"),
    "spray_vol":        (0.20, 0.35, 0.55, "A", "volatiles lost in spray drying"),
    "spray_brown":      (0.00, 0.03, 0.10, "A", "browning added by drying"),
    "marker_mg_kg":     (0.0, 0.0, 0.0, "A", "bitter/toxic marker in the raw material, mg/kg (set per feedstock)"),
    "sol_dm":           (0.05, 0.08, 0.12, "A", "soluble solids (sugars, minerals) that travel with the extract, fraction of DM"),
    "lox_rel":          (0.8, 1.0, 1.2, "A", "lipoxygenase activity relative to the grass reference (set per feedstock)"),
    "vol_pre":          (0.0, 0.0, 0.0, "A", "volatiles already present in the raw material (index units)"),
    "rec_max":          (0.65, 0.78, 0.88, "A", "protein extractable at full pH (extract route)"),
    "pH_half":          (6.5, 7.0, 7.5, "A", "pH of half-maximal extraction"),
    "oxid_gamma":       (0.3, 0.6, 1.0, "A", "increase of phenolic oxidation per pH unit above 8"),
    "extract_vol_boost": (2.0, 3.0, 4.0, "L", "wet extraction raises hexanal 2-4 fold over the dry flour (pea varieties)"),
    "lipid_ext":        (0.2, 0.35, 0.5, "A", "lipid reaching the extract"),
    "phen_ext":         (0.6, 0.75, 0.9, "A", "phenolics reaching the extract"),
    "chl_ext":          (0.25, 0.45, 0.65, "A", "pigment reaching the extract"),
    "sol_ext":          (0.5, 0.65, 0.8, "A", "soluble solids reaching the extract"),
    "marker_ext":       (0.5, 0.7, 0.9, "A", "marker reaching the extract"),
    "marker_coppt":     (0.3, 0.5, 0.7, "A", "marker carried into the protein precipitate"),
    "marker_eth":       (0.5, 0.7, 0.9, "Q", "marker removed by an ethanol wash"),
    "marker_water":     (0.05, 0.15, 0.3, "A", "marker removed per water wash"),
    "marker_carbon":    (0.2, 0.35, 0.5, "A", "marker removed by activated carbon"),
    "marker_resin":     (0.5, 0.7, 0.9, "Q", "marker removed by a food-grade adsorbent resin"),
    "blanch_thermal":   (0.0, 3.0, 10.0, "Q", "volatiles generated by the heat of blanching itself (blanching tended to increase hexanal in pea milk)"),
    "vac_vol_red":      (0.60, 0.80, 0.95, "Q", "volatile formation avoided by vacuum disintegration (most effective option in a pea-milk study)"),
    "cys_brown_red":    (0.50, 0.75, 0.90, "Q", "thiol (cysteine) trapping of quinones, as used against sunflower greening"),
    "resin_phen":       (0.70, 0.85, 0.95, "Q", "phenolics removed by a styrene-divinylbenzene resin on the extract"),
    "resin_prot_loss":  (0.01, 0.03, 0.08, "A", "protein lost to the resin step"),
    "eth_denat":        (0.75, 0.88, 0.97, "A", "extractability left after an ethanol pre-wash of the meal"),
    "green_from_brown": (0.0, 0.0, 0.0, "A", "share of oxidised-phenolic colour that is green rather than brown (sunflower chlorogenic acid)"),
    "L0":               (84.0, 87.0, 90.0, "A", "lightness of a clean protein powder"),
    "b0":               (4.0, 7.0, 11.0, "A", "b* of a clean protein powder"),
    "blanch_inact":     (0.90, 0.97, 0.995, "Q", "LOX/PPO inactivated by steam blanching of whole leaf"),
    "blanch_sol":       (0.05, 0.15, 0.30, "Q", "soluble RuBisCO that remains extractable after blanching (it denatures)"),
    # colour model
    "kL_chl":           (2.5, 4.0, 6.0, "A", "L* lost per log10(1 + chlorophyll mg/kg / 10)"),
    "kL_brown":         (4.0, 8.0, 14.0, "A", "L* lost per unit browning index"),
    "ka_chl":           (1.5, 2.5, 4.0, "A", "a* shift (green) per log10(1 + green chlorophyll mg/kg / 10)"),
    "kb_chl":           (0.8, 1.5, 2.5, "A", "b* gain per log10(1 + chlorophyll)"),
    "kb_brown":         (2.0, 4.0, 7.0, "A", "b* gain per unit browning index"),
}

NAMES: List[str] = list(PRIORS)


def _inv_tri(u: np.ndarray, a: float, c: float, b: float) -> np.ndarray:
    if b <= a:
        return np.full_like(u, a)
    fc = (c - a) / (b - a)
    return np.where(u < fc, a + np.sqrt(u * (b - a) * (c - a)), b - np.sqrt((1 - u) * (b - a) * (b - c)))


def sample(n: int, seed: int = 0) -> Dict[str, np.ndarray]:
    """Latin-hypercube draw of n worlds; every flowsheet is evaluated on the same draw."""
    rng = np.random.default_rng(seed)
    out = {}
    for k, (a, c, b, _, _) in PRIORS.items():
        u = (rng.permutation(n) + rng.random(n)) / n
        out[k] = _inv_tri(u, a, c, b)
    return out


def modes() -> Dict[str, np.ndarray]:
    return {k: np.array([v[1]]) for k, v in PRIORS.items()}
