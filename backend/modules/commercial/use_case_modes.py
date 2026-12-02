"""
SAVOUR — Commercial Use-Case Mode Presets
All guidance text is indicative. Requires application-specific validation.
"""
from __future__ import annotations
from typing import Dict, List, Optional, Any
from dataclasses import dataclass, field


@dataclass
class UseCaseMode:
    mode_id: str
    display_name: str
    description: str
    # Objective weights (override PROFILE_WEIGHTS)
    objective_weights: Dict[str, float]
    # Grid search bounds
    recommended_sources: List[str]
    recommended_enzymes: List[List[str]]   # list of enzyme sequences to try
    ph_range: List[float]
    temp_range: List[float]
    time_range: List[float]
    heat_temp_options: List[Optional[float]]
    sugar_type_options: List[str]
    debittering_options: List[str]
    # Recipe card content
    use_case_rationale: str
    suggested_dosage_pct: str              # indicative only
    key_risks: List[str]
    next_validation_steps: List[str]
    # Maps to TargetProfile for objective scoring
    base_target_profile: str


USE_CASE_MODES: Dict[str, UseCaseMode] = {

    "clean_label_flavour_enhancer": UseCaseMode(
        mode_id="clean_label_flavour_enhancer",
        display_name="Clean-Label Flavour Enhancer",
        description=(
            "Enzymatic hydrolysate for kokumi/umami enhancement without MSG or yeast extract. "
            "Prioritises clean taste, low bitterness, and minimal Maillard browning."
        ),
        objective_weights={
            "w_kokumi": 0.35, "w_umami": 0.30, "w_synergy": 0.20,
            "w_brothy": 0.05, "w_roasted": 0.00, "w_yield": 0.10,
            "w_bitter": 0.35, "w_beany": 0.20, "w_burnt": 0.20,
            "w_safety": 0.40, "w_cost": 0.05, "w_uncertainty": 0.05,
        },
        recommended_sources=["soy", "pea", "wheat_gluten", "milk"],
        recommended_enzymes=[
            ["alcalase", "aminopeptidase_n"],
            ["neutrase", "aminopeptidase_n"],
            ["papain", "aminopeptidase_n"],
        ],
        ph_range=[6.5, 7.0, 7.5, 8.0],
        temp_range=[45.0, 50.0, 55.0],
        time_range=[2.0, 4.0, 6.0],
        heat_temp_options=[None],           # no heat — clean label
        sugar_type_options=["none"],        # no added sugar
        debittering_options=["exopeptidase", "mw_cutoff"],
        use_case_rationale=(
            "Enzymatic hydrolysis at mild conditions (≤55°C, no heat treatment) maximises "
            "kokumi/umami peptide yield while minimising Maillard browning and bitter peptide "
            "accumulation. A pure exopeptidase follow-up step trims hydrophobic termini. "
            "Predicted scores are relative heuristics requiring sensory validation."
        ),
        suggested_dosage_pct="0.1–0.5% in final product (indicative; application-specific optimisation required)",
        key_risks=[
            "Residual bitterness if DH exceeds ~30% without exopeptidase step",
            "Allergenicity risk for soy/wheat sources — declare on label",
            "Microbiological stability at high moisture — requires hurdle technology",
        ],
        next_validation_steps=[
            "Sensory panel: kokumi/umami/bitterness triangle test vs. MSG control",
            "LC-MS peptide identification of top predicted kokumi/umami peptides",
            "Allergenicity ELISA for soy/wheat sources",
        ],
        base_target_profile="balanced_savoury",
    ),

    "plant_protein_debittering": UseCaseMode(
        mode_id="plant_protein_debittering",
        display_name="Plant Protein Debittering",
        description=(
            "Reduce bitterness in pea, soy, or legume protein hydrolysates. "
            "Prioritises bitterness reduction and beany/grassy off-flavour control."
        ),
        objective_weights={
            "w_kokumi": 0.15, "w_umami": 0.15, "w_synergy": 0.10,
            "w_brothy": 0.05, "w_roasted": 0.00, "w_yield": 0.15,
            "w_bitter": 0.55, "w_beany": 0.45, "w_burnt": 0.10,
            "w_safety": 0.35, "w_cost": 0.05, "w_uncertainty": 0.05,
        },
        recommended_sources=["pea", "soy", "legume", "wheat_gluten"],
        recommended_enzymes=[
            ["alcalase", "aminopeptidase_n"],
            ["neutrase", "aminopeptidase_n"],
            ["papain", "aminopeptidase_n"],
            # Proline-rich substrates (esp. wheat gluten/gliadin/glutenin): every other
            # endoprotease here is Pro-blocked (forbidden_before=['P']) and leaves Pro-rich
            # repeats undigested. Prolyl endopeptidase is the only enzyme that can cut them.
            ["alcalase", "prolyl_endopeptidase"],
            ["prolyl_endopeptidase", "aminopeptidase_n"],
        ],
        ph_range=[6.5, 7.0, 7.5, 8.0],
        temp_range=[45.0, 50.0, 55.0],
        time_range=[2.0, 4.0, 6.0, 8.0],
        heat_temp_options=[None, 90.0],     # mild heat pretreatment to inactivate LOX
        sugar_type_options=["none"],
        debittering_options=["exopeptidase", "mw_cutoff", "combined"],
        use_case_rationale=(
            "Alcalase (endo) + a pure exopeptidase follow-up sequential hydrolysis is the industry-standard "
            "approach for plant protein debittering. The exopeptidase trims hydrophobic N/C-terminal "
            "residues that drive bitterness. Mild heat pretreatment (90°C, 10 min) inactivates "
            "LOX to reduce beany/grassy volatiles. MW cutoff <1 kDa removes residual bitter "
            "hydrophobic peptides. All predicted bitterness scores are relative heuristics."
        ),
        suggested_dosage_pct="Use as ingredient replacement; dosage depends on application matrix",
        key_risks=[
            "Over-hydrolysis (DH >35%) can increase small bitter peptide fraction",
            "LOX inactivation heat step may cause minor Maillard browning",
            "Pea protein: methoxypyrazine (earthy) not fully captured by current model",
        ],
        next_validation_steps=[
            "Sensory panel: bitterness intensity scale (0–10) vs. unhydrolysed control",
            "GC-MS: hexanal, 2-pentylfuran, 1-octen-3-ol quantification",
            "LC-MS: confirm reduction in LPF, LLLP, VVV peptide fractions",
        ],
        base_target_profile="low_bitter_hydrolysate",
    ),

    "meat_analogue_savoury_booster": UseCaseMode(
        mode_id="meat_analogue_savoury_booster",
        display_name="Meat Analogue Savoury Booster",
        description=(
            "Enhance meaty, brothy, and kokumi character in plant-based meat analogues. "
            "Controlled Maillard reaction for roasted/meaty volatiles."
        ),
        objective_weights={
            "w_kokumi": 0.35, "w_umami": 0.25, "w_synergy": 0.20,
            "w_brothy": 0.20, "w_roasted": 0.15, "w_yield": 0.05,
            "w_bitter": 0.20, "w_beany": 0.35, "w_burnt": 0.15,
            "w_safety": 0.35, "w_cost": 0.05, "w_uncertainty": 0.05,
        },
        recommended_sources=["soy", "pea", "wheat_gluten", "yeast"],
        recommended_enzymes=[
            ["alcalase", "aminopeptidase_n"],
            ["papain", "aminopeptidase_n"],
            ["neutrase", "glutaminase"],
        ],
        ph_range=[6.5, 7.0, 7.5, 8.0],
        temp_range=[50.0, 55.0, 60.0],
        time_range=[3.0, 4.0, 6.0],
        heat_temp_options=[None, 120.0, 140.0],  # Maillard heat step for roasted notes
        sugar_type_options=["none", "glucose", "xylose"],
        debittering_options=["exopeptidase", "none"],
        use_case_rationale=(
            "Controlled Maillard reaction (120–140°C, glucose or xylose) generates pyrazines "
            "and Strecker aldehydes that contribute roasted/meaty character. Glutaminase converts "
            "glutamine to glutamate, boosting umami. Kokumi peptides (EVG-type) enhance "
            "mouthfulness and continuity. Beany/grassy off-flavours must be minimised. "
            "All predicted volatile and taste scores are relative heuristics."
        ),
        suggested_dosage_pct="0.2–1.0% in meat analogue matrix (indicative)",
        key_risks=[
            "Acrylamide formation at T>120°C with asparagine-rich sources",
            "Beany off-flavour from soy/pea LOX if not heat-inactivated",
            "CML/AGE formation at high heat — lysine retention concern",
        ],
        next_validation_steps=[
            "GC-MS: pyrazine and Strecker aldehyde quantification",
            "Sensory panel: meaty/brothy/roasted intensity vs. yeast extract control",
            "Acrylamide LC-MS/MS if T>120°C conditions are used",
        ],
        base_target_profile="roasted_meaty",
    ),

    "fermented_sauce_accelerator": UseCaseMode(
        mode_id="fermented_sauce_accelerator",
        display_name="Fermented Sauce Accelerator",
        description=(
            "Accelerate umami and kokumi development in soy sauce, fish sauce, or "
            "fermented condiment production. Enzymatic pre-hydrolysis to boost free "
            "amino acids and active peptides."
        ),
        objective_weights={
            "w_kokumi": 0.30, "w_umami": 0.40, "w_synergy": 0.20,
            "w_brothy": 0.10, "w_roasted": 0.05, "w_yield": 0.15,
            "w_bitter": 0.25, "w_beany": 0.10, "w_burnt": 0.05,
            "w_safety": 0.35, "w_cost": 0.05, "w_uncertainty": 0.05,
        },
        recommended_sources=["soy", "wheat_gluten", "fish", "yeast"],
        recommended_enzymes=[
            ["alcalase"],
            ["neutrase"],
            ["papain"],
            ["alcalase", "glutaminase"],
        ],
        ph_range=[5.5, 6.0, 6.5, 7.0],
        temp_range=[40.0, 45.0, 50.0, 55.0],
        time_range=[4.0, 8.0, 12.0, 24.0],
        heat_temp_options=[None],
        sugar_type_options=["none"],
        debittering_options=["none", "exopeptidase"],
        use_case_rationale=(
            "Enzymatic pre-hydrolysis at mild pH (5.5–7.0) mimics early fermentation proteolysis, "
            "releasing glutamate-rich peptides and free amino acids that drive umami. Glutaminase "
            "converts glutamine to glutamate for additional umami enhancement. Extended hydrolysis "
            "times (up to 24h) increase DH and free amino acid yield. "
            "Predicted scores are relative heuristics; fermentation matrix effects not modelled."
        ),
        suggested_dosage_pct="Added to fermentation substrate; application-specific",
        key_risks=[
            "Microbiological contamination risk at extended hydrolysis times",
            "Bitter peptide accumulation at DH >40% without exopeptidase",
            "Salt interaction effects on taste not modelled",
        ],
        next_validation_steps=[
            "Free amino acid HPLC: glutamate, aspartate quantification",
            "Sensory panel: umami intensity in sauce matrix",
            "Microbial plate count at each time point",
        ],
        base_target_profile="clean_umami",
    ),

    "yeast_extract_replacement": UseCaseMode(
        mode_id="yeast_extract_replacement",
        display_name="Yeast Extract Replacement",
        description=(
            "Produce a plant-protein hydrolysate with yeast-extract-like umami, "
            "brothy, and nucleotide-synergy character. High nucleotide level from "
            "yeast or mushroom sources."
        ),
        objective_weights={
            "w_kokumi": 0.25, "w_umami": 0.45, "w_synergy": 0.25,
            "w_brothy": 0.15, "w_roasted": 0.05, "w_yield": 0.10,
            "w_bitter": 0.25, "w_beany": 0.15, "w_burnt": 0.10,
            "w_safety": 0.35, "w_cost": 0.05, "w_uncertainty": 0.05,
        },
        recommended_sources=["yeast", "mushroom", "soy"],
        recommended_enzymes=[
            ["alcalase", "aminopeptidase_n"],
            ["neutrase", "aminopeptidase_n"],
            ["papain", "glutaminase"],
        ],
        ph_range=[5.5, 6.0, 6.5, 7.0],
        temp_range=[45.0, 50.0, 55.0],
        time_range=[3.0, 4.0, 6.0],
        heat_temp_options=[None, 100.0],
        sugar_type_options=["none"],
        debittering_options=["exopeptidase", "mw_cutoff"],
        use_case_rationale=(
            "Yeast and mushroom sources have high endogenous nucleotide levels (IMP/GMP), "
            "which synergise with umami peptides (EE, EEE) to produce yeast-extract-like "
            "character. Glutaminase converts glutamine to glutamate. Nucleotide synergy "
            "is modelled via the synergy scorer. "
            "Predicted nucleotide synergy scores are relative heuristics."
        ),
        suggested_dosage_pct="0.1–0.3% in savoury applications (indicative)",
        key_risks=[
            "Purine content (from nucleotides) — relevant for gout-sensitive consumers",
            "Yeast allergenicity — declare on label",
            "Nucleotide degradation at high temperature",
        ],
        next_validation_steps=[
            "HPLC: IMP/GMP quantification in hydrolysate",
            "Sensory panel: umami synergy test (peptide + nucleotide vs. each alone)",
            "Allergenicity assessment for yeast-sensitive consumers",
        ],
        base_target_profile="clean_umami",
    ),

    "low_salt_savoury_enhancer": UseCaseMode(
        mode_id="low_salt_savoury_enhancer",
        display_name="Low-Salt Savoury Enhancer",
        description=(
            "Enhance saltiness perception and savoury character in reduced-sodium "
            "products. Prioritises kokumi mouthfulness and salty-enhancement peptides."
        ),
        objective_weights={
            "w_kokumi": 0.45, "w_umami": 0.25, "w_synergy": 0.20,
            "w_brothy": 0.10, "w_roasted": 0.00, "w_yield": 0.10,
            "w_bitter": 0.30, "w_beany": 0.15, "w_burnt": 0.10,
            "w_safety": 0.40, "w_cost": 0.05, "w_uncertainty": 0.05,
        },
        recommended_sources=["soy", "milk", "wheat_gluten", "yeast"],
        recommended_enzymes=[
            ["alcalase", "aminopeptidase_n"],
            ["neutrase", "aminopeptidase_n"],
            ["ggt", "aminopeptidase_n"],     # GGT for gamma-glutamyl peptide enrichment
        ],
        ph_range=[6.5, 7.0, 7.5, 8.0],
        temp_range=[45.0, 50.0, 55.0],
        time_range=[2.0, 3.0, 4.0],
        heat_temp_options=[None],
        sugar_type_options=["none"],
        debittering_options=["exopeptidase"],
        use_case_rationale=(
            "Kokumi peptides (γ-Glu-Val-Gly, GSH) activate CaSR and enhance saltiness "
            "perception, enabling sodium reduction without taste loss. GGT (γ-glutamyl "
            "transferase) enriches γ-glutamyl peptides. Short hydrolysis times preserve "
            "kokumi-active peptides. "
            "Saltiness enhancement is a predicted relative score; requires sensory validation "
            "in the specific food matrix with sodium reduction."
        ),
        suggested_dosage_pct="0.05–0.2% in reduced-sodium product (indicative)",
        key_risks=[
            "Kokumi effect is matrix-dependent — may not transfer across food systems",
            "GGT activity requires specific pH/temperature optimisation",
            "Residual bitterness at higher DH",
        ],
        next_validation_steps=[
            "Sensory panel: saltiness enhancement test at 25%, 50% NaCl reduction",
            "CaSR activation assay (cell-based) for top predicted kokumi peptides",
            "LC-MS: γ-Glu-Val-Gly and GSH quantification",
        ],
        base_target_profile="kokumi_mouthfulness",
    ),

    "protein_hydrolysate_quality": UseCaseMode(
        mode_id="protein_hydrolysate_quality",
        display_name="Protein Hydrolysate Quality Optimiser",
        description=(
            "Maximise overall hydrolysate quality: balanced savoury taste, "
            "minimal off-flavours, high safety grade, and good peptide yield. "
            "General-purpose industrial hydrolysate production."
        ),
        objective_weights={
            "w_kokumi": 0.25, "w_umami": 0.25, "w_synergy": 0.15,
            "w_brothy": 0.10, "w_roasted": 0.05, "w_yield": 0.20,
            "w_bitter": 0.30, "w_beany": 0.20, "w_burnt": 0.15,
            "w_safety": 0.40, "w_cost": 0.10, "w_uncertainty": 0.05,
        },
        recommended_sources=["soy", "pea", "wheat_gluten", "milk", "fish"],
        recommended_enzymes=[
            ["alcalase"],
            ["alcalase", "aminopeptidase_n"],
            ["neutrase"],
            ["neutrase", "aminopeptidase_n"],
            ["papain"],
        ],
        ph_range=[6.0, 6.5, 7.0, 7.5, 8.0],
        temp_range=[45.0, 50.0, 55.0, 60.0],
        time_range=[2.0, 4.0, 6.0, 8.0],
        heat_temp_options=[None, 90.0, 120.0],
        sugar_type_options=["none", "glucose"],
        debittering_options=["none", "exopeptidase", "mw_cutoff"],
        use_case_rationale=(
            "Broad grid search across enzymes, pH, temperature, and time to identify "
            "conditions that maximise savoury quality while maintaining safety grade A/B. "
            "Yield is weighted more heavily than in taste-focused modes. "
            "All predicted scores are relative heuristics."
        ),
        suggested_dosage_pct="Application-specific; typically 0.1–2.0%",
        key_risks=[
            "Trade-off between DH (yield) and bitterness — optimise for application",
            "Heat treatment improves safety grade but risks Maillard browning",
        ],
        next_validation_steps=[
            "Nitrogen solubility index (NSI) measurement",
            "Sensory panel: overall acceptability",
            "Safety analytics: acrylamide, HMF if heat treatment used",
        ],
        base_target_profile="balanced_savoury",
    ),
}


def get_mode(mode_id: str) -> Optional[UseCaseMode]:
    """Return UseCaseMode for a given mode_id, or None if not found."""
    return USE_CASE_MODES.get(mode_id)


def get_mode_weights(mode_id: str) -> Optional[Dict[str, float]]:
    """Return objective weight dict for a given mode_id, or None if not found."""
    mode = get_mode(mode_id)
    return mode.objective_weights if mode else None


def get_mode_grid_params(mode_id: str) -> Dict[str, Any]:
    """Return grid search parameters for a commercial mode."""
    mode = get_mode(mode_id)
    if mode is None:
        return {}
    return {
        "enzyme_options": mode.recommended_enzymes,
        "ph_values": mode.ph_range,
        "temp_values": mode.temp_range,
        "time_values": mode.time_range,
        "heat_temp_values": mode.heat_temp_options,
        "sugar_types": mode.sugar_type_options,
    }


def list_modes() -> List[Dict[str, str]]:
    """Return a list of {mode_id, display_name, description} for all modes."""
    return [
        {
            "mode_id": m.mode_id,
            "display_name": m.display_name,
            "description": m.description,
            "base_target_profile": m.base_target_profile,
        }
        for m in USE_CASE_MODES.values()
    ]
