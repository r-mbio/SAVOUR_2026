"""
SAVOUR — Pydantic v2 Data Models
All scientific outputs carry explicit uncertainty labels.
"""

from __future__ import annotations

from enum import Enum
from typing import Any, Dict, List, Optional, Tuple
from pydantic import BaseModel, Field, field_validator, model_validator


# ─────────────────────────────────────────────────────────────────────────────
# Enumerations
# ─────────────────────────────────────────────────────────────────────────────

class FoodSourceType(str, Enum):
    SOY = "soy"
    PEA = "pea"
    WHEAT_GLUTEN = "wheat_gluten"
    YEAST = "yeast"
    MILK = "milk"
    MEAT = "meat"
    FISH = "fish"
    MUSHROOM = "mushroom"
    LEGUME = "legume"
    CUSTOM = "custom"


class TargetProfile(str, Enum):
    KOKUMI_UMAMI_RICH = "kokumi_umami_rich"  # Maximize kokumi+umami, hard bitter constraint
    CLEAN_UMAMI = "clean_umami"
    KOKUMI_MOUTHFULNESS = "kokumi_mouthfulness"
    BALANCED_SAVOURY = "balanced_savoury"
    ROASTED_MEATY = "roasted_meaty"
    LOW_BEANY_PLANT = "low_beany_plant"
    LOW_BITTER_HYDROLYSATE = "low_bitter_hydrolysate"
    CUSTOM = "custom"


class CommercialMode(str, Enum):
    CLEAN_LABEL_FLAVOUR_ENHANCER  = "clean_label_flavour_enhancer"
    PLANT_PROTEIN_DEBITTERING     = "plant_protein_debittering"
    MEAT_ANALOGUE_SAVOURY_BOOSTER = "meat_analogue_savoury_booster"
    FERMENTED_SAUCE_ACCELERATOR   = "fermented_sauce_accelerator"
    YEAST_EXTRACT_REPLACEMENT     = "yeast_extract_replacement"
    LOW_SALT_SAVOURY_ENHANCER     = "low_salt_savoury_enhancer"
    PROTEIN_HYDROLYSATE_QUALITY   = "protein_hydrolysate_quality"


class GpuBackendMode(str, Enum):
    OFF = "off"
    GNINA = "gnina"
    ALPHAFOLD = "alphafold"
    BOTH = "both"


class SearchMode(str, Enum):
    STANDARD = "standard"
    EXHAUSTIVE = "exhaustive"


class SugarType(str, Enum):
    GLUCOSE = "glucose"
    XYLOSE = "xylose"
    RIBOSE = "ribose"
    FRUCTOSE = "fructose"
    LACTOSE = "lactose"
    SUCROSE = "sucrose"
    NONE = "none"


class DebitteringStrategy(str, Enum):
    NONE = "none"
    EXOPEPTIDASE = "exopeptidase"
    MW_CUTOFF = "mw_cutoff"
    ADSORPTION = "adsorption"
    FERMENTATION = "fermentation"
    COMBINED = "combined"


class SafetyGrade(str, Enum):
    A = "A"
    B = "B"
    C = "C"
    D = "D"
    F = "F"


class EnzymeID(str, Enum):
    # Endoproteases (pure, known specificity)
    ALCALASE = "alcalase"           # Broad: E,D,K,R,A,L,Y,F
    TRYPSIN = "trypsin"             # Narrow: K,R only
    CHYMOTRYPSIN = "chymotrypsin"   # Aromatic: F,Y,W,L
    PAPAIN = "papain"              # Broad: R,K,F,Y,L,V,A
    BROMELAIN = "bromelain"        # Broad: K,R,A,Y,G
    PEPSIN = "pepsin"              # Aromatic (acidic pH): F,Y,W,L
    NEUTRASE = "neutrase"         # Broad neutral protease
    FICIN = "ficin"               # Broad: E,L,F,Y,V (fig latex cysteine protease)
    PROLYL_ENDOPEPTIDASE = "prolyl_endopeptidase"  # Cleaves AFTER Pro — the only enzyme here that can
    ASPERGILLUS_ORYZAE_PROTEASE = "aspergillus_oryzae_protease"  # Broad fungal protease (koji)
    # Exopeptidases (pure, for debittering)
    AMINOPEPTIDASE_N = "aminopeptidase_n"      # N-terminal trimming
    CARBOXYPEPTIDASE_A = "carboxypeptidase_a"  # C-terminal hydrophobic
    CARBOXYPEPTIDASE_B = "carboxypeptidase_b"  # C-terminal basic
    DIPEPTIDASE = "dipeptidase"                # Dipeptide→AA
    # Modifiers (not proteases)
    GLUTAMINASE = "glutaminase"                # free/peptide Gln→Glu (post-hydrolysis umami)
    PROTEIN_GLUTAMINASE = "protein_glutaminase"  # protein-bound Gln→Glu (pre-hydrolysis, functional)
    GGT = "ggt"                                # γ-Glu transfer (kokumi enhancement)


# ─────────────────────────────────────────────────────────────────────────────
# Composition
# ─────────────────────────────────────────────────────────────────────────────

class Composition(BaseModel):
    """Food matrix composition. All values are weight percentages unless noted."""
    protein_pct: float = Field(default=70.0, ge=0, le=100, description="Protein content %")
    fat_pct: float = Field(default=5.0, ge=0, le=100)
    reducing_sugar_pct: float = Field(default=2.0, ge=0, le=100)
    glucose_pct: float = Field(default=1.0, ge=0, le=100)
    xylose_pct: float = Field(default=0.0, ge=0, le=100)
    ribose_pct: float = Field(default=0.0, ge=0, le=100)
    asparagine_mg_g: float = Field(default=5.0, ge=0, description="Asparagine mg/g dry weight")
    lysine_mg_g: float = Field(default=30.0, ge=0, description="Lysine mg/g protein")
    glutamate_mg_g: float = Field(default=80.0, ge=0, description="Glutamate mg/g protein")
    glutamine_mg_g: float = Field(default=60.0, ge=0)
    cysteine_mg_g: float = Field(default=10.0, ge=0)
    methionine_mg_g: float = Field(default=12.0, ge=0)
    salt_pct: float = Field(default=0.0, ge=0, le=30)
    pH: float = Field(default=7.0, ge=0, le=14)
    water_activity: float = Field(default=0.95, ge=0, le=1.0)
    moisture_pct: float = Field(default=10.0, ge=0, le=100)
    nucleotide_level: float = Field(default=0.0, ge=0, le=10, description="IMP+GMP level g/100g")
    rna_pct: float = Field(default=0.0, ge=0, le=30, description="RNA content, g per 100 g dry matter; input to the nucleotide pathway model (modules.nucleotides), not used by the peptide scorers")
    lox_risk: Optional[float] = Field(default=None, ge=0, le=1,
                                       description="Override LOX risk prior (0-1). If None, inferred from source type.")
    composition_source: str = Field(
        default="user_provided",
        description=(
            "Origin of composition values: "
            "'user_provided' = all values set by user; "
            "'database_prior' = all defaults filled from food matrix DB; "
            "'mixed' = some user-provided, some filled from DB."
        ),
    )


# ─────────────────────────────────────────────────────────────────────────────
# Food Source
# ─────────────────────────────────────────────────────────────────────────────

class FoodSource(BaseModel):
    id: str = Field(default="source_001")
    name: str = Field(default="Soy Protein Isolate")
    source_type: FoodSourceType = FoodSourceType.SOY
    fasta_sequences: List[str] = Field(
        default=[],
        description="List of FASTA-format protein sequences (with or without header lines)"
    )
    peptide_list: List[str] = Field(
        default=[],
        description="Optional: pre-digested peptide sequences to score directly"
    )
    composition: Composition = Field(default_factory=Composition)
    protein_weights: Dict[str, float] = Field(
        default={},
        description=("Optional relative mass share of proteins in the source, keyed by a case-insensitive substring of the FASTA header "
                     "(e.g. {'LEGA_PEA': 0.35, 'VCLC_PEA': 0.25}). Proteins that match no key share the remaining mass equally. "
                     "Empty = every protein counts equally (the default, and what all frozen runs used)."))
    notes: Optional[str] = None


# ─────────────────────────────────────────────────────────────────────────────
# Process Conditions
# ─────────────────────────────────────────────────────────────────────────────

class ProcessCondition(BaseModel):
    enzyme_sequence: List[EnzymeID] = Field(
        default=[EnzymeID.ALCALASE],
        description="Ordered list of enzymes to apply sequentially"
    )
    mode: str = Field(
        default="sequential",
        description="'sequential' = enzymes act one after the other (per-step pH/T/time); 'single' = one enzyme; "
                    "'cocktail' = all enzymes in one pot at one shared pH/temperature (simultaneous action)")
    pH: float = Field(default=7.0, ge=2.0, le=11.0)
    temperature_c: float = Field(default=55.0, ge=20.0, le=80.0)
    hydrolysis_time_h: float = Field(default=4.0, ge=0.1, le=48.0)
    step_pH: Optional[List[float]] = Field(
        default=None,
        description=(
            "Optional per-enzyme pH override for multi-enzyme cascades, same length and "
            "order as enzyme_sequence. If set, each step uses its own pH (e.g. Pepsin at "
            "pH 2 then Trypsin at pH 8, with an implied neutralisation between steps) "
            "instead of one shared pH for the whole cascade. Falls back to `pH` if None."
        ),
    )
    step_temperature_c: Optional[List[float]] = Field(
        default=None,
        description="Optional per-enzyme temperature_c override, same semantics as step_pH.",
    )
    enzyme_substrate_ratio: float = Field(default=2.0, ge=0.1, le=20.0,
                                           description="E/S ratio as % (w/w)")
    step_enzyme_substrate_ratio: Optional[List[float]] = Field(
        default=None,
        description=(
            "Optional per-enzyme E:S ratio override for multi-enzyme cascades, same "
            "semantics as step_pH. Real cascades often use different enzyme loading per "
            "stage. Falls back to enzyme_substrate_ratio if None."
        ),
    )
    step_time_h: Optional[List[float]] = Field(
        default=None,
        description=(
            "Optional per-step hydrolysis time override, same semantics as step_pH. "
            "Without this, hydrolysis_time_h is split evenly across all cascade steps "
            "regardless of how long each stage actually needs."
        ),
    )
    heat_temperature_c: Optional[float] = Field(default=None, ge=80.0, le=220.0,
                                                  description="Post-hydrolysis heat treatment temperature")
    heat_time_min: Optional[float] = Field(default=None, ge=1.0, le=120.0)
    water_activity_heat: float = Field(default=0.6, ge=0.0, le=1.0,
                                        description="Water activity during heat treatment")
    sugar_type: SugarType = SugarType.NONE
    sugar_pct: float = Field(default=0.0, ge=0, le=50)
    debittering_strategy: DebitteringStrategy = DebitteringStrategy.NONE
    fractionation_cutoff_da: Optional[float] = Field(default=None, ge=100, le=10000,
                                                       description="MW cutoff for membrane fractionation (Da)")
    acid_hydrolysis_enabled: bool = Field(default=False,
                                           description="Enable acid hydrolysis mode (triggers 3-MCPD risk assessment)")
    glutaminase_enabled: bool = Field(default=False,
                                       description="Apply glutaminase to convert Gln→Glu (umami enhancement)")
    ggt_enabled: bool = Field(default=False,
                               description="Apply gamma-glutamyl transferase for kokumi peptide enrichment")


# ─────────────────────────────────────────────────────────────────────────────
# Peptide Record
# ─────────────────────────────────────────────────────────────────────────────

class PeptideFeatures(BaseModel):
    """Physicochemical features computed from sequence."""
    length: int
    molecular_weight_da: float
    net_charge_ph7: float
    gravy: float = Field(description="Grand average of hydropathicity (Kyte-Doolittle)")
    aromatic_fraction: float
    aliphatic_fraction: float
    acidic_fraction: float
    basic_fraction: float
    polar_fraction: float
    pro_fraction: float
    cys_met_fraction: float
    n_terminal: str
    c_terminal: str
    gamma_glu_like: bool
    glutathione_like: bool
    hydrophobic_terminal: bool
    ney_q_score: float = Field(description="Ney Q-rule hydrophobicity score (relative)")
    motif_flags: List[str] = Field(default_factory=list)


class TasteScores(BaseModel):
    """
    All scores are predicted relative values (0–1 scale).
    They are NOT absolute sensory measurements.
    Requires experimental validation (sensory panel, e-tongue, receptor assay).
    """
    kokumi_score: float = Field(ge=0, le=1, description="Predicted kokumi activity (relative, 0-1)")
    casr_pharmacophore_score: float = Field(ge=0, le=1, description="CaSR pharmacophore match score")
    gamma_glutamyl_score: float = Field(ge=0, le=1)
    mouthfulness_score: float = Field(ge=0, le=1)
    continuity_score: float = Field(ge=0, le=1)
    umami_score: float = Field(ge=0, le=1, description="Predicted umami activity (relative, 0-1)")
    umami_enhancement_score: float = Field(ge=0, le=1)
    bitter_score: float = Field(ge=0, le=1, description="Predicted bitterness risk (relative, 0-1)")
    sweet_score: float = Field(ge=0, le=1, default=0.0, description="Predicted sweet activity (relative, 0-1)")
    hard_bitter_flag: bool = Field(description="True if peptide matches known bitter motif or exceeds Ney-Q threshold")
    synergy_score: float = Field(ge=0, le=1)
    savoury_score: float = Field(ge=0, le=1, description="Composite savoury quality score")
    ml_confidence: float = Field(ge=0, le=1, description="ML model confidence (0=rules-only, 1=high ML confidence)")


class SafetyFlags(BaseModel):
    """Screening-level safety flags. NOT regulatory compliance."""
    toxicity_flag: bool = False
    toxicity_reason: Optional[str] = None
    allergenicity_flag: bool = False
    allergenicity_reason: Optional[str] = None
    safety_note: str = "Screening estimate only. Requires validated experimental safety assessment."


class PeptideRecord(BaseModel):
    sequence: str
    parent_protein: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    length: int
    abundance: float = Field(default=1.0, ge=0, description="Relative predicted abundance (0-1)")
    enzyme_source: Optional[str] = None
    formation_condition: Optional[str] = None
    features: Optional[PeptideFeatures] = None
    taste: Optional[TasteScores] = None
    safety: Optional[SafetyFlags] = None
    label: str = "predicted"  # always "predicted"


# ─────────────────────────────────────────────────────────────────────────────
# Taste Profile (ingredient-level)
# ─────────────────────────────────────────────────────────────────────────────

class TasteProfile(BaseModel):
    """
    Predicted ingredient-level taste profile.
    All values are relative scores (0–1). Requires sensory validation.
    """
    kokumi: float = Field(ge=0, le=1)
    umami: float = Field(ge=0, le=1)
    bitter: float = Field(ge=0, le=1)
    sweet: float = Field(ge=0, le=1, default=0.0)
    kokumi_intensity: float = Field(
        ge=0, le=1, default=0.0,
        description=(
            "kokumi scaled by overall yield (degree of hydrolysis), not just relative "
            "composition. `kokumi` answers 'what does the peptide mixture taste like, "
            "proportionally' — it is abundance-weighted ACROSS peptides but blind to "
            "how much material exists overall (a barely-hydrolysed and a fully-"
            "hydrolysed batch with the same peptide *mix* report the same `kokumi`). "
            "`kokumi_intensity` answers 'how much kokumi-active material is actually "
            "there' by additionally scaling down for low overall conversion."
        ),
    )
    umami_intensity: float = Field(ge=0, le=1, default=0.0, description="See kokumi_intensity; same yield-scaling for umami.")
    salty_enhancement: float = Field(ge=0, le=1, default=0.0)
    mouthfulness: float = Field(ge=0, le=1)
    continuity: float = Field(ge=0, le=1)
    brothy: float = Field(ge=0, le=1)
    roasted: float = Field(ge=0, le=1)
    beany: float = Field(ge=0, le=1)
    grassy: float = Field(ge=0, le=1)
    rancid: float = Field(ge=0, le=1)
    nutty: float = Field(ge=0, le=1)
    burnt: float = Field(ge=0, le=1)
    sulfur: float = Field(ge=0, le=1)
    astringent: float = Field(ge=0, le=1)
    label: str = "predicted — requires sensory panel validation"


# ─────────────────────────────────────────────────────────────────────────────
# Safety Profile (process-level)
# ─────────────────────────────────────────────────────────────────────────────

class SafetyProfile(BaseModel):
    """
    Predicted process safety profile.
    All risk scores are relative (0–1). NOT regulatory compliance.
    """
    acrylamide_risk: float = Field(ge=0, le=1)
    hmf_risk: float = Field(ge=0, le=1)
    furfural_risk: float = Field(ge=0, le=1)
    cml_age_risk: float = Field(ge=0, le=1)
    lysine_retention: float = Field(ge=0, le=1, description="Fraction of lysine retained (1=no loss)")
    mcpd_risk: float = Field(ge=0, le=1)
    hca_pah_risk: float = Field(ge=0, le=1)
    peptide_toxicity_risk: float = Field(ge=0, le=1)
    allergenicity_risk: float = Field(ge=0, le=1)
    overall_safety_risk: float = Field(ge=0, le=1)
    safety_grade: SafetyGrade = SafetyGrade.A
    safety_flags: List[str] = Field(default_factory=list)
    blocked: bool = False
    block_reasons: List[str] = Field(default_factory=list)
    label: str = "screening estimate — requires validated analytical methods"


# ─────────────────────────────────────────────────────────────────────────────
# Maillard / Chemistry outputs
# ─────────────────────────────────────────────────────────────────────────────

class MaillardProfile(BaseModel):
    """Relative Maillard reaction risk/desirability scores."""
    maillard_desirability: float = Field(ge=0, le=1)
    browning_score: float = Field(ge=0, le=1)
    amadori_fraction: float = Field(ge=0, le=1)
    pyrazine_potential: float = Field(ge=0, le=1)
    furan_potential: float = Field(ge=0, le=1)
    strecker_potential: float = Field(ge=0, le=1)
    acrylamide_risk: float = Field(ge=0, le=1)
    hmf_risk: float = Field(ge=0, le=1)
    furfural_risk: float = Field(ge=0, le=1)
    cml_age_risk: float = Field(ge=0, le=1)
    lysine_retention: float = Field(ge=0, le=1)
    label: str = "relative risk score — not absolute concentration"


class VolatileProfile(BaseModel):
    """Predicted volatile fingerprint (relative intensities)."""
    brothy: float = Field(ge=0, le=1)
    meaty: float = Field(ge=0, le=1)
    roasted: float = Field(ge=0, le=1)
    caramel: float = Field(ge=0, le=1)
    malty: float = Field(ge=0, le=1)
    nutty: float = Field(ge=0, le=1)
    sulfur: float = Field(ge=0, le=1)
    burnt: float = Field(ge=0, le=1)
    green: float = Field(ge=0, le=1)
    beany: float = Field(ge=0, le=1)
    rancid: float = Field(ge=0, le=1)
    floral: float = Field(ge=0, le=1)
    label: str = "predicted relative intensity — requires GC-MS validation"


# ─────────────────────────────────────────────────────────────────────────────
# Docking outputs
# ─────────────────────────────────────────────────────────────────────────────

class DockingHit(BaseModel):
    """
    One peptide-to-receptor docking hit.

    final_score is normalized to 0-1, where higher means a better receptor fit.
    binding_score follows the underlying docking convention (typically kcal/mol).
    """
    peptide: str
    receptor: str
    receptor_label: str
    method: str = "heuristic"
    final_score: float = Field(ge=0, le=1)
    binding_score: float = 0.0
    pharmacophore_score: float = Field(ge=0, le=1)
    confidence: float = Field(default=0.4, ge=0, le=1)
    explanation: str = ""
    details: Dict[str, Any] = Field(default_factory=dict)


class DockingSummary(BaseModel):
    """
    Aggregated docking view for a simulation run.

    This is used as a feedback signal in the build-test-learn loop.
    """
    enabled: bool = False
    used_gnina: bool = False
    receptor_catalog: List[str] = Field(default_factory=lambda: ["casr", "t1r1_t1r3", "sweet_t1r2_t1r3", "t2r"])
    hits: List[DockingHit] = Field(default_factory=list)
    receptor_means: Dict[str, float] = Field(default_factory=dict)
    receptor_best_peptides: Dict[str, List[str]] = Field(default_factory=dict)
    kokumi_signal: float = Field(default=0.0, ge=0, le=1)
    umami_signal: float = Field(default=0.0, ge=0, le=1)
    sweet_signal: float = Field(default=0.0, ge=0, le=1)
    bitter_penalty: float = Field(default=0.0, ge=0, le=1)
    learnability: float = Field(default=0.0, ge=0, le=1)
    notes: List[str] = Field(default_factory=list)
    label: str = "pocket-fit screen (docking): structural compatibility only; fit does not imply binding or activation; not experimentally validated"


# ─────────────────────────────────────────────────────────────────────────────
# Structural biology outputs
# ─────────────────────────────────────────────────────────────────────────────

class ReceptorStructureSpec(BaseModel):
    receptor: str
    receptor_label: str
    sequence: Optional[str] = None
    structure_path: Optional[str] = None
    source: str = "unavailable"
    confidence: float = Field(default=0.0, ge=0, le=1)
    note: str = ""


class StructureRefreshRequest(BaseModel):
    receptors: List[str] = Field(default_factory=lambda: ["casr", "t1r1_t1r3", "sweet_t1r2_t1r3", "t2r"])
    force_generate: bool = False
    save_manifest: bool = True
    external_command: Optional[str] = None
    model_preset: Optional[str] = None


class StructureRefreshItem(BaseModel):
    receptor: str
    receptor_label: str
    status: str
    source: str = ""
    structure_path: Optional[str] = None
    confidence: float = Field(default=0.0, ge=0, le=1)
    note: str = ""


class StructureRefreshResult(BaseModel):
    requested: List[str]
    refreshed: List[StructureRefreshItem] = Field(default_factory=list)
    manifest_path: Optional[str] = None
    alphafold_enabled: bool = False
    command_configured: bool = False
    label: str = "predicted structure refresh — requires validation"


# ─────────────────────────────────────────────────────────────────────────────
# Ingredient Scorecard  (B6)
# Defined here to avoid circular imports.
# compute_scorecard() lives in modules/scoring/ingredient_scorecard.py
# ─────────────────────────────────────────────────────────────────────────────

class IngredientScorecard(BaseModel):
    """
    Predicted ingredient quality scorecard.
    All scores are relative (0–1). Grade is heuristic.
    Requires sensory panel and analytical validation.
    """
    source_name: str
    total_kokumi_load: float = Field(ge=0, le=1, description="Abundance-weighted mean kokumi score")
    total_umami_load: float = Field(ge=0, le=1, description="Abundance-weighted mean umami score")
    total_bitterness_load: float = Field(ge=0, le=1, description="Abundance-weighted mean bitter score")
    off_flavour_load: float = Field(ge=0, le=1, description="Composite beany+grassy+rancid+burnt score")
    safety_penalty: float = Field(ge=0, le=1, description="overall_safety_risk from SafetyProfile")
    ingredient_grade: str = Field(description="Heuristic grade: A / B / C / D / F")
    dominant_positive_drivers: List[str] = Field(
        default_factory=list,
        description="Top peptide sequences by kokumi+umami contribution",
    )
    dominant_negative_drivers: List[str] = Field(
        default_factory=list,
        description="Top peptide sequences by bitter+off-flavour contribution",
    )
    confidence: float = Field(default=0.4, ge=0, le=1)
    uncertainty_reason: str = "Predicted scores; see scoring_backend and the scorecard for model provenance."
    label: str = "predicted scorecard — requires experimental validation"


# ─────────────────────────────────────────────────────────────────────────────
# Fractionation Result  (B7)
# Defined here to avoid circular imports.
# compute_fractionation() lives in modules/scoring/fractionation_module.py
# ─────────────────────────────────────────────────────────────────────────────

class MWFraction(BaseModel):
    """One MW window in a fractionation analysis."""
    label: str = Field(description="Human-readable label, e.g. '<500 Da'")
    mw_min_da: float
    mw_max_da: float = Field(description="Upper bound; use 1e9 for open-ended top fraction")
    peptide_count: int
    bitter_load: float = Field(ge=0, le=1, description="Mean bitter score in fraction")
    kokumi_retention: float = Field(ge=0, le=1, description="Mean kokumi score in fraction")
    umami_retention: float = Field(ge=0, le=1, description="Mean umami score in fraction")
    recommendation: str = Field(description="'enrich' / 'discard' / 'monitor'")
    recommendation_reason: str


class FractionationResult(BaseModel):
    """
    Predicted MW fractionation analysis.
    Recommends which fraction to enrich/discard based on taste scores.
    Requires experimental validation (UF membrane + sensory panel).
    """
    fractions: List[MWFraction] = Field(description="4 MW windows: <500 Da, 500–1000 Da, 1–3 kDa, >3 kDa")
    recommended_fraction: str = Field(description="Label of the fraction with best predicted taste quality")
    rationale: str
    label: str = "predicted fractionation — requires experimental validation"


# ─────────────────────────────────────────────────────────────────────────────
# Simulation Request / Response
# ─────────────────────────────────────────────────────────────────────────────

class SimulationRequest(BaseModel):
    source: FoodSource
    condition: ProcessCondition
    target_profile: TargetProfile = TargetProfile.BALANCED_SAVOURY
    custom_weights: Optional[Dict[str, float]] = None
    max_peptides: int = Field(default=200, ge=1, le=5000)
    gpu_backend_mode: Optional[GpuBackendMode] = None
    run_docking: bool = Field(
        default=True,
        description="Run receptor docking (GNINA runs on CPU even when gpu_backend_mode='off'; ~14 s per "
                    "peptide-receptor pair). Disable for fast screening.")


class SimulationResult(BaseModel):
    request_id: str
    source_name: str
    condition_summary: str
    peptides: List[PeptideRecord]
    taste_profile: TasteProfile
    maillard_profile: MaillardProfile
    volatile_profile: VolatileProfile
    safety_profile: SafetyProfile
    degree_of_hydrolysis: float = Field(description="Estimated DH% (relative)")
    top_kokumi_peptides: List[str]
    top_umami_peptides: List[str]
    top_bitter_peptides: List[str]
    # Scoring modules — computed in run_simulation(), Optional for backward compat
    ingredient_scorecard: Optional[IngredientScorecard] = None
    fractionation_result: Optional[FractionationResult] = None
    docking_summary: Optional[DockingSummary] = None
    agent_summary: Optional[str] = None
    agent_recommendation: Optional[str] = None
    agent_concerns: Optional[List[str]] = None
    # Mechanistic Maillard result (ODE, real units, compound-level volatiles); None when there is no heat step
    maillard_mechanistic: Optional[Dict[str, Any]] = None
    # Source composition AFTER profiling (database priors filled in); composition_source says where values came from
    composition: Optional[Dict[str, Any]] = None
    # The ProcessCondition that was ACTUALLY simulated (after any auto-debittering or
    # docking-guided refinement), so rankings/recipes describe the run that produced
    # these scores rather than the grid point that seeded it.
    condition: Optional[ProcessCondition] = None
    # Which scorers produced the taste scores (ML model vs. rules-only fallback).
    scoring_backend: Optional[str] = None
    scoring_warnings: List[str] = Field(default_factory=list)
    label: str = "predicted simulation — requires experimental validation"


# ─────────────────────────────────────────────────────────────────────────────
# Process Recipe
# ─────────────────────────────────────────────────────────────────────────────

class RecipeStep(BaseModel):
    """One step in a multi-enzyme sequential process."""
    step_number: int
    enzyme_id: str
    enzyme_display_name: str
    pH: float
    temperature_c: float
    duration_h: float
    enzyme_substrate_ratio_pct: float
    notes: str = ""


class ProcessRecipe(BaseModel):
    """
    A complete, reproducible process recipe derived from a recommended condition.
    All predicted outcomes are relative scores requiring experimental validation.
    """
    recipe_id: str
    recipe_name: str
    commercial_mode: Optional[str] = None
    target_profile: str
    source_type: str
    source_name: str

    # Process steps (one per enzyme in sequence)
    steps: List[RecipeStep]

    # Post-hydrolysis treatments
    heat_treatment: Optional[Dict[str, float]] = None
    sugar_addition: Optional[Dict[str, Any]] = None
    debittering_strategy: str = "none"
    fractionation_cutoff_da: Optional[float] = None

    # Predicted outcomes — all labelled as estimates
    predicted_dh_pct: float
    predicted_taste: TasteProfile
    predicted_safety: SafetyProfile
    predicted_maillard: MaillardProfile
    predicted_volatile: VolatileProfile
    objective_score: float
    ingredient_grade: str

    # Drivers
    dominant_positive_drivers: List[str] = Field(default_factory=list)
    dominant_negative_drivers: List[str] = Field(default_factory=list)
    top_kokumi_peptides: List[str] = Field(default_factory=list)
    top_umami_peptides: List[str] = Field(default_factory=list)
    top_bitter_peptides: List[str] = Field(default_factory=list)

    # Confidence
    confidence: float = Field(default=0.4, ge=0, le=1)
    uncertainty_reason: str = "Predicted scores; see scoring_backend and the scorecard for model provenance."

    # Commercial context
    use_case_rationale: str = ""
    suggested_dosage_pct: Optional[str] = None
    key_risks: List[str] = Field(default_factory=list)
    next_validation_steps: List[str] = Field(default_factory=list)

    # Metadata
    created_at: str
    label: str = "predicted recipe — all outcomes require experimental validation"


# ─────────────────────────────────────────────────────────────────────────────
# Optimisation
# ─────────────────────────────────────────────────────────────────────────────

class OptimisationRequest(BaseModel):
    source: FoodSource
    target_profile: TargetProfile = TargetProfile.BALANCED_SAVOURY
    commercial_mode: Optional[CommercialMode] = None
    custom_weights: Optional[Dict[str, float]] = None
    search_mode: SearchMode = SearchMode.STANDARD
    max_enzyme_steps: int = Field(
        default=3, ge=1, le=4,
        description=(
            "Maximum ordered enzyme steps to enumerate in exhaustive mode. "
            "1-3 is the practical range for full sequential hydrolysis search."
        ),
    )
    n_top_results: int = Field(default=20, ge=1, le=100)
    include_pareto: bool = True
    max_runs: int = Field(
        default=200, ge=1, le=500,
        description=(
            "Maximum number of grid conditions to evaluate. "
            "Default 200 for production; use 20-50 for demo-speed optimisation."
        ),
    )
    parallel_workers: Optional[int] = Field(
        default=None, ge=1, le=64,
        description=(
            "Optional override for concurrent optimisation workers. "
            "If omitted, the backend chooses a safe CPU-aware default."
        ),
    )
    gpu_backend_mode: Optional[GpuBackendMode] = None


class RankedCondition(BaseModel):
    rank: int
    condition: ProcessCondition
    objective_score: float
    predicted_taste: TasteProfile
    predicted_safety: SafetyProfile
    explanation: str
    recommended: bool
    # Extended fields — populated from matching SimulationResult
    top_peptides: List[PeptideRecord] = Field(default_factory=list)
    dominant_positive_drivers: List[str] = Field(default_factory=list)
    dominant_negative_drivers: List[str] = Field(default_factory=list)
    docking_summary: Optional[DockingSummary] = None
    confidence: float = Field(default=0.4, ge=0, le=1)
    uncertainty_reason: str = "Predicted scores; see scoring_backend and the scorecard for model provenance."
    recipe: Optional[ProcessRecipe] = None


class ParetoPoint(BaseModel):
    condition: ProcessCondition
    savoury_score: float
    safety_score: float
    bitter_score: float
    is_pareto_optimal: bool


class OptimisationTrial(BaseModel):
    index: int
    condition: ProcessCondition
    objective_score: float = Field(ge=0, le=1)
    kokumi: float = Field(ge=0, le=1)
    umami: float = Field(ge=0, le=1)
    bitter: float = Field(ge=0, le=1)
    safety_risk: float = Field(ge=0, le=1)
    used_gnina: bool = False
    valid: bool = True


class OptimisationResult(BaseModel):
    best_conditions: List[RankedCondition]
    pareto_front: List[ParetoPoint]
    trials: List[OptimisationTrial] = Field(default_factory=list)
    top_peptides: List[PeptideRecord]
    recipes: List[ProcessRecipe] = Field(default_factory=list)
    explanation: str
    next_experiments: List[str]
    commercial_mode: Optional[str] = None
    label: str = "predicted optimisation — requires experimental validation"


# ─────────────────────────────────────────────────────────────────────────────
# DBTL Loop
# ─────────────────────────────────────────────────────────────────────────────

class DBTLObjective(str, Enum):
    KOKUMI = "kokumi"
    KOKUMI_UMAMI = "kokumi_umami"
    UMAMI = "umami"


class DBTLIteration(BaseModel):
    iteration: int
    objective: DBTLObjective
    condition: ProcessCondition
    objective_score: float = Field(ge=0, le=1)
    simulation_result: SimulationResult
    docking_summary: Optional[DockingSummary] = None
    refinement_notes: List[str] = Field(default_factory=list)
    converged: bool = False
    reason: str = ""


class DBTLResult(BaseModel):
    objective: DBTLObjective
    source_name: str
    iterations: int
    converged: bool
    convergence_reason: str
    best_condition: ProcessCondition
    best_objective_score: float = Field(ge=0, le=1)
    best_simulation_result: SimulationResult
    best_docking_summary: Optional[DockingSummary] = None
    history: List[DBTLIteration] = Field(default_factory=list)
    used_gnina: bool = False
    next_experiment: Optional[ProcessCondition] = None
    label: str = "predicted DBTL run — requires experimental validation"


class DBTLRequest(BaseModel):
    source: FoodSource
    objective: DBTLObjective = DBTLObjective.KOKUMI_UMAMI
    max_iterations: int = Field(default=5, ge=1, le=20)
    initial_condition: Optional[ProcessCondition] = None
    commercial_mode: Optional[CommercialMode] = None
    min_objective_score: float = Field(default=0.45, ge=0, le=1)
    max_peptides: int = Field(default=200, ge=1, le=5000)
    gpu_backend_mode: Optional[GpuBackendMode] = None


# ─────────────────────────────────────────────────────────────────────────────
# Recipe Build Request
# ─────────────────────────────────────────────────────────────────────────────

class RecipeBuildRequest(BaseModel):
    simulation_result: SimulationResult
    target_profile: Optional[TargetProfile] = None
    commercial_mode: Optional[CommercialMode] = None
    objective_score: float = Field(default=0.5, ge=0, le=1)
    rank: int = Field(default=1, ge=1)
    condition: Optional[ProcessCondition] = None
    """
    The ProcessCondition used to generate the simulation_result.
    If provided, it is preserved in the RankedCondition passed to build_recipe().
    If omitted, a default ProcessCondition is used (B9 fix).
    """


# ─────────────────────────────────────────────────────────────────────────────
# DOE
# ─────────────────────────────────────────────────────────────────────────────

class DOERun(BaseModel):
    run_id: int
    condition: ProcessCondition
    # Model-predicted objective for this run, or None when the plan was generated
    # without a protein source (no simulation was possible). Never a placeholder.
    predicted_score: Optional[float] = None
    run_type: str = Field(description="'experimental', 'control_no_enzyme', 'control_heat_only', etc.")
    rationale: str
    is_control: bool = False


class DOEPlan(BaseModel):
    n_runs: int
    runs: List[DOERun]
    design_type: str = Field(description="'fractional_factorial', 'latin_hypercube', 'full_factorial'")
    factors: List[str]
    responses: List[str]
    notes: str


# ─────────────────────────────────────────────────────────────────────────────
# Report
# ─────────────────────────────────────────────────────────────────────────────

class ReportRequest(BaseModel):
    simulation_result: SimulationResult
    optimisation_result: Optional[OptimisationResult] = None
    doe_plan: Optional[DOEPlan] = None
    format: str = Field(default="markdown", description="'markdown' or 'html'")


class ReportResult(BaseModel):
    content: str
    format: str
    filename: str


# ─────────────────────────────────────────────────────────────────────────────
# Natural-language orchestration
# ─────────────────────────────────────────────────────────────────────────────

class OrchestrationTool(str, Enum):
    SIMULATION = "simulation"
    OPTIMISATION = "optimisation"
    DBTL = "dbtl"
    REPORT = "report"


class NaturalLanguageOrchestrationRequest(BaseModel):
    prompt: str = Field(min_length=1)
    source: FoodSource
    commercial_mode: Optional[CommercialMode] = None
    preferred_target_profile: Optional[TargetProfile] = None
    preferred_objective: Optional[DBTLObjective] = None
    include_report: bool = True
    gpu_backend_mode: Optional[GpuBackendMode] = None
    search_mode: Optional[SearchMode] = None
    max_runs: Optional[int] = Field(default=None, ge=1, le=500)
    max_iterations: Optional[int] = Field(default=None, ge=1, le=20)
    max_enzyme_steps: Optional[int] = Field(default=None, ge=1, le=4)
    n_top_results: Optional[int] = Field(default=None, ge=1, le=100)


class OrchestrationPlan(BaseModel):
    intent: str
    primary_tool: OrchestrationTool
    target_profile: Optional[TargetProfile] = None
    dbtl_objective: Optional[DBTLObjective] = None
    search_mode: SearchMode = SearchMode.STANDARD
    include_report: bool = True
    used_llm: bool = False
    llm_backend: str = "deterministic"
    notes: List[str] = Field(default_factory=list)
    warnings: List[str] = Field(default_factory=list)


class NaturalLanguageOrchestrationResult(BaseModel):
    prompt: str
    used_llm: bool
    plan: OrchestrationPlan
    tool_runs: List[str] = Field(default_factory=list)
    simulation_result: Optional[SimulationResult] = None
    optimisation_result: Optional[OptimisationResult] = None
    dbtl_result: Optional[DBTLResult] = None
    report_result: Optional[ReportResult] = None
    warnings: List[str] = Field(default_factory=list)
    label: str = "orchestration result — ranking and scores come only from deterministic tools"


# ─────────────────────────────────────────────────────────────────────────────
# Bayesian optimiser
# ─────────────────────────────────────────────────────────────────────────────

class BayesianAskRequest(BaseModel):
    source: FoodSource
    target_profile: TargetProfile
    session_id: str
    n_suggestions: int = Field(default=1, ge=1, le=5)


class BayesianAskResult(BaseModel):
    session_id: str
    suggested_conditions: List[ProcessCondition]
    acquisition_scores: List[float]
    iteration: int


class BayesianTellRequest(BaseModel):
    session_id: str
    condition: ProcessCondition
    observed_score: float = Field(ge=0, le=1, description="Experimentally measured quality score")
    observed_safety: float = Field(ge=0, le=1)
    notes: Optional[str] = None


class BayesianTellResult(BaseModel):
    session_id: str
    n_observations: int
    model_updated: bool
    next_suggestion_available: bool
