"""
SAVOUR — Peptide discovery schemas.

All scores are predictions (relative 0-1 scales), never measurements. Every candidate
carries its evidence level (literature-reported vs. predicted) and the scoring backend
that produced it so results cannot be mistaken for validated findings.
"""
from __future__ import annotations
from typing import Dict, List, Optional

from pydantic import BaseModel, Field, model_validator

from core.schemas import FoodSource, GpuBackendMode, ProcessCondition, ProcessRecipe, FoodSourceType

TASTE_AXES = ("umami", "kokumi", "sweet", "meaty", "brothy", "mouthfulness")


class DiscoveryConstraints(BaseModel):
    """Hard limits. A peptide violating any of these is excluded, never merely down-ranked."""
    min_length: int = Field(default=2, ge=2, le=30)
    max_length: int = Field(default=8, ge=2, le=30)
    max_bitter: float = Field(default=0.35, ge=0, le=1, description="Max predicted bitter score (the decision "
                              "threshold for 'predicted bitter' is 0.45 in score_peptide() units)")
    max_bitter_percentile: float = Field(
        default=0.90, ge=0, le=1,
        description="Exclude peptides bitterer than this share of random same-length protein fragments")
    max_off_flavour: float = Field(default=0.40, ge=0, le=1)
    max_toxicity_risk: float = Field(default=0.25, ge=0, le=1,
                                     description="Heuristic toxicity screen; peptides at/above are excluded")
    exclude_allergen_matches: bool = Field(
        default=False,
        description="Exclude peptides sharing a contiguous 6-mer with a known allergen. Off by default: peptides "
                    "from allergenic sources (soy, milk, wheat) match their own allergens, so matches are flagged "
                    "and mildly down-ranked, and the source allergen must be declared.")
    exclude_known_bitter: bool = True
    require_releasable: bool = Field(
        default=True,
        description="Only peptides that a single endoprotease or an endo→exopeptidase cascade can release exactly. "
                    "If none qualifies the constraint is relaxed automatically (and a warning says so).")
    min_target_score: float = Field(default=0.35, ge=0, le=1)
    min_background_percentile: float = Field(
        default=0.90, ge=0, le=1,
        description="Candidate must score above this share of random same-length protein fragments "
                    "(null calibration; ignored when the background table is not built)")
    max_mw_da: Optional[float] = Field(default=None, ge=100)
    min_confidence: float = Field(default=0.0, ge=0, le=1)


class DiscoveryRequest(BaseModel):
    source: FoodSource
    target: str = Field(default="umami_kokumi",
                        description="Preset name (see GET /api/discover/targets) or 'custom'")
    taste_weights: Optional[Dict[str, float]] = Field(
        default=None, description=f"Custom target weights over {list(TASTE_AXES)}; overrides the preset")
    constraints: DiscoveryConstraints = Field(default_factory=DiscoveryConstraints)
    enzymes: Optional[List[str]] = Field(
        default=None, description="Endoproteases to consider for release/process search (default: all food-grade)")
    max_missed_cleavages: int = Field(default=1, ge=0, le=3)
    allow_research_grade_enzymes: bool = Field(
        default=False,
        description="False (default): only commodity / specialty food enzymes (cost tier 1-2) are used, so peptides that can only be "
                    "released with research-grade exopeptidases (aminopeptidase N, carboxypeptidases) or GGT are not offered. "
                    "True: allow tier-3 enzymes (expensive; research reagents)")
    enzyme_cost_weight: float = Field(
        default=0.5, ge=0.0, le=2.0,
        description="how strongly enzyme cost (relative tier x enzyme/substrate ratio, summed over steps) is charged in the process "
                    "objective; 0 ignores cost, 0.5 (default) makes expensive/research-grade enzymes win only for a large predicted gain")
    top_n: int = Field(default=25, ge=1, le=200)
    deep_score_limit: int = Field(default=400, ge=20, le=5000,
                                  description="Peptides promoted from the fast rule tier to full ML scoring")
    recommend_process: bool = True
    verify_top_processes: int = Field(default=2, ge=0, le=5,
                                      description="Full simulations (safety, Maillard, recipe) for the best processes")
    max_cascades: int = Field(default=160, ge=1, le=2000)
    gpu_backend_mode: Optional[GpuBackendMode] = None
    run_docking_verification: bool = Field(
        default=False, description="Include receptor docking (GNINA, ~14 s per peptide-receptor pair) in the "
                                   "verification simulations. Off by default: docking is slow and heuristic.")
    run_docking_top: int = Field(
        default=0, ge=0, le=20,
        description="Dock the top-N peptides into all four receptor pockets (GNINA; ~15-60 s per peptide-receptor pair, run in parallel)")
    make_report: bool = Field(default=False, description="Also build the journal-style HTML/PDF report and CSVs on the server")
    seed: int = 42

    @model_validator(mode="after")
    def _check(self):
        if self.constraints.min_length > self.constraints.max_length:
            raise ValueError("constraints.min_length must be <= max_length")
        if self.taste_weights is not None:
            bad = [k for k in self.taste_weights if k not in TASTE_AXES]
            if bad:
                raise ValueError(f"Unknown taste axes {bad}; allowed: {list(TASTE_AXES)}")
            if not any(v > 0 for v in self.taste_weights.values()):
                raise ValueError("taste_weights needs at least one positive weight")
        return self


class DiscoveredPeptide(BaseModel):
    rank: int
    sequence: str
    length: int
    molecular_weight_da: float
    parent_protein: str
    start: int
    end: int
    target_score: float = Field(description="Weighted desirability for the requested flavour (0-1)")
    rank_score: float = Field(description="target_score minus off-flavour/risk penalties")
    axis_scores: Dict[str, float]
    bitter_score: float
    off_flavour_risk: float
    toxicity_risk: float
    allergen_match: bool
    allergen_motifs: List[str] = Field(default_factory=list)
    net_charge_ph7: float
    confidence: float = Field(ge=0, le=1)
    evidence: str = Field(description="'literature' if an exact match is reported in the seed databases, else 'predicted'")
    known_labels: List[str] = Field(default_factory=list)
    references: List[str] = Field(default_factory=list)
    releasing_enzymes: List[str] = Field(default_factory=list)
    release_missed_cleavages: Dict[str, int] = Field(default_factory=dict)
    releasing_cascades: List[str] = Field(default_factory=list, description="endo→exopeptidase routes, e.g. alcalase→aminopeptidase_n")
    route: str = Field(default="synthesis_only", description="enzymatic | cascade | synthesis_only")
    pareto_optimal: bool = False
    background_percentile: Optional[float] = Field(
        default=None, description="Share of random same-length protein fragments this peptide's target score beats")
    expected_chance_hits: Optional[float] = Field(
        default=None, description="Random fragments per 1000 scanned expected to score at least this high")
    docking: Optional[Dict[str, Dict]] = Field(default=None, description="receptor -> GNINA/decoy-calibrated docking summary (top-N only)")
    scoring_tier: str = "deep"
    rationale: str = ""
    warnings: List[str] = Field(default_factory=list)


class ExcludedSummary(BaseModel):
    reason: str
    count: int
    examples: List[str] = Field(default_factory=list)


class ProcessMetrics(BaseModel):
    target_yield: float = Field(description="Abundance share of selected target peptides in the hydrolysate (0-1)")
    n_targets_released: int
    pool_desirability: float
    pool_bitter: float
    pool_toxic_share: float
    degree_of_hydrolysis: float
    objective: float
    released_targets: List[str] = Field(default_factory=list)
    enzyme_cost_index: float = Field(default=0.0, description="relative enzyme cost: sum over steps of cost tier weight x E/S (%), not a price")
    max_cost_tier: int = Field(default=1, description="highest cost tier among the enzymes used (1 commodity, 2 specialty, 3 research-grade/expensive)")


class ProcessRecommendation(BaseModel):
    rank: int
    enzymes: List[str]
    condition: ProcessCondition
    metrics: ProcessMetrics
    debittering_note: str = ""
    heat_note: str = ""
    off_flavour_notes: List[str] = Field(default_factory=list)
    rationale: str = ""
    verified: bool = False
    verified_summary: Optional[Dict] = None
    maillard: Optional[Dict] = Field(default=None, description="mechanistic Maillard result of the recommended heat step (incl. 'inputs')")
    step_stats: Optional[List[Dict]] = Field(default=None, description="per-step peptide-pool statistics of the cascade")
    design_space: Optional[Dict] = Field(default=None, description="objective over pH x T and time x E/S grids around the recommendation")
    recipe: Optional[ProcessRecipe] = None
    warnings: List[str] = Field(default_factory=list)


class DiscoveryResult(BaseModel):
    target: str
    taste_weights: Dict[str, float]
    source_name: str
    n_proteins: int
    n_residues: int
    n_candidates: int
    n_deep_scored: int
    n_passing: int
    scoring_backend: str
    scoring_warnings: List[str] = Field(default_factory=list)
    peptides: List[DiscoveredPeptide]
    excluded: List[ExcludedSummary] = Field(default_factory=list)
    processes: List[ProcessRecommendation] = Field(default_factory=list)
    off_flavour_guidance: List[str] = Field(default_factory=list)
    metadata: Dict = Field(default_factory=dict)
    report: Optional[Dict] = Field(default=None, description="report_id and downloadable file names when make_report was requested")
    report_markdown: str = ""
    csv: str = ""
    label: str = "predicted — screening result, not validated; confirm by synthesis, receptor assay and sensory panel"
