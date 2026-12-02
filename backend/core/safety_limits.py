"""
SAVOUR — Safety Limits and Regulatory Thresholds
All thresholds are indicative reference values for screening purposes only.
They do NOT constitute regulatory compliance. Validated analytical methods
and regulatory submission are required for commercial use.
"""

from typing import Dict

# ─────────────────────────────────────────────────────────────────────────────
# Acrylamide
# EU Benchmark levels: Commission Regulation (EU) 2017/2158
# Cereal-based: 150 µg/kg; potato crisps: 750 µg/kg; coffee: 400 µg/kg
# We use a conservative food-ingredient benchmark of 200 µg/kg
# ─────────────────────────────────────────────────────────────────────────────
ACRYLAMIDE_BENCHMARK_UG_KG = 200.0
ACRYLAMIDE_HIGH_RISK_SCORE = 0.7   # relative score threshold for "high risk"
ACRYLAMIDE_MODERATE_RISK_SCORE = 0.4

# ─────────────────────────────────────────────────────────────────────────────
# HMF (5-hydroxymethylfurfural)
# EU limit for honey: 40 mg/kg; infant formula: 20 mg/kg
# General food ingredient screening threshold: 100 mg/kg
# ─────────────────────────────────────────────────────────────────────────────
HMF_BENCHMARK_MG_KG = 100.0
HMF_HIGH_RISK_SCORE = 0.7
HMF_MODERATE_RISK_SCORE = 0.4

# ─────────────────────────────────────────────────────────────────────────────
# 3-MCPD (3-monochloropropane-1,2-diol)
# EU limit in acid-HVP: 0.02 mg/kg (20 µg/kg) — Regulation (EC) 1881/2006
# This is a VERY strict limit; acid hydrolysis is strongly discouraged
# ─────────────────────────────────────────────────────────────────────────────
MCPD_BENCHMARK_UG_KG = 20.0
MCPD_HIGH_RISK_SCORE = 0.5   # lower threshold — any significant risk is flagged
MCPD_MODERATE_RISK_SCORE = 0.2

# ─────────────────────────────────────────────────────────────────────────────
# CML (Nε-carboxymethyllysine) / AGE markers
# No specific regulatory limit; used as quality/nutritional marker
# High CML indicates significant lysine loss and potential pro-inflammatory AGEs
# ─────────────────────────────────────────────────────────────────────────────
CML_HIGH_RISK_SCORE = 0.7
CML_MODERATE_RISK_SCORE = 0.4

# ─────────────────────────────────────────────────────────────────────────────
# Lysine retention
# Lysine is a limiting essential amino acid in plant proteins
# Retention < 70% is considered significant nutritional loss
# ─────────────────────────────────────────────────────────────────────────────
LYSINE_RETENTION_CONCERN_THRESHOLD = 0.70   # fraction retained
LYSINE_RETENTION_CRITICAL_THRESHOLD = 0.50

# ─────────────────────────────────────────────────────────────────────────────
# PAH / HCA (polycyclic aromatic hydrocarbons / heterocyclic amines)
# EU limit for benzo[a]pyrene in smoked meat: 2 µg/kg
# HCA: no specific EU limit; IARC Group 2A/2B carcinogens
# These are placeholder risk flags only — triggered by high dry heat + meat
# ─────────────────────────────────────────────────────────────────────────────
PAH_HCA_TRIGGER_TEMP_C = 180.0   # above this temperature, flag PAH/HCA risk
PAH_HCA_TRIGGER_TIME_MIN = 30.0  # and above this time

# ─────────────────────────────────────────────────────────────────────────────
# Peptide toxicity screening thresholds
# These are heuristic screening flags, NOT validated toxicity predictions.
# Positive flags require follow-up with validated assays (e.g. MTT, haemolysis).
# ─────────────────────────────────────────────────────────────────────────────
TOXICITY_CATIONIC_CHARGE_THRESHOLD = 4    # net charge > +4 at pH 7 → flag
TOXICITY_HYDROPHOBIC_FRACTION_THRESHOLD = 0.7  # >70% hydrophobic residues → flag
TOXICITY_CYS_RICH_FRACTION = 0.25         # >25% Cys → flag (potential disulfide-rich)
TOXICITY_MIN_LENGTH_FOR_SCREENING = 5     # dipeptides/tripeptides not screened

# ─────────────────────────────────────────────────────────────────────────────
# Allergenicity screening
# Placeholder motifs from major food allergen proteins
# Source: FAO/WHO 2001 allergenicity assessment framework
# These are NOT a substitute for AllergenOnline COMPARE analysis
# ─────────────────────────────────────────────────────────────────────────────
ALLERGEN_SEED_MOTIFS = [
    # Soy allergens (Gly m 1, 2, 3, 4, 5, 6)
    "SQSQSQ", "PQQPFP",
    # Wheat gluten (Tri a 19, 26)
    "QPQQPF", "QQPQQP", "LQPQQP",
    # Milk (Bos d 4, 5, 8)
    "YLGYLEQ", "HIQKEDVP",
    # Peanut (Ara h 1, 2, 3)
    "DPYSPSP", "CCNELNEF",
    # Fish (Gad c 1 — parvalbumin)
    "DKSGFIE",
]
ALLERGEN_MATCH_MIN_LENGTH = 6   # minimum substring match length for flagging
ALLERGEN_IDENTITY_THRESHOLD = 0.35  # 35% identity over 80aa window (FAO/WHO)

# ─────────────────────────────────────────────────────────────────────────────
# Safety grade thresholds
# ─────────────────────────────────────────────────────────────────────────────
SAFETY_GRADE_THRESHOLDS: Dict[str, float] = {
    "A": 0.0,   # overall_risk < 0.2
    "B": 0.2,   # overall_risk 0.2–0.4
    "C": 0.4,   # overall_risk 0.4–0.6
    "D": 0.6,   # overall_risk 0.6–0.8
    "F": 0.8,   # overall_risk >= 0.8 → BLOCKED
}
SAFETY_BLOCK_GRADE = "F"
SAFETY_BLOCK_THRESHOLD = 0.8

# Component weights for the overall risk (max of weighted components). Weights are
# <= 1.0 only where the screen is a weak/heuristic proxy; every component can reach
# the grade-F band on its own except where noted in the comment.
SAFETY_COMPONENT_WEIGHTS: Dict[str, float] = {
    "acrylamide": 1.0,
    "mcpd": 1.0,
    "hca_pah": 1.0,
    "cml_age": 1.0,
    "hmf": 0.9,
    "furfural": 0.5,
    "peptide_toxicity": 0.9,   # heuristic screen: worst peptide in the pool
    "allergenicity": 0.5,      # inherent to the source protein: declare, don't block
    "lysine_loss": 0.5,        # nutritional, not toxicological
}

# Regulated / contaminant components that block on their own at their HIGH score,
# independent of the weighted overall risk.
SAFETY_HARD_BLOCK_AT_HIGH = ("acrylamide", "mcpd", "hca_pah", "hmf")
HCA_PAH_HIGH_RISK_SCORE = 0.8
TOXICITY_HIGH_RISK_SCORE = 0.8

# ─────────────────────────────────────────────────────────────────────────────
# Process condition safety limits
# ─────────────────────────────────────────────────────────────────────────────
MAX_SAFE_HEAT_TEMP_C = 200.0
MAX_SAFE_HYDROLYSIS_TEMP_C = 80.0
MIN_SAFE_PH = 2.0
MAX_SAFE_PH = 11.0
ACID_HYDROLYSIS_PH_THRESHOLD = 2.5   # pH < 2.5 triggers acid hydrolysis warnings
