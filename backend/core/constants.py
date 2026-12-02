"""
SAVOUR — Core Constants
Amino acid physicochemical properties used throughout the scoring pipeline.
All values are literature-grounded; sources noted inline.
"""

from typing import Dict

# ─────────────────────────────────────────────────────────────────────────────
# Amino acid one-letter codes
# ─────────────────────────────────────────────────────────────────────────────
AA_CODES = list("ACDEFGHIKLMNPQRSTVWY")

# ─────────────────────────────────────────────────────────────────────────────
# Molecular weights (Da) — monoisotopic residue masses
# Source: NIST / Expasy ProtParam conventions
# ─────────────────────────────────────────────────────────────────────────────
AA_MW: Dict[str, float] = {
    "A": 89.09,  "R": 174.20, "N": 132.12, "D": 133.10, "C": 121.16,
    "E": 147.13, "Q": 146.15, "G": 75.03,  "H": 155.16, "I": 131.17,
    "L": 131.17, "K": 146.19, "M": 149.21, "F": 165.19, "P": 115.13,
    "S": 105.09, "T": 119.12, "W": 204.23, "Y": 181.19, "V": 117.15,
}
WATER_MW = 18.02  # added once per peptide chain

# ─────────────────────────────────────────────────────────────────────────────
# Kyte-Doolittle hydrophobicity scale
# Source: Kyte & Doolittle (1982) J Mol Biol 157:105-132
# Used for GRAVY score and bitterness heuristics
# ─────────────────────────────────────────────────────────────────────────────
KD_HYDROPHOBICITY: Dict[str, float] = {
    "A":  1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C":  2.5,
    "E": -3.5, "Q": -3.5, "G": -0.4, "H": -3.2, "I":  4.5,
    "L":  3.8, "K": -3.9, "M":  1.9, "F":  2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V":  4.2,
}

# ─────────────────────────────────────────────────────────────────────────────
# pKa values for charge calculation at pH 7
# Source: Lehninger Biochemistry / Expasy
# ─────────────────────────────────────────────────────────────────────────────
AA_PKA: Dict[str, float] = {
    "D": 3.65, "E": 4.25, "H": 6.00, "C": 8.18,
    "Y": 10.07, "K": 10.53, "R": 12.48,
}
PKA_NTERM = 8.0   # N-terminal alpha-amino group
PKA_CTERM = 3.1   # C-terminal carboxyl group

# ─────────────────────────────────────────────────────────────────────────────
# Residue classification sets
# ─────────────────────────────────────────────────────────────────────────────
HYDROPHOBIC_AA = set("AVILMFYW")          # broad hydrophobic
STRONGLY_HYDROPHOBIC_AA = set("ILFVW")    # high bitterness risk
AROMATIC_AA = set("FYW")
ALIPHATIC_AA = set("AVILM")
ACIDIC_AA = set("DE")
BASIC_AA = set("KRH")
POLAR_UNCHARGED_AA = set("STNQ")
SMALL_AA = set("AGST")
PROLINE = {"P"}

# CaSR pharmacophore: position-2 compatible residues (small/hydrophobic)
CASR_POS2_COMPATIBLE = set("VLMAGSTNQ")
CASR_POS2_INCOMPATIBLE = set("WFYRKHP")   # bulky/charged — penalised

# Umami-associated residues
UMAMI_AA = set("DE")

# Bitterness-associated terminal residues
BITTER_TERMINAL_AA = set("ILFVWP")

# ─────────────────────────────────────────────────────────────────────────────
# Ney Q-rule bitterness threshold
# Source: Ney (1971) Z Lebensm Unters Forsch 147:64-68
# Q = mean hydrophobicity (kcal/mol residue)
# Q > 1400 cal/mol → bitter; Q < 1300 → not bitter (approximate)
# We use KD scale normalised to kcal/mol equivalent
# ─────────────────────────────────────────────────────────────────────────────
NEY_Q_BITTER_THRESHOLD = 1.4   # KD units (scaled)
NEY_Q_SAFE_THRESHOLD = 0.8

# ─────────────────────────────────────────────────────────────────────────────
# Peptide length thresholds
# ─────────────────────────────────────────────────────────────────────────────
MIN_PEPTIDE_LENGTH = 2
MAX_PEPTIDE_LENGTH = 20
KOKUMI_OPTIMAL_LENGTH_MIN = 2
KOKUMI_OPTIMAL_LENGTH_MAX = 6
UMAMI_OPTIMAL_LENGTH_MAX = 8

# ─────────────────────────────────────────────────────────────────────────────
# Maillard reaction constants (Arrhenius-like, relative)
# These are heuristic scaling factors, NOT exact kinetic constants.
# Label all outputs as "relative risk score".
# ─────────────────────────────────────────────────────────────────────────────
MAILLARD_EA_BROWNING = 100.0    # kJ/mol approximate activation energy
MAILLARD_EA_ACRYLAMIDE = 120.0  # kJ/mol — higher barrier
MAILLARD_EA_HMF = 90.0
MAILLARD_R_GAS = 8.314e-3       # kJ/(mol·K)
MAILLARD_T_REF = 120.0 + 273.15 # K reference temperature

# Sugar reactivity order (relative Maillard reactivity)
SUGAR_REACTIVITY: Dict[str, float] = {
    "ribose": 1.0,      # most reactive pentose
    "xylose": 0.85,
    "glucose": 0.6,     # hexose, less reactive
    "fructose": 0.65,
    "lactose": 0.3,
    "sucrose": 0.05,    # non-reducing, very low
    "none": 0.0,
}

# ─────────────────────────────────────────────────────────────────────────────
# LOX (lipoxygenase) source risk priors
# Source: Sessa & Rackis (1977); Kobayashi et al. (1995)
# ─────────────────────────────────────────────────────────────────────────────
LOX_SOURCE_RISK: Dict[str, float] = {
    "soy": 0.9,
    "pea": 0.75,
    "legume": 0.7,
    "wheat_gluten": 0.2,
    "yeast": 0.1,
    "milk": 0.15,
    "meat": 0.3,
    "fish": 0.4,
    "mushroom": 0.1,
    "custom": 0.3,
}

# ─────────────────────────────────────────────────────────────────────────────
# Known gamma-glutamyl motif patterns (kokumi)
# Source: Ueda et al. (1990); Ohsu et al. (2010); Amino et al. (2016)
# ─────────────────────────────────────────────────────────────────────────────
GAMMA_GLU_MOTIFS = [
    "EV",   # γ-Glu-Val proxy
    "EL",   # γ-Glu-Leu proxy
    "EA",   # γ-Glu-Ala proxy
    "EM",   # γ-Glu-Met proxy
    "EVG",  # γ-Glu-Val-Gly (potent kokumi)
    "ELG",
    "ECG",  # glutathione-like
    "ESG",
    "EGG",
]

# Glutathione-like motifs (strong kokumi)
GLUTATHIONE_LIKE_MOTIFS = ["ECG", "ECGG", "GCEG"]

# ─────────────────────────────────────────────────────────────────────────────
# Known bitter motifs (hard-flag)
# Source: Ishibashi et al. (1988); Matoba & Hata (1972)
# ─────────────────────────────────────────────────────────────────────────────
KNOWN_BITTER_MOTIFS = [
    "LPF", "LLLP", "VVV", "PFP", "PPPP", "LLLLL",
    "VVVVV", "FFFFF", "GPFPII", "PFPII", "LPFP",
    "LLLL", "VVVV", "FFFF", "PPPP",
]

# ─────────────────────────────────────────────────────────────────────────────
# Volatile compound odour thresholds (relative, for fingerprint display)
# Source: Flavornet / NIST / Belitz & Grosch
# ─────────────────────────────────────────────────────────────────────────────
VOLATILE_CATEGORIES = [
    "brothy", "meaty", "roasted", "caramel", "malty",
    "nutty", "sulfur", "burnt", "green", "beany", "rancid", "floral",
]

# ─────────────────────────────────────────────────────────────────────────────
# Strecker degradation precursors → volatile character
# Source: Mottram (1998) Food Chem 62:415-424
# ─────────────────────────────────────────────────────────────────────────────
STRECKER_PRECURSORS: Dict[str, str] = {
    "V": "malty",    # 2-methylpropanal
    "L": "malty",    # 3-methylbutanal
    "I": "malty",    # 2-methylbutanal
    "M": "brothy",   # methional → brothy/potato
    "F": "floral",   # phenylacetaldehyde
    "A": "caramel",  # acetaldehyde
    "C": "sulfur",   # H2S / methanethiol
}


# Pocket-fit screen (docking) weight in the optimisation objective.
# Default 0.0: docking is informational only. GNINA energy (four scoring functions, an experimental human sweet structure) and Boltz-2
# co-folding all gave about chance on known actives against length-matched controls (paper_peptides Tables 7, S14, S15, S16), and the
# rule-based receptor score is weak for bitter and repeats knowledge already in the taste rules. 1.0 = the earlier full weight.
# Set SAVOUR_POCKET_FIT_WEIGHT (0 to 1) to switch it on deliberately.
import os as _os
POCKET_FIT_WEIGHT: float = max(0.0, min(1.0, float(_os.environ.get("SAVOUR_POCKET_FIT_WEIGHT", "0.0"))))


def pocket_fit_bonus(kokumi: float, umami: float, bitter: float, learnability: float) -> float:
    """Objective adjustment from the pocket-fit screen: structural compatibility only, not binding or activation."""
    raw = 0.18 * ((kokumi + umami) / 2.0) - 0.16 * bitter + 0.05 * learnability
    return POCKET_FIT_WEIGHT * raw
