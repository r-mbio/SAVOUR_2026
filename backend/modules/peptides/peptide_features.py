"""
SAVOUR — Peptide Features
Computes physicochemical features from amino acid sequence.
"""
from __future__ import annotations
import math
from typing import Dict, List, Optional
from dataclasses import dataclass, field

from core.constants import (
    AA_MW, WATER_MW, KD_HYDROPHOBICITY, AA_PKA, PKA_NTERM, PKA_CTERM,
    HYDROPHOBIC_AA, STRONGLY_HYDROPHOBIC_AA, AROMATIC_AA, ALIPHATIC_AA,
    ACIDIC_AA, BASIC_AA, POLAR_UNCHARGED_AA, SMALL_AA,
    KNOWN_BITTER_MOTIFS,
    BITTER_TERMINAL_AA, CASR_POS2_COMPATIBLE, CASR_POS2_INCOMPATIBLE,
    NEY_Q_BITTER_THRESHOLD,
)
from core.schemas import PeptideFeatures


def compute_mw(sequence: str) -> float:
    mw = sum(AA_MW.get(aa, 110.0) for aa in sequence)
    mw -= WATER_MW * (len(sequence) - 1)
    return round(mw, 2)


def compute_gravy(sequence: str) -> float:
    if not sequence:
        return 0.0
    return round(sum(KD_HYDROPHOBICITY.get(aa, 0.0) for aa in sequence) / len(sequence), 4)


def compute_net_charge(sequence: str, pH: float = 7.0) -> float:
    """Henderson-Hasselbalch net charge at given pH."""
    charge = 0.0
    # N-terminus
    charge += 1.0 / (1.0 + 10 ** (pH - PKA_NTERM))
    # C-terminus
    charge -= 1.0 / (1.0 + 10 ** (PKA_CTERM - pH))
    for aa in sequence:
        if aa in AA_PKA:
            pka = AA_PKA[aa]
            if aa in ACIDIC_AA or aa in {"C", "Y"}:
                charge -= 1.0 / (1.0 + 10 ** (pka - pH))
            elif aa in BASIC_AA:
                charge += 1.0 / (1.0 + 10 ** (pH - pka))
    return round(charge, 3)


def compute_ney_q(sequence: str) -> float:
    """Ney Q-rule: mean hydrophobicity. >1.4 (KD scale) → bitter risk."""
    return compute_gravy(sequence)


def compute_features(sequence: str, pH: float = 7.0) -> PeptideFeatures:
    seq = sequence.upper()
    n = len(seq)
    if n == 0:
        raise ValueError("Empty sequence")

    def frac(aa_set): return sum(1 for aa in seq if aa in aa_set) / n

    motif_flags = []
    for m in KNOWN_BITTER_MOTIFS:
        if m in seq:
            motif_flags.append(f"known_bitter:{m}")

    # gamma-glutamyl / glutathione motifs apply to peptides joined through the Glu SIDE CHAIN (isopeptide), written g<rest> (modules/peptides/modified.py).
    # A plain sequence is an alpha-peptide: EVG released from a protein is not gamma-Glu-Val-Gly and has no CaSR kokumi activity from that motif, so the
    # flags are False for every standard sequence (before 2026-10-27 they fired on a leading E-V / E-L ... and mislabelled alpha-peptides as gamma-Glu-like).
    gamma_glu = False
    gsh_like = False
    hydro_term = (seq[0] in BITTER_TERMINAL_AA) or (seq[-1] in BITTER_TERMINAL_AA)

    return PeptideFeatures(
        length=n,
        molecular_weight_da=compute_mw(seq),
        net_charge_ph7=compute_net_charge(seq, pH),
        gravy=compute_gravy(seq),
        aromatic_fraction=round(frac(AROMATIC_AA), 4),
        aliphatic_fraction=round(frac(ALIPHATIC_AA), 4),
        acidic_fraction=round(frac(ACIDIC_AA), 4),
        basic_fraction=round(frac(BASIC_AA), 4),
        polar_fraction=round(frac(POLAR_UNCHARGED_AA), 4),
        pro_fraction=round(seq.count("P") / n, 4),
        cys_met_fraction=round((seq.count("C") + seq.count("M")) / n, 4),
        n_terminal=seq[0],
        c_terminal=seq[-1],
        gamma_glu_like=gamma_glu,
        glutathione_like=gsh_like,
        hydrophobic_terminal=hydro_term,
        ney_q_score=compute_ney_q(seq),
        motif_flags=motif_flags,
    )


def _feature_vector(feats) -> list:
    """Convert PeptideFeatures to flat numeric vector for ML models."""
    return [
        feats.length,
        feats.molecular_weight_da / 1000.0,
        feats.net_charge_ph7,
        feats.gravy,
        feats.aromatic_fraction,
        feats.aliphatic_fraction,
        feats.acidic_fraction,
        feats.basic_fraction,
        feats.polar_fraction,
        feats.pro_fraction,
        feats.cys_met_fraction,
        float(feats.gamma_glu_like),
        float(feats.glutathione_like),
        float(feats.hydrophobic_terminal),
        feats.ney_q_score,
    ]
