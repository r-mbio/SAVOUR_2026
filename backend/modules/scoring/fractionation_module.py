"""
SAVOUR — Fractionation Module
Predicts taste quality of MW-based fractions from a peptide pool.

MWFraction and FractionationResult are defined in core.schemas (Pydantic models).
This module provides compute_fractionation() only.

Fractions:
  <500 Da     — free amino acids + dipeptides/tripeptides; high umami potential
  500–1000 Da — short peptides; kokumi + umami active range
  1–3 kDa    — medium peptides; kokumi active, some bitterness risk
  >3 kDa     — longer peptides; higher bitterness risk, lower bioavailability

All outputs are predicted/heuristic and require experimental validation.
"""
from __future__ import annotations
from typing import List, Tuple

# Import schema types — no circular import because schemas.py does NOT import this module
from core.schemas import MWFraction, FractionationResult, PeptideRecord
from modules.peptides.peptide_features import compute_mw


# MW fraction boundaries (Da): (label, min_da, max_da)
FRACTION_BOUNDARIES: List[Tuple[str, float, float]] = [
    ("<500 Da",     0.0,    500.0),
    ("500–1000 Da", 500.0,  1000.0),
    ("1–3 kDa",    1000.0, 3000.0),
    (">3 kDa",     3000.0, float("inf")),
]


def _fraction_recommendation(
    bitter: float,
    kokumi: float,
    umami: float,
) -> Tuple[str, str]:
    """
    Assign recommendation and reason for a fraction based on taste scores.

    Returns (recommendation, reason) where recommendation is one of:
    "enrich" / "discard" / "monitor"
    """
    positive = (kokumi + umami) / 2.0

    if bitter > 0.6:
        return "discard", (
            f"High bitterness load ({bitter:.2f}) — discard or apply debittering before use."
        )
    elif positive > 0.4 and bitter < 0.3:
        return "enrich", (
            f"Good positive taste load (kokumi={kokumi:.2f}, umami={umami:.2f}) "
            f"with low bitterness ({bitter:.2f})."
        )
    elif positive > 0.2 and bitter < 0.5:
        return "monitor", (
            f"Moderate taste profile — monitor bitterness ({bitter:.2f}) in final product."
        )
    else:
        return "discard", (
            f"Low positive taste load (kokumi={kokumi:.2f}, umami={umami:.2f}) — not recommended."
        )


def compute_fractionation(
    peptide_records: List[PeptideRecord],
    target: str = "balanced_savoury",
) -> FractionationResult:
    """
    Compute predicted fractionation profile from a list of scored PeptideRecords.

    Parameters
    ----------
    peptide_records : list of PeptideRecord with taste scores populated
    target : target taste profile string (affects recommended_fraction selection)

    Returns
    -------
    FractionationResult (Pydantic model) with 4 MW fractions and a recommended fraction.
    """
    # Assign each peptide to a fraction by MW
    fraction_peptides: List[List[PeptideRecord]] = [[] for _ in FRACTION_BOUNDARIES]

    for rec in peptide_records:
        if rec.taste is None:
            continue
        try:
            mw = compute_mw(rec.sequence)
        except Exception:
            continue
        for i, (label, mw_min, mw_max) in enumerate(FRACTION_BOUNDARIES):
            if mw_min <= mw < mw_max:
                fraction_peptides[i].append(rec)
                break

    fractions: List[MWFraction] = []
    for i, (label, mw_min, mw_max) in enumerate(FRACTION_BOUNDARIES):
        recs = fraction_peptides[i]
        n = len(recs)
        # Store max_da as a finite float for JSON serialisation
        mw_max_stored = mw_max if mw_max != float("inf") else 99999.0

        if n == 0:
            fractions.append(MWFraction(
                label=label,
                mw_min_da=mw_min,
                mw_max_da=mw_max_stored,
                peptide_count=0,
                bitter_load=0.0,
                kokumi_retention=0.0,
                umami_retention=0.0,
                recommendation="monitor",
                recommendation_reason="No peptides in this fraction.",
            ))
            continue

        total_w = sum(r.abundance for r in recs)
        if total_w == 0:
            total_w = float(n)

        def wmean(field: str) -> float:
            return sum(getattr(r.taste, field, 0.0) * r.abundance for r in recs) / total_w

        bitter = round(wmean("bitter_score"), 3)
        kokumi = round(wmean("kokumi_score"), 3)
        umami = round(wmean("umami_score"), 3)

        rec_label, rec_reason = _fraction_recommendation(bitter, kokumi, umami)

        fractions.append(MWFraction(
            label=label,
            mw_min_da=mw_min,
            mw_max_da=mw_max_stored,
            peptide_count=n,
            bitter_load=bitter,
            kokumi_retention=kokumi,
            umami_retention=umami,
            recommendation=rec_label,
            recommendation_reason=rec_reason,
        ))

    # Select recommended fraction based on target
    enrich_fractions = [f for f in fractions if f.recommendation == "enrich" and f.peptide_count > 0]

    if target in ("kokumi_boost", "kokumi_mouthfulness", "kokumi_umami_rich"):
        preferred_labels = ["500–1000 Da", "1–3 kDa", "<500 Da", ">3 kDa"]
    elif target in ("clean_umami", "umami_boost", "low_beany_plant"):
        preferred_labels = ["<500 Da", "500–1000 Da", "1–3 kDa", ">3 kDa"]
    elif target in ("low_bitter_hydrolysate",):
        # Prefer fractions with lowest bitterness
        preferred_labels = ["<500 Da", "500–1000 Da", "1–3 kDa", ">3 kDa"]
    else:
        # Balanced: prefer 500–1000 Da
        preferred_labels = ["500–1000 Da", "<500 Da", "1–3 kDa", ">3 kDa"]

    recommended_fraction = ""
    has_peptides = any(f.peptide_count > 0 for f in fractions)
    if enrich_fractions:
        for pref in preferred_labels:
            match = next((f for f in enrich_fractions if f.label == pref), None)
            if match:
                recommended_fraction = match.label
                break
    elif has_peptides:
        # No "enrich" fraction: only recommend one that is at least "monitor"; if every
        # populated fraction is "discard", recommend none rather than a discard fraction.
        scored = sorted(
            [f for f in fractions if f.peptide_count > 0 and f.recommendation == "monitor"],
            key=lambda f: (f.bitter_load - (f.kokumi_retention + f.umami_retention) / 2.0),
        )
        if scored:
            recommended_fraction = scored[0].label

    # Build rationale
    rec_frac = next((f for f in fractions if f.label == recommended_fraction), None)
    if rec_frac:
        rationale = (
            f"Recommended fraction: {recommended_fraction} "
            f"(kokumi={rec_frac.kokumi_retention:.2f}, umami={rec_frac.umami_retention:.2f}, "
            f"bitter={rec_frac.bitter_load:.2f}). "
            f"{rec_frac.recommendation_reason} "
            f"Target profile: {target}."
        )
    else:
        rationale = (
            f"No fraction qualified for target '{target}': every populated MW fraction was "
            "classed 'discard' (low positive taste load or high bitterness), or no peptides were scored."
        )

    return FractionationResult(
        fractions=fractions,
        recommended_fraction=recommended_fraction,
        rationale=rationale,
    )
