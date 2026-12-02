"""
SAVOUR — Debittering Module
Models strategies to reduce bitterness in protein hydrolysates.

B4 fix: DebitterResult now includes modified_peptides (the actual modified list),
not just a count. Pipeline uses debitter_result.modified_peptides instead of
slicing the original list by count.
"""
from __future__ import annotations
from typing import List
from dataclasses import dataclass, field

from modules.hydrolysis.hydrolysis_engine import RawPeptide
from core.constants import STRONGLY_HYDROPHOBIC_AA, BITTER_TERMINAL_AA


@dataclass
class DebitterResult:
    strategy: str
    peptides_before: int
    peptides_after: int
    bitter_fraction_before: float
    bitter_fraction_after: float
    estimated_bitterness_reduction: float
    notes: str
    modified_peptides: List[RawPeptide] = field(default_factory=list)
    """
    The actual modified peptide list after applying the debittering strategy.
    Use this field in the pipeline — do NOT slice the original list by peptides_after count.
    """


def _is_bitter_candidate(seq: str) -> bool:
    if not seq:
        return False
    hydro_frac = sum(1 for aa in seq if aa in STRONGLY_HYDROPHOBIC_AA) / len(seq)
    terminal_bitter = seq[0] in BITTER_TERMINAL_AA or seq[-1] in BITTER_TERMINAL_AA
    return hydro_frac > 0.5 or terminal_bitter


def apply_exopeptidase_trimming(peptides: List[RawPeptide]) -> List[RawPeptide]:
    """
    Simulate a pure exopeptidase debittering step: aminopeptidase N followed by
    carboxypeptidase A, each with its own real specificity (see
    hydrolysis_engine._apply_exopeptidase). Returns new objects; inputs are not mutated.
    """
    from modules.hydrolysis.hydrolysis_engine import _apply_exopeptidase
    from modules.hydrolysis.protease_rules import get_protease

    pool = peptides
    for eid in ("aminopeptidase_n", "carboxypeptidase_a"):
        pool = _apply_exopeptidase(pool, get_protease(eid))
    if pool is peptides:
        import copy
        pool = [copy.copy(p) for p in peptides]
    return pool


def apply_mw_cutoff(peptides: List[RawPeptide], cutoff_da: float) -> List[RawPeptide]:
    """Filter peptides above MW cutoff (membrane fractionation simulation)."""
    from core.constants import AA_MW, WATER_MW
    result = []
    for p in peptides:
        mw = sum(AA_MW.get(aa, 110.0) for aa in p.sequence) - WATER_MW * (len(p.sequence) - 1)
        if mw <= cutoff_da:
            result.append(p)
    return result


def apply_debittering_to_pool(
    peptides: List[RawPeptide],
    strategy: str,
    mw_cutoff_da: float = 1000.0,
) -> List[RawPeptide]:
    """
    Convenience function: apply debittering strategy and return only the
    modified peptide list (no metadata). Useful in sequential hydrolysis.
    """
    result = apply_debittering(peptides, strategy, mw_cutoff_da)
    return result.modified_peptides


def apply_debittering(
    peptides: List[RawPeptide],
    strategy: str,
    mw_cutoff_da: float = 1000.0,
) -> DebitterResult:
    """
    Apply selected debittering strategy and return DebitterResult.

    B4 fix: result.modified_peptides contains the actual modified peptide list.
    The pipeline must use result.modified_peptides, NOT peptides[:result.peptides_after].
    """
    n_before = len(peptides)
    bitter_before = sum(1 for p in peptides if _is_bitter_candidate(p.sequence))
    frac_before = bitter_before / max(n_before, 1)

    if strategy == "none":
        return DebitterResult(
            strategy="none", peptides_before=n_before, peptides_after=n_before,
            bitter_fraction_before=frac_before, bitter_fraction_after=frac_before,
            estimated_bitterness_reduction=0.0, notes="No debittering applied.",
            modified_peptides=list(peptides),  # unchanged copy
        )
    elif strategy == "exopeptidase":
        result_peptides = apply_exopeptidase_trimming(peptides)
        notes = "Exopeptidase trimming applied (pure enzyme simulation)."
        reduction = 0.45
    elif strategy == "mw_cutoff":
        result_peptides = apply_mw_cutoff(peptides, mw_cutoff_da)
        notes = f"MW cutoff at {mw_cutoff_da} Da applied (membrane fractionation simulation)."
        reduction = 0.3
    elif strategy == "adsorption":
        # Activated carbon removes hydrophobic peptides
        result_peptides = [p for p in peptides if not _is_bitter_candidate(p.sequence)]
        notes = "Activated carbon adsorption placeholder: hydrophobic peptides removed."
        reduction = 0.6
    elif strategy == "fermentation":
        result_peptides = apply_exopeptidase_trimming(peptides)
        notes = "Fermentation/peptidase placeholder: similar to exopeptidase trimming."
        reduction = 0.4
    elif strategy == "combined":
        result_peptides = apply_exopeptidase_trimming(peptides)
        result_peptides = apply_mw_cutoff(result_peptides, mw_cutoff_da)
        notes = "Combined: exopeptidase trimming + MW cutoff fractionation."
        reduction = 0.65
    else:
        result_peptides = list(peptides)
        notes = f"Unknown strategy '{strategy}'; no debittering applied."
        reduction = 0.0

    n_after = len(result_peptides)
    bitter_after = sum(1 for p in result_peptides if _is_bitter_candidate(p.sequence))
    frac_after = bitter_after / max(n_after, 1)

    return DebitterResult(
        strategy=strategy, peptides_before=n_before, peptides_after=n_after,
        bitter_fraction_before=round(frac_before, 3),
        bitter_fraction_after=round(frac_after, 3),
        estimated_bitterness_reduction=round(reduction, 3),
        notes=notes,
        modified_peptides=result_peptides,  # B4 fix: actual modified list
    )
