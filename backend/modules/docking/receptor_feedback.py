"""
SAVOUR — Docking Feedback Utilities

Build-test-learn helpers that convert peptide docking output into
process-condition refinements.
"""
from __future__ import annotations

from typing import Dict, Iterable, List, Tuple

from core.schemas import DockingHit, DockingSummary, FoodSource, PeptideRecord, ProcessCondition, GpuBackendMode
from modules.docking.taste_receptor_docking import dock_all_tastes


RECEPTOR_LABELS: Dict[str, str] = {
    "casr": "CaSR",
    "t1r1_t1r3": "T1R1/T1R3",
    "sweet_t1r2_t1r3": "T1R2/T1R3",
    "t2r": "T2R",
}


def _unique_candidates(peptides: List[PeptideRecord], limit: int = 12) -> List[PeptideRecord]:
    """Pick a diverse subset of peptide candidates for docking."""
    if not peptides:
        return []

    by_positive = sorted(
        peptides,
        key=lambda p: ((p.taste.kokumi_score + p.taste.umami_score) if p.taste else 0.0, p.abundance),
        reverse=True,
    )
    by_bitter = sorted(
        peptides,
        key=lambda p: (p.taste.bitter_score if p.taste else 0.0, p.abundance),
        reverse=True,
    )

    selected: List[PeptideRecord] = []
    seen = set()
    for pool in (by_positive[: max(1, limit // 2)], by_bitter[: max(1, limit // 2)]):
        for peptide in pool:
            if peptide.sequence in seen:
                continue
            selected.append(peptide)
            seen.add(peptide.sequence)
            if len(selected) >= limit:
                return selected
    return selected


def build_docking_summary(
    peptides: List[PeptideRecord],
    limit: int = 6,
    gpu_backend_mode: GpuBackendMode | str | None = None,
) -> DockingSummary:
    """
    Dock a selected peptide panel against the current taste-receptor set.

    The summary is used as feedback in the next design iteration.
    """
    candidates = _unique_candidates(peptides, limit=limit)
    if not candidates:
        return DockingSummary(
            enabled=False,
            notes=["No peptide candidates available for docking."],
        )

    hits: List[DockingHit] = []
    receptor_hits: Dict[str, List[DockingHit]] = {k: [] for k in RECEPTOR_LABELS}
    used_gnina = False

    for peptide in candidates:
        try:
            results = dock_all_tastes(peptide.sequence, gpu_backend_mode=gpu_backend_mode)
            for receptor, result in results.items():
                if getattr(result, "method", "heuristic").startswith("gnina"):
                    used_gnina = True
                hit = DockingHit(
                    peptide=peptide.sequence,
                    receptor=receptor,
                    receptor_label=getattr(result, "receptor_label", RECEPTOR_LABELS.get(receptor, receptor)),
                    method=getattr(result, "method", "heuristic"),
                    final_score=max(0.0, min(1.0, float(getattr(result, "final_score", 0.0)))),
                    binding_score=float(getattr(result, "binding_score", 0.0)),
                    pharmacophore_score=max(0.0, min(1.0, float(getattr(result, "pharmacophore_score", 0.0)))),
                    confidence=max(0.0, min(1.0, float(getattr(result, "confidence", 0.4)))),
                    explanation=str(getattr(result, "details", {}).get("receptor_explanation", "")),
                    details=dict(getattr(result, "details", {}) or {}),
                )
                hits.append(hit)
                receptor_hits.setdefault(receptor, []).append(hit)
        except Exception as exc:
            hits.append(
                DockingHit(
                    peptide=peptide.sequence,
                    receptor="unknown",
                    receptor_label="unknown",
                    method="failed",
                    final_score=0.0,
                    binding_score=0.0,
                    pharmacophore_score=0.0,
                    confidence=0.0,
                    explanation=str(exc),
                )
            )

    receptor_means: Dict[str, float] = {}
    receptor_best_peptides: Dict[str, List[str]] = {}
    for receptor, label in RECEPTOR_LABELS.items():
        receptor_pool = sorted(receptor_hits.get(receptor, []), key=lambda h: h.final_score, reverse=True)
        top_hits = receptor_pool[: max(1, min(3, len(receptor_pool)))]
        receptor_means[receptor] = round(
            sum(hit.final_score for hit in top_hits) / max(len(top_hits), 1),
            3,
        )
        receptor_best_peptides[receptor] = [hit.peptide for hit in top_hits]

    kokumi_signal = receptor_means.get("casr", 0.0)
    umami_signal = receptor_means.get("t1r1_t1r3", 0.0)
    sweet_signal = receptor_means.get("sweet_t1r2_t1r3", 0.0)
    bitter_penalty = receptor_means.get("t2r", 0.0)
    learnability = max(0.0, min(1.0, ((kokumi_signal + umami_signal + sweet_signal) / 3.0) * (1.0 - bitter_penalty)))

    notes = [
        "Current receptor panel: CaSR for kokumi, T1R1/T1R3 for umami, T1R2/T1R3 for sweet, pan-T2R for bitterness.",
        "GNINA is used opportunistically when a runnable receptor+ligand path exists; otherwise heuristic docking is used.",
    ]
    if not used_gnina:
        notes.append("GNINA fallback path was not activated in this run.")

    return DockingSummary(
        enabled=True,
        used_gnina=used_gnina,
        hits=hits,
        receptor_means=receptor_means,
        receptor_best_peptides=receptor_best_peptides,
        kokumi_signal=kokumi_signal,
        umami_signal=umami_signal,
        sweet_signal=sweet_signal,
        bitter_penalty=bitter_penalty,
        learnability=learnability,
        notes=notes,
    )


def refine_condition_from_docking(
    condition: ProcessCondition,
    source: FoodSource,
    target_profile: str,
    docking_summary: DockingSummary,
) -> Tuple[ProcessCondition, List[str]]:
    """
    Refine process conditions using receptor hits and source/enzyme compatibility.

    Returns a new ProcessCondition and a list of change notes.
    """
    new_condition = condition.model_copy(deep=True)  # deep: step_* lists must not alias the input
    notes: List[str] = []
    source_type = source.source_type.value
    comp = source.composition
    enzymes = [e.value for e in new_condition.enzyme_sequence]

    def _set_ph(value: float) -> None:
        new_condition.pH = max(2.0, min(11.0, round(value, 1)))

    def _set_temp(value: float) -> None:
        new_condition.temperature_c = max(20.0, min(80.0, round(value, 1)))

    MAX_ENZYME_STEPS = 4

    def _ensure_enzyme(enzyme_id: str, prepend: bool = False) -> None:
        if enzyme_id in enzymes:
            return
        if len(enzymes) >= MAX_ENZYME_STEPS:
            notes.append(f"Skipped adding {enzyme_id}: cascade already has {MAX_ENZYME_STEPS} steps.")
            return
        from core.schemas import EnzymeID
        from modules.hydrolysis.protease_rules import get_protease

        enzyme_enum = EnzymeID(enzyme_id)
        pos = 0 if prepend else len(enzymes)
        new_seq = list(new_condition.enzyme_sequence)
        new_seq.insert(pos, enzyme_enum)
        new_condition.enzyme_sequence = new_seq
        enzymes.insert(pos, enzyme_id)

        # Keep every per-step list aligned with the enzyme sequence: inserting an
        # enzyme without a matching entry shifts later enzymes onto the wrong
        # pH/temperature/loading/time (or leaves the list shorter than the cascade).
        try:
            rule = get_protease(enzyme_id)
            step_ph_new, step_temp_new = rule.ph_optimum, rule.temp_optimum_c
        except ValueError:
            step_ph_new, step_temp_new = new_condition.pH, new_condition.temperature_c
        for attr, value in (
            ("step_pH", step_ph_new),
            ("step_temperature_c", step_temp_new),
            ("step_enzyme_substrate_ratio", new_condition.enzyme_substrate_ratio),
            ("step_time_h", None),
        ):
            current = getattr(new_condition, attr, None)
            if current is None:
                continue
            current = list(current)
            if value is None:  # time: use the mean of the existing step times
                value = sum(current) / len(current) if current else new_condition.hydrolysis_time_h
            current.insert(min(pos, len(current)), value)
            setattr(new_condition, attr, current)

    # Source-aware primary enzyme guidance
    if source_type in ("soy", "pea", "legume"):
        if "alcalase" not in enzymes and "trypsin" not in enzymes:
            _ensure_enzyme("alcalase", prepend=True)
            notes.append("Plant-protein source: biased toward alcalase as the primary endoprotease.")
    elif source_type in ("milk", "fish", "meat"):
        if "papain" not in enzymes and "trypsin" not in enzymes and "chymotrypsin" not in enzymes:
            _ensure_enzyme("papain", prepend=True)
            notes.append("Animal/dairy source: biased toward papain/trypsin-compatible cleavage.")

    # Docking-driven debittering
    if docking_summary.bitter_penalty > 0.45:
        if "aminopeptidase_n" not in enzymes:
            _ensure_enzyme("aminopeptidase_n")
            notes.append("High T2R binding: added aminopeptidase N for C/N-terminal trimming.")
        if "carboxypeptidase_a" not in enzymes and source_type in ("soy", "pea", "legume", "milk"):
            _ensure_enzyme("carboxypeptidase_a")
            notes.append("Bitterness still high: added carboxypeptidase A for hydrophobic tail trimming.")
        new_condition.hydrolysis_time_h = min(8.0, round(new_condition.hydrolysis_time_h + 0.5, 1))
        notes.append("Extended hydrolysis to support debittering trim activity.")

    # Kokumi / umami reinforcement
    if docking_summary.kokumi_signal < 0.45 and target_profile in ("kokumi_umami_rich", "kokumi_mouthfulness", "balanced_savoury"):
        if comp.glutamine_mg_g >= 20 and not getattr(new_condition, "ggt_enabled", False):
            new_condition.ggt_enabled = True
            notes.append("Low CaSR signal: enabled GGT to enrich γ-glutamyl kokumi peptides.")
        if "ggt" not in enzymes and target_profile != "low_bitter_hydrolysate":
            _ensure_enzyme("ggt")
            notes.append("Low CaSR signal: added GGT to the enzyme sequence.")

    if docking_summary.umami_signal < 0.45 and target_profile in ("clean_umami", "kokumi_umami_rich", "balanced_savoury"):
        if comp.glutamine_mg_g >= 20:
            new_condition.glutaminase_enabled = True
            notes.append("Low T1R1/T1R3 signal: enabled glutaminase for Gln→Glu umami enrichment.")
        if "glutaminase" not in enzymes and "protein_glutaminase" not in enzymes:
            _ensure_enzyme("glutaminase")
            notes.append("Low T1R1/T1R3 signal: added glutaminase to the enzyme sequence.")
        _set_ph(7.5 if source_type not in ("milk",) else 6.8)

    if docking_summary.sweet_signal < 0.35 and target_profile in ("balanced_savoury", "clean_umami", "kokumi_umami_rich"):
        notes.append("Sweet receptor signal is low; retain current process conditions unless a sweet-leaning product target is required.")

    # Enzyme-specific compatibility windowing
    if "pepsin" in enzymes:
        _set_ph(3.5)
        _set_temp(37.0)
    elif "alcalase" in enzymes:
        _set_ph(max(new_condition.pH, 7.8))
        _set_temp(max(new_condition.temperature_c, 55.0))
    elif "trypsin" in enzymes and "alcalase" not in enzymes:
        _set_ph(max(new_condition.pH, 7.5))
        _set_temp(max(new_condition.temperature_c, 45.0))
    elif "papain" in enzymes or "bromelain" in enzymes:
        _set_ph(min(max(new_condition.pH, 6.0), 7.0))
        _set_temp(max(min(new_condition.temperature_c, 60.0), 50.0))
    elif "neutrase" in enzymes:
        _set_ph(min(max(new_condition.pH, 6.8), 7.5))
        _set_temp(max(min(new_condition.temperature_c, 58.0), 50.0))
    else:
        _set_ph(max(new_condition.pH, 7.0))

    if docking_summary.learnability > 0.65 and docking_summary.bitter_penalty < 0.35:
        new_condition.hydrolysis_time_h = max(2.0, round(new_condition.hydrolysis_time_h - 0.5, 1))
        notes.append("Strong positive receptor separation: reduced hydrolysis time slightly to preserve active peptides.")

    if not notes:
        notes.append("No docking-driven refinement applied; condition already compatible with receptor signals.")

    return new_condition, notes
