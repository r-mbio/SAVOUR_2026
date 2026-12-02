"""
SAVOUR — Main Pipeline
Orchestrates the full simulation run from source + condition → result.

Fixes applied in v3:
- B1: profile_source() called at start of run_simulation()
- B2: enzyme_substrate_ratio passed to estimate_dh() and estimate_abundance()
- B3: run_sequential_hydrolysis() used when len(enzyme_ids) > 1
- B4: debitter_result.modified_peptides used (not count slice)
- B6/B7: ingredient_scorecard and fractionation_result computed and attached
- RankedCondition: top_peptides, drivers, confidence populated from SimulationResult
- Recommendation: requires objective_score >= 0.25 (never recommend score=0.0)
- max_runs: run_grid_optimisation() accepts max_runs parameter for test speed
"""
from __future__ import annotations
import os
import threading
import uuid
import logging
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Dict, List, Optional
from pathlib import Path

from core.config import get_settings
from core.schemas import (
    SimulationRequest, SimulationResult, TasteProfile, PeptideRecord,
    SafetyFlags, OptimisationRequest, OptimisationResult, RankedCondition,
    ProcessRecipe,
)
from modules.hydrolysis.hydrolysis_engine import run_hydrolysis
from modules.hydrolysis.kinetic_hydrolysis import estimate_dh
from modules.hydrolysis.sequential_hydrolysis import run_sequential_hydrolysis
from modules.hydrolysis.debittering import apply_debittering
from modules.peptides.peptide_features import compute_features
from modules.peptides.peptide_abundance import estimate_abundance
from modules.taste.multitaste_model import score_peptide, initialize_models, get_scoring_backend
from modules.safety.peptide_toxicity import screen_toxicity
from modules.safety.allergenicity_screen import screen_allergenicity
from modules.chemistry.maillard_kinetics import compute_maillard
from modules.chemistry import maillard_mechanistic as mech_mod
from modules.chemistry.volatile_predictor import predict_volatiles
from modules.chemistry.lox_off_flavour import compute_lox_risk
from modules.chemistry.contaminant_risk import compute_contaminant_risk
from modules.chemistry.acid_hydrolysis_risk import assess_acid_hydrolysis_risk
from modules.safety.safety_gate import evaluate_safety
from modules.optimisation.objective_functions import compute_objective
from modules.optimisation.grid_optimizer import generate_grid
from modules.optimisation.pareto import compute_pareto_front
from modules.agent.planner import plan_process
from modules.agent.critic import critique
from modules.agent.explanation_engine import generate_summary
from modules.agent.report_writer import generate_report
from modules.source_profiler.source_profiler import profile_source  # B1
from modules.docking.receptor_feedback import build_docking_summary, refine_condition_from_docking
# Scoring modules — imported here (not in schemas.py) to avoid circular imports
from modules.scoring.ingredient_scorecard import compute_scorecard
from modules.scoring.fractionation_module import compute_fractionation

logger = logging.getLogger(__name__)
_models_initialized = False
_models_lock = threading.Lock()


def ensure_models(data_dir: Path = None) -> None:
    global _models_initialized
    if _models_initialized:
        return
    with _models_lock:          # concurrent first requests must not initialise the models twice
        if not _models_initialized:
            if data_dir is None:
                data_dir = Path(__file__).parent.parent / "data" / "seed"
            initialize_models(data_dir)
            _models_initialized = True


def _score_result(result: SimulationResult, req: OptimisationRequest,
                  commercial_mode_str: Optional[str]) -> float:
    """Objective for one simulation, including the pocket-fit screen adjustment (weighted down, see core.constants). Used for EVERY
    candidate in the grid evaluation so refined / debittered variants are compared on
    exactly the same footing as the seed condition."""
    obj = compute_objective(
        result.taste_profile, result.safety_profile, result.volatile_profile,
        target_profile=req.target_profile.value,
        commercial_mode=commercial_mode_str,
        custom_weights=req.custom_weights,
        peptide_yield=min(1.0, result.degree_of_hydrolysis / 100.0),
    )
    ds = result.docking_summary
    if ds is not None and ds.enabled and not (
        result.safety_profile.blocked
    ):
        from core.constants import pocket_fit_bonus
        bonus = pocket_fit_bonus(ds.kokumi_signal, ds.umami_signal, ds.bitter_penalty, ds.learnability)
        obj = round(max(0.0, min(1.0, obj + bonus)), 4)
    return obj


def _evaluate_grid_condition(
    cond,
    req: OptimisationRequest,
    commercial_mode_str: Optional[str],
):
    """
    Evaluate one grid condition end-to-end.

    A deep copy of the source is used so parallel workers do not mutate the
    same FoodSource instance via source profiling. The returned SimulationResult
    carries the condition that was actually simulated (result.condition), which can
    differ from `cond` after docking-guided refinement or auto-debittering.
    """
    def _sim(c):
        return run_simulation(SimulationRequest(
            source=req.source.model_copy(deep=True),
            condition=c,
            target_profile=req.target_profile,
            max_peptides=50,
            gpu_backend_mode=req.gpu_backend_mode,
        ))

    try:
        result = _sim(cond)
        obj = _score_result(result, req, commercial_mode_str)

        # One local refinement step: adjust process conditions if receptor hits disagree
        # with the current enzymatic setup and the docking signal is informative.
        ds = result.docking_summary
        if ds is not None and ds.learnability > 0.35:
            refined_cond, _notes = refine_condition_from_docking(
                cond, req.source, req.target_profile.value, ds
            )
            if refined_cond.model_dump() != cond.model_dump():
                try:
                    refined_result = _sim(refined_cond)
                    refined_obj = _score_result(refined_result, req, commercial_mode_str)
                    if refined_obj > obj:
                        logger.info(f"Docking-guided refinement improved score: {obj:.4f} → {refined_obj:.4f}")
                        obj, result, cond = refined_obj, refined_result, refined_cond
                except Exception as refine_exc:
                    logger.warning(f"Docking-guided refinement failed: {refine_exc}")

        # AUTO-DEBITTERING: if bitter > 0.25, try debittering strategies
        if result.taste_profile.bitter > 0.25:
            from core.schemas import DebitteringStrategy as DS
            base_cond = result.condition or cond
            best_obj, best_result = obj, result
            for strategy in ("combined", "exopeptidase", "mw_cutoff"):
                try:
                    cand = _sim(base_cond.model_copy(update={"debittering_strategy": DS(strategy)}))
                    cand_obj = _score_result(cand, req, commercial_mode_str)
                except Exception as exc:
                    logger.warning(f"Auto-debittering '{strategy}' failed: {exc}")
                    continue
                if cand_obj > best_obj:
                    logger.info(
                        f"Auto-debittering improved score: {best_obj:.4f} → {cand_obj:.4f} "
                        f"(strategy={strategy}, bitter={cand.taste_profile.bitter:.3f})"
                    )
                    best_obj, best_result = cand_obj, cand
            obj, result = best_obj, best_result

        return (
            obj,
            result.safety_profile.overall_safety_risk,
            result.taste_profile.bitter,
            result,
        )
    except Exception as e:
        logger.warning(f"Condition failed: {e}")
        return 0.0, 1.0, 1.0, None


def run_simulation(req: SimulationRequest) -> SimulationResult:
    ensure_models()

    # B1: Enrich source composition from food matrix database before any calculation
    # Profile a COPY: profile_source() fills composition priors in place, which would
    # otherwise mutate the caller's request (and change composition_source on re-runs).
    source = profile_source(req.source.model_copy(deep=True))
    cond = req.condition
    comp = source.composition

    # 1. Hydrolysis
    enzyme_ids = [e.value for e in cond.enzyme_sequence]
    fasta_seqs = source.fasta_sequences or []
    raw_peptides = []
    # B2: E/S ratio — default 2.0 per spec
    es_ratio = getattr(cond, "enzyme_substrate_ratio", None)
    if es_ratio is None:
        es_ratio = 2.0
    seq_result = None

    if fasta_seqs and enzyme_ids:
        # Every cascade (including a single enzyme) goes through the same stepwise model
        # so exopeptidases/modifiers behave identically regardless of cascade length.
        seq_result = run_sequential_hydrolysis(
            fasta_seqs, enzyme_ids,
            pH=cond.pH,
            temperature_c=cond.temperature_c,
            time_h=cond.hydrolysis_time_h,
            missed_cleavages=1, min_len=2, max_len=20,
            max_peptides=req.max_peptides,
            enzyme_substrate_ratio=es_ratio,
            step_pH=cond.step_pH,
            step_temperature_c=cond.step_temperature_c,
            step_enzyme_substrate_ratio=cond.step_enzyme_substrate_ratio,
            step_time_h=cond.step_time_h,
            simultaneous=(getattr(cond, "mode", "sequential") == "cocktail"),
        )
        raw_peptides = seq_result.peptides
        # B2: pass E/S ratio into abundance estimation
        raw_peptides = estimate_abundance(
            raw_peptides, enzyme_ids, cond.pH, cond.temperature_c,
            cond.hydrolysis_time_h, enzyme_substrate_ratio=es_ratio,
            step_pH=cond.step_pH, step_temperature_c=cond.step_temperature_c,
        )

    # Also include any direct peptide list. Direct peptides are explicit user input,
    # so they take priority over hydrolysate peptides when max_peptides truncates.
    from modules.hydrolysis.hydrolysis_engine import RawPeptide
    direct: List[RawPeptide] = []
    seen_direct = set()
    for seq in source.peptide_list:
        seq = seq.strip().upper()
        if 2 <= len(seq) <= 20 and seq not in seen_direct:
            seen_direct.add(seq)
            direct.append(RawPeptide(sequence=seq, parent_protein="direct_input",
                                     start=0, end=len(seq), missed_cleavages=0,
                                     enzyme_id="direct", abundance=0.8))
    raw_peptides = [p for p in raw_peptides if p.sequence not in seen_direct]

    # 2. Debittering — B4: use modified_peptides from result, not count slice
    if cond.debittering_strategy.value != "none":
        debitter_result = apply_debittering(
            raw_peptides, cond.debittering_strategy.value,
            mw_cutoff_da=cond.fractionation_cutoff_da or 1000.0,
        )
        raw_peptides = debitter_result.modified_peptides  # B4 fix
    raw_peptides = direct + raw_peptides

    # 3. Score peptides
    peptide_records: List[PeptideRecord] = []
    tox_risks, allerg_risks = [], []
    allerg_mass: List[tuple] = []     # (abundance, flagged, screenable) per peptide
    scored_ok = 0
    scoring_warnings: List[str] = []

    for rp in raw_peptides[:req.max_peptides]:
        try:
            feats = compute_features(rp.sequence)
            taste = score_peptide(rp.sequence, comp.nucleotide_level, comp.salt_pct, source.source_type.value)
            tox = screen_toxicity(rp.sequence)
            allerg = screen_allergenicity(rp.sequence)
            safety_flags = SafetyFlags(
                toxicity_flag=tox["flag"], toxicity_reason=tox.get("reason"),
                allergenicity_flag=allerg["flag"], allergenicity_reason=allerg.get("reason"),
            )
            tox_risks.append(tox["risk_score"])
            allerg_risks.append(1.0 if allerg["flag"] else 0.0)
            allerg_mass.append((rp.abundance, bool(allerg["flag"]), bool(allerg.get("screened", True))))
            scored_ok += 1
            peptide_records.append(PeptideRecord(
                sequence=rp.sequence, parent_protein=rp.parent_protein,
                start=rp.start, end=rp.end, length=len(rp.sequence),
                abundance=rp.abundance, enzyme_source=rp.enzyme_id,
                features=feats, taste=taste, safety=safety_flags,
            ))
        except Exception as e:
            logger.warning(f"Skipping peptide {rp.sequence}: {e}")
            scoring_warnings.append(f"Peptide {rp.sequence} could not be scored: {e}")

    # 4. Aggregate taste profile
    def agg(field, records=peptide_records):
        if not records: return 0.0
        total_w = sum(r.abundance for r in records)
        if total_w == 0: return 0.0
        return sum(getattr(r.taste, field, 0.0) * r.abundance for r in records) / total_w

    lox = compute_lox_risk(
        source.source_type.value, comp.fat_pct,
        comp.lox_risk, moisture_pct=comp.moisture_pct,
    )

    taste_profile = TasteProfile(
        kokumi=round(agg("kokumi_score"), 3),
        umami=round(agg("umami_score"), 3),
        bitter=round(agg("bitter_score"), 3),
        sweet=round(agg("sweet_score"), 3),
        mouthfulness=round(agg("mouthfulness_score"), 3),
        continuity=round(agg("continuity_score"), 3),
        brothy=0.0, roasted=0.0, beany=round(lox["beany_risk"], 3),
        grassy=round(lox["grassy_risk"], 3), rancid=round(lox["rancid_risk"], 3),
        nutty=0.0, burnt=0.0, sulfur=0.0, astringent=0.0,
        salty_enhancement=0.0,
    )

    # 5. Maillard
    maillard = compute_maillard(
        temperature_c=cond.heat_temperature_c,
        time_min=cond.heat_time_min,
        water_activity=cond.water_activity_heat,
        sugar_type=cond.sugar_type.value,
        sugar_pct=cond.sugar_pct,
        asparagine_mg_g=comp.asparagine_mg_g,
        lysine_mg_g=comp.lysine_mg_g,
        cysteine_mg_g=comp.cysteine_mg_g,
        methionine_mg_g=comp.methionine_mg_g,
        pH=comp.pH, protein_pct=comp.protein_pct,
        native_reducing_sugar_pct=comp.reducing_sugar_pct,
    )

    # 5b. Mechanistic Maillard model (ODE, real units) -- run on the actual hydrolysate: more free amines at higher DH,
    # peptide-pool amino-acid composition for the Strecker / thiol precursors. Risks combine conservatively with 5.
    tot_res = max(1, sum(len(r.sequence) for r in peptide_records))
    aa_comp = {aa: sum(1 for r in peptide_records for c in r.sequence if c == aa) / tot_res
               for aa in "ACDEFGHIKLMNPQRSTVWY"}
    w_sum = sum(r.abundance for r in peptide_records) or 1.0
    mean_len = (sum(len(r.sequence) * r.abundance for r in peptide_records) / w_sum) if peptide_records else 300.0
    mech = mech_mod.simulate(
        cond.heat_temperature_c, cond.heat_time_min,
        water_activity=cond.water_activity_heat, pH=comp.pH, protein_pct=comp.protein_pct,
        lysine_mg_g_protein=comp.lysine_mg_g, asparagine_mg_g=comp.asparagine_mg_g,
        native_reducing_sugar_pct=comp.reducing_sugar_pct, added_sugar_type=cond.sugar_type.value,
        added_sugar_pct=cond.sugar_pct, mean_peptide_length=mean_len, aa_composition=aa_comp,
        cysteine_mg_g_protein=comp.cysteine_mg_g, methionine_mg_g_protein=comp.methionine_mg_g,
    )
    mech_dict = None
    if mech is not None:
        mech_dict = mech.to_dict()
        mech_dict["inputs"] = dict(
            water_activity=cond.water_activity_heat, pH=comp.pH, protein_pct=comp.protein_pct,
            lysine_mg_g_protein=comp.lysine_mg_g, asparagine_mg_g=comp.asparagine_mg_g,
            native_reducing_sugar_pct=comp.reducing_sugar_pct, added_sugar_type=cond.sugar_type.value,
            added_sugar_pct=cond.sugar_pct, mean_peptide_length=round(mean_len, 3),
            aa_composition={k: round(v, 5) for k, v in aa_comp.items()},
            cysteine_mg_g_protein=comp.cysteine_mg_g, methionine_mg_g_protein=comp.methionine_mg_g,
            chosen=dict(temperature_c=cond.heat_temperature_c, time_min=cond.heat_time_min))
    maillard = mech_mod.reconcile_profile(maillard, mech)

    # 6. Volatiles
    volatile = predict_volatiles(aa_comp, maillard, source.source_type.value,
                                  lox["lox_activity"], req.target_profile.value)
    volatile = mech_mod.reconcile_volatiles(volatile, mech)

    # Update taste profile with volatile-derived scores
    taste_profile.brothy = volatile.brothy
    taste_profile.roasted = volatile.roasted
    taste_profile.burnt = volatile.burnt
    taste_profile.sulfur = volatile.sulfur
    taste_profile.nutty = volatile.nutty

    # 7. Contaminants + safety
    contam = compute_contaminant_risk(
        maillard, cond.acid_hydrolysis_enabled,
        comp.fat_pct, comp.salt_pct,
        cond.heat_temperature_c, cond.heat_time_min,
        source.source_type.value,
        hydrolysis_pH=cond.pH, hydrolysis_temperature_c=cond.temperature_c,
    )
    # Worst case over the pool, NOT the mean: averaging dilutes one hazardous peptide
    # among dozens of benign ones to ~0, which would let it pass the safety gate.
    worst_tox = max(tox_risks) if tox_risks else 0.0
    # Allergen exposure scales with how much epitope-bearing material there is, so use the
    # abundance share of flagged peptides among those long enough to be screened (>= 6 aa).
    # (Toxicity is different: one hazardous peptide is a hazard at any abundance.)
    screenable = sum(a for a, _, scr in allerg_mass if scr)
    worst_allerg = (sum(a for a, f, scr in allerg_mass if f and scr) / screenable) if screenable > 0 else 0.0
    safety_profile = evaluate_safety(
        maillard, contam, lox, volatile,
        worst_tox, worst_allerg, cond.acid_hydrolysis_enabled, source.source_type.value,
    )
    if mech is not None:
        if mech.acrylamide_ug_kg >= 200.0:
            safety_profile.safety_flags.append(
                f"Mechanistic model: acrylamide ≈ {mech.acrylamide_ug_kg:.0f} µg/kg (EU benchmark order 200 µg/kg)")
        if mech.hmf_mg_kg >= 100.0:
            safety_profile.safety_flags.append(f"Mechanistic model: HMF ≈ {mech.hmf_mg_kg:.0f} mg/kg")
        if mech.lysine_retention < 0.7:
            safety_profile.safety_flags.append(
                f"Mechanistic model: available lysine retention {mech.lysine_retention:.0%}")
    if tox_risks:
        n_tox = sum(1 for r in tox_risks if r >= 0.25)
        n_alg = sum(1 for r in allerg_risks if r > 0)
        if n_tox:
            safety_profile.safety_flags.append(
                f"{n_tox}/{len(tox_risks)} peptides flagged by the toxicity heuristic")
        if n_alg:
            safety_profile.safety_flags.append(
                f"{n_alg}/{len(allerg_risks)} peptides share a contiguous allergen 6-mer or seed motif")

    # 8. Top peptides
    sorted_k = sorted(peptide_records, key=lambda r: r.taste.kokumi_score if r.taste else 0, reverse=True)
    sorted_u = sorted(peptide_records, key=lambda r: r.taste.umami_score if r.taste else 0, reverse=True)
    sorted_b = sorted(peptide_records, key=lambda r: r.taste.bitter_score if r.taste else 0, reverse=True)

    docking_summary = None
    try:
        if not req.run_docking or os.environ.get("SAVOURY_DOCKING", "1") == "0":
            raise RuntimeError("docking disabled for this request")
        docking_summary = build_docking_summary(
            peptide_records,
            limit=min(6, len(peptide_records)),
            gpu_backend_mode=req.gpu_backend_mode,
        )
    except Exception as e:
        if req.run_docking and os.environ.get("SAVOURY_DOCKING", "1") != "0":
            logger.warning(f"Docking summary computation failed: {e}")

    # 9. Agent
    plan = plan_process(source, req.target_profile.value)
    # B2: pass E/S ratio to estimate_dh
    if seq_result is not None:
        dh = seq_result.dh_pct  # same cascade model that produced the peptides
    else:
        dh = estimate_dh(
            enzyme_ids, cond.pH, cond.temperature_c, cond.hydrolysis_time_h,
            enzyme_substrate_ratio=es_ratio,
            step_pH=cond.step_pH, step_temperature_c=cond.step_temperature_c,
        )
    condition_summary = (
        f"{'+'.join(enzyme_ids) or 'no enzyme'} | pH {cond.pH} | {cond.temperature_c}°C | "
        f"{cond.hydrolysis_time_h}h | E/S {es_ratio}% | DH~{dh:.1f}%"
    )

    # Yield-aware intensity: `kokumi`/`umami` are abundance-weighted averages across
    # peptides — blind to how much material exists overall (see TasteProfile docstring).
    # Scale by the same dh_factor used in peptide_abundance.py for consistency.
    yield_factor = min(1.0, dh / 50.0)
    taste_profile.kokumi_intensity = round(taste_profile.kokumi * yield_factor, 3)
    taste_profile.umami_intensity = round(taste_profile.umami * yield_factor, 3)

    result = SimulationResult(
        request_id=str(uuid.uuid4()),
        source_name=source.name,
        condition_summary=condition_summary,
        peptides=peptide_records[:req.max_peptides],
        taste_profile=taste_profile,
        maillard_profile=maillard,
        volatile_profile=volatile,
        safety_profile=safety_profile,
        degree_of_hydrolysis=round(dh, 2),
        top_kokumi_peptides=[r.sequence for r in sorted_k[:10]],
        top_umami_peptides=[r.sequence for r in sorted_u[:10]],
        top_bitter_peptides=[r.sequence for r in sorted_b[:10]],
        docking_summary=docking_summary,
        maillard_mechanistic=mech_dict,
        composition=comp.model_dump(),
        condition=cond,
        scoring_backend=get_scoring_backend(),
        scoring_warnings=scoring_warnings,
    )
    if get_scoring_backend() in ("rules_only", "random_forest+rules"):
        result.scoring_warnings.append(
            f"ML taste models not loaded; scores come from '{get_scoring_backend()}'. "
            "Treat results as lower confidence.")

    # B6/B7: Compute and attach scorecard + fractionation
    try:
        result.ingredient_scorecard = compute_scorecard(result)
    except Exception as e:
        logger.warning(f"Scorecard computation failed: {e}")

    try:
        result.fractionation_result = compute_fractionation(
            result.peptides,
            target=req.target_profile.value,
        )
    except Exception as e:
        logger.warning(f"Fractionation computation failed: {e}")

    critic_out = critique(
        result,
        source_composition_complete=(source.composition.composition_source != "database_prior"),
    )
    result.agent_summary = generate_summary(result, critic_out)
    result.agent_recommendation = plan["rationale"]
    result.agent_concerns = critic_out["concerns"]
    return result


def run_grid_optimisation(
    req: OptimisationRequest,
    max_runs: Optional[int] = None,
) -> OptimisationResult:
    """
    Run grid optimisation over process conditions.

    Parameters
    ----------
    req : OptimisationRequest
        Request object. req.max_runs (default 200) controls grid size unless
        the max_runs kwarg is explicitly provided (used in tests for speed).
    max_runs : int, optional
        Override for req.max_runs. If None, req.max_runs is used.
        Pass max_runs=20 in tests for fast execution.

    Fixes applied vs. original:
    - B1: source profiling called inside run_simulation()
    - B2: E/S ratio passed through to kinetic model and abundance
    - B3: sequential hydrolysis is stepwise inside run_simulation()
    - B4: debittering uses modified_peptides
    - B6/B7: scorecard and fractionation attached to each SimulationResult
    - B8: recipe builder guarded against empty peptide input
    - RankedCondition: top_peptides, drivers, confidence populated
    - Recommendation: requires objective_score >= 0.25
    - max_runs: req.max_runs field allows frontend to request demo-speed optimisation
    """
    ensure_models()

    # Resolve max_runs: explicit kwarg takes priority (for tests), else use req field
    effective_max_runs = max_runs if max_runs is not None else req.max_runs

    commercial_mode_str = req.commercial_mode.value if req.commercial_mode else None

    # Generate grid — use commercial mode bounds if provided
    conditions = generate_grid(
        commercial_mode=commercial_mode_str,
        max_runs=effective_max_runs,
        search_mode=req.search_mode,
        max_enzyme_steps=req.max_enzyme_steps,
    )

    scores: List[float] = [0.0] * len(conditions)
    safety_scores: List[float] = [1.0] * len(conditions)
    bitter_scores: List[float] = [1.0] * len(conditions)
    sim_results: List[Optional[SimulationResult]] = [None] * len(conditions)

    settings = get_settings()
    if req.parallel_workers is not None:
        worker_count = req.parallel_workers
    else:
        cpu_count = os.cpu_count() or 1
        gnina_threads = max(1, settings.gnina_cpu_threads)
        worker_count = max(1, min(len(conditions), cpu_count // gnina_threads))

    if worker_count <= 1:
        for idx, cond in enumerate(conditions):
            scores[idx], safety_scores[idx], bitter_scores[idx], sim_results[idx] = _evaluate_grid_condition(
                cond, req, commercial_mode_str
            )
    else:
        with ThreadPoolExecutor(max_workers=worker_count) as executor:
            futures = {
                executor.submit(_evaluate_grid_condition, cond, req, commercial_mode_str): idx
                for idx, cond in enumerate(conditions)
            }
            for fut in as_completed(futures):
                idx = futures[fut]
                scores[idx], safety_scores[idx], bitter_scores[idx], sim_results[idx] = fut.result()

    ranked_idx = sorted(range(len(scores)), key=lambda i: scores[i], reverse=True)

    # The condition that was ACTUALLY simulated for each grid point: auto-debittering and
    # docking-guided refinement can change it, and ranking/recipes must describe that run.
    effective_conditions = [
        (sim_results[i].condition if sim_results[i] is not None and sim_results[i].condition is not None
         else conditions[i])
        for i in range(len(conditions))
    ]

    trial_records = []
    for idx, cond in enumerate(effective_conditions):
        sim = sim_results[idx]
        trial_records.append({
            "index": idx + 1,
            "condition": cond,
            "objective_score": round(scores[idx], 4),
            "kokumi": round(sim.taste_profile.kokumi, 4) if sim is not None else 0.0,
            "umami": round(sim.taste_profile.umami, 4) if sim is not None else 0.0,
            "bitter": round(sim.taste_profile.bitter, 4) if sim is not None else 1.0,
            "safety_risk": round(sim.safety_profile.overall_safety_risk, 4) if sim is not None else 1.0,
            "used_gnina": bool(sim and sim.docking_summary and sim.docking_summary.used_gnina),
            "valid": sim is not None,
        })

    best: List[RankedCondition] = []
    recipes: List[ProcessRecipe] = []
    for rank, idx in enumerate(ranked_idx[:req.n_top_results]):
        cond = effective_conditions[idx]
        docking_summary = None  # per-condition: never inherit another condition's docking
        sim = sim_results[idx]
        obj_score = round(scores[idx], 4)
        enzymes = "+".join(e.value for e in cond.enzyme_sequence)

        # Recommendation: safety OK AND objective_score >= 0.25
        # Never recommend score=0.0 conditions (failed simulations)
        is_recommended = (
            sim is not None
            and not sim.safety_profile.blocked
            and sim.safety_profile.overall_safety_risk < 0.8
            and obj_score >= 0.25
        )

        # Use real simulation taste/safety profiles
        if sim is not None:
            predicted_taste = sim.taste_profile
            predicted_safety = sim.safety_profile
        else:
            from core.schemas import TasteProfile as TP, SafetyProfile as SP, SafetyGrade
            predicted_taste = TP(
                kokumi=0.0, umami=0.0, bitter=1.0, mouthfulness=0.0, continuity=0.0,
                brothy=0.0, roasted=0.0, beany=0.0, grassy=0.0, rancid=0.0,
                nutty=0.0, burnt=0.0, sulfur=0.0, astringent=0.0,
                sweet=0.0, salty_enhancement=0.0,
                label="simulation failed — scores unavailable",
            )
            predicted_safety = SP(
                acrylamide_risk=1.0, hmf_risk=1.0, furfural_risk=1.0,
                cml_age_risk=1.0, lysine_retention=0.0, mcpd_risk=1.0,
                hca_pah_risk=1.0, peptide_toxicity_risk=1.0,
                allergenicity_risk=1.0, overall_safety_risk=1.0,
                safety_grade=SafetyGrade.F, blocked=True,
                block_reasons=["Simulation failed"],
            )

        # Populate RankedCondition fields from SimulationResult
        top_peptides = []
        dominant_positive = []
        dominant_negative = []
        confidence = 0.4
        uncertainty_reason = "Predicted scores; see scoring_backend and the scorecard for model provenance."

        if sim is not None:
            top_peptides = sim.peptides[:10]
            dominant_positive = (sim.top_kokumi_peptides[:3] + sim.top_umami_peptides[:3])
            dominant_negative = sim.top_bitter_peptides[:3]
            docking_summary = sim.docking_summary
            if sim.ingredient_scorecard is not None:
                confidence = sim.ingredient_scorecard.confidence
                uncertainty_reason = sim.ingredient_scorecard.uncertainty_reason

        rc = RankedCondition(
            rank=rank + 1,
            condition=cond,
            objective_score=obj_score,
            predicted_taste=predicted_taste,
            predicted_safety=predicted_safety,
            explanation=(
                f"Rank {rank+1}: {enzymes} at pH {cond.pH}, "
                f"{cond.temperature_c}°C, {cond.hydrolysis_time_h}h"
            ),
            recommended=is_recommended,
            top_peptides=top_peptides,
            dominant_positive_drivers=dominant_positive,
            dominant_negative_drivers=dominant_negative,
            docking_summary=docking_summary,
            confidence=confidence,
            uncertainty_reason=uncertainty_reason,
        )

        # Build recipe for recommended conditions
        if is_recommended and sim is not None:
            try:
                from modules.recipe.recipe_builder import build_recipe
                recipe = build_recipe(
                    ranked_condition=rc,
                    simulation_result=sim,
                    commercial_mode=commercial_mode_str,
                    source_name=req.source.name,
                    source_type=req.source.source_type.value,
                    target_profile=req.target_profile.value,
                )
                rc.recipe = recipe
                recipes.append(recipe)
            except Exception as e:
                logger.warning(f"Recipe build failed for rank {rank+1}: {e}")

        best.append(rc)

    # Pareto front
    pareto = (
        compute_pareto_front(
            [c for c, sim in zip(effective_conditions, sim_results) if sim is not None],
            [x for x, sim in zip(scores, sim_results) if sim is not None],
            [x for x, sim in zip(safety_scores, sim_results) if sim is not None],
            [x for x, sim in zip(bitter_scores, sim_results) if sim is not None],
        )
        if req.include_pareto else []
    )

    # Top peptides from best condition
    top_peptides = []
    if best and sim_results[ranked_idx[0]] is not None:
        top_peptides = sim_results[ranked_idx[0]].peptides[:20]

    best_explanation = best[0].explanation if best else "No conditions evaluated."

    # Build explanation — append threshold note when no recipes were generated
    base_explanation = (
        f"Grid optimisation over {len(conditions)} conditions"
        + (f" [{commercial_mode_str}]" if commercial_mode_str else "")
        + f". Top condition: {best_explanation}."
    )
    if len(recipes) == 0:
        base_explanation += (
            " No condition passed the recommendation threshold"
            " (objective_score \u2265 0.25). Review best_conditions for candidates"
            " or relax constraints."
        )

    return OptimisationResult(
        best_conditions=best,
        pareto_front=pareto[:50],
        trials=trial_records,
        top_peptides=top_peptides,
        recipes=recipes,
        explanation=base_explanation,
        next_experiments=[c.explanation for c in best[:3]],
        commercial_mode=commercial_mode_str,
        label="predicted optimisation — requires experimental validation",
    )
