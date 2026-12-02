"""
SAVOUR — Grid Optimizer
Coarse grid search over feasible process conditions.
"""
from __future__ import annotations
import itertools
from typing import List, Optional, Dict, Iterable
from core.schemas import ProcessCondition, EnzymeID, SugarType, DebitteringStrategy, SearchMode


_EXHAUSTIVE_PROTEASE_POOL = [
    EnzymeID.ALCALASE.value,
    EnzymeID.NEUTRASE.value,
    EnzymeID.TRYPSIN.value,
    EnzymeID.CHYMOTRYPSIN.value,
    EnzymeID.PAPAIN.value,
    EnzymeID.BROMELAIN.value,
    EnzymeID.PEPSIN.value,
    EnzymeID.FICIN.value,
    EnzymeID.PROLYL_ENDOPEPTIDASE.value,
    EnzymeID.ASPERGILLUS_ORYZAE_PROTEASE.value,
    EnzymeID.AMINOPEPTIDASE_N.value,
    EnzymeID.CARBOXYPEPTIDASE_A.value,
    EnzymeID.CARBOXYPEPTIDASE_B.value,
    EnzymeID.DIPEPTIDASE.value,
    EnzymeID.GLUTAMINASE.value,
    EnzymeID.PROTEIN_GLUTAMINASE.value,
    EnzymeID.GGT.value,
]


def _combo_optimum_ph_temp(enzymes: Iterable[str]) -> Optional[tuple]:
    """Average literature pH/temperature optimum across the enzymes in a combo.

    Each protease in the registry has its own ph_optimum/temp_optimum (e.g. Alcalase
    pH8/55C, Pepsin pH2/37C, Papain pH6.5/60C) — a single commercial-mode-wide
    ph_values/temp_values window does not necessarily include any given enzyme's real
    optimum. Returns None if no enzyme in the combo resolves in the registry.
    """
    from modules.hydrolysis.protease_rules import get_protease

    phs, temps = [], []
    for eid in enzymes:
        try:
            rule = get_protease(eid)
        except ValueError:
            continue
        phs.append(rule.ph_optimum)
        temps.append(rule.temp_optimum_c)
    if not phs:
        return None
    return (round(sum(phs) / len(phs), 2), round(sum(temps) / len(temps), 1))


def _combo_step_ph_temp(enzymes: List[str]) -> Optional[tuple]:
    """Per-enzyme literature pH/temperature optimum for a multi-enzyme cascade.

    Unlike _combo_optimum_ph_temp() (which averages — useful as a single
    representative value), this returns each enzyme's own optimum so a cascade like
    Pepsin (pH 2) -> Trypsin (pH 8) is evaluated at each enzyme's real condition
    instead of one shared pH that suits neither (see ProcessCondition.step_pH).
    Returns None for single-enzyme combos (no cascade to differentiate) or if no
    enzyme resolves in the registry.
    """
    from modules.hydrolysis.protease_rules import get_protease

    if len(enzymes) < 2:
        return None
    phs, temps = [], []
    for eid in enzymes:
        try:
            rule = get_protease(eid)
        except ValueError:
            return None
        phs.append(rule.ph_optimum)
        temps.append(rule.temp_optimum_c)
    return (phs, temps)


def _dedupe_preserve_order(values: Iterable[str]) -> List[str]:
    seen = set()
    ordered: List[str] = []
    for value in values:
        if value not in seen:
            seen.add(value)
            ordered.append(value)
    return ordered


def _build_exhaustive_enzyme_options(
    enzyme_options: Optional[List[List[str]]],
    commercial_mode: Optional[str],
    max_enzyme_steps: int,
) -> List[List[str]]:
    if enzyme_options:
        enzyme_pool = _dedupe_preserve_order(
            e for sequence in enzyme_options for e in sequence
        )
    elif commercial_mode is not None:
        from modules.commercial.use_case_modes import get_mode_grid_params

        mode_params = get_mode_grid_params(commercial_mode)
        mode_sequences = mode_params.get("enzyme_options") or []
        enzyme_pool = _dedupe_preserve_order(
            e for sequence in mode_sequences for e in sequence
        )
    else:
        enzyme_pool = list(_EXHAUSTIVE_PROTEASE_POOL)

    enzyme_pool = [e for e in enzyme_pool if e in EnzymeID._value2member_map_]
    if not enzyme_pool:
        enzyme_pool = list(_EXHAUSTIVE_PROTEASE_POOL)

    from modules.hydrolysis.protease_rules import get_protease

    def _has_a_protease(seq: tuple) -> bool:
        # Modifiers (Glutaminase, Protein-Glutaminase, GGT) cannot cleave bonds — a
        # combo made up entirely of modifiers leaves the protein wholly intact, so the
        # whole sequence comes back as one oversized "peptide" with dh%/kokumi/umami
        # all ~0. It doesn't crash, but it guarantees a near-zero objective score, so
        # evaluating it just burns round-robin search budget that a real combo could
        # have used instead.
        try:
            return any(not get_protease(e).is_modifier for e in seq)
        except ValueError:
            return True

    options: List[List[str]] = []
    for length in range(1, max_enzyme_steps + 1):
        for seq in itertools.permutations(enzyme_pool, length):
            if _has_a_protease(seq):
                options.append(list(seq))
    return options


def generate_grid(
    enzyme_options: List[List[str]] = None,
    ph_values: List[float] = None,
    temp_values: List[float] = None,
    time_values: List[float] = None,
    heat_temp_values: List[Optional[float]] = None,
    sugar_types: List[str] = None,
    es_ratio_values: List[float] = None,
    commercial_mode: Optional[str] = None,
    max_runs: int = 500,
    search_mode: SearchMode | str = SearchMode.STANDARD,
    max_enzyme_steps: int = 3,
) -> List[ProcessCondition]:
    """
    Generate grid of ProcessCondition objects for evaluation.

    E/S ratio (enzyme_substrate_ratio) is varied as the innermost loop dimension
    so that all E/S values appear early in the sequence even when max_runs is small.
    Default E/S values: [0.5, 2.0, 4.0] — low / reference / high.

    If commercial_mode is provided, its recommended bounds override the defaults
    (unless explicit parameter values are also passed, which take priority).
    """
    if isinstance(search_mode, str):
        search_mode = SearchMode(search_mode)

    # Apply commercial mode bounds if provided and no explicit overrides given
    if commercial_mode is not None:
        from modules.commercial.use_case_modes import get_mode_grid_params
        mode_params = get_mode_grid_params(commercial_mode)
        if mode_params:
            if enzyme_options is None:
                enzyme_options = mode_params.get("enzyme_options")
            if ph_values is None:
                ph_values = mode_params.get("ph_values")
            if temp_values is None:
                temp_values = mode_params.get("temp_values")
            if time_values is None:
                time_values = mode_params.get("time_values")
            if heat_temp_values is None:
                heat_temp_values = mode_params.get("heat_temp_values")
            if sugar_types is None:
                sugar_types = mode_params.get("sugar_types")
            if es_ratio_values is None:
                es_ratio_values = mode_params.get("es_ratio_values")

    # Fall back to defaults for any still-unset parameters.
    # Standard mode preserves the previous shallow preset grid for fast smoke tests.
    # Exhaustive mode expands enzyme orderings and modestly broadens process bounds.
    if search_mode == SearchMode.EXHAUSTIVE:
        enzyme_options = _build_exhaustive_enzyme_options(
            enzyme_options=enzyme_options,
            commercial_mode=commercial_mode,
            max_enzyme_steps=max_enzyme_steps,
        )
        ph_values = ph_values or [5.5, 6.0, 6.5, 7.0, 7.5, 8.0]
        temp_values = temp_values or [40.0, 45.0, 50.0, 55.0, 60.0]
        time_values = time_values or [1.0, 2.0, 4.0, 6.0, 8.0]
        heat_temp_values = heat_temp_values or [None, 90.0, 120.0, 140.0]
        sugar_types = sugar_types or ["none", "glucose", "xylose"]
        es_ratio_values = es_ratio_values or [0.5, 1.0, 2.0, 4.0]
    else:
        # V2: Pure enzyme combinations - no cocktails
        # Strategy: Endoprotease → Exopeptidase trimming → Dipeptidase
        enzyme_options = enzyme_options or [
            # Single endoproteases (low bitterness)
            ["trypsin"],
            ["alcalase"],
            # Endo + Exo pairs (debittering)
            ["trypsin", "aminopeptidase_n"],
            ["trypsin", "carboxypeptidase_a"],
            ["alcalase", "aminopeptidase_n"],
            ["alcalase", "carboxypeptidase_a"],
            # Triple: Endo + Exo + Dipeptidase (max umami)
            ["trypsin", "aminopeptidase_n", "dipeptidase"],
            ["alcalase", "carboxypeptidase_a", "dipeptidase"],
            # Full debittering cascade
            ["trypsin", "aminopeptidase_n", "carboxypeptidase_a"],
        ]
        ph_values = ph_values or [6.0, 7.0, 8.0]
        temp_values = temp_values or [45.0, 55.0, 65.0]
        time_values = time_values or [2.0, 4.0, 8.0]
        heat_temp_values = heat_temp_values or [None, 120.0, 150.0]
        sugar_types = sugar_types or ["none", "glucose"]
        # E/S ratio is the innermost loop so the first 3 conditions cover all E/S values
        # even when max_runs is small (e.g. 20 in tests).
        es_ratio_values = es_ratio_values or [0.5, 2.0, 4.0]

    conditions = []

    # Round-robin across enzyme combos so every candidate gets a fair
    # share of max_runs, instead of the first combo exhausting its entire
    # ph x temp x time x heat x sugar x es window before the next combo gets a single
    # trial (the previous behaviour: with a handful of combos and a few hundred window
    # combinations each, only ever combo #1 was evaluated, regardless of max_runs).
    # Each combo's own generator yields its registry pH/temp optimum first (see
    # _combo_optimum_ph_temp), then sweeps the shared window, E/S innermost.
    def _combo_condition_stream(enzymes: List[str]):
        try:
            enzyme_ids = [EnzymeID(e) for e in enzymes]
        except ValueError:
            return

        optimum = _combo_optimum_ph_temp(enzymes)
        if optimum is not None:
            opt_ph, opt_temp = optimum
            opt_sugar = sugar_types[0] if sugar_types else "none"
            try:
                opt_sugar_enum = SugarType(opt_sugar)
            except ValueError:
                opt_sugar_enum = SugarType.NONE
            step_optimum = _combo_step_ph_temp(enzymes)
            step_ph, step_temp = step_optimum if step_optimum is not None else (None, None)
            yield ProcessCondition(
                enzyme_sequence=enzyme_ids,
                pH=opt_ph,
                temperature_c=opt_temp,
                step_pH=step_ph,
                step_temperature_c=step_temp,
                hydrolysis_time_h=time_values[len(time_values) // 2] if time_values else 4.0,
                heat_temperature_c=heat_temp_values[0] if heat_temp_values else None,
                heat_time_min=30.0 if (heat_temp_values and heat_temp_values[0]) else None,
                sugar_type=opt_sugar_enum,
                sugar_pct=2.0 if opt_sugar != "none" else 0.0,
                enzyme_substrate_ratio=es_ratio_values[len(es_ratio_values) // 2] if es_ratio_values else 2.0,
            )

        for pH, temp, time_h, heat_t, sugar, es in itertools.product(
            ph_values, temp_values, time_values, heat_temp_values, sugar_types, es_ratio_values,
        ):
            try:
                sugar_enum = SugarType(sugar)
            except ValueError:
                sugar_enum = SugarType.NONE
            yield ProcessCondition(
                enzyme_sequence=enzyme_ids,
                pH=pH,
                temperature_c=temp,
                hydrolysis_time_h=time_h,
                heat_temperature_c=heat_t,
                heat_time_min=30.0 if heat_t else None,
                sugar_type=sugar_enum,
                sugar_pct=2.0 if sugar != "none" else 0.0,
                enzyme_substrate_ratio=es,
            )

    streams = [_combo_condition_stream(enzymes) for enzymes in enzyme_options]
    active = list(streams)
    while active and len(conditions) < max_runs:
        next_active = []
        for stream in active:
            if len(conditions) >= max_runs:
                next_active.append(stream)
                continue
            cond = next(stream, None)
            if cond is not None:
                conditions.append(cond)
                next_active.append(stream)
        active = next_active
    return conditions
