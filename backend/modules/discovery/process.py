"""
Process recommendation: which enzyme cascade, conditions, debittering and (for meaty/brothy
targets) Maillard heat step best release the discovered peptides while keeping bitterness,
toxicity and off-flavour low.

Everything is evaluated with the same stepwise hydrolysis model and screens used elsewhere
in the platform; the best candidates are then verified with a full simulation (safety gate,
Maillard, volatiles) and turned into a recipe. All outputs are predictions.
"""
from __future__ import annotations
import functools
import itertools
import random
import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

from core.discovery_schemas import (
    DiscoveredPeptide, DiscoveryRequest, ProcessMetrics, ProcessRecommendation,
)
from core.schemas import (
    DebitteringStrategy, FoodSource, ProcessCondition, RankedCondition, SimulationRequest,
    SugarType, TargetProfile, EnzymeID,
)
from modules.chemistry import maillard_mechanistic as mech_mod
from modules.discovery import scoring
from modules.discovery.selection import violated_constraint
from modules.hydrolysis.debittering import apply_debittering
from modules.hydrolysis.hydrolysis_engine import RawPeptide
from modules.hydrolysis.protease_rules import ProteaseRule, get_protease
from modules.hydrolysis.sequential_hydrolysis import run_sequential_hydrolysis
from modules.peptides.peptide_abundance import estimate_abundance

logger = logging.getLogger(__name__)

EXOPEPTIDASES = ("aminopeptidase_n", "carboxypeptidase_a", "carboxypeptidase_b")
BASE_TIME_H = 4.0
BASE_ES = 2.0
MAX_PROCESS_RESIDUES = 200_000
POOL_MAX_PEPTIDES = 3000


@dataclass
class ProcessContext:
    request: DiscoveryRequest
    proteins: List[Tuple[str, str]]
    rules: List[ProteaseRule]
    targets: List[DiscoveredPeptide]
    weights: Dict[str, float]
    flags: Dict[str, bool]
    source: FoodSource            # profiled copy
    warnings: List[str] = field(default_factory=list)
    diagnostics: List[dict] = field(default_factory=list)      # every evaluated process (for robustness analysis of the recommendation)
    _fast: Dict[str, scoring.PeptideScore] = field(default_factory=dict)

    @property
    def target_set(self) -> set:
        return {t.sequence for t in self.targets}

    def fast(self, seq: str) -> scoring.PeptideScore:
        s = self._fast.get(seq)
        if s is None:
            s = self._fast[seq] = scoring.fast_score(seq, self.source.composition.nucleotide_level)
        return s

    def desirability(self, seq: str) -> float:
        s = self.fast(seq)
        t = scoring.target_score(s.axes, self.weights)
        off = scoring.off_flavour_risk(s, self.flags.get("sulfur_ok", False))
        return max(0.0, min(1.0, t - 0.8 * off - 0.8 * s.toxicity))

    def is_good(self, seq: str) -> bool:
        s = self.fast(seq)
        c = self.request.constraints
        t = scoring.target_score(s.axes, self.weights)
        off = scoring.off_flavour_risk(s, self.flags.get("sulfur_ok", False))
        return violated_constraint(
            length=len(seq), mw=s.mw, target=t, bitter=s.bitter, hard_bitter=s.hard_bitter, off=off,
            tox=s.toxicity, allergen=s.allergen, confidence=1.0, n_releasing=1, known_labels=(), c=c,
        ) is None


# ─── cascade enumeration ────────────────────────────────────────────────────────

SINGLE_BONUS = 0.05          # a single enzyme is preferred unless a cocktail beats it by more than this objective margin
ACTIVE_MIN = 0.25            # every enzyme in a cocktail must reach this relative activity at the shared pH/temperature


def enumerate_processes(endos: Sequence[str], max_n: int, seed: int, allow_research: bool = False) -> List[List[str]]:
    """Candidate one-pot processes: every single endoprotease, then two-enzyme cocktails (endo+endo, endo+exopeptidase,
    endo+glutaminase). No sequential cascades: one vessel, one pH/temperature."""
    singles = [[e] for e in endos]
    pairs = [[a, b] for i, a in enumerate(endos) for b in endos[i + 1:]]
    endo_exo = [[e, x] for e in endos for x in EXOPEPTIDASES[:2]] if allow_research else []   # exopeptidases are tier 3
    endo_mod = [[e, "glutaminase"] for e in endos]
    rest = pairs + endo_exo + endo_mod
    keep = max(0, max(max_n, len(singles)) - len(singles))
    if len(rest) > keep:                       # a small budget samples the combinations fairly instead of keeping the first ones
        random.Random(seed).shuffle(rest)
    return singles + rest[:keep]


@functools.lru_cache(maxsize=4096)
def _compromise_cached(enzymes: Tuple[str, ...], temp_delta: float) -> Optional[Tuple[float, float]]:
    """Shared (pH, T) that maximises the lowest relative activity of the enzymes (then the sum); None if some enzyme
    would stay below ACTIVE_MIN, i.e. the enzymes are not compatible in one pot."""
    rules = [get_protease(e) for e in enzymes]
    best, key = None, (-1.0, -1.0)
    for ph in [2.0 + 0.25 * i for i in range(0, 33)]:
        for t in range(25, 81, 5):
            tt = min(80.0, max(20.0, t + temp_delta))
            a = [r.ph_activity_factor(ph) * r.temp_activity_factor(tt) for r in rules]
            k = (min(a), sum(a))
            if k > key:
                key, best = k, (round(ph, 2), float(tt))
    return best if key[0] >= ACTIVE_MIN else None


def _compromise(enzymes: Sequence[str], temp_delta: float = 0.0) -> Optional[Tuple[float, float]]:
    return _compromise_cached(tuple(sorted(enzymes)), float(temp_delta))


def _make_condition(enzymes: Sequence[str], time_h: float, es: float, temp_delta: float = 0.0) -> Optional[ProcessCondition]:
    n = len(enzymes)
    if n == 1:
        r = get_protease(enzymes[0])
        ph, t = float(r.ph_optimum), min(80.0, max(20.0, float(r.temp_optimum_c) + temp_delta))
        mode = "single"
    else:
        comp = _compromise(enzymes, temp_delta)
        if comp is None:
            return None
        ph, t = comp
        mode = "cocktail"
    return ProcessCondition(
        mode=mode, enzyme_sequence=[EnzymeID(e) for e in enzymes], pH=round(ph, 2), temperature_c=round(t, 1),
        step_pH=None, step_temperature_c=None, hydrolysis_time_h=time_h, enzyme_substrate_ratio=es,
    )


# ─── evaluation ────────────────────────────────────────────────────────────────

@dataclass
class Evaluated:
    enzymes: List[str]
    condition: ProcessCondition
    pool: List[RawPeptide]
    raw: Dict[str, float]
    released: List[str]
    objective: float = 0.0


def _simulate_pool(ctx: ProcessContext, cond: ProcessCondition) -> Tuple[List[RawPeptide], float]:
    enzymes = [e.value for e in cond.enzyme_sequence]
    seq = run_sequential_hydrolysis(
        [f">{n}\n{s}" for n, s in ctx.proteins], enzymes,
        pH=cond.pH, temperature_c=cond.temperature_c, time_h=cond.hydrolysis_time_h,
        max_peptides=POOL_MAX_PEPTIDES, enzyme_substrate_ratio=cond.enzyme_substrate_ratio,
        step_pH=cond.step_pH, step_temperature_c=cond.step_temperature_c,
        step_enzyme_substrate_ratio=cond.step_enzyme_substrate_ratio, step_time_h=cond.step_time_h,
        simultaneous=(cond.mode == "cocktail"),
    )
    pool = estimate_abundance(
        seq.peptides, enzymes, cond.pH, cond.temperature_c, cond.hydrolysis_time_h,
        enzyme_substrate_ratio=cond.enzyme_substrate_ratio,
        step_pH=cond.step_pH, step_temperature_c=cond.step_temperature_c,
    )
    pw = getattr(ctx.source, "protein_weights", None)
    if pw:
        share = protein_shares([n for n, _ in ctx.proteins], pw)
        top = max(share.values()) or 1.0
        for p in pool:
            p.abundance = round(p.abundance * share.get(p.parent_protein, share.get(p.parent_protein.rsplit("_", 1)[0], 0.0)) / top, 4)
    return pool, seq.dh_pct


def protein_shares(names: List[str], weights: Dict[str, float]) -> Dict[str, float]:
    """Mass share of every protein: the first matching key (case-insensitive substring of the header) wins; unmatched proteins split the remainder equally."""
    keys = [(k.lower(), float(v)) for k, v in weights.items()]
    share: Dict[str, float] = {}
    for n in names:
        for k, v in keys:
            if k in n.lower():
                share[n] = v
                break
    rest = [n for n in names if n not in share]
    if rest:
        left = max(0.0, 1.0 - sum(share.values())) / len(rest)
        share.update({n: left for n in rest})
    return share


def _metrics_raw(ctx: ProcessContext, pool: List[RawPeptide], dh: float) -> Tuple[Dict[str, float], List[str]]:
    total = sum(p.abundance for p in pool)
    if total <= 0:
        return ({"share": 0.0, "abs": 0.0, "good": 0.0, "desir": 0.0, "bitter": 0.0, "toxic": 0.0, "dh": dh}, [])
    targets = ctx.target_set
    t_abs = good = desir = bitter = toxic = 0.0
    released: Dict[str, float] = {}
    for p in pool:
        a = p.abundance
        fs = ctx.fast(p.sequence)
        if p.sequence in targets:
            t_abs += a
            released[p.sequence] = released.get(p.sequence, 0.0) + a
        if ctx.is_good(p.sequence):
            good += a
        desir += a * ctx.desirability(p.sequence)
        bitter += a * fs.bitter
        if fs.toxicity >= ctx.request.constraints.max_toxicity_risk and fs.toxicity > 0:
            toxic += a
    rel = [s for s, _ in sorted(released.items(), key=lambda kv: -kv[1])]
    return ({"share": t_abs / total, "abs": t_abs, "good": good / total, "desir": desir / total,
             "bitter": bitter / total, "toxic": toxic / total, "dh": dh}, rel)


TIER_COST = {1: 1.0, 2: 3.0, 3: 10.0}      # assumed relative price ratios between tiers (not quotes)
COST_REF = 20.0                            # cost index at which the penalty saturates (a tier-1 enzyme at 2 % costs 2, a tier-2 one 6)


def cost_index(cond: ProcessCondition) -> Tuple[float, int]:
    """(relative enzyme cost, highest tier) of a condition: sum of tier weight x E/S over the steps."""
    total, top = 0.0, 1
    n = max(1, len(cond.enzyme_sequence))
    for i, e in enumerate(cond.enzyme_sequence):
        tier = int(get_protease(e.value).cost_tier)
        if cond.mode == "cocktail":
            es = cond.enzyme_substrate_ratio / n        # the total dose is shared between the enzymes of the cocktail
        else:
            es = (cond.step_enzyme_substrate_ratio[i] if cond.step_enzyme_substrate_ratio and i < len(cond.step_enzyme_substrate_ratio)
                  else cond.enzyme_substrate_ratio)
        total += TIER_COST.get(tier, 3.0) * es
        top = max(top, tier)
    return total, top


def _cost_penalty(ctx, cond: ProcessCondition) -> float:
    return ctx.request.enzyme_cost_weight * min(1.0, cost_index(cond)[0] / COST_REF)


def _objective(raw: Dict[str, float], norm: Dict[str, float]) -> float:
    share_rel = min(1.5, raw["share"] / norm["share"]) if norm["share"] > 0 else 0.0
    abs_rel = min(1.5, raw["abs"] / norm["abs"]) if norm["abs"] > 0 else 0.0
    return round(0.30 * share_rel + 0.20 * abs_rel + 0.20 * raw["good"] + 0.20 * raw["desir"]
                 - 0.25 * raw["bitter"] - 0.15 * raw["toxic"] - raw.get("cost_pen", 0.0), 4)


def _evaluate(ctx: ProcessContext, cond: ProcessCondition) -> Evaluated:
    pool, dh = _simulate_pool(ctx, cond)
    raw, released = _metrics_raw(ctx, pool, dh)
    raw["cost_pen"] = _cost_penalty(ctx, cond)
    return Evaluated([e.value for e in cond.enzyme_sequence], cond, pool, raw, released)


def _to_metrics(ev: Evaluated) -> ProcessMetrics:
    r = ev.raw
    return ProcessMetrics(
        target_yield=round(r["share"], 5), n_targets_released=len(ev.released),
        pool_desirability=round(r["desir"], 4), pool_bitter=round(r["bitter"], 4),
        pool_toxic_share=round(r["toxic"], 4), degree_of_hydrolysis=round(r["dh"], 2),
        objective=ev.objective, released_targets=ev.released[:15],
        enzyme_cost_index=round(cost_index(ev.condition)[0], 2), max_cost_tier=cost_index(ev.condition)[1],
    )


# ─── debittering ───────────────────────────────────────────────────────────────

def _choose_debittering(ctx: ProcessContext, best: Evaluated, norm: Dict[str, float]) -> Tuple[Evaluated, str]:
    """One-pot process: there is no separate exopeptidase or membrane (ultrafiltration) step. Bitterness is controlled by
    the choice of enzyme(s); an exopeptidase can only enter as a member of the cocktail."""
    note = (f"No separate debittering step (single vessel, no ultrafiltration or sequential trimming): predicted pool "
            f"bitterness is {best.raw['bitter']:.2f} with this enzyme choice.")
    return best, note


# ─── Maillard heat step (meaty / brothy targets) ───────────────────────────────

def _pool_aa_composition(pool: List[RawPeptide]) -> Dict[str, float]:
    counts = {aa: 0.0 for aa in "ACDEFGHIKLMNPQRSTVWY"}
    total = 0.0
    for p in pool:
        for aa in p.sequence:
            if aa in counts:
                counts[aa] += p.abundance
                total += p.abundance
    return {aa: (v / total if total else 0.0) for aa, v in counts.items()}


def _choose_heat(ctx: ProcessContext, ev: Evaluated) -> Tuple[ProcessCondition, str, Optional[dict]]:
    """Pick a post-hydrolysis Maillard step (temperature, time, sugar) for meaty / brothy targets.

    Both Maillard models must agree the step is safe (rule-based gate AND mechanistic ODE with real-unit
    acrylamide / HMF / CML / lysine loss), and the flavour index comes from the compound-level aroma classes of the
    mechanistic model driven by the actual hydrolysate (peptide-pool amino acids, free amines, Cys/Met)."""
    from modules.chemistry.contaminant_risk import compute_contaminant_risk
    from modules.chemistry.lox_off_flavour import compute_lox_risk
    from modules.chemistry.maillard_kinetics import compute_maillard
    from modules.safety.safety_gate import evaluate_safety
    from modules.chemistry.volatile_predictor import predict_volatiles

    comp = ctx.source.composition
    st = ctx.source.source_type.value
    aa = _pool_aa_composition(ev.pool)
    tot = sum(p.abundance for p in ev.pool) or 1.0
    mean_len = sum(len(p.sequence) * p.abundance for p in ev.pool) / tot if ev.pool else 300.0
    lox = compute_lox_risk(st, comp.fat_pct, comp.lox_risk, moisture_pct=comp.moisture_pct)

    def flavour(m) -> float:
        a = m.aroma if m is not None else {}
        return (0.45 * a.get("meaty", 0) + 0.20 * a.get("brothy", 0) + 0.15 * a.get("roasted", 0)
                + 0.05 * a.get("caramel", 0) - 0.55 * a.get("burnt", 0) - 0.15 * a.get("sulfury", 0)
                - 0.10 * a.get("malty", 0))

    def run(temp, time_min, sugar, pct):
        m = mech_mod.simulate(
            temp, time_min, water_activity=0.6, pH=ev.condition.pH, protein_pct=comp.protein_pct,
            lysine_mg_g_protein=comp.lysine_mg_g, asparagine_mg_g=comp.asparagine_mg_g,
            native_reducing_sugar_pct=comp.reducing_sugar_pct, added_sugar_type=sugar, added_sugar_pct=pct,
            mean_peptide_length=mean_len, aa_composition=aa, cysteine_mg_g_protein=comp.cysteine_mg_g,
            methionine_mg_g_protein=comp.methionine_mg_g)
        h = compute_maillard(
            temperature_c=temp, time_min=time_min, water_activity=0.6, sugar_type=sugar, sugar_pct=pct,
            asparagine_mg_g=comp.asparagine_mg_g, lysine_mg_g=comp.lysine_mg_g, cysteine_mg_g=comp.cysteine_mg_g,
            methionine_mg_g=comp.methionine_mg_g, pH=ev.condition.pH, protein_pct=comp.protein_pct,
            native_reducing_sugar_pct=comp.reducing_sugar_pct)
        v = predict_volatiles(aa, h, st, lox["lox_activity"], "roasted_meaty")
        contam = compute_contaminant_risk(h, False, comp.fat_pct, comp.salt_pct, temp, time_min, st)
        sp = evaluate_safety(h, contam, lox, v)
        return m, h, sp

    base = 0.0
    best = (base, None)
    for temp, tmin, sugar, pct in itertools.product(
            (100.0, 110.0, 120.0, 130.0, 140.0, 150.0), (10.0, 20.0, 30.0, 45.0, 60.0, 90.0, 120.0),
            ("ribose", "xylose", "glucose"), (1.0, 2.0)):
        m, h, sp = run(temp, tmin, sugar, pct)
        if m is None or sp.blocked:
            continue
        if (m.risks["acrylamide"] >= 0.4 or m.risks["hmf"] >= 0.5 or m.risks["cml"] >= 0.5
                or m.lysine_retention < 0.7 or h.acrylamide_risk >= 0.4 or h.cml_age_risk >= 0.5
                or h.hmf_risk >= 0.5 or m.aroma.get("burnt", 0) > 0.3):
            continue
        f = flavour(m)
        if f > best[0]:
            best = (f, (temp, tmin, sugar, pct, m))
    if best[1] is None or best[0] < base + 0.03:
        return ev.condition, ("No Maillard heat step is predicted to help within the safety limits (mechanistic "
                              "acrylamide risk < 0.4 [≈ 150 µg/kg], HMF < 0.5, CML < 0.5, lysine retention ≥ 70 %, "
                              "not burnt, and the rule-based gate agrees); skip heating to avoid contaminants."), None
    temp, tmin, sugar, pct, m = best[1]
    cond = ev.condition.model_copy(update={
        "heat_temperature_c": temp, "heat_time_min": tmin, "sugar_type": SugarType(sugar), "sugar_pct": pct})
    top = [c for c in m.compounds if c["class"] in ("meaty", "brothy", "roasted")][:3]
    key = ", ".join(c["name"] for c in top) or "none"
    edge = ""
    if temp >= 150.0 or tmin >= 120.0:
        edge = (" The optimum sits at the edge of the searched range (≤ 150 °C, ≤ 120 min); start lower and measure.")
    note = (
        f"Post-hydrolysis heat {temp:.0f} °C × {tmin:.0f} min with {pct:.0f} % {sugar}: predicted aroma meaty "
        f"{m.aroma.get('meaty', 0):.2f}, brothy {m.aroma.get('brothy', 0):.2f}, roasted {m.aroma.get('roasted', 0):.2f}, "
        f"burnt {m.aroma.get('burnt', 0):.2f}; key odorants (by odour activity): {key}. Mechanistic safety estimate: "
        f"acrylamide ≈ {m.acrylamide_ug_kg:.0f} µg/kg, HMF ≈ {m.hmf_mg_kg:.1f} mg/kg, CML ≈ {m.cml_mg_kg:.1f} mg/kg, "
        f"lysine retention {m.lysine_retention:.0%}. Validate by GC-O / GC-MS and LC-MS/MS." + edge)
    md = m.to_dict()
    md["inputs"] = dict(
        water_activity=0.6, pH=ev.condition.pH, protein_pct=comp.protein_pct, lysine_mg_g_protein=comp.lysine_mg_g,
        asparagine_mg_g=comp.asparagine_mg_g, native_reducing_sugar_pct=comp.reducing_sugar_pct, added_sugar_type=sugar,
        added_sugar_pct=pct, mean_peptide_length=round(mean_len, 3), aa_composition={k: round(v, 5) for k, v in aa.items()},
        cysteine_mg_g_protein=comp.cysteine_mg_g, methionine_mg_g_protein=comp.methionine_mg_g,
        chosen=dict(temperature_c=temp, time_min=tmin))
    return cond, note, md



# ─── extra analyses for the report ────────────────────────────────────────────

def _objective_of(ctx: ProcessContext, cond: ProcessCondition, norm: Dict[str, float]) -> Optional[float]:
    """Process objective of a condition INCLUDING its debittering step (same as the recommendation)."""
    try:
        ev = _evaluate(ctx, cond)
        pool = ev.pool
        strat = cond.debittering_strategy
        if strat != DebitteringStrategy.NONE:
            pool = apply_debittering(pool, strat.value, mw_cutoff_da=cond.fractionation_cutoff_da or 1000.0).modified_peptides
        raw, _ = _metrics_raw(ctx, pool, ev.raw["dh"])
        raw["cost_pen"] = _cost_penalty(ctx, cond)
        return _objective(raw, norm)
    except Exception:
        return None


def _shifted(cond: ProcessCondition, d_ph: float = 0.0, d_t: float = 0.0, time_h: Optional[float] = None,
             es: Optional[float] = None) -> ProcessCondition:
    clip = lambda v, lo, hi: float(min(hi, max(lo, v)))
    upd: Dict[str, object] = {"pH": clip(cond.pH + d_ph, 2.0, 11.0), "temperature_c": clip(cond.temperature_c + d_t, 20.0, 80.0)}
    if cond.step_pH:
        upd["step_pH"] = [clip(x + d_ph, 2.0, 11.0) for x in cond.step_pH]
    if cond.step_temperature_c:
        upd["step_temperature_c"] = [clip(x + d_t, 20.0, 80.0) for x in cond.step_temperature_c]
    if time_h is not None:
        upd["hydrolysis_time_h"] = time_h
    if es is not None:
        upd["enzyme_substrate_ratio"] = es
    return cond.model_copy(update=upd)


def design_space(ctx: ProcessContext, cond: ProcessCondition, norm: Dict[str, float]) -> Optional[Dict]:
    """Robustness of the recommended process: objective over (ΔpH × ΔT applied to every step) and (total time × E/S)."""
    d_ph = [-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5]
    d_t = [-10.0, -5.0, 0.0, 5.0, 10.0]
    times = [1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0]
    ess = [0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0]
    A = [[_objective_of(ctx, _shifted(cond, a, b), norm) for a in d_ph] for b in d_t]
    B = [[_objective_of(ctx, _shifted(cond, time_h=t, es=e), norm) for t in times] for e in ess]
    base = _objective_of(ctx, cond, norm)
    if base is None:
        return None
    return {"delta_pH": d_ph, "delta_T": d_t, "ph_temp": A, "times": times, "es": ess, "time_es": B, "base_objective": base,
            "base": {"pH": cond.pH, "temperature_c": cond.temperature_c, "time_h": cond.hydrolysis_time_h,
                     "es": cond.enzyme_substrate_ratio}}


def step_stats(ctx: ProcessContext, cond: ProcessCondition) -> Optional[List[Dict]]:
    """Per-step statistics of the peptide pool (count, target peptides present, constraint-passing share, bitter share)."""
    try:
        enzymes = [e.value for e in cond.enzyme_sequence]
        res = run_sequential_hydrolysis(
            [f">{n}\n{s}" for n, s in ctx.proteins], enzymes, pH=cond.pH, temperature_c=cond.temperature_c,
            time_h=cond.hydrolysis_time_h, max_peptides=POOL_MAX_PEPTIDES, enzyme_substrate_ratio=cond.enzyme_substrate_ratio,
            step_pH=cond.step_pH, step_temperature_c=cond.step_temperature_c,
            step_enzyme_substrate_ratio=cond.step_enzyme_substrate_ratio, step_time_h=cond.step_time_h, record_pools=True,
            simultaneous=(cond.mode == "cocktail"))
    except Exception:
        return None
    out, cum = [], 0.0
    targets = ctx.target_set
    for i, pool in enumerate(res.step_pools):
        tot = sum(a for _, a in pool) or 1.0
        n_t = len({s for s, _ in pool if s in targets})
        good = sum(a for s, a in pool if ctx.is_good(s)) / tot
        bit = sum(a * ctx.fast(s).bitter for s, a in pool) / tot
        mean_len = sum(len(s) * a for s, a in pool) / tot
        sr = res.step_results[i] if i < len(res.step_results) else None
        out.append({"step": i + 1, "enzyme": (" + ".join(enzymes) if cond.mode == "cocktail" else (enzymes[i] if i < len(enzymes) else "")), "n_peptides": len(pool),
                    "n_target": n_t, "good_share": round(good, 4), "bitter_share": round(bit, 4),
                    "mean_length": round(mean_len, 2), "step_dh": sr.dh_pct if sr else None})
    # cumulative DH exactly as the cascade model combines steps
    for r in out:
        d = r["step_dh"] or 0.0
        cum = min(85.0, cum + d * (1.0 - cum / 100.0)) if r["step"] > 1 else d
        r["dh_cumulative"] = round(cum, 2)
    return out


# ─── off-flavour guidance ──────────────────────────────────────────────────────

def off_flavour_guidance(ctx: ProcessContext) -> List[str]:
    from modules.chemistry.lox_off_flavour import compute_lox_risk
    comp = ctx.source.composition
    st = ctx.source.source_type.value
    notes: List[str] = []
    raw = compute_lox_risk(st, comp.fat_pct, comp.lox_risk, moisture_pct=comp.moisture_pct)
    heated = compute_lox_risk(st, comp.fat_pct, comp.lox_risk, heat_pretreatment=True, moisture_pct=comp.moisture_pct)
    if raw["beany_risk"] > 0.25:
        notes.append(
            f"Beany/grassy (LOX) off-notes: predicted beany risk {raw['beany_risk']:.2f} → "
            f"{heated['beany_risk']:.2f} with a heat pretreatment (blanch / 85–95 °C, ~10 min) BEFORE "
            "hydrolysis to inactivate lipoxygenase; keep fat low and avoid oxygen/light during hydrolysis.")
    notes.append("Bitterness: the shortlist excludes bitter peptides outright; the recommended one-pot processes control "
                 "bitterness through the choice of enzyme(s) (no ultrafiltration or sequential trimming step).")
    notes.append("Use enzymatic hydrolysis only — acid hydrolysis forms 3-MCPD and is blocked by the safety gate.")
    notes.append("Avoid excessive heat: burnt / acrylamide / CML risks rise steeply above ~140 °C with reducing sugars.")
    if not ctx.flags.get("sulfur_ok"):
        notes.append("Met/Cys-rich peptides are penalised for this target (sulfurous off-notes); they are "
                     "preferred only for meaty / brothy targets.")
    return notes


# ─── verification (full simulation + recipe) ───────────────────────────────────

def _target_profile_for(weights: Dict[str, float]) -> TargetProfile:
    w = weights
    if w.get("meaty", 0) >= 0.3:
        return TargetProfile.ROASTED_MEATY
    if w.get("kokumi", 0) + w.get("mouthfulness", 0) >= 0.6 and w.get("umami", 0) < 0.3:
        return TargetProfile.KOKUMI_MOUTHFULNESS
    if w.get("umami", 0) >= 0.7:
        return TargetProfile.CLEAN_UMAMI
    if w.get("umami", 0) > 0 and w.get("kokumi", 0) > 0:
        return TargetProfile.KOKUMI_UMAMI_RICH
    return TargetProfile.BALANCED_SAVOURY


def _verify(ctx: ProcessContext, rec: ProcessRecommendation) -> None:
    from modules.optimisation.objective_functions import compute_objective
    from modules.recipe.recipe_builder import build_recipe
    from pipeline.savoury_twin_pipeline import run_simulation

    tp = _target_profile_for(ctx.weights)
    try:
        sim = run_simulation(SimulationRequest(
            source=ctx.source.model_copy(deep=True), condition=rec.condition, target_profile=tp,
            max_peptides=200, gpu_backend_mode=ctx.request.gpu_backend_mode,
            run_docking=ctx.request.run_docking_verification))
    except Exception as exc:
        rec.warnings.append(f"Full verification simulation failed: {exc}")
        return
    present = [p.sequence for p in sim.peptides if p.sequence in ctx.target_set]
    rec.verified = True
    rec.verified_summary = {
        "taste_profile": {k: getattr(sim.taste_profile, k) for k in
                          ("kokumi", "umami", "bitter", "sweet", "mouthfulness", "brothy", "roasted", "beany", "burnt")},
        "safety_grade": sim.safety_profile.safety_grade.value,
        "safety_blocked": sim.safety_profile.blocked,
        "safety_flags": sim.safety_profile.safety_flags[:6],
        "block_reasons": sim.safety_profile.block_reasons,
        "degree_of_hydrolysis": sim.degree_of_hydrolysis,
        "targets_present_in_top_200": present[:15],
        "scoring_backend": sim.scoring_backend,
    }
    if sim.safety_profile.blocked:
        rec.warnings.append("BLOCKED by the safety gate: " + "; ".join(sim.safety_profile.block_reasons))
        return
    try:
        obj = compute_objective(sim.taste_profile, sim.safety_profile, sim.volatile_profile,
                                target_profile=tp.value,
                                peptide_yield=min(1.0, sim.degree_of_hydrolysis / 100.0))
        rc = RankedCondition(
            rank=rec.rank, condition=rec.condition, objective_score=obj,
            predicted_taste=sim.taste_profile, predicted_safety=sim.safety_profile,
            explanation=rec.rationale, recommended=True)
        rec.recipe = build_recipe(rc, sim, source_name=ctx.source.name,
                                  source_type=ctx.source.source_type.value, target_profile=tp.value)
    except Exception as exc:
        rec.warnings.append(f"Recipe could not be built: {exc}")


# ─── orchestration ─────────────────────────────────────────────────────────────

def recommend_processes(ctx: ProcessContext) -> List[ProcessRecommendation]:
    req = ctx.request
    if not ctx.targets:
        ctx.warnings.append("No target peptides passed the constraints, so no process was optimised.")
        return []
    if sum(len(s) for _, s in ctx.proteins) > MAX_PROCESS_RESIDUES:
        ctx.warnings.append("Very large protein set: the process search runs on all proteins and may be slow.")

    endos = [r.id for r in ctx.rules]
    candidates = enumerate_processes(endos, req.max_cascades, req.seed, req.allow_research_grade_enzymes)

    stage1: List[Evaluated] = []
    for enz in candidates:
        try:
            cond0 = _make_condition(enz, BASE_TIME_H, BASE_ES)
            if cond0 is None:
                continue                      # enzymes incompatible at one shared pH/temperature
            stage1.append(_evaluate(ctx, cond0))
        except Exception as exc:
            logger.warning(f"process {enz} failed: {exc}")
    if not stage1:
        ctx.warnings.append("No enzyme process could be evaluated.")
        return []

    norm = {"share": max(e.raw["share"] for e in stage1) or 1.0, "abs": max(e.raw["abs"] for e in stage1) or 1.0}
    for e in stage1:
        e.objective = _objective(e.raw, norm)
    stage1.sort(key=lambda e: -e.objective)

    def refine(top: Evaluated) -> Evaluated:
        best_local = top
        for time_h, es, dT in itertools.product((2.0, 4.0, 6.0, 8.0), (1.0, 2.0, 4.0), (-5.0, 0.0, 5.0)):
            try:
                cond1 = _make_condition(top.enzymes, time_h, es, dT)
                if cond1 is None:
                    continue
                ev = _evaluate(ctx, cond1)
            except Exception:
                continue
            ev.objective = _objective(ev.raw, norm)
            if ev.objective > best_local.objective:
                best_local = ev
        return best_local

    singles = [e for e in stage1 if len(e.enzymes) == 1]
    cocktails = [e for e in stage1 if len(e.enzymes) > 1]
    refined = [refine(t) for t in singles[:4]] + [refine(t) for t in cocktails[:4]]

    # grow the best cocktails by one more enzyme (another endoprotease, or the deamidating / gamma-glutamyl modifier)
    w = ctx.weights
    extras: List[str] = []
    if w.get("umami", 0) + w.get("brothy", 0) + w.get("meaty", 0) >= 0.3:
        extras.append("glutaminase")
    if w.get("kokumi", 0) + w.get("mouthfulness", 0) >= 0.3:
        extras.append("ggt")
    if not req.allow_research_grade_enzymes:
        extras = [x for x in extras if get_protease(x).cost_tier < 3]
    for top in sorted(refined, key=lambda e: -e.objective)[:3]:
        for add in [x for x in endos + extras if x not in top.enzymes][:12]:
            c = top.condition
            try:
                cond2 = _make_condition(top.enzymes + [add], c.hydrolysis_time_h, c.enzyme_substrate_ratio)
                if cond2 is None:
                    continue
                ev = _evaluate(ctx, cond2)
            except Exception:
                continue
            ev.objective = _objective(ev.raw, norm)
            if ev.objective > top.objective + 0.01:
                refined.append(ev)

    # single enzyme preferred: a cocktail must beat the best single by SINGLE_BONUS to rank first
    def score(e: Evaluated) -> float:
        return e.objective + (SINGLE_BONUS if len(e.enzymes) == 1 else 0.0)
    def _diag(e: Evaluated, stage: str) -> dict:
        c = e.condition
        n = max(1, len(e.enzymes))
        return {"enzymes": e.enzymes, "mode": c.mode, "stage": stage, "pH": c.pH, "temperature_c": c.temperature_c, "time_h": c.hydrolysis_time_h,
                "es_total": c.enzyme_substrate_ratio, "objective": e.objective, "objective_no_cost": round(e.objective + e.raw.get("cost_pen", 0.0), 4),
                "cost_index": round(cost_index(c)[0], 3), "max_tier": cost_index(c)[1], "n_targets": len(e.released),
                "tier_dose": [[int(get_protease(x).cost_tier), round(c.enzyme_substrate_ratio / n, 4)] for x in e.enzymes]}
    seen_d = set()
    for stage, evs in (("refined", refined), ("stage1", stage1)):
        for e in sorted(evs, key=lambda x: -(x.objective + x.raw.get("cost_pen", 0.0)))[:80]:
            key = (tuple(sorted(e.enzymes)), round(e.condition.enzyme_substrate_ratio, 2), round(e.condition.hydrolysis_time_h, 2), round(e.condition.temperature_c, 1))
            if key not in seen_d:
                seen_d.add(key)
                ctx.diagnostics.append(_diag(e, stage))
    refined.sort(key=lambda e: -score(e))
    unique: List[Evaluated] = []
    seen = set()
    for ev in refined:
        key = tuple(sorted(ev.enzymes))
        if key not in seen:
            seen.add(key)
            unique.append(ev)
    chosen = unique[:3]
    if not any(len(e.enzymes) == 1 for e in chosen):
        best_single = next((e for e in unique if len(e.enzymes) == 1), None)
        if best_single is not None:
            chosen = chosen[:2] + [best_single]
    best_single_obj = max((e.objective for e in unique if len(e.enzymes) == 1), default=None)

    recs: List[ProcessRecommendation] = []
    for rank, ev in enumerate(chosen, 1):
        ev2, deb_note = _choose_debittering(ctx, ev, norm)
        cond = ev2.condition
        heat_note = ""
        heat_mech = None
        if ctx.flags.get("wants_heat"):
            cond, heat_note, heat_mech = _choose_heat(ctx, ev2)
        warns = []
        exp = [e for e in ev2.enzymes if get_protease(e).cost_tier >= 3]
        if exp:
            warns.append("Uses research-grade / very expensive enzyme(s) " + ", ".join(exp) + ": "
                         + "; ".join(get_protease(e).cost_note for e in exp) + ". Check availability and price before relying on this route.")
        if len(ev2.enzymes) == 1:
            how = f"{ev2.enzymes[0]} alone (pH {cond.pH}, {cond.temperature_c} °C)"
        else:
            how = f"one-pot cocktail {' + '.join(ev2.enzymes)} (shared pH {cond.pH}, {cond.temperature_c} °C)"
            if best_single_obj is not None:
                gain = ev2.objective - best_single_obj
                if gain > SINGLE_BONUS:
                    warns.append(f"Cocktail chosen over a single enzyme: the process objective is {gain:+.2f} better than the best single enzyme "
                                 f"(a single enzyme is preferred unless a cocktail wins by more than {SINGLE_BONUS:.2f}).")
                else:
                    warns.append(f"Alternative cocktail: its objective differs by {gain:+.2f} from the best single enzyme, which is preferred "
                                 f"unless a cocktail wins by more than {SINGLE_BONUS:.2f}.")
        rationale = (
            f"{how}; {cond.hydrolysis_time_h} h, E/S {cond.enzyme_substrate_ratio} %. "
            f"Predicted to release {len(ev2.released)}/{len(ctx.targets)} selected peptides "
            f"(share of hydrolysate {ev2.raw['share']*100:.2f} %), pool bitterness {ev2.raw['bitter']:.2f}, "
            f"DH ≈ {ev2.raw['dh']:.0f} %.")
        recs.append(ProcessRecommendation(
            rank=rank, enzymes=ev2.enzymes, condition=cond, metrics=_to_metrics(ev2),
            debittering_note=deb_note, heat_note=heat_note, maillard=heat_mech,
            off_flavour_notes=[], rationale=rationale, warnings=warns,
            step_stats=step_stats(ctx, cond),
            design_space=design_space(ctx, cond, norm) if rank == 1 else None))

    for rec in recs[: req.verify_top_processes]:
        _verify(ctx, rec)
    return recs
