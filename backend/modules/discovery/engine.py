"""
Peptide discovery engine.

complex protein(s) ──► candidate peptides (all windows or digests, with enzyme-release
analysis) ──► fast rule tier on everything ──► deep ML tier on the shortlist ──► hard
constraints (bitter / off-flavour / toxicity / allergen / length / releasability) ──► rank,
de-duplicate, Pareto ──► process search (enzymes, conditions, debittering, Maillard heat)
──► full-simulation verification + recipe.
"""
from __future__ import annotations
import csv
import io
import logging
from typing import Dict, List, Tuple

from core.discovery_schemas import (
    TASTE_AXES, DiscoveredPeptide, DiscoveryRequest, DiscoveryResult, ExcludedSummary,
)
from modules.discovery import background, knowledge, scoring
from modules.discovery.candidates import (
    Candidate, build_candidates, cascade_releases, parse_proteins, resolve_enzymes,
)
from modules.discovery.process import ProcessContext, off_flavour_guidance, recommend_processes
from modules.discovery.selection import ExclusionLog, pareto_flags, remove_redundant, violated_constraint
from modules.discovery.targets import resolve_target
from modules.peptides.peptide_features import compute_features
from modules.taste.multitaste_model import get_scoring_backend

logger = logging.getLogger(__name__)

MAX_RESIDUES = 500_000   # keeps the all-windows universe and the cascade search interactive


def _prior(fast: Dict[str, scoring.PeptideScore], weights: Dict[str, float], sulfur_ok: bool):
    def prior(seq: str) -> float:
        s = fast[seq]
        t = scoring.target_score(s.axes, weights)
        return t - 0.5 * scoring.off_flavour_risk(s, sulfur_ok) - 0.5 * s.toxicity
    return prior


def _shortlist(cands: Dict[str, Candidate], fast: Dict[str, scoring.PeptideScore],
               weights: Dict[str, float], sulfur_ok: bool, limit: int, pool: List[str] | None = None) -> List[str]:
    prior = _prior(fast, weights, sulfur_ok)

    chosen: Dict[str, None] = {}
    active_axes = [a for a in TASTE_AXES if weights.get(a, 0) > 0]
    per_axis = max(5, limit // (2 * max(1, len(active_axes))))
    seqs = list(pool) if pool else list(cands)
    for axis in active_axes:
        for seq in sorted(seqs, key=lambda q: -fast[q].axes[axis])[:per_axis]:
            chosen[seq] = None
    # literature-reported taste peptides always get the deep tier
    for seq in seqs:
        labels, _ = knowledge.lookup(seq)
        if any(l in active_axes or (l == "kokumi" and "mouthfulness" in active_axes) for l in labels):
            chosen[seq] = None
    for seq in sorted(seqs, key=lambda q: -prior(q)):
        if len(chosen) >= limit:
            break
        chosen[seq] = None
    return list(chosen)[: max(limit, len(chosen))]


def _rationale(seq: str, ps: scoring.PeptideScore, weights: Dict[str, float], cand: Candidate,
               labels: List[str]) -> str:
    feats = compute_features(seq)
    bits: List[str] = []
    contrib = sorted(((a, weights[a] * ps.axes[a]) for a in weights), key=lambda x: -x[1])
    bits.append("drivers: " + ", ".join(f"{a} {ps.axes[a]:.2f}" for a, _ in contrib[:2]))
    if seq[0] in "DE":
        bits.append(f"acidic N-terminus ({seq[0]})")
    if feats.acidic_fraction >= 0.5:
        bits.append(f"{feats.acidic_fraction:.0%} acidic residues")
    if feats.gamma_glu_like:
        bits.append("γ-Glu-like motif")
    if feats.glutathione_like:
        bits.append("glutathione-like motif")
    if ps.sulfur > 0.3:
        bits.append("Cys/Met present")
    bits.append(f"bitter {ps.bitter:.2f}")
    if cand.releasing:
        best = min(cand.releasing.items(), key=lambda kv: kv[1])
        bits.append(f"released by {', '.join(sorted(cand.releasing))} (best {best[0]}, {best[1]} missed)")
    elif cand.cascades:
        best = min(cand.cascades.items(), key=lambda kv: kv[1])
        bits.append(f"released by cascade {best[0]} ({best[1]} missed)")
    else:
        bits.append("no listed enzyme or endo→exo cascade releases it exactly (synthesis-only)")
    if labels:
        bits.append("literature: " + "/".join(labels))
    return "; ".join(bits)


def discover_peptides(req: DiscoveryRequest) -> DiscoveryResult:
    from pipeline.savoury_twin_pipeline import ensure_models
    from modules.source_profiler.source_profiler import profile_source

    ensure_models()
    weights, flags = resolve_target(req.target, req.taste_weights)
    sulfur_ok = bool(flags.get("sulfur_ok"))
    c = req.constraints
    source = profile_source(req.source.model_copy(deep=True))
    comp = source.composition

    proteins = parse_proteins(source.fasta_sequences)
    if not proteins and not source.peptide_list:
        raise ValueError("Provide at least one protein sequence (fasta_sequences) or peptides (peptide_list).")
    rules = resolve_enzymes(req.enzymes)
    n_res = sum(len(q) for _, q in proteins)
    if n_res > MAX_RESIDUES:
        raise ValueError(
            f"Input has {n_res:,} residues (limit {MAX_RESIDUES:,}). Split the proteome, pre-select the proteins of "
            "interest (e.g. the abundant storage proteins), or run scripts/discover_peptides.py per chunk.")

    cands, mode = build_candidates(
        proteins, rules, c.min_length, c.max_length, req.max_missed_cleavages,
        direct_peptides=source.peptide_list,
    )
    if not cands:
        raise ValueError("No candidate peptides could be generated (sequence shorter than min_length?).")

    # fast tier on the whole universe
    fast = {seq: scoring.fast_score(seq, comp.nucleotide_level) for seq in cands}
    cut_cache: dict = {}
    pool = None
    if c.require_releasable:
        # Releasability is only worth screening for peptides that could rank: find endo→exo routes for
        # the best rule-tier candidates, then shortlist among peptides some route can produce.
        prior = _prior(fast, weights, sulfur_ok)
        for seq in sorted(cands, key=prior, reverse=True)[:4000]:
            if not cands[seq].releasing and req.allow_research_grade_enzymes:
                cascade_releases(cands[seq], proteins, rules, req.max_missed_cleavages, _cut_cache=cut_cache)
        pool = [q for q in cands if cands[q].releasing or cands[q].cascades] or None
    short = _shortlist(cands, fast, weights, sulfur_ok, req.deep_score_limit, pool=pool)

    # deep tier on the shortlist
    deep: Dict[str, scoring.PeptideScore] = {}
    warnings: List[str] = []
    for seq in short:
        try:
            deep[seq] = scoring.deep_score(seq, comp.nucleotide_level, comp.salt_pct, source.source_type.value)
        except Exception as exc:
            warnings.append(f"Deep scoring failed for {seq}: {exc}; used the rule tier.")
            deep[seq] = fast[seq]

    for seq in deep:
        if not cands[seq].releasing and not cands[seq].cascades and req.allow_research_grade_enzymes:
            cascade_releases(cands[seq], proteins, rules, req.max_missed_cleavages, _cut_cache=cut_cache)

    backend = get_scoring_backend()
    bg_meta = background.meta()
    use_bg = bool(bg_meta) and bg_meta.get("backend") == backend
    if use_bg and c.max_length > background.max_length():
        use_bg = False
        warnings.append(
            f"max_length={c.max_length} exceeds the calibrated range (<= {background.max_length()} residues): "
            "scores are NOT calibrated against random fragments for this run; use max_length <= "
            f"{background.max_length()} for calibrated rankings.")
    elif bg_meta and not use_bg:
        warnings.append(
            f"Background calibration was built with '{bg_meta.get('backend')}' but the active scorer is "
            f"'{backend}'; calibration is skipped. Rebuild with scripts/build_background.py.")
    if not bg_meta:
        warnings.append("No background calibration table (scripts/build_background.py): raw model scores are "
                        "NOT calibrated against random protein fragments and over-state taste activity.")
    if backend in ("rules_only", "random_forest+rules"):
        warnings.append(f"ML taste models are not loaded (backend '{backend}'): scores are rule/RF based and "
                        "lower confidence. Fix the model environment before relying on these rankings.")

    # constraints (relaxed automatically if "must be releasable" leaves nothing)
    def _filter(cons):
        log_ = ExclusionLog()
        out_: List[Tuple[str, scoring.PeptideScore, float, float, float, List[str], List[str], object]] = []
        for seq in short:
            ps = deep[seq]
            cand = cands[seq]
            labels, refs = knowledge.lookup(seq)
            t = scoring.target_score(ps.axes, weights)
            off = scoring.off_flavour_risk(ps, sulfur_ok)
            pct = background.target_percentile(weights, len(seq), t) if use_bg else None
            bpct = background.bitter_percentile(len(seq), ps.bitter) if use_bg else None
            lit_ok = any(l in weights or (l == "kokumi" and "mouthfulness" in weights) for l in labels if l != "bitter")
            reason = violated_constraint(
                length=len(seq), mw=ps.mw, target=t, bitter=ps.bitter, hard_bitter=ps.hard_bitter, off=off,
                tox=ps.toxicity, allergen=ps.allergen, confidence=ps.confidence,
                n_releasing=len(cand.releasing) + len(cand.cascades),
                known_labels=labels, c=cons, percentile=pct,
                bitter_percentile=bpct, literature_supports_target=lit_ok,
            )
            if reason:
                log_.add(reason, seq)
                continue
            # rank on the calibrated percentile when available (raw probabilities are not comparable
            # across lengths / tasks), otherwise on the raw target score; releasable peptides get a
            # small bonus because they can actually be produced by hydrolysis
            base = pct if pct is not None else t
            rs = scoring.rank_score(base, off, ps.toxicity, ps.allergen)
            if cand.releasing:
                rs = round(rs + 0.03, 4)
            elif cand.cascades:
                rs = round(rs + 0.015, 4)
            out_.append((seq, ps, t, off, rs, labels, refs, pct))
        return log_, out_

    log, passing = _filter(c)
    if not passing and c.require_releasable:
        warnings.append("No peptide is releasable by the listed enzymes under the other constraints; showing "
                        "synthesis-only candidates (route = synthesis_only).")
        log, passing = _filter(c.model_copy(update={"require_releasable": False}))
    n_not_promoted = len(cands) - len(short)

    passing.sort(key=lambda x: (-x[4], -x[1].confidence, len(x[0])))
    n_passing = len(passing)
    ranked = remove_redundant(passing, key=lambda x: x[0])
    flags_p = pareto_flags([(x[2], x[3], x[1].toxicity) for x in ranked])
    top = list(zip(ranked, flags_p))[: req.top_n]

    peptides: List[DiscoveredPeptide] = []
    for i, ((seq, ps, t, off, rs, labels, refs, pct), is_pareto) in enumerate(top, 1):
        cand = cands[seq]
        parent, start, end = cand.occurrences[0]
        warns: List[str] = []
        if ps.confidence < 0.4:
            warns.append("Low model confidence (rules-based or models disagree).")
        if not labels:
            warns.append("No literature match: prediction only.")
        peptides.append(DiscoveredPeptide(
            rank=i, sequence=seq, length=len(seq), molecular_weight_da=ps.mw,
            parent_protein=parent, start=start, end=end,
            target_score=round(t, 4), rank_score=rs, axis_scores={a: round(v, 4) for a, v in ps.axes.items()},
            bitter_score=round(ps.bitter, 4), off_flavour_risk=off, toxicity_risk=round(ps.toxicity, 4),
            allergen_match=ps.allergen, allergen_motifs=ps.allergen_motifs,
            net_charge_ph7=ps.net_charge, confidence=round(ps.confidence, 3),
            evidence="literature" if any(l != "bitter" for l in labels) else "predicted",
            known_labels=labels, references=refs,
            releasing_enzymes=sorted(cand.releasing, key=lambda e: cand.releasing[e]),
            release_missed_cleavages=dict(cand.releasing),
            releasing_cascades=sorted(cand.cascades, key=lambda e: cand.cascades[e]),
            route="enzymatic" if cand.releasing else "cascade" if cand.cascades else "synthesis_only",
            pareto_optimal=is_pareto, scoring_tier=ps.tier,
            background_percentile=round(pct, 4) if pct is not None else None,
            expected_chance_hits=background.expected_chance_hits_per_1000(pct),
            rationale=_rationale(seq, ps, weights, cand, labels), warnings=warns,
        ))

    excluded = [ExcludedSummary(reason=r, count=n, examples=ex) for r, n, ex in log.summary()]
    if n_not_promoted:
        excluded.append(ExcludedSummary(
            reason="not promoted to the deep tier (low rule-tier prior for this target)", count=n_not_promoted))

    result = DiscoveryResult(
        target=req.target if not req.taste_weights else "custom", taste_weights=weights,
        source_name=source.name, n_proteins=len(proteins), n_residues=sum(len(s) for _, s in proteins),
        n_candidates=len(cands), n_deep_scored=len(deep), n_passing=n_passing,
        scoring_backend=backend, scoring_warnings=warnings, peptides=peptides, excluded=excluded,
    )

    proc_diag: list = []
    if req.recommend_process and proteins:
        ctx = ProcessContext(
            request=req, proteins=proteins, rules=rules, targets=peptides[:15], weights=weights,
            flags=flags, source=source)
        try:
            result.processes = recommend_processes(ctx)
            proc_diag = ctx.diagnostics
        except Exception as exc:  # the peptide list is still valid without a process search
            logger.exception("process search failed")
            ctx.warnings.append(f"Process search failed: {exc}")
        result.scoring_warnings.extend(ctx.warnings)
        result.off_flavour_guidance = off_flavour_guidance(ctx)
    elif req.recommend_process:
        result.scoring_warnings.append("Process search skipped: it needs protein sequences, not only peptides.")

    if req.run_docking_top > 0 and peptides:
        _dock_top(peptides[: req.run_docking_top], req, result)

    result.metadata = _metadata(req, result, backend, use_bg, mode, c)
    if proc_diag:
        result.metadata["process_candidates"] = proc_diag
    result.csv = _to_csv(peptides)
    result.report_markdown = _to_markdown(result)
    return result


def _dock_top(peptides: List[DiscoveredPeptide], req: DiscoveryRequest, result: DiscoveryResult) -> None:
    """Dock the top peptides into every receptor pocket (GNINA) and attach decoy-calibrated summaries."""
    from concurrent.futures import ThreadPoolExecutor
    from modules.docking.taste_receptor_docking import TasteReceptorDocking

    engine = TasteReceptorDocking(gpu_backend_mode=req.gpu_backend_mode or "off")
    if not (engine.gnina and engine.gnina.use_gnina):
        result.scoring_warnings.append("Docking requested but GNINA is not available; docking skipped.")
        return
    receptors = list(engine.RECEPTOR_SITES)
    jobs = [(p, r) for p in peptides for r in receptors]

    def one(job):
        p, r = job
        try:
            return p.sequence, r, engine.dock_peptide(p.sequence, r)
        except Exception as exc:                             # one failed pair must not lose the others
            return p.sequence, r, exc

    with ThreadPoolExecutor(max_workers=6) as ex:
        out = list(ex.map(one, jobs))
    by_seq: Dict[str, Dict[str, Dict]] = {}
    for seq, rec, res in out:
        if isinstance(res, Exception):
            by_seq.setdefault(seq, {})[rec] = {"error": str(res)}
            continue
        d = res.details
        by_seq.setdefault(seq, {})[rec] = {
            "label": res.receptor_label, "method": res.method, "final_score": res.final_score,
            "pharmacophore": res.pharmacophore_score, "affinity_kcal_mol": res.gnina_affinity_score,
            "cnn_pose_score": d.get("gnina_cnn_pose_score"), "cnn_affinity": d.get("gnina_cnn_affinity"),
            "decoy_percentile_affinity": d.get("decoy_percentile_affinity"),
            "decoy_percentile_cnn": d.get("decoy_percentile_cnn"), "structural_score": d.get("structural_score"),
            "pose_centroid_dev_A": d.get("pose_centroid_dev_A"), "failure": d.get("gnina_failure") or None,
            "template_note": d.get("structure_note"), "contacts": d.get("gnina_contacts") or [],
            "pocket_support": d.get("pocket_support"),
        }
    from modules.docking.pocket_support import compatibility_profile
    for seq, recs in by_seq.items():
        prof = compatibility_profile({rc: v.get("pharmacophore") for rc, v in recs.items() if isinstance(v, dict) and v.get("pharmacophore") is not None})
        for v in recs.values():
            if isinstance(v, dict):
                v["profile_text"] = prof
    for p in peptides:
        p.docking = by_seq.get(p.sequence)
    n_ok = sum(1 for v in by_seq.values() for d in v.values() if d.get("method") == "gnina+heuristic")
    if n_ok == 0:
        result.scoring_warnings.append("Docking ran but no pose passed pocket validation / calibration; "
                                       "docking values are pharmacophore-only.")


def _metadata(req: DiscoveryRequest, result: DiscoveryResult, backend: str, use_bg: bool, mode: str, c) -> Dict:
    import platform
    import time
    from modules.discovery import background
    from modules.docking import calibration as dcal
    from modules.safety import learned_safety
    meta = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"), "python": platform.python_version(),
        "scoring_backend": backend, "candidate_mode": mode, "calibrated_against_random_fragments": bool(use_bg),
        "background_table": background.meta(), "docking_calibration": dcal.meta(),
        "docking_controls": dcal.control_summary(), "safety_models": learned_safety.metrics() or None, "seed": req.seed, "max_missed_cleavages": req.max_missed_cleavages, "enzyme_cost_weight": req.enzyme_cost_weight, "allow_research_grade_enzymes": req.allow_research_grade_enzymes,
        "constraints": c.model_dump(), "target_weights": result.taste_weights,
        "enzymes_considered": req.enzymes or "all food-grade endoproteases",
    }
    try:
        import json
        from pathlib import Path
        base = Path(__file__).resolve().parent.parent.parent / "models" / "taste_v2"
        meta["taste_model_validation"] = json.loads((base / "comparison.json").read_text())
    except Exception:
        meta["taste_model_validation"] = None
    return meta


def _to_csv(peptides: List[DiscoveredPeptide]) -> str:
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(["rank", "sequence", "length", "mw_da", "parent", "start", "end", "target_score", "rank_score",
                "umami", "kokumi", "sweet", "meaty", "brothy", "mouthfulness", "bitter", "off_flavour",
                "toxicity_risk", "allergen_match", "confidence", "evidence", "route", "releasing_enzymes", "releasing_cascades", "pareto",
                "background_percentile", "expected_chance_hits_per_1000"])
    for p in peptides:
        a = p.axis_scores
        w.writerow([p.rank, p.sequence, p.length, p.molecular_weight_da, p.parent_protein, p.start, p.end,
                    p.target_score, p.rank_score, a.get("umami"), a.get("kokumi"), a.get("sweet"), a.get("meaty"),
                    a.get("brothy"), a.get("mouthfulness"), p.bitter_score, p.off_flavour_risk, p.toxicity_risk,
                    p.allergen_match, p.confidence, p.evidence, p.route, ";".join(p.releasing_enzymes),
                    ";".join(p.releasing_cascades), p.pareto_optimal,
                    p.background_percentile, p.expected_chance_hits])
    return buf.getvalue()


def _to_markdown(r: DiscoveryResult) -> str:
    lines = [
        f"# Peptide discovery — target: {r.target}",
        f"*{r.label}*", "",
        f"Source: **{r.source_name}** — {r.n_proteins} protein(s), {r.n_residues} residues; "
        f"{r.n_candidates} candidate peptides, {r.n_deep_scored} deep-scored, **{r.n_passing} passed** all "
        f"constraints. Scoring backend: `{r.scoring_backend}`.", "",
        "Target weights: " + ", ".join(f"{k} {v:.2f}" for k, v in r.taste_weights.items()), "",
    ]
    for w in r.scoring_warnings:
        lines.append(f"> ⚠ {w}")
    lines += ["", "## Top peptides", "",
              "| # | Peptide | Target | vs random | Bitter | Tox | Conf | Evidence | Released by |",
              "|---|---------|--------|-----------|--------|-----|------|----------|-------------|"]
    for p in r.peptides:
        pct = f"{p.background_percentile*100:.1f}%" if p.background_percentile is not None else "—"
        lines.append(f"| {p.rank} | `{p.sequence}` | {p.target_score:.2f} | {pct} | {p.bitter_score:.2f} | "
                     f"{p.toxicity_risk:.2f} | {p.confidence:.2f} | {p.evidence} | "
                     f"{', '.join(p.releasing_enzymes + p.releasing_cascades) or 'synthesis-only'} |")
    if r.processes:
        lines += ["", "## Recommended processes", ""]
        for pr in r.processes:
            lines.append(f"### {pr.rank}. {' → '.join(pr.enzymes)}")
            lines.append(pr.rationale)
            if pr.debittering_note:
                lines.append(f"- Debittering: {pr.debittering_note}")
            if pr.heat_note:
                lines.append(f"- Heat step: {pr.heat_note}")
            if pr.verified_summary:
                vs = pr.verified_summary
                lines.append(f"- Verified by full simulation: safety grade {vs['safety_grade']}"
                             f"{' (BLOCKED)' if vs['safety_blocked'] else ''}, backend {vs['scoring_backend']}.")
            for w in pr.warnings:
                lines.append(f"- ⚠ {w}")
            lines.append("")
    if r.off_flavour_guidance:
        lines += ["## Off-flavour guidance", ""] + [f"- {g}" for g in r.off_flavour_guidance]
    lines += ["", "## Excluded", ""] + [f"- {e.reason}: {e.count}" + (f" (e.g. {', '.join(e.examples)})" if e.examples else "")
                                       for e in r.excluded]
    lines += ["", "*All values are model predictions. Confirm by peptide synthesis, CaSR/T1R1-T1R3 receptor assays "
                  "and a trained sensory panel before any claim.*"]
    return "\n".join(lines)
