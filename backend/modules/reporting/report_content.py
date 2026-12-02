"""
SAVOUR — reader-facing content for the discovery report.

Turns the numbers in a DiscoveryResult into plain-language statements, an evidence checklist per peptide, a
step-by-step production protocol for each recommended process and a laboratory validation protocol. Everything is
derived from the result; nothing here is a hard-coded finding.
"""
from __future__ import annotations

import csv
import functools
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


ENZYME_NAME = {
    "papain": "papain", "alcalase": "Alcalase (subtilisin)", "flavourzyme": "Flavourzyme (fungal protease/peptidase complex)",
    "neutrase": "Neutrase (metalloprotease)", "trypsin": "trypsin", "chymotrypsin": "chymotrypsin", "pepsin": "pepsin",
    "bromelain": "bromelain", "thermolysin": "thermolysin", "aminopeptidase_n": "aminopeptidase N (APN)",
    "carboxypeptidase_a": "carboxypeptidase A (CPA)", "carboxypeptidase_b": "carboxypeptidase B (CPB)",
    "aspergillus_oryzae_protease": "Aspergillus oryzae protease", "glutaminase": "glutaminase",
    "protein_glutaminase": "protein-glutaminase", "prolyl_endopeptidase": "prolyl endopeptidase (PEP)",
}
AXIS_WORDS = {"umami": "umami", "kokumi": "kokumi (mouthfulness / continuity)", "sweet": "sweet", "meaty": "meaty (savoury-meat)",
              "brothy": "brothy", "mouthfulness": "mouthfulness"}
SUGAR_NAME = {"ribose": "D-ribose", "xylose": "D-xylose", "glucose": "D-glucose", "fructose": "D-fructose", "none": "no added sugar"}

GLOSSARY = [
    ("Target score", "Weighted combination of the predicted taste axes you asked for (0–1). Higher is better; it is a ranking number, not a concentration or a sensory intensity."),
    ("Percentile vs random", "Share of random protein fragments of the same length that score lower. 99 % means only 1 in 100 random fragments looks as taste-active to the model. This is the most honest measure of how special a candidate is."),
    ("Bitter / off-flavour", "Predicted bitterness and off-flavour risk (0–1). Candidates above the limits are excluded, not just down-ranked."),
    ("Confidence", "How far the model's decision is from its threshold, scaled to ≤ 0.9. Low confidence means a borderline call."),
    ("Status", "Whether the exact sequence is a reported taste peptide. “reported; in training data” means the model was trained on it, so a high score is recall and not independent support; the other labels say how close a new prediction is to reported peptides."),
    ("Release route", "The enzyme (or enzyme sequence) that liberates the peptide from the protein in the simulation. Peptides without a route could only be made by synthesis."),
    ("Sequence-compatibility score", "A rule-based 0–1 score of how well the peptide's length, hydrophobic and acidic content match what each receptor is known to prefer. It is computed from the sequence, not from a docked pose, and the rules were written with knowledge of the taste literature, so treat it as a heuristic."),
    ("Pocket-fit screen", "GNINA docks the shortlisted peptide into the receptor pocket. The screen reports whether a pose was found inside the pocket and whether the affinity lies in the range of known active peptides, together with the share of random fragments that also reach that range. It shows fit, not binding or activation, and it does not rank peptides."),
    ("DH", "Degree of hydrolysis: the percentage of peptide bonds cleaved."),
    ("E/S", "Enzyme-to-substrate ratio, % w/w of protein."),
]


# ───────────────────────────── qualitative wording ─────────────────────────────────────

def level_word(x: Optional[float], cuts=(0.10, 0.25, 0.45)) -> str:
    if x is None:
        return "unknown"
    return "very low" if x <= cuts[0] else "low" if x <= cuts[1] else "moderate" if x <= cuts[2] else "high"


def sugar_name(x: Any) -> str:
    key = str(x).split(".")[-1].lower()
    return SUGAR_NAME.get(key, key)


def enzyme_cost(e: str) -> tuple:
    from modules.hydrolysis.protease_rules import get_protease
    r = get_protease(e)
    return r.cost_tier, r.cost_note


TIER_TEXT = {1: "tier 1 — commodity food enzyme", 2: "tier 2 — specialty / moderate price", 3: "tier 3 — research-grade or very expensive"}


SPLIT_CSV = Path(__file__).resolve().parents[2] / "models" / "taste_v2" / "split.csv"


@functools.lru_cache(maxsize=1)
def _split() -> Optional[Dict[str, str]]:
    if not SPLIT_CSV.exists():
        return None
    with open(SPLIT_CSV, newline="") as f:
        return {row["sequence"]: row["partition"] for row in csv.DictReader(f)}


def is_trained_on(seq: str) -> Optional[bool]:
    """True if the sequence is in the taste model's training or validation partition (the model has seen it), False if it is only in the held-out
    test partition or absent, None if the split table is not available. A reported taste peptide that the model was trained on cannot count as
    independent support for its score."""
    sp = _split()
    return None if sp is None else sp.get(seq) in ("train", "val")


PAPER_KEY = re.compile(r"^(?:literature:)?[A-Z][A-Za-z\-]+\d{4}[a-z]?$")        # 'Kuroda2012', 'literature:Seki2007'; anything else is a database or benchmark file name
TASTE_NAME = {"umami": "umami", "kokumi": "kokumi", "sweet": "sweet", "bitter": "bitter"}


def split_refs(refs: List[str]) -> Tuple[List[str], List[str]]:
    """(papers, databases): a reference like 'Kuroda2012' is a paper; 'gcforest;tastepepai' are curated tables or machine-learning benchmark files that are
    lists that share peptides (several peptides appear in three or more of them), so agreement between them is not independent evidence."""
    papers, dbs = [], []
    for ref in refs or []:
        for tok in re.split(r"[;,]", ref):
            tok = tok.strip()
            if not tok:
                continue
            (papers if PAPER_KEY.match(tok) else dbs).append(tok.replace("literature:", ""))
    return list(dict.fromkeys(papers)), list(dict.fromkeys(dbs))


def literature_support(p: dict, weights: Optional[Dict[str, float]] = None) -> Dict[str, Any]:
    """What the shipped tables say about this exact sequence, judged against the taste the run is aiming for.
    cls: 'cited'      reported for a targeted taste and a paper is named in the data
         'database'   listed for a targeted taste in curated tables only, no paper named here (the tables overlap; this is weak)
         'other'      reported, but only for tastes this run is not targeting
         'none'       not in the tables"""
    labels, refs = list(p.get("known_labels") or []), list(p.get("references") or [])
    try:
        from modules.discovery import knowledge
        entries = knowledge.load_known_peptides().get(p["sequence"].upper(), [])
        if entries:
            labels, refs = list(dict.fromkeys(l for l, _ in entries)), [r for _, r in entries if r]
    except Exception:
        pass
    labels = [l for l in labels if l != "bitter"]
    papers, dbs = split_refs(refs)
    target = {t for t, w in (weights or {}).items() if w and w > 0}
    match = [l for l in labels if (not weights or l in target)]
    if not labels:
        cls = "none"
    elif not match:
        cls = "other"
    else:
        cls = "cited" if papers else "database"
    return {"cls": cls, "labels": labels, "matches": match, "papers": papers, "databases": dbs}


def _taste_list(xs: List[str]) -> str:
    return " and ".join(xs) if len(xs) <= 2 else ", ".join(xs[:-1]) + " and " + xs[-1]


def literature_phrase(p: dict, weights: Optional[Dict[str, float]] = None) -> str:
    """One sentence on the literature, with the three caveats a reader needs: which taste, whether a paper is named, whether the model saw it."""
    ls = literature_support(p, weights)
    if ls["cls"] == "none":
        return ""
    trained = is_trained_on(p["sequence"])
    recall = " The model was trained on it, so its score here is recall, not a test." if trained else ""
    if ls["cls"] == "other":
        return f"Reported only as {_taste_list(ls['labels'])}, which this run is not aiming for."
    taste = _taste_list(ls["matches"])
    if ls["cls"] == "cited":
        return f"Recorded as {taste} in our tables, citing {', '.join(ls['papers'][:2])}. That citation has not been checked against the paper." + recall
    where = f"in curated tables ({', '.join(ls['databases'][:2])})" if ls["databases"] else "in the project's own seed table, with no reference given"
    return f"Listed as {taste} {where}; no paper is named in our data." + recall


def peptide_status(p: dict, nov: Optional[dict] = None, weights: Optional[Dict[str, float]] = None) -> str:
    """One plain phrase for what is known about the sequence itself."""
    ls = literature_support(p, weights)
    trained = " (trained on)" if (ls["cls"] in ("cited", "database") and is_trained_on(p["sequence"])) else ""
    if ls["cls"] == "cited":
        return "cited paper" + trained
    if ls["cls"] == "database":
        return "database-listed" + trained
    if ls["cls"] == "other":
        return "reported for another taste"
    cls = (nov or {}).get("novelty_class")
    return NOVELTY_SHORT.get(cls, "new prediction") if cls else "new prediction"


def enzyme_label(e: str) -> str:
    return ENZYME_NAME.get(e, e.replace("_", " "))


def route_text(p: dict) -> str:
    routes = (p.get("releasing_enzymes") or []) + (p.get("releasing_cascades") or [])
    if not routes:
        return "no enzymatic route (synthesis only)"
    first = routes[0]
    return " + ".join(enzyme_label(x.strip()) for x in first.replace("→", ">").split(">"))


def proc_name(p: dict) -> str:
    """'papain' for a single enzyme, 'papain + bromelain (cocktail)' for a one-pot mixture."""
    names = [enzyme_label(e) for e in p["enzymes"]]
    return names[0] if len(names) == 1 else " + ".join(names) + " (cocktail)"


def best_axis(p: dict, weights: Dict[str, float]) -> Tuple[str, float]:
    ax = {k: v for k, v in (p.get("axis_scores") or {}).items() if k in weights}
    if not ax:
        return "target", p.get("target_score", 0.0)
    k = max(ax, key=lambda a: ax[a] * weights.get(a, 0))
    return k, ax[k]


def docking_support(p: dict) -> Optional[float]:
    """Mean final docking score over the pockets relevant to the target (None if not docked)."""
    d = p.get("docking") or {}
    vals = [v.get("final_score") for k, v in d.items() if v.get("final_score") is not None and k not in ("t2r", "sweet_t1r2_t1r3")]
    return sum(vals) / len(vals) if vals else None


def _literature_row(p: dict, weights: Optional[Dict[str, float]] = None) -> Tuple[str, Optional[bool], str]:
    lab = "Independent literature support"
    ls = literature_support(p, weights)
    if ls["cls"] == "none":
        return (lab, False, "not in the curated taste tables")
    if ls["cls"] == "other":
        return (lab, False, f"reported only as {_taste_list(ls['labels'])}, not for this run's target")
    t = is_trained_on(p["sequence"])
    if ls["cls"] == "database":
        return (lab, None, "listed in curated tables only, with no paper named in our data; the tables overlap, so this is weak" + ("; the model trained on it" if t else ""))
    if t is False:
        return (lab, True, f"reported ({', '.join(ls['papers'][:2])}) and the model did not train on it")
    return (lab, None, f"reported ({', '.join(ls['papers'][:2])}) but the model trained on it: recall, not independent support" if t else
            f"reported ({', '.join(ls['papers'][:2])}); overlap with the training data could not be checked")


def checklist(p: dict, weights: Optional[Dict[str, float]] = None) -> List[Tuple[str, Optional[bool], str]]:
    """(label, passed / None = not assessed, detail)."""
    pct = p.get("background_percentile")
    dock = docking_support(p)
    return [
        ("Stands out from random fragments", None if pct is None else pct >= 0.99,
         "≥ 99th percentile" if pct is not None else "not calibrated"),
        ("Low bitterness", p["bitter_score"] <= 0.20, f"bitter {p['bitter_score']:.2f} (limit 0.20 for this tick)"),
        ("No toxicity flag", p["toxicity_risk"] <= 0.10, f"rule-based screen {p['toxicity_risk']:.2f}; 0 means no rule fired, which is not a measured safety result"),
        ("Releasable by enzymes", bool(p.get("releasing_enzymes") or p.get("releasing_cascades")), route_text(p)),
        _literature_row(p, weights),
        ("Docking support", None if dock is None else dock >= 0.60,
         "not docked" if dock is None else f"mean pocket score {dock:.2f}"),
        ("No allergen match", not p.get("allergen_match"), "6-mer identity to a known allergen" if p.get("allergen_match") else "no 6-mer match"),
    ]


def n_ticks(p: dict, weights: Optional[Dict[str, float]] = None) -> Tuple[int, int]:
    c = checklist(p, weights)
    assessed = [x for x in c if x[1] is not None]
    return sum(1 for x in assessed if x[1]), len(assessed)


def peptide_sentence(p: dict, weights: Dict[str, float]) -> str:
    ax, v = best_axis(p, weights)
    pct = p.get("background_percentile")
    parent = p["parent_protein"].split("|")[-1] if p.get("parent_protein") else "the input protein"
    bits = [f"{p['length']} residues, {p['molecular_weight_da']:.0f} Da, from {parent}.",
            f"Predicted {AXIS_WORDS.get(ax, ax)} {v:.2f}, bitterness {p['bitter_score']:.2f}."]
    if p.get("toxicity_risk"):
        bits.append(f"Toxicity screen {p['toxicity_risk']:.2f}.")
    if pct is not None:
        bits.append(f"It scores above {100 * pct:.1f} % of random fragments of its length" + ("." if pct >= 0.99 else "; below the 99th percentile, that is weak evidence by itself."))
    routes = (p.get("releasing_enzymes") or []) + (p.get("releasing_cascades") or [])
    bits.append(f"{route_text(p)[0].upper()}{route_text(p)[1:]} releases it." if routes else "No enzyme releases it; it would have to be synthesised.")
    lp = literature_phrase(p, weights)
    if lp:
        bits.append(lp)
    return " ".join(bits)


# ───────────────────────────── headline numbers and verdict ────────────────────────────

def stats(r: dict) -> List[Tuple[str, str]]:
    peps = r.get("peptides") or []
    n_dock = sum(1 for p in peps if p.get("docking"))
    out = [(f"{r['n_candidates']:,}", "candidate peptides enumerated"),
           (f"{r['n_deep_scored']:,}", "scored with the full model stack"),
           (f"{r['n_passing']:,}", "passed all safety / taste constraints"),
           (f"{len(peps)}", "ranked shortlist")]
    if n_dock:
        out.append((f"{n_dock}", "docked into receptor pockets"))
    procs = r.get("processes") or []
    if procs:
        out.append((f"{len(procs)}", "enzymatic processes designed"))
    return out


AROMA_VALIDATION = Path(__file__).resolve().parents[2] / "results" / "aroma_meaty_validation.json"


def meaty_brothy_breakdown(p: dict, which: str) -> Dict[str, float]:
    """Share of a peptide's meaty or brothy score that comes from each term, using the same weights as modules/discovery/scoring.derived_axes (a test keeps the two in step)."""
    from modules.discovery import knowledge
    seq, ax, L = p["sequence"], p.get("axis_scores") or {}, len(p["sequence"])
    u, k = ax.get("umami", 0.0), ax.get("kokumi", 0.0)
    if which == "meaty":
        parts = {"umami": 0.30 * u, "kokumi": 0.25 * k, "sulfur": 0.30 * min(1.0, 3.0 * (seq.count("C") + seq.count("M")) / L),
                 "similarity to KGDEESLA": 0.15 * knowledge.meaty_reference_similarity(seq)}
    else:
        parts = {"umami": 0.45 * u, "kokumi": 0.25 * k, "sulfur": 0.30 * min(1.0, 3.0 * seq.count("M") / L + 1.5 * seq.count("C") / L)}
    tot = sum(parts.values())
    return {a: (v / tot if tot else 0.0) for a, v in parts.items()}


def meaty_brothy_notes(peps: List[dict], weights: Optional[Dict[str, float]]) -> List[str]:
    """Plain statements for a meaty or brothy run: what the score is made of, and what is and is not known about it."""
    which = "meaty" if (weights or {}).get("meaty", 0) > 0 else "brothy" if (weights or {}).get("brothy", 0) > 0 else None
    if not which or not peps:
        return []
    top = peps[:5]
    parts = [meaty_brothy_breakdown(p, which) for p in top]
    mean = {k: sum(x[k] for x in parts) / len(parts) for k in parts[0]}
    n_s = sum(1 for p in top if set(p["sequence"]) & set("CM"))
    out = [f"The {which} score is a heuristic precursor score, not a flavour prediction. In the top five it is on average {100 * (mean['umami'] + mean['kokumi']):.0f} % umami and kokumi, "
           f"{100 * mean['sulfur']:.0f} % Cys/Met content" + (f" and {100 * mean['similarity to KGDEESLA']:.0f} % similarity to one reported peptide (KGDEESLA)" if "similarity to KGDEESLA" in mean else "") + ". "
           f"{n_s} of the top 5 contain Cys or Met, residues that oxidise during handling and heating."]
    try:
        import json
        v = json.loads(AROMA_VALIDATION.read_text())
        ex, base = v["external_goodscents"]["all_not_in_training"]["random_forest"], v["external_goodscents"]["all_not_in_training"]["contains_sulfur_baseline"]
        out.append(f"What is known: in public odour data, a rule as simple as 'contains sulfur' separates meat-like odorants from other compounds with AUC {base['auc']} on an independent compilation "
                   f"({ex['auc']} for a fingerprint model), so sulfur is a sound structural signal for meaty aroma compounds. No data link this peptide score to aroma, and the odour data are for small volatile molecules, not peptides.")
    except (OSError, KeyError, ValueError):
        pass
    return out


def verdict(r: dict) -> Dict[str, Any]:
    peps = r.get("peptides") or []
    procs = r.get("processes") or []
    good, cautions = [], []
    if not peps:
        return {"level": "fail", "headline": "No peptide passed all constraints for this protein and target.",
                "good": [], "cautions": ["Relax the constraints, add proteins, or choose another target."]}
    top = peps[:5]
    W = r.get("taste_weights") or None
    sup = [(p, literature_support(p, W)) for p in peps[:10]]
    lit = [(p, ls) for p, ls in sup if ls["cls"] in ("cited", "database")]
    n_cited = sum(1 for _, ls in lit if ls["cls"] == "cited")
    n_tr = sum(1 for p, _ in lit if is_trained_on(p["sequence"]))
    n_strong = sum(1 for p in top if (p.get("background_percentile") or 0) >= 0.99)
    good.append(f"{len(peps)} peptides passed every hard constraint; the five best are listed as synthesis candidates.")
    if n_strong:
        good.append(f"{n_strong} of the top 5 score above the 99th percentile of random fragments of their length.")
    clean = [p for p in top if p["bitter_score"] <= 0.2 and p["toxicity_risk"] <= 0.1]
    good.append(f"{len(clean)} of the top 5 have predicted bitterness of 0.20 or less and no toxicity flag.")
    if procs:
        p = procs[0]
        good.append(f"Best process: {proc_name(p)}, predicted to release "
                    f"{p['metrics']['n_targets_released']} of the selected peptides at a pool bitterness of {p['metrics']['pool_bitter']:.2f}.")
    if lit:
        cautions.append(f"{len(lit)} of the top 10 are listed for the targeted taste in our curated tables, but only {n_cited} {'names' if n_cited == 1 else 'name'} a paper (the others come from database or benchmark files "
                        f"that list many of the same peptides). " + ((f"All {len(lit)}" if n_tr == len(lit) else f"{n_tr} of the {len(lit)}") + " " + ("are" if n_tr != 1 else "is") +
                                                       " in the model's training or validation data, so they show recall, not that the model generalises." if n_tr
                                                       else "None of them was in the model's training data."))
    cautions.extend(meaty_brothy_notes(peps, W))
    if n_strong < 3:
        pcts = [p["background_percentile"] for p in top if p.get("background_percentile") is not None]
        low = min(pcts) if pcts else None
        chance = (f" The lowest of them, at the {100 * low:.1f}th percentile, is reached by about 1 in {1 / max(1 - low, 1e-9):.0f} random fragments of that length, and "
                  f"{r.get('n_candidates', 0):,} candidates were screened.") if low is not None and low < 1 else ""
        cautions.append(f"{'None' if n_strong == 0 else 'Only ' + str(n_strong)} of the top 5 reach the 99th percentile of random fragments." + chance +
                        " Treat the ranks below the first few as a screening list.")
    for q in procs[:1]:
        vs = q.get("verified_summary") or {}
        if vs.get("safety_blocked"):
            cautions.append("The top process was BLOCKED by the safety gate: " + "; ".join(vs.get("block_reasons") or []))
        elif vs.get("safety_grade") in ("C", "D", "E"):
            cautions.append(f"The end-to-end safety grade of the top process is {vs['safety_grade']}: "
                            + "; ".join((vs.get("safety_flags") or [])[:2]) + ".")
        m = q.get("maillard")
        if m:
            if m["risks"].get("cml", 0) >= 0.4:
                cautions.append(f"Predicted CML ({m['cml_mg_kg']:.0f} mg/kg) is close to the 50 mg/kg high-exposure marker; keep the heat step as mild as the aroma allows.")
            if m["risks"].get("acrylamide", 0) >= 0.3:
                cautions.append(f"Predicted acrylamide ({m['acrylamide_ug_kg']:.0f} µg/kg) approaches the benchmark range; verify by LC-MS/MS before any use.")
    if not any(p.get("docking") for p in peps):
        cautions.append("No receptor docking was run; receptor evidence is limited to the sequence-based pharmacophore score.")
    level = "warn" if cautions else "ok"
    head = (f"A ranked shortlist with a weak signal: {'none' if n_strong == 0 else n_strong} of the top 5 clear the 99th percentile of random fragments." if n_strong < 3
            else "A ranked shortlist of predictions. Nothing here has been synthesised or measured." + (" Points to resolve before use are listed below." if cautions else ""))
    return {"level": level, "headline": head, "good": good, "cautions": cautions}


# ───────────────────────────── production protocol ─────────────────────────────────────

def process_protocol(proc: dict, r: dict) -> Dict[str, Any]:
    """Bench protocol for one recommended one-pot process: a single enzyme, or a cocktail of enzymes added together."""
    c = proc["condition"]
    enz = proc["enzymes"]
    n = len(enz)
    cocktail = n > 1
    es_total = c["enzyme_substrate_ratio"]
    steps: List[Dict[str, Any]] = []
    steps.append({"title": "Prepare the substrate", "items": [
        f"Source protein: {r['source_name']} ({r['n_proteins']} protein sequence(s) analysed). Determine protein content (Dumas / Kjeldahl, N × 6.25) and moisture.",
        "Suspend in deionised water at 5–10 % protein (w/v) — a typical laboratory range; keep the same value in every run so that E/S is comparable. Hydrate for 30 min with stirring.",
        "Pre-heat or pre-treat only if it is part of your normal workflow; the simulation assumes native, accessible protein."]})
    items = [f"Adjust the slurry to pH {c['pH']:.1f} (1 M NaOH / HCl; hold with a pH-stat or re-adjust every 15 min) and equilibrate to {c['temperature_c']:.0f} °C."]
    if cocktail:
        items.append("Add all enzymes at the same time, each at its share of the total dose (total E/S "
                     f"{es_total:.1f} % w/w of protein, split equally): " + "; ".join(f"{enzyme_label(e)} {es_total / n:.2f} %" for e in enz)
                     + ". Use activity-standardised enzyme and record lot and units.")
        items.append("This is ONE incubation at ONE shared pH and temperature; the simulation only credits enzymes that keep ≥ 25 % of their activity at "
                     "this condition. Do not adjust pH or temperature during the run.")
        for e in enz:
            if e in ("glutaminase", "protein_glutaminase"):
                items.append(f"{enzyme_label(e)} is a modifier: it converts glutamine to glutamate (free glutamate, more acid) without cleaving peptide bonds.")
    else:
        items.append(f"Add {enzyme_label(enz[0])} at {es_total:.1f} % (w/w of protein). Use activity-standardised enzyme and record lot and units.")
    items.append(f"Incubate {c['hydrolysis_time_h']:.1f} h with continuous stirring.")
    for e in enz:
        try:
            tier, note = enzyme_cost(e)
            items.append(f"Cost class of {enzyme_label(e)}: {TIER_TEXT[tier]}. {note}.")
        except Exception:
            pass
    items.append("Take 1 mL samples at 0.25, 0.5, 1, 2 h and at the end; stop each sample with formic acid (1 % v/v), not by boiling, so that deamidation-prone peptides are not altered before they are measured; freeze at −20 °C.")
    steps.append({"title": ("Hydrolysis — one-pot cocktail" if cocktail else f"Hydrolysis — {enzyme_label(enz[0])}"), "items": items})
    if c.get("heat_temperature_c"):
        sug = sugar_name(c.get("sugar_type"))
        steps.append({"title": "Maillard heat step (meaty / brothy targets) — also inactivates the enzymes", "items": [
            f"Add {sug} at {c.get('sugar_pct', 0):.1f} % (w/w of hydrolysate solids); adjust water activity to ≈ {c.get('water_activity_heat', 0.6):.2f} (concentrate or add carrier).",
            f"Heat at {c['heat_temperature_c']:.0f} °C for {c.get('heat_time_min') or 0:.0f} min in a sealed, pressure-rated vessel (temperatures above 100 °C need a rated reactor); cool rapidly to < 30 °C. This step also destroys the enzymes, so no separate inactivation step is needed.",
            "Measure available lysine (OPA / furosine), HMF and acrylamide (LC-MS/MS) and, if possible, CML. Compare with the predicted values in the heat-step table (end of this section) before any tasting."]})
        steps.append({"title": "Clarify", "items": ["Centrifuge 10 000 × g, 15 min, 4 °C; keep the supernatant (soluble hydrolysate)."]})
    else:
        steps.append({"title": "Stop the reaction and clarify", "items": [
            "Inactivate the enzyme(s) with the mildest heat that leaves no residual activity (typically 80–95 °C for 5–10 min depending on the enzyme; confirm with an activity assay and keep the time short), or lower the pH to 3–4 where the enzymes are inactive and the hydrolysate may be acidic. Cool to 4 °C. Heating changes peptides chemically — see the stability notes below.",
            "Centrifuge 10 000 × g, 15 min, 4 °C; keep the supernatant (soluble hydrolysate)."]})
    steps.append({"title": "Quality control and analysis", "items": [
        "Degree of hydrolysis by OPA or TNBS on each time-course sample; compare with the predicted DH.",
        "Targeted LC-MS/MS (MRM) for the shortlisted peptides against synthetic standards (isotope-labelled if possible): release over time and yield in the final product.",
        "Total free amino acids (glutamate, aspartate) and bitterness by an e-tongue or a trained panel on the final product."]})
    expected = [
        f"Degree of hydrolysis ≈ {proc['metrics']['degree_of_hydrolysis']:.0f} %.",
        f"{proc['metrics']['n_targets_released']} of the selected target peptides released "
        f"({', '.join(proc['metrics'].get('released_targets', [])[:8])}).",
        f"Predicted pool bitterness {proc['metrics']['pool_bitter']:.2f} (0–1).",
        f"Total incubation {c['hydrolysis_time_h']:.1f} h at one pH and temperature. Predicted share of the target peptides in the hydrolysate is small (≈ {100 * proc['metrics']['target_yield']:.2f} %): expect peptide-level yields in the mg/g range or below, which is why targeted LC-MS/MS is needed."]
    return {"steps": steps, "expected": expected, "stability": HEAT_STABILITY}


HEAT_STABILITY = [
    "Heating a hydrolysate (inactivation at 80–95 °C, and especially the Maillard step) is not only physical denaturation of the enzyme; it can also chemically change the peptides you want to deliver, so the predicted taste may no longer apply to the product.",
    "N-terminal Gln cyclises to pyroglutamate (−17.03 Da) and N-terminal Glu more slowly (−18.01 Da). Many shortlisted peptides start with Glu.",
    "Asn and Gln deamidate (+0.98 Da), fastest at neutral–alkaline pH and next to Gly; Asp-Pro and Asp-Gly bonds can hydrolyse.",
    "Cys and Met oxidise (+16 Da; Cys disulfide dimers); at alkaline pH with heat Cys can undergo β-elimination (lanthionine, lysinoalanine).",
    "Residual reducing sugars start Maillard reactions even during inactivation; the simulation only models this in the deliberate heat step.",
    "How to check: run the shortlisted peptides (spiked into the hydrolysate and as synthetic standards) through the exact inactivation or heat step and compare with an unheated control by LC-MS/MS for the mass shifts above; report the fraction intact (Gate G4). Use the lowest temperature and shortest time that abolish enzyme activity, keep pH 5–7 during heating, or inactivate by a pH drop where the product allows it.",
]


def doe_runs(proc: dict) -> List[Dict[str, str]]:
    """Small verification design around the recommended point, using the model's own sensitivity grid."""
    c = proc["condition"]
    base = f"pH {c['pH']:.1f}; {c['temperature_c']:.0f} °C; {c['hydrolysis_time_h']:.1f} h; E/S {c['enzyme_substrate_ratio']:.1f} %"
    return [
        {"run": "C (×3)", "setting": base, "purpose": "centre point, replicate → run-to-run variance"},
        {"run": "pH −0.5 / +0.5", "setting": "pH shifted", "purpose": "pH tolerance (design space panel a)"},
        {"run": "T −5 / +5 °C", "setting": "temperature shifted", "purpose": "temperature tolerance (design space panel a)"},
        {"run": "time ×0.5 / ×1.5", "setting": f"{c['hydrolysis_time_h'] * 0.5:.1f} h / {c['hydrolysis_time_h'] * 1.5:.1f} h", "purpose": "time sensitivity (panel b)"},
        {"run": "E/S ×0.5", "setting": f"{c['enzyme_substrate_ratio'] * 0.5:.1f} %", "purpose": "cheaper enzyme load: does the target release survive?"},
    ]


# ───────────────────────────── laboratory validation protocol ──────────────────────────

def assay_plan(r: dict, panel: List[dict]) -> Dict[str, Any]:
    w = r.get("taste_weights") or {}
    seqs = [x["sequence"] for x in panel if x["role"] == "candidate"]
    has_thiol = any(set(s) & set("CMW") for s in seqs)
    receptors = []
    if w.get("kokumi", 0) > 0 or w.get("meaty", 0) > 0 or w.get("brothy", 0) > 0 or w.get("mouthfulness", 0) > 0:
        receptors.append({
            "target": "CaSR (kokumi)", "cells": "HEK293 expressing human CaSR (stable line preferred)",
            "readout": "intracellular Ca²⁺ (Fluo-4 / Calbryte) or IP-One HTRF",
            "buffer": "HBSS, 20 mM HEPES, extracellular Ca²⁺ clamped at the EC10–EC20 of Ca²⁺ determined that day (kokumi peptides are positive allosteric modulators and show no effect at saturating Ca²⁺)",
            "positive": "glutathione (γ-Glu-Cys-Gly) and γ-Glu-Val-Gly; cinacalcet as assay-window control",
            "negative": "NPS-2143 (CaSR antagonist) must abolish the response; mock-transfected cells must not respond"})
    if w.get("umami", 0) > 0 or w.get("meaty", 0) > 0 or w.get("brothy", 0) > 0 or w.get("mouthfulness", 0) > 0:
        receptors.append({
            "target": "T1R1/T1R3 (umami)", "cells": "HEK293 co-expressing human T1R1, T1R3 and Gα16gust44",
            "readout": "intracellular Ca²⁺", "buffer": "HBSS, 20 mM HEPES, pH 7.4",
            "positive": "L-glutamate (MSG) alone and with 0.2–1 mM IMP (synergy control)",
            "negative": "parental cells (Gα16gust44 only); peptide + IMP to test for synergy rather than agonism"})
    if w.get("sweet", 0) > 0:
        receptors.append({
            "target": "T1R2/T1R3 (sweet)", "cells": "HEK293 co-expressing human T1R2, T1R3 and Gα16gust44",
            "readout": "intracellular Ca²⁺", "buffer": "HBSS, 20 mM HEPES, pH 7.4",
            "positive": "sucralose or acesulfame K", "negative": "lactisole (human T1R3 inhibitor); parental cells"})
    receptors.append({
        "target": "TAS2R panel (bitterness counter-screen)", "cells": "HEK293 expressing individual TAS2Rs (at least TAS2R1, 4, 5, 8, 14, 39, 46) with Gα16gust44",
        "readout": "intracellular Ca²⁺", "buffer": "HBSS, 20 mM HEPES, pH 7.4",
        "positive": "receptor-matched agonists (e.g. denatonium benzoate, flufenamic acid for TAS2R14, quinine)",
        "negative": "parental cells; the bitter counter-screen peptides in the panel table"})
    gates = [
        ("G1 Identity & purity", "[M+H]⁺ within 0.5 Da of the calculated mass; RP-HPLC purity ≥ 95 % (≥ 98 % for dose–response); counter-ion exchanged to acetate or chloride", "fail → re-synthesise"),
        ("G2 Receptor activity", "reproducible, concentration-dependent response in ≥ 3 independent experiments; Emax ≥ 20 % of the positive control; absent in parental / mock cells; blocked by the antagonist where one exists", "fail → drop peptide"),
        ("G3 Bitter counter-screen", "no response in the TAS2R panel up to the highest tested concentration, or EC50 ≥ 10× the target EC50", "fail → drop or debitter"),
        ("G4 Survives the process", "≥ 50 % of the spiked peptide recovered unmodified (no pyroglutamate, deamidation or oxidation products above 10 %) after a mock run of the recommended hydrolysis, enzyme-inactivation and heat step (LC-MS/MS)", "fail → choose a milder route"),
        ("G5 Sensory", "detection / recognition threshold from a triangle or 3-AFC test with food-grade material and a trained panel; target attribute rated above control, bitterness not", "fail → report as receptor-active only"),
    ]
    return {"receptors": receptors, "gates": gates, "thiol_note": has_thiol}


SYNTHESIS_NOTES = [
    "Fmoc solid-phase synthesis; purify by RP-HPLC; confirm by ESI-MS; determine net peptide content by amino-acid analysis so that concentrations are based on peptide, not powder weight.",
    "Trifluoroacetate (the usual HPLC counter-ion) can alter cell responses and is not acceptable for sensory work: exchange to acetate or hydrochloride and report the residual TFA.",
    "Store lyophilised at −20 °C, desiccated. Prepare stocks fresh in assay buffer; check by LC-MS that the stock is intact before each experiment.",
    "Peptides made in a research laboratory are not for human consumption. Sensory testing needs food-grade synthesis, a safety assessment and ethics approval.",
]
THIOL_NOTE = ("Peptides containing Cys, Met or Trp oxidise easily (Cys can dimerise through a disulfide, which changes both mass and activity). "
              "Handle under inert gas, use degassed buffers, and report the monomer / dimer ratio by LC-MS. Treat a loss of activity over a plate run as an oxidation artefact until excluded.")


# ───────────────────────────── benchmark and novelty (reader-facing) ──────────────────────

NOVELTY_SHORT = {"known (exact literature match)": "reported", "scramble of a known peptide": "scramble of a reported peptide",
                 "sub/superstring of a known peptide": "contains a reported peptide", "close to a known peptide (beyond chance)": "close to a reported peptide",
                 "novel (similarity within chance)": "not close to a reported peptide"}
BASELINE_NAME = {"aac_dpc_rf": "AAC+DPC random forest", "aac_dpc_svm": "AAC+DPC SVM", "scm": "SCM-style dipeptide propensity",
                 "physchem_lr": "15 physicochemical features", "single_feature": "best single feature", "esm_lr": "ESM-2 embedding only",
                 "esm_lit_lr": "ESM-2 + features (retrained)"}


def benchmark_summary(bench: dict) -> dict:
    """Rows and plain-language statements from models/taste_v2/benchmark.json (re-implemented method families on the identical split)."""
    if not bench:
        return {}
    rows, notes = [], []
    for t, r in bench["tasks"].items():
        m, ci, d = r["metrics"], r["ci"], r["diff_vs_taste_v2"]
        base = {k: v for k, v in m.items() if k in BASELINE_NAME and k not in ("esm_lit_lr", "esm_lr") and v.get("auc_bg") is not None}
        k_best = max(base, key=lambda k: base[k]["auc_bg"])
        dd = d[k_best].get("auc_bg")
        sig = bool(dd and dd["ci"][0] > 0)
        rows.append({"task": t, "n_pos": r["n_test_pos"], "ours": m["taste_v2"]["auc_bg"], "ours_ci": ci["taste_v2"].get("auc_bg"),
                     "best": BASELINE_NAME[k_best], "best_auc": base[k_best]["auc_bg"], "diff": dd["mean"] if dd else None,
                     "diff_ci": dd["ci"] if dd else None, "significant": sig,
                     "ours_ex": m["taste_v2"].get("auc_exneg"), "best_ex_name": None, "best_ex": None})
        ex = {k: v["auc_exneg"] for k, v in base.items() if v.get("auc_exneg") is not None}
        if ex and m["taste_v2"].get("auc_exneg") is not None:
            kx = max(ex, key=ex.get)
            rows[-1].update(best_ex_name=BASELINE_NAME[kx], best_ex=ex[kx])
            if ex[kx] > m["taste_v2"]["auc_exneg"] + 0.02:
                notes.append(f"Against benchmark negatives for {t}, {BASELINE_NAME[kx]} ({ex[kx]:.2f}) scores higher than taste_v2 ({m['taste_v2']['auc_exneg']:.2f}).")
        if not sig:
            notes.append(f"For {t}, taste_v2 is not significantly better than the strongest simple baseline ({BASELINE_NAME[k_best]}: baseline AUC {base[k_best]['auc_bg']:.2f}, taste_v2 {m['taste_v2']['auc_bg']:.2f}).")
    emb = [t for t, r in bench["tasks"].items() if abs(r["metrics"]["esm_lr"]["auc_bg"] - r["metrics"]["esm_lit_lr"]["auc_bg"]) < 0.02]
    if emb:
        notes.append("Adding the 15 physicochemical features to the ESM-2 embedding changes AUC by < 0.02 for " + ", ".join(emb) + ".")
    if "sweet" in bench["tasks"]:
        notes.append("Sweet: the benchmark evaluates the taste_v2 sweet classifier; the production sweet score comes from the dedicated sweet model plus rules, so its held-out AUC in the "
                     "performance table above can differ. Sweet has only 29 test positives and low precision; treat it as a weak ranker.")
    return {"rows": rows, "notes": notes, "note": bench.get("note", "")}


def docking_enrichment_summary(de: dict) -> dict:
    """Plain-language statements from results/analysis/docking_enrichment.json (known actives vs length-matched inactives)."""
    if not de:
        return {}
    rows, aucs_struct, aucs_pharm = [], [], []
    for key, v in de.items():
        rec, taste, ref = key.split("|")
        c = v["components"]
        g = lambda n: (c.get(n) or {}).get("auc")
        rows.append({"pocket": rec, "taste": taste, "ref": ref, "n": f"{v['n_pos']}/{v['n_neg']}", "affinity": g("GNINA affinity"),
                     "structural": g("structural (decoy-calibrated)"), "pharmacophore": g("pharmacophore"), "final_equal": g("final (pharmacophore + structural)")})
        for n, lst in (("structural (decoy-calibrated)", aucs_struct), ("pharmacophore", aucs_pharm)):
            if c.get(n):
                lst.append(c[n]["auc"])
    ci_incl = all((v["components"].get(n) or {"ci": [0, 1]})["ci"][0] <= 0.5 <= (v["components"].get(n) or {"ci": [0, 1]})["ci"][1]
                  for v in de.values() for n in ("GNINA affinity", "structural (decoy-calibrated)"))
    text = (f"In an enrichment test (known taste-active vs length-matched inactive peptides docked into each pocket), the GNINA affinity and the decoy-calibrated structural score "
            f"{'did not separate them (all intervals include AUC 0.5)' if ci_incl else 'separated them only weakly'}; the pharmacophore score did (AUC {min(aucs_pharm):.2f}–{max(aucs_pharm):.2f}). "
            "The score used for ranking in this report is therefore the sequence-compatibility (pharmacophore) score, a rule-based heuristic; GNINA poses, affinities and contacts appear in the pocket-fit screen, which shows whether a peptide fits the pocket, not that it binds or activates.")
    return {"rows": rows, "text": text, "structural_at_chance": ci_incl}


def published_predictors():
    """Published taste predictors and resources (data/published_predictors.csv; every DOI checked against Crossref, none re-run here)."""
    import csv
    from pathlib import Path
    f = Path(__file__).resolve().parent.parent.parent / "data" / "published_predictors.csv"
    return list(csv.DictReader(open(f))) if f.exists() else []
