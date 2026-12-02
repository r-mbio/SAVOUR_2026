"""
SAVOUR — journal-style report for a peptide-discovery run.

build_discovery_report(result, out_dir) writes
    <name>.html       self-contained (figures embedded), A4 print stylesheet
    <name>.pdf        typeset from the HTML with headless Chromium (skipped with a note if unavailable)
    <name>.md         plain-text version
    <name>_peptides.csv, <name>_validation_panel.csv, <name>.json
    figures/*.png

Everything in the report is read from the DiscoveryResult (including its metadata block: model validation,
calibration tables, versions), nothing is hard-coded; sections for docking and Maillard appear only when that
analysis was actually run, and an automatic integrity check lists what the reader should and should not trust.
"""
from __future__ import annotations

import base64
import csv
import html
import io
import json
import logging
import math
import random
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)

# Okabe-Ito colour-blind-safe palette
PALETTE = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73", "vermillion": "#D55E00",
           "sky": "#56B4E9", "purple": "#CC79A7", "yellow": "#F0E442", "grey": "#7A7A7A", "black": "#222222"}
ROUTE_STYLE = {"enzymatic": ("o", PALETTE["green"]), "cascade": ("s", PALETTE["blue"]),
               "synthesis_only": ("^", PALETTE["grey"])}
REC_LABEL = {"casr": "CaSR", "t1r1_t1r3": "T1R2a/T1R3\n(umami & sweet proxy)", "t2r": "TAS2R14\n(bitter proxy)"}
AXES_ORDER = ["umami", "kokumi", "sweet", "meaty", "brothy", "mouthfulness"]

REFERENCES = [
    "Charoenkwan P, Nantasenamat C, Hasan MM, Manavalan B, et al. BERT4Bitter: a bidirectional encoder representations from transformers (BERT)-based model for improving the prediction of bitter peptides. Bioinformatics. 2021;37:2556–2562. doi:10.1093/bioinformatics/btab133",
    "He Y, Liu K, Yu X, Yang H, et al. Building a kokumi database and machine learning-based prediction: a systematic computational study. J Chem Inf Model. 2024;64:2670–2680. doi:10.1021/acs.jcim.3c01728",
    "Nguyen NDH, Pham NT, Tran DT, Wei L, et al. xBitterT5: an explainable transformer-based framework with multimodal inputs for identifying bitter-taste peptides. J Cheminform. 2025;17. doi:10.1186/s13321-025-01078-1",
    "Amino Y, Nakazawa M, Kaneko M, et al. Structure–CaSR-activity relation of kokumi γ-glutamyl peptides. Chem Pharm Bull. 2016;64:1181–1189. doi:10.1248/cpb.c16-00293",
    "Charoenkwan P, Yana J, Schaduangrat N, et al. iBitter-SCM: identification and characterization of bitter peptides using a scoring card method with propensity scores of dipeptides. Genomics. 2020;112:2813–2822. doi:10.1016/j.ygeno.2020.03.019",
    "Charoenkwan P, Yana J, Nantasenamat C, Hasan MM, Shoombuatong W. iUmami-SCM: a novel sequence-based predictor for prediction and analysis of umami peptides using a scoring card method with propensity scores of dipeptides. J Chem Inf Model. 2020;60:6666–6678. doi:10.1021/acs.jcim.0c00707",
    "FAO/WHO. Evaluation of allergenicity of genetically modified foods. Report of a Joint FAO/WHO Expert Consultation on Allergenicity of Foods Derived from Biotechnology, 22–25 January 2001, Rome. FAO/WHO; 2001 (report, not indexed in Crossref).",
    "Geng Y, Mosyak L, Kurinov I, et al. Structural mechanism of ligand activation in human calcium-sensing receptor. eLife. 2016;5:e13662. doi:10.7554/eLife.13662",
    "Hodge JE. Dehydrated foods: chemistry of browning reactions in model systems. J Agric Food Chem. 1953;1:928–943. doi:10.1021/jf60015a004",
    "Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science. 2023;379:1123–1130. doi:10.1126/science.ade2574",
    "McNutt AT, Francoeur P, Aggarwal R, et al. GNINA 1.0: molecular docking with deep learning. J Cheminform. 2021;13:43. doi:10.1186/s13321-021-00522-2",
    "Mottram DS. Flavour formation in meat and meat products: a review. Food Chem. 1998;62:415–424. doi:10.1016/S0308-8146(98)00076-4",
    "Ney KH. Voraussage der Bitterkeit von Peptiden aus deren Aminosäurezusammensetzung. Z Lebensm Unters Forsch. 1971;147:64–68. doi:10.1007/BF01879606",
    "Ohsu T, Amino Y, Nagasaki H, et al. Involvement of the calcium-sensing receptor in human taste perception. J Biol Chem. 2010;285:1016–1022. doi:10.1074/jbc.M109.029165",
    "Rathore AS, Choudhury S, Arora A, Tijare P, Raghava GPS. ToxinPred 3.0: an improved method for predicting the toxicity of peptides. Comput Biol Med. 2024;179:108926. doi:10.1016/j.compbiomed.2024.108926",
    "Sharma N, Patiyal S, Dhall A, Pande A, Arora C, Raghava GPS. AlgPred 2.0: an improved method for predicting allergenic proteins and mapping of IgE epitopes. Brief Bioinform. 2021;22:bbaa294. doi:10.1093/bib/bbaa294",
    "The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023. Nucleic Acids Res. 2023;51:D523–D531. doi:10.1093/nar/gkac1052",
    "Yamasaki Y, Maekawa K. A peptide with delicious taste. Agric Biol Chem. 1978;42:1761–1765. doi:10.1271/bbb1961.42.1761",
    "Zhang F, Klebansky B, Fine RM, et al. Molecular mechanism for the umami taste synergism. Proc Natl Acad Sci USA. 2008;105:20930–20934. doi:10.1073/pnas.0810174106",
]


# ───────────────────────────── figures ─────────────────────────────────────────

from modules.reporting import report_content as RC


def _mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7.5, "legend.frameon": False,
        "figure.dpi": 100, "savefig.dpi": 220, "savefig.bbox": "tight", "figure.facecolor": "white",
    })
    return plt


def _save(fig, path: Path) -> str:
    fig.savefig(path, format="png")
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    import matplotlib.pyplot as plt
    plt.close(fig)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def fig_landscape(peps: List[dict], target_label: str, path: Path) -> Optional[str]:
    if not peps:
        return None
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    for route, (marker, color) in ROUTE_STYLE.items():
        sub = [p for p in peps if p.get("route") == route]
        if not sub:
            continue
        ax.scatter([p["bitter_score"] for p in sub], [p["target_score"] for p in sub],
                   s=[40 + 140 * p["confidence"] for p in sub], marker=marker, c=color, alpha=0.85,
                   edgecolors="white", linewidths=0.6, label=route.replace("_", " "))
    top = sorted(peps, key=lambda p: -p["rank_score"])[:8]
    for p in top:
        ax.annotate(p["sequence"], (p["bitter_score"], p["target_score"]), xytext=(4, 4),
                    textcoords="offset points", fontsize=7, color=PALETTE["black"])
    ax.set_xlabel("Predicted bitterness score (lower is better)")
    ax.set_ylabel("Weighted target score")
    ax.set_xlim(left=-0.01)
    ax.grid(alpha=0.25, linewidth=0.5)
    ax.legend(title="Release route", loc="lower right", title_fontsize=7.5)
    fig.tight_layout()
    return _save(fig, path)


def fig_heatmap(peps: List[dict], path: Path, n: int = 15) -> Optional[str]:
    if not peps:
        return None
    plt = _mpl()
    import numpy as np
    sub = peps[:n]
    cols = [a for a in AXES_ORDER if any(a in p["axis_scores"] for p in sub)] + ["bitter", "off-flavour", "toxicity"]
    M = np.array([[p["axis_scores"].get(c, 0.0) if c in AXES_ORDER else
                   {"bitter": p["bitter_score"], "off-flavour": p["off_flavour_risk"], "toxicity": p["toxicity_risk"]}[c]
                   for c in cols] for p in sub])
    fig, ax = plt.subplots(figsize=(5.6, 0.28 * len(sub) + 1.2))
    im = ax.imshow(M, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(len(cols)), cols, rotation=40, ha="right")
    ax.set_yticks(range(len(sub)), [f"{p['rank']}. {p['sequence']}" for p in sub])
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=6.5,
                    color="white" if M[i, j] < 0.55 else "black")
    ax.axvline(len(cols) - 3.5, color="white", linewidth=2)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("score (0–1)")
    fig.tight_layout()
    return _save(fig, path)


def fig_protein_map(peps: List[dict], path: Path, max_proteins: int = 6, n: int = 15) -> Optional[str]:
    sub = [p for p in peps[:n] if p.get("parent_protein") and p["parent_protein"] != "direct_input"]
    if not sub:
        return None
    plt = _mpl()
    counts: Dict[str, int] = {}
    for p in sub:
        counts[p["parent_protein"]] = counts.get(p["parent_protein"], 0) + 1
    parents = [k for k, _ in sorted(counts.items(), key=lambda kv: -kv[1])][:max_proteins]
    fig, ax = plt.subplots(figsize=(6.0, 0.55 * len(parents) + 0.9))
    cmap = plt.get_cmap("viridis")
    for i, name in enumerate(parents):
        ends = [p["end"] for p in sub if p["parent_protein"] == name]
        length = max(ends + [max(p["end"] for p in peps if p["parent_protein"] == name)])
        ax.barh(i, length, height=0.18, color="#DDDDDD")
        for p in sub:
            if p["parent_protein"] == name:
                ax.barh(i, p["end"] - p["start"], left=p["start"], height=0.5, color=cmap(1 - (p["rank"] - 1) / max(1, n)))
                ax.text(p["start"], i + 0.34, f"{p['rank']}", fontsize=6.5, ha="left", va="bottom")
    ax.set_yticks(range(len(parents)), [x[:34] for x in parents])
    ax.set_xlabel("Residue position in parent protein (numbers = peptide rank)")
    ax.invert_yaxis()
    fig.tight_layout()
    return _save(fig, path)


def fig_processes(procs: List[dict], path: Path) -> Optional[str]:
    if not procs:
        return None
    import textwrap
    plt = _mpl()
    labels = [f"#{p['rank']} " + textwrap.fill(abbr(" + ".join(p["enzymes"])), 28) for p in procs]
    metrics = [("Target share of\nhydrolysate (%)", [100 * p["metrics"]["target_yield"] for p in procs], PALETTE["green"]),
               ("Predicted pool\nbitterness", [p["metrics"]["pool_bitter"] for p in procs], PALETTE["vermillion"]),
               ("Degree of\nhydrolysis (%)", [p["metrics"]["degree_of_hydrolysis"] for p in procs], PALETTE["blue"])]
    fig, axes = plt.subplots(1, 3, figsize=(6.6, 0.75 * len(procs) + 1.4), sharey=True)
    for ax, (title, vals, color) in zip(axes, metrics):
        ax.barh(range(len(procs)), vals, color=color, height=0.55)
        ax.set_title(title, fontsize=7.8)
        for i, v in enumerate(vals):
            ax.text(v, i, f" {v:.2f}" if v < 10 else f" {v:.0f}", va="center", fontsize=7)
        ax.set_xlim(0, max(vals + [1e-9]) * 1.35)
        ax.grid(axis="x", alpha=0.25, linewidth=0.5)
    axes[0].set_yticks(range(len(procs)), labels)
    axes[0].invert_yaxis()
    fig.tight_layout()
    return _save(fig, path)


def fig_odorants(maillard: dict, path: Path, n: int = 9) -> Optional[str]:
    comps = (maillard or {}).get("compounds") or []
    if not comps:
        return None
    plt = _mpl()
    colors = {"meaty": PALETTE["vermillion"], "brothy": PALETTE["orange"], "roasted": PALETTE["purple"],
              "malty": PALETTE["sky"], "caramel": PALETTE["yellow"], "sulfury": PALETTE["grey"],
              "floral": PALETTE["green"]}
    sub = comps[:n]
    fig, ax = plt.subplots(figsize=(5.4, 0.3 * len(sub) + 1.0))
    vals = [math.log10(1 + c["odour_activity"]) for c in sub]
    ax.barh(range(len(sub)), vals, color=[colors.get(c["class"], PALETTE["grey"]) for c in sub], height=0.6)
    ax.set_yticks(range(len(sub)), [c["name"] for c in sub])
    ax.invert_yaxis()
    ax.set_xlabel("log10(1 + relative odour activity)  [formation ÷ odour threshold]")
    handles = [plt.Rectangle((0, 0), 1, 1, color=col) for k, col in colors.items() if any(c["class"] == k for c in sub)]
    ax.legend(handles, [k for k in colors if any(c["class"] == k for c in sub)], loc="lower right", ncol=2)
    ax.grid(axis="x", alpha=0.25, linewidth=0.5)
    fig.tight_layout()
    return _save(fig, path)


def fig_docking(peps: List[dict], path: Path) -> Optional[str]:
    rows = [p for p in peps if p.get("docking")]
    if not rows:
        return None
    plt = _mpl()
    import numpy as np
    recs = [r for r in rows[0]["docking"].keys() if r != "sweet_t1r2_t1r3"]   # same pocket as T1R1/T1R3 -> one column
    M = np.full((len(rows), len(recs)), np.nan)
    A = [[None] * len(recs) for _ in rows]
    for i, p in enumerate(rows):
        for j, r in enumerate(recs):
            d = p["docking"].get(r) or {}
            if d.get("final_score") is not None and d.get("method") != "failed":
                M[i, j] = d["final_score"]
            A[i][j] = d.get("affinity_kcal_mol")
    fig, ax = plt.subplots(figsize=(5.2, 0.34 * len(rows) + 1.3))
    im = ax.imshow(M, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(len(recs)), [REC_LABEL.get(r, r) for r in recs], rotation=25, ha="right")
    ax.set_yticks(range(len(rows)), [f"{p['rank']}. {p['sequence']}" for p in rows])
    for i in range(len(rows)):
        for j in range(len(recs)):
            if A[i][j] is not None and not np.isnan(M[i, j]):
                ax.text(j, i, f"{A[i][j]:.1f}", ha="center", va="center", fontsize=6.5,
                        color="white" if M[i, j] < 0.55 else "black")
            else:
                why = {"timeout": "timed out", "no_pose_in_pocket": "no pose\nin pocket", "ligand_build_failed": "build failed"}.get(
                    (rows[i]["docking"].get(recs[j]) or {}).get("failure") or "", "n/a")
                ax.text(j, i, why, ha="center", va="center", fontsize=6.5, color=PALETTE["grey"])
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("share of length-matched decoys out-scored")
    fig.tight_layout()
    return _save(fig, path)


def fig_validation(meta: dict, path: Path) -> Optional[str]:
    comp = (meta or {}).get("taste_model_validation")
    if not comp or "v1_esm35m" not in comp or "v2_current" not in comp:
        return None
    plt = _mpl()
    import numpy as np
    tasks = ["kokumi", "umami", "bitter", "sweet"]
    v1 = [comp["v1_esm35m"]["tasks"][t]["auc_vs_background"] for t in tasks]
    v2 = [comp["v2_current"]["tasks"][t]["auc_vs_background"] for t in tasks]
    ex1 = [comp["v1_esm35m"]["tasks"][t].get("auc_vs_experimental_negatives") for t in tasks]
    ex2 = [comp["v2_current"]["tasks"][t].get("auc_vs_experimental_negatives") for t in tasks]
    fig, axes = plt.subplots(1, 2, figsize=(6.2, 2.5), sharey=True)
    x = np.arange(len(tasks))
    axes[0].bar(x - 0.19, v1, 0.38, color=PALETTE["grey"], label="previous model")
    axes[0].bar(x + 0.19, v2, 0.38, color=PALETTE["blue"], label="model used here")
    axes[0].set_title("Positives vs random protein fragments")
    axes[1].bar(x - 0.19, [e or 0 for e in ex1], 0.38, color=PALETTE["grey"])
    axes[1].bar(x + 0.19, [e or 0 for e in ex2], 0.38, color=PALETTE["blue"])
    axes[1].set_title("Positives vs benchmark negatives")
    for ax, vals in ((axes[0], v1 + v2), (axes[1], ex1 + ex2)):
        ax.set_xticks(x, tasks)
        ax.axhline(0.5, color="black", linewidth=0.6, linestyle="--")
        ax.set_ylim(0.4, 1.0)
        ax.grid(axis="y", alpha=0.25, linewidth=0.5)
    for j, e in enumerate(ex2):
        if e is None:
            axes[1].text(j, 0.45, "n/a", ha="center", fontsize=7, color=PALETTE["grey"])
    axes[0].set_ylabel("ROC-AUC (held-out)")
    axes[0].legend(loc="upper right")
    fig.tight_layout()
    return _save(fig, path)


# ───────────────────────────── tables / text ──────────────────────────────────

def _esc(x: Any) -> str:
    return html.escape(str(x))


def _fmt(x: Any, nd: int = 2) -> str:
    if x is None:
        return "—"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, (int,)):
        return str(x)
    if isinstance(x, float):
        return f"{x:.{nd}f}"
    return _esc(x)


def _table(headers: List[str], rows: List[List[Any]], caption: str, num: int, cls: str = "") -> str:
    th = "".join(f"<th>{_esc(h)}</th>" for h in headers)
    body = "".join("<tr>" + "".join(f"<td>{c if isinstance(c, str) and c.startswith('<') else _fmt(c)}</td>" for c in r)
                   + "</tr>" for r in rows)
    return (f'<table class="{cls}"><caption><b>Table {num}.</b> {caption}</caption>'
            f"<thead><tr>{th}</tr></thead><tbody>{body}</tbody></table>")


def _figure(src: Optional[str], caption: str, num: Any, read: str = "") -> str:
    if not src:
        return ""
    how = f'<div class="read"><b>How to read it.</b> {read}</div>' if read else ""
    return (f'<div class="figblock"><figure><img src="{src}" alt="Figure {num}"/>'
            f'<figcaption><b>Figure {num}.</b> {caption}</figcaption></figure>{how}</div>')


def integrity_checks(r: dict) -> List[Tuple[str, str, str]]:
    """(status, check, detail) with status in ok / warn / fail."""
    md = r.get("metadata") or {}
    out: List[Tuple[str, str, str]] = []
    be = r.get("scoring_backend", "")
    out.append(("ok" if be.startswith("taste_v2") else "warn", "Taste model",
                f"active scorer: {be}" + ("" if be.startswith("taste_v2") else " — the validated taste_v2 model was not active")))
    out.append(("ok" if md.get("calibrated_against_random_fragments") else "warn", "Calibration against random fragments",
                "percentiles computed against length-matched random food-protein fragments"
                if md.get("calibrated_against_random_fragments") else "scores are NOT calibrated (raw model output)"))
    peps = r.get("peptides") or []
    out.append(("ok" if peps else "fail", "Candidates", f"{len(peps)} peptide(s) passed all constraints "
                f"({r.get('n_passing', 0)} before de-duplication)"))
    W = r.get("taste_weights") or None
    sup = [(p, RC.literature_support(p, W)) for p in peps]
    lit = [(p, ls) for p, ls in sup if ls["cls"] in ("cited", "database")]
    n_cited = sum(1 for _, ls in lit if ls["cls"] == "cited")
    n_other = sum(1 for _, ls in sup if ls["cls"] == "other")
    n_tr = sum(1 for p, _ in lit if RC.is_trained_on(p["sequence"]))
    if lit:
        out.append(("warn", "Literature overlap", f"{len(lit)} of {len(peps)} ranked peptides are listed for the targeted taste in our curated tables; {n_cited} {'names' if n_cited == 1 else 'name'} a paper and "
                    f"{len(lit) - n_cited} come from database or benchmark files only. {'all ' + str(n_tr) if n_tr == len(lit) else str(n_tr) + ' of the ' + str(len(lit))} {'is' if n_tr == 1 else 'are'} in the model's training or validation data, so they show recall; "
                    "the citations are as recorded in our tables and have not been checked against the papers" + (f". {n_other} more are reported only for a taste this run is not targeting" if n_other else "")))
    else:
        out.append(("ok", "Literature overlap", "none of the ranked peptides is listed for the targeted taste in our curated tables, so every one is a new prediction and none is recall of training data"))
    dock = [p for p in peps if p.get("docking")]
    if dock:
        gn = sum(1 for p in dock for d in p["docking"].values() if d.get("method") == "gnina+heuristic")
        tot = sum(len(p["docking"]) for p in dock)
        out.append(("ok" if gn else "warn", "Docking", f"{gn}/{tot} peptide–receptor dockings placed the peptide inside the pocket. "
                    "That is a geometric check; it does not show the peptide activates the receptor"))
    else:
        out.append(("warn", "Docking", "not performed for this run (set run_docking_top to include it)"))
    procs = r.get("processes") or []
    ver = [p for p in procs if p.get("verified")]
    out.append(("ok" if ver else "warn", "Process verification",
                f"{len(ver)}/{len(procs)} recommended process(es) re-simulated end-to-end (safety gate, Maillard, volatiles)"))
    blocked = [p for p in procs if (p.get("verified_summary") or {}).get("safety_blocked")]
    if blocked:
        out.append(("fail", "Safety gate", f"{len(blocked)} recommended process(es) were BLOCKED by the safety gate"))
    else:
        out.append(("ok", "Safety gate", "no recommended process was blocked (screening estimate, not clearance)"))
    for w in r.get("scoring_warnings") or []:
        out.append(("warn", "Run warning", w))
    return out


def _target_label(r: dict) -> str:
    w = r.get("taste_weights") or {}
    return " + ".join(f"{k} {v:.2f}" for k, v in sorted(w.items(), key=lambda kv: -kv[1]))


def _master_consensus() -> dict:
    """(sequence, task) -> (number of independent sources, sources) from the rebuilt master table."""
    out = {"pos": {}}
    path = Path(__file__).resolve().parent.parent.parent / "data" / "peptides" / "taste_master.csv"
    if path.exists():
        for row in csv.DictReader(open(path)):
            if row["label"] == "1":
                srcs = [x for x in row["sources"].split(";") if x]
                out["pos"][(row["sequence"], row["task"])] = (int(row["n_sources"]), srcs)
    return out


def abbr(text: str) -> str:
    """Compact enzyme names for tables."""
    for a, b in (("aspergillus_oryzae_protease", "A. oryzae prot."), ("aminopeptidase_n", "APN"),
                 ("carboxypeptidase_", "CP"), ("prolyl_endopeptidase", "PEP"), ("protein_glutaminase", "PG"),
                 ("→", " → ")):
        text = text.replace(a, b)
    return text.replace("  ", " ")


def validation_panel(r: dict, n_top: int = 10, seed: int = 7) -> List[dict]:
    """Assay panel: top candidates, rank-spread mid/low controls, scrambled-sequence negatives, literature positives
    for the target taste, and bitter counter-screen peptides."""
    from modules.discovery import knowledge
    rng = random.Random(seed)
    peps = r.get("peptides") or []
    rows: List[dict] = []
    for p in peps[:n_top]:
        rows.append({"role": "candidate", "sequence": p["sequence"], "rank": p["rank"], "rationale": "top-ranked",
                     "predicted_target": p["target_score"], "predicted_bitter": p["bitter_score"]})
    rest = peps[n_top:]
    for p in rest[::max(1, len(rest) // 4)][:4]:
        rows.append({"role": "rank-spread control", "sequence": p["sequence"], "rank": p["rank"],
                     "rationale": "mid/low-ranked among passing peptides (tests whether the ranking carries signal)",
                     "predicted_target": p["target_score"], "predicted_bitter": p["bitter_score"]})
    seen = {x["sequence"] for x in rows}
    for p in peps[:5]:
        letters = list(p["sequence"])
        for _ in range(20):
            rng.shuffle(letters)
            s = "".join(letters)
            if s != p["sequence"] and s not in seen:
                break
        else:
            continue
        seen.add(s)
        rows.append({"role": "scrambled negative", "sequence": s, "rank": None,
                     "rationale": f"composition-matched scramble of {p['sequence']} (sequence-specificity control)",
                     "predicted_target": None, "predicted_bitter": None})
    wanted = {"umami", "kokumi", "sweet"} & set((r.get("taste_weights") or {}).keys())
    if "meaty" in (r.get("taste_weights") or {}) or "brothy" in (r.get("taste_weights") or {}):
        wanted |= {"umami", "kokumi"}
    master = _master_consensus()
    def _papers(srcs):
        return RC.split_refs(list(srcs))[0]

    lit = [(seq, task, n, srcs) for (seq, task), (n, srcs) in master["pos"].items()
           if task in wanted and 3 <= len(seq) <= 6 and seq not in seen and n >= 2]
    lit.sort(key=lambda t: (-len(_papers(t[3])), -t[2], len(t[0]), t[0]))            # a named paper first, then the number of tables
    for seq, task, n, srcs in lit[:3]:
        seen.add(seq)
        pp = _papers(srcs)
        rows.append({"role": "literature positive", "sequence": seq, "rank": None,
                     "rationale": f"recorded as a {task} peptide in {n} curated tables" + (f", citing {', '.join(pp[:2])}" if pp else ", with no paper named in our data")
                                  + "; the tables list many of the same peptides, so this is one line of evidence, not several. Check it against its source before using it as a positive control",
                     "predicted_target": None, "predicted_bitter": None})
    bit = [(seq, n) for (seq, task), (n, srcs) in master["pos"].items()
           if task == "bitter" and n >= 3 and 3 <= len(seq) <= 6 and seq not in seen]
    bit.sort(key=lambda t: (-t[1], len(t[0]), t[0]))
    for seq, n in bit[:2]:
        rows.append({"role": "bitter counter-screen", "sequence": seq, "rank": None,
                     "rationale": f"recorded as bitter in {n} curated tables (tables that list many of the same peptides): positive control for the T2R cells; check the source before relying on it",
                     "predicted_target": None, "predicted_bitter": None})
    from modules.peptides.peptide_features import compute_mw
    for row in rows:
        row["mw_da"] = compute_mw(row["sequence"])
    return rows


def _summary_text(r: dict) -> str:
    peps = r.get("peptides") or []
    procs = r.get("processes") or []
    md = r.get("metadata") or {}
    s = (f"{r['n_proteins']} protein(s) ({r['n_residues']:,} residues) yielded {r['n_candidates']:,} candidate peptides; "
         f"{r['n_deep_scored']} were scored with the full model stack and {r['n_passing']} satisfied all constraints "
         f"(bitterness, off-flavour, toxicity, releasability and distinguishability from random protein fragments) "
         f"for the target <i>{_esc(_target_label(r))}</i>. ")
    if peps:
        t = peps[0]
        pct = f"{100 * t['background_percentile']:.1f}th percentile of random fragments" if t.get("background_percentile") is not None else "uncalibrated"
        s += (f"The top-ranked peptide, <b>{_esc(t['sequence'])}</b> (target score {t['target_score']:.2f}, {pct}, predicted bitterness "
              f"{t['bitter_score']:.2f}), is {'released by ' + _esc(RC.route_text(t)) if (t['releasing_enzymes'] or t['releasing_cascades']) else 'not releasable by the tested enzymes'}. ")
    if procs:
        p = procs[0]
        c = p["condition"]
        s += (f"The best predicted process is <b>{_esc(RC.proc_name(p))}</b>, one pot, {c['hydrolysis_time_h']} h at E/S "
              f"{c['enzyme_substrate_ratio']} %, releasing {p['metrics']['n_targets_released']} of the selected peptides at a predicted "
              f"pool bitterness of {p['metrics']['pool_bitter']:.2f}. ")
    s += ("All values are model predictions that require confirmation by peptide synthesis, receptor assays and sensory evaluation "
          "(Section 5 gives a validation protocol).")
    return s


# ───────────────────────────── build ──────────────────────────────────────────

def build_discovery_report(result: Any, out_dir: Path, basename: str = "discovery_report",
                           make_pdf: bool = True) -> Dict[str, Any]:
    r = result.model_dump() if hasattr(result, "model_dump") else dict(result)
    out_dir = Path(out_dir)
    figdir = out_dir / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    md = r.get("metadata") or {}
    peps = r.get("peptides") or []
    procs = r.get("processes") or []
    tl = _target_label(r)

    figs = {
        "landscape": fig_landscape(peps, tl, figdir / "fig_landscape.png"),
        "heatmap": fig_heatmap(peps, figdir / "fig_heatmap.png"),
        "protein_map": fig_protein_map(peps, figdir / "fig_protein_map.png"),
        "docking": fig_docking(peps, figdir / "fig_docking.png"),
        "processes": fig_processes(procs, figdir / "fig_processes.png"),
        "validation": fig_validation(md, figdir / "fig_validation.png"),
    }
    heat_proc = next((p for p in procs if p.get("maillard")), None)
    figs["odorants"] = fig_odorants(heat_proc["maillard"], figdir / "fig_odorants.png") if heat_proc else None

    from modules.reporting import advanced_figures as AF
    import logging

    def _adv(name, fn, *a):
        try:
            return fn(*a)
        except Exception as exc:  # a failed optional figure must not sink the report
            logging.getLogger(__name__).warning("advanced figure %s failed: %s", name, exc)
            return None

    top_proc = procs[0] if procs else {}
    aroma = "brothy" if "broth" in tl.lower() else "meaty"
    figs["window"] = _adv("window", AF.fig_maillard_window, (heat_proc or {}).get("maillard", {}).get("inputs"),
                          figdir / "fig_maillard_window.png", aroma) if heat_proc else None
    figs["aroma_name"] = aroma
    figs["embedding"] = _adv("embedding", AF.fig_embedding_map, peps, figdir / "fig_embedding.png")
    figs["contacts"] = _adv("contacts", AF.fig_contacts, peps, figdir / "fig_contacts.png")
    figs["pareto"] = _adv("pareto", AF.fig_pareto, peps, figdir / "fig_pareto.png")
    figs["null_ctx"] = _adv("null_ctx", AF.fig_null_context, peps, r.get("taste_weights") or {}, figdir / "fig_null_context.png")
    figs["motifs"] = _adv("motifs", AF.fig_motifs, peps, figdir / "fig_motifs.png")
    figs["design_space"] = _adv("design_space", AF.fig_design_space, top_proc.get("design_space"), figdir / "fig_design_space.png")
    figs["waterfall"] = _adv("waterfall", AF.fig_waterfall, procs, figdir / "fig_waterfall.png")
    figs["profiles"] = _adv("profiles", AF.fig_process_profiles, procs, figdir / "fig_profiles.png")
    figs["curves"] = _adv("curves", AF.fig_model_curves, figdir / "fig_model_curves.png")
    curve_stats = _adv("curve_stats", AF.model_curve_stats)

    panel = validation_panel(r)
    checks = integrity_checks(r)
    from modules.hydrolysis.protease_rules import load_protease_registry
    roles = {k: ("modifier (residue-level, no bond cleavage)" if v.is_modifier else
                 "exopeptidase (terminal trimming)" if v.is_exopeptidase else "endoprotease")
             for k, v in load_protease_registry().items()}

    weights = r.get("taste_weights") or {}
    protocols = [RC.process_protocol(p, r) for p in procs[:1]]
    doe = RC.doe_runs(procs[0]) if procs else []
    assay = RC.assay_plan(r, panel)
    bench_path = Path(__file__).resolve().parent.parent.parent / "models" / "taste_v2" / "benchmark.json"
    bench = RC.benchmark_summary(json.loads(bench_path.read_text())) if bench_path.exists() else {}
    from modules.reporting import novelty as NOV
    de_path = Path(__file__).resolve().parent.parent.parent / "results" / "analysis" / "docking_enrichment.json"
    dock_enrich = RC.docking_enrichment_summary(json.loads(de_path.read_text())) if de_path.exists() else {}
    nov = {}
    for p_ in peps[:25]:
        try:
            nov[p_["sequence"]] = NOV.classify(p_["sequence"])
        except Exception:
            pass
    content = dict(
        bench=bench, dock_enrich=dock_enrich, nov=nov, nov_short=RC.NOVELTY_SHORT,
        stats=RC.stats(r), verdict=RC.verdict(r), glossary=RC.GLOSSARY, ck=lambda p: RC.checklist(p, weights), n_ticks=lambda p: RC.n_ticks(p, weights),
        pick_text=lambda p: RC.peptide_sentence(p, weights), status=lambda p, nov=None: RC.peptide_status(p, nov, weights), route=RC.route_text, proc_name=RC.proc_name, sugar_name=RC.sugar_name, tier_text=RC.TIER_TEXT, enzyme_label=RC.enzyme_label,
        protocols=protocols, doe=doe, assay=assay, synth_notes=RC.SYNTHESIS_NOTES, thiol_note=RC.THIOL_NOTE,
        curve_stats_by={x["task"]: x for x in (curve_stats or [])})
    ctx = dict(**content, target_name=str(r.get('target') or tl).replace('_', ' + '), roles=roles, r=r, md=md, peps=peps, procs=procs, figs=figs, curve_stats=curve_stats, panel=panel, checks=checks, tl=tl,
               summary=_summary_text(r), heat_proc=heat_proc, references=REFERENCES, published=RC.published_predictors(),
               esc=_esc, fmt=_fmt, abbr=abbr, rec_label=REC_LABEL, table=_table, figure=_figure)
    html_text = _render(ctx)
    (out_dir / f"{basename}.html").write_text(html_text, encoding="utf-8")

    with open(out_dir / f"{basename}_peptides.csv", "w", newline="") as fh:
        fh.write(r.get("csv") or "")
    with open(out_dir / f"{basename}_validation_panel.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["role", "sequence", "mw_da", "rank", "predicted_target", "predicted_bitter",
                                           "rationale"])
        w.writeheader()
        w.writerows(panel)
    (out_dir / f"{basename}.json").write_text(json.dumps(r, indent=2, default=str))
    (out_dir / f"{basename}.md").write_text(r.get("report_markdown") or "")

    paths = {"html": str(out_dir / f"{basename}.html"), "json": str(out_dir / f"{basename}.json"),
             "csv": str(out_dir / f"{basename}_peptides.csv"), "panel_csv": str(out_dir / f"{basename}_validation_panel.csv"),
             "markdown": str(out_dir / f"{basename}.md"), "figures": str(figdir), "pdf": None, "pdf_note": ""}
    if make_pdf:
        ok, note = html_to_pdf(out_dir / f"{basename}.html", out_dir / f"{basename}.pdf")
        paths["pdf"] = str(out_dir / f"{basename}.pdf") if ok else None
        paths["pdf_note"] = note
    paths["integrity"] = [{"status": s, "check": c, "detail": d} for s, c, d in checks]
    return paths


def html_to_pdf(html_path: Path, pdf_path: Path) -> Tuple[bool, str]:
    """Typeset the report with headless Chromium (Playwright). Returns (ok, note)."""
    try:
        from playwright.sync_api import sync_playwright
    except Exception as exc:
        return False, f"playwright not installed ({exc}); open the HTML and print to PDF"
    try:
        with sync_playwright() as pw:
            browser = pw.chromium.launch()
            page = browser.new_page()
            page.goto(html_path.resolve().as_uri())
            page.wait_for_load_state("load")
            page.pdf(path=str(pdf_path), format="A4", print_background=True, display_header_footer=True,
                     margin={"top": "18mm", "bottom": "18mm", "left": "16mm", "right": "16mm"},
                     header_template="<span></span>",
                     footer_template='<div style="font-size:8px;width:100%;text-align:center;color:#666">'
                                     'SAVOUR discovery report — page <span class="pageNumber"></span> / '
                                     '<span class="totalPages"></span></div>')
            browser.close()
        return True, "ok"
    except Exception as exc:
        logger.warning("PDF generation failed: %s", exc)
        return False, f"PDF generation failed ({exc}); the HTML report is complete"


def _render(ctx: dict, template: str = "discovery_report.html.j2") -> str:
    from jinja2 import Environment, FileSystemLoader, select_autoescape
    env = Environment(loader=FileSystemLoader(str(Path(__file__).parent)),
                      autoescape=select_autoescape(enabled_extensions=()), trim_blocks=True, lstrip_blocks=True)
    return env.get_template(template).render(**ctx)
