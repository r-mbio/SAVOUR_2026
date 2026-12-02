"""
SAVOUR — advanced report figures.

Every function takes plain dict/list data (from DiscoveryResult / SimulationResult dumps or stored tables), writes a PNG
and returns it as a data-URI (or None when the data needed is not available), so reports degrade gracefully.

  fig_maillard_window   time × temperature safe-operating window (lysine, acrylamide, aroma, feasibility)
  fig_embedding_map     t-SNE of ESM-2 embeddings: candidates vs known umami / kokumi / bitter peptides vs random fragments
  fig_contacts          docking interaction fingerprints (pocket residues × peptides, by interaction type)
  fig_model_curves      held-out ROC, precision–recall and score distributions with bootstrap CIs
  fig_design_space      robustness of the recommended process (pH × T and time × E/S objective maps)
  fig_waterfall         how the peptide pool, targets and bitterness evolve through the cascade
  fig_pareto            target score vs off-flavour vs toxicity front
  fig_motifs            residue enrichment, terminal preferences and sequence logo of the top peptides
  fig_null_context      where the candidates sit in the random-fragment score distribution
  fig_process_profiles  verified taste profile of each recommended process
"""
from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from modules.reporting.discovery_report import PALETTE, _mpl, _save

AA = "ACDEFGHIKLMNPQRSTVWY"
BASE = Path(__file__).resolve().parent.parent.parent


# ───────────────────────────── 1. Maillard operating window ─────────────────────────────

def maillard_window_data(inputs: dict, temps=None, times=None) -> Optional[dict]:
    from modules.chemistry import maillard_mechanistic as M
    kw = {k: v for k, v in inputs.items() if k != "chosen"}
    temps = np.array(temps if temps is not None else np.arange(90, 176, 5), dtype=float)
    times = np.array(times if times is not None else np.geomspace(5, 150, 14), dtype=float)
    shape = (len(temps), len(times))
    out = {k: np.full(shape, np.nan) for k in ("lys", "acr", "hmf", "cml", "meaty", "burnt", "brothy", "roasted")}
    for i, T in enumerate(temps):
        for j, t in enumerate(times):
            m = M.simulate(float(T), float(t), **kw)
            if m is None:
                continue
            out["lys"][i, j] = m.lysine_retention
            out["acr"][i, j] = m.acrylamide_ug_kg
            out["hmf"][i, j] = m.hmf_mg_kg
            out["cml"][i, j] = m.cml_mg_kg
            out["meaty"][i, j] = m.aroma.get("meaty", 0.0)
            out["brothy"][i, j] = m.aroma.get("brothy", 0.0)
            out["roasted"][i, j] = m.aroma.get("roasted", 0.0)
            out["burnt"][i, j] = m.aroma.get("burnt", 0.0)
    risk = lambda x, b: 1 - 2.0 ** (-x / b)
    safe = ((out["lys"] >= 0.7) & (risk(out["acr"], 200.0) < 0.4) & (risk(out["hmf"], 100.0) < 0.5)
            & (risk(out["cml"], 50.0) < 0.5) & (out["burnt"] <= 0.3))
    return {"temps": temps, "times": times, "safe": safe, **out}


def fig_maillard_window(inputs: Optional[dict], path: Path, aroma: str = "meaty") -> Optional[str]:
    if not inputs:
        return None
    d = maillard_window_data(inputs)
    if d is None:
        return None
    plt = _mpl()
    T, t = d["temps"], d["times"]
    X, Y = np.meshgrid(t, T)
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 5.6), sharex=True, sharey=True)
    chosen = inputs.get("chosen") or {}

    def finish(ax, title):
        ax.set_xscale("log")
        ax.set_title(title, fontsize=8.5)
        ax.contour(X, Y, d["safe"].astype(float), levels=[0.5], colors="black", linewidths=1.4)
        if chosen:
            ax.plot(chosen["time_min"], chosen["temperature_c"], marker="*", ms=13, mfc=PALETTE["yellow"], mec="black", mew=0.8, zorder=5)
        ax.set_xticks([10, 30, 60, 120], ["10", "30", "60", "120"])

    c = axes[0, 0].contourf(X, Y, 100 * d["lys"], levels=np.linspace(0, 100, 11), cmap="viridis")
    axes[0, 0].contour(X, Y, 100 * d["lys"], levels=[70], colors="white", linewidths=1.0, linestyles="--")
    fig.colorbar(c, ax=axes[0, 0], label="available lysine (%)")
    finish(axes[0, 0], "(a) Lysine retention (dashed: 70 %)")
    la = np.log10(np.clip(d["acr"], 0.5, None))
    c = axes[0, 1].contourf(X, Y, la, levels=np.linspace(-0.3, max(3.5, la.max()), 12), cmap="magma_r")
    axes[0, 1].contour(X, Y, d["acr"], levels=[147.0], colors="white", linewidths=1.0, linestyles="--")
    cb = fig.colorbar(c, ax=axes[0, 1]); cb.set_label("log10 acrylamide (µg/kg)")
    finish(axes[0, 1], "(b) Acrylamide (dashed: 147 µg/kg, risk 0.4)")
    c = axes[1, 0].contourf(X, Y, d[aroma], levels=np.linspace(0, 1, 11), cmap="YlOrRd")
    fig.colorbar(c, ax=axes[1, 0], label=f"{aroma} aroma (0–1)")
    finish(axes[1, 0], f"(c) Predicted {aroma} aroma")
    masked = np.where(d["safe"], d[aroma], np.nan)
    c = axes[1, 1].contourf(X, Y, masked, levels=np.linspace(0, 1, 11), cmap="YlOrRd")
    axes[1, 1].contourf(X, Y, (~d["safe"]).astype(float), levels=[0.5, 1.5], colors=["#e8e8e8"], hatches=["///"], alpha=0.6)
    fig.colorbar(c, ax=axes[1, 1], label=f"{aroma} aroma inside safe region")
    finish(axes[1, 1], "(d) Safe operating window")
    for ax in axes[1]:
        ax.set_xlabel("heating time (min, log scale)")
    for ax in axes[:, 0]:
        ax.set_ylabel("temperature (°C)")
    fig.tight_layout()
    return _save(fig, path)


# ───────────────────────────── 2. peptide-space map ─────────────────────────────────────

def _known_sets(max_per_task: int = 450, max_len: int = 12, seed: int = 3) -> Dict[str, List[str]]:
    rng = np.random.RandomState(seed)
    path = BASE / "data" / "peptides" / "taste_master.csv"
    sets: Dict[str, List[str]] = {"umami": [], "kokumi": [], "bitter": []}
    if path.exists():
        for r in csv.DictReader(open(path)):
            if r["label"] == "1" and r["task"] in sets and 2 <= len(r["sequence"]) <= max_len:
                sets[r["task"]].append(r["sequence"])
    for k, v in sets.items():
        if len(v) > max_per_task:
            sets[k] = list(rng.choice(v, max_per_task, replace=False))
    return sets


def _background_sample(n: int = 300, max_len: int = 12, seed: int = 4) -> List[str]:
    try:
        z = np.load(BASE / "data" / "background" / "background_windows.npz", allow_pickle=False)
        seqs = [str(s) for s in z["seqs"] if len(str(s)) <= max_len]
        rng = np.random.RandomState(seed)
        return list(rng.choice(seqs, min(n, len(seqs)), replace=False))
    except Exception:
        return []


def embed_sequences(seqs: Sequence[str]) -> Optional[np.ndarray]:
    try:
        from pipeline.savoury_twin_pipeline import ensure_models
        ensure_models()
        from modules.taste import multitaste_model as mm
        if not (mm._taste_v2_model and mm._taste_v2_model._loaded):
            return None
        return mm._taste_v2_model.embed(list(seqs))
    except Exception:
        return None


def fig_embedding_map(peps: List[dict], path: Path) -> Optional[str]:
    if not peps:
        return None
    cands = [p["sequence"] for p in peps[:30]]
    known = _known_sets()
    bg = _background_sample()
    groups = [("random fragment", bg, PALETTE["grey"]), ("known bitter", known["bitter"], PALETTE["vermillion"]),
              ("known kokumi", known["kokumi"], PALETTE["purple"]), ("known umami", known["umami"], PALETTE["green"])]
    seqs = [s for _, g, _ in groups for s in g] + cands
    E = embed_sequences(seqs)
    if E is None or len(seqs) < 40:
        return None
    from sklearn.decomposition import PCA
    from sklearn.manifold import TSNE
    Z = PCA(n_components=min(30, E.shape[1], len(seqs) - 1), random_state=0).fit_transform((E - E.mean(0)) / (E.std(0) + 1e-6))
    perp = max(5, min(30, (len(seqs) - 1) // 4))
    XY = TSNE(n_components=2, perplexity=perp, init="pca", random_state=0, learning_rate="auto").fit_transform(Z)
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    i = 0
    for name, g, col in groups:
        n = len(g)
        ax.scatter(XY[i:i + n, 0], XY[i:i + n, 1], s=9, c=col, alpha=0.45, linewidths=0, label=f"{name} (n={n})")
        i += n
    C = XY[i:]
    ax.scatter(C[:, 0], C[:, 1], s=55, marker="*", c="black", edgecolors="white", linewidths=0.5, label=f"discovered candidates (n={len(cands)})", zorder=5)
    for k in range(min(3, len(cands))):
        ax.annotate(cands[k], C[k], xytext=(3, 3), textcoords="offset points", fontsize=6.5, zorder=6)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("t-SNE 1 (ESM-2 embedding space)"); ax.set_ylabel("t-SNE 2")
    ax.legend(loc="best", fontsize=6.5, markerscale=1.3)
    fig.tight_layout()
    return _save(fig, path)


# ───────────────────────────── 3. docking interaction fingerprints ─────────────────────

_TYPE_COLOR = {"contact": "#d9d9d9", "hydrophobic": PALETTE["orange"], "hbond": PALETTE["sky"], "salt_bridge": PALETTE["vermillion"]}
_TYPE_ORDER = ["contact", "hydrophobic", "hbond", "salt_bridge"]


def _reference_contact_residues(rec: str) -> set:
    try:
        from modules.docking import gnina_wrapper as gw
        pocket, ref = gw.pocket_files(rec)
        pts = [(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in ref.read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
        out = set()
        for chain, resi, resn, an, el, xyz in gw._pocket_atoms(pocket):
            if min(math.dist(xyz, p) for p in pts) <= 4.0:
                out.add((chain, int(resi)))
        return out
    except Exception:
        return set()


def fig_contacts(peps: List[dict], path: Path) -> Optional[str]:
    rows = [p for p in peps if p.get("docking")]
    recs = [r for r in ("casr", "t1r1_t1r3", "t2r") if rows and any((p["docking"].get(r) or {}).get("contacts") for p in rows)]
    if not recs:
        return None
    plt = _mpl()
    from matplotlib.colors import ListedColormap
    titles = {"casr": "CaSR (5K5S)", "t1r1_t1r3": "T1R2a/T1R3 (5X2M)", "t2r": "TAS2R14 (8RQL)"}
    fig, axes = plt.subplots(1, len(recs), figsize=(2.9 * len(recs) + 0.8, 5.2), squeeze=False)
    cmap = ListedColormap(["white"] + [_TYPE_COLOR[t] for t in _TYPE_ORDER])
    for ax, rec in zip(axes[0], recs):
        per = []
        for p in rows:
            per.append({(c["chain"], c["resi"], c["resn"]): c["type"] for c in (p["docking"].get(rec) or {}).get("contacts", [])})
        keys = sorted({k for d in per for k in d}, key=lambda k: (k[0], k[1]))
        strong = [k for k in keys if sum(1 for d in per if d.get(k, "contact") != "contact") >= 1 or sum(1 for d in per if k in d) >= 2]
        keys = strong or keys
        M = np.zeros((len(keys), len(rows)))
        for j, d in enumerate(per):
            for i, k in enumerate(keys):
                if k in d:
                    M[i, j] = 1 + _TYPE_ORDER.index(d[k])
        ref = _reference_contact_residues(rec)
        ax.imshow(M, aspect="auto", cmap=cmap, vmin=0, vmax=4, interpolation="nearest")
        ax.set_xticks(range(len(rows)), [p["sequence"] for p in rows], rotation=60, ha="right", fontsize=7)
        ax.set_yticks(range(len(keys)), [f"{k[2].title()}{k[1]}" + ("★" if (k[0], k[1]) in ref else "") for k in keys], fontsize=6.5)
        ax.set_title(titles.get(rec, rec), fontsize=8.5)
        ax.set_xticks(np.arange(-.5, len(rows)), minor=True); ax.set_yticks(np.arange(-.5, len(keys)), minor=True)
        ax.grid(which="minor", color="white", linewidth=0.8); ax.tick_params(which="minor", length=0)
        for s in ax.spines.values():
            s.set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=_TYPE_COLOR[t]) for t in _TYPE_ORDER]
    fig.legend(handles, ["contact ≤ 4 Å", "hydrophobic", "H-bond ≤ 3.5 Å", "salt bridge ≤ 4 Å"], loc="lower center", ncol=4, fontsize=7)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    return _save(fig, path)


# ───────────────────────────── 4. model performance curves ──────────────────────────────

def _boot_ci(y, s, fn, n=600, seed=0):
    rng = np.random.RandomState(seed)
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    vals = []
    for _ in range(n):
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        vals.append(fn(y[idx], s[idx]))
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def model_curve_stats() -> Optional[List[dict]]:
    path = BASE / "models" / "taste_v2" / "test_predictions.npz"
    if not path.exists():
        return None
    from sklearn.metrics import average_precision_score, roc_auc_score
    z = np.load(path)
    out = []
    for t in ("kokumi", "umami", "bitter", "sweet"):
        y, s, bg, ex = z[f"{t}_y"], z[f"{t}_score"], z[f"{t}_bg"].astype(bool), z[f"{t}_exneg"].astype(bool)
        mk = (y == 1) | bg
        yy, ss = (y[mk] == 1).astype(int), s[mk]
        if yy.sum() < 5:
            continue
        row = {"task": t, "n_pos": int(yy.sum()), "n_bg": int((1 - yy).sum()),
               "auc": float(roc_auc_score(yy, ss)), "ap": float(average_precision_score(yy, ss))}
        row["auc_lo"], row["auc_hi"] = _boot_ci(yy, ss, roc_auc_score)
        row["ap_lo"], row["ap_hi"] = _boot_ci(yy, ss, average_precision_score)
        mk2 = (y == 1) | ex
        if ex.sum() >= 10:
            y2, s2 = (y[mk2] == 1).astype(int), s[mk2]
            row.update(auc_ex=float(roc_auc_score(y2, s2)), n_ex=int(ex.sum()))
            row["auc_ex_lo"], row["auc_ex_hi"] = _boot_ci(y2, s2, roc_auc_score)
        out.append(row)
    return out


def fig_model_curves(path: Path) -> Optional[str]:
    p = BASE / "models" / "taste_v2" / "test_predictions.npz"
    if not p.exists():
        return None
    from sklearn.metrics import precision_recall_curve, roc_curve
    plt = _mpl()
    z = np.load(p)
    stats = {r["task"]: r for r in (model_curve_stats() or [])}
    tasks = [t for t in ("kokumi", "umami", "bitter", "sweet") if t in stats]
    cols = {"kokumi": PALETTE["purple"], "umami": PALETTE["green"], "bitter": PALETTE["vermillion"], "sweet": PALETTE["orange"]}
    fig, axes = plt.subplots(3, len(tasks), figsize=(1.9 * len(tasks) + 0.6, 6.2), squeeze=False)
    rng = np.random.RandomState(1)
    for j, t in enumerate(tasks):
        y, s, bg, ex = z[f"{t}_y"], z[f"{t}_score"], z[f"{t}_bg"].astype(bool), z[f"{t}_exneg"].astype(bool)
        mk = (y == 1) | bg
        yy, ss = (y[mk] == 1).astype(int), s[mk]
        st = stats[t]
        # bootstrap ROC band
        grid = np.linspace(0, 1, 101)
        tprs = []
        pos, neg = np.where(yy == 1)[0], np.where(yy == 0)[0]
        for _ in range(150):
            idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
            f, tp, _ = roc_curve(yy[idx], ss[idx]); tprs.append(np.interp(grid, f, tp))
        lo, hi = np.percentile(tprs, [2.5, 97.5], axis=0)
        f, tp, _ = roc_curve(yy, ss)
        ax = axes[0, j]
        ax.fill_between(grid, lo, hi, color=cols[t], alpha=0.2, linewidth=0)
        ax.plot(f, tp, color=cols[t], linewidth=1.6, label="vs random fragments")
        if "auc_ex" in st:
            mk2 = (y == 1) | ex
            f2, t2, _ = roc_curve((y[mk2] == 1).astype(int), s[mk2])
            ax.plot(f2, t2, color="black", linewidth=1.0, linestyle="--", label="vs benchmark negatives")
        ax.plot([0, 1], [0, 1], color="#bbb", linewidth=0.7)
        ax.set_title(f"{t}\nAUC {st['auc']:.2f} [{st['auc_lo']:.2f}–{st['auc_hi']:.2f}]", fontsize=8)
        ax.set_xlabel("false-positive rate", fontsize=7); ax.set_aspect("equal")
        if j == 0:
            ax.set_ylabel("ROC: true-positive rate", fontsize=7); ax.legend(fontsize=5.5, loc="lower right")
        pr, rc, _ = precision_recall_curve(yy, ss)
        ax = axes[1, j]
        ax.plot(rc, pr, color=cols[t], linewidth=1.6)
        ax.axhline(yy.mean(), color="#bbb", linewidth=0.7, linestyle=":")
        ax.set_title(f"AP {st['ap']:.2f} [{st['ap_lo']:.2f}–{st['ap_hi']:.2f}]", fontsize=7.5)
        ax.set_xlabel("recall", fontsize=7); ax.set_ylim(0, 1.02)
        if j == 0:
            ax.set_ylabel("precision", fontsize=7)
        ax = axes[2, j]
        bins = np.linspace(0, 1, 26)
        ax.hist(s[bg], bins=bins, color="#999", alpha=0.6, density=True, label="random fragments")
        ax.hist(s[y == 1], bins=bins, color=cols[t], alpha=0.65, density=True, label="known positives")
        if ex.sum() >= 10:
            ax.hist(s[ex], bins=bins, histtype="step", color="black", density=True, linewidth=1.2, label="benchmark negatives")
        ax.set_xlabel("model score", fontsize=7)
        if j == 0:
            ax.set_ylabel("density", fontsize=7); ax.legend(fontsize=5.5)
    fig.tight_layout()
    return _save(fig, path)


# ───────────────────────────── 5. process design space ──────────────────────────────────

def fig_design_space(ds: Optional[dict], path: Path) -> Optional[str]:
    if not ds:
        return None
    plt = _mpl()
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.2))

    def heat(ax, M, xs, ys, xl, yl, title, mark):
        M = np.array([[np.nan if v is None else v for v in r] for r in M], dtype=float)
        im = ax.imshow(M, aspect="auto", origin="lower", cmap="viridis")
        ax.set_xticks(range(len(xs)), [f"{x:g}" for x in xs], fontsize=7)
        ax.set_yticks(range(len(ys)), [f"{y:g}" for y in ys], fontsize=7)
        ax.set_xlabel(xl); ax.set_ylabel(yl); ax.set_title(title, fontsize=8.5)
        vmax = np.nanmax(M) if np.isfinite(M).any() else 1
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if np.isfinite(M[i, j]):
                    ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=5.8, color="white" if M[i, j] < 0.6 * vmax else "black")
        ax.plot(*mark, marker="s", ms=13, mfc="none", mec="white", mew=2.4)
        ax.plot(*mark, marker="s", ms=17, mfc="none", mec="black", mew=1.0)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03).set_label("process objective", fontsize=7)

    dph, dt = ds["delta_pH"], ds["delta_T"]
    heat(axes[0], ds["ph_temp"], dph, dt, "Δ pH", "Δ temperature (°C)", "(a) pH × temperature",
         (dph.index(0.0), dt.index(0.0)))
    b = ds["base"]
    tj = int(np.argmin([abs(t - b["time_h"]) for t in ds["times"]]))
    ei = int(np.argmin([abs(e - b["es"]) for e in ds["es"]]))
    heat(axes[1], ds["time_es"], ds["times"], ds["es"], "total hydrolysis time (h)", "enzyme : substrate (%)", "(b) time × E/S", (tj, ei))
    fig.tight_layout()
    return _save(fig, path)


# ───────────────────────────── 6. cascade waterfall ─────────────────────────────────────

def fig_waterfall(procs: List[dict], path: Path) -> Optional[str]:
    """Time course and end-of-process pool statistics of the recommended one-pot processes."""
    first = next((p for p in procs if p.get("step_stats")), None)
    if not first:
        return None
    from modules.hydrolysis.kinetic_hydrolysis import simulate_kinetics
    plt = _mpl()
    cols = [PALETTE["blue"], PALETTE["orange"], PALETTE["green"]]
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.9))
    ax = axes[0]
    for k, p in enumerate(procs):
        c = p["condition"]
        pts = simulate_kinetics(p["enzymes"], c["pH"], c["temperature_c"], max_time_h=c["hydrolysis_time_h"], n_points=40,
                                enzyme_substrate_ratio=c["enzyme_substrate_ratio"])
        if pts:
            ax.plot([0.0] + [q.time_h for q in pts], [0.0] + [q.dh_pct for q in pts], linewidth=1.6, color=cols[k % 3], label=f"#{p['rank']}")
    ax.set_xlabel("time (h)"); ax.set_ylabel("degree of hydrolysis (%)"); ax.set_title("(a) Hydrolysis time course", fontsize=8.5)
    ax.legend(fontsize=6.5)
    rows = [(p["rank"], p["step_stats"][-1]) for p in procs if p.get("step_stats")]
    x = np.arange(len(rows))
    ax = axes[1]
    ax.bar(x, [r["n_peptides"] for _, r in rows], color="#c9c9c9", width=0.6, label="peptides in pool")
    for i, (_, r) in enumerate(rows):
        ax.text(i, r["n_peptides"] * 1.01, f"{r['n_peptides']}", ha="center", va="bottom", fontsize=6.5)
    ax.set_ylim(0, max(r["n_peptides"] for _, r in rows) * 1.45); ax.set_ylabel("peptides in pool", fontsize=7)
    ax2 = ax.twinx()
    ax2.plot(x, [r["n_target"] for _, r in rows], marker="o", color=PALETTE["green"], linewidth=1.6, label="selected target peptides")
    ax2.set_ylim(0, max(1, max(r["n_target"] for _, r in rows)) * 1.4); ax2.set_ylabel("target peptides", fontsize=7, color=PALETTE["green"])
    ax2.spines["right"].set_visible(True)
    ax.set_xticks(x, [f"#{k}" for k, _ in rows]); ax.set_title("(b) Pool and targets", fontsize=8.5)
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=6, loc="upper right")
    ax = axes[2]
    w = 0.38
    ax.bar(x - w / 2, [r["good_share"] for _, r in rows], w, color=PALETTE["green"], label="passing constraints")
    ax.bar(x + w / 2, [r["bitter_share"] for _, r in rows], w, color=PALETTE["vermillion"], label="predicted bitterness")
    ax.set_xticks(x, [f"#{k}" for k, _ in rows]); ax.set_ylim(0, 1.0); ax.set_title("(c) Quality of the pool", fontsize=8.5)
    ax.legend(fontsize=6.3)
    fig.tight_layout()
    return _save(fig, path)


# ───────────────────────────── 7. Pareto front ──────────────────────────────────────────

def fig_pareto(peps: List[dict], path: Path) -> Optional[str]:
    if len(peps) < 3:
        return None
    plt = _mpl()
    fig, ax = plt.subplots(figsize=(5.4, 3.7))
    x = np.array([p["off_flavour_risk"] for p in peps]); y = np.array([p["target_score"] for p in peps])
    tox = np.array([p["toxicity_risk"] for p in peps]); conf = np.array([p["confidence"] for p in peps])
    sc = ax.scatter(x, y, c=tox, cmap="YlOrRd", vmin=0, vmax=max(0.3, tox.max()), s=30 + 120 * conf, edgecolors="#777", linewidths=0.5, alpha=0.9)
    par = [p for p in peps if p.get("pareto_optimal")]
    if par:
        px = np.array([p["off_flavour_risk"] for p in par]); py = np.array([p["target_score"] for p in par])
        order = np.argsort(px)
        ax.step(px[order], py[order], where="post", color=PALETTE["blue"], linewidth=1.2, alpha=0.7)
        ax.scatter(px, py, s=130, facecolors="none", edgecolors=PALETTE["blue"], linewidths=1.6, label="Pareto-optimal")
        for p in par[:10]:
            ax.annotate(p["sequence"], (p["off_flavour_risk"], p["target_score"]), xytext=(4, 4), textcoords="offset points", fontsize=7)
        ax.legend(loc="lower right")
    ax.set_xlabel("off-flavour risk (lower is better)"); ax.set_ylabel("weighted target score (higher is better)")
    ax.grid(alpha=0.25, linewidth=0.5)
    fig.colorbar(sc, ax=ax).set_label("toxicity risk")
    fig.tight_layout()
    return _save(fig, path)


# ───────────────────────────── 8. motif analysis ────────────────────────────────────────

def _logo(ax, seqs: List[str]) -> None:
    L = len(seqs[0])
    n = len(seqs)
    colors = {**{a: PALETTE["vermillion"] for a in "DE"}, **{a: PALETTE["blue"] for a in "KRH"},
              **{a: PALETTE["green"] for a in "STNQCY"}, **{a: "#333333" for a in "AVLIMFWPG"}}
    # draw letters as scaled polygons via TextPath for true height scaling
    from matplotlib.patches import PathPatch
    from matplotlib.textpath import TextPath
    from matplotlib.transforms import Affine2D
    from matplotlib.font_manager import FontProperties
    fp = FontProperties(family="DejaVu Sans", weight="bold")
    for pos in range(L):
        counts = {a: sum(1 for s in seqs if s[pos] == a) for a in AA}
        freqs = {a: c / n for a, c in counts.items() if c}
        H = -sum(f * math.log2(f) for f in freqs.values())
        info = max(0.0, math.log2(len(AA)) - (H + (len(AA) - 1) / (2 * math.log(2) * n)))
        y = 0.0
        for a, f in sorted(freqs.items(), key=lambda kv: kv[1]):
            h = f * info
            if h < 0.03:
                continue
            tp = TextPath((0, 0), a, size=1, prop=fp)
            bb = tp.get_extents()
            tr = Affine2D().translate(-bb.x0, -bb.y0).scale(0.9 / max(bb.width, 1e-6), h / max(bb.height, 1e-6)).translate(pos + 0.05, y)
            ax.add_patch(PathPatch(tr.transform_path(tp), facecolor=colors.get(a, "#333"), edgecolor="none"))
            y += h
    top_h = 0.0
    for pos in range(L):
        fr = {a: sum(1 for q in seqs if q[pos] == a) / n for a in AA}
        Hh = -sum(f * math.log2(f) for f in fr.values() if f)
        top_h = max(top_h, math.log2(len(AA)) - (Hh + (len(AA) - 1) / (2 * math.log(2) * n)))
    ax.set_xlim(0, L); ax.set_ylim(0, max(0.5, top_h * 1.1))
    ax.set_xticks(np.arange(L) + 0.5, [str(i + 1) for i in range(L)])
    ax.set_ylabel("bits")


def fig_motifs(peps: List[dict], path: Path) -> Optional[str]:
    if len(peps) < 5:
        return None
    plt = _mpl()
    top = [p["sequence"] for p in peps[:30]]
    bg = _background_sample(n=2000, max_len=max(len(s) for s in top))
    if len(bg) < 50:
        return None

    def freq(seqs):
        c = np.array([sum(s.count(a) for s in seqs) for a in AA], dtype=float) + 0.5
        return c / c.sum()
    ft, fb = freq(top), freq(bg)
    enr = np.log2(ft / fb)
    order = np.argsort(enr)
    fig = plt.figure(figsize=(7.0, 5.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05])
    ax = fig.add_subplot(gs[0, 0])
    ax.barh(range(20), enr[order], color=[PALETTE["green"] if v > 0 else PALETTE["grey"] for v in enr[order]], height=0.7)
    ax.set_yticks(range(20), [AA[i] for i in order], fontsize=7); ax.axvline(0, color="black", linewidth=0.6)
    ax.set_xlabel("log2(frequency in top peptides ÷ random fragments)"); ax.set_title("(a) Residue enrichment", fontsize=8.5)
    ax = fig.add_subplot(gs[0, 1])
    M = np.zeros((2, 20))
    for s in top:
        M[0, AA.index(s[0])] += 1; M[1, AA.index(s[-1])] += 1
    M /= len(top)
    Mb = np.zeros((2, 20))
    for s in bg:
        Mb[0, AA.index(s[0])] += 1; Mb[1, AA.index(s[-1])] += 1
    Mb /= len(bg)
    D = np.log2((M + 0.01) / (Mb + 0.01))
    im = ax.imshow(D, aspect="auto", cmap="PRGn", vmin=-3, vmax=3)
    ax.set_xticks(range(20), list(AA), fontsize=7); ax.set_yticks([0, 1], ["N-terminus", "C-terminus"])
    ax.set_title("(b) Terminal residue preference", fontsize=8.5)
    fig.colorbar(im, ax=ax, fraction=0.046).set_label("log2 enrichment", fontsize=7)
    ax = fig.add_subplot(gs[1, :])
    lens = {}
    for s in top:
        lens.setdefault(len(s), []).append(s)
    L, grp = max(lens.items(), key=lambda kv: len(kv[1]))
    if len(grp) >= 5:
        _logo(ax, grp)
        ax.set_title(f"(c) Sequence logo of the {len(grp)} top-ranked {L}-residue peptides", fontsize=8.5)
    else:
        ax.axis("off")
        ax.text(0.5, 0.5, "too few same-length peptides for a sequence logo", ha="center", va="center", fontsize=8, color=PALETTE["grey"])
    fig.tight_layout()
    return _save(fig, path)


# ───────────────────────────── 9. null-distribution context ─────────────────────────────

def fig_null_context(peps: List[dict], weights: Dict[str, float], path: Path) -> Optional[str]:
    try:
        z = np.load(BASE / "data" / "background" / "background_windows.npz", allow_pickle=False)
    except Exception:
        return None
    if not peps:
        return None
    names = [str(n) for n in z["axis_names"]]
    cols = [names.index(a) for a in weights if a in names]
    if not cols:
        return None
    w = np.array([weights[names[c]] for c in cols])
    lens = z["lengths"].astype(int)
    scores = z["axes"].astype(float)[:, cols] @ w
    plt = _mpl()
    ls = sorted({p["length"] for p in peps[:30]}, key=lambda L: -sum(1 for p in peps[:30] if p["length"] == L))[:3]
    ls = sorted(ls)
    fig, axes = plt.subplots(1, len(ls), figsize=(2.6 * len(ls) + 0.6, 2.6), squeeze=False)
    for ax, L in zip(axes[0], ls):
        m = np.abs(lens - L) <= (0 if (lens == L).sum() >= 200 else 1)
        ax.hist(scores[m], bins=30, color="#bdbdbd", density=True)
        for p in [q for q in peps[:30] if q["length"] == L]:
            ax.axvline(p["target_score"], color=PALETTE["green"], linewidth=0.9, alpha=0.8)
        ax.axvline(np.percentile(scores[m], 90), color="black", linestyle=":", linewidth=0.8)
        ax.axvline(np.percentile(scores[m], 99), color="black", linestyle="--", linewidth=0.9)
        ax.set_title(f"{L}-residue peptides", fontsize=8); ax.set_xlabel("weighted target score", fontsize=7)
    axes[0, 0].set_ylabel("random fragments (density)", fontsize=7)
    axes[0, 0].plot([], [], color=PALETTE["green"], lw=1, label="shortlisted peptides")
    axes[0, 0].plot([], [], color="black", ls=":", lw=0.8, label="90th / 99th percentile")
    axes[0, 0].legend(fontsize=5.8, loc="upper left")
    fig.tight_layout()
    return _save(fig, path)


# ───────────────────────────── 10. process taste profiles ───────────────────────────────

def fig_process_profiles(procs: List[dict], path: Path) -> Optional[str]:
    ver = [p for p in procs if p.get("verified_summary")]
    if len(ver) < 1:
        return None
    plt = _mpl()
    keys = ["kokumi", "umami", "mouthfulness", "brothy", "roasted", "sweet", "bitter", "beany", "burnt"]
    fig, ax = plt.subplots(figsize=(6.4, 2.9))
    w = 0.8 / len(ver)
    cols = [PALETTE["blue"], PALETTE["orange"], PALETTE["green"]]
    for i, p in enumerate(ver):
        vals = [p["verified_summary"]["taste_profile"].get(k, 0.0) for k in keys]
        ax.bar(np.arange(len(keys)) + i * w, vals, w, color=cols[i % 3],
               label=f"#{p['rank']} grade {p['verified_summary']['safety_grade']}")
    ax.set_xticks(np.arange(len(keys)) + w * (len(ver) - 1) / 2, keys, fontsize=7.5)
    ax.set_ylabel("abundance-weighted score (0–1)"); ax.set_ylim(0, 1.0); ax.grid(axis="y", alpha=0.25, linewidth=0.5)
    ax.legend(ncol=3, fontsize=7)
    fig.tight_layout()
    return _save(fig, path)
