#!/usr/bin/env python
"""Protein-level score: which source protein is a richer (and sequence-specifically richer) source of a taste target?

Peptide-level ranking tells you the best peptides *inside* a protein; it cannot tell you which protein to start from (short acidic
peptides appear in almost any protein, as the positive/negative control pair showed). This script scores whole proteins:

  hit            a window of 2-8 residues whose rule-tier target score is at or above the 99th percentile of random protein fragments of
                 the same length, and whose predicted bitterness is within the platform limit (<= 0.35, not a hard-bitter flag)
  hit density    hits per 1000 unique windows of the protein
  null           the same protein with its residues shuffled (composition preserved), n shuffles
  enrichment     observed density / mean null density  (> 1: more hits than the amino-acid composition alone explains)
  z, p           (observed - null mean) / null sd, and the empirical one-sided p = (1 + #null >= observed) / (n + 1)

The rule tier is used (it does not depend on the retrained model, and ~40 us per window makes shuffled nulls affordable).
Writes results/analysis/protein_scores.csv, protein_scores.json and fig_protein_scores.png.

  python scripts/protein_scores.py [--shuffles 30] [--procs 8]
"""
import argparse
import csv
import json
import os
import random
import sys
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))

TARGETS = ["umami", "kokumi", "umami_kokumi", "meaty", "brothy", "mouthfulness"]
MIN_L, MAX_L = 2, 8
BITTER_MAX = 0.35
_W = {}
_THR = {}


def window_axes(seq):
    from modules.discovery import scoring
    from modules.taste.bitter_scorer import score_bitter
    from modules.taste.kokumi_scorer import score_kokumi
    from modules.taste.umami_scorer import score_umami
    u, k, b = score_umami(seq), score_kokumi(seq), score_bitter(seq)
    axes = scoring.derived_axes(seq, u["umami_score"], k["kokumi_score"], 0.0, k["mouthfulness_score"])   # no target uses the sweet axis
    return axes, b["bitter_score"], b["hard_bitter_flag"]


def target_scores(axes):
    return {t: sum(w * axes.get(a, 0.0) for a, w in _W[t].items()) for t in TARGETS}


def init(weights, thr):
    global _W, _THR
    _W, _THR = weights, thr


def windows_of(seqs):
    out = set()
    for s in seqs:
        for L in range(MIN_L, MAX_L + 1):
            for i in range(len(s) - L + 1):
                out.add(s[i:i + L])
    return out


def density_task(args):
    name, seqs, shuffle_id = args
    if shuffle_id >= 0:
        rng = random.Random(1000 + shuffle_id)
        shuf = []
        for s in seqs:
            l = list(s)
            rng.shuffle(l)
            shuf.append("".join(l))
        seqs = shuf
    wins = windows_of(seqs)
    hits = {t: 0 for t in TARGETS}
    for w in wins:
        axes, bit, hard = window_axes(w)
        if hard or bit > BITTER_MAX:
            continue
        ts = target_scores(axes)
        for t in TARGETS:
            if ts[t] >= _THR[t][len(w)]:
                hits[t] += 1
    n = len(wins)
    return name, shuffle_id, n, {t: 1000.0 * h / max(1, n) for t, h in hits.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shuffles", type=int, default=30)
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--exclude", default="chicken,yeast", help="whole-proteome sets that are not realistic single sources")
    a = ap.parse_args()
    from modules.discovery.candidates import parse_proteins
    from modules.discovery.targets import resolve_target

    weights = {t: resolve_target(t, None)[0] for t in TARGETS}
    prot = {}
    skip = set(a.exclude.split(","))
    for f in sorted((BACKEND / "data" / "proteins").glob("*.fasta")):
        if f.stem in skip:
            continue
        prot[f.stem] = [s for _, s in parse_proteins([f.read_text()])]
    for f in sorted((BACKEND / "results" / "controls").glob("*.fasta")):
        prot[f.stem] = [s for _, s in parse_proteins([f.read_text()])]
    print({k: sum(len(x) for x in v) for k, v in prot.items()}, flush=True)

    # 99th percentile of random protein fragments of each length, per target
    z = np.load(BACKEND / "data" / "background" / "background_windows.npz", allow_pickle=False)
    bg = [str(s) for s in z["seqs"]]
    rng = np.random.RandomState(0)
    thr = {t: {} for t in TARGETS}
    global _W
    _W = weights
    for L in range(MIN_L, MAX_L + 1):
        pool = [s for s in bg if len(s) == L]
        pick = [pool[i] for i in rng.choice(len(pool), min(2000, len(pool)), replace=False)]
        sc = {t: [] for t in TARGETS}
        for s in pick:
            axes, bit, hard = window_axes(s)
            ts = target_scores(axes)
            for t in TARGETS:
                sc[t].append(ts[t])
        for t in TARGETS:
            thr[t][L] = float(np.quantile(sc[t], 0.99))
        print(f"  thresholds L={L}: " + ", ".join(f"{t} {thr[t][L]:.2f}" for t in TARGETS), flush=True)

    tasks = [(n, seqs, sid) for n, seqs in prot.items() for sid in range(-1, a.shuffles)]
    res = {}
    with Pool(a.procs, initializer=init, initargs=(weights, thr)) as pool:
        for k, (name, sid, n, dens) in enumerate(pool.imap_unordered(density_task, tasks, chunksize=1)):
            res.setdefault(name, {})[sid] = (n, dens)
            if k % 20 == 0:
                print(f"  {k}/{len(tasks)}", flush=True)

    rows = []
    for name, d in sorted(res.items()):
        n_obs, obs = d[-1]
        for t in TARGETS:
            null = np.array([d[s][1][t] for s in d if s >= 0])
            mu, sd = float(null.mean()), float(null.std(ddof=1)) if len(null) > 1 else float("nan")
            p = float((1 + (null >= obs[t]).sum()) / (len(null) + 1))
            rows.append({"protein": name, "target": t, "n_windows": n_obs, "hit_density_per_1000": round(obs[t], 3),
                         "null_mean": round(mu, 3), "null_sd": round(sd, 3),
                         "enrichment_vs_composition": round(obs[t] / mu, 3) if mu > 0 else None,
                         "z": round((obs[t] - mu) / sd, 2) if sd and sd > 0 else None, "p_empirical": round(p, 4)})
    out = BACKEND / "results" / "analysis"
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "protein_scores.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    (out / "protein_scores.json").write_text(json.dumps({"shuffles": a.shuffles, "bitter_max": BITTER_MAX, "thresholds_99pct": thr, "rows": rows}, indent=2))
    try:
        from modules.reporting.discovery_report import _mpl
        plt = _mpl()
        names = sorted(res)
        M = np.array([[next(r["hit_density_per_1000"] for r in rows if r["protein"] == n and r["target"] == t) for t in TARGETS] for n in names])
        Z = np.array([[next((r["z"] or 0) for r in rows if r["protein"] == n and r["target"] == t) for t in TARGETS] for n in names])
        fig, axes = plt.subplots(1, 2, figsize=(7.4, 0.28 * len(names) + 1.8))
        for ax, A, title, cmap in ((axes[0], M, "(a) hit density (per 1000 windows)", "viridis"), (axes[1], Z, "(b) z vs composition-preserving shuffles", "RdBu_r")):
            im = ax.imshow(A, aspect="auto", cmap=cmap, **({"vmin": -max(abs(A).max(), 1), "vmax": max(abs(A).max(), 1)} if cmap == "RdBu_r" else {}))
            ax.set_xticks(range(len(TARGETS)), TARGETS, rotation=45, ha="right", fontsize=7)
            ax.set_yticks(range(len(names)), names if ax is axes[0] else [""] * len(names), fontsize=7)
            for i in range(A.shape[0]):
                for j in range(A.shape[1]):
                    ax.text(j, i, f"{A[i, j]:.1f}", ha="center", va="center", fontsize=5.5, color="white" if cmap == "viridis" and A[i, j] < A.max() * 0.6 else "black")
            ax.set_title(title, fontsize=8.5)
            fig.colorbar(im, ax=ax, fraction=0.05)
        fig.tight_layout()
        fig.savefig(out / "fig_protein_scores.png")
        plt.close(fig)
    except Exception as exc:
        print("figure skipped:", exc)
    print("done")


if __name__ == "__main__":
    main()
