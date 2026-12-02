#!/usr/bin/env python
"""Does docking separate known taste-active peptides from inactive ones? (enrichment test of the docking component)

For each receptor pocket, known actives from data/peptides/taste_master.csv are docked together with length-matched inactives and the AUC of every
score component is reported with a bootstrap CI:
  casr        kokumi actives            vs random food-protein fragments (no verified kokumi negatives exist)
  t1r1_t1r3   umami actives             vs benchmark non-umami peptides (bitter peptides), and vs random fragments
  t2r         bitter actives            vs benchmark non-bitter peptides (presumed, bitterness unknown)
Components: GNINA affinity (more negative = better), CNN affinity, the decoy-calibrated structural score, the pharmacophore score and the final
combined score. Peptides of 2-5 residues only (240 s docking limit, matched lengths so size alone cannot separate the groups). A component with an
AUC whose CI includes 0.5 does not discriminate and must not be read as evidence for a peptide.

  python scripts/docking_enrichment.py [--n 40] [--workers 6]
Writes results/analysis/docking_enrichment.{csv,json,md} and fig_docking_enrichment.png.
"""
import argparse
import csv
import json
import random
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()

AA = set("ACDEFGHIKLMNPQRSTVWY")
SETS = [("casr", "kokumi", "random"), ("t1r1_t1r3", "umami", "verified"), ("t1r1_t1r3", "umami", "random"), ("t2r", "bitter", "verified")]


def load_master():
    pos, neg = {}, {}
    for r in csv.DictReader(open(BACKEND / "data" / "peptides" / "taste_master.csv")):
        s = r["sequence"]
        if 2 <= len(s) <= 5 and set(s) <= AA:
            (pos if r["label"] == "1" else neg).setdefault(r["task"], set()).add(s)
    return pos, neg


def random_fragments(lengths, exclude, rng):
    from modules.discovery.candidates import parse_proteins
    prots = []
    for n in ("soy", "pea", "wheat", "rice", "salmon", "mushroom", "bovine_muscle"):
        prots += [s for _, s in parse_proteins([(BACKEND / "data" / "proteins" / f"{n}.fasta").read_text()])]
    out = []
    for L in lengths:
        while True:
            s = prots[rng.randrange(len(prots))]
            if len(s) < L:
                continue
            i = rng.randrange(len(s) - L + 1)
            w = s[i:i + L]
            if set(w) <= AA and w not in exclude and w not in out:
                out.append(w)
                break
    return out


def auc_ci(y, s, n=2000):
    from sklearn.metrics import roc_auc_score
    y, s = np.asarray(y), np.asarray(s, dtype=float)
    ok = ~np.isnan(s)
    y, s = y[ok], s[ok]
    if len(set(y)) < 2 or (y == 1).sum() < 5 or (y == 0).sum() < 5:
        return None
    rng = np.random.RandomState(0)
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    vals = []
    for _ in range(n):
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        vals.append(roc_auc_score(y[idx], s[idx]))
    return float(roc_auc_score(y, s)), [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))], int(ok.sum())


def build_jobs(n):
    """The peptides of the enrichment test: [(receptor, taste, reference, sequence, 1 = active), ...]. Seeded, so every script that calls it docks the same peptides."""
    pos, neg = load_master()
    rng = random.Random(5)
    jobs, meta = [], []
    for rec, taste, ref in SETS:
        P = sorted(pos.get(taste, ()))
        rng.shuffle(P)
        P = P[:n]
        L = [len(p) for p in P]
        if ref == "verified":
            pool = sorted(neg.get(taste, ()) - pos.get(taste, set()))
            N = []
            for l in L:                                    # length-matched benchmark negatives
                cand = [x for x in pool if len(x) == l and x not in N]
                if cand:
                    N.append(cand[rng.randrange(len(cand))])
        else:
            N = random_fragments(L, set(P), rng)
        for s in P:
            jobs.append((rec, taste, ref, s, 1))
        for s in N:
            jobs.append((rec, taste, ref, s, 0))
        print(f"{rec} {taste} vs {ref}: {len(P)} actives, {len(N)} inactives", flush=True)

    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    from modules.docking.taste_receptor_docking import TasteReceptorDocking
    eng = TasteReceptorDocking(gpu_backend_mode="off")
    if not (eng.gnina and eng.gnina.use_gnina):
        raise SystemExit("GNINA unavailable")
    jobs = build_jobs(a.n)
    uniq = sorted({(j[0], j[3]) for j in jobs})
    t0 = time.time()

    def one(k):
        rec, s = k
        try:
            r = eng.dock_peptide(s, rec)
            d = r.details or {}
            return k, {"affinity": r.gnina_affinity_score, "structural": d.get("structural_score"), "pharmacophore": r.pharmacophore_score,
                       "final": r.final_score, "cnn_affinity": d.get("gnina_cnn_affinity"), "ok": bool(d.get("gnina_used"))}
        except Exception as exc:
            return k, {"error": str(exc)}
    with ThreadPoolExecutor(a.workers) as ex:
        res = dict(ex.map(one, uniq))
    print(f"docked {len(uniq)} in {time.time()-t0:.0f}s", flush=True)

    out_rows, summary = [], {}
    comps = [("GNINA affinity", lambda r: -r["affinity"] if r.get("affinity") is not None else np.nan), ("structural (decoy-calibrated)", lambda r: r.get("structural") if r.get("structural") is not None else np.nan),
             ("pharmacophore", lambda r: r.get("pharmacophore", np.nan)), ("final (pharmacophore + structural)", lambda r: r.get("final", np.nan)),
             ("length (control)", None)]
    for rec, taste, ref in SETS:
        sub = [j for j in jobs if j[0] == rec and j[1] == taste and j[2] == ref]
        y = [j[4] for j in sub]
        key = f"{rec}|{taste}|{ref}"
        summary[key] = {"n_pos": sum(y), "n_neg": len(y) - sum(y), "components": {}}
        for name, fn in comps:
            sc = [len(j[3]) for j in sub] if fn is None else [fn(res[(j[0], j[3])]) for j in sub]
            r = auc_ci(y, sc)
            summary[key]["components"][name] = None if r is None else {"auc": r[0], "ci": r[1], "n": r[2]}
        for j in sub:
            out_rows.append({"receptor": rec, "taste": taste, "reference": ref, "sequence": j[3], "active": j[4], **{k: v for k, v in res[(j[0], j[3])].items()}})
    od = BACKEND / "results" / "analysis"
    od.mkdir(parents=True, exist_ok=True)
    with open(od / "docking_enrichment.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sorted({k for r in out_rows for k in r}))
        w.writeheader()
        w.writerows(out_rows)
    (od / "docking_enrichment.json").write_text(json.dumps(summary, indent=2))
    L = ["# Docking enrichment test", "", "AUC of each docking component for separating known actives from length-matched inactives (95 % bootstrap CI). AUC 0.5 = no discrimination.", "",
         "| Pocket | Actives vs | n (+/−) | " + " | ".join(n for n, _ in comps) + " |", "|---|---|---|" + "---|" * len(comps)]
    for key, v in summary.items():
        rec, taste, ref = key.split("|")
        cells = []
        for name, _ in comps:
            c = v["components"][name]
            cells.append("n/a" if c is None else f"{c['auc']:.2f} [{c['ci'][0]:.2f}–{c['ci'][1]:.2f}]")
        L.append(f"| {rec} ({taste}) | {ref} | {v['n_pos']}/{v['n_neg']} | " + " | ".join(cells) + " |")
    (od / "docking_enrichment.md").write_text("\n".join(L))
    print("\n".join(L))
    try:
        from modules.reporting.discovery_report import PALETTE, _mpl
        plt = _mpl()
        keys = list(summary)
        fig, axes = plt.subplots(1, len(keys), figsize=(2.3 * len(keys) + 0.8, 2.8), sharey=True)
        for ax, key in zip(np.atleast_1d(axes), keys):
            names = [n for n, _ in comps]
            for i, n in enumerate(names):
                c = summary[key]["components"][n]
                if c:
                    ax.errorbar(c["auc"], i, xerr=[[c["auc"] - c["ci"][0]], [c["ci"][1] - c["auc"]]], fmt="o", color=PALETTE["blue"] if "length" not in n else PALETTE["grey"], capsize=2, ms=4)
            ax.axvline(0.5, color="#aaa", ls="--", lw=0.8)
            ax.set_xlim(0.2, 1.0)
            ax.set_title(key.replace("|", "\n"), fontsize=7)
            ax.set_xlabel("AUC", fontsize=7)
        np.atleast_1d(axes)[0].set_yticks(range(len(comps)), [n for n, _ in comps], fontsize=6.5)
        fig.tight_layout()
        fig.savefig(od / "fig_docking_enrichment.png")
        plt.close(fig)
    except Exception as exc:
        print("figure skipped:", exc)


if __name__ == "__main__":
    main()
