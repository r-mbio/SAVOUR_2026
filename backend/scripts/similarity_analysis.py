#!/usr/bin/env python
"""Is a high score on an official test file explained by near-duplicates of training peptides?

For each test peptide: its highest sequence identity to any training peptide of the same file (1 - normalised Levenshtein distance; 1.0 = identical).
Test peptides are split into three equal-size bins of that identity (low, middle, high) and, separately, into subsets that share no 3-mer, 4-mer or 5-mer with the training peptides.
Each model's AUC (95 % bootstrap interval) is reported per bin. A leaky benchmark shows a steep fall of AUC from the high-identity bin to the low-identity bin; a model that
generalises stays flat. A nearest-neighbour baseline (predict the label of the most similar training peptide; no learning) shows how much of the file is explained by similarity alone.

  python scripts/similarity_analysis.py
Reads results/benchmark/official_matched.json (BTP640 test; xBitterT5-640, iBitter-GRE and our models) and btp720_replication.json (BTP720 test; xBitterT5-720 and our models).
Writes results/benchmark/similarity_analysis.json and .md
"""
import json
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
OUT = BACKEND / "results" / "benchmark"


def lev(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def ident(a, b):
    return 1 - lev(a, b) / max(len(a), len(b))


def kmers(s, k):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def auc_ci(y, s, n=1000, seed=0):
    from sklearn.metrics import roc_auc_score
    y, s = np.asarray(y), np.asarray(s)
    if len(set(y)) < 2 or min((y == 1).sum(), (y == 0).sum()) < 5:
        return None
    rng = np.random.RandomState(seed)
    b = []
    for _ in range(n):
        i = rng.randint(0, len(y), len(y))
        if len(set(y[i])) == 2:
            b.append(roc_auc_score(y[i], s[i]))
    return {"auc": float(roc_auc_score(y, s)), "ci": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))], "n": int(len(y)), "n_pos": int(y.sum())}


def analyse(name, d, pick):
    Ste, yte = d["test_seqs"], np.array(d["test_y"])
    Str, ytr = d["train_seqs"], np.array(d["train_y"])
    sim = np.array([[ident(t, s) for s in Str] for t in Ste])
    mx = sim.max(1)
    # nearest-neighbour score: best identity to a bitter training peptide minus best identity to a non-bitter one
    nn = sim[:, ytr == 1].max(1) - sim[:, ytr == 0].max(1)
    models = {k: np.array(v["scores"]) for k, v in d["models"].items() if pick(k)}
    models["Nearest-neighbour (no learning)"] = nn
    q = np.quantile(mx, [1 / 3, 2 / 3])
    bins = {"low identity": mx <= q[0], "middle": (mx > q[0]) & (mx <= q[1]), "high identity": mx > q[1]}
    for k in (3, 4, 5):
        trk = set().union(*[kmers(s, k) for s in Str if len(s) >= k])
        bins[f"no shared {k}-mer"] = np.array([len(t) >= k and not (kmers(t, k) & trk) or len(t) < k for t in Ste])
    bins["all"] = np.ones(len(Ste), bool)
    res = {"n_test": len(Ste), "identity_bin_edges": [float(q[0]), float(q[1])], "median_max_identity": float(np.median(mx)), "bins": {}}
    for b, m in bins.items():
        res["bins"][b] = {"n": int(m.sum()), "models": {k: auc_ci(yte[m], s[m]) for k, s in models.items()}}
    return res


def main():
    out = {}
    d6 = json.loads((OUT / "official_matched.json").read_text())
    d6["models"] = {k: v for k, v in d6["models"].items()}
    out["BTP640 test"] = analyse("BTP640", d6, lambda k: k.startswith(("xBitterT5", "iBitter-GRE", "Our recipe", "Tuned A", "Composition")))
    d7 = json.loads((OUT / "btp720_replication.json").read_text())
    out["BTP720 test"] = analyse("BTP720", d7, lambda k: k.startswith(("xBitterT5", "Our recipe", "Tuned A", "Composition")))
    (OUT / "similarity_analysis.json").write_text(json.dumps({"protocol": __doc__.strip(), **out}, indent=1))
    L = ["# AUC against similarity to the training peptides", ""]
    for fn, r in out.items():
        L += [f"## {fn} ({r['n_test']} test peptides; median highest identity to training {r['median_max_identity']:.2f}; bin edges {r['identity_bin_edges'][0]:.2f}, {r['identity_bin_edges'][1]:.2f})", ""]
        models = list(next(iter(r["bins"].values()))["models"])
        L += ["| subset | n | " + " | ".join(m.split(" (")[0] for m in models) + " |", "|---|---|" + "---|" * len(models)]
        for b, v in r["bins"].items():
            L.append(f"| {b} | {v['n']} | " + " | ".join("-" if v["models"][m] is None else f"{v['models'][m]['auc']:.3f} [{v['models'][m]['ci'][0]:.2f}, {v['models'][m]['ci'][1]:.2f}]" for m in models) + " |")
        L.append("")
    (OUT / "similarity_analysis.md").write_text("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
