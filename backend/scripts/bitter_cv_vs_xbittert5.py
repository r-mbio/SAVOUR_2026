#!/usr/bin/env python
"""Compare xBitterT5, RETRAINED by its authors' code on our grouped folds (scripts/xbittert5_cv.py), with our models on the same out-of-fold peptides
(results/benchmark/bitter_cv.json). Pooled out-of-fold AUC with 95 % bootstrap interval, and paired bootstrap AUC differences (ours minus xBitterT5).

  python scripts/bitter_cv_vs_xbittert5.py --preds /tmp/hh_out/xbit_cv
Writes results/benchmark/bitter_cv_xbit.json and .md (and keeps the per-peptide xBitterT5 predictions in xbittert5_cv_preds.json).
"""
import argparse
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent.parent / "results" / "benchmark"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preds", required=True)
    ap.add_argument("--boot", type=int, default=2000)
    a = ap.parse_args()
    from sklearn.metrics import roc_auc_score
    cv = json.loads((OUT / "bitter_cv.json").read_text())
    idx = {s: i for i, s in enumerate(cv["seqs"])}
    y = np.array(cv["y"])
    xb = np.full(len(y), np.nan)
    per_fold = {}
    for f in range(5):
        r = json.loads((Path(a.preds) / f"fold_{f}" / "preds.json").read_text())
        for s, p, yy in zip(r["seqs"], r["prob"], r["y"]):
            assert y[idx[s]] == yy
            xb[idx[s]] = p
        per_fold[f] = r["auc"]
    assert not np.isnan(xb).any()
    (OUT / "xbittert5_cv_preds.json").write_text(json.dumps({"seqs": cv["seqs"], "y": cv["y"], "prob": [float(v) for v in xb], "fold_auc": per_fold}))
    scores = {k: np.array(v) for k, v in cv["oof"].items()}
    scores["xBitterT5 (retrained on these folds)"] = xb
    rng = np.random.RandomState(0)
    B = {k: [] for k in scores}
    D = {k: [] for k in scores}
    X = "xBitterT5 (retrained on these folds)"
    for _ in range(a.boot):
        i = rng.randint(0, len(y), len(y))
        if len(set(y[i])) < 2:
            continue
        au = {k: roc_auc_score(y[i], v[i]) for k, v in scores.items()}
        for k in scores:
            B[k].append(au[k]); D[k].append(au[k] - au[X])
    fold = np.array(cv["fold"])
    rows = {k: {"auc": float(roc_auc_score(y, v)), "auc_ci": [float(np.percentile(B[k], 2.5)), float(np.percentile(B[k], 97.5))],
                "per_fold_auc": [float(roc_auc_score(y[fold == f], v[fold == f])) for f in range(5)],
                "diff_vs_xbitterT5": {"mean": float(np.mean(D[k])), "ci": [float(np.percentile(D[k], 2.5)), float(np.percentile(D[k], 97.5))]}} for k, v in scores.items()}
    (OUT / "bitter_cv_xbit.json").write_text(json.dumps({"n": int(len(y)), "models": rows}, indent=1))
    L = ["# Bitter grouped CV: our models vs xBitterT5 retrained on the same folds", "", "| model | pooled AUC [CI] | per-fold AUC | AUC difference to xBitterT5 (this model minus xBitterT5) |", "|---|---|---|---|"]
    for k, r in sorted(rows.items(), key=lambda kv: -kv[1]["auc"]):
        d = r["diff_vs_xbitterT5"]
        L.append(f"| {k} | {r['auc']:.3f} [{r['auc_ci'][0]:.3f}, {r['auc_ci'][1]:.3f}] | {min(r['per_fold_auc']):.3f}-{max(r['per_fold_auc']):.3f} | {d['mean']:+.3f} [{d['ci'][0]:+.3f}, {d['ci'][1]:+.3f}] |")
    (OUT / "bitter_cv_xbit.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
