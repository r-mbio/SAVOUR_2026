#!/usr/bin/env python
"""Applicability domain and conformal calibration of the production taste_v2 scores for every shortlisted peptide.

Applicability domain (AD): cosine distance in the scaled ESM-2 space (the layer each task's model uses) to the 5 nearest TRAINING rows;
a peptide is out of domain if that distance exceeds the 95th percentile of the same distance over the held-out VALIDATION rows.
Conformal p-values (split conformal, class-conditional): calibration set = validation rows, never used to fit the model weights.
    p_pos(s) = (1 + #{validation positives with score <= s}) / (n_pos + 1)   how typical the score is among true positives
    p_neg(s) = (1 + #{validation negatives with score >= s}) / (n_neg + 1)   how typical the score is among negatives (random fragments + benchmark negatives)
At level eps the prediction set contains 'positive' if p_pos > eps and 'negative' if p_neg > eps: {positive} = confident positive,
{negative} = confident negative, {both} = ambiguous, {} = unusual under both. Empirical coverage of true test positives is reported to show the
guarantee holds on held-out data.

  python scripts/applicability_domain.py [--eps 0.1]
Writes results/analysis/applicability_domain.csv and applicability_summary.json.
"""
import argparse
import csv
import glob
import json
import sys
from pathlib import Path

import joblib
import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()
from scripts import train_taste_v2 as T  # noqa: E402

TASKS = ["umami", "kokumi", "bitter"]


def knn_cos(Q, R, k=5, exclude_self=False):
    Qn = Q / (np.linalg.norm(Q, axis=1, keepdims=True) + 1e-9)
    Rn = R / (np.linalg.norm(R, axis=1, keepdims=True) + 1e-9)
    out = []
    for i in range(0, len(Qn), 512):
        S = Qn[i:i + 512] @ Rn.T
        S.sort(axis=1)
        out.append(1.0 - S[:, -k:].mean(axis=1))
    return np.concatenate(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eps", type=float, default=0.1)
    ap.add_argument("--results", default="results")
    a = ap.parse_args()
    root = BACKEND / a.results
    known, neg, _ = T.load_master()
    split = list(csv.DictReader(open(BACKEND / "models" / "taste_v2" / "split.csv")))
    rows = [(r["sequence"], r["partition"], r["is_background_window"] == "1") for r in split]
    cands = set()
    for js in glob.glob(str(root / "panel/*/discovery_report.json")) + glob.glob(str(root / "flagship/*/report/*.json")) + glob.glob(str(root / "controls/*/report/*.json")):
        for p in json.loads(Path(js).read_text()).get("peptides", [])[:25]:
            cands.add(p["sequence"])
    cands = sorted(cands)
    bundles = {t: joblib.load(BACKEND / "models" / "taste_v2" / f"{t}.joblib") for t in TASKS}
    layers = sorted({b["layer"] for b in bundles.values()})
    allseq = sorted({r[0] for r in rows} | set(cands))
    E = T.embed(allseq, json.loads((BACKEND / "models" / "taste_v2" / "manifest.json").read_text())["esm_model"], layers)
    LF = T.lit_features(allseq)
    out = {s: {} for s in cands}
    summary = {"eps": a.eps, "n_candidates": len(cands), "tasks": {}}
    for t in TASKS:
        b = bundles[t]
        L = b["layer"]
        X = lambda S: np.stack([np.concatenate([E[L][s], LF[s]]) for s in S])

        def score(S):
            from modules.taste.chem_fusion import bundle_proba
            return bundle_proba(b, X(S), list(S))
        tr = [r for r in rows if r[1] == "train"]
        va = [r for r in rows if r[1] == "val"]
        te = [r for r in rows if r[1] == "test"]
        Ztr = b["scaler"].transform(X([r[0] for r in tr]))
        Zva = b["scaler"].transform(X([r[0] for r in va]))
        Zte = b["scaler"].transform(X([r[0] for r in te]))
        Zc = b["scaler"].transform(X(cands))
        d_va = knn_cos(Zva, Ztr)
        d_c = knn_cos(Zc, Ztr)
        d_te = knn_cos(Zte, Ztr)
        thr = float(np.quantile(d_va, 0.95))

        def labels(R):
            pos = np.array([(not r[2]) and (t in known.get(r[0], ())) for r in R])
            negs = np.array([r[2] or ((not r[2]) and r[0] in neg[t]) for r in R])
            return pos, negs
        s_va, s_te, s_c = score([r[0] for r in va]), score([r[0] for r in te]), score(cands)
        pos_va, neg_va = labels(va)
        pos_te, neg_te = labels(te)
        sp, sn = np.sort(s_va[pos_va]), np.sort(s_va[neg_va])

        def p_pos(s):
            return (1 + np.searchsorted(sp, s, side="right")) / (len(sp) + 1)

        def p_neg(s):
            return (1 + (len(sn) - np.searchsorted(sn, s, side="left"))) / (len(sn) + 1)
        cov_pos = float((p_pos(s_te[pos_te]) > a.eps).mean())
        cov_neg = float((p_neg(s_te[neg_te]) > a.eps).mean())
        summary["tasks"][t] = {"layer": L, "ad_threshold_cosine_dist": thr, "share_test_out_of_domain": float((d_te > thr).mean()),
                               "share_candidates_out_of_domain": float((d_c > thr).mean()),
                               "n_val_pos": int(pos_va.sum()), "n_val_neg": int(neg_va.sum()),
                               "coverage_test_positives": cov_pos, "coverage_test_negatives": cov_neg, "nominal_coverage": 1 - a.eps,
                               "share_candidates_confident_positive": float(np.mean([(p_pos(x) > a.eps) and not (p_neg(x) > a.eps) for x in s_c]))}
        for i, s in enumerate(cands):
            pp, pn = float(p_pos(s_c[i])), float(p_neg(s_c[i]))
            out[s][t] = {"score": float(s_c[i]), "p_pos": pp, "p_neg": pn,
                         "set": ("both" if pp > a.eps and pn > a.eps else "positive" if pp > a.eps else "negative" if pn > a.eps else "none"),
                         "ad_dist": float(d_c[i]), "ad_ok": bool(d_c[i] <= thr), "ad_pct": float((d_va <= d_c[i]).mean())}
        print(t, summary["tasks"][t], flush=True)
    od = root / "analysis"
    od.mkdir(parents=True, exist_ok=True)
    with open(od / "applicability_domain.csv", "w", newline="") as fh:
        cols = ["sequence", "in_domain_all_tasks"] + [f"{t}_{k}" for t in TASKS for k in ("score", "p_pos", "p_neg", "set", "ad_pct")]
        w = csv.writer(fh)
        w.writerow(cols)
        for s in cands:
            w.writerow([s, all(out[s][t]["ad_ok"] for t in TASKS)] + [round(out[s][t][k], 4) if isinstance(out[s][t][k], float) else out[s][t][k]
                                                                         for t in TASKS for k in ("score", "p_pos", "p_neg", "set", "ad_pct")])
    summary["share_candidates_out_of_domain_any_task"] = float(np.mean([not all(out[s][t]["ad_ok"] for t in TASKS) for s in cands]))
    (od / "applicability_summary.json").write_text(json.dumps(summary, indent=2))
    print("done")


if __name__ == "__main__":
    main()
