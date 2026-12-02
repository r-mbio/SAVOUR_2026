#!/usr/bin/env python
"""Endpoints fixed in results/validation/casr_published/PROTOCOL.md. Reads docking.json, writes comparison.json and comparison.md."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr, rankdata
from sklearn.metrics import roc_auc_score
OUT = Path(__file__).resolve().parent.parent / "results" / "validation" / "casr_published"
rows = json.loads((OUT / "docking.json").read_text())["rows"]
rows = [r for r in rows if r["ok"]]
score = np.array([-r["affinity"] for r in rows]); pact = np.array([-np.log10(r["uM"]) for r in rows]); heavy = np.array([r["heavy"] for r in rows], float)
rho = spearmanr(score, pact)[0]
def resid(y, x):
    ry, rx = rankdata(y), rankdata(x); b = np.polyfit(rx, ry, 1); return ry - np.polyval(b, rx)
partial = spearmanr(resid(score, heavy), resid(pact, heavy))[0]
size_rho = spearmanr(heavy, pact)[0]; size_score = spearmanr(heavy, score)[0]
rng = np.random.RandomState(0); bs = []
for _ in range(2000):
    i = rng.randint(0, len(rows), len(rows))
    if len(set(pact[i])) > 1:
        bs.append(spearmanr(score[i], pact[i])[0])
ci = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
pot = np.array([r["uM"] <= 10 for r in rows]); weak = np.array([r["uM"] >= 300 for r in rows]); m = pot | weak
auc = float(roc_auc_score(pot[m], score[m])); auc_size = float(roc_auc_score(pot[m], -heavy[m]))
res = {"n": len(rows), "spearman_score_vs_pActivity": float(rho), "ci95": ci, "partial_spearman_controlling_size": float(partial),
       "spearman_size_vs_pActivity": float(size_rho), "spearman_size_vs_score": float(size_score),
       "auc_potent_vs_weak": auc, "auc_smallness_alone": auc_size, "n_potent": int(pot.sum()), "n_weak": int(weak.sum()),
       "tracks_activity": bool(ci[0] > 0)}
def variant(path, key, sign):
    rr = [r for r in json.loads((OUT / path).read_text())["rows"] if r["ok"] and r.get(key) is not None]
    s_ = sign * np.array([r[key] for r in rr], float); p_ = np.array([-np.log10(r["uM"]) for r in rr]); h_ = np.array([r["heavy"] for r in rr], float)
    bs_ = [spearmanr(s_[i], p_[i])[0] for i in (rng.randint(0, len(rr), len(rr)) for _ in range(2000))]
    m_ = np.array([r["uM"] <= 10 or r["uM"] >= 300 for r in rr]); pot_ = np.array([r["uM"] <= 10 for r in rr])
    return {"n": len(rr), "spearman": float(spearmanr(s_, p_)[0]), "ci95": [float(np.percentile(bs_, 2.5)), float(np.percentile(bs_, 97.5))],
            "partial_size": float(spearmanr(resid(s_, h_), resid(p_, h_))[0]), "auc_potent_vs_weak": float(roc_auc_score(pot_[m_], s_[m_])), "size_corr": float(spearmanr(s_, h_)[0])}
res["exploratory"] = {"charged ligands, exhaustiveness 8": variant("diag_charged.json", "affinity", -1), "charged ligands, exhaustiveness 32": variant("diag_charged_deep.json", "affinity", -1),
                      "charged, exhaustiveness 32, CNN affinity": variant("diag_charged_deep.json", "cnn_affinity", 1)}
(OUT / "comparison.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
