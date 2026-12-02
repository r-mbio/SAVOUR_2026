"""Is the receptor-panel enrichment real? Permutation null and a ligand-size baseline for results/receptor_panel/result.json.

    python -I scripts/analyse_receptor_panel.py

1. Permutation null: within each group, which ligands count as 'cognate' for each receptor is shuffled (keeping the number of cognate ligands per receptor), 5000 times, and the mean per-receptor AUC is recomputed.
2. Size baseline: the same AUC using only the ligand's heavy-atom count as the score (docking scores grow with size; if size alone does as well, docking adds nothing).
Adds both to the panel result.json and report.md."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np                                                    # noqa: E402

from modules.receptors.targets import TARGETS                         # noqa: E402

D = ROOT / "results/receptor_panel"


def auc(pos, neg):
    return float(np.mean([(p > n) + 0.5 * (p == n) for p in pos for n in neg])) if pos and neg else None


def main():
    res = json.loads((D / "result.json").read_text())
    rows = [r for r in res["rows"] if r["ok"] and r["cnn_affinity"] is not None]
    cog = {t.gene: set(t.controls) for t in TARGETS}
    by_rec = {}
    for r in rows:
        by_rec.setdefault(r["receptor"], []).append(r)
    recs = [g for g in by_rec if cog.get(g)]

    def per_receptor(score_key, shuffle=None, rng=None):
        out = []
        for g in recs:
            rs = by_rec[g]
            names = [r["ligand"] for r in rs]
            c = cog[g] & set(names)
            if not c or len(c) == len(names):
                continue
            if shuffle is not None:
                c = set(rng.choice(names, size=len(c), replace=False))
            pos = [r[score_key] for r in rs if r["ligand"] in c]; neg = [r[score_key] for r in rs if r["ligand"] not in c]
            out.append(auc(pos, neg))
        return out

    obs = per_receptor("cnn_affinity")
    size = per_receptor("heavy_atoms")
    rng = np.random.default_rng(0)
    null = np.array([np.mean(per_receptor("cnn_affinity", shuffle=True, rng=rng)) for _ in range(2000)])
    p = float((null >= np.mean(obs)).mean())
    ana = {"n_receptors": len(obs), "mean_auc_docking": float(np.mean(obs)), "median_auc_docking": float(np.median(obs)), "mean_auc_size_only": float(np.mean(size)), "median_auc_size_only": float(np.median(size)),
           "permutation_p_mean_auc": p, "null_mean_auc": float(null.mean()), "null_95th_percentile": float(np.percentile(null, 95))}
    res["analysis"] = ana
    (D / "result.json").write_text(json.dumps(res, indent=1))
    rep = (D / "report.md").read_text().split("\n## Controls")[0].rstrip("\n")
    rep += ("\n\n## Controls\n\n"
            f"- Permutation null (cognate labels shuffled within each receptor): mean AUC {ana['null_mean_auc']:.2f}, 95th percentile {ana['null_95th_percentile']:.2f}; observed mean {ana['mean_auc_docking']:.2f}, permutation p = {p:.3f}.\n"
            f"- Ligand-size baseline (heavy-atom count alone as the score): mean AUC {ana['mean_auc_size_only']:.2f}, median {ana['median_auc_size_only']:.2f}, against {ana['mean_auc_docking']:.2f} / {ana['median_auc_docking']:.2f} for the docking CNN affinity.\n"
            "- Reading: " + ("docking separates cognate ligands from other ligands better than chance" if p < 0.05 else "the enrichment is not distinguishable from chance") + (" and better than ligand size alone." if ana["mean_auc_docking"] > ana["mean_auc_size_only"] + 0.05 else ", but not clearly better than ligand size alone, so most of the signal may be size.") + "\n")
    (D / "report.md").write_text(rep)
    print(json.dumps(ana, indent=1))


if __name__ == "__main__":
    main()
