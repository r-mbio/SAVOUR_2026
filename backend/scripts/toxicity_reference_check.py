#!/usr/bin/env python
"""Compare our toxicity model with the published ToxinPred 3.0 recipe on ToxinPred 3.0's own data.

No third-party code or pickled model is executed: only the plain train / test CSV files of ToxinPred 3.0 are read, and its published recipe (extra-trees on amino-acid +
dipeptide composition, "model 1" of the paper) is re-implemented here. The re-implementation is checked against the paper's reported independent-set numbers (AUC 0.95, ACC 0.89,
MCC 0.78); our production toxicity model (trained WITHOUT these test rows) is then evaluated on the same rows, on the full test set and on the near-duplicate-filtered subset
we normally report, split by peptide length.

  python scripts/toxicity_reference_check.py --data <path to the ToxinPred3 dataset folder>
Writes results/benchmark/toxicity_reference.{json,md}.
"""
import argparse
import json
import sys
from pathlib import Path

import joblib
import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from scripts.benchmark_baselines import aac_dpc  # noqa: E402
from scripts.train_safety_models import clean, dedupe_against, features, metrics, read  # noqa: E402


def block(y, p, lens):
    out = {"overall": metrics(y, p)}
    for lo, hi in ((4, 8), (9, 15), (16, 35)):
        m = (lens >= lo) & (lens <= hi)
        if m.sum() > 20 and len(set(y[m])) == 2:
            out[f"len_{lo}_{hi}"] = metrics(y[m], p[m])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    a = ap.parse_args()
    from sklearn.ensemble import ExtraTreesClassifier
    d = Path(a.data)
    tp, tn = clean(read(d / "train_pos.csv")), clean(read(d / "train_neg.csv"))
    ep, en = clean(read(d / "test_pos.csv")), clean(read(d / "test_neg.csv"))
    Xtr_s, ytr = tp + tn, np.array([1] * len(tp) + [0] * len(tn))
    Xte_s, yte = ep + en, np.array([1] * len(ep) + [0] * len(en))
    lens = np.array([len(s) for s in Xte_s])
    print(f"train {len(tp)}+/{len(tn)}-, test {len(ep)}+/{len(en)}-; lengths {lens.min()}-{lens.max()}", flush=True)
    # published recipe re-implemented (extra trees on AAC + DPC)
    et = ExtraTreesClassifier(n_estimators=500, random_state=0, n_jobs=8).fit(aac_dpc(Xtr_s), ytr)
    p_et = et.predict_proba(aac_dpc(Xte_s))[:, 1]
    # our production model (trained without these test rows)
    prod = joblib.load(BACKEND / "models" / "safety" / "toxicity_model.joblib")
    p_prod = prod["model"].predict_proba(np.stack([features(s) for s in Xte_s]))[:, 1]
    # near-duplicate filtered subset (as in our own reporting)
    keep_pos = set(dedupe_against(ep, tp + tn))
    keep_neg = set(dedupe_against(en, tp + tn))
    keep = np.array([(s in keep_pos) if y == 1 else (s in keep_neg) for s, y in zip(Xte_s, yte)])
    res = {"data": {"train_pos": len(tp), "train_neg": len(tn), "test_pos": len(ep), "test_neg": len(en), "test_after_neardup_filter": int(keep.sum()),
                    "test_length_min": int(lens.min()), "test_length_max": int(lens.max())},
           "published_toxinpred3_independent": {"ET AAC+DPC": {"auc": 0.95, "acc": 0.89, "mcc": 0.78}, "hybrid ML+motif": {"auc": 0.98, "mcc": 0.81}},
           "full_test": {"reimplemented_extra_trees_aac_dpc": block(yte, p_et, lens), "our_production_model": block(yte, p_prod, lens)},
           "neardup_filtered_test": {"reimplemented_extra_trees_aac_dpc": block(yte[keep], p_et[keep], lens[keep]), "our_production_model": block(yte[keep], p_prod[keep], lens[keep])}}
    from sklearn.metrics import accuracy_score
    res["full_test"]["reimplemented_extra_trees_aac_dpc"]["overall"]["acc"] = round(float(accuracy_score(yte, p_et >= 0.5)), 4)
    res["full_test"]["our_production_model"]["overall"]["acc"] = round(float(accuracy_score(yte, p_prod >= 0.5)), 4)
    out = BACKEND / "results" / "benchmark"
    (out / "toxicity_reference.json").write_text(json.dumps(res, indent=2))
    L = ["# Toxicity: our model vs the published ToxinPred 3.0 recipe on ToxinPred 3.0's data", "", res["data"].__repr__(), "",
         "Published (independent set): extra-trees AAC+DPC AUC 0.95, ACC 0.89, MCC 0.78; hybrid with motifs AUC 0.98, MCC 0.81.", "",
         "| Test set | Model | n | AUC | AP | MCC | F1 |", "|---|---|---|---|---|---|---|"]
    for part, title in (("full_test", "full independent test set"), ("neardup_filtered_test", "near-duplicates removed")):
        for name, b in res[part].items():
            for k, m in b.items():
                L.append(f"| {title}, {k} | {name} | {m['n']} | {m.get('auc')} | {m.get('ap')} | {m.get('mcc')} | {m.get('f1')} |")
    (out / "toxicity_reference.md").write_text("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
