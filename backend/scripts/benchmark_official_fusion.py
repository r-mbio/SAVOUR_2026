#!/usr/bin/env python
"""Official-split benchmark (UMP442 / BTP640) for the PRODUCTION recipe: ESM-2 + literature-feature logistic regression FUSED with the SMILES-derived chemistry member
(random forest on RDKit descriptors + MACCS + Morgan counts, modules/taste/chem_fusion.py).

Same protocol as benchmark_official.py: train on the official training file only, test once on the official independent test file. Sequence settings (layer, C) are the
ones that script selected by cross-validation on the training data (read from results/benchmark/official.json). The fusion reference (mean / sd of the logits) and the
decision threshold come from 5-fold out-of-fold training scores; the test file is never used to choose anything.
Writes results/benchmark/official_fusion.{json,md}.
"""
import json
import sys
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()
from scripts import train_taste_v2 as T  # noqa: E402
from scripts.benchmark_official import FILES, OUT, best_threshold, cls_metrics, read  # noqa: E402
from modules.taste import chem_fusion as CF  # noqa: E402

CFG = {"umami": (33, 0.001), "bitter": (22, 0.01)}  # layer, C chosen by CV in benchmark_official.py (official.md, 'selected on training data')


def main():
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    data = {t: {"train": (read(a), read(b)), "test": (read(c), read(d))} for t, (a, b, c, d) in FILES.items()}
    allseq = sorted({s for d in data.values() for p in d.values() for l in p for s in l})
    E = T.embed(allseq, "esm2_t33_650M_UR50D", sorted({v[0] for v in CFG.values()}))
    LF = T.lit_features(allseq)
    res = {"tasks": {}}
    for task, d in data.items():
        L, C = CFG[task]
        S_tr = d["train"][0] + d["train"][1]; y_tr = np.array([1] * len(d["train"][0]) + [0] * len(d["train"][1]))
        S_te = d["test"][0] + d["test"][1]; y_te = np.array([1] * len(d["test"][0]) + [0] * len(d["test"][1]))
        X = lambda S: np.stack([np.concatenate([E[L][s], LF[s]]) for s in S])
        Xs_tr, Xs_te = X(S_tr), X(S_te)
        Xc_tr, Xc_te = CF.chem_matrix(S_tr, "all"), CF.chem_matrix(S_te, "all")
        seq = lambda: make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=4000))
        chem = lambda: RandomForestClassifier(n_estimators=400, min_samples_leaf=2, class_weight="balanced_subsample", n_jobs=8, random_state=0)
        oof_s, oof_c = np.zeros(len(y_tr)), np.zeros(len(y_tr))
        for tr, va in StratifiedKFold(5, shuffle=True, random_state=0).split(Xs_tr, y_tr):
            oof_s[va] = seq().fit(Xs_tr[tr], y_tr[tr]).predict_proba(Xs_tr[va])[:, 1]
            oof_c[va] = chem().fit(Xc_tr[tr], y_tr[tr]).predict_proba(Xc_tr[va])[:, 1]
        ref = CF.fit_fusion_reference(oof_s, oof_c)
        ps = seq().fit(Xs_tr, y_tr).predict_proba(Xs_te)[:, 1]
        pc = chem().fit(Xc_tr, y_tr).predict_proba(Xc_te)[:, 1]
        out = {}
        for name, oof, p in (("sequence only", oof_s, ps), ("chemistry only", oof_c, pc), ("fused (production recipe)", CF.fuse(oof_s, oof_c, ref), CF.fuse(ps, pc, ref))):
            thr = best_threshold(y_tr, oof)
            out[name] = cls_metrics(y_te, p, thr)
        res["tasks"][task] = {"n_train": len(y_tr), "n_test": len(y_te), "models": out}
        print(task, {k: round(v["auc"], 3) for k, v in out.items()})
    (OUT / "official_fusion.json").write_text(json.dumps(res, indent=2))
    L_ = ["# Official benchmark splits: production recipe (sequence + SMILES chemistry fusion)", "",
          "Trained on the official training file only, tested once on the official independent test file (see scripts/benchmark_official_fusion.py).", ""]
    for task, v in res["tasks"].items():
        L_ += [f"## {task}: train {v['n_train']}, independent test {v['n_test']}", "", "| model | AUC | ACC | MCC | Sn | Sp |", "|---|---|---|---|---|---|"]
        L_ += [f"| {n} | {m['auc']:.3f} | {m['acc']:.3f} | {m['mcc']:.3f} | {m['sn']:.2f} | {m['sp']:.2f} |" for n, m in v["models"].items()] + [""]
    (OUT / "official_fusion.md").write_text("\n".join(L_))


if __name__ == "__main__":
    main()
