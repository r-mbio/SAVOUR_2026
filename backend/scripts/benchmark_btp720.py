#!/usr/bin/env python
"""Replication on a second, untouched official bitter benchmark: BTP720 (576 training, 144 test peptides; file from the xBitterT5 repository).

The candidate set is the one declared in scripts/benchmark_official_matched.py BEFORE this file was looked at (production recipe, ESM-2-only LR, ESM-2 + composition + features RBF SVM, GRE-style tree stack, composition RF); nothing was changed after seeing results here.
Every candidate is trained on the BTP720 training file only, chosen by 5-fold cross-validation AUC on it, and the test file is scored once. xBitterT5-720 weights are the published ones.

Original docstring of the BTP640 script follows.

Does the gap to the newest bitter predictors survive (a) a matched decision threshold and (b) tuning our recipe on the BTP640 training file only?

Everything of ours is trained on the official BTP640 training file only (512 peptides); hyperparameters, layer and feature set are chosen by 5-fold cross-validation AUC on that file;
the official test file (128 peptides) is scored once. Published models come from scripts/benchmark_published_predictors.py (xBitterT5-640 weights; iBitter-GRE retrained from the authors' code).

Reported per model on the test file:
  AUC [95 % bootstrap CI]; paired bootstrap difference in AUC to each published model (our minus theirs);
  MCC at the model's own decision rule (ours: threshold chosen on out-of-fold training scores; published: their 0.5 rule);
  'oracle' MCC: the best MCC over all thresholds on the test file itself. It is an optimistic upper bound that is computed identically for every model, so it removes the effect of
  the cut-off from the comparison; it uses the test labels and must not be read as an achievable accuracy.

  python scripts/benchmark_official_matched.py [--boot 2000]
Writes results/benchmark/official_matched.json and .md
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()
from scripts import train_taste_v2 as T  # noqa: E402
from scripts.benchmark_baselines import aac_dpc  # noqa: E402
from scripts.benchmark_official import FILES, best_threshold, read  # noqa: E402

OUT = BACKEND / "results" / "benchmark"


def oracle_mcc(y, s):
    from sklearn.metrics import matthews_corrcoef
    return float(max(matthews_corrcoef(y, (s >= t).astype(int)) for t in np.unique(s)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=2000); ap.add_argument("--btp720", required=True); ap.add_argument("--xbit720", required=True)
    a = ap.parse_args()
    from sklearn.ensemble import ExtraTreesClassifier, GradientBoostingClassifier, RandomForestClassifier, StackingClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import matthews_corrcoef, roc_auc_score
    from sklearn.model_selection import StratifiedKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    import pandas as pd
    D720 = Path(a.btp720)
    dtr, dte = pd.read_csv(D720 / "train.csv"), pd.read_csv(D720 / "test.csv")
    trp, trn = [s.upper() for s in dtr[dtr.label == 1].sequence], [s.upper() for s in dtr[dtr.label == 0].sequence]
    tep, ten = [s.upper() for s in dte[dte.label == 1].sequence], [s.upper() for s in dte[dte.label == 0].sequence]
    Str, Ste = trp + trn, tep + ten
    ytr, yte = np.array([1] * len(trp) + [0] * len(trn)), np.array([1] * len(tep) + [0] * len(ten))
    allseq = sorted(set(Str) | set(Ste))
    layers = [8, 16, 22, 28, 33]
    E = T.embed(allseq, "esm2_t33_650M_UR50D", layers)
    LF = T.lit_features(allseq)
    AD = dict(zip(allseq, aac_dpc(allseq)))
    F = {"esm": lambda S, L: np.stack([E[L][s] for s in S]), "esm_lit": lambda S, L: np.stack([np.concatenate([E[L][s], LF[s]]) for s in S]),
         "esm_ad_lit": lambda S, L: np.stack([np.concatenate([E[L][s], AD[s], LF[s]]) for s in S]), "ad": lambda S, L: np.stack([AD[s] for s in S])}
    skf = StratifiedKFold(5, shuffle=True, random_state=0)
    scores, own_thr, notes = {}, {}, {}

    def select(name, fs, grid, layer_list):
        """grid: [(label, factory)]; chosen by out-of-fold AUC on the training file only."""
        best = None
        for L in layer_list:
            Xtr, Xte = F[fs](Str, L), F[fs](Ste, L)
            for lab, fac in grid:
                oof = np.zeros(len(ytr))
                for tr, va in skf.split(Xtr, ytr):
                    m = fac().fit(Xtr[tr], ytr[tr])
                    oof[va] = m.predict_proba(Xtr[va])[:, 1]
                au = roc_auc_score(ytr, oof)
                if best is None or au > best[0]:
                    best = (au, L, lab, fac, oof, Xtr, Xte)
        au, L, lab, fac, oof, Xtr, Xte = best
        scores[name] = fac().fit(Xtr, ytr).predict_proba(Xte)[:, 1]
        own_thr[name] = best_threshold(ytr, oof)
        notes[name] = f"layer {L}, {lab}, cv-AUC {au:.3f}" if layer_list != [None] else f"{lab}, cv-AUC {au:.3f}"

    lr = lambda C: (lambda: make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=4000)))
    lr_grid = [(f"C={C}", lr(C)) for C in (0.0003, 0.001, 0.003, 0.01, 0.03)]
    select("Our recipe (ESM-2 + 15 features, LR; layer 16/22/33)", "esm_lit", lr_grid, [16, 22, 33])
    select("Tuned A: ESM-2 only, LR (layer 8-33)", "esm", lr_grid, layers)
    svm_grid = [(f"C={C}", (lambda C=C: make_pipeline(StandardScaler(), SVC(C=C, gamma="scale", probability=True, random_state=0)))) for C in (1, 3, 10)]
    select("Tuned B: ESM-2 + composition + features, RBF SVM", "esm_ad_lit", svm_grid, layers)
    stack = lambda: make_pipeline(StandardScaler(), StackingClassifier(
        estimators=[("et", ExtraTreesClassifier(n_estimators=150, max_features="sqrt", random_state=45, n_jobs=-1)),
                    ("rf", RandomForestClassifier(n_estimators=200, max_features="sqrt", random_state=45, n_jobs=-1)),
                    ("gb", GradientBoostingClassifier(learning_rate=0.05, n_estimators=300, max_features="sqrt", subsample=0.5, random_state=37))],
        final_estimator=LogisticRegression(), n_jobs=1))
    select("Tuned C: ESM-2 + composition + features, tree stack (GRE-style)", "esm_ad_lit", [("ET+RF+GB->LR", stack)], [22])
    select("Composition random forest", "ad", [("n=500", lambda: RandomForestClassifier(n_estimators=500, random_state=0, n_jobs=8))], [None])

    x = json.loads(Path(a.xbit720).read_text())
    d = dict(zip(x["seqs"], x["prob"]))
    pubs = {"xBitterT5-720": np.array([d[s] for s in Ste])}
    allsc = {**scores, **pubs}
    rng = np.random.RandomState(0)
    B = {k: [] for k in allsc}
    D = {(k, p): [] for k in scores for p in pubs}
    for _ in range(a.boot):
        i = rng.randint(0, len(yte), len(yte))
        if len(set(yte[i])) < 2:
            continue
        au = {k: roc_auc_score(yte[i], v[i]) for k, v in allsc.items()}
        for k in allsc:
            B[k].append(au[k])
        for (k, p) in D:
            D[(k, p)].append(au[k] - au[p])
    rows = {}
    for k, s in allsc.items():
        thr = own_thr.get(k, 0.5)
        rows[k] = {"auc": float(roc_auc_score(yte, s)), "auc_ci": [float(np.percentile(B[k], 2.5)), float(np.percentile(B[k], 97.5))],
                   "mcc_own_rule": float(matthews_corrcoef(yte, (s >= thr).astype(int))), "mcc_oracle": oracle_mcc(yte, s), "ours": k in scores, "note": notes.get(k, "published"), "scores": [float(v) for v in s]}
        if k in scores:
            rows[k]["auc_diff_vs"] = {p: {"mean": float(roc_auc_score(yte, s) - roc_auc_score(yte, pubs[p])), "ci": [float(np.percentile(D[(k, p)], 2.5)), float(np.percentile(D[(k, p)], 97.5))]} for p in pubs}
    kk = lambda S: set().union(*[{q[i:i + 5] for i in range(len(q) - 4)} for q in S if len(q) >= 5])
    trk = kk(Str)
    res = {"test_seqs": list(Ste), "test_y": [int(v) for v in yte], "train_seqs": list(Str), "train_y": [int(v) for v in ytr], "protocol": __doc__.strip(), "n_test": [len(tep), len(ten)], "n_train": [len(trp), len(trn)],
           "test_share_5mer_with_training": float(np.mean([len(q) >= 5 and bool({q[i:i + 5] for i in range(len(q) - 4)} & trk) for q in Ste])),
           "test_in_btp640_files": None, "models": rows}
    (OUT / "btp720_replication.json").write_text(json.dumps(res, indent=1))
    L = ["# BTP720 test (second official benchmark): replication", "", "AUC [95 % CI]; MCC at each model's own rule; oracle MCC = best threshold on the test file (optimistic, identical treatment for all); paired AUC difference (ours minus theirs) with 95 % CI.", "",
         "| model | AUC [CI] | MCC own rule | MCC oracle | AUC diff vs xBitterT5-720 | selected on training data |", "|---|---|---|---|---|---|"]
    for k, r in sorted(rows.items(), key=lambda kv: -kv[1]["auc"]):
        d = r.get("auc_diff_vs", {})
        f = lambda p: "-" if p not in d else f"{d[p]['mean']:+.3f} [{d[p]['ci'][0]:+.3f}, {d[p]['ci'][1]:+.3f}]"
        L.append(f"| {k} | {r['auc']:.3f} [{r['auc_ci'][0]:.3f}, {r['auc_ci'][1]:.3f}] | {r['mcc_own_rule']:.3f} | {r['mcc_oracle']:.3f} | {f('xBitterT5-720')} | {r['note']} |")
    (OUT / "btp720_replication.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
