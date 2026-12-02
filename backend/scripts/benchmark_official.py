#!/usr/bin/env python
"""Apples-to-apples comparison on the OFFICIAL benchmark splits of the published umami (iUmami-SCM, UMP442) and bitter
(iBitter-SCM, BTP640) predictors.

Every model here is trained ONLY on the official training file and tested ONCE on the official independent test file, with the metrics those
papers report (accuracy, MCC, sensitivity, specificity, AUC). The production taste_v2 models are NOT used: their training table contains
these benchmark files, so evaluating them on the official test sets would leak. What is evaluated is the taste_v2 *recipe* (ESM-2 650M
mean embedding + 15 physicochemical features, logistic regression) retrained on the official training data, next to simpler
method families. Published numbers are quoted from the papers' abstracts (independent test sets) for context; they were obtained with
the authors' own pipelines, not re-run here.

  python scripts/benchmark_official.py [--boot 2000]
Writes results/benchmark/official.json, official.md and fig_official.png.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()
from scripts import train_taste_v2 as T  # noqa: E402
from scripts.benchmark_baselines import AA, DIP_IDX, aac_dpc  # noqa: E402

EXT = BACKEND / "data" / "peptides" / "external"
OUT = BACKEND / "results" / "benchmark"
PUBLISHED = {
    "umami": [("iUmami-SCM (Charoenkwan 2020)", {"acc": 0.865, "mcc": 0.679}, "independent test, abstract")],
    "bitter": [("iBitter-SCM (Charoenkwan 2020)", {"acc": 0.8438, "mcc": 0.688}, "independent test, abstract"),
               ("BERT4Bitter (Charoenkwan 2021)", {"acc": 0.922}, "independent test, abstract")],
}
FILES = {"umami": ("iUmami_train-positive.txt", "iUmami_train-negative.txt", "iUmami_test-positive.txt", "iUmami_test-negative.txt"),
         "bitter": ("iBitter_train-positive.fasta", "iBitter_train-negative.fasta", "iBitter_test-positive.fasta", "iBitter_test-negative.fasta")}


def read(fn):
    out = []
    for line in open(EXT / fn):
        s = line.strip().upper()
        if s and not s.startswith(">") and set(s) <= set(AA):
            out.append(s)
    return out


def cls_metrics(y, score, thr):
    from sklearn.metrics import matthews_corrcoef, roc_auc_score
    pred = (score >= thr).astype(int)
    tp = int(((pred == 1) & (y == 1)).sum()); tn = int(((pred == 0) & (y == 0)).sum())
    fp = int(((pred == 1) & (y == 0)).sum()); fn = int(((pred == 0) & (y == 1)).sum())
    return {"acc": (tp + tn) / len(y), "mcc": float(matthews_corrcoef(y, pred)), "sn": tp / max(1, tp + fn), "sp": tn / max(1, tn + fp),
            "auc": float(roc_auc_score(y, score))}


def best_threshold(y, s):
    """Threshold maximising MCC on the (out-of-fold) training scores; the test set is never used to choose it."""
    from sklearn.metrics import matthews_corrcoef
    cands = np.unique(np.quantile(s, np.linspace(0.05, 0.95, 91)))
    return float(max(cands, key=lambda t: matthews_corrcoef(y, (s >= t).astype(int))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=2000)
    a = ap.parse_args()
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import StratifiedKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    t0 = time.time()
    data = {}
    allseq = set()
    for task, (trp, trn, tep, ten) in FILES.items():
        d = {"train": (read(trp), read(trn)), "test": (read(tep), read(ten))}
        data[task] = d
        for part in d.values():
            allseq |= set(part[0]) | set(part[1])
    layers = [16, 22, 33]
    E = T.embed(sorted(allseq), "esm2_t33_650M_UR50D", layers)
    LF = T.lit_features(sorted(allseq))
    AD = dict(zip(sorted(allseq), aac_dpc(sorted(allseq))))
    res = {"built": time.strftime("%Y-%m-%d"), "tasks": {}, "published": PUBLISHED,
           "note": ("Models are trained on the official training file only and evaluated once on the official independent test file; thresholds are chosen on "
                    "out-of-fold training scores. Published numbers are quoted from the papers' abstracts and were produced by the authors' pipelines.")}
    for task, d in data.items():
        trp, trn = d["train"]
        tep, ten = d["test"]
        Xs_tr = trp + trn
        y_tr = np.array([1] * len(trp) + [0] * len(trn))
        Xs_te = tep + ten
        y_te = np.array([1] * len(tep) + [0] * len(ten))
        overlap = len((set(trp) | set(trn)) & (set(tep) | set(ten)))
        conflicts = len(set(trp) & set(trn)) + len(set(tep) & set(ten))
        feats = {
            "esm_lit": lambda S, L: np.stack([np.concatenate([E[L][s], LF[s]]) for s in S]),
            "esm": lambda S, L: np.stack([E[L][s] for s in S]),
            "lit": lambda S, L: np.stack([LF[s] for s in S]),
            "ad": lambda S, L: np.stack([AD[s] for s in S]),
        }
        skf = StratifiedKFold(5, shuffle=True, random_state=0)
        scores, thr, notes = {}, {}, {}

        def evaluate(name, make, X_tr, X_te, grid=None):
            """grid: list of (label, estimator factory); best chosen by out-of-fold AUC on the training data."""
            best = None
            for lab, fac in (grid or [("", make)]):
                oof = np.zeros(len(y_tr))
                for tr, va in skf.split(X_tr, y_tr):
                    m = fac().fit(X_tr[tr], y_tr[tr])
                    oof[va] = m.decision_function(X_tr[va]) if hasattr(m, "decision_function") else m.predict_proba(X_tr[va])[:, 1]
                au = roc_auc_score(y_tr, oof)
                if best is None or au > best[0]:
                    best = (au, lab, fac, oof)
            au, lab, fac, oof = best
            m = fac().fit(X_tr, y_tr)
            sc = m.decision_function(X_te) if hasattr(m, "decision_function") else m.predict_proba(X_te)[:, 1]
            scores[name], thr[name], notes[name] = sc, best_threshold(y_tr, oof), f"{lab} cv-AUC {au:.3f}".strip()

        lr = lambda C: (lambda: make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=4000)))
        # ESM-2 + features (the taste_v2 recipe): layer and C chosen by cross-validation on the training data
        best = None
        for L in layers:
            Xtr_L, Xte_L = feats["esm_lit"](Xs_tr, L), feats["esm_lit"](Xs_te, L)
            for C in (0.0003, 0.001, 0.003, 0.01):
                oof = np.zeros(len(y_tr))
                for tr, va in skf.split(Xtr_L, y_tr):
                    oof[va] = lr(C)().fit(Xtr_L[tr], y_tr[tr]).predict_proba(Xtr_L[va])[:, 1]
                au = roc_auc_score(y_tr, oof)
                if best is None or au > best[0]:
                    best = (au, L, C, oof, Xtr_L, Xte_L)
        au, L, C, oof, Xtr_L, Xte_L = best
        m = lr(C)().fit(Xtr_L, y_tr)
        scores["taste_v2 recipe (ESM-2 + features, LR)"] = m.predict_proba(Xte_L)[:, 1]
        thr["taste_v2 recipe (ESM-2 + features, LR)"] = best_threshold(y_tr, oof)
        notes["taste_v2 recipe (ESM-2 + features, LR)"] = f"layer {L}, C={C}, cv-AUC {au:.3f}"
        Xe_tr, Xe_te = feats["esm"](Xs_tr, L), feats["esm"](Xs_te, L)
        evaluate("ESM-2 embedding only (LR)", None, Xe_tr, Xe_te, grid=[(f"C={C_}", lr(C_)) for C_ in (0.0003, 0.001, 0.003, 0.01)])
        evaluate("15 physicochemical features (LR)", None, feats["lit"](Xs_tr, L), feats["lit"](Xs_te, L), grid=[(f"C={C_}", lr(C_)) for C_ in (0.1, 1, 10)])
        Xa_tr, Xa_te = feats["ad"](Xs_tr, L), feats["ad"](Xs_te, L)
        evaluate("AAC+DPC random forest", lambda: RandomForestClassifier(n_estimators=500, min_samples_leaf=1, random_state=0, n_jobs=8), Xa_tr, Xa_te)
        evaluate("AAC+DPC SVM", None, Xa_tr, Xa_te, grid=[(f"C={C_}", (lambda C_=C_: make_pipeline(StandardScaler(), SVC(C=C_, gamma="scale")))) for C_ in (1, 10)])
        # SCM-style: mean dipeptide log-odds propensity from the training file (no GA tuning)
        def scm_scores(S_tr, y, S_te):
            D = lambda S: np.stack([AD[s][20:] for s in S])
            Dtr = D(S_tr)
            wp = Dtr[y == 1].sum(0) + 0.5
            wn = Dtr[y == 0].sum(0) + 0.5
            prop = np.log(wp / wp.sum()) - np.log(wn / wn.sum())
            return D(S_te) @ prop
        oof = np.zeros(len(y_tr))
        for tr, va in skf.split(np.zeros(len(y_tr)), y_tr):
            oof[va] = scm_scores([Xs_tr[i] for i in tr], y_tr[tr], [Xs_tr[i] for i in va])
        scores["SCM-style dipeptide propensity"] = scm_scores(Xs_tr, y_tr, Xs_te)
        thr["SCM-style dipeptide propensity"] = best_threshold(y_tr, oof)
        notes["SCM-style dipeptide propensity"] = f"cv-AUC {roc_auc_score(y_tr, oof):.3f}"

        rows = {}
        for name, sc in scores.items():
            rows[name] = {**cls_metrics(y_te, sc, thr[name]), "note": notes[name]}
        rng = np.random.RandomState(0)
        ci = {name: {"acc": [], "mcc": [], "auc": []} for name in scores}
        for _ in range(a.boot):
            idx = rng.randint(0, len(y_te), len(y_te))
            if len(set(y_te[idx])) < 2:
                continue
            for name, sc in scores.items():
                mm = cls_metrics(y_te[idx], sc[idx], thr[name])
                for k in ("acc", "mcc", "auc"):
                    ci[name][k].append(mm[k])
        for name in rows:
            rows[name]["ci"] = {k: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] for k, v in ci[name].items()}
        res["tasks"][task] = {"n_train": [len(trp), len(trn)], "n_test": [len(tep), len(ten)], "train_test_identical_sequences": overlap,
                              "label_conflicts_within_split": conflicts, "methods": rows}
        print(task, {k: (round(v["acc"], 3), round(v["mcc"], 3), round(v["auc"], 3)) for k, v in rows.items()}, f"{time.time()-t0:.0f}s", flush=True)

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "official.json").write_text(json.dumps(res, indent=2))
    L = ["# Official benchmark splits (iUmami-SCM UMP442, iBitter-SCM BTP640)", "", res["note"], ""]
    for task, r in res["tasks"].items():
        L += [f"## {task}: train {r['n_train'][0]} + / {r['n_train'][1]} −, independent test {r['n_test'][0]} + / {r['n_test'][1]} −",
              f"(identical sequences shared between train and test: {r['train_test_identical_sequences']}; label conflicts within a split: {r['label_conflicts_within_split']})", "",
              "| Method | ACC [95 % CI] | MCC [95 % CI] | AUC [95 % CI] | Sn | Sp | selected on training data |", "|---|---|---|---|---|---|---|"]
        for name, m in sorted(r["methods"].items(), key=lambda kv: -kv[1]["mcc"]):
            c = m["ci"]
            L.append(f"| {name} | {m['acc']:.3f} [{c['acc'][0]:.3f}–{c['acc'][1]:.3f}] | {m['mcc']:.3f} [{c['mcc'][0]:.3f}–{c['mcc'][1]:.3f}] | {m['auc']:.3f} [{c['auc'][0]:.3f}–{c['auc'][1]:.3f}] | {m['sn']:.2f} | {m['sp']:.2f} | {m['note']} |")
        for nm, mt, src in PUBLISHED.get(task, []):
            L.append(f"| *published: {nm}* | {mt['acc']:.3f} | {('%.3f' % mt['mcc']) if 'mcc' in mt else 'not reported'} | — | — | — | {src} |")
        L.append("")
    (OUT / "official.md").write_text("\n".join(L))
    print("\n".join(L[:30]))


if __name__ == "__main__":
    main()
