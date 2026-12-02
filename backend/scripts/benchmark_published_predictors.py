#!/usr/bin/env python
"""Head-to-head with newer published predictors on the OFFICIAL independent test files (iBitter/BTP640 test: 128 peptides; iUmami/UMP442 test: 89 peptides).

Runnable predictors only (no web servers are queried):
  bitter  xBitterT5-640   published weights (cbbl-skku-org/xBitterT5-640) run with the authors' inference code; see scripts/published_xbittert5.py (--xbit json)
  bitter  iBitter-GRE     the authors' stacking classifier (extra trees + random forest + gradient boosting -> logistic regression, their seeds) trained on the
                          feature files they publish (physicochemical features + ESM-2 8M embedding) and tested on their testing file; no trained model is released
  umami   ESM-Umami       RE-IMPLEMENTED from the authors' training script (ESM-2 8M mean embedding -> stacking of RF, XGBoost, SVM -> logistic regression) on their
                          published training table; no trained model is released and their pickle is not loaded
Not run: UmamiCPM (its inputs are the outputs of four other predictors), and the web-server-only predictors (iUP-BERT, UMPred-FRL, BERT4Bitter, iUmami-DRLF).
Every model is scored on all test peptides and on the part that shares no 5-mer with ITS OWN training peptides (the property a grouped split enforces).
Intervals are 95 % bootstrap over test peptides. Nothing is tuned on the test set.

  python scripts/benchmark_published_predictors.py --xbit /tmp/hh_out/xbittert5.json --repos /tmp/hh_repos
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from scripts.benchmark_official import FILES, read  # noqa: E402

OUT = BACKEND / "results" / "benchmark"
AA = set("ACDEFGHIKLMNPQRSTVWY")


def kmers(s, k=5):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def shared_mask(test, train):
    trk = set().union(*[kmers(s) for s in train if len(s) >= 5])
    return np.array([len(s) >= 5 and bool(kmers(s) & trk) for s in test])


def metrics(y, prob, pred, n_boot=2000, seed=0):
    from sklearn.metrics import accuracy_score, matthews_corrcoef, roc_auc_score
    y, prob, pred = np.asarray(y), np.asarray(prob), np.asarray(pred)
    if len(set(y)) < 2 or min((y == 1).sum(), (y == 0).sum()) < 5:
        return {"n": int(len(y)), "note": "too few of one class"}
    rng = np.random.RandomState(seed)
    a, m = [], []
    for _ in range(n_boot):
        i = rng.randint(0, len(y), len(y))
        if len(set(y[i])) < 2:
            continue
        a.append(roc_auc_score(y[i], prob[i])); m.append(matthews_corrcoef(y[i], pred[i]))
    return {"n": int(len(y)), "n_pos": int((y == 1).sum()), "auc": float(roc_auc_score(y, prob)), "auc_ci": [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))],
            "mcc": float(matthews_corrcoef(y, pred)), "mcc_ci": [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))], "acc": float(accuracy_score(y, pred))}


def block(name, seqs, y, prob, pred, train_seqs):
    sh = shared_mask(seqs, train_seqs)
    y, prob, pred = np.asarray(y), np.asarray(prob), np.asarray(pred)
    return {"scores": {"seqs": list(seqs), "y": [int(v) for v in y], "prob": [float(v) for v in prob]}, "model": name, "share_5mer_with_own_training": float(sh.mean()),
            "all": metrics(y, prob, pred), "shared": metrics(y[sh], prob[sh], pred[sh]), "novel": metrics(y[~sh], prob[~sh], pred[~sh])}


def ibitter_gre(repo):
    import pandas as pd
    from sklearn.ensemble import ExtraTreesClassifier, GradientBoostingClassifier, RandomForestClassifier, StackingClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    D = repo / "Data"
    tr = pd.read_csv(D / "training.csv"); te = pd.read_csv(D / "testing.csv")      # row order is kept: the fasta files are in the same order
    fa = lambda f: [l.strip().upper() for l in open(D / f) if l.strip() and not l.startswith(">")]
    Str, Ste = fa("tarining.fasta"), fa("testing.fasta")
    assert len(Str) == len(tr) and len(Ste) == len(te), (len(Str), len(tr), len(Ste), len(te))
    for S, df in ((Str, tr), (Ste, te)):                                           # the rows of csv and fasta must be the same peptides
        comp = np.array([s.count("A") / len(s) for s in S])
        assert np.allclose(comp, df["composition_A"].values, atol=1e-3), "csv rows are not in fasta order"
    X, y, Xt, yt = tr.iloc[:, 1:].values, tr.iloc[:, 0].values, te.iloc[:, 1:].values, te.iloc[:, 0].values
    sc = StandardScaler().fit(X)
    base = [("extra_trees", ExtraTreesClassifier(n_jobs=-1, bootstrap=False, max_features="sqrt", n_estimators=150, random_state=45)),
            ("random_forest", RandomForestClassifier(n_jobs=-1, n_estimators=200, random_state=45, bootstrap=False, max_features="sqrt")),
            ("gb", GradientBoostingClassifier(learning_rate=0.05, loss="exponential", max_features="sqrt", n_estimators=300, subsample=0.5, random_state=37))]
    clf = StackingClassifier(estimators=base, final_estimator=LogisticRegression(), n_jobs=-1).fit(sc.transform(X), y)
    return Ste, yt, clf.predict_proba(sc.transform(Xt))[:, 1], clf.predict(sc.transform(Xt)), Str


def esm_umami(repo, test_seqs):
    import pandas as pd
    import torch
    import esm as esm_lib
    from sklearn.ensemble import RandomForestClassifier, StackingClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC
    from xgboost import XGBClassifier
    df = pd.read_csv(repo / "paper_model_training" / "clean_dataset.csv")
    df.columns = [c.strip().lower() for c in df.columns]
    df["sequence"] = df["sequence"].astype(str).str.upper().str.strip()
    df = df[df["sequence"].map(lambda s: len(s) > 0 and set(s) <= AA)].drop_duplicates("sequence")
    seqs, y = df["sequence"].tolist(), df["label"].astype(int).values
    model, alpha = esm_lib.pretrained.esm2_t6_8M_UR50D()
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model.eval().to(dev)
    conv = alpha.get_batch_converter()

    def emb(S):                                                                    # mean over all tokens incl. start/end, as their HF script does
        out = []
        with torch.no_grad():
            for s in S:
                _, _, t = conv([("x", s[:48])])
                out.append(model(t.to(dev), repr_layers=[6])["representations"][6][0].float().mean(0).cpu().numpy())
        return np.stack(out)
    X, Xt = emb(seqs), emb(test_seqs)
    est = [("rf", RandomForestClassifier(n_estimators=300, random_state=42, n_jobs=-1)),
           ("xgb", XGBClassifier(n_estimators=200, learning_rate=0.05, eval_metric="logloss", random_state=42)),
           ("svm", make_pipeline(StandardScaler(), SVC(probability=True, random_state=42)))]
    clf = StackingClassifier(estimators=est, final_estimator=LogisticRegression(), cv=5, n_jobs=-1).fit(X, y)
    p = clf.predict_proba(Xt)[:, 1]
    return p, (p >= 0.5).astype(int), seqs, int(len(seqs)), int(y.sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--xbit", required=True); ap.add_argument("--repos", required=True)
    a = ap.parse_args()
    repos = Path(a.repos)
    EXT = BACKEND / "data" / "peptides" / "external"
    res = {"protocol": __doc__.strip(), "bitter": [], "umami": []}
    tr_b = read(FILES["bitter"][0]) + read(FILES["bitter"][1])
    # xBitterT5
    x = json.loads(Path(a.xbit).read_text())
    res["bitter"].append({**block("xBitterT5-640 (published weights)", x["seqs"], x["y"], x["prob"], x["pred"], tr_b), "run": "published weights, authors' inference code"})
    # iBitter-GRE
    S, yt, p, pr, Str = ibitter_gre(repos / "iBitter-GRE")
    res["bitter"].append({**block("iBitter-GRE (authors' stacking code, their features)", S, yt, p, pr, Str), "run": "retrained from authors' code and feature files"})
    # ESM-Umami on the official umami test file
    pos, neg = read(FILES["umami"][2]), read(FILES["umami"][3])
    St = pos + neg
    yt = [1] * len(pos) + [0] * len(neg)
    p, pr, tr_seqs, n_tr, n_pos = esm_umami(repos / "ESM-Umami-Predictor", St)
    exact = sum(1 for s in St if s in set(tr_seqs))
    res["umami"].append({**block("ESM-Umami recipe (ESM-2 8M + stacking)", St, yt, p, pr, tr_seqs), "run": "re-implemented from the authors' training script on their table",
                         "train_n": n_tr, "train_pos": n_pos, "test_peptides_also_in_their_training_table": int(exact)})
    (OUT / "published_predictors.json").write_text(json.dumps(res, indent=1))
    f = lambda m: "-" if "auc" not in m else f"{m['auc']:.3f} [{m['auc_ci'][0]:.3f}, {m['auc_ci'][1]:.3f}] / MCC {m['mcc']:.3f}"
    L = ["# Newer published predictors on the official test files", "", "AUC [95 % CI] / MCC, on all test peptides and on the part that shares no 5-mer with the model's own training peptides.", "",
         "| task | model | share 5-mer with own training | all | no shared 5-mer | shared 5-mer |", "|---|---|---|---|---|---|"]
    for task in ("bitter", "umami"):
        for r in res[task]:
            L.append(f"| {task} | {r['model']} | {r['share_5mer_with_own_training']:.0%} | {f(r['all'])} | {f(r['novel'])} (n={r['novel']['n']}) | {f(r['shared'])} (n={r['shared']['n']}) |")
    (OUT / "published_predictors.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
