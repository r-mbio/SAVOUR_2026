#!/usr/bin/env python
"""Bitter peptides: grouped cross-validation over ALL bitter data we hold (our table + the public BTP640 and BTP720 files), with every model fixed in advance.

Data: positives = our bitter positives + BTP640/BTP720 positives; negatives = our explicit negatives + BTP640/BTP720 negatives; peptides labelled both ways are dropped.
Folds: 5-fold StratifiedGroupKFold, groups = connected components over shared 5-mers, so no near-duplicate pair crosses a fold. The out-of-fold predictions are pooled.
No model is chosen or tuned on a test fold. Models and hyperparameters were fixed before this run:
  recipe      ESM-2 650M layer 22 mean + 15 literature features, standardised logistic regression C=0.01 (production recipe)
  esm_l8      ESM-2 650M layer 8 mean, logistic regression C=0.01 (the layer that cross-validation on BTP640/BTP720 training files preferred)
  comp_rf     amino-acid + dipeptide composition, random forest (500 trees)
  finetune    ESM-2 650M, last 6 transformer layers + a linear head trained end to end (lr 5e-5, batch 16); the epoch (1-10) is chosen on a group-held 10 % of the TRAINING part of each fold
  ensemble    mean rank of recipe, comp_rf and finetune
  ensemble_light  mean rank of recipe and comp_rf only (no fine-tuned member; added after the first run, same folds)
  python scripts/benchmark_bitter_cv.py [--boot 2000]
Writes results/benchmark/bitter_cv.json and .md.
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
import torch  # noqa: E402
from scripts import train_taste_v2 as T  # noqa: E402
from scripts.benchmark_baselines import aac_dpc  # noqa: E402
from scripts.benchmark_official import FILES, read  # noqa: E402

OUT = BACKEND / "results" / "benchmark"
AAS = set("ACDEFGHIKLMNPQRSTVWY")


def load_data(btp720):
    import pandas as pd
    known, neg, _ = T.load_master()
    pos = {s for s, t in known.items() if "bitter" in t}
    ng = set(neg["bitter"])
    pos |= set(read(FILES["bitter"][0])) | set(read(FILES["bitter"][2]))
    ng |= set(read(FILES["bitter"][1])) | set(read(FILES["bitter"][3]))
    for f in ("train", "test"):
        d = pd.read_csv(Path(btp720) / f"{f}.csv")
        for s, v in zip(d.sequence, d.label):
            (pos if v == 1 else ng).add(s.upper())
    both = pos & ng
    pos, ng = {s for s in pos - both if set(s) <= AAS}, {s for s in ng - both if set(s) <= AAS}
    seqs = sorted(pos | ng)
    return seqs, np.array([1 if s in pos else 0 for s in seqs]), len(both)


def finetune_fold(tr_seqs, ytr, tr_groups, te_seqs, seed=0, max_ep=10, lr=5e-5, nlast=6, bs=16):
    import esm as esm_lib
    dev = torch.device("cuda")
    torch.manual_seed(seed)
    rng = np.random.RandomState(seed)
    ug = sorted(set(tr_groups))
    rng.shuffle(ug)
    hold = set(ug[:max(1, len(ug) // 10)])
    iv = np.array([g in hold for g in tr_groups])                                  # inner validation: whole groups of the training part
    model, alpha = esm_lib.pretrained.esm2_t33_650M_UR50D()
    conv = alpha.get_batch_converter()
    for p in model.parameters():
        p.requires_grad = False
    for l in model.layers[-nlast:]:
        for p in l.parameters():
            p.requires_grad = True
    for p in model.emb_layer_norm_after.parameters():
        p.requires_grad = True
    model.to(dev)
    head = torch.nn.Linear(1280, 1).to(dev)
    params = [p for p in model.parameters() if p.requires_grad] + list(head.parameters())
    opt = torch.optim.AdamW(params, lr=lr, weight_decay=0.01)
    pw = float((ytr == 0).sum() / max(1, (ytr == 1).sum()))

    def fwd(S, train):
        model.train(train)
        _, _, t = conv([(str(i), s) for i, s in enumerate(S)])
        with torch.autocast("cuda", dtype=torch.bfloat16):
            r = model(t.to(dev), repr_layers=[33])["representations"][33]
        mask = (t.to(dev) != alpha.padding_idx) & (t.to(dev) != alpha.cls_idx) & (t.to(dev) != alpha.eos_idx)
        z = (r.float() * mask.unsqueeze(-1)).sum(1) / mask.sum(1, keepdim=True)
        return head(z).squeeze(-1)

    def predict(S):
        out = []
        with torch.no_grad():
            for b in range(0, len(S), 64):
                out.append(fwd(S[b:b + 64], False).float().cpu().numpy())
        return np.concatenate(out)

    from sklearn.metrics import roc_auc_score
    trn = [i for i in range(len(tr_seqs)) if not iv[i]]
    best = (-1, None)
    for ep in range(max_ep):
        perm = rng.permutation(trn)
        for b in range(0, len(perm), bs):
            i = perm[b:b + bs]
            lo = torch.nn.functional.binary_cross_entropy_with_logits(fwd([tr_seqs[k] for k in i], True), torch.tensor(ytr[i], dtype=torch.float32, device=dev),
                                                                      pos_weight=torch.tensor(pw, device=dev))
            opt.zero_grad(); lo.backward(); opt.step()
        if iv.sum() >= 10 and len(set(ytr[iv])) == 2:
            au = roc_auc_score(ytr[iv], predict([tr_seqs[k] for k in np.where(iv)[0]]))
        else:
            au = ep
        if au > best[0]:
            best = (au, predict(te_seqs), ep + 1)
    del model, head, opt
    import gc
    gc.collect(); torch.cuda.empty_cache()
    return best[1], best[2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--btp720", required=True)
    a = ap.parse_args()
    from scipy.stats import rankdata
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import matthews_corrcoef, roc_auc_score
    from sklearn.model_selection import StratifiedGroupKFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler

    seqs, y, nboth = load_data(a.btp720)
    gid = T.group_ids(seqs)
    groups = np.array([gid[s] for s in seqs])
    print(f"{len(seqs)} peptides, {int(y.sum())} bitter, {nboth} dropped (labelled both ways), {len(set(groups))} groups", flush=True)
    E = T.embed(seqs, "esm2_t33_650M_UR50D", [8, 22])
    LF = T.lit_features(seqs)
    AD = dict(zip(seqs, aac_dpc(seqs)))
    X = {"recipe": np.stack([np.concatenate([E[22][s], LF[s]]) for s in seqs]), "esm_l8": np.stack([E[8][s] for s in seqs]), "comp_rf": np.stack([AD[s] for s in seqs])}
    oof = {k: np.zeros(len(y)) for k in ("recipe", "esm_l8", "comp_rf", "finetune", "ensemble", "ensemble_light")}
    fold = np.zeros(len(y), int)
    epochs = []
    for f, (tr, te) in enumerate(StratifiedGroupKFold(5, shuffle=True, random_state=0).split(seqs, y, groups)):
        fold[te] = f
        for k, C in (("recipe", 0.01), ("esm_l8", 0.01)):
            m = make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=4000)).fit(X[k][tr], y[tr])
            oof[k][te] = m.predict_proba(X[k][te])[:, 1]
        oof["comp_rf"][te] = RandomForestClassifier(n_estimators=500, random_state=0, n_jobs=8).fit(X["comp_rf"][tr], y[tr]).predict_proba(X["comp_rf"][te])[:, 1]
        p, ep = finetune_fold([seqs[i] for i in tr], y[tr], list(groups[tr]), [seqs[i] for i in te])
        oof["finetune"][te] = p; epochs.append(ep)
        r = lambda v: rankdata(v) / len(v)
        oof["ensemble"][te] = (r(oof["recipe"][te]) + r(oof["comp_rf"][te]) + r(oof["finetune"][te])) / 3
        oof["ensemble_light"][te] = (r(oof["recipe"][te]) + r(oof["comp_rf"][te])) / 2
        print(f"fold {f}: " + ", ".join(f"{k} {roc_auc_score(y[te], oof[k][te]):.3f}" for k in oof) + f" (finetune epoch {ep})", flush=True)
    rng = np.random.RandomState(0)
    names = list(oof)
    B = {k: [] for k in names}
    Dv = {k: [] for k in names}
    for _ in range(a.boot):
        i = rng.randint(0, len(y), len(y))
        if len(set(y[i])) < 2:
            continue
        au = {k: roc_auc_score(y[i], oof[k][i]) for k in names}
        for k in names:
            B[k].append(au[k]); Dv[k].append(au[k] - au["recipe"])
    rows = {}
    for k in names:
        pf = [roc_auc_score(y[fold == f], oof[k][fold == f]) for f in range(5)]
        rows[k] = {"auc": float(roc_auc_score(y, oof[k])), "auc_ci": [float(np.percentile(B[k], 2.5)), float(np.percentile(B[k], 97.5))], "per_fold_auc": [float(v) for v in pf],
                   "diff_vs_recipe": {"mean": float(np.mean(Dv[k])), "ci": [float(np.percentile(Dv[k], 2.5)), float(np.percentile(Dv[k], 97.5))]},
                   "mcc_best_threshold_pooled": float(max(matthews_corrcoef(y, (oof[k] >= t).astype(int)) for t in np.unique(oof[k])))}
    res = {"seqs": seqs, "y": [int(v) for v in y], "fold": [int(v) for v in fold], "oof": {k: [float(v) for v in oof[k]] for k in oof}, "protocol": __doc__.strip(), "n": int(len(y)), "n_pos": int(y.sum()), "dropped_both_labels": nboth, "finetune_epochs": epochs, "models": rows}
    (OUT / "bitter_cv.json").write_text(json.dumps(res, indent=1))
    L = ["# Bitter: grouped 5-fold cross-validation over all bitter data", "", f"{len(y)} peptides ({int(y.sum())} bitter). Pooled out-of-fold AUC [95 % bootstrap CI], mean per-fold AUC, paired AUC difference to the production recipe.", "",
         "| model | pooled AUC [CI] | per-fold AUC (min-max) | diff vs recipe [CI] |", "|---|---|---|---|"]
    for k, r in sorted(rows.items(), key=lambda kv: -kv[1]["auc"]):
        d = r["diff_vs_recipe"]
        L.append(f"| {k} | {r['auc']:.3f} [{r['auc_ci'][0]:.3f}, {r['auc_ci'][1]:.3f}] | {min(r['per_fold_auc']):.3f}-{max(r['per_fold_auc']):.3f} | {d['mean']:+.3f} [{d['ci'][0]:+.3f}, {d['ci'][1]:+.3f}] |")
    (OUT / "bitter_cv.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
