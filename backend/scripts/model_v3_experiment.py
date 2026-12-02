#!/usr/bin/env python
"""Can a better model reach higher accuracy? A bounded, separate experiment ("v3"); it changes nothing that is frozen.

Candidates (all selected / thresholded on training data only, the test sets read once):
  esm2_lit   ESM-2 650M mean embedding + 15 features, logistic regression      (the production recipe)
  esm1v      ESM-1v 650M embedding, logistic regression
  prott5     ProtT5-XL embedding, logistic regression
  concat     all embeddings + features concatenated, logistic regression
  rf / svm   amino-acid + dipeptide composition with random forest / SVM
  scm        dipeptide propensity (scoring-card style)
  stack      logistic meta-model over the out-of-fold scores of the base learners above

Part A  official iUmami-SCM / iBitter-SCM splits   -> accuracy, MCC, AUC (what the published predictors report)
Part B  our similarity-grouped split (4 tasks)      -> test AUC / AP against random fragments and benchmark negatives

  python scripts/model_v3_experiment.py [--boot 1000]
Writes results/benchmark/v3_experiment.{json,md}.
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
import torch  # noqa: E402
from scripts import train_taste_v2 as T  # noqa: E402
from scripts.benchmark_baselines import aac_dpc, metrics as grouped_metrics  # noqa: E402
from scripts.benchmark_official import FILES, best_threshold, cls_metrics, read  # noqa: E402

OUT = BACKEND / "results" / "benchmark"
CACHE = OUT / "cache"


def embed_prott5(seqs, batch=64):
    from transformers import T5EncoderModel, T5Tokenizer
    tok = T5Tokenizer.from_pretrained("Rostlab/prot_t5_xl_half_uniref50-enc", do_lower_case=False)
    m = T5EncoderModel.from_pretrained("Rostlab/prot_t5_xl_half_uniref50-enc", torch_dtype=torch.float16).cuda().eval()
    out = {}
    order = sorted(seqs, key=len)
    for i in range(0, len(order), batch):
        chunk = order[i:i + batch]
        b = tok([" ".join(s) for s in chunk], return_tensors="pt", padding=True).to("cuda")
        with torch.no_grad():
            h = m(**b).last_hidden_state.float()
        for k, s in enumerate(chunk):
            out[s] = h[k, :len(s)].mean(0).cpu().numpy()
    del m
    torch.cuda.empty_cache()
    return out


def get_embeddings(seqs):
    seqs = sorted(set(seqs))
    f = CACHE / "emb_v3.npz"
    if f.exists():
        z = np.load(f, allow_pickle=True)
        if list(z["seqs"]) == seqs:
            return {k: dict(zip(seqs, z[k])) for k in ("esm2_16", "esm2_22", "esm2_33", "esm1v", "prott5")}
    CACHE.mkdir(parents=True, exist_ok=True)
    e2 = T.embed(seqs, "esm2_t33_650M_UR50D", [16, 22, 33])
    import esm as esm_lib
    model, alphabet = esm_lib.pretrained.esm1v_t33_650M_UR90S_1()
    model.eval().cuda()          # float32: ESM-1v has LayerNorms that break under .half()
    conv = alphabet.get_batch_converter()
    e1 = {}
    order = sorted(seqs, key=len)
    with torch.no_grad():
        for i in range(0, len(order), 64):
            chunk = order[i:i + 64]
            _, _, toks = conv([(str(j), s) for j, s in enumerate(chunk)])
            r = model(toks.cuda(), repr_layers=[33])["representations"][33].float()
            for k, s in enumerate(chunk):
                e1[s] = r[k, 1:1 + len(s)].mean(0).cpu().numpy()
    del model
    torch.cuda.empty_cache()
    pt = embed_prott5(seqs)
    emb = {"esm2_16": e2[16], "esm2_22": e2[22], "esm2_33": e2[33], "esm1v": e1, "prott5": pt}
    np.savez_compressed(f, seqs=np.array(seqs, dtype=object), **{k: np.stack([v[s] for s in seqs]) for k, v in emb.items()})
    return emb


def blocks(S, E, LF, AD, layer):
    esm2 = np.stack([E[f"esm2_{layer}"][s] for s in S])
    lit = np.stack([LF[s] for s in S])
    B = {"esm2_lit": np.concatenate([esm2, lit], 1), "esm1v": np.stack([E["esm1v"][s] for s in S]), "prott5": np.stack([E["prott5"][s] for s in S]),
         "ad": np.stack([AD[s] for s in S])}
    B["concat"] = np.concatenate([esm2, B["esm1v"], B["prott5"], lit], 1)
    return B


def scm_fit_predict(Dtr, ytr, wtr, Dte):
    wp = (Dtr * ((ytr == 1) * wtr)[:, None]).sum(0) + 0.5
    wn = (Dtr * ((ytr == 0) * wtr)[:, None]).sum(0) + 0.5
    prop = np.log(wp / wp.sum()) - np.log(wn / wn.sum())
    return Dte @ prop


def fit_score(kind, Xtr, ytr, wtr, Xte, C=None):
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC
    if kind == "lr":
        m = make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=4000)).fit(Xtr, ytr, logisticregression__sample_weight=wtr)
        return m.decision_function(Xte)
    if kind == "rf":
        m = RandomForestClassifier(n_estimators=400, class_weight="balanced_subsample", n_jobs=8, random_state=0).fit(Xtr, ytr, sample_weight=wtr)
        return m.predict_proba(Xte)[:, 1]
    if kind == "svm":
        m = make_pipeline(StandardScaler(), SVC(C=1.0, gamma="scale", class_weight="balanced")).fit(Xtr, ytr, svc__sample_weight=wtr)
        return m.decision_function(Xte)
    raise ValueError(kind)


LEARNERS = [("esm2_lit", "esm2_lit", "lr"), ("esm1v", "esm1v", "lr"), ("prott5", "prott5", "lr"), ("concat", "concat", "lr"),
            ("rf", "ad", "rf"), ("svm", "ad", "svm"), ("scm", "ad", "scm")]


def run_pipeline(Btr, ytr, wtr, Bte, folds, yva_fn=None):
    """Out-of-fold scores on train for every learner (C of logistic learners chosen by OOF AUC), test scores from the full-train fit, and the stack."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    oof, te, notes = {}, {}, {}
    for name, blk, kind in LEARNERS:
        X, Xt = Btr[blk], Bte[blk]
        if kind == "scm":
            o = np.zeros(len(ytr))
            for tr, va in folds:
                o[va] = scm_fit_predict(X[tr][:, 20:], ytr[tr], wtr[tr], X[va][:, 20:])
            oof[name] = o
            te[name] = scm_fit_predict(X[:, 20:], ytr, wtr, Xt[:, 20:])
            continue
        grid = (0.0003, 0.001, 0.003, 0.01) if kind == "lr" else (None,)
        best = None
        for C in grid:
            o = np.zeros(len(ytr))
            for tr, va in folds:
                o[va] = fit_score(kind, X[tr], ytr[tr], wtr[tr], X[va], C)
            au = roc_auc_score(ytr, o)
            if best is None or au > best[0]:
                best = (au, C, o)
        oof[name] = best[2]
        te[name] = fit_score(kind, X, ytr, wtr, Xt, best[1])
        notes[name] = f"C={best[1]} oof-AUC {best[0]:.3f}"
    names = [n for n, _, _ in LEARNERS]
    Z = np.stack([(oof[n] - oof[n].mean()) / (oof[n].std() + 1e-9) for n in names], 1)
    Zt = np.stack([(te[n] - oof[n].mean()) / (oof[n].std() + 1e-9) for n in names], 1)
    meta = LogisticRegression(C=0.3, max_iter=2000).fit(Z, ytr, sample_weight=wtr)
    oof["stack"] = np.zeros(len(ytr))
    for tr, va in folds:                                         # nested: the stack's own OOF score for threshold selection
        mm = LogisticRegression(C=0.3, max_iter=2000).fit(Z[tr], ytr[tr], sample_weight=wtr[tr])
        oof["stack"][va] = mm.decision_function(Z[va])
    te["stack"] = meta.decision_function(Zt)
    notes["stack"] = "meta weights " + ", ".join(f"{n} {w:+.2f}" for n, w in zip(names, meta.coef_[0]))
    return oof, te, notes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    a = ap.parse_args()
    from sklearn.model_selection import GroupKFold, StratifiedKFold
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    known, neg, _ = T.load_master()
    labeled, part, bg = T.make_split(known, neg, 13)
    split_rows = [(s, part[s], False) for s in labeled] + [(s, p, True) for p, ws in bg.items() for s in ws]
    official = {}
    for task, (trp, trn, tep, ten) in FILES.items():
        official[task] = {"train": (read(trp), read(trn)), "test": (read(tep), read(ten))}
    allseq = {r[0] for r in split_rows} | {s for d in official.values() for part_ in d.values() for lst in part_ for s in lst}
    E = get_embeddings(allseq)
    seqs = sorted(allseq)
    LF = T.lit_features(seqs)
    AD = dict(zip(seqs, aac_dpc(seqs)))
    print(f"embeddings ready {time.time()-t0:.0f}s", flush=True)
    res = {"built": time.strftime("%Y-%m-%d"), "official": {}, "grouped": {}}

    # ---- Part A: official splits -------------------------------------------------------------------------------
    for task, d in official.items():
        (trp, trn), (tep, ten) = d["train"], d["test"]
        S_tr, S_te = trp + trn, tep + ten
        ytr = np.array([1] * len(trp) + [0] * len(trn))
        yte = np.array([1] * len(tep) + [0] * len(ten))
        layer = 33 if task == "umami" else 22
        Btr, Bte = blocks(S_tr, E, LF, AD, layer), blocks(S_te, E, LF, AD, layer)
        folds = list(StratifiedKFold(5, shuffle=True, random_state=0).split(np.zeros(len(ytr)), ytr))
        oof, te, notes = run_pipeline(Btr, ytr, np.ones(len(ytr)), Bte, folds)
        rng = np.random.RandomState(0)
        rows = {}
        thr = {n: best_threshold(ytr, oof[n]) for n in te}
        for n in te:
            rows[n] = {**cls_metrics(yte, te[n], thr[n]), "note": notes.get(n, "")}
        boots = {n: [] for n in te}
        for _ in range(a.boot):
            idx = rng.randint(0, len(yte), len(yte))
            if len(set(yte[idx])) < 2:
                continue
            for n in te:
                boots[n].append(cls_metrics(yte[idx], te[n][idx], thr[n]))
        for n in te:
            rows[n]["ci"] = {k: [float(np.percentile([b[k] for b in boots[n]], 2.5)), float(np.percentile([b[k] for b in boots[n]], 97.5))] for k in ("acc", "mcc", "auc")}
        res["official"][task] = rows
        print(task, {n: (round(r["acc"], 3), round(r["mcc"], 3)) for n, r in rows.items()}, f"{time.time()-t0:.0f}s", flush=True)

    # ---- Part B: grouped split, four tasks ------------------------------------------------------------------------
    for task in T.TASKS:
        R = {p: [r for r in split_rows if r[1] == p] for p in ("train", "val", "test")}
        def lab(p):
            S = [r[0] for r in R[p]]
            isbg = np.array([r[2] for r in R[p]])
            y = np.array([1 if (not r[2] and task in known.get(r[0], ())) else 0 for r in R[p]])
            ex = np.array([(not r[2]) and (r[0] in neg[task]) for r in R[p]])
            return S, y, isbg, ex
        Str, ytr, bgtr, extr = lab("train")
        Ste, yte, bgte, exte = lab("test")
        if ytr.sum() < 30:
            continue
        w = np.where((ytr == 1) | bgtr | extr, 1.0, 0.5)
        cw = (len(ytr) - ytr.sum()) / max(1, ytr.sum())
        wtr = w * np.where(ytr == 1, cw, 1.0)
        layer = {"kokumi": 16, "umami": 33, "bitter": 22, "sweet": 22}[task]
        Btr, Bte = blocks(Str, E, LF, AD, layer), blocks(Ste, E, LF, AD, layer)
        grp = T.group_ids(Str)
        gid = {g: i for i, g in enumerate(sorted(set(grp.values())))}
        folds = list(GroupKFold(5).split(np.zeros(len(ytr)), ytr, np.array([gid[grp[s]] for s in Str])))
        oof, te, notes = run_pipeline(Btr, ytr, wtr, Bte, folds)
        res["grouped"][task] = {"n_test_pos": int(yte.sum()), "metrics": {n: grouped_metrics(yte, te[n], bgte, exte) for n in te}, "notes": notes}
        print(task, {n: round(m.get("auc_bg", float("nan")), 3) for n, m in res["grouped"][task]["metrics"].items()}, f"{time.time()-t0:.0f}s", flush=True)

    (OUT / "v3_experiment.json").write_text(json.dumps(res, indent=2))
    L = ["# v3 experiment: protein language-model ensemble (separate from the frozen models)", "",
         "## A. Official iUmami-SCM / iBitter-SCM splits (test read once; thresholds from out-of-fold training scores)", ""]
    for task, rows in res["official"].items():
        L += [f"**{task}**", "", "| Method | ACC [95 % CI] | MCC [95 % CI] | AUC | Sn | Sp |", "|---|---|---|---|---|---|"]
        for n, r in sorted(rows.items(), key=lambda kv: -kv[1]["mcc"]):
            c = r["ci"]
            L.append(f"| {n} | {r['acc']:.3f} [{c['acc'][0]:.2f}–{c['acc'][1]:.2f}] | {r['mcc']:.3f} [{c['mcc'][0]:.2f}–{c['mcc'][1]:.2f}] | {r['auc']:.3f} | {r['sn']:.2f} | {r['sp']:.2f} |")
        L.append("")
    L += ["## B. Similarity-grouped split: test AUC vs random fragments (and vs benchmark negatives)", "", "| Task | " + " | ".join(n for n, _, _ in LEARNERS) + " | stack |", "|---|" + "---|" * (len(LEARNERS) + 1)]
    for task, r in res["grouped"].items():
        cells = []
        for n in [n for n, _, _ in LEARNERS] + ["stack"]:
            m = r["metrics"][n]
            cells.append(f"{m.get('auc_bg', float('nan')):.3f}" + (f" ({m['auc_exneg']:.2f})" if "auc_exneg" in m else ""))
        L.append(f"| {task} (n+={r['n_test_pos']}) | " + " | ".join(cells) + " |")
    (OUT / "v3_experiment.md").write_text("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
