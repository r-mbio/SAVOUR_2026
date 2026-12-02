#!/usr/bin/env python
"""ESM ablations for the taste-peptide classifiers: model size, layer, pooling and classifier head.

Same rows, same similarity-grouped split (seed 13), same random-fragment negatives and the same labels as scripts/benchmark_baselines.py, so every number is directly comparable with
Table S1 of the peptide paper. Nothing is chosen on the test split: the regularisation of each head is chosen on validation average precision, and every configuration is reported, not only
the best. The test split is scored once per configuration.

  A. size x layer    : ESM-2 8M, 35M, 650M and 3B, five layers each, mean pooling + the 15 literature features, logistic regression (the production recipe)
  B. pooling         : at the production size and layer: mean, max, mean + max, BOS token, and mean + the 15 features (production)
  C. classifier head : at the production size, layer and pooling: logistic regression, RBF SVM, MLP, random forest, k-nearest neighbours
  D. features        : embedding alone vs + the 15 literature features (production size and layer)

Reference (the paired differences are taken against it): ESM-2 650M, the layer chosen for production on validation, mean pooling, + 15 features, logistic regression.

  python scripts/benchmark_esm_ablation.py [--boot 1000] [--sizes 8M,35M,650M,3B]
Outputs results/benchmark/esm_ablation.json and esm_ablation.md.
"""
import argparse
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()
from scripts import train_taste_v2 as T  # noqa: E402
from scripts.benchmark_baselines import metrics  # noqa: E402

OUT = BACKEND / "results" / "benchmark"
SIZES = {"8M": ("esm2_t6_8M_UR50D", 6, [2, 3, 4, 5, 6]), "35M": ("esm2_t12_35M_UR50D", 12, [4, 6, 8, 10, 12]),
         "650M": ("esm2_t33_650M_UR50D", 33, [8, 16, 22, 28, 33]), "3B": ("esm2_t36_3B_UR50D", 36, [9, 18, 24, 30, 36])}
POOLS = ("mean", "max", "bos")


def embed_all(seqs, name, layers, batch):
    """{layer: {pool: array (n_unique, d) float16}}, rows in the order of `uniq`."""
    import esm as esm_lib
    import torch
    model, alphabet = getattr(esm_lib.pretrained, name)()
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model.eval().to(dev)
    if dev.type == "cuda":
        model.half()
    conv = alphabet.get_batch_converter()
    uniq = sorted(set(seqs), key=len)
    out = {l: {p: [] for p in POOLS} for l in layers}
    with torch.no_grad():
        for b in range(0, len(uniq), batch):
            chunk = uniq[b:b + batch]
            _, _, toks = conv([(str(i), s) for i, s in enumerate(chunk)])
            reps = model(toks.to(dev), repr_layers=list(layers))["representations"]
            for l in layers:
                r = reps[l].float()
                for k, s in enumerate(chunk):
                    res = r[k, 1:1 + len(s)]
                    out[l]["mean"].append(res.mean(0).cpu().numpy()); out[l]["max"].append(res.max(0).values.cpu().numpy()); out[l]["bos"].append(r[k, 0].cpu().numpy())
    del model
    import gc
    gc.collect()
    torch.cuda.empty_cache()
    idx = {s: i for i, s in enumerate(uniq)}
    return idx, {l: {p: np.stack(v).astype(np.float16) for p, v in d.items()} for l, d in out.items()}


def boot_auc(y, p, isbg, ref=None, n=1000, seed=0):
    """95 % bootstrap interval of the AUC against random fragments, and of the paired difference (ref - p) if a reference score is given."""
    from sklearn.metrics import roc_auc_score
    rng = np.random.RandomState(seed)
    m = (y == 1) | isbg
    yy, pp = y[m], p[m]
    rr = ref[m] if ref is not None else None
    a, d = [], []
    N = len(yy)
    for _ in range(n):
        i = rng.randint(0, N, N)
        if yy[i].sum() < 3 or (1 - yy[i]).sum() < 10:
            continue
        a.append(roc_auc_score(yy[i], pp[i]))
        if rr is not None:
            d.append(roc_auc_score(yy[i], rr[i]) - a[-1])
    ci = [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))]
    dd = None if rr is None else {"mean": float(np.mean(d)), "ci": [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))]}
    return ci, dd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=13)
    ap.add_argument("--sizes", default="8M,35M,650M,3B")
    a = ap.parse_args()
    t0 = time.time()
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.neighbors import KNeighborsClassifier
    from sklearn.neural_network import MLPClassifier
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    known, neg, _ = T.load_master()
    labeled, part, bg = T.make_split(known, neg, a.seed)
    rows = [(s, part[s], False) for s in labeled] + [(s, p, True) for p, ws in bg.items() for s in ws]
    seqs = [r[0] for r in rows]
    metr = json.loads((BACKEND / "models" / "taste_v2" / "metrics.json").read_text())
    prod_layer = {t: metr["tasks"][t]["layer"] for t in T.TASKS if t in metr["tasks"]}
    print(f"rows {len(rows)} (unique {len(set(seqs))}); production layers {prod_layer}", flush=True)
    LF = T.lit_features(seqs)
    sizes = [s for s in a.sizes.split(",") if s in SIZES]
    E = {}
    for sz in sizes:
        name, nl, layers = SIZES[sz]
        if sz == "650M":
            layers = sorted(set(layers) | set(prod_layer.values()))
        print(f"embedding with {name}, layers {layers} ({time.time() - t0:.0f}s)", flush=True)
        E[sz] = (embed_all(seqs, name, layers, 32 if sz == "3B" else 64), layers)
        print(f"  done ({time.time() - t0:.0f}s)", flush=True)

    def feats(sz, layer, pool, with_lit, S):
        idx, arrs = E[sz][0]
        parts = []
        for pl in (("mean", "max") if pool == "mean+max" else (pool,)):
            parts.append(arrs[layer][pl][[idx[s] for s in S]].astype(np.float32))
        if with_lit:
            parts.append(np.stack([LF[s] for s in S]))
        return np.concatenate(parts, axis=1)

    results = {"split": {p: sum(1 for r in rows if r[1] == p) for p in ("train", "val", "test")}, "protocol": __doc__.split("Reference")[0].strip(), "tasks": {}}
    for task in T.TASKS:
        if task not in prod_layer:
            continue

        def sel(p):
            R = [r for r in rows if r[1] == p]
            S = [r[0] for r in R]
            isbg = np.array([r[2] for r in R])
            y = np.array([1 if (not r[2] and task in known.get(r[0], ())) else 0 for r in R])
            ex = np.array([(not r[2]) and (r[0] in neg[task]) for r in R])
            w = np.where((y == 1) | isbg | ex, 1.0, 0.5)
            return S, y, isbg, ex, w
        Str, ytr, bgtr, extr, wtr = sel("train")
        Sva, yva, bgva, exva, _ = sel("val")
        Ste, yte, bgte, exte, _ = sel("test")
        cw = (len(ytr) - ytr.sum()) / max(1, ytr.sum())
        wcw = wtr * np.where(ytr == 1, cw, 1.0)

        def val_ap(p):
            return metrics(yva, p, bgva, exva).get("ap_bg", -1)

        def run(sz, layer, pool, with_lit, head):
            Xtr, Xva, Xte = (feats(sz, layer, pool, with_lit, S) for S in (Str, Sva, Ste))
            sc = StandardScaler().fit(Xtr); Ztr, Zva, Zte = sc.transform(Xtr), sc.transform(Xva), sc.transform(Xte)
            note = ""
            if head == "logreg":
                best = None
                for C in (0.0003, 0.001, 0.003, 0.01, 0.03, 0.1):
                    m = LogisticRegression(C=C, max_iter=3000).fit(Ztr, ytr, sample_weight=wcw)
                    v = val_ap(m.predict_proba(Zva)[:, 1])
                    if best is None or v > best[0]:
                        best = (v, C, m)
                pv, pt, note = best[2].predict_proba(Zva)[:, 1], best[2].predict_proba(Zte)[:, 1], f"C={best[1]}"
            elif head == "svm_rbf":
                best = None
                for C in (0.3, 1.0, 3.0):
                    m = SVC(C=C, kernel="rbf", gamma="scale", class_weight="balanced").fit(Ztr, ytr, sample_weight=wtr)
                    v = val_ap(m.decision_function(Zva))
                    if best is None or v > best[0]:
                        best = (v, C, m)
                pv, pt, note = best[2].decision_function(Zva), best[2].decision_function(Zte), f"C={best[1]}"
            elif head == "mlp":
                rep = np.where(ytr == 1, int(round(cw)), 1)                       # replicate positives (sklearn's MLP takes no sample weights)
                ii = np.repeat(np.arange(len(ytr)), rep)
                best = None
                for alpha in (1e-2, 1e-1, 1.0):
                    m = MLPClassifier(hidden_layer_sizes=(256,), alpha=alpha, early_stopping=True, validation_fraction=0.1, max_iter=200, random_state=0).fit(Ztr[ii], ytr[ii])
                    v = val_ap(m.predict_proba(Zva)[:, 1])
                    if best is None or v > best[0]:
                        best = (v, alpha, m)
                pv, pt, note = best[2].predict_proba(Zva)[:, 1], best[2].predict_proba(Zte)[:, 1], f"alpha={best[1]}"
            elif head == "random_forest":
                m = RandomForestClassifier(n_estimators=400, min_samples_leaf=2, class_weight="balanced_subsample", n_jobs=8, random_state=0).fit(Xtr, ytr, sample_weight=wtr)
                pv, pt = m.predict_proba(Xva)[:, 1], m.predict_proba(Xte)[:, 1]
            elif head == "knn":
                m = KNeighborsClassifier(n_neighbors=15, metric="cosine", weights="distance").fit(Xtr, ytr)
                pv, pt = m.predict_proba(Xva)[:, 1], m.predict_proba(Xte)[:, 1]
            else:
                raise ValueError(head)
            return pv, pt, note

        res, preds = [], {}

        def add(group, label, sz, layer, pool, with_lit, head):
            pv, pt, note = run(sz, layer, pool, with_lit, head)
            mt, mv = metrics(yte, pt, bgte, exte), metrics(yva, pv, bgva, exva)
            res.append({"group": group, "label": label, "size": sz, "layer": layer, "pool": pool, "features": with_lit, "head": head, "note": note, "val": mv, "test": mt})
            preds[len(res) - 1] = pt
            print(f"  {task} {group}: {label}: val AUC {mv.get('auc_bg', float('nan')):.3f} test AUC {mt.get('auc_bg', float('nan')):.3f} ({time.time() - t0:.0f}s)", flush=True)
        L0 = prod_layer[task]
        if "650M" in E:
            add("reference", "ESM-2 650M, production layer, mean, +15 features, LR", "650M", L0, "mean", True, "logreg")
        for sz in sizes:                                                           # A. size x layer
            for layer in E[sz][1]:
                add("A size x layer", f"ESM-2 {sz}, layer {layer}", sz, layer, "mean", True, "logreg")
        if "650M" in E:
            for pool in ("mean", "max", "mean+max", "bos"):                       # B. pooling
                add("B pooling", f"pooling: {pool}", "650M", L0, pool, True, "logreg")
            add("B pooling", "pooling: mean, no literature features", "650M", L0, "mean", False, "logreg")   # D. features
            for head in ("svm_rbf", "mlp", "random_forest", "knn"):                # C. head
                add("C head", f"head: {head}", "650M", L0, "mean", True, head)
        ref_i = 0 if "650M" in E else None
        for i, r in enumerate(res):
            ci, dd = boot_auc(yte, preds[i], bgte, preds[ref_i] if ref_i is not None else None, a.boot)
            r["test"]["auc_bg_ci"] = ci
            if dd is not None and i != ref_i:
                r["diff_ref_minus_this"] = dd
        results["tasks"][task] = {"layer_production": L0, "n_test_pos": int((yte == 1).sum()), "n_test_bg": int(bgte.sum()), "configs": res}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "esm_ablation.json").write_text(json.dumps(results, indent=1))
    lines = ["# ESM ablations (size, layer, pooling, head)", "", "Same split and negatives as Table S1. AUC against random fragments on the held-out test split (95 % bootstrap interval); the difference is the reference minus the configuration (an interval that excludes zero means the configuration is worse than the reference).", ""]
    for task, d in results["tasks"].items():
        lines += [f"## {task} (production layer {d['layer_production']}, test positives {d['n_test_pos']})", "", "| Group | Configuration | Validation AUC | Test AUC [95 % CI] | Reference minus this [95 % CI] |", "|---|---|---|---|---|"]
        for r in d["configs"]:
            df = r.get("diff_ref_minus_this")
            lines.append(f"| {r['group']} | {r['label']} | {r['val'].get('auc_bg', float('nan')):.3f} | {r['test'].get('auc_bg', float('nan')):.3f} [{r['test']['auc_bg_ci'][0]:.3f}–{r['test']['auc_bg_ci'][1]:.3f}] | "
                         + (f"{df['mean']:+.3f} [{df['ci'][0]:+.3f}, {df['ci'][1]:+.3f}]" if df else "—") + " |")
        lines.append("")
    (OUT / "esm_ablation.md").write_text("\n".join(lines))
    print(f"done {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
