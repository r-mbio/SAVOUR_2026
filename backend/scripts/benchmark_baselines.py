#!/usr/bin/env python
"""Benchmark the taste_v2 models against re-implemented published method families, ablate them, and check calibration.

Everything runs on EXACTLY the split used to train / evaluate taste_v2 (similarity-grouped train / val / test, seed 13, the same
background windows), so numbers are directly comparable with models/taste_v2/comparison.json.

Baselines (all retrained here on the same training rows; hyper-parameters chosen on the validation split only):
  scm            scoring-card method after iUmami-SCM / iBitter-SCM (Charoenkwan 2020): mean dipeptide log-odds propensity
                 (without the genetic-algorithm tuning of the propensity scores)
  aac_dpc_rf     amino-acid + dipeptide composition (420 features) with a random forest (the feature family of most sequence-based
                 taste predictors, e.g. the RF / stacked-ensemble predictors)
  aac_dpc_svm    the same features with an RBF SVM
  physchem_lr    the 15 physicochemical features of this platform with logistic regression
  single_feature the single best of those 15 features (direction chosen on the training data)
  esm_lr         ESM-2 650M mean embedding only
  esm_lit_lr     ESM-2 + 15 features (the taste_v2 feature set, retrained)
  taste_v2       the stored production model
Ablations of the production recipe: no background windows, no benchmark negatives (they become 'other-taste' weak negatives).
Outputs results/benchmark/{benchmark.json,benchmark.md,fig_benchmark.png,fig_calibration.png} and models/taste_v2/benchmark.json.

  python scripts/benchmark_baselines.py [--boot 1000]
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

AA = "ACDEFGHIKLMNPQRSTVWY"
DIP = [a + b for a in AA for b in AA]
DIP_IDX = {d: i for i, d in enumerate(DIP)}
OUT = BACKEND / "results" / "benchmark"


def aac_dpc(seqs):
    X = np.zeros((len(seqs), 420), dtype=np.float32)
    for i, s in enumerate(seqs):
        for c in s:
            X[i, AA.index(c)] += 1.0 / len(s)
        if len(s) > 1:
            for j in range(len(s) - 1):
                X[i, 20 + DIP_IDX[s[j:j + 2]]] += 1.0 / (len(s) - 1)
    return X


def metrics(y, p, isbg, ex):
    from sklearn.metrics import average_precision_score, roc_auc_score
    out = {}
    m = (y == 1) | isbg
    if (y == 1).sum() >= 5 and isbg.sum() >= 20:
        out["auc_bg"] = float(roc_auc_score(y[m], p[m]))
        out["ap_bg"] = float(average_precision_score(y[m], p[m]))
    m2 = (y == 1) | ex
    if ex.sum() >= 10 and (y == 1).sum() >= 10:
        out["auc_exneg"] = float(roc_auc_score(y[m2], p[m2]))
    return out


def boot(y, ps, isbg, ex, n, seed=0):
    """Paired bootstrap over test rows: CI of each method's metrics and of its difference to the reference ('taste_v2')."""
    rng = np.random.RandomState(seed)
    names = list(ps)
    vals = {k: defaultdict(list) for k in names}
    N = len(y)
    for _ in range(n):
        idx = rng.randint(0, N, N)
        yy, bb, ee = y[idx], isbg[idx], ex[idx]
        if (yy == 1).sum() < 3 or bb.sum() < 10:
            continue
        for k in names:
            for mname, v in metrics(yy, ps[k][idx], bb, ee).items():
                vals[k][mname].append(v)
    ci = {k: {m: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] for m, v in d.items() if len(v) > 20} for k, d in vals.items()}
    ref = "taste_v2"
    diff = {}
    for k in names:
        if k == ref:
            continue
        d = {}
        for m in ("auc_bg", "ap_bg", "auc_exneg"):
            a, b = vals[ref].get(m), vals[k].get(m)
            if a and b and len(a) == len(b):
                dd = np.array(a) - np.array(b)
                d[m] = {"mean": float(dd.mean()), "ci": [float(np.percentile(dd, 2.5)), float(np.percentile(dd, 97.5))],
                        "p_ref_not_better": float((dd <= 0).mean())}
        diff[k] = d
    return ci, diff


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=13)
    a = ap.parse_args()
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC
    import joblib

    known, neg, _ = T.load_master()
    labeled, part, bg = T.make_split(known, neg, a.seed)
    import csv as _csv
    saved = {r["sequence"]: r["partition"] for r in _csv.DictReader(open(BACKEND / "models" / "taste_v2" / "split.csv"))}
    assert all(saved.get(s) == part[s] for s in labeled), "split differs from the one the production model was trained with"
    rows = [(s, part[s], False) for s in labeled] + [(s, p, True) for p, ws in bg.items() for s in ws]
    metr = json.loads((BACKEND / "models" / "taste_v2" / "metrics.json").read_text())
    layers = sorted({metr["tasks"][t]["layer"] for t in T.TASKS if t in metr["tasks"]})
    seqs = [r[0] for r in rows]
    print(f"rows {len(rows)}: " + str({p: sum(1 for r in rows if r[1] == p) for p in ("train", "val", "test")}), flush=True)
    E = T.embed(seqs, metr["esm"], layers)
    LF = T.lit_features(seqs)
    AD = dict(zip(seqs, aac_dpc(seqs)))
    results = {"split": {p: sum(1 for r in rows if r[1] == p) for p in ("train", "val", "test")}, "tasks": {}}
    fits = {}

    for task in T.TASKS:
        if task not in metr["tasks"]:
            continue
        layer = metr["tasks"][task]["layer"]

        def sel(p):
            R = [r for r in rows if r[1] == p]
            S = [r[0] for r in R]
            isbg = np.array([r[2] for r in R])
            y = np.array([1 if (not r[2] and task in known.get(r[0], ())) else 0 for r in R])
            ex = np.array([(not r[2]) and (r[0] in neg[task]) for r in R])
            w = np.where((y == 1) | isbg | ex, 1.0, 0.5)
            F = {"esm": np.stack([E[layer][s] for s in S]), "lit": np.stack([LF[s] for s in S]),
                 "ad": np.stack([AD[s] for s in S])}
            F["esm_lit"] = np.concatenate([F["esm"], F["lit"]], axis=1)
            return S, F, y, isbg, ex, w

        Str, Ftr, ytr, bgtr, extr, wtr = sel("train")
        Sva, Fva, yva, bgva, exva, _ = sel("val")
        Ste, Fte, yte, bgte, exte, _ = sel("test")
        cw = (len(ytr) - ytr.sum()) / max(1, ytr.sum())
        wcw = wtr * np.where(ytr == 1, cw, 1.0)
        preds, notes = {}, {}

        def val_ap(p):
            return metrics(yva, p, bgva, exva).get("ap_bg", -1)

        def fit_lr(key, Xtr, Xva, Xte, weights=wcw, y=ytr, Cs=(0.0003, 0.001, 0.003, 0.01, 0.03, 0.1)):
            sc = StandardScaler().fit(Xtr)
            best = None
            for C in Cs:
                m = LogisticRegression(C=C, max_iter=3000).fit(sc.transform(Xtr), y, sample_weight=weights)
                ap_ = val_ap(m.predict_proba(sc.transform(Xva))[:, 1])
                if best is None or ap_ > best[0]:
                    best = (ap_, C, m)
            preds[key] = best[2].predict_proba(sc.transform(Xte))[:, 1]
            notes[key] = f"C={best[1]}"

        # production model (stored) -------------------------------------------------------------------------
        bundle = joblib.load(BACKEND / "models" / "taste_v2" / f"{task}.joblib")
        from modules.taste.chem_fusion import bundle_proba
        preds["taste_v2"] = bundle_proba(bundle, Fte["esm_lit"], Ste)
        # retrained families -----------------------------------------------------------------------------------
        fit_lr("esm_lit_lr", Ftr["esm_lit"], Fva["esm_lit"], Fte["esm_lit"])
        fit_lr("esm_lr", Ftr["esm"], Fva["esm"], Fte["esm"])
        fit_lr("physchem_lr", Ftr["lit"], Fva["lit"], Fte["lit"], Cs=(0.01, 0.1, 1.0, 10.0))
        # SCM: mean dipeptide log-odds, positives vs everything else in train (with the same weights)
        D = Ftr["ad"][:, 20:]
        wp = (D * (ytr == 1)[:, None] * wtr[:, None]).sum(0) + 0.5
        wn = (D * (ytr == 0)[:, None] * wtr[:, None]).sum(0) + 0.5
        prop = np.log(wp / wp.sum()) - np.log(wn / wn.sum())
        preds["scm"] = Fte["ad"][:, 20:] @ prop
        # AAC + DPC with RF / SVM
        rf = RandomForestClassifier(n_estimators=400, min_samples_leaf=2, class_weight="balanced_subsample", n_jobs=8, random_state=0)
        rf.fit(Ftr["ad"], ytr, sample_weight=wtr)
        preds["aac_dpc_rf"] = rf.predict_proba(Fte["ad"])[:, 1]
        scs = StandardScaler().fit(Ftr["ad"])
        bestv = None
        for C in (1.0, 10.0):
            svm = SVC(C=C, kernel="rbf", gamma="scale", class_weight="balanced").fit(scs.transform(Ftr["ad"]), ytr, sample_weight=wtr)
            v = val_ap(svm.decision_function(scs.transform(Fva["ad"])))
            if bestv is None or v > bestv[0]:
                bestv = (v, C, svm)
        preds["aac_dpc_svm"] = bestv[2].decision_function(scs.transform(Fte["ad"]))
        notes["aac_dpc_svm"] = f"C={bestv[1]}"
        # best single physicochemical feature (direction fixed on train)
        from sklearn.metrics import roc_auc_score
        best_f = None
        for j in range(Ftr["lit"].shape[1]):
            m = (ytr == 1) | bgtr
            try:
                au = roc_auc_score(ytr[m], Ftr["lit"][m, j])
            except ValueError:
                continue
            if best_f is None or abs(au - 0.5) > abs(best_f[0] - 0.5):
                best_f = (au, j)
        sgn = 1.0 if best_f[0] >= 0.5 else -1.0
        preds["single_feature"] = sgn * Fte["lit"][:, best_f[1]]
        notes["single_feature"] = f"feature #{best_f[1]} (train AUC {best_f[0]:.2f})"
        # ablations -----------------------------------------------------------------------------------------------
        keep = ~bgtr
        fit_lr("abl_no_background", Ftr["esm_lit"][keep], Fva["esm_lit"], Fte["esm_lit"],
               weights=wcw[keep], y=ytr[keep])
        w_noneg = np.where(extr, 0.5, wcw)
        fit_lr("abl_no_verified_negatives_weight", Ftr["esm_lit"], Fva["esm_lit"], Fte["esm_lit"], weights=w_noneg)

        met = {k: metrics(yte, v, bgte, exte) for k, v in preds.items()}
        ci, diff = boot(yte, preds, bgte, exte, a.boot)
        results["tasks"][task] = {"n_test_pos": int((yte == 1).sum()), "n_test_bg": int(bgte.sum()), "n_test_exneg": int(exte.sum()),
                                  "layer": layer, "metrics": met, "ci": ci, "diff_vs_taste_v2": diff, "notes": notes}
        fits[task] = (yte, preds["taste_v2"], bgte, exte)
        print(f"{task}: " + "; ".join(f"{k} AUC {met[k].get('auc_bg', float('nan')):.3f}" for k in met), f"({time.time()-t0:.0f}s)", flush=True)

    # sanity: stored model must reproduce the published comparison.json numbers
    cmp_ = json.loads((BACKEND / "models" / "taste_v2" / "comparison.json").read_text())["v2_current"]["tasks"]
    results["consistency_with_comparison_json"] = {
        t: {"here": round(results["tasks"][t]["metrics"]["taste_v2"]["auc_bg"], 3), "comparison_json": round(cmp_[t]["auc_vs_background"], 3)}
        for t in results["tasks"]}

    # calibration of the production model ------------------------------------------------------------------------
    cal = {}
    for t, (y, p, isbg, ex) in fits.items():
        for ref_name, mask in (("vs_verified_negatives", (y == 1) | ex), ("vs_random_fragments", (y == 1) | isbg)):
            if mask.sum() < 40 or (ex.sum() < 10 and ref_name == "vs_verified_negatives"):
                continue
            yy, pp = y[mask], p[mask]
            order = np.argsort(pp)
            bins = np.array_split(order, 8 if len(yy) < 600 else 10)
            pts = [(float(pp[b].mean()), float(yy[b].mean()), int(len(b))) for b in bins if len(b)]
            ece = float(sum(n * abs(mp - fr) for mp, fr, n in pts) / sum(n for _, _, n in pts))
            brier = float(np.mean((pp - yy) ** 2))
            cal[f"{t}|{ref_name}"] = {"points": pts, "ece": ece, "brier": brier, "prevalence": float(yy.mean())}
    results["calibration"] = cal
    results["built"] = time.strftime("%Y-%m-%d")
    results["note"] = ("Baselines are re-implementations of published method families retrained on the identical split, not the published "
                       "web servers. SCM is without the GA tuning of the original; differences vs the original tools may exist.")
    (OUT / "benchmark.json").write_text(json.dumps(results, indent=2))
    (BACKEND / "models" / "taste_v2" / "benchmark.json").write_text(json.dumps(results, indent=2))
    write_md(results)
    write_figs(results)
    print(f"done {time.time()-t0:.0f}s", flush=True)


LABEL = {"taste_v2": "taste_v2 (ESM-2 + features, production)", "esm_lit_lr": "ESM-2 + features (retrained LR)", "esm_lr": "ESM-2 embedding only",
         "physchem_lr": "15 physicochemical features (LR)", "single_feature": "best single physicochemical feature",
         "scm": "SCM-style dipeptide propensity", "aac_dpc_rf": "AAC+DPC random forest", "aac_dpc_svm": "AAC+DPC SVM",
         "abl_no_background": "ablation: no random-fragment negatives", "abl_no_verified_negatives_weight": "ablation: benchmark negatives down-weighted"}


def fmt(r, k, m):
    v = r["metrics"][k].get(m)
    if v is None:
        return "n/a"
    ci = r["ci"].get(k, {}).get(m)
    return f"{v:.2f} [{ci[0]:.2f}–{ci[1]:.2f}]" if ci else f"{v:.2f}"


def write_md(res):
    L = ["# Benchmark of taste_v2 against published method families (same split)", "", res["note"], "",
         f"Split rows: {res['split']}. Metrics on the held-out similarity-grouped test split; 95 % bootstrap intervals over test rows (1000 resamples).", ""]
    for t, r in res["tasks"].items():
        L += [f"## {t} (test positives {r['n_test_pos']}, random-fragment negatives {r['n_test_bg']}, benchmark negatives {r['n_test_exneg']})", "",
              "| Method | AUC vs random fragments | AP vs random fragments | AUC vs benchmark negatives | Δ AUC (taste_v2 − method) [95 % CI] |", "|---|---|---|---|---|"]
        for k in LABEL:
            if k not in r["metrics"]:
                continue
            d = r["diff_vs_taste_v2"].get(k, {}).get("auc_bg")
            dtxt = f"{d['mean']:+.3f} [{d['ci'][0]:+.3f}, {d['ci'][1]:+.3f}]" if d else "—"
            L.append(f"| {LABEL[k]} | {fmt(r, k, 'auc_bg')} | {fmt(r, k, 'ap_bg')} | {fmt(r, k, 'auc_exneg')} | {dtxt} |")
        L.append("")
    L += ["## Calibration of the production model", "", "| Task | Reference negatives | ECE | Brier | prevalence in this evaluation |", "|---|---|---|---|---|"]
    for k, v in res["calibration"].items():
        t, ref = k.split("|")
        L.append(f"| {t} | {ref.replace('_', ' ').replace('verified', 'benchmark')} | {v['ece']:.3f} | {v['brier']:.3f} | {v['prevalence']:.2f} |")
    L += ["", "Expected calibration error depends on the class mix of the evaluation set, which here is set by the sampling of negatives; the "
          "scores are ranking scores anchored to decision thresholds, not frequencies (see Section 6 of the reports)."]
    (OUT / "benchmark.md").write_text("\n".join(L))


def write_figs(res):
    from modules.reporting.discovery_report import PALETTE, _mpl
    plt = _mpl()
    tasks = list(res["tasks"])
    fig, axes = plt.subplots(1, len(tasks), figsize=(2.6 * len(tasks) + 1.2, 3.6), sharey=True)
    axes = np.atleast_1d(axes)
    order = [k for k in LABEL if k in next(iter(res["tasks"].values()))["metrics"] and not k.startswith("abl_")]
    for ax, t in zip(axes, tasks):
        r = res["tasks"][t]
        for i, k in enumerate(order[::-1]):
            v = r["metrics"][k].get("auc_bg")
            ci = r["ci"].get(k, {}).get("auc_bg")
            if v is None:
                continue
            ax.errorbar(v, i, xerr=[[v - ci[0]], [ci[1] - v]] if ci else None, fmt="o", color=PALETTE["vermillion"] if k == "taste_v2" else PALETTE["blue"], ms=4, capsize=2, lw=1)
        ax.axvline(0.5, color="#aaa", lw=0.7, ls="--")
        ax.set_title(f"{t} (n+={r['n_test_pos']})", fontsize=8.5)
        ax.set_xlim(0.4, 1.0); ax.set_xlabel("AUC vs random fragments", fontsize=7.5)
    axes[0].set_yticks(range(len(order)), [LABEL[k] for k in order[::-1]], fontsize=6.5)
    fig.tight_layout()
    fig.savefig(OUT / "fig_benchmark.png")
    plt.close(fig)
    keys = list(res["calibration"])
    if keys:
        n = len(keys)
        fig, axes = plt.subplots(1, n, figsize=(2.3 * n + 0.6, 2.6), squeeze=False)
        for ax, k in zip(axes[0], keys):
            v = res["calibration"][k]
            xs, ys, ns = zip(*v["points"])
            ax.plot([0, 1], [0, 1], color="#aaa", lw=0.7, ls="--")
            ax.plot(xs, ys, "o-", color=PALETTE["blue"], ms=3.5, lw=1)
            t, ref = k.split("|")
            ax.set_title(f"{t}\n{ref.replace('_', ' ').replace('verified', 'benchmark')}", fontsize=7)
            ax.set_xlabel("mean model score", fontsize=7); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        axes[0, 0].set_ylabel("fraction positive", fontsize=7)
        fig.tight_layout()
        fig.savefig(OUT / "fig_calibration.png")
        plt.close(fig)


if __name__ == "__main__":
    main()
