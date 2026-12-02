#!/usr/bin/env python
"""Does a SMILES (molecular-graph) representation of the peptide add predictive information beyond sequence + ESM-2?

For peptides made of the 20 standard residues the SMILES is a deterministic function of the sequence (RDKit), so any gain can only come from a different
inductive bias (substructure counts, whole-molecule descriptors, a chemical language model), not from new information. Tested here on the SAME similarity-grouped split
as the production model, with the SAME validation-selected regularisation and paired bootstrap, and repeated on 4 other random splits for robustness.

Feature sets (all computed from the SMILES): Morgan count fingerprint (radius 2, 2048), RDKit 2-D descriptors, MACCS keys, optional ChemBERTa embedding
(safetensors weights only; skipped if unavailable).

  python scripts/smiles_experiment.py [--boot 1000] [--seeds 1,2,3,4] [--no-lm]
Writes results/benchmark/smiles_experiment.{json,md}.
"""
import argparse
import csv
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()
from scripts import train_taste_v2 as T  # noqa: E402
from scripts.benchmark_baselines import boot, metrics  # noqa: E402

warnings.filterwarnings("ignore")
OUT = BACKEND / "results" / "benchmark"
TASKS = ("kokumi", "umami", "bitter", "sweet")


def smiles_of(seq):
    from rdkit import Chem
    m = Chem.MolFromSequence(seq)
    return Chem.MolToSmiles(m) if m is not None else None


def chem_features(seqs):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import MACCSkeys, rdFingerprintGenerator
    from rdkit.Chem.Descriptors import descList
    RDLogger.DisableLog("rdApp.*")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fp, ds, mc, smi = {}, {}, {}, {}
    for s in seqs:
        m = Chem.MolFromSequence(s)
        smi[s] = Chem.MolToSmiles(m)
        fp[s] = np.log1p(gen.GetCountFingerprintAsNumPy(m).astype(np.float32))
        v = []
        for _, f in descList:
            try:
                v.append(float(f(m)))
            except Exception:
                v.append(0.0)
        ds[s] = np.clip(np.nan_to_num(np.array(v, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0), -1e5, 1e5).astype(np.float32)
        mc[s] = np.array(list(MACCSkeys.GenMACCSKeys(m)), dtype=np.float32)
    return fp, ds, mc, smi


def chemberta(smiles, model="DeepChem/ChemBERTa-77M-MLM"):
    import torch
    from transformers import AutoModel, AutoTokenizer
    tok = AutoTokenizer.from_pretrained(model)
    mdl = AutoModel.from_pretrained(model, use_safetensors=True).eval()
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    mdl.to(dev)
    out = {}
    uniq = sorted(set(smiles.values()))
    for i in range(0, len(uniq), 64):
        b = uniq[i:i + 64]
        enc = tok(b, return_tensors="pt", padding=True, truncation=True, max_length=512).to(dev)
        with torch.no_grad():
            h = mdl(**enc).last_hidden_state
        m = enc["attention_mask"].unsqueeze(-1)
        e = ((h * m).sum(1) / m.sum(1)).cpu().numpy()
        for s, v in zip(b, e):
            out[s] = v
    return {q: out[sm] for q, sm in smiles.items()}


def run_split(seed, known, neg, metr, boot_n, use_lm, production=False):
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    labeled, part, bg = T.make_split(known, neg, seed)
    rows = [(s, part[s], False) for s in labeled] + [(s, p, True) for p, ws in bg.items() for s in ws]
    seqs = sorted({r[0] for r in rows})
    layers = sorted({metr["tasks"][t]["layer"] for t in TASKS if t in metr["tasks"]})
    E = T.embed(seqs, metr["esm"], layers)
    LF = T.lit_features(seqs)
    fp, ds, mc, smi = chem_features(seqs)
    LM = chemberta(smi) if use_lm else None
    res = {}
    for task in TASKS:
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
            esm_lit = np.stack([np.concatenate([E[layer][s], LF[s]]) for s in S])
            F = {"esm_lit": esm_lit, "morgan": np.stack([fp[s] for s in S]), "desc": np.stack([ds[s] for s in S]), "maccs": np.stack([mc[s] for s in S])}
            F["chem"] = np.concatenate([F["morgan"], F["desc"], F["maccs"]], axis=1)
            F["esm_lit_chem"] = np.concatenate([esm_lit, F["desc"], F["maccs"]], axis=1)
            if LM is not None:
                F["chemberta"] = np.stack([LM[s] for s in S])
            return S, F, y, isbg, ex, w
        Str, Ftr, ytr, bgtr, extr, wtr = sel("train")
        Sva, Fva, yva, bgva, exva, _ = sel("val")
        Ste, Fte, yte, bgte, exte, _ = sel("test")
        cw = (len(ytr) - ytr.sum()) / max(1, ytr.sum())
        wcw = wtr * np.where(ytr == 1, cw, 1.0)
        preds, notes = {}, {}

        def val_ap(p):
            return metrics(yva, p, bgva, exva).get("ap_bg", -1)

        def fit_lr(key, Cs=(0.0003, 0.001, 0.003, 0.01, 0.03, 0.1)):
            sc = StandardScaler().fit(Ftr[key])
            best = None
            for C in Cs:
                m = LogisticRegression(C=C, max_iter=3000).fit(sc.transform(Ftr[key]), ytr, sample_weight=wcw)
                v = val_ap(m.predict_proba(sc.transform(Fva[key]))[:, 1])
                if best is None or v > best[0]:
                    best = (v, C, m)
            preds[key + "_lr"] = best[2].predict_proba(sc.transform(Fte[key]))[:, 1]
            preds["_val_" + key + "_lr"] = best[2].predict_proba(sc.transform(Fva[key]))[:, 1]
            notes[key + "_lr"] = f"C={best[1]}"

        def fit_rf(key):
            rf = RandomForestClassifier(n_estimators=400, min_samples_leaf=2, class_weight="balanced_subsample", n_jobs=8, random_state=0)
            rf.fit(Ftr[key], ytr, sample_weight=wtr)
            preds[key + "_rf"] = rf.predict_proba(Fte[key])[:, 1]
            preds["_val_" + key + "_rf"] = rf.predict_proba(Fva[key])[:, 1]

        for k in ("esm_lit", "morgan", "desc", "maccs", "chem", "esm_lit_chem") + (("chemberta",) if LM is not None else ()):
            fit_lr(k)
        for k in ("morgan", "chem"):
            fit_rf(k)
        # late fusion: rank-average of the sequence model with the chemistry model that is best on VALIDATION (never on test)
        chem_keys = [k for k in preds if not k.startswith("_val_") and k != "esm_lit_lr" and k != "esm_lit_chem_lr"]
        bestc = max(chem_keys, key=lambda k: val_ap(preds["_val_" + k]))

        def rk(x, ref):
            return np.searchsorted(np.sort(ref), x) / len(ref)
        for w_ in (0.5,):
            preds["fusion"] = w_ * rk(preds["esm_lit_lr"], preds["_val_esm_lit_lr"]) + (1 - w_) * rk(preds[bestc], preds["_val_" + bestc])
        notes["fusion"] = f"chemistry member chosen on validation: {bestc}"
        public = {k: v for k, v in preds.items() if not k.startswith("_val_")}
        if production:
            import joblib
            b = joblib.load(BACKEND / "models" / "taste_v2" / f"{task}.joblib")
            from modules.taste.chem_fusion import bundle_proba
            public = {"taste_v2": bundle_proba(b, Fte["esm_lit"], Ste), **public}
            ref = "taste_v2"
        else:
            public = {"taste_v2": public["esm_lit_lr"], **public}      # sequence reference for the robustness splits
            ref = "taste_v2"
        ci, diff = boot(yte, public, bgte, exte, boot_n)
        res[task] = {"n_pos": int(yte.sum()), "n_bg": int(bgte.sum()), "n_exneg": int(exte.sum()), "notes": notes,
                     "point": {k: metrics(yte, v, bgte, exte) for k, v in public.items()}, "ci": ci, "diff_vs_reference": diff}
        print(seed, task, {k: round(v.get("auc_bg", float("nan")), 3) for k, v in res[task]["point"].items()}, flush=True)
    return res, {"n_seqs": len(seqs), "example_smiles": {s: smi[s] for s in seqs[:3]}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seeds", default="1,2,3,4")
    ap.add_argument("--no-lm", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    known, neg, _ = T.load_master()
    metr = json.loads((BACKEND / "models" / "taste_v2" / "metrics.json").read_text())
    metr["esm"] = metr.get("esm") or json.loads((BACKEND / "models" / "taste_v2" / "manifest.json").read_text())["esm_model"]
    use_lm = not a.no_lm
    if use_lm:
        try:
            import transformers  # noqa: F401
            from transformers import AutoTokenizer
            AutoTokenizer.from_pretrained("DeepChem/ChemBERTa-77M-MLM")
        except Exception as e:
            print("ChemBERTa unavailable, skipped:", repr(e)[:200])
            use_lm = False
    main_res, info = run_split(13, known, neg, metr, a.boot, use_lm, production=True)
    robust = {}
    for sd in [int(x) for x in a.seeds.split(",") if x]:
        robust[sd], _ = run_split(sd, known, neg, metr, 200, use_lm)
    out = {"main_split_seed": 13, "chemberta_used": use_lm, "example_smiles": info["example_smiles"], "main": main_res, "robustness": robust,
           "seconds": round(time.time() - t0)}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "smiles_experiment.json").write_text(json.dumps(out, indent=1))
    write_md(out)
    print("done", out["seconds"], "s")


def _norm(o):
    """older JSON files named the fusion model after its validation-selected chemistry member"""
    def fix(d):
        for k in [k for k in d if k.startswith("fusion_seq+")]:
            d["fusion"] = d.pop(k)
    for r in list(o["main"].values()) + [t for s in o["robustness"].values() for t in s.values()]:
        for sec in ("point", "ci", "diff_vs_reference"):
            fix(r[sec])
    return o


def write_md(o):
    o = _norm(o)
    f = lambda v: "n/a" if v is None else f"{v:.3f}"
    L = ["# Does a SMILES representation add accuracy?", "",
         "Peptides of the 20 standard residues have a SMILES that is a deterministic function of the sequence, so a gain can only come from a different inductive bias. "
         "Same similarity-grouped split as the production model (seed 13), regularisation chosen on validation, paired bootstrap on test rows. "
         f"ChemBERTa embedding used: {o['chemberta_used']}.", "",
         "Example SMILES: " + "; ".join(f"`{s}` → `{v}`" for s, v in o["example_smiles"].items()), ""]
    for t, r in o["main"].items():
        L += [f"## {t} (test positives {r['n_pos']}, random-fragment negatives {r['n_bg']}, benchmark negatives {r['n_exneg']})", "",
              "| Method | AUC vs random fragments [95 % CI] | AP | AUC vs benchmark negatives | Δ AUC taste_v2 − method [95 % CI] |", "|---|---|---|---|---|"]
        for k, p in r["point"].items():
            ci = r["ci"].get(k, {}).get("auc_bg")
            d = r["diff_vs_reference"].get(k, {}).get("auc_bg")
            L.append(f"| {k} | {f(p.get('auc_bg'))}{' [%.2f–%.2f]' % tuple(ci) if ci else ''} | {f(p.get('ap_bg'))} | {f(p.get('auc_exneg'))} | "
                     + (f"{d['mean']:+.3f} [{d['ci'][0]:+.3f}, {d['ci'][1]:+.3f}]" if d else "—") + " |")
        L += ["", f"Note: {r['notes'].get('fusion', '')}", ""]
    L += ["## Robustness across 4 other random similarity-grouped splits (sequence reference = retrained ESM-2 + features LR)", "",
          "| Task | Method | Mean AUC | Mean Δ vs sequence model | Splits where method is better |", "|---|---|---|---|---|"]
    for t in o["main"]:
        names = [k for k in next(iter(o["robustness"].values()))[t]["point"] if k != "taste_v2"] if o["robustness"] else []
        for k in names:
            aucs = [o["robustness"][s][t]["point"][k].get("auc_bg") for s in o["robustness"]]
            ref = [o["robustness"][s][t]["point"]["taste_v2"].get("auc_bg") for s in o["robustness"]]
            pairs = [(a_, b_) for a_, b_ in zip(aucs, ref) if a_ is not None and b_ is not None]
            if pairs:
                L.append(f"| {t} | {k} | {np.mean([p[0] for p in pairs]):.3f} | {np.mean([p[0] - p[1] for p in pairs]):+.3f} | {sum(p[0] > p[1] for p in pairs)}/{len(pairs)} |")
    (OUT / "smiles_experiment.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
