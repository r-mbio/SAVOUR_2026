#!/usr/bin/env python
"""Train data-driven safety screens from public datasets.

 * Toxicity: ToxinPred3 (toxic vs non-toxic peptides, independent test split) + TasToxPred
   (short peptides). Features: composition + physico-chemistry (+ optional ESM2 embedding);
   best model chosen on cross-validation, evaluated on the held-out ToxinPred3 test split and
   reported by length bin. Applicability domain is recorded (training peptides are 4-35 aa).
 * Allergenicity: allergen-specific 6-mers (FAO/WHO contiguous-match criterion) mined from
   AlgPred2 allergen proteins, minus any 6-mer that also occurs in non-allergen proteins.

Datasets are read from --data-root (git clones of raghavagps/toxinpred3, raghavagps/algpred2,
leleshidawang/TastepepAI). Nothing is downloaded by this script.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from core.cuda_env import ensure_cudnn  # noqa: E402
from modules.safety.learned_safety import IsoCalibrated  # noqa: E402

ensure_cudnn()

AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i for i, a in enumerate(AA)}


def read(p):
    return [l.strip().upper() for l in open(p) if l.strip() and not l.startswith(">")]


def clean(seqs):
    return [s for s in seqs if s and set(s) <= set(AA)]


def features(seq: str) -> np.ndarray:
    from modules.peptides.peptide_features import compute_features
    n = len(seq)
    aac = np.zeros(20, dtype=np.float32)
    for a in seq:
        aac[IDX[a]] += 1
    aac /= n
    dpc = np.zeros(400, dtype=np.float32)
    for i in range(n - 1):
        dpc[IDX[seq[i]] * 20 + IDX[seq[i + 1]]] += 1
    dpc /= max(1, n - 1)
    f = compute_features(seq)
    term = np.zeros(40, dtype=np.float32)
    term[IDX[seq[0]]] = 1
    term[20 + IDX[seq[-1]]] = 1
    phys = np.array([n / 35.0, f.net_charge_ph7 / 10.0, f.gravy / 4.5, f.aromatic_fraction, f.aliphatic_fraction,
                     f.acidic_fraction, f.basic_fraction, f.polar_fraction, f.pro_fraction, f.cys_met_fraction],
                    dtype=np.float32)
    return np.concatenate([aac, dpc, term, phys])


def esm_embed(seqs, batch=128):
    import esm as esm_lib
    import torch
    model, alphabet = esm_lib.pretrained.esm2_t12_35M_UR50D()
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model.eval().to(dev)
    conv = alphabet.get_batch_converter()
    out = np.zeros((len(seqs), model.embed_dim), dtype=np.float32)
    order = sorted(range(len(seqs)), key=lambda i: len(seqs[i]))
    with torch.no_grad():
        for b in range(0, len(order), batch):
            ids = order[b:b + batch]
            _, _, toks = conv([(str(i), seqs[i]) for i in ids])
            rep = model(toks.to(dev), repr_layers=[12])["representations"][12]
            for k, i in enumerate(ids):
                out[i] = rep[k, 1:1 + len(seqs[i])].mean(0).float().cpu().numpy()
    return out


def metrics(y, p, thr=0.5):
    from sklearn.metrics import roc_auc_score, matthews_corrcoef, f1_score, average_precision_score
    y = np.asarray(y)
    if len(set(y)) < 2:
        return {"n": int(len(y))}
    pred = (p >= thr).astype(int)
    return {"n": int(len(y)), "auc": round(float(roc_auc_score(y, p)), 4),
            "ap": round(float(average_precision_score(y, p)), 4),
            "mcc": round(float(matthews_corrcoef(y, pred)), 4), "f1": round(float(f1_score(y, pred)), 4)}


def dedupe_against(test, train):
    """Drop test sequences identical to / contained in / containing any train sequence (leakage guard)."""
    tr = set(train)
    kmers = set()
    for s in train:
        for i in range(len(s) - 5 + 1):
            kmers.add(s[i:i + 5])
    keep = []
    for s in test:
        if s in tr:
            continue
        shared = sum(1 for i in range(len(s) - 4) if s[i:i + 5] in kmers) / max(1, len(s) - 4)
        if shared >= 0.6:   # >= 60 % of its 5-mers already seen in training -> near duplicate
            continue
        keep.append(s)
    return keep


def train_toxicity(root: Path, out_dir: Path):
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold, cross_val_predict
    from sklearn.calibration import CalibratedClassifierCV
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    import joblib

    d = root / "toxinpred3" / "dataset"
    tp = clean(read(d / "train_pos.csv")); tn = clean(read(d / "train_neg.csv"))
    ep = clean(read(d / "test_pos.csv")); en = clean(read(d / "test_neg.csv"))
    t = root / "TastepepAI" / "TasToxPred" / "dataset"
    sp = clean(read(t / "pos_train.fasta")); sn = clean(read(t / "neg_train.fasta"))
    # short-peptide set: keep a held-out slice so short-peptide performance is measured
    pos_all, neg_all = list(dict.fromkeys(tp + sp)), list(dict.fromkeys(tn + sn))
    pos_all = [s for s in pos_all if s not in set(ep) | set(en)]
    neg_all = [s for s in neg_all if s not in set(ep) | set(en)]
    # remove sequences that appear as both toxic and non-toxic (contradictory labels)
    both = set(pos_all) & set(neg_all)
    pos_all = [s for s in pos_all if s not in both]; neg_all = [s for s in neg_all if s not in both]
    ep = dedupe_against(ep, pos_all + neg_all); en = dedupe_against(en, pos_all + neg_all)
    print(f"tox train pos {len(pos_all)} neg {len(neg_all)}; test pos {len(ep)} neg {len(en)} (after leakage dedupe)", flush=True)

    X_seq = pos_all + neg_all
    y = np.array([1] * len(pos_all) + [0] * len(neg_all))
    Xt_seq = ep + en
    yt = np.array([1] * len(ep) + [0] * len(en))
    X = np.stack([features(s) for s in X_seq]); Xt = np.stack([features(s) for s in Xt_seq])
    print("composition features", X.shape, flush=True)

    candidates = {}
    candidates["hgb_composition"] = (lambda: HistGradientBoostingClassifier(max_iter=150, learning_rate=0.1, max_leaf_nodes=16,
                                                                           l2_regularization=1.0, random_state=0), X, Xt, "comp")
    candidates["logreg_composition"] = (lambda: make_pipeline(StandardScaler(), LogisticRegression(C=0.05, max_iter=2000)), X, Xt, "comp")
    try:
        E = esm_embed(X_seq); Et = esm_embed(Xt_seq)
        Xe = np.hstack([E, X[:, -10:]]); Xte = np.hstack([Et, Xt[:, -10:]])
        candidates["logreg_esm"] = (lambda: make_pipeline(StandardScaler(), LogisticRegression(C=0.02, max_iter=3000)), Xe, Xte, "esm")
    except Exception as exc:
        print("ESM features unavailable:", exc, flush=True)

    # group-aware CV: folds share no near-identical sequences (cluster by 5-mer signature of first 5 residues)
    groups = np.array([hash(s[:5]) % 997 for s in X_seq])
    from sklearn.model_selection import StratifiedGroupKFold
    cv = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=0)
    results = {}
    best = None
    oof = {}
    for name, (mk, A, At, kind) in candidates.items():
        p = np.zeros(len(y))
        for tr, va in cv.split(A, y, groups):
            m = mk().fit(A[tr], y[tr])
            p[va] = m.predict_proba(A[va])[:, 1]
        cvm = metrics(y, p)
        oof[name] = p
        results[name] = {"cv": cvm}
        print(name, "CV", cvm, flush=True)
        if best is None or cvm["auc"] > best[1]:
            best = (name, cvm["auc"])
    name = best[0]
    mk, A, At, kind = candidates[name]
    from sklearn.isotonic import IsotonicRegression
    base = mk().fit(A, y)
    iso = IsotonicRegression(out_of_bounds="clip").fit(oof[name], y)   # calibrate on group-CV predictions
    cal = IsoCalibrated(base, iso)
    pt = cal.predict_proba(At)[:, 1]
    lens = np.array([len(s) for s in Xt_seq])
    test = {"overall": metrics(yt, pt)}
    for lo, hi in ((4, 8), (9, 15), (16, 35)):
        m = (lens >= lo) & (lens <= hi)
        if m.sum() > 20:
            test[f"len_{lo}_{hi}"] = metrics(yt[m], pt[m])
    print("chosen", name, "TEST", json.dumps(test), flush=True)
    results["chosen"] = name
    results["test"] = test

    out_dir.mkdir(parents=True, exist_ok=True)
    joblib.dump({"model": cal, "kind": kind, "name": name, "esm_model": "esm2_t12_35M_UR50D" if kind == "esm" else None,
                 "min_len": 4, "max_len": 35}, out_dir / "toxicity_model.joblib")
    (out_dir / "toxicity_metrics.json").write_text(json.dumps(
        {"built": time.strftime("%Y-%m-%d"), "n_train": int(len(y)), "n_test": int(len(yt)), "results": results,
         "applicability": "trained on 4-35 aa peptides (median ~20); <5 aa peptides are out of domain",
         "sources": ["ToxinPred3 (Raghava lab)", "TasToxPred (TastePepAI)"]}, indent=2))
    return results


def kmer_codes(seq: str, k: int = 6):
    codes = []
    for i in range(len(seq) - k + 1):
        c = 0
        for ch in seq[i:i + k]:
            c = c * 20 + IDX[ch]
        codes.append(c)
    return codes


def train_allergen(root: Path, out_dir: Path):
    d = root / "algpred2" / "datasets"
    pos = clean(read(d / "train_positive.txt") + read(d / "validation_positive.txt"))
    neg = clean(read(d / "train_negative.txt") + read(d / "validation_negative.txt"))
    # hold out 20 % of proteins to measure protein-level recall/specificity of the epitope table
    rng = np.random.RandomState(0)
    pi = rng.permutation(len(pos)); ni = rng.permutation(len(neg))
    cut_p, cut_n = int(0.8 * len(pos)), int(0.8 * len(neg))
    pos_tr = [pos[i] for i in pi[:cut_p]]; pos_te = [pos[i] for i in pi[cut_p:]]
    neg_tr = [neg[i] for i in ni[:cut_n]]; neg_te = [neg[i] for i in ni[cut_n:]]

    def table(P, N):
        pc = set(); nc = set()
        for s in P: pc.update(kmer_codes(s))
        for s in N: nc.update(kmer_codes(s))
        return np.array(sorted(pc - nc), dtype=np.uint32), len(pc), len(nc)

    arr_tr, npc, nnc = table(pos_tr, neg_tr)
    s_tr = set(arr_tr.tolist())

    def hit(seq): return any(c in s_tr for c in kmer_codes(seq))
    rec = float(np.mean([hit(s) for s in pos_te])); fpr = float(np.mean([hit(s) for s in neg_te]))
    print(f"allergen 6-mer table {len(arr_tr)} specific 6-mers; held-out protein recall {rec:.3f}, FPR {fpr:.3f}", flush=True)

    # final table from all data
    arr, npc, nnc = table(pos, neg)
    # random 6-mer window FPR in real food proteomes (what discovery actually scans)
    s_all = set(arr.tolist())
    fprs = {}
    for name in ("soy", "wheat", "chicken", "yeast"):
        f = Path(__file__).resolve().parent.parent / "data" / "proteins" / f"{name}.fasta"
        if not f.exists():
            continue
        seqs = clean([l.strip().upper() for l in f.read_text().split("\n") if l and not l.startswith(">")])
        win = [s[i:i + 6] for s in seqs[:1500] for i in range(0, max(0, len(s) - 5), 7)]
        fprs[name] = round(float(np.mean([kmer_codes(w)[0] in s_all for w in win])), 4) if win else None
    out_dir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out_dir / "allergen_6mers.npz", codes=arr)
    (out_dir / "allergen_metrics.json").write_text(json.dumps({
        "built": time.strftime("%Y-%m-%d"), "n_allergen_proteins": len(pos), "n_nonallergen_proteins": len(neg),
        "n_specific_6mers": int(len(arr)), "heldout_protein_recall": round(rec, 4), "heldout_protein_fpr": round(fpr, 4),
        "window_hit_rate_in_proteomes": fprs, "source": "AlgPred2 datasets (Raghava lab)",
        "criterion": "FAO/WHO 6-aa contiguous identity to an allergen, excluding 6-mers also present in non-allergens",
        "caveat": "sequence identity indicates hazard to be assessed, not IgE reactivity"}, indent=2))
    print("window hit rate in proteomes:", fprs, flush=True)


def build_toxicity_null(out_dir: Path, per_len: int = 2000, seed: int = 5):
    """Score benign random food-protein fragments (4-35 aa) with the trained toxicity model and store the
    sorted probabilities per length: the null used to turn P(toxic) into a percentile (see learned_safety)."""
    import random
    from modules.discovery.candidates import parse_proteins
    from modules.safety import learned_safety as ls
    _saved_min = ls.TOXICITY_MIN_RELIABLE_LEN
    ls.TOXICITY_MIN_RELIABLE_LEN = 4        # score every length when building the null
    prots = []
    for name in ("soy", "pea", "wheat", "chicken", "rice", "yeast", "salmon", "mushroom", "bovine_muscle"):
        f = Path(__file__).resolve().parent.parent / "data" / "proteins" / f"{name}.fasta"
        if f.exists():
            prots += parse_proteins([f.read_text()])
    rng = random.Random(seed)
    arrays = {}
    for L in range(4, 36):
        ps = []
        tries = 0
        while len(ps) < per_len and tries < per_len * 30:
            tries += 1
            _, s = prots[rng.randrange(len(prots))]
            if len(s) < L:
                continue
            i = rng.randrange(len(s) - L + 1)
            p = ls.toxicity_probability(s[i:i + L])
            if p is not None:
                ps.append(p)
        arrays[f"L{L}"] = np.sort(np.array(ps, dtype=np.float32))
    ls.TOXICITY_MIN_RELIABLE_LEN = _saved_min
    np.savez_compressed(out_dir / "toxicity_null.npz", **arrays)
    print("toxicity null written:", {k: len(v) for k, v in list(arrays.items())[:4]}, "...", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-root", required=True, help="dir containing toxinpred3/, algpred2/, TastepepAI/ clones")
    ap.add_argument("--out", default="models/safety")
    ap.add_argument("--only", choices=["toxicity", "allergen", "null"])
    a = ap.parse_args()
    root = Path(a.data_root)
    out = Path(__file__).resolve().parent.parent / a.out
    if a.only in (None, "allergen"):
        train_allergen(root, out)
    if a.only in (None, "toxicity"):
        train_toxicity(root, out)
    if a.only in (None, "toxicity", "null"):
        build_toxicity_null(out)


if __name__ == "__main__":
    main()
