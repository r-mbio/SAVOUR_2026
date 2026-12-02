#!/usr/bin/env python
"""Train taste-activity classifiers (v2) with TRUE negatives and leakage-safe splits.

Why v2: the v1 classifiers were trained only on peptides that have *some* reported taste, so
"not kokumi" meant "umami or bitter". Applied to random protein fragments they score high
anyway (median umami 0.46, sweet 0.72 on 20k random windows), which makes raw scores useless
for discovery. v2 adds background negatives (random windows from real food proteomes,
positive-unlabeled style), many more labelled peptides (public datasets), ESM2-650M
embeddings, and similarity-grouped train/val/test splits so near-duplicates never straddle
splits. Model choice uses validation only; the test split is read once.

Outputs models/taste_v2/{task}.joblib, manifest.json, metrics.json.

  python scripts/train_taste_v2.py --tpai /path/to/TastepepAI --esm esm2_t33_650M_UR50D
"""
import argparse
import csv
import hashlib
import json
import random
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

BACKEND = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BACKEND))
from core.cuda_env import ensure_cudnn  # noqa: E402

ensure_cudnn()

AA = set("ACDEFGHIKLMNPQRSTVWY")
TASKS = ["kokumi", "umami", "bitter", "sweet"]
PROTEOMES = ["soy", "pea", "wheat", "chicken", "rice", "yeast", "salmon", "mushroom", "bovine_muscle"]


def valid(s):
    return bool(s) and 2 <= len(s) <= 40 and set(s) <= AA


def load_master():
    """Positives / benchmark negatives from data/peptides/taste_master.csv (built by
    scripts/rebuild_taste_dataset.py with per-source label parsing and conflict removal)."""
    known = defaultdict(set)
    explicit_neg = defaultdict(set)
    p = BACKEND / "data" / "peptides" / "taste_master.csv"
    if not p.exists():
        raise SystemExit("taste_master.csv missing: run scripts/rebuild_taste_dataset.py first")
    for r in csv.DictReader(open(p)):
        seq, task = r["sequence"], r["task"]
        if not valid(seq) or task not in TASKS:
            continue
        if r["label"] == "1":
            known[seq].add(task)
        else:
            explicit_neg[task].add(seq)
    return dict(known), explicit_neg, {"repaired": "n/a (rebuilt from raw sources)"}


def load_known(tpai_dir: Path):
    """sequence -> set(task) from all curated sources."""
    known = defaultdict(set)
    src_count = defaultdict(int)
    known_src = defaultdict(set)      # (seq, task) -> sources that asserted the positive label

    def add(seq, task, src):
        seq = (seq or "").strip().upper()
        if valid(seq) and task in TASKS:
            if task not in known[seq]:
                src_count[(src, task)] += 1
            known[seq].add(task)
            known_src[(seq, task)].add(src)

    for fname in ("combined_multilabel.csv", "analysis/combined_multilabel_dedup.csv"):
        p = BACKEND / "data" / "peptides" / fname
        if p.exists():
            for r in csv.DictReader(open(p)):
                for t in TASKS:
                    if str(r.get(t, "0")).strip() in ("1", "1.0", "True"):
                        add(r["sequence"], t, fname)
    p = BACKEND / "data" / "peptides" / "analysis" / "imported_external.csv"
    if p.exists():
        for r in csv.DictReader(open(p)):
            if r.get("label") in TASKS:
                add(r["sequence"], r["label"], "imported_external")
    for fname, task in (("known_kokumi_peptides.csv", "kokumi"), ("known_umami_peptides.csv", "umami"),
                        ("known_bitter_peptides.csv", "bitter"), ("known_sweet_peptides.csv", "sweet"),
                        ("known_sweet_peptides_biopep.csv", "sweet")):
        p = BACKEND / "data" / "seed" / fname
        if p.exists():
            for r in csv.DictReader(open(p)):
                origin = (r.get("source") or "").strip()
                # rows that came from a bulk GitHub import (or have no provenance) are untrusted
                bulk = origin.startswith("https://github.com/") or origin == ""
                add(r["sequence"], task, "bulk_seed" if bulk else fname)
    # TastePepAI: header code = [sour, sweet, bitter, salty, umami]
    f = tpai_dir / "Input_taste_peptides.fasta" if tpai_dir else None
    if f and f.exists():
        code = None
        for line in open(f):
            line = line.strip()
            if line.startswith(">"):
                code = line[1:]
            elif code and len(code) == 5:
                if code[1] == "1": add(line, "sweet", "tastepepai")
                if code[2] == "1": add(line, "bitter", "tastepepai")
                if code[4] == "1": add(line, "umami", "tastepepai")
    explicit_neg = defaultdict(set)
    ext = BACKEND / "data" / "peptides" / "external"
    for fn, task, is_pos in (("iBitter_train-positive.fasta", "bitter", True), ("iBitter_test-positive.fasta", "bitter", True),
                             ("iBitter_train-negative.fasta", "bitter", False), ("iBitter_test-negative.fasta", "bitter", False),
                             ("iUmami_train-positive.txt", "umami", True), ("iUmami_test-positive.txt", "umami", True),
                             ("iUmami_train-negative.txt", "umami", False), ("iUmami_test-negative.txt", "umami", False)):
        p = ext / fn
        if not p.exists():
            continue
        for line in open(p):
            seq = line.strip().upper()
            if seq.startswith(">") or not valid(seq):
                continue
            if is_pos:
                add(seq, task, fn)
            else:
                explicit_neg[task].add(seq)
    # Label-contamination repair. The bulk imports (imported_external / combined_multilabel)
    # took every sequence found in some benchmark files as a positive, including files'
    # NEGATIVE splits. Benchmark negatives from the curated iBitter / iUmami
    # benchmarks therefore override bulk-imported positives; a conflict with a literature-backed
    # seed table is ambiguous, so the peptide is dropped from that task entirely.
    BULK = {"imported_external", "combined_multilabel.csv", "analysis/combined_multilabel_dedup.csv", "tastepepai", "bulk_seed"}
    repaired = defaultdict(int)
    for t in list(explicit_neg):
        keep = set()
        for s in explicit_neg[t]:
            if t in known.get(s, ()):
                srcs = known_src[(s, t)]
                known[s].discard(t)
                if srcs <= BULK:
                    repaired[t] += 1
                    keep.add(s)            # bulk-imported false positive -> benchmark negative
                else:
                    repaired[f"{t}_ambiguous_dropped"] += 1
            else:
                keep.add(s)
        explicit_neg[t] = keep
    known = {s: v for s, v in known.items() if v}
    src_count["repaired"] = dict(repaired)
    return known, explicit_neg, src_count


def group_ids(seqs):
    """Connected components over shared 5-mers (peptides >= 6 aa); short peptides are their own group.
    The group id is the lexicographically smallest member, so it does not depend on the iteration order of `seqs`
    (a Python set would otherwise change the split between processes)."""
    seqs = sorted(set(seqs))
    parent = {s: s for s in seqs}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    first = {}
    for s in seqs:
        if len(s) < 6:
            continue
        for i in range(len(s) - 4):
            k = s[i:i + 5]
            if k in first:
                a, b = find(first[k]), find(s)
                if a != b:
                    lo, hi = (a, b) if a < b else (b, a)
                    parent[hi] = lo
            else:
                first[k] = s
    return {s: find(s) for s in seqs}


def make_split(known, explicit_neg, seed, bg_ratio=2.0):
    """The ONE definition of the train / val / test split, used by training, evaluation and the benchmark.
    Deterministic for a given seed and label table (sorted inputs, order-independent group ids)."""
    labeled = sorted(set(known) | {s for v in explicit_neg.values() for s in v})
    part = split_groups(group_ids(labeled), seed, forced=v1_holdout())
    bg = background_windows(int(bg_ratio * len(labeled)), [len(s) for s in labeled], seed, forbid=set(labeled))
    return labeled, part, bg


def v1_holdout():
    """Sequences of the v1 pipeline's own validation/test splits (never seen by v1 training)."""
    d = BACKEND / "data" / "peptides" / "analysis" / "splits"
    out = {}
    for name, part in (("val.csv", "val"), ("test.csv", "test")):
        p = d / name
        if p.exists():
            for r in csv.DictReader(open(p)):
                s = r["sequence"].strip().upper()
                if valid(s):
                    out[s] = part
    return out


def split_groups(groups, seed, frac=(0.70, 0.15, 0.15), forced=None):
    """Assign similarity groups to train/val/test. Groups containing a `forced` sequence go to
    that split (test beats val), so the v1 model's held-out sequences are held out for v2 too
    and the v1-vs-v2 comparison is fair; the rest is split at random."""
    forced = forced or {}
    members = defaultdict(list)
    for s, g in groups.items():
        members[g].append(s)
    out = {}
    free = []
    for g, ms in members.items():
        fp = {forced[s] for s in ms if s in forced}
        part = "test" if "test" in fp else "val" if "val" in fp else None
        if part:
            for s in ms:
                out[s] = part
        else:
            free.append(g)
    free.sort()
    random.Random(seed).shuffle(free)
    n_forced_test = sum(1 for v in out.values() if v == "test")
    n_forced_val = sum(1 for v in out.values() if v == "val")
    total = len(groups)
    need_test = max(0, int(frac[2] * total) - n_forced_test)
    need_val = max(0, int(frac[1] * total) - n_forced_val)
    for i, g in enumerate(free):
        part = "test" if i < need_test else "val" if i < need_test + need_val else "train"
        for s in members[g]:
            out[s] = part
    return out


def background_windows(n_total, lengths, seed, forbid):
    from modules.discovery.candidates import parse_proteins
    rng = random.Random(seed)
    prots = []
    for name in PROTEOMES:
        f = BACKEND / "data" / "proteins" / f"{name}.fasta"
        if f.exists():
            prots += [(n, s) for n, s in parse_proteins([f.read_text()])]
    by_part = {"train": [], "val": [], "test": []}
    for n, s in prots:
        h = int(hashlib.md5(n.encode()).hexdigest(), 16) % 100
        part = "train" if h < 70 else "val" if h < 85 else "test"
        by_part[part].append(s)
    out = {"train": [], "val": [], "test": []}
    share = {"train": 0.70, "val": 0.15, "test": 0.15}
    seen = set(forbid)
    for part, plist in by_part.items():
        want = int(n_total * share[part])
        tries = 0
        while len(out[part]) < want and tries < want * 30:
            tries += 1
            L = rng.choice(lengths)
            s = plist[rng.randrange(len(plist))]
            if len(s) < L:
                continue
            i = rng.randrange(0, len(s) - L + 1)
            w = s[i:i + L]
            if w in seen or not set(w) <= AA:
                continue
            seen.add(w)
            out[part].append(w)
    return out


def embed(seqs, name, layers, batch=64):
    """Mean-pooled per-residue ESM2 representation for each requested layer: {layer: {seq: vec}}."""
    import esm as esm_lib
    import torch
    model, alphabet = getattr(esm_lib.pretrained, name)()
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model.eval().to(dev)
    if dev.type == "cuda":
        model.half()
    conv = alphabet.get_batch_converter()
    uniq = sorted(set(seqs), key=len)
    out = {l: {} for l in layers}
    with torch.no_grad():
        for b in range(0, len(uniq), batch):
            chunk = uniq[b:b + batch]
            _, _, toks = conv([(str(i), s) for i, s in enumerate(chunk)])
            reps = model(toks.to(dev), repr_layers=list(layers))["representations"]
            for l in layers:
                r = reps[l].float()
                for k, s in enumerate(chunk):
                    out[l][s] = r[k, 1:1 + len(s)].mean(0).cpu().numpy()
            if (b // batch) % 100 == 0:
                print(f"  embedded {b}/{len(uniq)}", flush=True)
    del model
    import gc; gc.collect()
    return out


def lit_features(seqs):
    from modules.peptides.peptide_features import compute_features, _feature_vector
    return {s: np.array(_feature_vector(compute_features(s)), dtype=np.float32) for s in set(seqs)}


def metrics_block(y, p, bg_mask, thr):
    """y: 1 known-positive, 0 other; bg_mask: background (true-unlabeled) rows."""
    from sklearn.metrics import roc_auc_score, average_precision_score, f1_score
    out = {}
    pos = y == 1
    bg = bg_mask
    if pos.sum() >= 5 and bg.sum() >= 20:
        yy = np.concatenate([np.ones(pos.sum()), np.zeros(bg.sum())])
        pp = np.concatenate([p[pos], p[bg]])
        out["auc_vs_background"] = round(float(roc_auc_score(yy, pp)), 4)
        out["ap_vs_background"] = round(float(average_precision_score(yy, pp)), 4)
        t5 = float(np.quantile(p[bg], 0.95))
        out["recall_at_5pct_bg_fpr"] = round(float((p[pos] > t5).mean()), 4)
        t1 = float(np.quantile(p[bg], 0.99))
        out["recall_at_1pct_bg_fpr"] = round(float((p[pos] > t1).mean()), 4)
    if len(set(y)) > 1:
        out["auc_all"] = round(float(roc_auc_score(y, p)), 4)
        out["f1_at_thr"] = round(float(f1_score(y, (p > thr).astype(int), zero_division=0)), 4)
    out["n_pos"] = int(pos.sum()); out["n_bg"] = int(bg.sum()); out["n"] = int(len(y))
    return out


def fit_chem_member(task, rows, known, explicit_neg, ytr, wtr2, yva, bgva, pva_seq, pte_seq):
    """Chemistry (SMILES-derived) member: candidates are fitted on train, the one whose FUSED validation AP vs random fragments is highest is kept, and only if it is not worse than the
    sequence model alone on validation (rule fixed after the 4 independent splits of smiles_experiment.py showed consistent gains). Test rows are never used for any choice. Returns (bundle | None, fused val scores, fused test scores, log)."""
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import average_precision_score
    from sklearn.preprocessing import StandardScaler
    from modules.taste import chem_fusion as CF

    def seqs_of(p):
        return [s for s, pp, _ in rows if pp == p]
    Str, Sva, Ste = seqs_of("train"), seqs_of("val"), seqs_of("test")
    M = {b: {p: CF.chem_matrix(S, b) for p, S in (("train", Str), ("val", Sva), ("test", Ste))} for b in ("desc", "morgan", "all")}

    def ap_bg(y, bg, p):
        m = (y == 1) | bg
        return float(average_precision_score(y[m], p[m])) if (y == 1).sum() >= 5 else -1.0
    base = ap_bg(yva, bgva, pva_seq)
    best = None
    cands = [("desc", "lr"), ("all", "lr"), ("morgan", "lr"), ("morgan", "rf"), ("all", "rf")]
    log = []
    for blocks, kind in cands:
        if kind == "lr":
            sc = StandardScaler().fit(M[blocks]["train"])
            fits = [(C, LogisticRegression(C=C, max_iter=3000).fit(sc.transform(M[blocks]["train"]), ytr, sample_weight=wtr2)) for C in (0.0003, 0.001, 0.003, 0.01, 0.03, 0.1)]
            tr = lambda X, sc=sc: sc.transform(X)
        else:
            sc = None
            rf = RandomForestClassifier(n_estimators=400, min_samples_leaf=2, class_weight="balanced_subsample", n_jobs=8, random_state=0)
            rf.fit(M[blocks]["train"], ytr, sample_weight=wtr2 / np.where(ytr == 1, (len(ytr) - ytr.sum()) / max(1, ytr.sum()), 1.0))
            fits = [(None, rf)]
            tr = lambda X: X
        for C, m in fits:
            pv = m.predict_proba(tr(M[blocks]["val"]))[:, 1]
            ref = CF.fit_fusion_reference(pva_seq, pv)
            v = ap_bg(yva, bgva, CF.fuse(pva_seq, pv, ref))
            log.append(f"{blocks}-{kind}{'' if C is None else f' C={C}'}: fused val AP {v:.3f}")
            if best is None or v > best[0]:
                best = (v, blocks, kind, C, m, sc, ref, pv)
    v, blocks, kind, C, m, sc, ref, pv = best
    msg = f"best {blocks}-{kind}{'' if C is None else f' C={C}'} fused val AP {v:.3f} vs sequence-only {base:.3f}"
    if v < base:
        return None, pva_seq, pte_seq, msg + " -> not adopted"
    pt = m.predict_proba((sc.transform(M[blocks]["test"]) if sc is not None else M[blocks]["test"]))[:, 1]
    bundle = {"model": m, "scaler": sc, "blocks": blocks, "kind": kind, "name": f"{blocks}-{kind}", "ref": ref}
    return bundle, CF.fuse(pva_seq, pv, ref), CF.fuse(pte_seq, pt, ref), msg + " -> adopted"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tpai", default="", help="path to a TastepepAI clone (optional extra data)")
    ap.add_argument("--esm", default="esm2_t33_650M_UR50D")
    ap.add_argument("--layers", default="", help="comma-separated ESM layers to try (default: last-third, two-thirds, last)")
    ap.add_argument("--bg-ratio", type=float, default=2.0, help="background windows per known peptide")
    ap.add_argument("--seed", type=int, default=13)
    ap.add_argument("--out", default="models/taste_v2")
    ap.add_argument("--no-chem", action="store_true", help="do not add the SMILES-derived chemistry member (taste_v2 as of 2026-10-26)")
    a = ap.parse_args()

    from sklearn.linear_model import LogisticRegression
    from sklearn.neural_network import MLPClassifier
    from sklearn.preprocessing import StandardScaler
    from sklearn.decomposition import PCA
    import joblib

    t0 = time.time()
    known, explicit_neg, src_count = load_master()
    print("label-contamination repairs:", src_count.get("repaired"), flush=True)
    print(f"known peptides: {len(known)}; per task:",
          {t: sum(1 for v in known.values() if t in v) for t in TASKS}, flush=True)

    labeled, part, bg = make_split(known, explicit_neg, a.seed, a.bg_ratio)
    print("explicit negatives:", {t: len(v) for t, v in explicit_neg.items()}, "labeled total", len(labeled), flush=True)
    bg_all = [(s, p) for p, ws in bg.items() for s in ws]
    print("background windows:", {p: len(v) for p, v in bg.items()}, flush=True)

    seqs_all = list(labeled) + [s for s, _ in bg_all]
    n_layers = {"esm2_t12_35M_UR50D": 12, "esm2_t30_150M_UR50D": 30, "esm2_t33_650M_UR50D": 33}[a.esm]
    layers = [int(x) for x in a.layers.split(",")] if a.layers else sorted({n_layers // 2, (2 * n_layers) // 3, n_layers})
    E = embed(seqs_all, a.esm, layers)
    LF = lit_features(seqs_all)
    print(f"embeddings done {time.time()-t0:.0f}s (layers {layers})", flush=True)

    def vec(s, layer):
        return np.concatenate([E[layer][s], LF[s]])

    rows = [(s, part[s], False) for s in labeled] + [(s, p, True) for s, p in bg_all]
    metrics = {"esm": a.esm, "known": len(known), "bg": len(bg_all), "tasks": {}}
    out = BACKEND / a.out
    out.mkdir(parents=True, exist_ok=True)
    manifest = {"esm_model": a.esm, "tasks": {}, "built": time.strftime("%Y-%m-%d"),
                "features": "esm_mean + 15 literature features"}

    for task in TASKS:
        def sel(p, layer):
            R = [(s, isbg) for s, pp, isbg in rows if pp == p]
            X = np.stack([vec(s, layer) for s, _ in R])
            y = np.array([1 if (not isbg and task in known.get(s, ())) else 0 for s, isbg in R])
            isbg = np.array([isbg for _, isbg in R])
            exneg = np.array([(not b) and (s in explicit_neg[task]) for s, b in R])
            # weights: positives 1; benchmark negatives 1; background windows
            # (positive-unlabeled) 1; peptides only reported for OTHER tastes are weak negatives (0.5)
            w = np.where((y == 1) | isbg | exneg, 1.0, 0.5)
            return X, y, isbg, w, exneg

        _, ytr, bgtr, wtr, _ = sel("train", layers[0])
        npos = int(ytr.sum())
        if npos < 30:
            print(f"{task}: only {npos} train positives; skipped", flush=True)
            continue
        cw = (len(ytr) - npos) / max(1, npos)
        wtr2 = wtr * np.where(ytr == 1, cw, 1.0)
        _, yva, bgva, _, _ = sel("val", layers[0])
        _, yte, bgte, _, exte = sel("test", layers[0])

        pool = {}      # name -> (layer, scaler, pca, model, val_metrics)
        for layer in layers:
            Xtr, _, _, _, _ = sel("train", layer)
            Xva, _, _, _, _ = sel("val", layer)
            sc = StandardScaler().fit(Xtr)
            Xtr_s, Xva_s = sc.transform(Xtr), sc.transform(Xva)
            for C in (0.0003, 0.001, 0.003, 0.01):
                m = LogisticRegression(C=C, max_iter=3000).fit(Xtr_s, ytr, sample_weight=wtr2)
                pv = m.predict_proba(Xva_s)[:, 1]
                mb = metrics_block(yva, pv, bgva, 0.5)
                pool[f"L{layer}_logreg_C{C}"] = (layer, sc, None, m, mb)
                print(f"  {task} L{layer} logreg C={C}: AP_vs_bg {mb.get('ap_vs_background')} AUC {mb.get('auc_vs_background')}", flush=True)
        best_lr = max(pool, key=lambda k: pool[k][4].get("ap_vs_background", -1))
        layer = pool[best_lr][0]
        # MLP on the best layer's PCA projection (replicate positives instead of weighting)
        Xtr, _, _, _, _ = sel("train", layer); Xva, _, _, _, _ = sel("val", layer)
        sc = pool[best_lr][1]
        Xtr_s, Xva_s = sc.transform(Xtr), sc.transform(Xva)
        pca = PCA(n_components=min(256, Xtr_s.shape[1] - 1), random_state=0).fit(Xtr_s)
        rep_idx = np.concatenate([np.arange(len(ytr)), np.repeat(np.where(ytr == 1)[0], int(max(0, min(cw, 6) - 1)))])
        for hid, alpha in (((128,), 1e-2), ((256, 64), 1e-1)):
            m = MLPClassifier(hidden_layer_sizes=hid, alpha=alpha, max_iter=400, early_stopping=True,
                              n_iter_no_change=12, random_state=0).fit(pca.transform(Xtr_s)[rep_idx], ytr[rep_idx])
            mb = metrics_block(yva, m.predict_proba(pca.transform(Xva_s))[:, 1], bgva, 0.5)
            pool[f"L{layer}_mlp_{hid}_a{alpha}"] = (layer, sc, pca, m, mb)
            print(f"  {task} L{layer} mlp {hid}: AP_vs_bg {mb.get('ap_vs_background')}", flush=True)

        best = max(pool, key=lambda k: pool[k][4].get("ap_vs_background", -1))
        layer, sc, pca, model, vmb = pool[best]
        Xva, _, _, _, _ = sel("val", layer); Xte, _, _, _, _ = sel("test", layer)

        def proba(X):
            Z = sc.transform(X)
            return model.predict_proba(pca.transform(Z) if pca is not None else Z)[:, 1]

        pva, pte = proba(Xva), proba(Xte)
        chem_bundle, seq_only = None, None
        if not a.no_chem:
            chem_bundle, pva_f, pte_f, chem_log = fit_chem_member(task, rows, known, explicit_neg, ytr, wtr2, yva, bgva, pva, pte)
            print(f"  {task} chemistry member: {chem_log}", flush=True)
            if chem_bundle is not None:
                seq_only = {"val": vmb, "test": metrics_block(yte, pte, bgte, float(np.quantile(pva[bgva], 0.95)))}
                pva, pte = pva_f, pte_f
        thr = float(np.quantile(pva[bgva], 0.95))   # exceeded by only 5 % of validation background windows
        tb = metrics_block(yte, pte, bgte, thr)
        if exte.sum() >= 10 and (yte == 1).sum() >= 10:
            from sklearn.metrics import roc_auc_score
            m_ = (yte == 1) | exte
            tb["auc_vs_experimental_negatives"] = round(float(roc_auc_score(yte[m_], pte[m_])), 4)
            tb["n_experimental_negatives"] = int(exte.sum())
        print(f"{task}: chosen {best}; TEST {tb}", flush=True)
        metrics["tasks"][task] = {"chosen": best, "layer": layer, "val": vmb if chem_bundle is None else metrics_block(yva, pva, bgva, thr), "test": tb,
                                  "threshold_bg95": thr, "n_train_pos": npos}
        if chem_bundle is not None:
            metrics["tasks"][task]["chemistry_member"] = {"model": chem_bundle["name"], "blocks": chem_bundle["blocks"], "sequence_only": seq_only}
        joblib.dump({"scaler": sc, "pca": pca, "model": model, "name": best, "layer": layer, "threshold": thr, "chem": chem_bundle},
                    out / f"{task}.joblib")
        manifest["tasks"][task] = {"file": f"{task}.joblib", "threshold": thr, "name": best, "layer": layer}

    # Baseline: the deployed v1 stack on the same test rows (v1 may have trained on some of them,
    # which favours v1, so this comparison is conservative for v2).
    try:
        from pathlib import Path as P
        from modules.taste import multitaste_model as mm
        mm.initialize_models(BACKEND / "data" / "seed")
        te = [(s, isbg) for s, pp, isbg in rows if pp == "test"]
        v1 = {}
        for t in ("kokumi", "umami", "bitter", "sweet"):
            v1[t] = []
        sc_attr = {"kokumi": "kokumi_score", "umami": "umami_score", "bitter": "bitter_score", "sweet": "sweet_score"}
        probs = {t: np.array([getattr(mm.score_peptide(s), sc_attr[t]) for s, _ in te]) for t in TASKS}
        isbg = np.array([b for _, b in te])
        base = {}
        for t in TASKS:
            y = np.array([1 if (not b and t in known.get(s, ())) else 0 for s, b in te])
            base[t] = metrics_block(y, probs[t], isbg, 0.5)
        metrics["v1_baseline_same_test"] = base
        print("v1 baseline:", json.dumps(base), flush=True)
    except Exception as exc:
        print("baseline skipped:", exc, flush=True)

    # the split itself, so that evaluation, the benchmark and a reader can verify exactly which rows were held out
    with open(out / "split.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sequence", "partition", "is_background_window"])
        for s_, p_, isbg_ in rows:
            w.writerow([s_, p_, int(isbg_)])
    manifest["split_seed"] = a.seed
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2))
    print(f"done in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
